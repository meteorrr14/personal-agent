"""Public literature searches and preprint history. No local library writes."""
from argparse import ArgumentTypeError
from concurrent.futures import ThreadPoolExecutor
from datetime import date
from functools import partial
import re

from scripts.science_http import get
from scripts.zotero_lookup import doi_key, flag_matches


def _doi(value):
    return re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", "", (value or "").lower().strip())


def _pubmed(query, limit, since):
    base = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
    params = dict(db="pubmed", retmode="json", term=query, retmax=limit)
    if since:
        params.update(datetype="pdat", mindate=since.strftime("%Y/%m/%d"),
                      maxdate=date.today().strftime("%Y/%m/%d"))
    result = get(base + "esearch.fcgi", params=params)["esearchresult"]
    if result.get("ERROR") or result.get("errorlist", {}).get("fieldsnotfound"):
        raise RuntimeError("PubMed rejected the query")
    ids = result["idlist"]
    if not ids:
        return []
    records = get(base + "esummary.fcgi",
                  params=dict(db="pubmed", retmode="json", id=",".join(ids)))["result"]
    rows = []
    for uid in ids:
        hit = records[uid]
        doi = next((x["value"] for x in hit["articleids"] if x["idtype"] == "doi"), "")
        rows.append(dict(pmid=uid, doi=_doi(doi), title=hit["title"], venue=hit["fulljournalname"],
                         date=hit["epubdate"] or hit["pubdate"], preprint="Preprint" in hit["pubtype"],
                         url=f"https://pubmed.ncbi.nlm.nih.gov/{uid}/"))
    return rows


def _europepmc(query, limit, since, biorxiv=False):
    if biorxiv:
        query = f'({query}) AND SRC:PPR AND PUBLISHER:"bioRxiv"'
    if since:
        query = f"({query}) AND FIRST_PDATE:[{since} TO {date.today()}]"
    data = get("https://www.ebi.ac.uk/europepmc/webservices/rest/search",
               params=dict(query=query, format="json", pageSize=limit))
    return [dict(title=x.get("title"), doi=_doi(x.get("doi")), pmid=x.get("pmid"),
                 date=x.get("firstPublicationDate") or x.get("pubYear"), preprint=x["source"] == "PPR",
                 venue=x.get("journalTitle") or x.get("bookOrReportDetails", {}).get("publisher"),
                 url=f"https://europepmc.org/article/{x['source']}/{x['id']}")
            for x in data["resultList"]["result"]]


def _openalex(query, limit, since):
    params = dict(search=query, per_page=limit, select="id,title,doi,ids,publication_date,type,primary_location")
    if since:
        params["filter"] = f"from_publication_date:{since},to_publication_date:{date.today()}"
    data = get("https://api.openalex.org/works", params=params)
    rows = []
    for x in data["results"]:
        location = x.get("primary_location") or {}
        pmid = (x["ids"].get("pmid") or "").rstrip("/").split("/")[-1]
        rows.append(dict(title=x.get("title"), doi=_doi(x.get("doi")), pmid=pmid, url=x["id"],
                         venue=(location.get("source") or {}).get("display_name"),
                         date=x.get("publication_date"), preprint=x.get("type") == "preprint"))
    return rows


def _arxiv(query, limit, since):
    search = f"all:{query}"
    if since:
        search = f"({search}) AND submittedDate:[{since:%Y%m%d}0000 TO {date.today():%Y%m%d}2359]"
    root = get("https://export.arxiv.org/api/query", kind="xml",
               params=dict(search_query=search, start=0, max_results=limit))
    atom = "{http://www.w3.org/2005/Atom}"
    rows = []
    for x in root.findall(atom + "entry"):
        link = x.findtext(atom + "id")
        if "/abs/" not in link:
            raise RuntimeError("arXiv rejected the query")
        arxiv = re.sub(r"v\d+$", "", link.split("/abs/")[-1]).lower()
        # The optional arxiv:doi generally identifies the journal article, not this preprint.
        rows.append(dict(title=" ".join(x.findtext(atom + "title").split()), arxiv=arxiv,
                         journal_doi=_doi(x.findtext("{http://arxiv.org/schemas/atom}doi")),
                         date=x.findtext(atom + "published")[:10], venue="arXiv", preprint=True, url=link))
    return rows


SOURCES = {"pubmed": _pubmed, "europepmc": _europepmc, "openalex": _openalex,
           "arxiv": _arxiv, "biorxiv": partial(_europepmc, biorxiv=True)}


def _merge(papers, source, hit):
    row = {k: v for k, v in hit.items() if v}
    if row.get("doi"):
        raw = _doi(row["doi"])
        row["doi"] = doi_key(raw)
        if row["doi"] != raw:
            row["version_dois"] = [raw]
    if row.get("doi", "").startswith("10.48550/arxiv."):
        row["arxiv"] = row["doi"].split("arxiv.", 1)[1]
        row["preprint"] = True
    row["sources"] = {source: row.pop("url")}
    if row.get("date"):
        row["source_dates"] = {source: row["date"]}
    keys = ("doi", "pmid", "arxiv")
    matches = [p for p in papers if any(row.get(k) and row[k] == p.get(k) for k in keys)]
    if not matches:
        papers.append(row)
        return
    # A shared identifier with a second conflicting one needs human review.
    # Keep both sources and their original identifiers instead of guessing.
    conflicts = [k for k in keys if len({p[k] for p in [*matches, row] if p.get(k)}) > 1]
    if conflicts:
        for record in [*matches, row]:
            record["conflicting_ids"] = sorted(set(record.get("conflicting_ids", [])) | set(conflicts))
        papers.append(row)
        return
    first = matches[0]
    for other in [*matches[1:], row]:
        first["sources"].update(other["sources"])
        if other.get("version_dois"):
            first["version_dois"] = sorted(set(first.get("version_dois", [])) | set(other["version_dois"]))
        if other.get("source_dates"):
            first.setdefault("source_dates", {}).update(other["source_dates"])
        for k, v in other.items():
            first.setdefault(k, v)
    for duplicate in matches[1:]:
        papers.remove(duplicate)


def search_papers(query: str, sources: str = ",".join(SOURCES), limit: int = 3, since: str = "") -> dict:
    """按公开关键词检索文献。sources 用逗号选库，limit 为每库上限，since 为 YYYY-MM-DD。bioRxiv 主题经 Europe PMC。查本机库请用 science.py papers 加 --zotero。"""
    sources = _sources(sources)
    if not query.strip() or not 1 <= limit <= 100:
        raise ValueError("请指定公开检索词和 1 至 100 的每源上限")
    since = date.fromisoformat(since) if since else None
    result = dict(query=query, retrieved=date.today().isoformat(), since=since.isoformat() if since else "",
                  per_source_limit=limit, counts={}, errors={}, papers=[])
    if "biorxiv" in sources:
        result["biorxiv_via"] = "Europe PMC (SRC:PPR, PUBLISHER:bioRxiv)"
    with ThreadPoolExecutor(max_workers=len(sources)) as pool:
        jobs = {s: pool.submit(SOURCES[s], query, limit, since) for s in sources}
        for source, job in jobs.items():
            try:
                rows = job.result()
                for hit in rows:
                    _merge(result["papers"], source, hit)
                result["counts"][source] = len(rows)
            except (RuntimeError, KeyError, TypeError, AttributeError) as exc:
                result["errors"][source] = str(exc)
    return result


def preprint_history(doi: str, server: str = "biorxiv") -> dict:
    """按 DOI 查 bioRxiv 或 medRxiv 各版题名与发表线索。未返回关联时仍需另查期刊或会议。查本机库请用 science.py preprint 加 --zotero。"""
    if server not in ("biorxiv", "medrxiv"):
        raise ValueError("只支持 biorxiv 或 medrxiv")
    doi = _preprint_doi(doi)
    versions, publications, errors = [], {}, {}
    for endpoint in ("details", "pubs"):
        url = f"https://api.biorxiv.org/{endpoint}/{server}/{doi}"
        try:
            data = get(url)
            status = data["messages"][0]["status"].lower()
            if status != "ok" and not status.startswith(("no posts found", "no articles found")):
                raise RuntimeError(status)
            for x in data["collection"]:
                if endpoint == "details":
                    if _doi(x["doi"]) != doi:
                        continue
                    versions.append(dict(version=int(x["version"]), date=x["date"], title=x["title"]))
                    candidate = _doi(x.get("published"))
                else:
                    if _doi(x.get("preprint_doi") or x.get("biorxiv_doi")) != doi:
                        continue
                    candidate = _doi(x.get("published_doi"))
                if candidate.startswith("10.") and candidate != doi:
                    paper = publications.setdefault(candidate, dict(doi=candidate, sources=[]))
                    if endpoint not in paper["sources"]:
                        paper["sources"].append(endpoint)
                    if endpoint == "pubs":
                        paper.update(date=x.get("published_date"), venue=x.get("published_journal"),
                                     title=x.get("published_title"))
        except (RuntimeError, KeyError, IndexError, TypeError, ValueError) as exc:
            errors[endpoint] = str(exc)
    try:
        metadata = get("https://api.crossref.org/works/" + doi)["message"]
        if _doi(metadata["DOI"]) != doi:
            raise RuntimeError("Crossref returned a different preprint DOI")
        # Only follow a DOI pointing from this preprint to its publication.
        for relation in metadata.get("relation", {}).get("is-preprint-of", []):
            if relation.get("id-type") != "doi":
                continue
            candidate = _doi(relation.get("id"))
            if candidate.startswith("10.") and candidate != doi:
                paper = publications.setdefault(candidate, dict(doi=candidate, sources=[]))
                if "crossref" not in paper["sources"]:
                    paper["sources"].append("crossref")
    except (RuntimeError, KeyError, TypeError, ValueError, AttributeError) as exc:
        errors["crossref"] = str(exc)
    versions.sort(key=lambda x: x["version"])
    return dict(server=server, doi=doi, url="https://doi.org/" + doi, versions=versions,
                publication_candidates=list(publications.values()), errors=errors)


def _preprint_doi(value):
    doi = doi_key(value)
    if not re.fullmatch(r"10\.(?:1101|64898)/[\d.]+", doi):
        raise ArgumentTypeError("Expected a bioRxiv or medRxiv DOI")
    return doi


def check_zotero(result):
    """Only search public preprint DOIs. Local library items stay on this computer."""
    if "versions" in result:
        for version in result["versions"]:
            version["doi"] = result["doi"]
        flag_matches([result] + result["versions"] + result["publication_candidates"])
        return
    rows = result["papers"]
    variants = []
    histories = {}
    for row in rows:
        if row.get("journal_doi"):
            variants.append((row, {"doi": row["journal_doi"]}, "publication_doi"))
        venue = row.get("venue", "").casefold()
        server = next((s for s in ("biorxiv", "medrxiv") if s in venue or s in row["sources"]), None)
        if not server or not row.get("doi"):
            continue
        try:
            key = (_preprint_doi(row["doi"]), server)
            if key not in histories:
                histories[key] = preprint_history(*key)
            history = histories[key]
        except ArgumentTypeError:
            continue
        if history["errors"]:
            row["version_errors"] = history["errors"]
        for version in history["versions"]:
            if version["title"] != row.get("title"):
                variants.append((row, version, "title_v" + str(version["version"])))
        for publication in history["publication_candidates"]:
            variants.append((row, {"doi": publication["doi"]}, "publication_doi"))
    if rows:
        flag_matches(rows + [variant for _, variant, _ in variants])
    for row, variant, label in variants:
        for link in variant["zotero_candidates"]:
            row["zotero_candidates"].setdefault(link, []).append(label)


def _sources(value):
    selected = list(dict.fromkeys(s.strip().lower() for s in value.split(",")))
    if set(selected) - SOURCES.keys():
        raise ArgumentTypeError("Choose from " + ",".join(SOURCES))
    return selected


def add_commands(subparsers):
    search = subparsers.add_parser("papers", help="Find papers across public sources")
    search.add_argument("query")
    search.add_argument("--sources", default=",".join(SOURCES),
                        help="Comma-separated source names. Default: " + ",".join(SOURCES))
    search.add_argument("--limit", type=int, choices=range(1, 101), metavar="N", default=3,
                        help="Results per source (1-100, default 3)")
    search.add_argument("--since", metavar="YYYY-MM-DD")
    search.add_argument("--zotero", action="store_true", help="Flag local matches without changing Zotero")
    search.set_defaults(run=lambda a: search_papers(a.query, a.sources, a.limit, a.since))
    history = subparsers.add_parser("preprint", help="Read all versions and publication leads by DOI")
    history.add_argument("doi")
    history.add_argument("--server", choices=("biorxiv", "medrxiv"), default="biorxiv")
    history.add_argument("--zotero", action="store_true", help="Check all versions against the local library")
    history.set_defaults(run=lambda a: preprint_history(a.doi, a.server))
