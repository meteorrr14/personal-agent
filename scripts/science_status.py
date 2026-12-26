"""Read PubMed and Crossref notices for one public paper or notice ID."""
from datetime import date
import re
from urllib.error import HTTPError
from urllib.parse import quote

from scripts.science_http import get
from scripts.science_papers import _doi


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
INCOMING = {"RetractionIn", "ErratumIn", "ExpressionOfConcernIn", "UpdateIn",
            "CorrectedandRepublishedIn", "RetractedandRepublishedIn"}
OUTGOING = {"RetractionOf", "ErratumFor", "ExpressionOfConcernFor", "UpdateOf",
            "CorrectedandRepublishedFrom", "RetractedandRepublishedFrom"}
FLAGS = {"Retracted Publication", "Retraction Notice", "Retraction of Publication",
         "Published Erratum", "Expression of Concern", "Corrected and Republished Article"}


def _pubmed(pmid, doi):
    ids = [pmid]
    if not pmid:
        search = get(EUTILS + "esearch.fcgi", params=dict(
            db="pubmed", term=f'"{doi}"[aid]', retmax=5, retmode="json"))["esearchresult"]
        if search.get("ERROR") or search.get("errorlist"):
            raise RuntimeError("PubMed 未接受标识符查询")
        ids = search["idlist"]
        if int(search["count"]) > len(ids):
            raise RuntimeError("DOI 命中多条记录，请指定 PMID")
        if not ids:
            return None

    root = get(EUTILS + "efetch.fcgi", params=dict(db="pubmed", id=",".join(ids), retmode="xml"),
               kind="xml")
    if root.tag != "PubmedArticleSet" or root.find(".//ERROR") is not None:
        raise RuntimeError("PubMed 未返回可用题录")
    matches = []
    for article in root.findall("PubmedArticle"):
        uid = article.findtext("MedlineCitation/PMID")
        key = _doi(article.findtext("PubmedData/ArticleIdList/ArticleId[@IdType='doi']"))
        if uid not in ids or (doi and key != doi):
            continue
        title = article.find("MedlineCitation/Article/ArticleTitle")
        types = [node.text for node in article.findall(".//PublicationType") if node.text in FLAGS]
        record = dict(pmid=uid, doi=key, url=f"https://pubmed.ncbi.nlm.nih.gov/{uid}/",
                      title="".join(title.itertext()) if title is not None else "",
                      flags=types, updated_by=[], updates=[])
        for ref in article.findall("MedlineCitation/CommentsCorrectionsList/CommentsCorrections"):
            kind = ref.get("RefType")
            if kind not in INCOMING | OUTGOING:
                continue
            link = dict(type=kind, citation=ref.findtext("RefSource"))
            other = ref.findtext("PMID")
            if other:
                link.update(pmid=other, url=f"https://pubmed.ncbi.nlm.nih.gov/{other}/")
            record["updated_by" if kind in INCOMING else "updates"].append(link)
        matches.append(record)
    if len(matches) > 1:
        raise RuntimeError("多条记录的 DOI 相同，请指定 PMID")
    return matches[0] if matches else None


def _crossref(doi):
    try:
        data = get("https://api.crossref.org/works/" + quote(doi, safe="/"))["message"]
    except RuntimeError as exc:
        if isinstance(exc.__cause__, HTTPError) and exc.__cause__.code == 404:
            return None
        raise
    if _doi(data["DOI"]) != doi:
        raise RuntimeError("Crossref 返回的 DOI 不一致")
    record = dict(doi=doi, url="https://doi.org/" + doi, title=next(iter(data.get("title", [])), ""),
                  updated_by=[], updates=[])
    for field, direction in (("updated-by", "updated_by"), ("update-to", "updates")):
        for ref in data.get(field, []):
            other = _doi(ref.get("DOI"))
            # A same-DOI event may appear on both sides. It is not a separate notice.
            event = dict(type=ref["type"], source=ref.get("source"), doi=other,
                         date=ref.get("updated", {}).get("date-parts"), same_doi=other == doi)
            if other:
                event["url"] = "https://doi.org/" + other
            if ref.get("record-id"):
                event["record_id"] = ref["record-id"]
            events = record["updated_by" if other == doi else direction]
            if event not in events:
                events.append(event)
    return record


def paper_status(identifier):
    """Check one article. No result here certifies that an article is current."""
    token = identifier.strip()
    pmid = token if re.fullmatch(r"[1-9][0-9]*", token) else ""
    doi = "" if pmid else _doi(token)
    if not pmid and not re.fullmatch(r'10\.[0-9]{4,}/[^\s"]+', doi):
        raise ValueError("请指定单个 PMID 或 DOI")
    out = dict(input=token, retrieved=date.today().isoformat(), records={}, unavailable={}, errors={})
    for source in ("pubmed", "crossref"):
        if source == "crossref" and not doi:
            out["unavailable"][source] = "未取得 DOI，未查询"
            continue
        try:
            row = _pubmed(pmid, doi) if source == "pubmed" else _crossref(doi)
            if row is None:
                out["unavailable"][source] = "未找到标识符完全一致的记录"
                continue
            out["records"][source] = row
            doi = row["doi"]
        except (RuntimeError, KeyError, TypeError, ValueError, AttributeError) as exc:
            out["errors"][source] = str(exc)
    if any(r["updated_by"] or r["updates"] or r.get("flags") for r in out["records"].values()):
        out["result"] = "review_links"
    else:
        out["result"] = "no_indexed_notice" if len(out["records"]) == 2 else "unverified"
    return out
