"""Look up papers, collections and readable PDFs in the local Zotero personal library."""
import argparse
import json
import re
import sqlite3
import unicodedata
from collections import defaultdict
from contextlib import closing
from pathlib import Path
from urllib.error import HTTPError
from urllib.parse import urlsplit
from urllib.request import ProxyHandler, build_opener, url2pathname


DEFAULT_DATA = Path("D:/zotero")
API = "http://127.0.0.1:23119/api/users/0/"
LOCAL = build_opener(ProxyHandler({}))


def title_key(value):
    return "".join(x for x in unicodedata.normalize("NFKC", value).casefold() if x.isalnum())


# Older bioRxiv IDs may be numeric without a date. Other 10.1101 journal DOIs exist.
RXIV_DOI = r"(?:10\.(?:1101|64898)/(?:20\d\d\.\d\d\.\d\d\.\d+|\d{5,7}))"


def doi_key(value, url=""):
    key = re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", "", value.strip().lower())
    if not key:
        return field(rf"^https?://(?:www\.)?(?:bio|med)rxiv\.org/content/({RXIV_DOI})"
                     r"(?:/?v\d+)?(?=$|[/?#]|\.full\b|\.abstract\b)", url)
    return re.sub(rf"^({RXIV_DOI}|10\.48550/arxiv\.\d{{4}}\.\d{{4,5}})/?v\d+$", r"\1", key)


def arxiv_key(value, doi=""):
    return field(r"(\d{4}\.\d{4,5})(?!\d)", value) or field(r"^10\.48550/arxiv\.(\d{4}\.\d{4,5})$", doi)


def field(pattern, text):
    match = re.search(pattern, text, re.I | re.M)
    return match[1] if match else ""


def collection_paths(cols):
    def path(i):
        _, name, parent = cols[i]
        return path(parent) + "/" + name if parent in cols else name

    return {i: path(i) for i in cols}


def api_rows(endpoint):
    start = 0
    sep = "&" if "?" in endpoint else "?"
    while True:
        with LOCAL.open(f"{API}{endpoint}{sep}start={start}&limit=100", timeout=20) as response:
            rows = json.load(response)
            total = int(response.headers["Total-Results"])
        for row in rows:
            yield row["data"]
        start += len(rows)
        if start >= total:
            return
        if not rows:
            raise RuntimeError(f"Incomplete Zotero results for {endpoint}")


def api_library(only_collections, scan=False):
    paths = collection_paths({c["key"]: (c["key"], c["name"], c.get("parentCollection"))
                              for c in api_rows("collections") if not c.get("deleted")})
    papers = {}
    if only_collections:
        return papers, paths
    for d in api_rows("items/top"):
        if d.get("deleted") or d.get("parentItem") or d["itemType"] in ("attachment", "note", "annotation", "computerProgram"):
            continue
        p = {k: d[k] for k in ("key", "title", "date", "DOI", "PMID", "extra", "archiveID", "url") if d.get(k)}
        p.update(type=d["itemType"], collections=[paths[c] for c in d["collections"] if c in paths], pdf=[])
        if scan and any(t["tag"] == "待补全文" for t in d.get("tags", [])):
            p["needs_pdf"] = True
        if d.get("creators"):
            first = d["creators"][0]
            p["first_creator"] = first.get("name") or (first.get("firstName", "") + " " + first.get("lastName", "")).strip()
        papers[p["key"]] = p
    return papers, paths


def api_attachments(papers, scan_root=None):
    rows = (api_rows("items?itemType=attachment") if scan_root else
            (d for key in papers for d in api_rows(f"items/{key}/children")))
    for d in rows:
        paper = papers.get(d.get("parentItem"))
        if not paper or d.get("deleted") or d.get("contentType") != "application/pdf":
            continue
        path = None
        if scan_root and d.get("filename") and d.get("linkMode") in ("imported_file", "imported_url"):
            path = scan_root / "storage" / d["key"] / d["filename"]
        if not path or not path.is_file():
            try:
                with LOCAL.open(f"{API}items/{d['key']}/file/view/url", timeout=4) as response:
                    url = urlsplit(response.read().decode().strip())
                if url.scheme == "file":
                    path = Path(url2pathname(url.path))
            except HTTPError as exc:
                if exc.code != 404:
                    raise
        pdf = {"key": d["key"], "file": str(path) if path and path.is_file() else None}
        if scan_root:
            pdf["title"] = d.get("title", "")
        paper["pdf"].append(pdf)


def library(db):
    cols = {i: (key, name, parent) for i, key, name, parent in db.execute("""
        SELECT collectionID,key,collectionName,parentCollectionID FROM collections
        JOIN libraries USING(libraryID) WHERE type='user'
        AND collectionID NOT IN (SELECT collectionID FROM deletedCollections)
    """)}
    paths = collection_paths(cols)
    papers = {}
    for i, key, kind, name, value in db.execute("""
        SELECT i.itemID,i.key,t.typeName,f.fieldName,v.value FROM items i
        JOIN libraries l USING(libraryID) JOIN itemTypes t USING(itemTypeID)
        JOIN itemData d USING(itemID) JOIN fields f USING(fieldID)
        JOIN itemDataValues v USING(valueID)
        WHERE l.type='user' AND t.typeName NOT IN ('attachment','note','annotation','computerProgram')
        AND i.itemID NOT IN (SELECT itemID FROM deletedItems)
        AND f.fieldName IN ('title','date','DOI','PMID','extra','archiveID','url')
    """):
        papers.setdefault(i, dict(key=key, type=kind, collections=[], pdf=[]))[name] = value
    for i, first, last in db.execute("""
        SELECT itemID,firstName,lastName FROM itemCreators JOIN creators USING(creatorID)
        WHERE orderIndex=0
    """):
        if i in papers:
            papers[i]["first_creator"] = (first + " " + last).strip()
    for i, c in db.execute("SELECT itemID,collectionID FROM collectionItems"):
        if i in papers and c in paths:
            papers[i]["collections"].append(paths[c])
    return papers, {cols[i][0]: name for i, name in paths.items()}


def identifiers(papers):
    for p in papers.values():
        archive = p.pop("archiveID", "").strip()
        text = "\n".join([p.pop("extra", ""), archive, p.get("url", "")])
        doi = p.pop("DOI", "") or field(r"^(?:DOI:\s*|https?://(?:dx\.)?doi\.org/)(\S+)", text)
        p["doi"] = doi_key(doi, p.get("url", ""))
        p["pmid"] = p.pop("PMID", "") or field(r"(?:^PMID:\s*|pubmed\.ncbi\.nlm\.nih\.gov/)(\d+)", text)
        p["arxiv"] = field(r"(?:arxiv:\s*|arxiv\.org/(?:abs|pdf|html)/|10\.48550/arxiv\.)(\d{4}\.\d{4,5})", text + "\n" + p["doi"])
        if not p["arxiv"]:
            p["arxiv"] = field(r"^(\d{4}\.\d{4,5})(?:v\d+)?$", archive)
        p["select"] = "zotero://select/library/items/" + p["key"]


def attachments(db, root, papers, scan=False):
    if scan:
        for (i,) in db.execute("SELECT itemID FROM itemTags JOIN tags USING(tagID) WHERE name='待补全文'"):
            if i in papers:
                papers[i]["needs_pdf"] = True
    for i, key, location, title in db.execute("""
        SELECT a.parentItemID,i.key,a.path,v.value FROM itemAttachments a JOIN items i USING(itemID)
        LEFT JOIN itemData d ON d.itemID=i.itemID AND d.fieldID=(SELECT fieldID FROM fields WHERE fieldName='title')
        LEFT JOIN itemDataValues v USING(valueID)
        WHERE a.contentType='application/pdf' AND i.itemID NOT IN (SELECT itemID FROM deletedItems)
    """):
        if i not in papers:
            continue
        path = Path(location or "")
        if (location or "").startswith("storage:"):
            path = root / "storage" / key / location[8:]
        pdf = {"key": key, "file": str(path) if path.is_absolute() and path.is_file() else None}
        if scan:
            pdf["title"] = title or ""
        papers[i]["pdf"].append(pdf)


def preprints(papers):
    """Return candidates only. A preprint on file does not establish the citation's status."""
    import pymupdf

    doi = rf"(?:{RXIV_DOI}(?![\d.]\d)|10\.21203/rs-\d+|10\.48550/arxiv\.\d{{4}}\.\d{{4,5}})"
    marker = rf"({doi}|arxiv:\s*\d{{4}}\.\d{{4,5}}|(?:bio|med)rxiv preprint)"
    result = {"check_publication": [], "check_pdf": [], "missing_pdf": [], "unreadable": []}
    for p in papers.values():
        old = {}
        for pdf in p["pdf"]:
            signal = field(r"(预印本|preprint|[a-z]+rxiv|arxiv)", pdf["title"])
            try:
                if not pdf["file"]:
                    raise FileNotFoundError
                with pymupdf.open(pdf["file"]) as doc:
                    page = doc[0].get_text()
                if not page.strip():
                    result["unreadable"].append(pdf["key"])
                if not re.search(r"published as a conference paper at", page, re.I):
                    signal = field(marker, page) or signal
            except (OSError, RuntimeError, ValueError, IndexError):
                result["unreadable"].append(pdf["key"])
            if signal:
                old[pdf["key"]] = signal
        link = re.search(r"(?:bio|med)rxiv\.org/|arxiv\.org/(?:abs|pdf|html)/|researchsquare\.com/article/",
                         p.get("url", ""), re.I)
        unverified = p["type"] == "journalArticle" and not p["doi"] and (old or p["arxiv"])
        if p["type"] == "preprint" or re.fullmatch(doi + r"(?:/v\d+|v\d+)?", p["doi"]) or link or unverified:
            group = "check_publication"
        elif old:
            group = "check_pdf"
        elif p.get("needs_pdf") and p["type"] in ("journalArticle", "conferencePaper"):
            group = "missing_pdf"
        else:
            continue
        row = {k: p[k] for k in ("key", "title", "type", "first_creator", "doi", "arxiv", "url") if p.get(k)}
        if old:
            row["preprint_pdf"] = old
        result[group].append(row)
    return result


def audit(papers):
    identifiers, titles = defaultdict(list), defaultdict(list)
    unfiled = {}
    for p in papers.values():
        title, key = p.get("title", ""), p["key"]
        if not p["collections"]:
            unfiled[key] = title
        if p["doi"]:
            identifiers[p["doi"]].append(key)
        if title:
            titles[title_key(title)].append((key, p["doi"]))
    return {"papers": len(papers), "unfiled": unfiled,
            "same_doi": {d: keys for d, keys in identifiers.items() if len(keys) > 1},
            "check_title": [[k for k, _ in group] for group in titles.values()
                            if len(group) > 1 and (not group[0][1] or len({d for _, d in group}) > 1)]}


def lookup(db, args, query):
    papers, cols = library(db) if db is not None else api_library(args.collections, args.preprints)
    if args.collections:
        return cols
    identifiers(papers)
    if args.audit:
        return audit(papers)
    if args.preprints:
        if db is None:
            api_attachments(papers, args.data)
        else:
            attachments(db, args.data, papers, scan=True)
        return preprints(papers)
    hits = {}
    for i, p in papers.items():
        values = dict(p, title=title_key(p.get("title", "")))
        match = [k for k, v in query.items() if v and values.get(k) == v]
        if match:
            hits[i] = dict(p, matched=match)
    if db is None:
        api_attachments(hits)
    else:
        attachments(db, args.data, hits)
    return list(hits.values())


def read_library(root, read):
    uri = (root / "zotero.sqlite").resolve().as_uri() + "?mode=ro"
    try:
        with closing(sqlite3.connect(uri, uri=True, timeout=0)) as db:
            db.execute("BEGIN")
            return read(db)
    except sqlite3.OperationalError as error:
        if error.sqlite_errorcode not in (sqlite3.SQLITE_BUSY, sqlite3.SQLITE_LOCKED) or root != DEFAULT_DATA:
            raise
        return read(None)


def flag_matches(rows):
    """Compare all search hits locally in one pass. Title matches are only candidates."""
    papers, _ = read_library(DEFAULT_DATA, lambda db: library(db) if db is not None else api_library(False))
    identifiers(papers)
    index = defaultdict(list)
    for p in papers.values():
        for k in ("doi", "pmid", "arxiv", "title"):
            value = title_key(p.get("title", "")) if k == "title" else p[k]
            if value:
                index[k, value].append(p["select"])
    for row in rows:
        matches = defaultdict(list)
        doi = doi_key(row.get("doi") or "", row.get("url") or "")
        values = {"doi": doi, "pmid": row.get("pmid"), "arxiv": arxiv_key(row.get("arxiv") or "", doi),
                  "title": title_key(row.get("title") or "")}
        for k, value in values.items():
            for select in index.get((k, value), []):
                matches[select].append(k)
        row["zotero_candidates"] = dict(matches)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DEFAULT_DATA)
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--preprints", action="store_true", help="Find publication and PDF follow-ups (requires PyMuPDF)")
    parser.add_argument("--collections", action="store_true")
    for name in ["key", "title", "doi", "pmid", "arxiv"]:
        parser.add_argument("--" + name, default="")
    args = parser.parse_args()
    doi = doi_key(args.doi)
    query = dict(key=args.key.upper(), title=title_key(args.title), doi=doi,
                 pmid=args.pmid, arxiv=arxiv_key(args.arxiv, doi))
    if not (any(query.values()) or args.collections or args.audit or args.preprints):
        parser.error("Specify an identifier, title, --collections, --audit or --preprints")
    result = read_library(args.data, lambda db: lookup(db, args, query))
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
