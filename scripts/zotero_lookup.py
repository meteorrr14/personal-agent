"""Look up papers, collections and readable PDFs in the local Zotero personal library."""
import argparse
import json
import re
import sqlite3
import unicodedata
from collections import defaultdict
from pathlib import Path


def title_key(value):
    return "".join(x for x in unicodedata.normalize("NFKC", value).casefold() if x.isalnum())


def doi_key(value):
    return re.sub(r"^(?:https?://(?:dx\.)?doi\.org/|doi:\s*)", "", value.strip().lower())


def field(pattern, text):
    match = re.search(pattern, text, re.I | re.M)
    return match[1] if match else ""


def library(db):
    cols = {i: (key, name, parent) for i, key, name, parent in db.execute("""
        SELECT collectionID,key,collectionName,parentCollectionID FROM collections
        JOIN libraries USING(libraryID) WHERE type='user'
        AND collectionID NOT IN (SELECT collectionID FROM deletedCollections)
    """)}

    def path(i):
        _, name, parent = cols[i]
        return path(parent) + "/" + name if parent in cols else name

    paths = {i: path(i) for i in cols}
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
    for p in papers.values():
        text = "\n".join([p.pop("extra", ""), p.pop("archiveID", ""), p.get("url", "")])
        p["doi"] = doi_key(p.pop("DOI", "") or field(r"^(?:DOI:\s*|https?://(?:dx\.)?doi\.org/)(\S+)", text))
        p["pmid"] = p.pop("PMID", "") or field(r"(?:^PMID:\s*|pubmed\.ncbi\.nlm\.nih\.gov/)(\d+)", text)
        p["arxiv"] = field(r"(?:arxiv:\s*|arxiv\.org/(?:abs|pdf|html)/|10\.48550/arxiv\.)(\d{4}\.\d{4,5})", text + "\n" + p["doi"])
        p["select"] = "zotero://select/library/items/" + p["key"]
    return papers, {cols[i][0]: name for i, name in paths.items()}


def attachments(db, root, papers):
    for i, key, location in db.execute("""
        SELECT a.parentItemID,i.key,a.path FROM itemAttachments a JOIN items i USING(itemID)
        WHERE a.contentType='application/pdf' AND i.itemID NOT IN (SELECT itemID FROM deletedItems)
    """):
        if i not in papers:
            continue
        path = Path(location or "")
        if (location or "").startswith("storage:"):
            path = root / "storage" / key / location[8:]
        papers[i]["pdf"].append({"key": key, "file": str(path) if path.is_absolute() and path.is_file() else None})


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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("D:/zotero"))
    parser.add_argument("--audit", action="store_true")
    parser.add_argument("--collections", action="store_true")
    for name in ["key", "title", "doi", "pmid", "arxiv"]:
        parser.add_argument("--" + name, default="")
    args = parser.parse_args()
    query = dict(key=args.key.upper(), title=title_key(args.title), doi=doi_key(args.doi),
                 pmid=args.pmid, arxiv=field(r"(\d{4}\.\d{4,5})", args.arxiv))
    if not (any(query.values()) or args.collections or args.audit):
        parser.error("Specify an identifier, title, --collections or --audit")
    uri = (args.data / "zotero.sqlite").resolve().as_uri() + "?mode=ro"
    with sqlite3.connect(uri, uri=True) as db:
        db.execute("BEGIN")
        papers, cols = library(db)
        if args.collections:
            result = cols
        elif args.audit:
            result = audit(papers)
        else:
            hits = {}
            for i, p in papers.items():
                values = dict(p, title=title_key(p.get("title", "")))
                match = [k for k, v in query.items() if v and values.get(k) == v]
                if match:
                    hits[i] = dict(p, matched=match)
            attachments(db, args.data, hits)
            result = list(hits.values())
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
