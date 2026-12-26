"""Read public gene annotations, papers and preprint history for Personal Agent."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from datetime import date
import json
from pathlib import Path
import re
import sqlite3
import sys

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts import science_evidence, science_enrichment, science_gene
from scripts import science_papers, science_regulation, science_status


PROVIDERS = {**science_evidence.PROVIDERS, **science_regulation.PROVIDERS}
DEFAULT = "orthologs,reactome,quickgo"
HUMAN_ONLY = {"hpa", "gtex", "opentargets"}
NEEDS_PROTEIN = {"afdb", "string", "quickgo"}
SOURCE_NAMES = ["ids", "orthologs", *PROVIDERS, "papers"]
LOOKUP_ERRORS = (RuntimeError, ValueError, KeyError, TypeError, IndexError)
GENE = re.compile(r"[A-Za-z0-9][A-Za-z0-9._-]*")


def gene_evidence(symbol: str, species: str, sources: str = DEFAULT,
                  limit: int = 3, context: str = "") -> dict:
    """查单个公开基因。species 为 human 或 mouse。sources 用逗号选 ids,orthologs,reactome,quickgo,
    string,hpa,gtex,afdb,opentargets,jaspar,unibind,encode,papers。context 仅作联查文献的公开关键词。"""
    names = _select_sources(species, sources, limit, context)
    if not GENE.fullmatch(symbol):
        raise ValueError("请使用单个公开基因符号或 Ensembl 基因 ID")
    return _evidence(symbol, species, names, limit, context)


def _select_sources(species, sources, limit, context):
    names = set(n.strip().lower() for n in sources.split(","))
    if not names <= set(SOURCE_NAMES):
        raise ValueError("可用来源 " + ",".join(SOURCE_NAMES))
    if species not in science_gene.SPECIES or not 1 <= limit <= 50:
        raise ValueError("请指定 human 或 mouse，以及 1 至 50 的每源上限")
    if context and "papers" not in names:
        raise ValueError("联查文献时请在 sources 中加入 papers")
    return names


def _evidence(symbol, species, names, limit, context):
    gene = science_gene.resolve(symbol, species)
    out = dict(input=symbol, retrieved=date.today().isoformat(), gene=gene,
               evidence={}, skipped={}, errors={})
    with ThreadPoolExecutor(max_workers=6) as pool:
        jobs = {}
        for name in SOURCE_NAMES:
            if name == "ids" or name not in names:
                continue
            if name in HUMAN_ONLY and species != "human":
                out["skipped"][name] = "仅适用于人类，不自动替换为人类同源基因"
            elif name in NEEDS_PROTEIN and not gene["uniprot"]:
                out["skipped"][name] = "缺少唯一的已审阅 UniProt 条目"
            elif name == "orthologs":
                jobs[name] = pool.submit(science_gene.orthologs, gene)
            elif name == "papers":
                query = f"{gene['symbol']} {species} {context}".strip()
                jobs[name] = pool.submit(science_papers.search_papers, query, "pubmed,europepmc", limit)
            else:
                jobs[name] = pool.submit(PROVIDERS[name], gene, limit)
        for name, future in jobs.items():
            try:
                out["evidence"][name] = future.result()
            except LOOKUP_ERRORS as exc:
                out["errors"][name] = str(exc)
    return out


def read_symbols(path):
    rows = path.read_text(encoding="utf-8-sig").splitlines()
    symbols = list(dict.fromkeys(line.strip() for line in rows if line.strip()))
    if not symbols or any(not GENE.fullmatch(s) for s in symbols):
        raise ValueError("文件应为无表头的基因名或 ID，每行一个，不含其他数据")
    return symbols


def _batch_rows(args, names):
    for symbol in read_symbols(args.file):
        try:
            yield _evidence(symbol, args.species, names, args.limit, args.context)
        except LOOKUP_ERRORS as exc:
            yield {"input": symbol, "errors": {"gene": str(exc)}}


def _check_zotero(payload, owners):
    try:
        science_papers.check_zotero(payload)
    except (OSError, RuntimeError, sqlite3.Error, KeyError, ValueError) as exc:
        for owner in owners:
            owner["errors"]["zotero"] = f"未能完成本地查重，不能判为未入库。{exc}"


def gene_batch(args):
    names = _select_sources(args.species, args.sources, args.limit, args.context)
    if args.match_papers and "papers" not in names:
        raise ValueError("--zotero 需要在 --sources 中加入 papers")
    if args.file:
        results = _batch_rows(args, names)
    else:
        results = [gene_evidence(args.symbol, args.species, args.sources, args.limit, args.context)]
    if args.match_papers:
        # Keep the original hit objects so one library scan annotates each gene in place.
        results = list(results)
        papers, owners = [], []
        for result in results:
            hits = result.get("evidence", {}).get("papers", {}).get("papers", [])
            if hits:
                papers.extend(hits)
                owners.append(result)
        if papers:
            _check_zotero({"papers": papers}, owners)
    if not args.file:
        return results[0]
    for result in results:
        print(json.dumps(result, ensure_ascii=False), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True)
    science_papers.add_commands(commands)
    status = commands.add_parser("status", help="Check PubMed and Crossref for publication notices")
    status.add_argument("identifier", help="One public PMID or DOI")
    status.set_defaults(run=lambda a: science_status.paper_status(a.identifier))
    gene = commands.add_parser("gene", help="Resolve gene and fetch selected annotations")
    inputs = gene.add_mutually_exclusive_group(required=True)
    inputs.add_argument("symbol", nargs="?")
    inputs.add_argument("--file", type=Path, help="Public gene symbols or IDs, one per line. Emits JSON Lines.")
    gene.add_argument("--species", choices=science_gene.SPECIES, required=True)
    gene.add_argument("--sources", default=DEFAULT, help="Comma-separated: " + ",".join(SOURCE_NAMES))
    gene.add_argument("--context", default="", help="Extra public literature keywords for papers")
    gene.add_argument("--zotero", dest="match_papers", action="store_true",
                      help="Check hits against local Zotero (requires papers in --sources, buffers batches)")
    gene.add_argument("--limit", type=int, default=3)
    gene.set_defaults(run=gene_batch)
    local = commands.add_parser("enrich", help="Offline enrichment with a matched background and GMT")
    for option in ("hits", "background", "gmt"):
        local.add_argument("--" + option, type=Path, required=True)
    local.add_argument("--species", choices=science_gene.SPECIES, required=True)
    local.add_argument("--limit", type=int, default=10)
    local.add_argument("--plot", type=Path, help="New SVG of observed and expected overlaps")
    local.set_defaults(run=lambda a: science_enrichment.enrich(
        set(read_symbols(a.hits)), set(read_symbols(a.background)), a.gmt, a.species, a.limit))
    args = parser.parse_args()
    try:
        result = args.run(args)
        if getattr(args, "plot", None):
            science_enrichment.plot(result, args.plot)
        if result is None:
            return
        if getattr(args, "zotero", False):
            _check_zotero(result, [result])
        print(json.dumps(result, ensure_ascii=False, indent=2))
    except (argparse.ArgumentTypeError, OSError, *LOOKUP_ERRORS) as exc:
        sys.exit(f"查询未完成。{exc}")


if __name__ == "__main__":
    main()
