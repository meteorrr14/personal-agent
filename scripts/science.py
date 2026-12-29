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


def hit_file(value):
    """Accept either a path or a short label=path, including paths with spaces."""
    label, sep, filename = str(value).partition("=")
    if sep and "/" not in label and "\\" not in label:
        return label.strip(), Path(filename)
    path = Path(value)
    name = path.stem
    if name in ("up", "down") and path.parent.name:
        name = f"{path.parent.name}_{name}"
    return name, path


def read_groups(paths):
    groups, seen = {}, set()
    for raw in paths:
        name, path = hit_file(raw)
        source = path.resolve()
        if not name or name in groups or source in seen:
            raise ValueError("请勿重复名单，组名需唯一。可用 --hits CD8=目录/up.txt NK=另一目录/up.txt")
        groups[name] = set(read_symbols(path))
        seen.add(source)
    return groups


def matched_background(paths, supplied):
    """核对富集背景。Check actual eligible IDs even when every hit fits the supplied background."""
    background = set(read_symbols(supplied)) if supplied is not None else None
    checked = set()
    for raw in paths:
        name, path = hit_file(raw)
        local = path.with_name("eligible.txt")
        generated = path.with_name("selection.json").is_file()
        if not generated and not (path.name in ("up.txt", "down.txt") and local.is_file()):
            if supplied is None:
                raise ValueError(f"{name} 缺少可核对的背景，请用 --background 指定可入选名单")
            continue
        if not local.is_file():
            raise ValueError(f"{name} 缺少同次筛选的背景 {local}")
        if local == supplied or local in checked:
            continue
        ids = set(read_symbols(local))
        if background is not None and ids != background:
            raise ValueError(f"{name} 可入选背景不同，当前组独有 {len(ids - background)} 个，"
                             f"所用背景独有 {len(background - ids)} 个。请分开富集或从原表按共同范围重选")
        background = ids
        checked.add(local)
    return background


def list_analysis(args):
    """Load the omics dependencies only for commands that use them."""
    if args.command in ("candidates", "overlap", "rank"):
        from scripts import science_lists as lists
        if args.command == "candidates":
            return lists.candidates(args.results, args.gene, args.effect, args.adjusted,
                                    args.out, max_bh=args.max_bh, min_abs=args.min_abs)
        if args.command == "overlap":
            return lists.overlap(read_groups(args.hits), args.out)
        return lists.rank_evidence(args.source, args.out,
                                   genes=read_symbols(args.genes) if args.genes else None)
    from scripts import science_network as net
    if args.command == "ppi":
        return net.ppi(set(read_symbols(args.genes)), args.info, args.links, args.taxon, args.out, args.min_score)
    return net.find_modules(args.edges, args.nodes, args.out, args.node_cut, args.min_core)


def add_list_commands(commands):
    def task(name, help_text):
        cmd = commands.add_parser(name, help=help_text, description=help_text)
        cmd.add_argument("--out", type=Path, required=True, help="New output directory")
        cmd.set_defaults(run=list_analysis, command=name)
        return cmd

    de = task("candidates", "Split a full gene-level contrast into eligible, up and down lists")
    de.add_argument("results", type=Path, help="CSV or TSV")
    de.add_argument("--gene", required=True)
    de.add_argument("--effect", default="log2FoldChange")
    de.add_argument("--adjusted", default="padj")
    de.add_argument("--max-bh", type=float, default=.05)
    de.add_argument("--min-abs", type=float, default=0)
    ov = task("overlap", "Exact list membership and pair intersections")
    ov.add_argument("--hits", nargs="+", action="extend", required=True, metavar="[LABEL=]FILE")
    ppi = task("ppi", "Induced physical network from local STRING downloads")
    for name in ("genes", "info", "links"):
        ppi.add_argument("--" + name, type=Path, required=True)
    ppi.add_argument("--taxon", type=int, required=True)
    ppi.add_argument("--min-score", type=int, default=700, help="STRING combined score (0–1000)")
    mc = task("mcode", "Find dense modules in an already filtered protein network")
    mc.add_argument("--edges", type=Path, required=True, help="TSV with source and target")
    mc.add_argument("--nodes", type=Path, help="TSV with gene, including isolates")
    mc.add_argument("--node-cut", type=float, default=.2)
    mc.add_argument("--min-core", type=int, default=2)
    rank = task("rank", "Mean ranks across measured evidence sources on common genes")
    rank.add_argument("--source", required=True, action="append", nargs=4,
                      metavar=("LABEL", "CSV_OR_TSV", "COLUMN", "high|low"))
    rank.add_argument("--genes", type=Path, help="Rank only these candidate IDs, one per line")


def enrich_lists(args):
    options = {k: v for k in ("max_bh", "min_hits", "kappa")
               if (v := getattr(args, k)) is not None}
    if not args.out and (len(args.hits) > 1 or options):
        raise ValueError("多名单或通路归并需要 --out 指定新目录")
    background = matched_background(args.hits, args.background)
    groups = read_groups(args.hits)
    if not args.out:
        return science_enrichment.enrich(next(iter(groups.values())), background,
                                         args.gmt, args.species, args.limit)
    try:
        from scripts.science_themes import compare
    except ImportError as exc:
        raise RuntimeError(f"通路归并请用组学 Python 环境。{exc}") from exc
    return compare(groups, background, args.gmt, args.species, args.out, args.limit, **options)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(required=True)
    science_papers.add_commands(commands)
    add_list_commands(commands)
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
    local.add_argument("--hits", action="extend", nargs="+", required=True, metavar="[LABEL=]FILE",
                       help="One gene list per file. For multiple lists, also supply --out.")
    local.add_argument("--background", type=Path, help="Required for external lists. Check against each candidate background.")
    local.add_argument("--gmt", type=Path, required=True)
    local.add_argument("--species", choices=science_gene.SPECIES, required=True)
    local.add_argument("--limit", type=int, default=10, help="Limit preview and plot, never tests or saved results")
    output = local.add_mutually_exclusive_group()
    output.add_argument("--plot", type=Path, help="Single list: observed and expected overlaps (new SVG)")
    output.add_argument("--json", type=Path, help="Single list: save all tested terms for redrawing")
    output.add_argument("--out", type=Path, help="New directory for full tests, themes and edges")
    themes = local.add_argument_group("Theme selection with --out")
    themes.add_argument("--max-bh", type=float, help="Maximum within-list adjusted P (0.05)")
    themes.add_argument("--min-hits", type=int, help="Minimum overlap per list (3)")
    themes.add_argument("--kappa", type=float, help="Average linkage similarity cut (0.3)")
    local.set_defaults(run=enrich_lists)
    args = parser.parse_args()
    try:
        result = args.run(args)
        if args.run is enrich_lists and not args.out:
            if args.json:
                with args.json.open("x", encoding="utf-8") as stream:
                    json.dump(result, stream, ensure_ascii=False, indent=2)
            if args.plot:
                from scripts.figure_diagnostics import ora_bars
                ora_bars(result, args.plot, limit=args.limit)
            if args.json or sys.stdout.isatty():
                result = dict(result, terms=[t for t in result["terms"] if t["hits"]][:args.limit])
        if result is None:
            return
        if getattr(args, "zotero", False):
            _check_zotero(result, [result])
        print(json.dumps(result, ensure_ascii=False, indent=2))
    except ImportError as exc:
        sys.exit(f"请用组学 Python 环境。{exc}")
    except (argparse.ArgumentTypeError, OSError, *LOOKUP_ERRORS) as exc:
        sys.exit(f"查询未完成。{exc}")


if __name__ == "__main__":
    main()
