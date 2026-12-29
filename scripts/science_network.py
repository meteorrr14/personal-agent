"""Offline induced protein networks and MCODE core extraction.

Bader and Hogue (2003), doi:10.1186/1471-2105-4-2. Independent NetworkX implementation.
"""
from collections import defaultdict
import csv
import gzip
import json
from pathlib import Path

import networkx as nx
import pandas as pd


def _open(path):
    return (gzip.open if Path(path).suffix == ".gz" else open)(path, "rt", encoding="utf-8-sig")


def string_graph(genes, info, links, taxon, min_score=700):
    """Map preferred names exactly, then stream species-specific STRING physical links."""
    if not 0 <= min_score <= 1000:
        raise ValueError("STRING 下载表的 combined_score 在 0 到 1000 之间")
    if "protein.links." in Path(links).name:
        raise ValueError("请使用 STRING protein.physical.links 表，普通 links 包含功能关联")
    ids = defaultdict(set)
    with _open(info) as handle:
        for r in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            name, protein = r["preferred_name"], r["#string_protein_id"]
            if name in genes and protein.startswith(f"{taxon}."):
                ids[name].add(protein)
    names = {next(iter(v)): g for g, v in ids.items() if len(v) == 1}
    if not names:
        raise ValueError("无唯一命中，请检查物种、基因符号和 STRING 版本")
    graph = nx.Graph()
    graph.add_nodes_from(sorted(names.values()))
    with _open(links) as handle:
        fields = handle.readline().split()
        a, b, c = (fields.index(k) for k in ("protein1", "protein2", "combined_score"))
        for i, line in enumerate(handle):
            row = line.split()
            if i == 0 and not row[a].startswith(f"{taxon}."):
                raise ValueError("关联表与声明物种不一致")
            if row[a] not in names:
                continue
            if row[b] not in names or row[a] == row[b]:
                continue
            u, v, score = names[row[a]], names[row[b]], int(row[c])
            if score >= min_score and score > graph.get_edge_data(u, v, {}).get("score", -1):
                graph.add_edge(u, v, score=score)
    rows = []
    for gene in sorted(genes):
        status = "mapped" if gene in graph else ("ambiguous" if ids[gene] else "unmapped")
        rows.append((gene, "|".join(sorted(ids[gene])), status, graph.degree(gene) if gene in graph else None))
    nodes = pd.DataFrame(rows, columns=["gene", "protein", "status", "degree"])
    nodes["degree"] = nodes.degree.astype("Int64")
    return graph, nodes


def ppi(genes, info, links, taxon, out, min_score=700):
    graph, nodes = string_graph(genes, info, links, taxon, min_score)
    out.mkdir(parents=True, exist_ok=False)
    nodes.to_csv(out / "nodes.tsv", sep="\t", index=False)
    edges = sorted((min(u, v), max(u, v), d["score"]) for u, v, d in graph.edges(data=True))
    pd.DataFrame(edges, columns=["source", "target", "combined_score"]).to_csv(
        out / "ppi.tsv", sep="\t", index=False)
    report = dict(taxon=taxon, info=Path(info).name, links=Path(links).name, min_score=min_score,
                  input=len(genes), mapped=len(graph), isolated=nx.number_of_isolates(graph),
                  unmapped=int((nodes.status == "unmapped").sum()), ambiguous=int((nodes.status == "ambiguous").sum()),
                  physical_edges=len(edges))
    (out / "network.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    return report


def from_edges(path, nodes=None):
    """The input is an already filtered, undirected PPI edge list, not term similarities."""
    edges = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if "kappa" in edges or not {"source", "target"}.issubset(edges):
        raise ValueError("需要带 source、target 的蛋白网络，不能输入通路相似度表")
    if (edges[["source", "target"]] == "").any().any():
        raise ValueError("蛋白边的两端都要有 ID")
    graph = nx.from_pandas_edgelist(edges)
    graph.remove_edges_from(list(nx.selfloop_edges(graph)))
    if nodes is not None:
        df = pd.read_csv(nodes, sep="\t", dtype=str, keep_default_na=False)
        ids = set(df.loc[df.status == "mapped", "gene"] if "status" in df else df.gene)
        if not set(graph) <= ids:
            raise ValueError("存在节点表不能对应的边")
        graph.add_nodes_from(sorted(ids))
    return graph


def mcode(graph, node_cut=.2, min_core=2, max_depth=100):
    """Loop-free, unweighted MCODE with degree cutoff 2, haircut on and fluff off."""
    if not 0 <= node_cut < 1 or min_core < 2 or max_depth < 1:
        raise ValueError("检查 MCODE 参数，节点容差须在 [0, 1)，最小核至少为 2")
    g = nx.Graph(graph)
    g.remove_edges_from(list(nx.selfloop_edges(g)))
    scores = dict.fromkeys(g, 0.)
    for node in g:
        if g.degree(node) < 2:
            continue
        local = nx.ego_graph(g, node)
        cores = nx.core_number(local)
        k = max(cores.values())
        core = local.subgraph([v for v in local if cores[v] == k])
        scores[node] = k * nx.density(core)

    seen, modules = set(), []
    for seed in sorted(g, key=lambda v: (-scores[v], -g.degree(v), v)):
        if seed in seen or scores[seed] == 0:
            continue
        floor = (1 - node_cut) * scores[seed]
        available = nx.subgraph_view(g, filter_node=lambda v: v not in seen and scores[v] >= floor)
        members = set(nx.single_source_shortest_path_length(available, seed, cutoff=max_depth))
        seen.update(members)
        region = g.subgraph(members)
        cores = nx.core_number(region)
        if max(cores.values()) < min_core:
            continue
        # Haircut strips degree-one branches, even if the seed itself is stripped.
        for part in nx.connected_components(nx.k_core(region, k=2, core_number=cores)):
            sub = region.subgraph(part)
            modules.append(dict(seed=seed, score=len(part)*nx.density(sub), genes=sorted(part),
                                nodes=len(part), edges=sub.number_of_edges(), density=nx.density(sub)))
    modules.sort(key=lambda r: (-r["score"], -r["nodes"], r["seed"]))
    return scores, modules


def find_modules(edges, nodes, out, node_cut=.2, min_core=2):
    graph = from_edges(edges, nodes)
    scores, modules = mcode(graph, node_cut, min_core)
    out.mkdir(parents=True, exist_ok=False)
    assignment = {}
    with (out / "modules.tsv").open("w", newline="", encoding="utf-8") as f:
        table = csv.writer(f, delimiter="\t")
        table.writerow(["module", "seed", "nodes", "edges", "density", "score", "genes"])
        for i, row in enumerate(modules, 1):
            label = f"M{i}"
            genes = row["genes"]
            assignment.update(dict.fromkeys(genes, label))
            table.writerow([label, row["seed"], row["nodes"], row["edges"], row["density"],
                            row["score"], "|".join(genes)])
            (out / f"{label}.txt").write_text("\n".join(genes) + "\n", encoding="utf-8")
    with (out / "membership.tsv").open("w", newline="", encoding="utf-8") as f:
        table = csv.writer(f, delimiter="\t")
        table.writerow(["gene", "degree", "node_score", "module"])
        for gene in sorted(graph):
            table.writerow([gene, graph.degree(gene), scores[gene], assignment.get(gene, "")])
    summary = dict(nodes=len(graph), edges=graph.number_of_edges(), modules=len(modules),
                   assigned=len(assignment), node_cut=node_cut, min_core=min_core,
                   degree_cutoff=2, max_depth=100, haircut=True, fluff=False)
    (out / "mcode.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary
