"""Redraw shared gene lists, enrichment or protein networks from saved tables only."""
import argparse
from itertools import combinations
from pathlib import Path
import sys
from textwrap import fill

import numpy as np
import pandas as pd
from matplotlib import rc_context
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.figure import Figure
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import pdist

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from scripts.figure_panels import INK, paper_style

COLORS = ("#257D85", "#D78745", "#5664A7", "#B55268", "#60974E", "#8262A0",
          "#4B9CC2", "#AE863B", "#3F5F73", "#A67870", "#23735A", "#805738")
HEAT = LinearSegmentedColormap.from_list("enrichment", [
    "#F8F8F5", "#FBE2A6", "#F8B260", "#E56B3B", "#BC3437", "#761C34"])


def _tree(ax, matrix, top):
    """Use the same row orientation for the dendrogram and the first heatmap row."""
    ax.set_axis_off()
    distances = pdist(matrix)
    if not distances.size or not distances.max():
        return np.arange(len(matrix))
    tree = dendrogram(linkage(distances, method="average", optimal_ordering=True), no_plot=True)
    for xs, ys in zip(tree["icoord"], tree["dcoord"]):
        x = np.asarray(xs) / 10
        ax.plot(*((x, ys) if top else (ys, x)), lw=.6, color="#465359")
    if top:
        ax.set(xlim=(0, len(matrix)), ylim=(0, max(distances)*1.03))
    else:
        ax.set(xlim=(max(distances)*1.03, 0), ylim=(len(matrix), 0))
    return tree["leaves"]


def heatmap(adjusted, cap=10):
    """DataFrame of BH-adjusted probabilities, terms by lists. Return an editable figure."""
    q = adjusted.to_numpy(float)
    if adjusted.empty:
        raise ValueError("没有达标条目，保留检验表，不画空热图")
    if not np.isfinite(q).all() or np.any((q < 0) | (q > 1)) or not 0 < cap <= 300:
        raise ValueError("请核对校正 P 值及色标上限，不能将缺测填为零")
    power = -np.log10(np.clip(q, np.finfo(float).tiny, 1))
    display = np.minimum(power, cap)
    rownames = [fill(str(t).replace("_", " "), 49) for t in adjusted.index]
    colnames = [str(t).replace("_", " ") for t in adjusted.columns]
    w = max(1.15, .304 * len(colnames))
    h = max(.24, max(s.count("\n")+1 for s in rownames)*.126) * len(rownames)
    fig = Figure(figsize=(w+.55, h+.6))
    def axes(x, y, width, height):
        return fig.add_axes([x/(w+.55), y/(h+.6), width/(w+.55), height/(h+.6)])

    rows = _tree(axes(0, 0, .51, h), display, False)
    cols = _tree(axes(.55, h+.04, w, .43), display.T, True)
    ax = axes(.55, 0, w, h)
    mesh = ax.pcolormesh(power[np.ix_(rows, cols)], cmap=HEAT, vmin=0, vmax=cap,
                         edgecolors="white", linewidth=.65)
    ax.invert_yaxis()
    ax.set_yticks(np.arange(len(rows))+.5, [rownames[i] for i in rows])
    ax.yaxis.tick_right()
    ax.set_xticks(np.arange(len(cols))+.5, [colnames[i] for i in cols],
                  rotation=46, ha="right", rotation_mode="anchor")
    ax.tick_params(length=0, pad=3)
    ax.spines[:].set_visible(False)
    bar = axes(.65+w, h+.205, 1.3, .076)
    cb = fig.colorbar(mesh, cax=bar, orientation="horizontal")
    cb.outline.set_visible(False)
    cb.solids.set_rasterized(False)
    cb.solids.set_edgecolor("face")
    ticks = np.linspace(0, cap, 3)
    cb.set_ticks(ticks, labels=["0", f"{cap/2:g}", ("≥" if power.max() > cap else "") + f"{cap:g}"])
    bar.tick_params(length=1.8, pad=1.5)
    bar.xaxis.set_label_position("top")
    bar.set_xlabel("−log₁₀ (BH-adjusted P)", labelpad=2)
    return fig


def read_themes(path, limit):
    table = pd.read_csv(path, sep="\t", keep_default_na=False,
                        dtype={"term": str, "representative": str})
    if table.empty or limit < 1:
        raise ValueError("需要达标通路和正数展示上限")
    order = table.cluster.drop_duplicates().tolist()[:limit]
    return table.loc[table.cluster.isin(order)].copy()


def representative_matrix(table):
    reps = table.loc[table.term == table.representative].set_index("term")
    bh = reps.filter(regex="^BH_").rename(columns=lambda s: s[3:])
    return bh.apply(pd.to_numeric)


def chord(membership):
    """Each sector spans all genes in a list. Each exact pattern occupies one consecutive block."""
    from pycirclize import Circos
    frame = membership.filter(regex="^in_").rename(columns=lambda s: s[3:])
    if membership["gene"].duplicated().any():
        raise ValueError("每个基因只能占一行")
    if frame.shape[1] < 2 or not frame.isin([0, 1]).all().all() or (frame.sum() == 0).any():
        raise ValueError("弦图需要至少两份非空名单，每个成员关系须为 0 或 1")
    names = list(frame)
    blocks = frame.value_counts(sort=False)
    spans = dict.fromkeys(names, 0)
    sections = {n: int(frame[n].sum()) for n in names}
    circos = Circos(sections, space=min(3, 80 / len(names)))
    colors = {name: COLORS[i % len(COLORS)] for i, name in enumerate(names)}
    for sector in circos.sectors:
        track = sector.add_track((91, 99))
        track.axis(fc=colors[sector.name], ec="none")
        sector.text(sector.name, r=106, size=7, color=INK)
    for pattern, total in sorted(blocks.items(), key=lambda p: (sum(p[0]), p[0])):
        present = [name for name, v in zip(names, pattern) if v]
        pieces = [(n, spans[n], spans[n]+total) for n in present]
        for a, b in combinations(pieces, 2):
            circos.link(a, b, r1=90, r2=90, color=colors[a[0]], alpha=.47,
                        allow_twist=False, lw=.15, ec="white")
        for name in present:
            spans[name] += total
    return circos.plotfig(figsize=(3.55, 3.55))


def enrichment_network(themes, edges, members=6):
    """Induced graph of real kappa edges. Group locations separate clusters, not distances."""
    import networkx as nx

    if members < 1 or themes.empty:
        raise ValueError("需要达标条目和正数的每簇展示上限")
    shown = themes.groupby("cluster", sort=False).head(members)
    if "kappa" not in edges:
        raise ValueError("请传入通路相似度边表 edges.tsv")
    groups = list(shown.groupby("cluster", sort=False))
    graph = nx.Graph()
    graph.add_nodes_from(shown.term)
    graph.add_weighted_edges_from((r.source, r.target, r.kappa) for r in edges.itertuples()
                                  if r.source in graph and r.target in graph)
    size = max(3.1, .42 * len(groups))
    fig = Figure(figsize=(size, size))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    ax.set_aspect("equal")
    positions, palette = {}, {}
    for i, (_, rows) in enumerate(groups):
        angle = np.pi/2 - i * 2*np.pi / len(groups)
        axis = np.array([np.cos(angle), np.sin(angle)])
        center = axis if len(groups) > 1 else np.zeros(2)
        radius = min(.29, 1.85/len(groups)) if len(groups) > 1 else .76
        color = COLORS[i % len(COLORS)]
        local = nx.Graph()
        local.add_nodes_from(rows.term)
        local.add_edges_from(graph.subgraph(rows.term).edges(data=True))
        coords = nx.spring_layout(local, seed=12, iterations=100, scale=radius)
        for term, pos in coords.items():
            positions[term] = center + pos
            palette[term] = color
        outer = center + axis*(radius + .1)
        align = "center" if abs(axis[0]) < .22 else ("left" if axis[0] > 0 else "right")
        if align != "center":
            outer[0] = center[0] + np.sign(axis[0]) * (radius + .125)
        vertical = ("bottom" if axis[1] > 0 else "top") if align == "center" else "center"
        ax.text(*outer, fill(rows.representative.iloc[0], 28), ha=align, va=vertical, fontsize=7)
    for u, v, score in graph.edges(data="weight"):
        intra = palette[u] == palette[v]
        ax.plot(*np.array([positions[u], positions[v]]).T, color=palette[u] if intra else "#788793",
                alpha=.53 if intra else .32, lw=.25+.9*score, zorder=1)
    for r in shown.itertuples():
        main = r.term == r.representative
        ax.scatter(*positions[r.term], s=83 if main else 31, c=palette[r.term], edgecolors="white",
                   linewidth=.7, zorder=3 if main else 2)
    ax.set(xlim=(-1.38, 1.38), ylim=(-1.38, 1.38))
    return fig


def _spread(pos, gap):
    from scipy.spatial import cKDTree
    # Separate overlapping markers after layout, without adding or dropping interactions.
    xy = np.array(list(pos.values()), dtype=float)
    for _ in range(160):
        pairs = cKDTree(xy).query_pairs(gap, output_type="ndarray")
        if not len(pairs):
            break
        i, j = pairs.T
        diff = xy[i] - xy[j]
        length = np.linalg.norm(diff, axis=1)[:, None]
        step = .45 * diff * (gap / np.maximum(length, 1e-12) - 1)
        changes = np.zeros_like(xy)
        np.add.at(changes, i, step)
        np.add.at(changes, j, -step)
        xy += changes / np.maximum(np.bincount(pairs.ravel(), minlength=len(xy)), 1)[:, None]
    return dict(zip(pos, xy))


def protein_network(graph, assignments=None, module=None):
    """A selected module or a PPI overview of proteins with at least one physical edge."""
    import networkx as nx

    colors = {}
    if assignments is not None:
        labels = sorted({m for m in assignments.values() if m}, key=lambda m: (len(m), m))
        colors = {m: COLORS[i % len(COLORS)] for i, m in enumerate(labels)}
    if module:
        if module not in colors:
            raise ValueError("请指定成员表中已有的模块")
        graph = graph.subgraph([g for g, m in assignments.items() if m == module])
    else:
        graph = graph.subgraph([g for g, degree in graph.degree if degree > 0])
    if not graph:
        raise ValueError("没有可绘制的蛋白连边，请查节点表和共同检测范围")
    fig = Figure(figsize=(3.4, 3.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_aspect("equal")
    ax.set_axis_off()
    size = len(graph)
    if size <= 32:
        pos = nx.circular_layout(sorted(graph))
    else:
        pos = nx.spring_layout(graph, seed=12, method="energy", gravity=1.1, iterations=300)
        pos = _spread(pos, min(.073, .98/np.sqrt(size)))
    nx.draw_networkx_edges(graph, pos, ax=ax, width=.7 if size <= 32 else .4,
                           edge_color="#738999", alpha=.43 if size <= 32 else .17)
    for gene, xy in pos.items():
        color = colors.get(assignments.get(gene), "#A5AFB6") if assignments is not None else COLORS[0]
        ax.scatter(*xy, s=83 if size <= 32 else 18, c=color, edgecolor="white", lw=.6, zorder=3)
        if size <= 32:
            align = "center" if abs(xy[0]) < .18 else ("left" if xy[0] > 0 else "right")
            ax.text(*(xy*1.14), gene, ha=align, va="center", fontsize=7)
    ax.margins(.06)
    if assignments and not module:
        from matplotlib.lines import Line2D
        seen = {assignments.get(gene) for gene in graph}
        keys = [(m, color) for m, color in colors.items() if m in seen]
        if "" in seen or None in seen:
            keys.append(("Other", "#A5AFB6"))
        handles = [Line2D([], [], marker="o", ls="", color=c, markersize=4, label=m) for m, c in keys]
        ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.02, .5),
                  handlelength=.75, handletextpad=.45, labelspacing=.75, ncol=1+len(keys)//16)
    return fig


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="kind", required=True)
    for name, table in [("heatmap", "themes.tsv"), ("network", "themes.tsv"),
                        ("chord", "membership.tsv from overlap"), ("ppi", "ppi.tsv")]:
        cmd = commands.add_parser(name, help=f"Draw from {table}")
        cmd.add_argument("table", type=Path, help=table)
        cmd.add_argument("--out", type=Path, nargs="+", required=True, help="New PDF, SVG or PNG paths")
        if name in ("heatmap", "network"):
            cmd.add_argument("--limit", type=int, default=12 if name == "heatmap" else 8)
        if name == "heatmap":
            cmd.add_argument("--cap", type=float, default=10)
        if name == "network":
            cmd.add_argument("--edges", type=Path, help="Term similarities. Default: neighboring edges.tsv")
            cmd.add_argument("--members", type=int, default=6)
        if name == "ppi":
            cmd.add_argument("--membership", type=Path, help="MCODE membership.tsv")
            cmd.add_argument("--module", help="One module ID, for example M3")
    args = parser.parse_args()
    for dest in args.out:
        if dest.exists() or dest.suffix.lower() not in (".svg", ".pdf", ".png"):
            parser.error(f"请指定新的 PDF、SVG 或 PNG 文件。{dest}")
    with rc_context(paper_style()):
        try:
            if args.kind == "heatmap":
                fig = heatmap(representative_matrix(read_themes(args.table, args.limit)), args.cap)
            elif args.kind == "network":
                edges = pd.read_csv(args.edges or args.table.with_name("edges.tsv"), sep="\t",
                                    keep_default_na=False, dtype={"source": str, "target": str})
                fig = enrichment_network(read_themes(args.table, args.limit), edges, args.members)
            elif args.kind == "chord":
                fig = chord(pd.read_csv(args.table, sep="\t", keep_default_na=False, dtype={"gene": str}))
            else:
                from scripts.science_network import from_edges
                assignments = None
                if args.membership:
                    rows = pd.read_csv(args.membership, sep="\t", dtype=str, keep_default_na=False)
                    assignments = dict(zip(rows.gene, rows.module))
                fig = protein_network(from_edges(args.table, args.membership), assignments, args.module)
            for dest in args.out:
                fig.savefig(dest, dpi=300, bbox_inches="tight", pad_inches=.06)
        except (ValueError, KeyError, OSError, ImportError) as exc:
            parser.error(str(exc))


if __name__ == "__main__":
    main()
