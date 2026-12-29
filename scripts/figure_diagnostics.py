"""Redraw diagnostic panels from saved values without repeating statistical tests."""
import argparse
import csv
from html import escape
import json
import math
from pathlib import Path


def ora_bars(result, path, limit=None):
    """Observed and expected overlap use the same background as the test."""
    if limit is None:
        limit = result.get("preview_limit", 10)
    if limit < 1:
        raise ValueError("展示上限应为正整数")
    rows = [r for r in result["terms"] if r["hits"]][:limit]
    left = max([220] + [len(row["term"].encode("utf-8")) * 9 + 24 for row in rows])
    width, height = left + 600, 56 + 34 * len(rows)
    with path.open("x", encoding="utf-8") as f:
        def emit(line):
            print(line, file=f)

        emit(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
             f'viewBox="0 0 {width} {height}" font-family="Segoe UI,Microsoft YaHei,sans-serif" '
             'font-size="13" fill="#193446"><rect width="100%" height="100%" fill="white"/>')
        if not rows:
            emit('<text x="16" y="26">候选与所检验集合无交集，请核对注释覆盖。</text>')
        else:
            expected = [row["members"] * result["hits"] / result["background"] for row in rows]
            scale = 305 / max(max(expected), max(row["hits"] for row in rows))
            emit(f'<text x="{left+330}" y="24">命中 / 集合</text><text x="{left+432}" y="24">期望</text>'
                 f'<text x="{left+515}" y="24">BH 校正 P</text>')
            for i, (row, mean) in enumerate(zip(rows, expected)):
                y = 51 + 34 * i
                x = left + mean * scale
                emit(f'<text x="16" y="{y}">{escape(row["term"])}</text>'
                     f'<rect x="{left}" y="{y-11}" width="{row["hits"]*scale:.3f}" height="12" fill="#4e9998"/>'
                     f'<path d="M{x:.3f} {y-15} v20" stroke="#162e43" stroke-width="2"/>'
                     f'<text x="{left+330}" y="{y}">{row["hits"]} / {row["members"]}</text>'
                     f'<text x="{left+432}" y="{y}">{mean:.3g}</text>'
                     f'<text x="{left+515}" y="{y}">{row["p_bh"]:.3g}</text>')
        emit("</svg>")


def qc(table, path):
    """One scale per metric. Distinguish unknown status from zero events."""
    import pandas as pd

    def label(x, y, text, size=13, color="#233949", anchor="start"):
        return (f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" '
                f'text-anchor="{anchor}">{escape(str(text))}</text>')

    left = max(155, max(len(str(s).encode("utf-8")) for s in table.unit)*9 + 24)
    columns = [("kept", "decided", "保留 / 已判"),
               ("flagged_kept" if "flagged_kept" in table else "flagged", "flag_assessed",
                "保留中标记 / 可评" if "flagged_kept" in table else "标记 / 可评"),
               ("droplet_failed", "droplet_assessed", "空液滴未过 / 已检")]
    columns = [c for c in columns if c[1] in table]
    w, h = left + 609 + 135*len(columns), 75 + len(table)*34
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="Segoe UI, Microsoft YaHei, sans-serif">',
           label(14, 26, "文库或分组"), label(left, 26, "细胞数")]
    for j, (_, _, title) in enumerate(columns):
        svg.append(label(left+604+j*135, 26, title))
    for i, row in enumerate(table.itertuples(index=False)):
        y = 61 + i*34
        if not i % 2:
            svg.append(f'<rect x="0" y="{y-20}" width="{w}" height="34" fill="#f1f6f8"/>')
        svg.extend([label(14, y, row.unit), label(left, y, f"{row.cells:,}")])
        for j, (key, denominator, _) in enumerate(columns):
            n = getattr(row, denominator, 0)
            value = f"{getattr(row,key)}/{n}" if n else "—"
            svg.append(label(left+604+j*135, y, value))
    for j, (name, title) in enumerate(zip(("n_counts", "n_genes", "pct_mt"), ("总计数", "检出基因", "线粒体 %"))):
        x = left + 76 + 175*j
        end = table[name+"_p90"].max()
        svg.append(label(x, 26, title))
        if pd.notna(end):
            svg.append(label(x+143, 26, f"{end:,.1f}", 12, "#476377", "end"))
        for i, (a, b, c) in enumerate(table[[name+s for s in ("_p10","_median","_p90")]].values):
            y = 57 + i*34
            if pd.isna(b):
                svg.append(label(x, y+4, "—"))
                continue
            lo, mid, hi = (x+143*t/(end or 1) for t in (a,b,c))
            svg.append(f'<path d="M{lo:.2f} {y} H{hi:.2f}" stroke="#70b6b4" stroke-width="4"/>')
            svg.append(f'<circle cx="{mid:.2f}" cy="{y}" r="4" fill="#18566b"><title>{a:.2f} / {b:.2f} / {c:.2f}</title></circle>')
    path.write_text("\n".join(svg+["</g></svg>"]), encoding="utf-8")


def composition(rows, by, stream):
    """Draw a linear 0–100% bar per sample and type with both counts."""
    multi = len({r["target"] for r in rows}) > 1
    keys = [*by, "target"] if multi else by
    scale = ("Cell types" if multi else rows[0]["target"]) + " / parent cells   (0–100%)"
    labels = [" / ".join(r[c] for c in keys) for r in rows]
    names = " / ".join(keys)
    left = 20 + 14 * max(map(len, [names, *labels]))
    width, height = max(left + 620, left + len(scale) * 14 + 24), 47 + 26 * len(rows)
    print(f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
          f'viewBox="0 0 {width} {height}" font-family="sans-serif" font-size="13" fill="#1f3141">', file=stream)
    print('<rect width="100%" height="100%" fill="white"/>', file=stream)
    print(f'<text x="{left}" y="23">{escape(scale)}</text>', file=stream)
    print(f'<text x="12" y="23">{escape(names)}</text>', file=stream)
    for i, (row, label) in enumerate(zip(rows, labels)):
        y, share = 35 + 26 * i, row["fraction"]
        percent = f"{share:.2%}"
        if 0 < share < 1 and percent in ("0.00%", "100.00%"):
            percent = "<0.01%" if share < 0.5 else ">99.99%"
        print(f'<text x="12" y="{y+12}">{escape(label)}</text>', file=stream)
        print(f'<rect x="{left}" y="{y}" width="360" height="14" fill="#edf1f4"/>', file=stream)
        print(f'<rect x="{left}" y="{y}" width="{360*share:.5f}" height="14" fill="#236d87"/>', file=stream)
        print(f'<text x="{left+373}" y="{y+12}">{escape(percent)}  '
              f'({row["n_target"]} / {row["n_parent"]})</text>', file=stream)
    print('</svg>', file=stream)


def spatial(table, path):
    """Compare observed and mean shuffled pair counts as shares of all graph edges."""
    import pandas as pd

    reasons = {"no_variation": "置换无变化", "missing_type": "缺目标类型", "no_edges": "半径内无边",
               "duplicate_cell_id": "细胞键重复", "missing_input": "输入缺失或标签未定"}
    by_region = "region" in table
    pair = table.iloc[0].type_a, table.iloc[0].type_b
    names, diffs = [], []
    for r in table.itertuples():
        keys = [r.donor, r.section] + ([r.region] if by_region else [])
        names.append(" / ".join("缺失" if pd.isna(k) else str(k) for k in keys))
        diffs.append(100 * (r.observed - r.null_mean) / r.n_edges if r.status == "ok" else None)
    scale = max(1, math.ceil(max((abs(v) for v in diffs if v is not None), default=0)))
    left = max(230, 16 * max(map(len, names)) + 50)
    mid, width, height = left + 187, left + 800, 90 + 40 * len(table)
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'viewBox="0 0 {width} {height}" font-family="Microsoft YaHei, sans-serif" fill="#203345">',
           '<rect width="100%" height="100%" fill="white"/>']

    def label(x, y, value, align="start", size=14):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}">{escape(str(value))}</text>')

    label(24, 26, "供者 / 切片" + (" / 区室" if by_region else ""))
    label(mid, 26, f"{pair[0]} × {pair[1]} 占比差值（百分点）", "middle")
    for offset, name in [(455, "总边数"), (555, "目标边数"), (654, "置换均值"), (772, "单侧 P 值")]:
        label(left + offset, 26, name, "end")
    for x, cap in [(mid - 158, f"−{scale}"), (mid, "0"), (mid + 158, f"+{scale}")]:
        label(x, 47, cap, "middle", 12)
    for i, (r, name, diff) in enumerate(zip(table.itertuples(), names, diffs)):
        y = 73 + 40 * i
        svg.append(f'<path d="M24 {y-20} H{width-24}" stroke="#d6dfe4"/>')
        label(24, y + 5, name)
        if diff is None:
            label(mid, y + 5, "未估计 · " + reasons[r.status], "middle")
            continue
        x = mid + 158 * diff / scale
        svg.append(f'<path d="M{mid} {y-12} v24" stroke="#8d99a0"/>')
        svg.append(f'<path d="M{mid} {y} H{x:.2f}" stroke="#19756f" stroke-width="3"/>')
        svg.append(f'<circle cx="{x:.2f}" cy="{y}" r="5" fill="#19756f"/>')
        for offset, v in [(455, int(r.n_edges)), (555, int(r.observed)),
                          (654, f"{r.null_mean:.2f}"), (772, f"{r.p_upper:.4g}")]:
            label(left + offset, y + 5, v, "end")
    with path.open("x", encoding="utf-8") as out:
        out.write("\n".join(svg + ["</svg>"]))


def differential(x, meta, result, reference, test, out):
    from matplotlib.figure import Figure

    fig = Figure(figsize=(7.1, 2.85), layout="constrained")
    left, right = fig.subplots(1, 2)
    palette = {reference: "#276a90", test: "#bb532c"}
    paired = meta.contrast_design.iloc[0] == "paired"
    if "log2FoldChange" in result:
        if paired:
            for _, pair in meta.groupby("donor"):
                left.plot(pair.PC1, pair.PC2, color="#a6b1ba", lw=.7, zorder=0)
        for group, color in palette.items():
            rows = meta.loc[meta.condition == group]
            left.scatter(rows.PC1, rows.PC2, c=color, label=group)
        left.set(xlabel="PC1", ylabel="PC2")
        left.legend(frameon=False)
        left.margins(.2)
        right.scatter(result.baseMean, result.log2FoldChange, s=6, color="#276a90", alpha=.5)
        right.set(xscale="log", xlabel="Mean normalized count", ylabel=f"log2 fold change ({test} / {reference})")
        right.tick_params(axis="x", which="both", labelrotation=30, labelsize=8)
        right.axhline(0, c="#555555", lw=.7)
    else:
        shown = meta.sort_values(["donor", "contrast_role"]) if paired else meta
        colors = shown.condition.map(palette)
        boxes = left.boxplot(x[shown.index].to_numpy(), tick_labels=shown.donor, patch_artist=True)
        for box, color in zip(boxes["boxes"], colors):
            box.set_facecolor(color)
        from matplotlib.patches import Patch
        left.legend(handles=[Patch(color=c, label=g) for g, c in palette.items()], frameon=False, ncols=2)
        left.margins(y=.18)
        left.tick_params(axis="x", rotation=60)
        left.set(ylabel="log2 intensity")
        right.scatter(result.ave_expr, result.residual_sd, s=6, color="#276a90", alpha=.5)
        right.set(xlabel="Mean log2 intensity", ylabel="Residual SD")
    fig.savefig(out)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("kind", choices=["ora", "qc", "composition", "spatial", "de"])
    p.add_argument("source", type=Path, help="Single-list JSON, grouped TSV, or a DE result directory")
    p.add_argument("--out", type=Path, required=True, help="New SVG, or PDF for de")
    p.add_argument("--matrix", type=Path, help="Original log2 intensity CSV for protein boxplots")
    p.add_argument("--limit", type=int, help="Number of ORA terms with hits to show")
    a = p.parse_args()
    if a.out.exists() or a.out.suffix.lower() != (".pdf" if a.kind == "de" else ".svg"):
        p.error("请指定新文件。差异诊断用 PDF，其他诊断用 SVG")
    if a.limit is not None and (a.kind != "ora" or a.limit < 1):
        p.error("--limit 只用于 ORA 绘图，须为正整数")
    if a.kind == "ora":
        return ora_bars(json.loads(a.source.read_text(encoding="utf-8-sig")), a.out, a.limit)
    if a.kind == "composition":
        with a.source.open(encoding="utf-8-sig", newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        by = [k for k in rows[0] if k not in ("target", "fraction", "n_parent", "n_target")]
        for row in rows:
            row["fraction"] = float(row["fraction"])
        with a.out.open("x", encoding="utf-8") as stream:
            return composition(rows, by, stream)

    import pandas as pd
    if a.kind == "de":
        meta = pd.read_csv(a.source / "samples.csv", dtype=str, keep_default_na=False)
        meta = meta.set_index(meta.columns[0])
        result = pd.read_csv(a.source / "results.csv", index_col=0)
        roles = meta.groupby("contrast_role").condition.first()
        x = None
        if "log2FoldChange" in result:
            meta[["PC1", "PC2"]] = meta[["PC1", "PC2"]].astype(float)
        elif a.matrix is None:
            p.error("蛋白箱线图需要原始 --matrix")
        else:
            x = pd.read_csv(a.matrix, index_col=0).loc[:, meta.index]
        from matplotlib import rc_context
        from scripts.figure_panels import paper_style
        with rc_context(paper_style()):
            return differential(x, meta, result, roles["reference"], roles["test"], a.out)
    data = pd.read_csv(a.source, sep="\t", dtype={k: str for k in ("donor", "section", "region", "unit")},
                       keep_default_na=False, na_values=["", "NA"])
    if a.kind == "qc":
        qc(data, a.out)
    else:
        spatial(data, a.out)


if __name__ == "__main__":
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
    main()
