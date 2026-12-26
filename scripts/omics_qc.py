"""Summarize original H5AD counts or existing per-cell QC metrics. No filtering."""
import argparse
from html import escape
from pathlib import Path

METRICS = ("n_counts", "n_genes", "pct_mt")


def measure(path, layer=None, symbol=None):
    import anndata as ad
    import numpy as np
    from scipy import sparse

    a = ad.read_h5ad(path)
    if not a.var_names.is_unique:
        raise ValueError("请先核对重复基因 ID")
    if layer is not None and layer not in a.layers:
        raise ValueError(f"未找到 {layer}，不会用 X 替换")
    x = a.layers[layer] if layer is not None else a.X
    if x is None:
        raise ValueError("缺少计数矩阵")
    vals = x.data if sparse.issparse(x) else x
    if not np.isfinite(vals).all() or (vals < 0).any() or (vals != np.floor(vals)).any():
        raise ValueError("计数须为非负整数，不能用标准化表达或缺测值")
    if sparse.issparse(x):
        x = x.tocsr()
        x.sum_duplicates()
        x.eliminate_zeros()
        detected = np.diff(x.indptr)
    else:
        detected = np.count_nonzero(x, axis=1)
    counts = np.asarray(x.sum(axis=1, dtype=np.int64)).ravel()
    names = a.var[symbol].astype("string").fillna("") if symbol else a.var_names
    mt = np.asarray(names.str.upper().str.startswith("MT-"), dtype=bool)
    pct = np.full(len(counts), np.nan)
    if mt.any():
        m = np.asarray(x[:, mt].sum(axis=1, dtype=np.int64)).ravel()
        np.divide(100.0 * m, counts, out=pct, where=counts > 0)
    t = a.obs.copy()
    t["cell_id"] = a.obs_names
    t["n_counts"], t["n_genes"], t["pct_mt"] = counts, detected, pct
    return t


def prepare(table, unit, keep=None, flag=None, droplet_pass=None):
    import numpy as np
    import pandas as pd

    ids = table[[unit, "cell_id"]]
    if unit == "cell_id" or ids.empty or ids.isna().any().any() or ids.eq("").any().any() or ids.duplicated().any():
        raise ValueError("需要非空且唯一的文库与细胞键")
    cells = ids.copy().rename(columns={unit: "unit"})
    for name in METRICS:
        cells[name] = pd.to_numeric(table[name], errors="raise")
    vals = cells[["n_counts", "n_genes"]].to_numpy(dtype=float)
    if (not np.isfinite(vals).all() or (vals < 0).any() or (vals != np.floor(vals)).any()
            or (vals[:, 0] < vals[:, 1]).any()):
        raise ValueError("总计数和检出基因数应为非负整数，总计数不能小于检出基因数")
    if not cells.pct_mt.dropna().between(0, 100).all():
        raise ValueError("pct_mt 使用 0 到 100 的百分数")
    cells.loc[cells.n_counts == 0, "pct_mt"] = np.nan
    for name, col in (("keep", keep), ("flag", flag), ("droplet_pass", droplet_pass)):
        if col:
            raw = table[col].astype("string").str.strip().str.lower()
            parsed = raw.map({"true": True, "1": True, "1.0": True, "false": False, "0": False, "0.0": False})
            if (parsed.isna() & ~raw.fillna("").isin(["", "na"])).any():
                raise ValueError(f"{col} 仅接受布尔值、1/0、NA 或空白")
            cells[name] = parsed.astype("boolean")
    return cells


def summarize(cells):
    groups = cells.groupby("unit", sort=False, observed=True)
    out = groups.size().to_frame("cells")
    out["mt_measured"] = groups.pct_mt.count()
    for name in METRICS:
        out[[name + s for s in ("_p10", "_median", "_p90")]] = groups[name].quantile([.1, .5, .9]).unstack()
    if "keep" in cells:
        out["decided"] = groups.keep.count()
        out["kept"] = groups.keep.sum(min_count=1)
        out["excluded"] = out.decided - out.kept
        out["undecided"] = out.cells - out.decided
    if "flag" in cells:
        flags = cells.flag.where(cells.keep) if "keep" in cells else cells.flag
        grouped = flags.groupby(cells.unit, observed=True)
        out["flagged_kept" if "keep" in cells else "flagged"] = grouped.sum(min_count=1)
        out["flag_assessed"] = grouped.count()
    if "droplet_pass" in cells:
        out["droplet_assessed"] = groups.droplet_pass.count()
        out["droplet_failed"] = out.droplet_assessed - groups.droplet_pass.sum(min_count=1)
    return out.reset_index()


def plot(table, path):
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
    w, h = left + 609 + 135*len(columns), 135 + len(table)*34
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}">',
           '<rect width="100%" height="100%" fill="white"/>',
           '<g font-family="Segoe UI, Microsoft YaHei, sans-serif">',
           label(14, 28, "各组细胞质量", 20),
           label(14, 53, "线段为 P10–P90，圆点为中位数。每列从 0 起，右端为该列最大 P90。— 表示未提供或不可评。", 13),
           label(14, 86, "文库或分组"), label(left, 86, "细胞数")]
    for j, (_, _, title) in enumerate(columns):
        svg.append(label(left+604+j*135, 86, title))
    for i, row in enumerate(table.itertuples(index=False)):
        y = 121 + i*34
        if not i % 2:
            svg.append(f'<rect x="0" y="{y-20}" width="{w}" height="34" fill="#f1f6f8"/>')
        svg.extend([label(14, y, row.unit), label(left, y, f"{row.cells:,}")])
        for j, (key, denominator, _) in enumerate(columns):
            n = getattr(row, denominator, 0)
            value = f"{getattr(row,key)}/{n}" if n else "—"
            svg.append(label(left+604+j*135, y, value))
    for j, (name, title) in enumerate(zip(METRICS, ("总计数", "检出基因", "线粒体 %"))):
        x = left + 76 + 175*j
        end = table[name+"_p90"].max()
        svg.append(label(x, 86, title))
        if pd.notna(end):
            svg.append(label(x+143, 86, f"{end:,.1f}", 12, "#476377", "end"))
        for i, (a, b, c) in enumerate(table[[name+s for s in ("_p10","_median","_p90")]].values):
            y = 117 + i*34
            if pd.isna(b):
                svg.append(label(x, y+4, "—"))
                continue
            lo, mid, hi = (x+143*t/(end or 1) for t in (a,b,c))
            svg.append(f'<path d="M{lo:.2f} {y} H{hi:.2f}" stroke="#70b6b4" stroke-width="4"/>')
            svg.append(f'<circle cx="{mid:.2f}" cy="{y}" r="4" fill="#18566b"><title>{a:.2f} / {b:.2f} / {c:.2f}</title></circle>')
    path.write_text("\n".join(svg+["</g></svg>"]), encoding="utf-8")


def main():
    import pandas as pd

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("path", type=Path)
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--layer")
    source.add_argument("--use-x", action="store_true", help="Use X only after confirming raw counts")
    source.add_argument("--metrics", action="store_true", help="Input is a TSV of previously computed metrics")
    p.add_argument("--unit", required=True)
    p.add_argument("--symbol", help="Gene symbol column in var, default var_names")
    p.add_argument("--keep", help="Existing retention decision column")
    p.add_argument("--flag", help="Quality flag independent of retention")
    p.add_argument("--droplet-pass", help="Pass column, blank for unevaluated barcodes")
    p.add_argument("--outdir", type=Path, required=True, help="New directory")
    a = p.parse_args()
    try:
        if a.metrics:
            if a.symbol:
                p.error("--symbol 仅用于 H5AD 的 var 列")
            table = pd.read_csv(a.path, sep="\t", dtype=str, keep_default_na=False, na_values=["", "NA"])
        else:
            table = measure(a.path, a.layer, a.symbol)
        cells = prepare(table, a.unit, a.keep, a.flag, a.droplet_pass)
        groups = summarize(cells)
        a.outdir.mkdir(parents=True, exist_ok=False)
        for filename, data in [("cells.tsv", cells), ("groups.tsv", groups)]:
            data.to_csv(a.outdir/filename, sep="\t", index=False, na_rep="NA", float_format="%.10g")
        plot(groups, a.outdir/"qc.svg")
    except (KeyError, ValueError, OSError, ImportError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
