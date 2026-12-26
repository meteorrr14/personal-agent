"""Test one undirected cell-type pair on a fixed radius graph per donor and section.

Input TSV: donor, section, cell_id, x_um, y_um, cell_type and optionally region.
All labeled cells are exchangeable within the section or within each region.
--within-region restricts shuffling and keeps cross-region edges.
--by-region makes a separate graph and test per region, without cross-region edges.
Blank, Unknown or Unassigned labels leave that section untested.
"""
import argparse
from html import escape
import math
from pathlib import Path


def analyze(path, pair, radius_um, permutations=999, seed=42, within_region=False, by_region=False):
    import numpy as np
    import pandas as pd
    from scipy.spatial import cKDTree

    if len(pair) != 2 or len(set(pair)) != 2 or not all(t.strip() for t in pair):
        raise ValueError("--pair 需要两个不同的细胞类型")
    if not math.isfinite(radius_um) or radius_um <= 0 or permutations < 1:
        raise ValueError("半径须为有限正数，置换次数至少为 1")
    if within_region and by_region:
        raise ValueError("区内置换与逐区建图只能选一种")
    columns = ["donor", "section", "cell_id", "x_um", "y_um", "cell_type"]
    if within_region or by_region:
        columns.append("region")
    cells = pd.read_csv(path, sep="\t", usecols=columns, dtype=str)
    if cells.empty:
        raise ValueError("需要至少一个细胞")
    for name in columns:
        cells[name] = cells[name].str.strip().replace("", None)
    rng = np.random.default_rng(seed)
    rows = []
    groups = ["donor", "section"] + (["region"] if by_region else [])
    mode = "by_region" if by_region else "within_region" if within_region else "section"
    # A single cell recorded in two regions must not count twice.
    cells["duplicate"] = cells.duplicated(["donor", "section", "cell_id"], keep=False)
    for keys, group in cells.groupby(groups, sort=False, dropna=False):
        row = dict(zip(groups, keys), n_cells=len(group), n_edges=None,
                   observed=None, null_mean=None, p_upper=None, status="ok",
                   type_a=pair[0], type_b=pair[1], radius_um=radius_um,
                   mode=mode, seed=seed, n_draws=0, n_ge=None)
        rows.append(row)
        xy = group[["x_um", "y_um"]].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        unknown = group.cell_type.str.casefold().isin(["unknown", "unassigned", "未知", "未注释"])
        if group.isna().any().any() or unknown.any() or not np.isfinite(xy).all():
            row["status"] = "missing_input"
            continue
        if group.duplicate.any():
            row["status"] = "duplicate_cell_id"
            continue

        # query_pairs returns each unordered edge once, excluding self-links.
        u, v = cKDTree(xy).query_pairs(radius_um, output_type="ndarray").T
        row["n_edges"] = len(u)
        types = group.cell_type.to_numpy()
        labels = np.select([types == t for t in pair], [1, 2], default=0)

        def cross_edges(values):
            # The two target labels are 1 and 2. Other types occupy nodes too.
            return np.count_nonzero(values[u] * values[v] == 2)

        observed = row["observed"] = cross_edges(labels)
        if any(t not in types for t in pair):
            row["status"] = "missing_type"
            continue
        if not len(u):
            row["status"] = "no_edges"
            continue

        blocks = [slice(None)]
        if within_region:
            # A homogeneous block cannot change the target count, even across regions.
            blocks = [b for b in group.groupby("region").indices.values()
                      if np.any(labels[b] != labels[b[0]])]
            if not blocks:
                row.update(null_mean=observed, status="no_variation")
                continue
        shuffled = labels.copy()
        null = np.empty(permutations, dtype=int)
        for i in range(permutations):
            for block in blocks:
                shuffled[block] = rng.permutation(labels[block])
            null[i] = cross_edges(shuffled)
        row["null_mean"] = null.mean()
        row["n_draws"] = len(null)
        row["n_ge"] = int(np.count_nonzero(null >= observed))
        if np.all(null == observed):
            row["status"] = "no_variation"
        else:
            row["p_upper"] = (1 + row["n_ge"]) / (permutations + 1)
    return pd.DataFrame(rows)


def plot(table, path, pair, radius_um, permutations, seed, within_region=False):
    """Compare observed and mean shuffled pair counts as shares of all graph edges."""
    import pandas as pd

    reasons = {"no_variation": "置换无变化", "missing_type": "缺目标类型", "no_edges": "半径内无边",
               "duplicate_cell_id": "细胞键重复", "missing_input": "输入缺失或标签未定"}
    by_region = "region" in table
    scope = ("各区独立建图" if by_region else
             "区内置换，保留跨区边" if within_region else "整片置换")
    names, diffs = [], []
    for r in table.itertuples():
        keys = [r.donor, r.section] + ([r.region] if by_region else [])
        names.append(" / ".join("缺失" if pd.isna(k) else str(k) for k in keys))
        diffs.append(100 * (r.observed - r.null_mean) / r.n_edges if r.status == "ok" else None)
    scale = max(1, math.ceil(max((abs(v) for v in diffs if v is not None), default=0)))
    left = max(230, 16 * max(map(len, names)) + 50)
    mid, width, height = left + 187, left + 800, 158 + 40 * len(table)
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'viewBox="0 0 {width} {height}" font-family="Microsoft YaHei, sans-serif" fill="#203345">',
           '<rect width="100%" height="100%" fill="white"/>']

    def label(x, y, value, align="start", size=14):
        svg.append(f'<text x="{x}" y="{y}" text-anchor="{align}" font-size="{size}">{escape(str(value))}</text>')

    label(24, 32, f"{pair[0]} × {pair[1]}   邻域诊断   ·   半径 {radius_um:g} µm", size=20)
    label(24, 58, f"{scope}   ·   {permutations} 次置换   ·   种子 {seed}   ·   差值为目标类型对占全部邻边的比例减去置换均值")
    label(24, 94, "供者 / 切片" + (" / 区室" if by_region else ""))
    label(mid, 94, "占比差值（百分点）", "middle")
    for offset, name in [(455, "总边数"), (555, "目标边数"), (654, "置换均值"), (772, "单侧 P 值")]:
        label(left + offset, 94, name, "end")
    for x, cap in [(mid - 158, f"−{scale}"), (mid, "0"), (mid + 158, f"+{scale}")]:
        label(x, 115, cap, "middle", 12)
    for i, (r, name, diff) in enumerate(zip(table.itertuples(), names, diffs)):
        y = 141 + 40 * i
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


def moran_section(points, radius, permutations=999, seed=42):
    """One slice, one continuous feature; upper-tail permutations, row-normalized weights."""
    import numpy as np
    from scipy.spatial import cKDTree
    from scipy.sparse import csr_matrix
    from scipy.sparse.csgraph import connected_components

    if (points.empty or not points.cell_id.is_unique or points.cell_id.isna().any()
            or points[["donor", "section"]].isna().any().any()
            or len(points[["donor", "section"]].drop_duplicates()) != 1):
        raise ValueError("Supply unique IDs for one donor and one section")
    xy = points[["x", "y"]].to_numpy(float)
    z = points["value"].to_numpy(float)
    if (not np.isfinite(xy).all() or not np.isfinite(z).all()
            or not np.isfinite(radius) or radius <= 0 or permutations < 1):
        raise ValueError("Need finite data, a positive radius and permutations")
    u, v = cKDTree(xy).query_pairs(radius, output_type="ndarray").T
    # Trim isolates before centering. Keep the original coordinates and radius unit.
    keep = np.zeros(len(z), bool)
    keep[u] = keep[v] = True
    n = int(keep.sum())
    if n < 3 or len(u) == n * (n - 1) // 2:
        raise ValueError("Radius gives too few connected points or a complete graph")
    ix = np.cumsum(keep) - 1
    i, j = ix[np.r_[u, v]], ix[np.r_[v, u]]
    w = csr_matrix((1 / np.bincount(i)[i], (i, j)), shape=(n, n))
    parts = connected_components(w, directed=False, return_labels=False)
    z = z[keep] - z[keep].mean()
    ss = z @ z
    if ss == 0:
        raise ValueError("No variation on the connected points")
    observed = z @ (w @ z) / ss
    rng = np.random.default_rng(seed)
    ge = 0
    for _ in range(permutations):
        shuffled = rng.permutation(z)
        ge += int(shuffled @ (w @ shuffled) / ss >= observed)
    return dict(n=n, isolated=len(keep)-n, edges=len(u), components=int(parts), moran_i=float(observed),
                p_upper=(1+ge)/(1+permutations), radius=radius, permutations=permutations, seed=seed)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--pair", nargs=2, required=True)
    parser.add_argument("--radius-um", type=float, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--within-region", action="store_true")
    mode.add_argument("--by-region", action="store_true")
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out", type=Path, required=True, help="New TSV file")
    parser.add_argument("--plot", type=Path, help="Optional new diagnostic SVG")
    args = parser.parse_args()
    try:
        if args.plot and (args.plot == args.out or args.plot.exists() or args.plot.suffix.lower() != ".svg"):
            raise ValueError("--plot 需要独立的新 SVG 路径")
        table = analyze(args.input, args.pair, args.radius_um, args.permutations,
                        args.seed, args.within_region, args.by_region)
        table.to_csv(args.out, sep="\t", index=False, mode="x")
        if args.plot:
            plot(table, args.plot, args.pair, args.radius_um, args.permutations, args.seed, args.within_region)
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))
    skipped = table.p_upper.isna().sum()
    print(f"{len(table)} 个{'区室' if args.by_region else '切片'}，{skipped} 个未估计 p 值，原因见 status。")


if __name__ == "__main__":
    main()
