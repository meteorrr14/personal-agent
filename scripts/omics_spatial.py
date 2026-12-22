"""Test one undirected cell-type pair on a fixed radius graph per donor and section.

Input TSV: donor, section, cell_id, x_um, y_um, cell_type and optionally region.
All labeled cells are exchangeable within the section or within each region.
Region boundaries constrain shuffling only. The graph keeps cross-region edges.
Blank, Unknown or Unassigned labels leave that section untested.
"""
import argparse
import math
from pathlib import Path


def analyze(path, pair, radius_um, permutations=999, seed=42, within_region=False):
    import numpy as np
    import pandas as pd
    from scipy.spatial import cKDTree

    if len(set(pair)) != 2 or not all(t.strip() for t in pair):
        raise ValueError("--pair 需要两个不同的细胞类型")
    if not math.isfinite(radius_um) or radius_um <= 0 or permutations < 1:
        raise ValueError("半径须为有限正数，置换次数至少为 1")
    columns = ["donor", "section", "cell_id", "x_um", "y_um", "cell_type"]
    if within_region:
        columns.append("region")
    cells = pd.read_csv(path, sep="\t", usecols=columns, dtype=str)
    if cells.empty:
        raise ValueError("需要至少一个细胞")
    for name in columns:
        cells[name] = cells[name].str.strip().replace("", None)
    rng = np.random.default_rng(seed)
    rows = []
    for (donor, section), group in cells.groupby(["donor", "section"], sort=False, dropna=False):
        row = dict(donor=donor, section=section, n_cells=len(group), n_edges=None,
                   observed=None, null_mean=None, p_upper=None, status="ok")
        rows.append(row)
        xy = group[["x_um", "y_um"]].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        unknown = group.cell_type.str.casefold().isin(["unknown", "unassigned", "未知", "未注释"])
        if group.isna().any().any() or unknown.any() or not np.isfinite(xy).all():
            row["status"] = "missing_input"
            continue
        if group.cell_id.duplicated().any():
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

        blocks = group.groupby("region").indices.values() if within_region else [slice(None)]
        shuffled = labels.copy()
        null = np.empty(permutations, dtype=int)
        for i in range(permutations):
            for block in blocks:
                shuffled[block] = rng.permutation(labels[block])
            null[i] = cross_edges(shuffled)
        row["null_mean"] = null.mean()
        if np.all(null == observed):
            row["status"] = "no_variation"
        else:
            row["p_upper"] = (1 + np.count_nonzero(null >= observed)) / (permutations + 1)
    return pd.DataFrame(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--pair", nargs=2, required=True)
    parser.add_argument("--radius-um", type=float, required=True)
    parser.add_argument("--within-region", action="store_true")
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--out", type=Path, required=True, help="New TSV file")
    args = parser.parse_args()
    try:
        table = analyze(args.input, args.pair, args.radius_um, args.permutations,
                        args.seed, args.within_region)
        table.to_csv(args.out, sep="\t", index=False, mode="x")
    except (ImportError, OSError, ValueError) as exc:
        parser.error(str(exc))
    skipped = table.p_upper.isna().sum()
    print(f"{len(table)} 张切片，{skipped} 张未估计 p 值，原因见 status。结果只描述各切片内邻域。")


if __name__ == "__main__":
    main()
