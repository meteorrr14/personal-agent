"""Compare marker detection inside and outside each cluster within the same unit.

Inspired by ning2978/codex-omics-skills, sc-marker-annotation. Use one species
and one measured panel per input. Verify raw counts before running.
"""
import argparse
import sys
from pathlib import Path


def collect(path, unit, cluster, positive, competing=(), layer="counts"):
    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd

    genes = [*positive, *competing]
    if len(set(genes)) != len(genes):
        raise ValueError("正向和竞争标记须唯一且互不重叠")
    with h5py.File(path, "r") as f:
        obs = ad.io.read_elem(f["obs"])[[unit, cluster]]
        var = ad.io.read_elem(f["var"]).index
        if not obs.index.is_unique or not var.is_unique:
            raise ValueError("请先对齐重复的细胞或基因 ID")
        if unit == cluster or obs.empty or obs.isna().any().any() or obs.eq("").any().any():
            raise ValueError("单位和簇须为两个不同且无缺失的列")
        if layer not in f["layers"]:
            raise ValueError(f"未找到原始计数层 {layer}，不会用 X 代替")
        matrix = f["layers"][layer]
        if isinstance(matrix, h5py.Group):
            matrix = ad.io.sparse_dataset(matrix)
        # Slice by the efficient axis. Never materialize the full expression matrix.
        cols = np.flatnonzero(var.isin(genes))
        codes, pairs = pd.factorize(pd.MultiIndex.from_frame(obs))
        seen = np.zeros((len(pairs), len(cols)), dtype=np.int64)
        hits = np.zeros_like(seen)
        csc = getattr(matrix, "format", None) == "csc"
        step = len(obs) if csc else 8192
        for i in range(0, len(obs) if len(cols) else 0, step):
            rows = slice(i, i + step)
            if isinstance(matrix, h5py.Dataset):
                values = matrix[rows, cols]
            else:
                values = (matrix[:, cols] if csc else matrix[rows][:, cols]).toarray()
            valid = ~np.isnan(values)
            observed = values[valid]
            if not np.isfinite(observed).all() or (observed < 0).any() or (observed != np.floor(observed)).any():
                raise ValueError(f"{layer} 中标记值须为非负整数或缺测")
            np.add.at(seen, codes[rows], valid)
            np.add.at(hits, codes[rows], values > 0)

    # A unit with only one cluster has no matched background.
    groups, units = pd.factorize(pairs.get_level_values(0))
    inside = np.column_stack((np.bincount(codes), seen, hits))
    totals = np.zeros((len(units), inside.shape[1]), dtype=np.int64)
    np.add.at(totals, groups, inside)
    outside = totals[groups] - inside
    positions = dict(zip(var[cols], range(len(cols))))
    results = []
    for k, (sample, label) in enumerate(pairs):
        for gene in genes:
            row = dict(unit=sample, cluster=label, gene=gene,
                       role="positive" if gene in positive else "competing")
            j = positions.get(gene)
            for side, counts in [("in", inside[k]), ("out", outside[k])]:
                row["cells_" + side] = counts[0]
                n = counts[1 + j] if j is not None else 0
                row["measured_" + side] = n
                row["fraction_" + side] = counts[1 + len(cols) + j] / n if n else None
            results.append(row)
    return pd.DataFrame(results)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--unit", required=True, help="obs column for donor, animal or sample")
    parser.add_argument("--cluster", required=True, help="obs column for clusters")
    parser.add_argument("--positive", nargs="+", required=True, help="Exact var_names")
    parser.add_argument("--competing", nargs="+", default=[], help="Exact var_names")
    parser.add_argument("--layer", default="counts", help="Verified original counts layer")
    parser.add_argument("--out", type=Path, help="New TSV file (default stdout)")
    args = vars(parser.parse_args())
    out = args.pop("out")
    try:
        table = collect(**args)
        table.to_csv(out or sys.stdout, sep="\t", index=False, na_rep="NA", mode="x",
                     float_format="%.8g", lineterminator="\n")
    except (ImportError, OSError, KeyError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
