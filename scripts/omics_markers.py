"""Compare marker detection within each unit or count co-detection in the same cells.

Inspired by ning2978/codex-omics-skills, sc-marker-annotation. Use one species
and one measured panel per input. Verify raw counts before running.
"""
import argparse
import sys
from pathlib import Path


def collect(path, unit, cluster, positive=(), competing=(), layer="counts", pair=()):
    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd

    if pair:
        if len(pair) != 2 or pair[0] == pair[1] or positive or competing:
            raise ValueError("--pair 只接受两个不同标记，单独使用")
    elif not positive:
        raise ValueError("请指定 --positive 或 --pair")
    genes = list(pair) if pair else [*positive, *competing]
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
        if pair:
            joint = np.zeros((len(pairs), 4), dtype=np.int64)
            if len(cols) == 2:
                a, b = var[cols].get_indexer(pair)
        else:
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
            if pair:
                # Count neither, A alone, B alone and both on the same measured cells.
                if len(cols) == 2:
                    ok = valid.all(axis=1)
                    state = (values[ok, a] > 0) + 2 * (values[ok, b] > 0)
                    np.add.at(joint, (codes[rows][ok], state), 1)
            else:
                np.add.at(seen, codes[rows], valid)
                np.add.at(hits, codes[rows], values > 0)

    if pair:
        n = joint.sum(axis=1)
        neither, only_a, only_b, both = joint.T
        return pd.DataFrame(dict(
            unit=pairs.get_level_values(0), cluster=pairs.get_level_values(1),
            gene_a=pair[0], gene_b=pair[1], cells=np.bincount(codes), measured_both=n,
            neither=neither, a_only=only_a, b_only=only_b, both=both,
            fraction_both=both / np.where(n, n, np.nan),
        ))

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
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--positive", nargs="+", default=[], help="Exact var_names")
    mode.add_argument("--pair", nargs=2, metavar=("A", "B"), help="按单位与簇统计两个标记的同细胞共检出")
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
