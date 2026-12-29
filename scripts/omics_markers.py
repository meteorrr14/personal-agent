"""Compare marker detection within each unit or count co-detection in the same cells.

Inspired by ning2978/codex-omics-skills, sc-marker-annotation. Use one species
and one measured panel per input. Verify raw counts before running.
"""
import argparse
import sys
from pathlib import Path


def collect(path, unit, cluster, positive=(), competing=(), layer="counts", pair=(),
            dot_values=False):
    import anndata as ad
    import h5py
    import numpy as np
    import pandas as pd

    if pair:
        if len(pair) != 2 or pair[0] == pair[1] or positive or competing or dot_values:
            raise ValueError("--pair 只接受两个不同标记，单独使用")
    elif not positive:
        raise ValueError("请指定 --positive 或 --pair")
    genes = list(pair) if pair else [*positive, *competing]
    if len(set(genes)) != len(genes):
        raise ValueError("正向和竞争标记须唯一且互不重叠")
    units = [unit] if isinstance(unit, str) else list(unit)
    keys = [*units, cluster]
    if not units or len(set(keys)) != len(keys):
        raise ValueError("单位和簇须用不同的列")
    with h5py.File(path, "r") as f:
        obs = ad.io.read_elem(f["obs"])[keys]
        for key in keys:
            obs[key] = obs[key].map(lambda v: v.strip() if isinstance(v, str) else v)
        var = ad.io.read_elem(f["var"]).index
        if not obs.index.is_unique or not var.is_unique:
            raise ValueError("请先对齐重复的细胞或基因 ID")
        if obs.empty or obs.isna().any().any() or obs.eq("").any().any():
            raise ValueError("单位和簇不能有缺失值")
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
            if dot_values:
                color = np.zeros_like(seen, dtype=np.float64)
        csc = getattr(matrix, "format", None) == "csc"
        if dot_values and len(cols):
            # Accumulate full library sizes in blocks, including non-marker genes.
            library = np.zeros(len(obs))
            width = 1024 if isinstance(matrix, h5py.Dataset) else 8192
            axis_length = len(var) if csc else len(obs)
            for i in range(0, axis_length, width):
                block = matrix[:, i:i + width] if csc else matrix[i:i + width]
                data = block if isinstance(block, np.ndarray) else block.data
                if not np.isfinite(data).all() or (data < 0).any() or (data != np.floor(data)).any():
                    raise ValueError("点图颜色需要全基因原始计数，不能为空或含非整数")
                sums = np.asarray(block.sum(axis=1, dtype=np.float64)).ravel()
                if csc:
                    library += sums
                else:
                    library[i:i + width] = sums
            if (library == 0).any():
                raise ValueError("归一化前须去除零文库")
        step = len(obs) if csc else 8192
        for i in range(0, len(obs) if len(cols) else 0, step):
            rows = slice(i, i + step)
            if isinstance(matrix, h5py.Dataset):
                values = matrix[rows, cols]
            else:
                values = (matrix[:, cols] if csc else matrix[rows][:, cols]).toarray()
            valid = ~np.isnan(values)
            if not dot_values:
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
                if dot_values:
                    logs = np.log1p(values * (1e4 / library[rows, None]))
                    np.add.at(color, codes[rows], logs)

    # Keep each component of a longitudinal sample key in its own column.
    labels = pairs.to_frame(index=False)
    labels.columns = ["unit", "cluster"] if len(units) == 1 else [*units, "cluster"]
    if not labels.columns.is_unique:
        raise ValueError("多列单位不能使用输出列名 cluster")
    if pair:
        n = joint.sum(axis=1)
        neither, only_a, only_b, both = joint.T
        return labels.join(pd.DataFrame(dict(
            gene_a=pair[0], gene_b=pair[1], cells=np.bincount(codes), measured_both=n,
            neither=neither, a_only=only_a, b_only=only_b, both=both,
            fraction_both=both / np.where(n, n, np.nan),
        )))

    # A unit with only one cluster has no matched background.
    groups, distinct = pd.factorize(pairs.droplevel(-1))
    inside = np.column_stack((np.bincount(codes), seen, hits))
    totals = np.zeros((len(distinct), inside.shape[1]), dtype=np.int64)
    np.add.at(totals, groups, inside)
    outside = totals[groups] - inside
    positions = dict(zip(var[cols], range(len(cols))))
    results = []
    for k in range(len(pairs)):
        for gene in genes:
            row = dict(gene=gene, role="positive" if gene in positive else "competing")
            j = positions.get(gene)
            for side, counts in [("in", inside[k]), ("out", outside[k])]:
                row["cells_" + side] = counts[0]
                n = counts[1 + j] if j is not None else 0
                row["measured_" + side] = n
                row["fraction_" + side] = counts[1 + len(cols) + j] / n if n else None
            if dot_values:
                row["mean_log1p_10k"] = color[k, j] / seen[k, j] if j is not None else None
            results.append(row)
    expanded = labels.loc[labels.index.repeat(len(genes))].reset_index(drop=True)
    return expanded.join(pd.DataFrame(results))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("path", type=Path)
    parser.add_argument("--unit", nargs="+", required=True, help="分组列，如 donor 或 donor condition")
    parser.add_argument("--cluster", required=True, help="obs column for clusters")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--positive", nargs="+", default=[], help="Exact var_names")
    mode.add_argument("--pair", nargs=2, metavar=("A", "B"), help="按单位与簇统计两个标记的同细胞共检出")
    parser.add_argument("--competing", nargs="+", default=[], help="Exact var_names")
    parser.add_argument("--layer", default="counts", help="Verified original counts layer")
    parser.add_argument("--dot-values", action="store_true",
                        help="Include group mean of log1p(counts per 10,000); needs all genes")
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
