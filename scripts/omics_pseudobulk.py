"""Sum raw AnnData counts by donor, cell type and optional extra grouping columns.

Adapted from K-Dense Inc.'s scanpy/scripts/pseudobulk.py and _common.py.
See LICENSE-K-Dense.txt. This version uses a sparse group matrix instead of Scanpy.
"""
import argparse
from pathlib import Path


def aggregate_counts(adata, by, layer="counts", metadata=(), min_cells=1):
    """Return genes × groups and aligned group metadata without changing adata."""
    import numpy as np
    import pandas as pd
    from scipy import sparse

    if len(by) < 2 or len(set(by)) != len(by) or min_cells < 1:
        raise ValueError("--by 需要供者和细胞类型等不重复的列，--min-cells 需要正整数")
    cols = list(dict.fromkeys([*by, *metadata]))
    if {"pseudobulk_id", "n_cells"}.intersection(cols):
        raise ValueError("pseudobulk_id 和 n_cells 是汇总表的保留列名")
    obs = pd.DataFrame(index=adata.obs_names)
    for key in cols:
        if key not in adata.obs:
            raise ValueError(f"obs 列 {key} 不存在")
        # Normalize before counting cells, so a stray space cannot split a donor below min_cells.
        obs[key] = adata.obs[key].map(lambda v: v.strip() if isinstance(v, str) else v)
        if obs[key].isna().any() or (obs[key] == "").any():
            raise ValueError(f"obs 列 {key} 不存在或含空值")
    if not adata.obs_names.is_unique:
        raise ValueError("细胞标识重复，请先按文库与条码核对唯一细胞键")
    if not adata.var_names.is_unique:
        raise ValueError("基因标识重复，请先核对 var_names")
    if layer is not None and layer not in adata.layers:
        raise ValueError(f"找不到原始计数层 {layer}，请指定正确的 --layer")
    matrix = adata.X if layer is None else adata.layers[layer]
    if matrix is None or min(matrix.shape) == 0:
        raise ValueError("计数矩阵不能为空")
    values = matrix.data if sparse.issparse(matrix) else np.asarray(matrix)
    if (not np.isfinite(values).all() or (values < 0).any()
            or (values.dtype.kind == "f" and not np.equal(values, np.floor(values)).all())):
        raise ValueError("原始计数必须是有限的非负整数")

    # A tuple key keeps ('a_b', 'c') distinct from ('a', 'b_c').
    codes, labels = pd.factorize(pd.MultiIndex.from_frame(obs[list(by)]), sort=False)
    groups = obs.groupby(codes, sort=True)
    for key in metadata:
        if (groups[key].nunique() > 1).any():
            raise ValueError(f"同组内 {key} 不一致，请核对元数据或将该列加入 --by")
    meta = groups.first()
    meta["n_cells"] = groups.size()
    keep = meta["n_cells"].to_numpy() >= min_cells
    if not keep.any():
        raise ValueError("没有分组达到 --min-cells")
    meta.index = pd.Index([f"pb{i:06d}" for i in meta.index], name="pseudobulk_id")
    meta = meta.loc[keep]

    # Sum as integers, including inputs stored as float32. Densify only kept profiles.
    weights = sparse.csr_matrix((np.ones(len(codes), dtype=np.int64),
                                 (codes, np.arange(len(codes)))), shape=(len(labels), len(codes)))
    totals = weights[keep] @ matrix.astype(np.int64, copy=False)
    if sparse.issparse(totals):
        totals = totals.toarray()
    counts = pd.DataFrame(totals.T, index=adata.var_names.rename("gene_id"), columns=meta.index)
    return counts, meta


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("input", type=Path, help="AnnData .h5ad with raw counts")
    parser.add_argument("--by", nargs="+", required=True, help="Donor, cell type and optional strata")
    source = parser.add_mutually_exclusive_group()
    source.add_argument("--layer", default="counts")
    source.add_argument("--use-x", action="store_true", help="Explicitly declare X as raw counts")
    parser.add_argument("--metadata", nargs="+", default=[], help="Group-constant obs columns")
    parser.add_argument("--min-cells", type=int, default=1)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    import anndata

    if any((args.outdir / name).exists() for name in ("counts.csv", "samples.csv")):
        parser.error("输出目录已有汇总表，请换新目录以保留原结果")
    try:
        counts, meta = aggregate_counts(anndata.read_h5ad(args.input), args.by,
                                        None if args.use_x else args.layer, args.metadata, args.min_cells)
    except ValueError as exc:
        parser.error(str(exc))
    args.outdir.mkdir(parents=True, exist_ok=True)
    counts.to_csv(args.outdir / "counts.csv")
    meta.to_csv(args.outdir / "samples.csv")
    print(f"{len(counts)} 个基因，{len(meta)} 组，共纳入 {meta['n_cells'].sum()} 个细胞。"
          "同一供者的不同分组不能算作独立供者。")


if __name__ == "__main__":
    main()
