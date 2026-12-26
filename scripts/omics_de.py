"""Compare two independent groups of RNA counts or complete log2 protein intensities."""
import argparse
from pathlib import Path


def load_contrast(matrix, samples, reference, test, cell_type=None):
    """Read features x samples and select one observation per donor."""
    import pandas as pd

    meta = pd.read_csv(samples, dtype=str, keep_default_na=False)
    if meta.shape[1] < 3 or not {"condition", "donor"}.issubset(meta.columns[1:]):
        raise ValueError("样本表首列为样本 ID，另需 donor、condition 列")
    meta = meta.set_index(meta.columns[0])
    x = pd.read_csv(matrix, dtype=str, keep_default_na=False)
    x = x.set_index(x.columns[0])
    for ids in (meta.index, x.index):
        if not ids.is_unique or (ids.str.strip() == "").any():
            raise ValueError("样本和特征 ID 应非空且唯一")
    if not x.columns.equals(meta.index):
        raise ValueError("矩阵列和样本表 ID 或顺序不一致")
    if not reference.strip() or not test.strip() or reference == test:
        raise ValueError("需要不同的参照组和比较组")
    if cell_type is not None:
        if "cell_type" not in meta:
            raise ValueError("未找到 cell_type 列")
        meta = meta.loc[meta.cell_type == cell_type]
    elif "cell_type" in meta or meta.index.name == "pseudobulk_id":
        raise ValueError("汇总计数请用 --cell-type 选择单一类型，并将类型列命名为 cell_type")
    meta = meta.loc[meta.condition.isin([reference, test])].copy()
    if min((meta.condition == g).sum() for g in (reference, test)) < 2:
        raise ValueError("两组各至少需要两个独立供者，请核对分组和细胞类型")
    if (meta.donor.str.strip() == "").any() or not meta.donor.is_unique:
        raise ValueError("donor 缺失或重复，配对与重复观测请另建设计")
    x = x[meta.index].replace({"": None, "NA": None, "NaN": None}).astype(float)
    return x, meta


def count_test(x, meta, reference, test):
    import numpy as np
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    a = x.to_numpy()
    if not np.isfinite(a).all() or (a < 0).any() or (a != np.floor(a)).any():
        raise ValueError("RNA 需要原始非负整数计数")
    if (x.sum(axis=0) == 0).any():
        raise ValueError("存在总计数为 0 的样本")
    counts = x.loc[x.sum(axis=1) > 0].T.astype("int64")
    if counts.shape[1] < 2:
        raise ValueError("请提供全基因计数矩阵，非零基因不足")
    dds = DeseqDataSet(counts=counts, metadata=meta[["condition"]].copy(),
                       design="~condition", quiet=True, n_cpus=1)
    dds.deseq2()
    stats = DeseqStats(dds, contrast=["condition", test, reference],
                       alpha=0.05, quiet=True, n_cpus=1)
    stats.summary()
    meta["size_factor"] = dds.obs["size_factors"]
    log_counts = np.log2(1 + counts.div(meta.size_factor, axis=0))
    u, s, _ = np.linalg.svd((log_counts - log_counts.mean()).to_numpy(), full_matrices=False)
    meta[["PC1", "PC2"]] = u[:, :2]*s[:2]
    result = stats.results_df
    result.index.name = x.index.name
    return result


def protein_test(x, meta, test):
    import numpy as np
    import pandas as pd
    import pylimma as pl

    if not np.isfinite(x.to_numpy()).all():
        raise ValueError("蛋白强度有缺失或无限值，请先评估缺失机制，不以零填补")
    design = pd.DataFrame({"intercept": 1., "test": (meta.condition == test).astype(float)})
    fit = pl.e_bayes(pl.lm_fit(x, design))
    table = pl.top_table(fit, coef=1, number=len(x), sort_by="none")
    table.index.name = x.index.name
    table["residual_sd"] = fit["sigma"]
    return table


def diagnostics(x, meta, result, reference, test, out):
    import matplotlib.pyplot as plt
    from matplotlib import font_manager

    plt.rcParams["pdf.fonttype"] = 42
    if "Microsoft YaHei" in font_manager.get_font_names():
        plt.rcParams["font.family"] = ["DejaVu Sans", "Microsoft YaHei"]
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 4), layout="constrained")
    palette = {reference: "#276a90", test: "#bb532c"}
    colors = meta.condition.map(palette)
    if "log2FoldChange" in result:
        from adjustText import adjust_text
        for group, color in palette.items():
            rows = meta.loc[meta.condition == group]
            left.scatter(rows.PC1, rows.PC2, c=color, label=group)
        left.set(title="PCA of log2(normalized counts + 1)", xlabel="PC1", ylabel="PC2")
        left.legend(frameon=False)
        left.margins(.2)
        if len(meta) <= 24:
            labels = [left.text(r.PC1, r.PC2, r.donor, fontsize=8) for r in meta.itertuples()]
            adjust_text(labels, ax=left, x=meta.PC1, y=meta.PC2, iter_lim=100,
                        arrowprops={"arrowstyle": "-", "lw": .5, "color": "#78818a"})
        right.scatter(result.baseMean, result.log2FoldChange, s=6, color="#276a90", alpha=.5)
        right.set(xscale="log", xlabel="Mean normalized count", ylabel="log2 fold change")
        right.axhline(0, c="#555555", lw=.7)
    else:
        boxes = left.boxplot(x.to_numpy(), tick_labels=meta.donor, patch_artist=True)
        for box, color in zip(boxes["boxes"], colors):
            box.set_facecolor(color)
        from matplotlib.patches import Patch
        left.legend(handles=[Patch(color=c, label=g) for g, c in palette.items()], frameon=False, ncols=2)
        left.margins(y=.18)
        left.tick_params(axis="x", rotation=60)
        left.set(ylabel="log2 intensity", title="Sample distributions")
        right.scatter(result.ave_expr, result.residual_sd, s=6, color="#276a90", alpha=.5)
        right.set(xlabel="Mean log2 intensity", ylabel="Residual SD")
    fig.suptitle(f"{test} vs {reference}")
    fig.savefig(out)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("assay", choices=["counts", "log2-protein"])
    p.add_argument("matrix", type=Path)
    p.add_argument("samples", type=Path)
    p.add_argument("--reference", required=True)
    p.add_argument("--test", required=True)
    p.add_argument("--cell-type")
    p.add_argument("--outdir", type=Path, required=True)
    a = p.parse_args()
    if a.outdir.exists() and any((a.outdir / f).exists() for f in
                                 ("results.csv", "samples.csv", "diagnostics.pdf")):
        p.error("请换一个输出目录以保留已有结果")
    try:
        x, meta = load_contrast(a.matrix, a.samples, a.reference, a.test, a.cell_type)
        if a.assay == "counts":
            result = count_test(x, meta, a.reference, a.test)
        else:
            result = protein_test(x, meta, a.test)
    except ValueError as exc:
        p.error(str(exc))
    a.outdir.mkdir(parents=True, exist_ok=True)
    meta["contrast_role"] = meta.condition.map({a.test: "test", a.reference: "reference"})
    meta.to_csv(a.outdir / "samples.csv")
    result.to_csv(a.outdir / "results.csv")
    diagnostics(x, meta, result, a.reference, a.test, a.outdir / "diagnostics.pdf")
    print(f"{a.test} 相对 {a.reference}，共 {len(meta)} 个独立样本，输出 {len(result)}/{len(x)} 个特征。")


if __name__ == "__main__":
    main()
