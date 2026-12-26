"""Compare independent groups or complete donor pairs of counts or log2 intensities."""
import argparse
from pathlib import Path


def load_contrast(matrix, samples, reference, test, cell_type=None, paired=False, *,
                  donor_col="donor", condition_col="condition", cell_type_col="cell_type"):
    """Read features x samples. Never silently drop an incomplete pair."""
    import pandas as pd

    meta = pd.read_csv(samples, dtype=str, keep_default_na=False)
    meta = meta.set_index(meta.columns[0])
    roles = {"donor": donor_col, "condition": condition_col}
    if cell_type is not None or cell_type_col != "cell_type":
        roles["cell_type"] = cell_type_col
    if len(set(roles.values())) != len(roles):
        raise ValueError("供者、条件、细胞类型需指定不同的列")
    for role, column in roles.items():
        if column not in meta:
            option = role.replace("_", "-")
            raise ValueError(f"样本表首列为样本 ID，其余列中缺少 {column}，请核对 --{option}-col")
        if role != column and role in meta:
            raise ValueError(f"同时存在 {column} 和 {role}，请先核对两列含义")
    meta = meta.rename(columns={column: role for role, column in roles.items()})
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
        meta = meta.loc[meta.cell_type == cell_type]
    elif "cell_type" in meta or meta.index.name == "pseudobulk_id":
        raise ValueError("汇总计数请用 --cell-type 选择单一类型，非标准列名用 --cell-type-col 指定")
    selected = meta.condition.isin([reference, test])
    if not selected.all():
        print(f"排除所选两条件以外的 {sum(~selected)} 个观测。")
    meta = meta.loc[selected].copy()
    if min((meta.condition == g).sum() for g in (reference, test)) < 2:
        raise ValueError("两组各至少需要两个独立供者，请核对分组和细胞类型")
    if meta.donor.str.strip().str.upper().isin(["", "NA", "N/A", "NAN"]).any():
        raise ValueError("donor 缺失")
    if paired:
        if meta.duplicated(["donor", "condition"]).any() or len(meta) != 2 * meta.donor.nunique():
            raise ValueError("配对分析要求每位供者在两个条件下各有且仅有一个观测")
    elif not meta.donor.is_unique:
        raise ValueError("donor 重复，仅完整配对可加 --paired")
    x = x[meta.index].replace({"": None, "NA": None, "NaN": None}).astype(float)
    return x, meta


def count_test(x, meta, reference, test, paired=False):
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
    factors = ["donor", "condition"] if paired else ["condition"]
    dds = DeseqDataSet(counts=counts, metadata=meta[factors].copy(),
                       design="~donor + condition" if paired else "~condition",
                       quiet=True, n_cpus=1)
    meta["design_df_residual"] = len(meta) - dds.obsm["design_matrix"].shape[1]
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


def protein_coverage(x, meta, reference, test, paired=False):
    """For load_contrast output, count observed log2 intensities before any imputation."""
    import numpy as np
    import pandas as pd

    x = x.astype(float)
    if not x.columns.equals(meta.index) or np.isinf(x.to_numpy()).any():
        raise ValueError("Align samples and resolve infinite intensities first")
    if set(meta.condition) != {reference, test}:
        raise ValueError("Use the same contrast as load_contrast")
    samples = meta[["donor", "condition"]].copy()
    samples["missing_fraction"] = x.isna().mean()
    samples["median_log2"] = x.median()
    coverage = pd.DataFrame(index=x.index)
    observed = []
    for role, group in [("reference", reference), ("test", test)]:
        rows = meta.loc[meta.condition == group].sort_values("donor")
        mask = x.loc[:, rows.index].notna()
        coverage[role + "_total"] = len(rows)
        coverage[role + "_observed"] = mask.sum(axis=1)
        observed.append(mask.set_axis(rows.donor, axis=1))
    if paired:
        a, b = observed
        if not a.columns.is_unique or not a.columns.equals(b.columns):
            raise ValueError("Expected one matched sample per donor and condition")
        coverage["complete_pairs"] = (a & b).sum(axis=1)
    return samples, coverage


def protein_test(x, meta, test, paired=False):
    import numpy as np
    import pandas as pd
    import pylimma as pl

    if not np.isfinite(x.to_numpy()).all():
        raise ValueError("蛋白强度有缺失或无限值，请先评估缺失机制，不以零填补")
    design = pd.DataFrame({"intercept": 1.}, index=meta.index)
    if paired:
        design = design.join(pd.get_dummies(meta.donor, prefix="donor", drop_first=True, dtype=float))
    design["test"] = (meta.condition == test).astype(float)
    meta["design_df_residual"] = len(meta) - design.shape[1]
    fit = pl.e_bayes(pl.lm_fit(x, design))
    table = pl.top_table(fit, coef=design.shape[1] - 1, number=len(x), sort_by="none")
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
    paired = meta.contrast_design.iloc[0] == "paired"
    if "log2FoldChange" in result:
        from adjustText import adjust_text
        if paired:
            for _, pair in meta.groupby("donor"):
                left.plot(pair.PC1, pair.PC2, color="#a6b1ba", lw=.7, zorder=0)
        for group, color in palette.items():
            rows = meta.loc[meta.condition == group]
            left.scatter(rows.PC1, rows.PC2, c=color, label=group)
        left.set(title="PCA of log2(normalized counts + 1)", xlabel="PC1", ylabel="PC2")
        left.legend(frameon=False)
        left.margins(.2)
        if len(meta) <= 24:
            tagged = meta.loc[meta.condition == reference] if paired else meta
            labels = [left.text(r.PC1, r.PC2, r.donor, fontsize=8) for r in tagged.itertuples()]
            adjust_text(labels, ax=left, x=meta.PC1, y=meta.PC2, iter_lim=100,
                        arrowprops={"arrowstyle": "-", "lw": .5, "color": "#78818a"})
        right.scatter(result.baseMean, result.log2FoldChange, s=6, color="#276a90", alpha=.5)
        right.set(xscale="log", xlabel="Mean normalized count", ylabel="log2 fold change")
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
        left.set(ylabel="log2 intensity", title="Sample distributions")
        right.scatter(result.ave_expr, result.residual_sd, s=6, color="#276a90", alpha=.5)
        right.set(xlabel="Mean log2 intensity", ylabel="Residual SD")
    fig.suptitle(f"{test} vs {reference} ({meta.contrast_design.iloc[0]})")
    fig.savefig(out)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("assay", choices=["counts", "log2-protein"])
    p.add_argument("matrix", type=Path)
    p.add_argument("samples", type=Path)
    p.add_argument("--reference", required=True)
    p.add_argument("--test", required=True)
    p.add_argument("--cell-type", help="要比较的细胞类型取值")
    p.add_argument("--donor-col", default="donor", help="供者列名")
    p.add_argument("--condition-col", default="condition", help="条件列名")
    p.add_argument("--cell-type-col", default="cell_type", help="细胞类型列名")
    p.add_argument("--paired", action="store_true", help="Require one sample per condition per donor")
    p.add_argument("--outdir", type=Path, required=True)
    a = p.parse_args()
    if a.outdir.exists() and any((a.outdir / f).exists() for f in
                                 ("results.csv", "samples.csv", "diagnostics.pdf")):
        p.error("请换一个输出目录以保留已有结果")
    try:
        x, meta = load_contrast(a.matrix, a.samples, a.reference, a.test, a.cell_type, a.paired,
                                donor_col=a.donor_col, condition_col=a.condition_col,
                                cell_type_col=a.cell_type_col)
        if a.assay == "counts":
            result = count_test(x, meta, a.reference, a.test, a.paired)
        else:
            result = protein_test(x, meta, a.test, a.paired)
    except ValueError as exc:
        p.error(str(exc))
    a.outdir.mkdir(parents=True, exist_ok=True)
    meta["contrast_role"] = meta.condition.map({a.test: "test", a.reference: "reference"})
    meta["contrast_design"] = "paired" if a.paired else "independent"
    meta.to_csv(a.outdir / "samples.csv")
    result.to_csv(a.outdir / "results.csv")
    diagnostics(x, meta, result, a.reference, a.test, a.outdir / "diagnostics.pdf")
    print(f"{a.test} 相对 {a.reference}，{meta.donor.nunique()} 位供者、{len(meta)} 个样本，"
          f"设计残差自由度 {meta.design_df_residual.iloc[0]}，输出 {len(result)}/{len(x)} 个特征。")


if __name__ == "__main__":
    main()
