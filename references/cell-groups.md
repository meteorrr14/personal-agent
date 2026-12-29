# 样本组成与邻域丰度

## 组成与表达

问“某类细胞是否变多”看[组成](#细胞组成与差异丰度)。问“同类细胞内表达是否改变”先按样本[汇总计数](pseudobulk.md#pseudobulk-汇总)，已有汇总表就直接看[差异检验](pseudobulk.md#表达差异检验)。

### 细胞组成与差异丰度

固定可比母群。输入为 `cells.tsv`，每行一个母群细胞，含全局唯一 `cell_id`、供者、条件和类型。目标群子集不能推全组织比例。未定标签显式填写并保留在分母。同份样本分文库捕获的不同细胞按样本合并，同一细胞重复测序只计一次。若同一供者同条件下还有不同访视或组织，两端都在分组中加入相应列。

在[课题目录](environment.md#从课题目录运行)运行[组成脚本](../scripts/omics_composition.py)。需要带计数的条形图才加 `--plot proportions.svg`，已有表可[单独画图](figures.md#重画诊断图)。要全部类型，将 `--target pDC` 替换为 `--all-types`。

```powershell
& $py -X utf8 "$skill/scripts/omics_composition.py" cells.tsv --by donor condition --type cell_type --target pDC --out proportions.tsv
```

“每人一个点”用上表作[分组点图](https://seaborn.pydata.org/generated/seaborn.swarmplot.html)。先选一种细胞类型，每个点是一个供者在一个条件下的比例。问平均水平时区分供者等权均值与汇总全部细胞后的比例，后者更受细胞数多的供者影响。

```python
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

p = pd.read_csv("proportions.tsv", sep="\t", dtype=str, keep_default_na=False)
p = p.loc[p["target"] == "pDC"].copy()
p["percent"] = 100 * p["fraction"].astype(float)
fig, ax = plt.subplots()
sns.swarmplot(data=p, x="condition", y="percent", ax=ax)
ax.set(xlabel="Condition", ylabel="pDC (% of parent cells)")
fig.savefig("donors.svg", bbox_inches="tight")
plt.close(fig)
```

**交接与读图**　按分组列和 `target` 查长表，核对 `fraction = n_target / n_parent`。全类型表中同一样本的分母重复出现，只取一次。先与计划样本表核对，完全缺组不补零。有母群但没见目标时比例为零，该类型表达仍缺测。整表无目标先核名称和输入范围。按样本看比例是否由少量细胞支撑，同一供者多次出现保留配对。

只问比例就停。若有独立生物重复，多类型联合比较按分组列作行、`target` 作列，将全类型的 `n_target` 转成样本 × 类型计数表，再按 [scCODA](https://pertpy.scverse.org/en/stable/tutorials/notebooks/sccoda.html) 选择相对稳定的参照类型。单一比例表不足以跑这些检验。连续状态另看[邻域分析](#邻域差异丰度)。

[教学子集](https://zenodo.org/records/15275834)按 `batch` 和 `tissue` 核过计数与分母。教学编号无法确认独立供者。该组成模型未在本机试跑。

### 邻域差异丰度

Python 用 [omics-extra](environment.md#python-扩展环境)，常规 PyDESeq2 另用基础环境。先沿[剑桥 Milo 课程](https://bioinformatics-core-shared-training.github.io/SingleCell_RNAseq_Apr26/SingleCell_Seurat_Base/Markdowns/11_Differential_Abundance.html)核对可比母群、样本编号和建图表示。细胞可以进入多个邻域，按邻域统计各样本细胞数。设计表每个样本一行，缺生物重复时只展示分布。下例两组独立样本，配对或有协变量时先调整设计。

按 [pertpy Milo](https://pertpy.scverse.org/en/stable/tutorials/notebooks/milo.html) 将含样本 `Sample`、条件 `Condition` 的细胞表和前 20 维 PCA 传入 `adata.obs` 和 `adata.obsm["X_pca"]`。已有审定近邻图时用原图，跳过重建。

```python
import pertpy as pt
import scanpy as sc
sc.pp.neighbors(adata, n_neighbors=20, use_rep="X_pca", random_state=42)
milo = pt.tl.Milo()
md = milo.load(adata)
milo.make_nhoods(md["rna"], prop=0.1, seed=42)
milo.count_nhoods(md, sample_col="Sample")
print(md["milo"].obs_names)
milo.da_nhoods(md, design="~Condition", solver="pydeseq2")
da = md["milo"].var[["index_cell", "logFC", "SpatialFDR"]]
```

**交接**　按细胞键带出细胞 × 邻域成员矩阵和样本分组，乘以样本指示矩阵复算。`md["milo"].X` 为样本 × 邻域。各自生成的邻域不能按序号合并。

pertpy 1.4.0 搭配 PyDESeq2 0.7.0 曾缺 `pydeseq2.utils`，扩展环境 0.5.4 已跑通。离散度趋势若回退均值拟合，保留提示。已从同一成员表重算过计数，独立建图所得邻域不同。

**评估**　核对条件编码和效应方向，结合 `logFC` 与 `SpatialFDR` 定位变化区域，画每个样本的贡献，检查是否由单一样本主导。相邻显著邻域可能共享细胞，不能把邻域数当成独立发现数。要解释表达变化，另做同一状态内的比较。
