# 样本组成与邻域丰度

## 组成与表达

问“某类细胞是否变多”看[组成](#细胞组成与差异丰度)。问“同类细胞内表达是否改变”先按样本[汇总计数](pseudobulk.md#pseudobulk-汇总)，已有汇总表就直接看[差异检验](pseudobulk.md#表达差异检验)。

### 细胞组成与差异丰度

固定可比母群。两端共用 `cells.tsv`，每行一个母群细胞，含全局唯一 `cell_id`、供者、条件和类型。目标群子集不能推全组织比例。未定标签显式填写并保留在分母。同份样本分文库捕获的不同细胞按样本合并，同一细胞重复测序只计一次。若同一供者同条件下还有不同访视或组织，两端都在分组中加入相应列。

**R**　用[组成函数](../scripts/omics_composition.R)按供者和条件汇总。省略 `target` 可一次得到所有实际见过的类型。

```r
source("scripts/omics_composition.R")
d <- read.delim("cells.tsv", colClasses = "character", na.strings = "", check.names = FALSE)
p <- cell_composition(d, c("donor", "condition"), "cell_type", target = "pDC")
stripchart(fraction ~ condition, data = p, vertical = TRUE, method = "stack")
```

**Python**　在技能根目录用标准库运行[组成脚本](../scripts/omics_composition.py)，按需加 `--plot`。要全部类型，将 `--target pDC` 替换为 `--all-types`。

```sh
python scripts/omics_composition.py cells.tsv --by donor condition --type cell_type --target pDC --out proportions.tsv --plot proportions.svg
```

**交接与读图**　按分组列和 `target` 对齐两端长表，核对 `fraction = n_target / n_parent`。全类型表中同一样本的分母重复出现，只取一次。先与计划样本表核对，完全缺组不补零。有母群但没见目标时比例为零，该类型表达仍缺测。整表无目标先核名称和输入范围。按样本看比例是否由少量细胞支撑，同一供者多次出现保留配对。

只问比例就停。有独立生物重复时，离散类型可用逐细胞标签、样本和组别接 [propeller](https://bioconductor.org/packages/release/bioc/vignettes/speckle/inst/doc/speckle.html)。多类型联合比较按分组列作行、`target` 作列，将全类型的 `n_target` 转成样本 × 类型计数表，再按 [scCODA](https://pertpy.scverse.org/en/stable/tutorials/notebooks/sccoda.html) 选择相对稳定的参照类型。单一比例表不足以跑这些检验。连续状态另看[邻域分析](#邻域差异丰度)。

[教学子集](https://zenodo.org/records/15275834)按 `batch` 和 `tissue` 核过计数与分母。教学编号无法确认独立供者。上面的两种检验未试跑。

**离散类型的演示**　用[下例](#邻域差异丰度)的 `meta` 把 `Block` 当作类别。各样本先求比例，不能合并两组的所有细胞直接比较。只用在独立样本上，存在重复测量时另建配对设计。

```r
fractions <- prop.table(table(meta$Sample, meta$Block), margin = 1)
p <- speckle::propeller(clusters = meta$Block, sample = meta$Sample,
                        group = factor(meta$Condition, levels = c("A", "B")),
                        transform = "asin")
print(p[, c("PropMean.A", "PropMean.B", "PropRatio", "FDR")])
```

`PropRatio` 对应 A 除以 B。改变参照时重算方向。

### 邻域差异丰度

Python 用 [omics-extra](environment.md#python-扩展环境)，常规 PyDESeq2 另用基础环境。先沿[剑桥 Milo 课程](https://bioinformatics-core-shared-training.github.io/SingleCell_RNAseq_Apr26/SingleCell_Seurat_Base/Markdowns/11_Differential_Abundance.html)核对可比母群、样本编号和建图表示。细胞可以进入多个邻域，按邻域统计各样本细胞数。设计表每个样本一行，缺生物重复时只展示分布。下例两组独立样本，配对或有协变量时先调整设计。

**R**　用 [miloR](https://bioconductor.org/packages/release/bioc/vignettes/miloR/inst/doc/milo_demo.html) 的 `sim_discrete` 练习。实际项目的 `sce` 已含 PCA，`meta` 以细胞键作行名。下面以 A 为参照。

```r
library(miloR)
library(SingleCellExperiment)
data("sim_discrete", package = "miloR")
sce <- sim_discrete$SCE
meta <- sim_discrete$meta
stopifnot(identical(rownames(meta), colnames(sce)))
colData(sce) <- S4Vectors::DataFrame(meta)
set.seed(42)
m <- buildGraph(Milo(sce), k = 20, d = 20)
m <- makeNhoods(m, k = 20, d = 20, prop = 0.1, refined = TRUE)
m <- countCells(m, meta.data = meta, samples = "Sample")
d <- unique(meta[c("Sample", "Condition")])
rownames(d) <- d$Sample
d$Condition <- factor(d$Condition, levels = c("A","B"))
d <- d[colnames(nhoodCounts(m)), , drop = FALSE]
stopifnot(identical(rownames(d), colnames(nhoodCounts(m))), !anyNA(d))
m <- calcNhoodDistance(m, d = 20)
da <- testNhoods(m, design = ~ Condition, design.df = d)
```

**Python**　按 [pertpy Milo](https://pertpy.scverse.org/en/stable/tutorials/notebooks/milo.html) 将上例同样的细胞表和前 20 维 PCA 传入 `adata.obs` 和 `adata.obsm["X_pca"]`。已有审定近邻图时用原图，跳过重建。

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

**交接**　按细胞键带出细胞 × 邻域成员矩阵和样本分组，乘以样本指示矩阵复算。R 的 `nhoodCounts(m)` 为邻域 × 样本，Python 的 `md["milo"].X` 为样本 × 邻域。各自生成的邻域不能按序号合并。

pertpy 1.4.0 搭配 PyDESeq2 0.7.0 曾缺 `pydeseq2.utils`，扩展环境 0.5.4 已跑通。离散度趋势若回退均值拟合，保留提示。两端交换同一成员表重算过计数，独立建图所得邻域不同。

**评估**　核对条件编码和效应方向，结合 `logFC` 与 `SpatialFDR` 定位变化区域，画每个样本的贡献，检查是否由单一样本主导。相邻显著邻域可能共享细胞，不能把邻域数当成独立发现数。要解释表达变化，另做同一状态内的比较。
