# 单细胞分析

[质控](#接手数据与质控) · [聚类](#降维与聚类) · [整合](#批次与整合) · [注释](#注释与标记) · [双标记](#同细胞共检出) · [点图](#标记点图) · [组成与表达](#组成与表达) · [方法评估](#注释方法评估) · [扩展](#按需扩展)

同一项任务可单用 R、单用 Python，也可在需要时换语言。已有正式分析需要复现时，保留原软件、数据层和参数。只有 bulk 矩阵时从[样本设计](omics-analysis.md#bulk-转录)开始。蛋白丰度和低维表示不进 RNA 计数工具。只讲方法或补课时走[实作教学](knowledge.md#组学实作与知识库)。

## 接手数据与质控

先确定输入处在哪一步。已有审定队列、索引或表示模型时沿用当前版本。新数据按物种、组织、平台和捕获文库对照样本表，厘清个体、混样池、条件和批次。无法拆分的池只保留池级信息。跨研究同名供者先核实身份。

| 起点 | [R](../README.md#r-环境) | [Python](../README.md#python-环境) | 两边共用的判断 |
| --- | --- | --- | --- |
| 未过滤液滴矩阵 | [DropletUtils](#r-条码判定) | [排名图与 CellBender](#python-条码判定) | 只有已筛细胞时跳过，记空液滴未重检 |
| 已判定细胞的原始计数 | [scuttle](#r-逐组质控) | [AnnData](#python-逐组质控) | 按捕获看指标与损失，不自动删细胞 |
| 评估双细胞 | [scDblFinder](#r-双细胞) | [Scrublet](#python-双细胞) | 看共同捕获、分数分布和混合标记 |
| 已有指标或决定 | [在 R 复核](#r-复核) | [在 Python 复核](#python-复核) | [保留、提示和未检测分开统计](#复核已有决定) |

可纵向选一列，或按行选择。已有指标直接从末行开始。若分群后发现混合信号，回看背景、双细胞和原始分布。换语言见[交接示例](#质控交接)。

### 条码判定与环境 RNA

按实际捕获核对全条码的原始 UMI 矩阵。区分条码是否有细胞证据和已保留细胞内的背景贡献。已有判定先沿用并[复核分母](#复核已有决定)。排名曲线显示低计数背景和高计数保留区，不能单凭曲线逐条码决定去留。

#### R 条码判定

单次捕获的 `m` 为基因 × 条码。按 [DropletUtils](https://bioconductor.org/packages/release/bioc/vignettes/DropletUtils/inst/doc/DropletUtils.html) 查看排名曲线和检验范围。

```r
r <- DropletUtils::barcodeRanks(m)
i <- r$total > 0
plot(r$rank[i], r$total[i], log = "xy", pch = ".", xlab = "Barcode rank", ylab = "UMI")
set.seed(42)
e <- DropletUtils::emptyDrops(m)
table(has_fdr = !is.na(e$FDR), limited = e$Limited, useNA = "ifany")
```

逐条码保留 FDR、`Limited` 和高计数规则，分清未检验、按统计证据通过和因高计数保留。背景校正有全条码和已筛矩阵可评估 [SoupX](https://pmc.ncbi.nlm.nih.gov/articles/PMC7763177/)，只有已筛细胞可参考 [DecontX](https://bioconductor.org/packages/release/bioc/vignettes/decontX/inst/doc/decontX.html)。此处为官方接口，尚未本机试跑。

#### Python 条码判定

`raw` 为单次捕获、未过滤且仅含 RNA 的 AnnData。X 为条码 × 基因原始计数。已筛对象的 `.raw` 是快照，不能据此还原缺失条码。

```python
import numpy as np
import matplotlib.pyplot as plt
totals = np.asarray(raw.X.sum(axis=1)).ravel()
ordered = np.sort(totals[totals > 0])[::-1]
plt.loglog(np.arange(1, len(ordered) + 1), ordered, ".")
plt.xlabel("Barcode rank")
plt.ylabel("RNA UMI")
plt.savefig("barcode_rank.pdf")
```

若要同时估计含细胞概率和环境 RNA，可在独立的 [CellBender 环境](https://cellbender.readthedocs.io/en/latest/usage/index.html)对单个未过滤 10x 文库运行。下例需 CUDA，未在本机验证。

```sh
cellbender remove-background --cuda --input raw_feature_bc_matrix.h5 --output output.h5
```

看 `output_report.html` 的警告、学习曲线与背景，核对 `output_filtered.h5` 选中的条码。后验概率与 emptyDrops 的 FDR 含义不同，保留各自分数和判定依据。校正层单独保存，按相同细胞比较前后总量损失、清零比例与已知表达的保留。疑似损伤真实细胞群时回查背景假设。

### 逐组质控与评估图

核对物种、基因 ID 和全基因原始计数的来源。标准化值、仅高变基因或低维表示需另找原计数或既有指标。没有捕获标识时可按样本代查分布，注明层级。两端都按人鼠常见的 `MT-` 前缀识别线粒体基因，忽略大小写。未匹配或总计数为零时比例为 NA。基因覆盖不全不能套全基因阈值。

#### R 逐组质控

在技能根目录加载[质控函数](../scripts/omics_qc.R)。`counts` 为基因 × 细胞原始计数，行名为唯一基因标识，列名为细胞条码。`capture` 与列逐一对应。有 SingleCellExperiment 时可取 `counts <- SummarizedExperiment::assay(sce, "counts")` 和 `capture <- sce$capture`。

```r
source("scripts/omics_qc.R")
cells <- qc_metrics(counts, capture)
groups <- qc_report(cells, "qc-r")
```

若行名为 Ensembl ID，传 `symbols = gene_symbol`，顺序与行相同。内部用 [scuttle](https://bioconductor.org/packages/release/bioc/html/scuttle.html) 计算。诊断图为 `qc.pdf`。

#### Python 逐组质控

用[质控脚本](../scripts/omics_qc.py)读取可放入内存、同物种同面板的 H5AD。细胞名取 `obs_names`。确认 X 为原始计数时可将 `--layer counts` 换成 `--use-x`。基因符号默认取 `var_names`，另列时加 `--symbol gene_symbol`。

```sh
python scripts/omics_qc.py cells.h5ad --unit capture --layer counts --outdir qc-py
```

诊断图为 `qc.svg`。大图谱按完整捕获分批或复用已有指标。

**共同评估**　每次用新目录。两端的 `cells.tsv` 保存总计数、检出基因数和线粒体百分数，`groups.tsv` 列出各组数量、可评数和分位数。诊断图对照中位数和 P10–P90，各指标的横轴独立。若整组偏低，先核平台、分选与样本来源，再按[质控教程](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html)看组内分布与计数对检出基因数的散点图，按线粒体占比着色。

### 双细胞与异常标记

按实际捕获区分可能进入同一液滴的细胞，整合前先核已有标签与分数。以下输入为已完成条码判定的原始计数。

#### R 双细胞

`sce` 为 SingleCellExperiment，`colData` 的 `capture` 标明实际捕获。按 [scDblFinder 官方示例](https://plger.github.io/scDblFinder/articles/scDblFinder.html)分捕获检测，接口尚未在本机试跑。

```r
set.seed(42)
q <- scDblFinder::scDblFinder(sce, samples = "capture")
table(q$capture, q$scDblFinder.class, useNA = "ifany")
boxplot(q$scDblFinder.score ~ q$capture, ylab = "Doublet score")
```

#### Python 双细胞

用 [Scanpy Scrublet](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html) 和 scikit-image。示例用软件默认预期率。实际按捕获装载情况设定，差异大时分开运行。

```python
import scanpy as sc
q = adata.copy()
q.X = q.layers["counts"].copy()
sc.pp.scrublet(q, batch_key="capture", random_state=0)
sc.pl.scrublet_score_distribution(q)
print(q.obs.groupby("capture")["doublet_score"].describe())
```

在[分数分布图](https://scanpy.scverse.org/en/stable/api/generated/scanpy.pl.scrublet_score_distribution.html)比较实测细胞与算法生成的双细胞。两组各 180 个模拟细胞跑通过评分与绘图，未验证真实识别率。

**共同评估**　原始分数附方法名，不能共用分数阈值。分界不清时先标记，结合分群和[同细胞证据](#同细胞共检出)再判。参考 [OSCA](https://bioconductor.org/books/release/OSCA.basic/quality-control.html) 分组看离群值，按项目审定规则区分排除、提示和证据不足。某一组织、条件或稀有类型损失集中时，回查原始分布与入组差异。

### 复核已有决定

两端交接用 UTF-8 的 `cells.tsv`。必需列为 `unit`（捕获）、`cell_id`、`n_counts`、`n_genes`、`pct_mt`（百分数，0–100）。可选 `keep` 表示最终保留，`flag` 表示提示，`droplet_pass` 表示条码通过。布尔值用 TRUE/FALSE 或 1/0，缺测用 NA 或空白。只有指标时不生成去留决定。

#### R 复核

```r
source("scripts/omics_qc.R")
cells <- read_qc("qc-py/cells.tsv")
groups <- qc_report(cells, "audit-r")
```

#### Python 复核

```sh
python scripts/omics_qc.py qc-r/cells.tsv --metrics --unit unit --outdir audit-py
```

有对应列时在命令末尾增加 `--keep keep --flag flag --droplet-pass droplet_pass`，仅传实际存在的列。H5AD 也能从 obs 读取这些列。外部表用原列名，例如 `--unit capture --flag flagged`。R 导入外部表时先改成上面的列名。

**共同评估**　保留率是 `kept / decided`，同时报告未判数。保留者中提示率的分母是已保留且评过标记的 `flag_assessed`。空液滴未检测时 `droplet_assessed = 0`，失败数留空。仅有保留后细胞不能还原损失，多个原因可以重叠，不能相加当成总损失。

### 质控交接

按任务传必要数据。换语言复核只传指标表，接着做聚类仍需原始计数。用 `unit + cell_id` 两列一起匹配。导入工具改写过条码时，先查原始映射。下面给原细胞表 `meta` 回填质控指标，两张表须覆盖相同细胞，键都按字符串读取以保留前导零。

```python
import pandas as pd
qc = pd.read_csv("qc-r/cells.tsv", sep="\t", dtype={"unit": str, "cell_id": str},
                 keep_default_na=False, na_values=["", "NA"])
keys = ["unit", "cell_id"]
joined = meta.join(qc.set_index(keys), on=keys, validate="one_to_one")
assert len(joined) == len(qc) and joined["n_counts"].notna().all()
```

保留原细胞表中全局唯一的细胞标识、供者、条件和类型。多文库属于同一供者时，汇总仍按供者。混样文库按细胞级拆分结果找供者，无法拆分的只做池级分析。确认入组后再接[汇总](#pseudobulk-汇总)。

传完整对象参考 [Theis Lab 互操作课](https://www.sc-best-practices.org/introduction/interoperability/)。用 `sce <- zellkonverter::readH5AD("cells.h5ad")` 后查 `SummarizedExperiment::assayNames(sce)`。将 AnnData 的 `obs`、`var` 对到 SCE 的 `colData`、`rowData`，按原始层名取 assay。计数由细胞 × 基因转为基因 × 细胞，按唯一键重排后比对逐细胞总量和同一样本同一类型的逐基因和。若不符，先查层名、转置与基因筛选，再继续建模。

[公开教学子集](https://zenodo.org/records/15275834)的 9,118 个细胞按 10 个样本编号核对过两种实现。总计数、检出基因数逐细胞一致，线粒体百分数差异小于 0.00000001 个百分点。两端互读后各组分位数一致到导出精度。样本编号不能据此视为独立供者。

[按输入查其他方法](omics-catalog.md#单细胞读入与质控) · [批次与整合](#批次与整合) · [实测范围](../README.md#单细胞与空间组学)

## 降维与聚类

有审定标签且只需按组汇总时直接沿用。建图使用质控后的全基因原始计数，先留未整合对照。以下各节可按任务任选一端。R 的 `counts` 为基因 × 细胞，`meta` 的行名是唯一细胞键。Python 的 `adata` 为细胞 × 基因，`layers["counts"]` 存原始计数。多捕获时先让细胞键在整个对象中唯一。

**R**　用 [Seurat](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html) 在 RNA 计数上建图。示例取前 20 个主成分，按数据可用维数和信号调整。Seurat 相关片段为操作示例，当前本机退出异常，完整运行待验证。

```r
library(Seurat)
r <- CreateSeuratObject(counts = counts, meta.data = meta)
r <- NormalizeData(r)
r <- FindVariableFeatures(r)
r <- RunPCA(ScaleData(r), npcs = 30)
r <- FindClusters(FindNeighbors(r, dims = 1:20), resolution = 0.6)
r <- RunUMAP(r, dims = 1:20)
DimPlot(r, group.by = c("capture", "seurat_clusters"))
```

**Python**　按 [Scanpy 聚类教程](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html)从 `adata` 开始。`obs` 存捕获编号 `capture` 和线粒体百分数 `pct_mt`，未测该指标时从画图列移除。单一捕获可省略选高变基因的 `batch_key`。

```python
import scanpy as sc
b = adata.copy()
b.X = b.layers["counts"].copy()
sc.pp.normalize_total(b)
sc.pp.log1p(b)
sc.pp.highly_variable_genes(b, flavor="seurat", n_top_genes=2000, batch_key="capture")
sc.pp.pca(b, mask_var="highly_variable", random_state=0)
sc.pp.neighbors(b, use_rep="X_pca", random_state=0)
sc.tl.umap(b, random_state=0)
sc.tl.leiden(b, flavor="igraph", n_iterations=2, random_state=0)
sc.pl.umap(b, color=["capture", "leiden", "pct_mt"])
```

**评估**　两条路线均用未经批次校正的 PCA 建图。将 `capture` 和簇交叉计数，看孤立簇在其他捕获是否也有相应标记。若只见于一个捕获且质量指标异常，先回查该组的背景和双细胞。相邻分辨率下稀有群归属改变时，结合[标记与重复](#注释与标记)再定标签。UMAP 上分开本身不足以定义新类型。

Scanpy 1.12.6 和 igraph 在 360 个模拟细胞上跑通建图、分群和绘图。跨端交接分群时只需传唯一细胞键和簇标签，按键重排。不同算法生成的同号簇不能直接配对。

### 分辨率敏感性

当细分会改变注释或后续比较时，参考 [Harvard Chan 聚类课](https://hbctraining.github.io/Intro-to-scRNAseq/lessons/10_clustering.html)，固定细胞、近邻图、算法和种子，只调分辨率。下例接上文各自的图，用五档演示。两端算法不同，档位无需一一对应。

**R**　上文 Seurat 的默认算法为 Louvain。用单独的表保存每档标签，避免 [FindClusters](https://satijalab.org/seurat/reference/findclusters) 覆写上一次的 `seurat_clusters`。

```r
parts <- sapply(c(4, 6, 8, 10, 12), function(i) {
  fit <- FindClusters(r, graph.name = "RNA_snn", resolution = i/10,
                      algorithm = 1, random.seed = 0, verbose = FALSE)
  as.character(fit$seurat_clusters)
})
rownames(parts) <- colnames(r)
colnames(parts) <- c("r04", "r06", "r08", "r10", "r12")
table(parts[, "r08"], parts[, "r10"])
```

**Python**　复用 `b` 的图做 Leiden。每档另存一列，无需重画 UMAP。

```python
import pandas as pd
for i in [4, 6, 8, 10, 12]:
    sc.tl.leiden(b, resolution=i/10, key_added=f"r{i:02}", flavor="igraph",
                 directed=False, n_iterations=2, random_state=0)
print(pd.crosstab(b.obs["r08"], b.obs["r10"]))
```

**读交叉表**　沿行看拆分，沿列看合并。即使两档簇数相同，也要定位目标细胞落在哪些簇。新分支若缺乏跨样本的标记支持，沿用上级标签。若关注连续状态的局部变化，可接[邻域差异丰度](#邻域差异丰度)。

在 [GSM4494902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4494902) 两只 WT 小鼠的 1,832 个细胞上实测了 Python 片段。该例总量归一化至 10,000 后取 log1p，全体选 2,000 个高变基因、30 个主成分和 15 个邻居。五档分别得到 4、6、10、10、13 簇。0.8 档有一簇 94 个细胞，1.0 档时分到三簇，各占 91、2、1 个。数值只用于这个子集。

## 批次与整合

逐队列核对年龄或处理与批次的交叉覆盖。完全混杂只能描述联合差异。先看未整合结果，技术批次未明显干扰目标就沿用。需要联合建图时，再按[输入选方法](omics-catalog.md#聚类与注释)。

**R**　按 [Seurat v5 RPCA](https://satijalab.org/seurat/articles/integration.html) 从未拆层的 RNA 原始计数建立新对象，按技术批次 `batch` 拆层。保留原对象，比较同一批细胞的两种表示。

```r
library(Seurat)
z <- CreateSeuratObject(counts = counts, meta.data = meta)
z[["RNA"]] <- split(z[["RNA"]], f = z$batch)
z <- RunPCA(ScaleData(FindVariableFeatures(NormalizeData(z))))
z <- IntegrateLayers(z, method = RPCAIntegration, orig.reduction = "pca",
                     new.reduction = "integrated.rpca", dims = 1:20)
for (red in c("pca", "integrated.rpca")) {
    z <- RunUMAP(z, reduction = red, dims = 1:20, reduction.name = paste0("umap.", red))
    print(DimPlot(z, reduction = paste0("umap.", red), group.by = c("batch", "cell_type")))
}
```

**Python**　从[未整合对象](#降维与聚类) `b` 开始。用 [Scanpy 的 Harmony 接口](https://github.com/scverse/scanpy/blob/1.12.6/src/scanpy/external/pp/_harmony_integrate.py)和 `harmonypy==0.0.10` 调整 PCA，重建邻居图。

```python
import scanpy as sc
h = b.copy()
sc.external.pp.harmony_integrate(h, key="batch", random_state=0)
sc.pp.neighbors(h, use_rep="X_pca_harmony", random_state=0)
sc.tl.umap(h, random_state=0)
for obj in (b, h):
    sc.pl.umap(obj, color=["batch", "cell_type"])
```

**评估**　两例中的 `cell_type` 用独立标签或初注释。缺少标签时先比较基线簇。比较同类细胞内的批次分离，同时核对稀有群标记、已知类型的邻居组成和条件差异是否保留。生物差异消失时回查原表达，暂缓采用整合结果。后续分群要用选定的表示重建邻居图并另存簇标签。跨端传表示时，按唯一细胞键对齐各维坐标，不能从二维 UMAP 还原高维邻居图。差异检验仍取原始计数。

Python 用两批共 360 个模拟细胞跑通校正、邻居图与两套 UMAP，原表达、PCA 和基线图保持不变。未验证真实整合效果或 RPCA 拟合。

## 注释与标记

用未整合表达先定谱系，再分亚型。复用标记表前核对簇成员、比较对象、表达层和可测基因。子聚类后按当前成员重判。分开记录作者标签、参考预测、身份、状态和待核原因。

两端均用同物种、同面板计数，按实际基因标识和簇名替换示例。需同供者同条件对照时先分条件。无法分辨未测与零的标记不纳入比较。

**R**　以簇 `T` 为例，先将 `meta` 按计数列重排。下表每个供者分别列出簇外和簇内检出率，缺组为 NA。

```r
g <- c("CD3D", "TRAC", "CD79A", "MS4A1")
stopifnot(identical(colnames(counts), rownames(meta)))
det <- t(as.matrix(counts[g, , drop = FALSE])) > 0
a <- meta$cluster == "T"
lapply(split(seq_len(nrow(meta)), meta$donor), function(i) {
    group <- factor(a[i], levels = c(FALSE, TRUE))
    sapply(g, function(j) tapply(det[i, j], group, mean))
})
```

有适配的注释参考 `ref` 和列标签 `ref$label.main` 时，可用 [SingleR](https://bioconductor.org/books/release/SingleRBook/classic-mode.html) 对基因 × 细胞矩阵运行 `pred <- SingleR::SingleR(test = counts, ref = ref, labels = ref$label.main)`。参考需有已归一化的 `logcounts`。[查看得分](https://bioconductor.org/books/release/SingleRBook/annotation-diagnostics.html)用 `SingleR::plotScoreHeatmap(pred)`，保留 `pruned.labels` 的待定项。SingleR 未在本机试跑。

**Python**　在技能根目录用 [AnnData 环境](../README.md#单细胞与空间组学)运行[标记脚本](../scripts/omics_markers.py)，按 `var_names` 精确匹配，输出到新文件。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cluster --layer counts --positive CD3D TRAC --competing CD79A MS4A1 --out markers.tsv
```

`fraction_in/out` 比较同单位簇内外检出率，分母为 `measured_in/out`。无对照或缺测时相应比例为 NA。结合表达强度比较支持与竞争标记，冲突时区分混群、[同细胞共检出](#同细胞共检出)与环境背景。证据只支持上级类型时就停在该级。脚本不自动注释、检验或删细胞。

用[点图](#标记点图)看模式，逐样本核对是否由单个样本驱动。需要参考预测时，用覆盖目标组织和类型的本地 [CellTypist 模型](https://github.com/Teichlab/celltypist)。先核对基因名、物种和模型覆盖，另取质控后的全基因计数，按该工具要求归一化。以下接口未在本机运行。

```python
import celltypist
import scanpy as sc

q = adata.copy()
q.X = q.layers["counts"].copy()
sc.pp.normalize_total(q, target_sum=10000)
sc.pp.log1p(q)
pred = celltypist.annotate(q, model="reference.pkl", mode="prob match")
print(pred.predicted_labels["predicted_labels"].value_counts())
```

[多标签模式](https://celltypist.readthedocs.io/en/latest/celltypist.annotate.html)可返回零个、一个或多个标签。结合 `pred.probability_matrix` 与标记证据复核冲突，不强制把缺乏参考的类型分到最近类。跨端传标签时保留每个细胞的原预测与待定状态。两套模型的分数和阈值分别解释。

## 同细胞共检出

两个标记检出率各为 50%，阳性细胞可以完全相同或完全不同。在同一面板原始计数中选两个实测的不同基因，先按供者、簇划分，再数四种组合。

**R**　`counts` 和 `meta` 按同一细胞键对齐，`cluster` 是已定簇名。

```r
stopifnot(identical(colnames(counts), rownames(meta)))
pair <- t(as.matrix(counts[c("CD3D", "CD79A"), , drop = FALSE])) > 0
joint <- 1L + pair[, 1] + 2L * pair[, 2]
rows <- split(seq_len(nrow(meta)), list(meta$donor, meta$cluster), drop = TRUE)
lapply(rows, function(i) setNames(tabulate(joint[i], 4), c("neither", "a_only", "b_only", "both")))
```

**Python**　技能根目录下用 [AnnData 环境](../README.md#单细胞与空间组学)运行 `--pair`。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cluster --layer counts --pair CD3D CD79A --out joint.tsv
```

逐单位、逐簇看 `neither`、`a_only`、`b_only` 和 `both`。`measured_both` 只计两基因均实测的细胞，分母为零时共检出率 `fraction_both` 为 NA。计数大于零代表检出，双阳性不足以判定身份或双细胞。

四项和应等于共同实测数。按单位看分布时，先 `import pandas as pd`，执行 `pd.read_csv("joint.tsv", sep="\t").plot.scatter(x="cluster", y="fraction_both")`。极端值回查分母，重叠的点回表查各样本。

## 标记点图

只改名称或配色可沿用原值。合并亚群须按细胞键对齐新分组，从成员细胞重算表达和检出率。例如两群各检出 9/10 和 0/90，合并为 9/100。

**R**　对 RNA 的 `data` 层为文库大小归一化后 `log1p` 的 Seurat 对象，执行 [Seurat 点图](https://satijalab.org/seurat/reference/dotplot)。

```r
Seurat::DotPlot(r, assay = "RNA", features = c("FCGR3A", "CLEC4C", "TCF4"),
                group.by = "cell_type", scale = FALSE)
```

**Python**　使用 [Scanpy DotPlot](https://scanpy.scverse.org/en/stable/api/generated/scanpy.pl.dotplot.html) 时，`b.X` 为未整合的文库大小归一化后 `log1p` 表达，`cell_type` 为已核对分组。点大小表示组内大于零的比例，颜色表示全组细胞的对数表达均值，包含零值。若需逐样本看，先按样本与类型组合生成分组列。

```python
import scanpy as sc
markers = ["FCGR3A", "CLEC4C", "TCF4"]
dots = sc.pl.dotplot(b, markers, groupby="cell_type", use_raw=False,
                     expression_cutoff=0, mean_only_expressed=False,
                     standard_scale=None, dot_min=0, dot_max=1, return_fig=True)
dots.savefig("markers.pdf")
```

[公开教学子集](https://zenodo.org/records/15275834)中以 `raw_counts` 为输入，每细胞归一到 10,000 再 `log1p`。9,118 个细胞按两种类型汇总及按 10 个样本编号再分类型时，3 个基因的点大小和颜色均与逐细胞计算一致。未测基因不可补零。若按基因缩放，合并后重做缩放，保留[可编辑源稿](research.md#科研绘图与展示)。

**混用**　Seurat 关闭缩放后颜色取 `log1p(mean(x))`，上面的 Scanpy 用 `mean(log1p(x))`，其中 x 为线性归一化表达。若只切换绘图语言，传同一份组别、基因、分母、检出比例和颜色数值表，避免重复变换。此前本机 Seurat 5.5.1 生成了模拟点图和 DimPlot，但 R 退出异常，未通过完整验证。

## 组成与表达

问“某类细胞是否变多”看[组成](#细胞组成与差异丰度)。问“同类细胞内表达是否改变”先按样本[汇总计数](#pseudobulk-汇总)，已有汇总表就直接看[差异检验](#表达差异检验)。

### 细胞组成与差异丰度

固定可比母群和取样单位。只有筛过的目标群不能推全组织比例。两端共用 TSV，每行一个母群细胞，含全局唯一 `cell_id`、供者、条件和类型。未定标签显式填写并保留在母群。

**R**　按实际供者和条件汇总，只为有母群的组合计算比例。

```r
d <- read.delim("cells.tsv", colClasses = "character", na.strings = "")
stopifnot(!anyNA(d[c("cell_id", "donor", "condition", "cell_type")]),
          !anyDuplicated(d$cell_id), "pDC" %in% d$cell_type)
d$n_target <- as.integer(d$cell_type == "pDC")
d$n_parent <- 1L
p <- aggregate(cbind(n_target, n_parent) ~ donor + condition, d, sum)
p$fraction <- p$n_target / p$n_parent
stripchart(fraction ~ condition, data = p, vertical = TRUE, method = "stack")
```

离散类型的样本比例检验可参考 [propeller](https://bioconductor.org/packages/release/bioc/vignettes/speckle/inst/doc/speckle.html)。

**Python**　在技能根目录用标准库运行[组成脚本](../scripts/omics_composition.py)，按需加 `--plot`。

```sh
python scripts/omics_composition.py cells.tsv --by donor condition --type cell_type --target pDC --out proportions.tsv --plot proportions.svg
```

核对每个实际观测组的 `n_target / n_parent` 和图中分母。整表无目标先核名称和输入范围。有母群但没见目标时比例为零，该类型表达仍缺测。完全缺组不补零，需和样本表对照。图中每行是一个供者在一个条件下的观测，同一供者多次出现需保留配对。

只问比例就停。跨端只作图时传 `n_target`、`n_parent` 和 `fraction`，保留供者与条件两列。有独立重复再按问题选检验。多类型相对组成用完整的样本 × 类型计数表，参考 [pertpy 的 scCODA](https://pertpy.scverse.org/en/stable/tutorials/notebooks/sccoda.html)（本机未试跑）。连续状态选下面的邻域分析。单一目标比例表不足以做这两项分析。

### 邻域差异丰度

先沿[剑桥 Milo 课程](https://bioinformatics-core-shared-training.github.io/SingleCell_RNAseq_Apr26/SingleCell_Seurat_Base/Markdowns/11_Differential_Abundance.html)核对可比母群、样本编号和建图表示。邻域允许重叠，每个邻域按样本计数，设计表每个样本一行。缺生物重复时只展示分布。以下两条路线均未在本机试跑。

**R**　按 [miloR](https://bioconductor.org/packages/release/bioc/vignettes/miloR/inst/doc/milo_demo.html) 用 `buildGraph`、`makeNhoods`、`countCells` 得到邻域 × 样本表。按 `colnames(nhoodCounts(milo))` 排列设计表，`calcNhoodDistance` 沿用建图的表示和维数，再调用 `testNhoods`。

**Python**　按 [pertpy Milo](https://pertpy.scverse.org/en/stable/tutorials/notebooks/milo.html) 在已有近邻图上用 `make_nhoods`，`count_nhoods` 的 `sample_col` 传样本编号。核对 `mdata["milo"].obs` 的样本与设计，纯 Python 路线在 `da_nhoods` 指定 `solver="pydeseq2"`。

**评估**　明确参照组，结合 `logFC` 与 `SpatialFDR` 定位变化区域，画每个样本的贡献，检查是否由单一样本主导。相邻显著邻域可能共享细胞，不能把邻域数当成独立发现数。要解释表达变化，另做同一状态内的比较。

### pseudobulk 汇总

用审定细胞的全基因原始计数，选择一种路线汇总到新目录。两端同样输出 `counts.csv` 和 `samples.csv`。大型图谱沿用项目分块流程。

#### R 汇总

从基因 × 细胞的原始计数矩阵 `counts` 和细胞元数据 `meta` 运行[R 汇总函数](../scripts/omics_pseudobulk.R)。支持普通矩阵和 Matrix 数值型稀疏矩阵。按唯一细胞键将 `meta` 行对齐到计数列。默认按 `donor` 和 `cell_type` 求和，每组内 `condition` 须恒定。已有 Seurat 对象也可按[官方例子](https://satijalab.org/seurat/articles/de_vignette)用 `AggregateExpression`，交接时另配样本表。

```r
source("scripts/omics_pseudobulk.R")
samples <- pseudobulk_counts(counts, meta, "pb")
boxplot(n_cells ~ condition, data = subset(samples, cell_type == "pDC"))
```

#### Python 汇总

在技能根目录用 [AnnData 环境](../README.md#单细胞与空间组学)运行[汇总脚本](../scripts/omics_pseudobulk.py)。只有确认 X 为原始计数时才用 `--use-x` 替换 `--layer counts`。

```sh
python scripts/omics_pseudobulk.py cells.h5ad --by donor cell_type --metadata condition --layer counts --outdir pb
```

在 Python 中先 `import pandas as pd`，用 `pd.read_csv("pb/samples.csv").query("cell_type == 'pDC'").boxplot(column="n_cells", by="condition")` 看细胞量。

**交接**　配对时把 `condition` 加入 R 的 `by` 或 Python 的 `--by`，纵向数据还要加入实际时间点。将基因 × 组的计数列与样本表 `pseudobulk_id` 逐一核对，检查 `n_cells`、总计数、离群与缺组。组 ID 只在本次输出中有效，跨运行按供者、类型、条件及其他分层列匹配。只要汇总就停在两张表。

### 表达差异检验

参照[分细胞类型比较](https://bioconductor.org/books/3.19/OSCA.multisample/multi-sample-comparisons.html)确认独立重复。两端都可读取任一路线的汇总表。下例限于两组独立供者、单一类型、无需其他协变量，按实际值替换 `pDC`、`young` 和 `old`。缺重复只做描述。配对条件可另建 `~ donor + condition`，个体内恒定的年龄组不能与个体固定效应同时估计。

#### R 检验

用 [edgeR](omics-analysis.md#r-计数差异) 分析同一组 `counts.csv` 和 `samples.csv`。

```sh
Rscript scripts/omics_de.R counts pb/counts.csv pb/samples.csv --cell-type pDC --reference young --test old --outdir de-r
```

#### Python 检验

用 [PyDESeq2](omics-analysis.md#python-计数差异) 分析同一组表。

```sh
python scripts/omics_de.py counts pb/counts.csv pb/samples.csv --cell-type pDC --reference young --test old --outdir de-py
```

**评估**　正效应表示 old 高于 young。结合[结果表和诊断图](omics-analysis.md#bulk-转录)回看各供者。每次只校正当前比较内的检验。两法的过滤、归一化和统计检验不同。大类变化可能来自亚型组成，必要时在相同阶段内重比。多物种分开分析后按[同源映射](science.md#查基因与证据)对照方向。

若同时有细胞级和样本级的条件比较，参考 [Harvard Chan 差异分析课](https://hbctraining.github.io/Pseudobulk-for-scRNAseq-Quarto/lessons/09_DE_comparisons.html)。先对齐类型、对比方向和受检基因，单列未检验项。对仅细胞级显著的候选，画各供者的标准化表达并标出细胞数，检查是否集中在一个高回收样本。跨供者结论看能处理重复结构的模型，避免把同一批细胞的两种分析算作独立验证。

**混用实测**　320 个模拟细胞、8 位供者、两种类型。打乱元数据顺序后，R 的稀疏和稠密输入与 Python 汇总得到相同的 1,200 × 16 个计数及样本表。两端分别汇总再交给同一 PyDESeq2，pDC 的 1,199 个非零基因结果一致，80 个预设效应方向均正确。这项比较验证汇总与交接，不代表不同检验等价。

## 注释方法评估

评估[方法](omics-catalog.md#聚类与注释)对新供者的适用性时，在筛标记、选分辨率和定阈值前按供者留出，配对样本一起划分。全体选完方案再逐一留出只能评估敏感性。缺独立标签时报告覆盖率、冲突和一致性。

有独立标签时按细胞键合并成 `d`，在真值已知的细胞中逐供者核对预测与真实类型。用原始计数看覆盖，按行比例看误分去向，避免多数类掩盖稀有群。保留拒判和未预测项。

**R**　`lapply(split(d, d$donor), function(z) table(z$truth, z$prediction, useNA = "ifany"))`，按真实类型查看各预测列。

**Python**　按相同供者和真值范围统计。

```python
import pandas as pd
for donor, part in d.groupby("donor", observed=True):
    print(donor, pd.crosstab(part["truth"], part["prediction"].astype("string").fillna("未判")))
```

## 按需扩展

问分化方向查[轨迹与谱系](omics-analysis.md#轨迹与谱系)，找起点与方向依据。问机制查[调控与通讯](omics-analysis.md#调控与通讯)，核对分子覆盖、细胞组成和独立实验。免疫组库、scATAC 和多模态查[专题](omics-analysis.md#多模态与专题)，按测量单位和配对关系判断。

复核 pySCENIC 时，按唯一细胞键对齐 AUCell 活性与声明的细胞集合，注明缺失步骤。新推断先核对物种、基因组版本、转录因子与基序库。抽样试跑只说明流程可执行，不能代替全量推断。
