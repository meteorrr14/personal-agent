# 单细胞分析

[质控](#接手数据与质控) · [聚类](#降维与聚类) · [整合](#批次与整合) · [注释](#注释与标记) · [双标记](#同细胞共检出) · [点图](#标记点图) · [组成与表达](#组成与表达) · [邻域丰度](#邻域差异丰度) · [方法评估](#注释方法评估) · [扩展](#按需扩展)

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

`S4Vectors::metadata(e)$retain` 给出高计数保留界线。先区分高计数保留和依靠检验通过，再看未检验项。`Limited` 提示模拟精度受限，若影响判定就提高置换次数，不能把它当作细胞身份。计数档位太少时拐点可能无法估计，先查是否误拿了筛后矩阵或被分箱的读数，不能随意指定一个拐点。DropletUtils 1.28.1 试跑 3,020 个模拟条码，2,500 个低计数条码未给 FDR，470 个位于两条界线之间，50 个超过保留界线。模拟的上下限只用于核对各分支。

**环境 RNA**　按 [SoupX 官方示例](https://cran.r-project.org/web/packages/SoupX/vignettes/pbmcTutorial.html) 对同次捕获准备全条码矩阵 `m`、入选细胞计数 `cells` 和按条码命名的粗分群 `cl`。先确保基因与列键一致。若群体过于均一、缺少可靠的阴性群或估计贴近搜索边界，回查标记及污染分布，暂缓采用。只有筛后矩阵时可参考 [DecontX](https://bioconductor.org/packages/release/bioc/vignettes/decontX/inst/doc/decontX.html)。

```r
stopifnot(identical(rownames(m), rownames(cells)), all(colnames(cells) %in% colnames(m)),
          !anyDuplicated(names(cl)), !anyNA(cl[colnames(cells)]))
sc <- SoupX::SoupChannel(m, cells)
sc <- SoupX::setClusters(sc, cl[colnames(cells)])
set.seed(42)
sc <- SoupX::autoEstCont(sc)
adjusted <- SoupX::adjustCounts(sc, roundToInt = TRUE)
stopifnot(identical(dimnames(adjusted), dimnames(cells)))
```

在原始和校正矩阵并排看非目标群的背景信号、目标群标记及总量。保存估计值、随机种子和原始层。用 SoupX 1.6.2 的 `PBMC_sc` 从已有背景模型开始，以 `PBMC_metaData$Cluster` 按条码回填 12 群，2,170 个细胞的键均保留，估计污染比例为 0.062。该比例不能移用到其他文库。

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

`sce` 为 SingleCellExperiment，`colData` 的 `capture` 标明实际捕获。按 [scDblFinder 官方示例](https://plger.github.io/scDblFinder/articles/scDblFinder.html)分捕获检测。

```r
set.seed(42)
q <- scDblFinder::scDblFinder(sce, samples = "capture",
    BPPARAM = BiocParallel::SerialParam(RNGseed = 42))
table(q$capture, q$scDblFinder.class, useNA = "ifany")
boxplot(q$scDblFinder.score ~ q$capture, ylab = "Doublet score")
```

**版本与实测**　用两次 `mockDoubletSCE(dbl.rate=0.1, ngenes=300)` 模拟独立捕获后合并。在 xgboost 3.2.1.1 下，scDblFinder 1.21.2 出现已移除 `label` 等参数的警告。隔离试用 [scDblFinder](https://bioconductor.org/packages/release/bioc/html/scDblFinder.html) 1.24.10 后未再出现。1,035 个条码均按原键返回，两个捕获分别标记 15 和 11 个双细胞。运行日志遇到参数被忽略时先检查包的依赖版本，不能只看是否生成分数。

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

下一步要从计数重算时，传原对象或[稀疏计数和两轴 ID](omics-analysis.md#跨语言传稀疏矩阵)，质控指标另按细胞键对齐。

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

已有审定标签且只需分组汇总时跳过。用质控后保留细胞的全基因原始计数建未整合基线。保留全基因是为了以后查标记和做汇总，PCA 只用高变基因。两端都先将每个细胞归一至 10,000 后取 log1p。主成分数看解释方差和载荷，邻居数要兼顾样本规模与小群。以下参数用于演示，单档分析在 R 中传 `resolutions = 0.6`，Python 中传 `resolutions=[0.6]`。

**R**　按 [Seurat](https://satijalab.org/seurat/articles/pbmc3k_tutorial) 的 VST 高变基因、缩放、PCA、共享近邻图和 Louvain 分群。[R 函数](../scripts/omics_cluster.R)按细胞键将 `meta` 的行对齐到基因 × 细胞的 `counts` 列，特征名若会被 Seurat 改写，先保留映射再传入。Windows 启动提示见 [R 环境](../README.md#r-环境)。

```r
source("scripts/omics_cluster.R")
r <- cluster_cells(counts, meta, n_pcs = 30, k = 15,
                   resolutions = c(0.4, 0.6, 0.8, 1, 1.2))
Seurat::DimPlot(r, group.by = "cluster_0.8")
table(r$cluster_0.8, r$cluster_1)
```

**Python**　[Scanpy](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html) 在对数归一化矩阵上按离散度选高变基因，PCA 后在近邻图上做 Leiden。[Python 函数](../scripts/omics_cluster.py)从细胞 × 基因的 `adata` 新建基线对象，`b.X` 是对数归一化表达，`b.layers["counts"]` 保留原始计数。确认 X 存原始计数时才用 `layer=None`。若研究设计需要分批次选择高变基因，给函数传入 `batch_key="capture"`（换成实际列名）。该选项只影响高变基因选择。

```python
import pandas as pd
import scanpy as sc
from scripts.omics_cluster import cluster_cells

b = cluster_cells(adata, layer="counts", n_pcs=30, k=15,
                  resolutions=[0.4, 0.6, 0.8, 1, 1.2])
sc.pl.umap(b, color=["cluster_0.8"])
print(pd.crosstab(b.obs["cluster_0.8"], b.obs["cluster_1"]))
```

### 分辨率敏感性

参考 [Harvard Chan 聚类课](https://hbctraining.github.io/Intro-to-scRNAseq/lessons/10_clustering.html)，同一端固定细胞、图、算法和种子，只改变分辨率。每档保留一列标签，避免覆盖。检查时把样本、捕获批次和质控指标分别画在同一嵌入上。已有独立标记再看各样本的检出比例，缺乏跨样本支持的细分先保留上级标签。连续状态的局部变化另见[邻域差异丰度](#邻域差异丰度)。

**读交叉表**　沿行看拆分，沿列看合并。跨端导出唯一细胞键和所选标签，按键对齐后交叉制表。Seurat 与 Scanpy 的高变基因、邻域和聚类算法有差别，同号簇、同一分辨率都不能直接配对。需要下游的 `cluster` 列时，明确指定采用哪一档并保留原列。

**公开子集实测**　[GSM4494902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4494902) 两只 WT 小鼠共 1,832 个细胞，31,053 个基因。按上例两端各选 2,000 个高变基因。逐细胞的样本和 UMI 数一致，总计 14,774,429 UMI。五档分辨率下 Seurat 得到 5、6、9、9、11 簇，Scanpy 得到 4、6、10、10、13 簇。两端 0.8 到 1.0 的簇数都没变，Scanpy 中某簇的 94 个细胞仍分到了三簇，分别有 91、2、1 个。分群数量本身不能决定方法优劣。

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

后续选择 RPCA 时执行 `z <- FindNeighbors(z, reduction = "integrated.rpca", dims = 1:20)`，再用 `z <- FindClusters(z, resolution = 0.6, cluster.name = "cluster_rpca")`。要按整层读取计数时先用 `z <- JoinLayers(z)`，按键核对原始层。

**Python**　从[未整合对象](#降维与聚类) `b` 开始。用 [Scanpy 的 Harmony 接口](https://github.com/scverse/scanpy/blob/1.12.6/src/scanpy/external/pp/_harmony_integrate.py)和 `harmonypy==0.0.10` 调整 PCA，重建邻居图。

```python
import scanpy as sc
h = b.copy()
sc.external.pp.harmony_integrate(h, key="batch", random_state=0)
sc.pp.neighbors(h, use_rep="X_pca_harmony", random_state=0)
sc.tl.leiden(h, key_added="cluster_harmony", resolution=0.6, flavor="igraph",
             directed=False, n_iterations=2, random_state=0)
sc.tl.umap(h, random_state=0)
for obj in (b, h):
    sc.pl.umap(obj, color=["batch", "cell_type"])
```

**评估**　两例中的 `cell_type` 用独立标签或初注释。缺少标签时先比较基线簇。比较同类细胞内的批次分离，同时核对稀有群标记、已知类型的邻居组成和条件差异是否保留。生物差异消失时回查原表达，暂缓采用整合结果。后续分群要用选定的表示重建邻居图并另存簇标签。跨端传表示时，按唯一细胞键对齐各维坐标，不能从二维 UMAP 还原高维邻居图。差异检验仍取原始计数。

**小样本实测**　两端用相同 320 个模拟细胞、8 位供者做两批测试，每批各 80 个 pDC 和 80 个 NK。Seurat 默认权重邻居数超过可用锚点细胞，核对两批确有可比类型后，本例在 `IntegrateLayers` 里设置 `k.weight = 30` 后跑通。对缺少共同类型的数据，先改比较范围。Harmony 能收敛，但近邻图仍不连通。两端重建图和绘图均完成，原始计数未变，两端各 8 个簇仍分别只见一个批次。此例只能证明接口可用，不能认定批次影响已经消除。

### 同类邻居与跨批次邻居

参考[单细胞整合指南](https://www.sc-best-practices.org/cellular-structure/integration/)，将类型保留与批次混合分开看。下例对未整合和校正后的高维表示各做一次。同一批细胞、同一邻居数，`x` 的行名和 `meta` 的行名均为唯一细胞 ID，`meta` 含 `batch` 与 `cell_type`。未知类型先标为缺失。用未参与建图的标签评测。标签来自本图时只能描述。

```r
source("scripts/omics_cluster.R")
i <- BiocNeighbors::findKNN(as.matrix(x), k = 15)$index
nn <- matrix(rownames(x)[i], nrow(x), dimnames = list(rownames(x), NULL))
z <- neighbor_support(nn, meta)
print(aggregate(z[c("fraction_same", "fraction_cross_in_type")],
                z[c("batch", "cell_type")], mean, na.rm = TRUE))
```

```python
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from scripts.omics_cluster import neighbor_support
i = NearestNeighbors(n_neighbors=15).fit(x).kneighbors(return_distance=False)
nn = pd.DataFrame(x.index.to_numpy()[i], index=x.index)
z = neighbor_support(nn, meta)
print(z.groupby(["batch", "cell_type"], observed=True)[["fraction_same", "fraction_cross_in_type"]].mean())
```

[BiocNeighbors](https://bioconductor.org/packages/release/bioc/vignettes/BiocNeighbors/inst/doc/userguide.html) 和 [scikit-learn](https://scikit-learn.org/stable/modules/generated/sklearn.neighbors.NearestNeighbors.html) 在上述用法中排除自身。已有 WNN 等实际邻居时直接传同形状的邻居 ID 表，保留建图时的度量。遇到边界距离并列，两端要逐行复算时共享同一张邻居表。

`fraction_same` 在已知标签的邻居中算同类比例，`fraction_cross_in_type` 只在同类邻居中算跨批比例。分母为零保留缺失，核对 `comparable` 和 `same_type`。按细胞类型和批次画校正前后散点，结合每群样本数与技术批次占比判断。某类只来自一批时无法评价该类的混合。混合改善但稀有群同类比例下降时，回到未校正表示和原标记复核。

**实测**　取[下节](#注释与标记)两个教学批次共 509 个细胞，原始计数归一到 10,000 后 log1p，以同一份 20 维 PCA 各找 15 个邻居。打乱元数据行序后，两端逐细胞计数一致。这里验证邻居统计，不据此断言两个批次应当合并。

## 注释与标记

用未整合表达先定谱系，再分亚型。复用标记表前核对簇成员、比较对象、表达层和可测基因。子聚类后按当前成员重判。分开记录作者标签、参考预测、身份、状态和待核原因。

两端均用同物种、同面板计数，按实际基因标识和簇名替换示例。需同供者同条件对照时先分条件。无法分辨未测与零的标记不纳入比较。

**R**　在技能根目录载入[标记脚本](../scripts/omics_markers.R)。用基因 × 细胞的原始计数（可为稀疏矩阵），按列名匹配 `meta` 的行名。先算所有簇，再选目标簇，保留同一供者的其余细胞作为背景。

```r
source("scripts/omics_markers.R")
markers <- marker_detection(counts, meta, "donor", "cluster",
                            positive = c("CD3D", "TRAC"), competing = c("CD79A", "MS4A1"))
subset(markers, cluster == "T")
```

**参考注释**　按 [SingleR 的单细胞参考流程](https://bioconductor.org/books/release/SingleRBook/sc-mode.html)，`test` 和 `ref` 是有 `logcounts` 的 SingleCellExperiment，`ref$annotated` 是参考类型。若参考为汇总样本，按[经典模式](https://bioconductor.org/books/release/SingleRBook/classic-mode.html)选择对应标记策略。

```r
pred <- SingleR::SingleR(test = test, ref = ref, labels = ref$annotated, de.method = "wilcox")
stopifnot(identical(rownames(pred), colnames(test)))
print(table(test$annotated, pred$pruned.labels, useNA = "ifany"))  # 测试集有原注释时
SingleR::plotScoreHeatmap(pred)
```

保留原预测、`pruned.labels` 和 `delta.next`。[自动拒判](https://bioconductor.org/books/release/SingleRBook/annotation-diagnostics.html)可能漏掉整群系统性误分。用[教学子集](https://zenodo.org/records/15275834)的原始计数做 `scuttle::logNormCounts`，以 `pbmcscorofour` 的 387 个细胞为参考，`bmcoro` 的 122 个细胞测试。SingleR 2.10.0 没有拒判，但有 26 个标签与原注释不同。先检查这 26 个细胞的正向和竞争标记，再按[注释方法评估](#注释方法评估)追溯参考覆盖。原注释不是独立真值。

**Python**　在技能根目录用 [AnnData 环境](../README.md#单细胞与空间组学)运行[标记脚本](../scripts/omics_markers.py)，按 `var_names` 精确匹配，输出到新文件。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cluster --layer counts --positive CD3D TRAC --competing CD79A MS4A1 --out markers.tsv
```

两端按 `unit`、`cluster`、`gene` 对表。`fraction_in/out` 比较同单位簇内外检出率，分母为 `measured_in/out`。无对照或缺测时相应比例为 NA。结合表达强度比较支持与竞争标记，冲突时区分混群、[同细胞共检出](#同细胞共检出)与环境背景。证据只支持上级类型时就停在该级。脚本不自动注释、检验或删细胞。

用[点图](#标记点图)看模式，逐样本核对是否由单个样本驱动。需要参考预测时，用覆盖目标组织和类型的本地 [CellTypist 模型](https://github.com/Teichlab/celltypist)。先核对基因名、物种和模型覆盖，另取质控后的全基因计数，按该工具要求归一化。使用可信本地模型时写成带正斜杠的路径，如 `./reference.pkl`，Windows 绝对路径可用 `Path(...).resolve().as_posix()`。在 [CellTypist 1.7.1](https://celltypist.readthedocs.io/en/latest/_modules/celltypist/models.html) 中，裸文件名会先查内建目录，空缓存实测触发批量下载。使用下例本地路径，在空缓存下读回自己训练的模型并复现 122 个标签，全程没有请求模型目录。

```python
import celltypist
import scanpy as sc

q = adata.copy()
q.X = q.layers["counts"].copy()
sc.pp.normalize_total(q, target_sum=10000)
sc.pp.log1p(q)
pred = celltypist.annotate(q, model="./reference.pkl", mode="prob match")
print(pred.predicted_labels["predicted_labels"].value_counts())
```

[多标签模式](https://celltypist.readthedocs.io/en/latest/celltypist.annotate.html)可返回零个、一个或多个标签。结合 `pred.probability_matrix` 与标记证据复核冲突，不强制把缺乏参考的类型分到最近类。跨端传标签时保留每个细胞的原预测与待定状态。两套模型的分数和阈值分别解释。

**同一批次划分的对照**　有标注参考时也可按 [CellTypist 的训练接口](https://celltypist.readthedocs.io/en/latest/celltypist.train.html)用独立参考建模。参考 `ref` 与查询 `q` 均按上例处理，只用参考标签训练。下面的 `q.obs["annotated"]` 是留给核对的既有注释，没有既有标签时改看标记与分数分布。

```python
import celltypist
import pandas as pd
model = celltypist.train(ref, labels="annotated", n_jobs=1, max_iter=1000)
pred = celltypist.annotate(q, model=model, mode="prob match", p_thres=0.5)
labels = pred.predicted_labels["predicted_labels"].reindex(q.obs_names)
print(pd.crosstab(q.obs["annotated"], labels, dropna=False))
```

沿用上面 387 个参考、122 个测试细胞的划分，CellTypist 1.7.1 的训练在 scikit-learn 1.10.0 下因 [multi_class 参数移除](https://scikit-learn.org/1.7/modules/generated/sklearn.linear_model.LogisticRegression.html)中断。单独环境用 1.7.2 完成，原注释的 92 个单核细胞中 1 个预测为 pDC，30 个 pDC 中 2 个预测为单核细胞。该小例只有两类、一个测试批次，原注释也可能有误。不能据此排名模型。

## 同细胞共检出

两个标记检出率各为 50%，阳性细胞可以完全相同或完全不同。在同一面板原始计数中选两个实测的不同基因，先按供者、簇划分，再数四种组合。

**R**　`counts` 和 `meta` 按同一细胞键对齐，`cluster` 是已定簇名。

```r
source("scripts/omics_markers.R")
joint <- marker_detection(counts, meta, "donor", "cluster", pair = c("CD3D", "CD79A"))
stopifnot(with(joint, all(neither + a_only + b_only + both == measured_both)))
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

**混用**　[Seurat](https://github.com/satijalab/seurat/blob/main/R/visualization.R) 关闭缩放后颜色取 `log1p(mean(x))`，上面的 Scanpy 用 `mean(log1p(x))`，其中 x 为线性归一化表达。只切换绘图语言时，传同一张表。两个[标记脚本](#注释与标记)都可从完整原始计数算 `mean_log1p_10k`，对应 [每细胞归一到 10,000](https://scanpy.scverse.org/en/stable/api/generated/scanpy.pp.normalize_total.html) 后再取对数的组内均值。先处理缺测计数和零文库，不要先截取标记基因。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cell_type --layer counts --positive CLEC4C TCF4 --competing FCGR3A --dot-values --out dots.tsv
```

```r
source("scripts/omics_markers.R")
# 读 Python 的结果，或直接在 R 中计算，二选一
dots <- read.delim("dots.tsv", colClasses = c(unit = "character", cluster = "character", gene = "character"))
# dots <- marker_detection(counts, meta, "donor", "cell_type", c("CLEC4C","TCF4"), "FCGR3A", dot_values = TRUE)
pdf("sample_markers.pdf", width = 8, height = 7)
marker_dotplot(dots)
dev.off()
```

图上叉号表示未测，空白表示检出率为零。本机对上述 9,118 个细胞的 60 个点和 20 组 CLEC4C、TCF4 共检出交叉表做了双端核对。打乱 R 元数据后计数仍一致，比例和统一色值的最大绝对差小于 5 × 10⁻¹⁵。另用 Seurat 5.5.1 画两种类型的 6 个点，检出比例和颜色与按其自身公式复算一致。

## 组成与表达

问“某类细胞是否变多”看[组成](#细胞组成与差异丰度)。问“同类细胞内表达是否改变”先按样本[汇总计数](#pseudobulk-汇总)，已有汇总表就直接看[差异检验](#表达差异检验)。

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

[公开教学子集](https://zenodo.org/records/15275834)中，9,118 个细胞按 `batch` 和 `tissue` 分组，R 与 Python 对 10 组 pDC 比例及两种类型共 20 行计数、分母逐项核对一致。`batch` 是教学样本编号，不能据此认定独立供者。两种统计检验未在本机试跑。

**离散类型的演示**　用[下例](#邻域差异丰度)的 `meta` 把 `Block` 当作类别。各样本先求比例，不能合并两组的所有细胞直接比较。只用在独立样本上，存在重复测量时另建配对设计。

```r
fractions <- prop.table(table(meta$Sample, meta$Block), margin = 1)
p <- speckle::propeller(clusters = meta$Block, sample = meta$Sample,
                        group = factor(meta$Condition, levels = c("A", "B")),
                        transform = "asin")
print(p[, c("PropMean.A", "PropMean.B", "PropRatio", "FDR")])
```

speckle 1.8.0 在六个模拟样本上，B1 的 A 组和 B 组样本均值分别为 0.5385 和 0.0756，`PropRatio` 为 A 除以 B，约 7.12。换成 B 相对 A 时要改方向，不能直接沿用该比值。

### 邻域差异丰度

先沿[剑桥 Milo 课程](https://bioinformatics-core-shared-training.github.io/SingleCell_RNAseq_Apr26/SingleCell_Seurat_Base/Markdowns/11_Differential_Abundance.html)核对可比母群、样本编号和建图表示。细胞可以进入多个邻域，按邻域统计各样本细胞数。设计表每个样本一行，缺生物重复时只展示分布。下例两组独立样本，配对或有协变量时先调整设计。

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

**交接与实测**　按细胞键带出细胞 × 邻域成员矩阵和样本分组，乘以样本指示矩阵复算。R 的 `nhoodCounts(m)` 为邻域 × 样本，Python 的 `md["milo"].X` 为样本 × 邻域。各自生成的邻域不能按序号合并。

用 900 个模拟细胞、6 个样本，每组 3 个重复。miloR 2.4.1 生成 40 个邻域，共计 3,061 次成员归属。pertpy 1.4.0 生成 47 个，共计 3,515 次。各自的成员表交给另一端重算均逐项相同。Python 用 PyDESeq2 0.7.0 时在似然比检验处缺少 `pydeseq2.utils`，隔离使用 0.5.4 可以完成。示例中离散度趋势改用均值拟合，报告模型时保留该提示。基础环境的 bulk 分析继续用原版本。

**评估**　核对条件编码和效应方向，结合 `logFC` 与 `SpatialFDR` 定位变化区域，画每个样本的贡献，检查是否由单一样本主导。相邻显著邻域可能共享细胞，不能把邻域数当成独立发现数。要解释表达变化，另做同一状态内的比较。

### pseudobulk 汇总

用审定细胞的全基因原始计数，选择一种路线汇总到新目录。两端同样输出 `counts.csv` 和 `samples.csv`。R 的 `min_cells` 与 Python 的 `--min-cells` 默认保留所有实测组。仅在设计明确时设最低细胞数，过滤后重新核对供者和配对是否完整，不把过滤掉的组记成零表达。大型图谱沿用项目分块流程。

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

**配对交接实测**　为检查文件衔接，另将 320 个模拟细胞的样本编号重新编码为 4 对、两类细胞。打乱 R 元数据行序，按供者、类型、条件汇总，最低细胞数设为 10。两端导出的 1,200 × 16 计数矩阵和 16 行样本表完全一致。交换 CSV 后选 pDC，两端均读出 4 个完整配对，编号的前导零保留。此例只用于数据交接。

### 表达差异检验

参照[分细胞类型比较](https://bioconductor.org/books/3.19/OSCA.multisample/multi-sample-comparisons.html)确认独立重复。两端都可读取任一路线的汇总表。下例限于两组独立供者、单一类型、无需其他协变量，按实际值替换 `pDC`、`young` 和 `old`。缺重复只做描述。同一批供者各有两个条件时，先把 `condition` 加入汇总分组。核对供者 × 条件表后，按[完整配对](omics-analysis.md#bulk-转录)在任一端加 `--paired`，将参照和比较条件换为实际值。若某供者一个条件下没有该类型，先检查缺组，不能填零。两组来自不同供者的年龄比较仍用独立设计。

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
