# 组学专题分析

[轨迹与谱系](#轨迹与谱系) · [调控与通讯](#调控与通讯) · [矩阵交接](#跨语言传稀疏矩阵) · [多模态](#多模态与专题) · [跨组学预测](#同一样本的两种组学) · [scATAC](#独立-scatac) · [免疫受体](#免疫受体的配对分母) · [bulk 转录](#bulk-转录) · [蛋白丰度](#蛋白丰度) · [统计与建模](#统计与建模) · [异质图对照](#异质图对照)

按问题选一节。同一步任选 R 或 Python，换语言时按该节说明传表。示例使用已读入的对象，打开官方教程可查数据准备和完整调用。除标明试跑的段落外，只核过来源。保留实际输入版本、样本分组、分析参数与结果表，图从同一份结果生成。

## 轨迹与谱系

先在可比的群和样本里检查状态是否连续、各供者覆盖哪些阶段。只有离散群、断点仅靠一个批次连接或缺少起点依据时，先报告连通性。用已知早期阶段、采样时间或独立标记选候选根 `root_id`，记录依据和建图条件。沿用原始细胞键，子集或重排行后重新定位，不能沿用旧行号。

### R 拟时序

从完成 UMAP、聚类与分区的 Monocle 3 对象 `cds` 开始。[学习主图](https://cole-trapnell-lab.github.io/monocle3/docs/trajectories/)后用 [R 函数](../scripts/omics_trajectory.R)换根复算。下面假设分化路径不闭环。指定的[根细胞映射到主图节点](https://github.com/cole-trapnell-lab/monocle3/blob/master/R/order_cells.R#L118-L126)，该细胞的值未必恰好为零。

```r
source("scripts/omics_trajectory.R")
cds <- monocle3::learn_graph(cds, close_loop = FALSE)
order_r <- monocle_cells(cds, root_id)
print(table(order_r$partition, is.finite(order_r$pseudotime)))
cds$time_r <- order_r$pseudotime
print(monocle3::plot_cells(cds, color_cells_by = "time_r", label_cell_groups = FALSE))
write.csv(order_r, "monocle.csv", row.names = FALSE)
```

### Python 拟时序

从已有近邻图的 `adata` 开始。参考 [Scanpy 小鼠造血教程](https://scanpy.scverse.org/en/stable/tutorials/trajectories/paga-paul15.html)，用分类列 `state` 做 PAGA 看连接。[Python 函数](../scripts/omics_trajectory.py)只在根所在的连通分量计算扩散映射和 [DPT](https://scanpy.scverse.org/en/stable/api/generated/scanpy.tl.dpt.html)，两步使用相同维数。若使用自定义图，两步传同一 `neighbors_key`。绘图需要已有 UMAP。

```python
import scanpy as sc
from scripts.omics_trajectory import dpt_cells

sc.tl.paga(adata, groups="state")
sc.pl.paga(adata, color="state")
order_py = dpt_cells(adata, root_id, n_dcs=10)
adata.obs["time_py"] = order_py.set_index("cell_id")["pseudotime"]
sc.pl.umap(adata, color=["state", "time_py"])
order_py.to_csv("dpt.csv", index=False)
```

### 分支内排序比较

两端都保留 `cell_id`、`method`、`root_id`、`partition` 和 `pseudotime`。分区编号仅在各自方法内有效。没有根的分区保留缺失，不能填成末端。用已核实的同一分支细胞键 `branch_ids` 选定范围，按键带回供者和阶段。跨方法或换根时只比较共同有有限值的细胞，原始时间值不可直接拼接。

任选一端比较，两端都按[平均秩计算 Spearman 相关](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/cor.html)，将秩除以共同可排序的细胞数。只换根时直接传两次的结果。跨语言时传下面用到的 CSV。

**在 R 中比较**　已有 `order_r` 时读 Python 表，`branch_ids` 为该分支细胞 ID 向量。

```r
source("scripts/omics_trajectory.R")
order_py <- read.csv("dpt.csv", colClasses = c(cell_id = "character", root_id = "character"))
res <- compare_orders(order_r, order_py, branch_ids)
print(with(res$check, table(left_status, right_status)))
print(res$rho)
```

**在 Python 中比较**　已有 `order_py` 时读 R 表。

```python
import pandas as pd
from scripts.omics_trajectory import compare_orders

order_r = pd.read_csv("monocle.csv", dtype={"cell_id": str, "root_id": str},
                      keep_default_na=False, na_values={"pseudotime": ["NA", ""]})
check, rho = compare_orders(order_r, order_py, branch_ids)
print(pd.crosstab(check.left_status, check.right_status), rho)
print(check[["left_rank", "right_rank"]].groupby(adata.obs["state"], observed=True).median())
```

先查未入表（`absent`）和无有限值（`nonfinite`）是否集中在某群，再读 Spearman 相关与群内秩分布。某群位置分歧时按阶段画小提琴图，换另一合理的根或移去主导队列重建图。方向不稳只报告连接。参考 [Theis Lab 骨髓例](https://www.sc-best-practices.org/trajectories/pseudotemporal/)比较本次 DPT 与预计算的 Palantir 时，注明建图和起点可能不同。排序一致也不能据此认定亲缘关系。

**公开数据实测**　从 [Paul 等的小鼠数据](https://pubmed.ncbi.nlm.nih.gov/26627738/)（`sc.datasets.paul15()`）按原注释选 7MEP 与 1–6Ery，共 1,262 个细胞。全体预置根位置 840 原为 W37022，取子集后同一位置成了 W38144。演示改用 7MEP 中的 W31105。每细胞归一到 10,000 后取 log1p，以 20 个主成分、15 个邻居建图。Scanpy 1.12.6 生成的 UMAP 也交给 Monocle 3 1.4.26 聚类和建主图，随机种子为 0。

倒序传表后 1,262 个细胞均可排序。R 和 Python 对两张表算出的逐细胞相对秩一致，两个算法间的 ρ 为 0.925。1Ery 的秩中位数分别为 0.647（Monocle 3）和 0.907（DPT）。换 7MEP 中的 W31121 为根，各自与原排序的 ρ 为 0.99996 和 0.99898。这里复用了同一数据及嵌入，结果仅用于核对交接和起点敏感性。

**其他证据。** 有对齐的剪接与未剪接计数才考虑 [scVelo](https://scvelo.readthedocs.io/en/stable/VelocityBasics.html)，先看各群剪接比例，再结合相图检查流线方向。已有转移矩阵和终末状态可参考 [CellRank](https://cellrank.readthedocs.io/en/stable/notebooks/tutorials/estimators/700_fate_probabilities.html) 比较命运概率，注明所依赖的方向模型。要回答克隆亲缘问题，先找独立的[谱系记录](omics-catalog.md#轨迹与谱系)。

## 调控与通讯

### 基因集活性

核对物种、基因 ID 和集合覆盖。两条路线都按单个细胞的表达排名看集合成员是否集中靠前。记录排名范围、并列值处理及实际参与的基因。

**R**　参照 [AUCell](https://bioconductor.org/packages/release/bioc/vignettes/AUCell/inst/doc/AUCell.html)。`expr` 为全基因 × 细胞矩阵，`sets` 为以集合名命名的基因向量列表。按每个细胞的检出基因数确定排名截断 `k`。

```r
set.seed(42)
ranks <- AUCell::AUCell_buildRankings(expr, plotStats = FALSE)
scores <- AUCell::getAUC(AUCell::AUCell_calcAUC(sets, ranks, aucMaxRank = k))
hist(scores[1, ], breaks = 30)
```

**Python**　用 [decoupler AUCell](https://decoupler.scverse.org/en/stable/api/generated/decoupler.mt.aucell.html) 计算活性。输入 `adata.X` 为文库大小归一化、log1p 后的全基因表达，`net` 每行包含集合名 `source` 和成员基因 `target`。先看一个集合的分布。

```python
import decoupler as dc
q = adata.copy()
dc.mt.aucell(q, net[["source", "target"]], raw=False, n_up=k, tmin=5)
scores = q.obsm["score_aucell"]
scores.iloc[:, 0].hist(bins=30)
```

**混用与评估**　统一输出细胞键、集合名、得分和方法。R 的集合 × 细胞得分表与 Python 的细胞 × 集合方向相反。按供者与细胞类型复核，不跨实现套用阈值。没有清晰分界时保留连续分数。未达到最小覆盖数的集合不补零，富集不能证明直接调控。两端比较时先统一排名截断 `k` 和入选集合。AUCell 1.30.1 与 decoupler 2.3.1 用下节的 30 个模拟观测和 5 个无符号集合，取 `k=5`、Python `tmin=3`，得分最大绝对差小于 10⁻¹⁴。T5 得分恒定，不能计算秩相关。另用 300 个模拟细胞核过 Python 直方图。

### 有方向的转录因子活性

若关心上调与下调靶点是否共同支持同一方向，用[单变量线性模型 ULM](https://decoupler.scverse.org/en/stable/api/generated/decoupler.mt.ulm.html)。只有无方向的成员列表时用[集合活性](#基因集活性)。已在看单个基因的表达时直接用原结果。

`x` 每行一个样本或有符号对比，每列一个唯一基因，保留完整可测背景。不能只传显著基因。核对物种和 ID，`net` 包含 `source`、`target`、`weight`，正负号代表资源给出的调控方向。参考 [CollecTRI](https://decoupler.scverse.org/en/stable/api/generated/decoupler.op.collectri.html)，记下版本、复合体处理和适用范围。同一条边有冲突先查来源。确实测了的非靶基因在模型中权重为零，没测的靶点只计入资源总数。

**R**　[小矩阵实现](../scripts/omics_signals.R)用带截距的线性模型取斜率 t 值。大矩阵可用 [decoupleR](https://saezlab.github.io/decoupleR/reference/run_ulm.html)，其输入需转成基因 × 样本。

```r
source("scripts/omics_signals.R")
a <- signed_activity(x, net, min_targets = 5)
print(a$coverage)
print(head(a$scores))
```

**Python**　[同一接口](../scripts/omics_signals.py)调用 decoupler，保留输入的背景列。

```python
from scripts.omics_signals import signed_activity
scores, coverage = signed_activity(x, net, min_targets=5)
print(coverage, scores.head())
```

先看各因子的 `measured / targets`，低于最小靶点数的因子只留覆盖，不能记成零活性。沿样本或对比画得分散点图，保留方向，检查是否只靠个别大权重靶点。基因间相关、共用靶点和细胞组成都会影响得分。这个 t 值描述网络一致性，不能替代供者层检验或直接结合证据。

**两端实测**　[decoupler 2.3.1 教学例](https://decoupler.scverse.org/en/stable/api/generated/decoupler.ds.toy.html)用 `a, net = dc.ds.toy(seed=42)` 和 `x = a.to_df()`，仅为小示例把最小靶数设为 3。30 个观测、20 个基因、5 个因子，另用 `decoupleR::run_ulm(t(x), net, .mor=weight, minsize=3)`（2.14.0）复算。三种实现 150 个得分的最大绝对差小于 10⁻¹³。反转边的方向，得分随之反号。

### 细胞间表达关联

对每个样本分开推断。先查样本、群大小、物种、基因命名和配体受体资源，再用全基因的归一化 log1p 表达。不要把不同样本的两个群凑成一条通讯。固定资源和方法，检查复合体各亚基。以下用 20 个细胞、10% 表达比例、100 次置换做小规模演示，实际按群大小和分析目标选定。

**R**　[LIANA](https://saezlab.github.io/liana/articles/liana_tutorial.html) 中 `one` 是一个已设好身份和表达层的单样本对象。核对[筛选参数](https://saezlab.github.io/liana/reference/liana_wrap.html)。标准化列名后保留本方法的 `aggregate_rank`。

```r
# 此处 one 是 logcounts 以自然对数计算、已设置 colLabels 的 SingleCellExperiment
set.seed(42)
res <- liana::liana_wrap(one, min_cells = 20, expr_prop = 0.1, return_all = FALSE,
                          base = exp(1), permutation.params = list(nperms = 100, parallelize = FALSE))
tbl <- as.data.frame(liana::liana_aggregate(res))
names(tbl)[names(tbl) == "ligand.complex"] <- "ligand_complex"
names(tbl)[names(tbl) == "receptor.complex"] <- "receptor_complex"
tables[[sid]] <- tbl
```

**Python**　[LIANA+](https://liana.scverse.org/en/stable/tutorials/notebooks/basic_usage.html) 的 `one.X` 已做归一化和 log1p，`one.obs["cell_type"]` 是细胞类型。小批试跑先看内存，评分可能把稀疏矩阵转为稠密。

```python
import liana as li
tables[sid] = li.mt.rank_aggregate(
    one, groupby="cell_type", resource_name="consensus", use_raw=False,
    min_cells=20, expr_prop=0.1, n_perms=100, seed=42, inplace=False)
```

**按样本核对**　运行前在 R 或 Python 分别初始化 `tables <- list()` 或 `tables = {}`，只按样本 ID `sid` 收录已完成的结果。保留全部样本的细胞表 `cells`，列为 `sample` 和 `cell_type`。选定一条有方向的组合，按原表核实完整复合体名，使用对应打分列。同一张表可以在两端复核。

```r
source("scripts/omics_signals.R")
z <- interaction_support(cells, tables, sender, receiver, ligand, receptor,
                         score = "aggregate_rank", min_cells = 20)
print(table(z$status))
```

```python
from scripts.omics_signals import interaction_support
z = interaction_support(cells, tables, sender, receiver, ligand, receptor,
                        score="magnitude_rank", min_cells=20)
print(z.status.value_counts())
```

`too_few_cells` 先查缺群与组成，`no_result` 查未跑或失败的样本，`not_returned` 查资源和表达筛选，`unscored` 查分数缺失。仅把 `returned` 画到[样本点图](https://liana.scverse.org/en/stable/generated/liana.pl.dotplot_by_sample.html)，同时列出各组实际覆盖的供者。聚合排名越小越靠前，方法和候选范围不同就分开看。表达关联不能证明分泌、接触或因果。

**公开样例**　[教学子集](https://zenodo.org/records/15275834)用原始计数归一到每细胞 10,000 后 log1p。LIANA+ 2.1.2 的 consensus 资源按上例在 `bmcoro`、`pbmcscorofour` 两个批次分别返回 361、732 个有向组合，同键重叠 293 个。以 pDC → Non_Classical_Monocyte 的 APP 与 CD74 为核对例，第三批 `pbmcsacuteone` 只有 13 个 pDC，记为细胞不足。两端读入上述输出得到一致的三批覆盖。[R LIANA 0.1.14](https://github.com/saezlab/liana/tree/6cab46c54234f861ea176c3de77c4b8aa45ecb3d) 另在相同两批数据上独立运行，分别返回 409、806 个组合，跨批重叠 337 个。两端的默认资源和汇总方式需分别记录，不能直接比较排名数值，批次也不能当作独立供者。

## 多模态与专题

### 同细胞 RNA 与蛋白

按捕获与条码唯一配对，核对两种模态的细胞顺序。分别质控、归一化和降维，保留单模态对照。少测一种模态不能补零后配对。只有同供者、不同细胞的独立蛋白组时，改按两边共有的样本或细胞群比较。

**R**　按 [Seurat WNN](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis.html)使用 `obj` 中 RNA 的 `pca` 和蛋白的 `apca`，维数按各自信号选择。

```r
library(Seurat)
wnn <- FindMultiModalNeighbors(obj, reduction.list = list("pca", "apca"),
    dims.list = list(1:10, 1:5), modality.weight.name = c("RNA.weight", "ADT.weight"))
wnn <- RunUMAP(wnn, nn.name = "weighted.nn", reduction.name = "wnn.umap",
               reduction.key = "wnnUMAP_")
print(DimPlot(wnn, reduction = "wnn.umap", group.by = "sample"))
print(FeaturePlot(wnn, reduction = "wnn.umap", features = "RNA.weight"))
```

在 `wnn[[]]` 中按细胞键读取 `RNA.weight` 与 `ADT.weight`。Windows 下如果在 R 退出时遇到错误，参考 [R 环境](../README.md#r-环境)。

**Python**　参考 [muon 加权最近邻教程](https://muon-tutorials.readthedocs.io/en/latest/cite-seq/2-CITE-seq-PBMC-5k-Weighted-Neighbours.html)。本例要求 `rna` 和 `prot` 为同一批细胞的 AnnData，样本编号在 `rna.obs["sample"]`，各模态使用自己的 `obsm["X_pca"]`。

```python
import scanpy as sc
import muon as mu
from mudata import MuData

assert rna.obs_names.is_unique and rna.obs_names.equals(prot.obs_names)
m = MuData({"rna": rna.copy(), "prot": prot.copy()})
m.obs["sample"] = rna.obs["sample"]
for a in m.mod.values():
    sc.pp.neighbors(a, use_rep="X_pca", random_state=0)
mu.pp.neighbors(m, key_added="wnn", random_state=0)
mu.tl.umap(m, neighbors_key="wnn", random_state=0)
mu.pl.umap(m, color=["sample", "rna:mod_weight", "prot:mod_weight"])
weights = m.obs[["rna:mod_weight", "prot:mod_weight"]]
```

**混用与评估**　只画图时按细胞键传递样本、两种权重和联合坐标。要复用邻居图时另传带细胞键的加权边表，UMAP 坐标不足以还原邻居图。核对细胞顺序、每个细胞两项权重是否有限且合计接近 1。两套实现的邻居和权重不保证一致。

**双端实测**　300 个模拟配对细胞，RNA 取 10 个主成分，ADT 取 5 个。把 Seurat 生成的两张主成分表按细胞键交给 muon 0.2.2（MuData 0.4.2、Scanpy 1.12.6）。两端都生成邻居图与二维表示，细胞顺序一致，权重之和与 1 的最大绝对差均小于 3 × 10⁻¹⁶。没有检验两种权重逐项相同或优于单模态。

**判断哪一层有帮助**　固定细胞和邻居数，比较 RNA、ADT、WNN 三张图。整理好各自的邻居 ID 表后，用[同类邻居与跨批次邻居](single-cell.md#同类邻居与跨批次邻居)计算。已有独立标签时逐细胞计算同类邻居占比，按样本和类型汇总，配合权重分布查看。若差别集中在某批次或某群，先核对检测覆盖和抗体面板能否区分该群。用联合图产生的标签只能描述该图，权重也不能解释为蛋白含量。

### 同一样本的两种组学

先区分两类问题。描述不同组学是否共同变化，保留样本对应关系，按 [MultiAssayExperiment](https://bioconductor.org/packages/release/bioc/vignettes/MultiAssayExperiment/inst/doc/QuickStartMultiAssay.html) 的 `sampleMap` 追溯个体、时间和实际测量。预测新个体的另一种读数时，用下面的双表偏最小二乘回归（PLS），以各训练折的均值为基线。同一人不同时间、不同组织能否配对由问题决定，不能只按人名或行号拼表。

输入 `x` 和 `y` 均为样本 × 特征，行名是唯一文本样本 ID。此例只接受有完整两种测量的预处理矩阵，缺整种模态或含缺测时，先查缺失与纳入偏倚，再选适用模型。传入[同一份供者分折表](#统计与建模)和样本表 `d`。脚本按 ID 对齐两表，每折只在训练集去除恒定预测列、标准化和拟合。其他会从样本学习的预处理也应放进训练折。示例固定两个成分，调参需在内层完成。

**R**　[脚本](../scripts/omics_blocks.R)用 [mixOmics](https://bioconductor.org/packages/release/bioc/html/mixOmics.html) 的回归模式。

```r
source("scripts/model_eval.R")
source("scripts/omics_blocks.R")
folds <- read.delim("folds.tsv", colClasses = "character")
pred <- block_predictions(x, y, d, folds, ncomp = 2)
err <- block_errors(pred)
plot(err$baseline_rmse, err$rmse, xlab = "Training mean RMSE", ylab = "PLS RMSE")
abline(0, 1, lty = 2)
```

**Python**　[脚本](../scripts/omics_blocks.py)用 [PLSRegression](https://scikit-learn.org/stable/modules/generated/sklearn.cross_decomposition.PLSRegression.html)。

```python
import pandas as pd
from scripts.omics_blocks import block_predictions, block_errors
folds = pd.read_csv("folds.tsv", sep="\t", dtype=str, keep_default_na=False)
pred = block_predictions(x, y, d, folds, ncomp=2)
err = block_errors(pred)
ax = err.plot.scatter("baseline_rmse", "rmse")
ax.axline((0, 0), slope=1, linestyle="--", color="grey")
```

**评估**　按样本、折和目标对齐 `observed`、`predicted`、`baseline`。每个目标独立看留出误差，图中对角线下方表示优于基线。量纲不同的目标不混算平均误差。重复采样不均时另按供者汇总误差。查最差的折对应哪些供者、组织或批次。不要从预测能力推断调控关系。

**公开数据实测**　用 [mixOmics 的 nutrimouse](https://www.bioconductor.org/packages/release/bioc/manuals/mixOmics/man/mixOmics.pdf) 里 40 只小鼠的 120 个基因预测 21 项肝脏脂肪酸。R 用 `data("nutrimouse", package="mixOmics")` 取 `$gene` 和 `$lipid`，行名同时作样本和个体 ID。按 [R 分折示例](#r-供者分折)固定种子 42，五折各留出 8 只。两端分别打乱第二张表再对齐，840 个实测值和训练均值一致到浮点精度。两端各有 8 项误差低于基线，预测值最大绝对差约 0.0079。此结果仅对应这次划分和固定参数。

### 独立 scATAC

核对参考版本和峰定义。两端复算需同一峰集与细胞，已有 R 矩阵可按[稀疏矩阵交接](#跨语言传稀疏矩阵)传给 Python。

**R**　按 [Signac 教程](https://stuartlab.org/signac/articles/pbmc_vignette.html)在同一峰集上取原始计数。下例使用公开小对象以便复算，实作时换成自己的峰矩阵对象。以全部有信号的峰演示，选峰改变时另记入选范围。

```r
library(Signac)
library(Seurat)
data("atac_small", package = "Signac")
obj <- atac_small
DefaultAssay(obj) <- "peaks"
counts <- LayerData(obj, assay = "peaks", layer = "counts")
depth <- Matrix::colSums(counts)
set.seed(42)
obj <- RunTFIDF(obj, method = 1)
obj <- FindTopFeatures(obj, min.cutoff = "q0")
obj <- RunSVD(obj, n = 20)
lsi <- Embeddings(obj, "lsi")
stopifnot(identical(rownames(lsi), names(depth)))
rho <- drop(cor(lsi, depth, method = "spearman"))
plot(abs(rho), xlab = "LSI", ylab = "Absolute Spearman correlation")
```

[DepthCor](https://stuartlab.org/signac/reference/depthcor) 可浏览深度关联。两端比较用上例明示的秩相关。

**Python**　参考 [muon 染色质可及性教程](https://muon-tutorials.readthedocs.io/en/latest/single-cell-rna-atac/pbmc10k/2-Chromatin-Accessibility-Processing.html)。例中 `atac.X` 为细胞 × 峰计数，先记录每个细胞的峰内总计数，再用 TF-IDF 和 LSI 查看各分量是否受深度主导。

```python
import muon as mu
import pandas as pd
import numpy as np
a = atac.copy()
depth = np.asarray(a.X.sum(axis=1)).ravel()
mu.atac.pp.tfidf(a, log_tf=False, log_idf=False, log_tfidf=True, scale_factor=1e4)
mu.atac.tl.lsi(a, n_comps=20)
lsi = pd.DataFrame(a.obsm["X_lsi"], index=a.obs_names)
corr = lsi.corrwith(pd.Series(depth, index=a.obs_names), method="spearman")
print(corr.iloc[:5])
```

**混用与评估**　按细胞键传递深度和 LSI 坐标，注明 TF-IDF 定义与选峰范围。Python 输出的索引 0 是第一个分量。LSI 轴的正负号可随分解翻转，判断深度关联强弱看相关系数的绝对值。对照批次和细胞群决定选用哪些分量，不默认删除第一维。

**公开小例**　[atac_small](https://stuartlab.org/signac/reference/atac_small) 的 100 个细胞、323 个峰，按条码和峰 ID 从 R 传给 Python，细胞峰内总计数范围 3–1,562。[Signac 1.17.1 的方法 1](https://stuartlab.org/signac/reference/runtfidf) 对 TF 与 IDF 的乘积取对数，muon 0.2.2 默认分别取对数。默认运行时第三分量的跨端绝对秩相关仅 0.208。按上例统一公式后，两张 TF-IDF 矩阵最大绝对差小于 2 × 10⁻¹⁵，20 个同序分量的绝对秩相关均约为 1。第一分量与深度的绝对秩相关为 0.9795。其他数据若奇异值接近，分量还可交换或旋转，需另查邻居与批次。

**其他输入按实际配对选择。**

| 输入 | 执行与诊断 | 解释边界 |
| --- | --- | --- |
| RNA 与 ATAC 部分配对 | 有配对多组学桥接数据，要把 ATAC 映射到 RNA 参考时，可用 R 的 [Seurat 桥接](https://satijalab.org/seurat/articles/integration_bridge)。Python 用 [MultiVI](https://docs.scvi-tools.org/en/stable/tutorials/notebooks/multimodal/MultiVI_tutorial.html) 分别标记仅 RNA、仅 ATAC 和配对样本。按测量模式和样本画联合表示，在配对部分留出实测值检验 | 不把补出的信号当作独立测量 |
| 已有 V(D)J 记录 | [核对链配对](#免疫受体的配对分母)，按样本与条码对齐转录组 | 分母注明可判定的细胞数，未测到链不能记作独立克隆 |

其他输入查[专题方法目录](omics-catalog.md#多模态与专题)，先核对测量类型与已有标签。

### 免疫受体的配对分母

先分开单链、单对、多链和未测细胞，再决定后续分析的分母。以下只核对已有的 TCR αβ 注释。保留原条码和样本 ID，样本间条码可能重复。全体转录组细胞作分母时，另从转录组清单左连接回去。

**R**　用 [scRepertoire](https://www.borch.dev/uploads/screpertoire/articles/combining_contigs) 的 `mini_contig_list` 演示，比较宽口径与严格口径。保留原始表以核对被排除的原因。

```r
library(scRepertoire)
data("mini_contig_list", package = "scRepertoire")
d <- mini_contig_list
broad <- combineTCR(d, samples = names(d), filterNonproductive = TRUE,
                    removeNA = FALSE, removeMulti = FALSE)
paired <- combineTCR(d, samples = names(d), filterNonproductive = TRUE,
                     removeNA = TRUE, removeMulti = TRUE)
print(cbind(all = vapply(broad, nrow, integer(1)),
            paired = vapply(paired, nrow, integer(1))))
```

**Python**　按 [Scirpy](https://scirpy.scverse.org/en/stable/tutorials/tutorial_3k_tcr.html) 读同一批样本的 10x 注释表，`files` 是样本名到本地 CSV 路径的字典。核对两端是否采用相同的细胞、生产性、置信度与多链筛选条件。

```python
import pandas as pd
import scirpy as ir
parts = {}
for sid, path in files.items():
    a = ir.io.read_10x_vdj(path)
    ir.pp.index_chains(a)
    ir.tl.chain_qc(a)
    parts[sid] = a.obs["chain_pairing"]
calls = pd.concat(parts, names=["sample", "barcode"])
print(calls.value_counts(dropna=False))
paired = calls[calls == "single pair"]
```

**实测**　scRepertoire 2.4.0 与 Scirpy 0.26.1 核对 8 个样本的 760 条记录，得到 365 个细胞键。逐样本对照原始链数，238 个各有一条 TRA 和一条 TRB，另有 59 个单链、68 个多链。两端单对细胞键完全一致。这里的 238/365 是示例受体表内的比例，不能外推到全部 T 细胞或当作克隆扩增率。比较扩增前另定克隆定义和每位供者的分母。

## bulk 转录

**先选设计。** 下方 RNA 和蛋白命令默认比较两组独立供者，每人一个观测，遇到重复供者会停止。若同一批供者各有 A、B 两次观测，在相应命令末尾加 `--paired`。脚本按供者编号配对，所选类型与两条件范围内，每位供者每个条件须恰有一个样本。缺一侧或重复会停止，不能把不同人的两个样本按行序配对。每组至少两位独立供者只是最低运行条件。技术重复先按平台合并，残缺配对、多时点、另有协变量或混杂因素时另行[设计比较](research.md#实验设计与统计)。

用两个 CSV，矩阵行为全基因，列为样本，首列为唯一基因 ID。样本表首列为唯一的样本 ID，顺序与矩阵列名一致，另有 `donor` 和 `condition`。核对原始整数计数来源，不能传 TPM、对数表达、插补值或校正后的表示。下例从技能根目录执行，`--test B --reference A` 表示 B 相对 A，正效应为 B 更高。每次用新输出目录。

**配对核对。** 两端用供者固定效应加条件效应，检验同一供者内 B 相对 A 的变化。输出 `samples.csv` 中核对 `contrast_design`、`contrast_role` 和 `design_df_residual`。n 对完整观测的设计残差自由度为 n − 1，独立设计为总样本数减 2。这是设计层面的自由度，单基因检验或方差收缩后的自由度可能不同。RNA 诊断图用线连接同一供者的两个点，蛋白箱线图把同一供者的参照和比较样本相邻放置。若个别样本偏离，先回查供者编号、批次和质量。

供者编号按文本保留前导零。空白、`NA`、`N/A`、`NaN` 按缺失处理，不能用两份未知来源的样本凑成一对。

### R 计数差异

[R 脚本](../scripts/omics_de.R)采用 [edgeR 准似然检验](https://bioconductor.org/packages/release/workflows/vignettes/RnaSeqGeneEdgeRQL/inst/doc/edgeRQL.html)。按[官方指南第 2、3 章](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)，`filterByExpr` 按待比较的条件过滤，供者只进入配对模型。重算文库大小后做 TMM 归一化、离散度估计和准似然检验。

```sh
Rscript --vanilla scripts/omics_de.R counts counts.csv samples.csv --reference A --test B --outdir de-rna-r
```

看 `results.csv` 的 `logFC`、`PValue` 和 `FDR`。从 `diagnostics.pdf` 的 MDS 图查样本分离，从 MD 图查低丰度区效应。图中重叠的样本可在 `samples.csv` 查 MDS 坐标、过滤后文库大小和 TMM 因子。

### Python 计数差异

[Python 脚本](../scripts/omics_de.py)采用 [PyDESeq2](https://pydeseq2.readthedocs.io/en/latest/auto_examples/plot_pandas_io_example.html)。去掉所选样本全零的基因，转成样本 × 基因，[模型公式](https://pydeseq2.readthedocs.io/en/latest/generated/pydeseq2.dds.DeseqDataSet.html)默认 `~condition`，配对时为 `~donor + condition`。拟合负二项模型并做 Wald 检验。独立过滤的目标 FDR 为 0.05。

```sh
python scripts/omics_de.py counts counts.csv samples.csv --reference A --test B --outdir de-rna-py
```

看 `results.csv` 的 `log2FoldChange`、`lfcSE`、`pvalue` 和 `padj`。保留异常值处理和独立过滤产生的空值。`diagnostics.pdf` 用归一化计数加一取 log2 做 PCA，另画 MA 图。`samples.csv` 保留归一化因子与主成分坐标。

### 计数交接与评估

[单细胞汇总](single-cell.md#pseudobulk-汇总)的两张表可从任一语言传给另一端。将输入换成 `pb/counts.csv pb/samples.csv`，加 `--cell-type pDC` 只选一个类型。回查 `samples.csv` 的供者、`contrast_role` 和细胞量，对异常样本和低丰度大效应逐一看原始计数。

按特征 ID 对齐各自结果。edgeR 与 PyDESeq2 的过滤、归一化和检验不同，保留各自可检验范围及校正结果，做[富集](science.md#候选列表与本地富集)时传对应的可入选背景。复现原版 [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) 时沿用原实现与参数。

本机将 Python 汇总的 320 个模拟细胞分类型取出 8 位供者的 pDC，R edgeR 4.6.3 检验了 1,200 个基因中的 1,199 个。80 个设定方向的基因全部符合预期，交换比较组后效应变号。此例仅核对交接和方向。

另用 8 位模拟供者、16 列乱序样本、800 个基因验证配对。两端均保留样本编号的前导零，设计残差自由度为 7，40 个预设上调和 40 个预设下调基因方向正确，交换两组后效应反向。PyDESeq2 在此例的参数化离散度趋势未收敛，自动改用均值趋势。这个例子没有验证显著性校准。

## 蛋白丰度

**共用输入。** 使用已归一化的蛋白 × 样本 log2 强度和[独立组或完整配对样本表](#bulk-转录)。配对时两端命令均加 `--paired`。首列保留蛋白组 ID，不用基因名覆盖。原始肽段或前体离子数据先按 [MSstats](https://bioconductor.org/packages/release/bioc/vignettes/MSstats/inst/doc/MSstatsWorkflow.html) 或 [directLFQ](https://github.com/MannLabs/directlfq) 等适用流程汇总，技术重复不增加独立个体数。

### 检出覆盖与配对缺失

先读选定两组的样本表和 log2 强度矩阵。保留 `NA`，核实供应商是否另用零表示未检出。log2 尺度上的 0 也可能是有效读数。下面演示完整配对的样本表，蛋白可以缺测。独立设计把两处 `paired` 都关掉。配对表缺整位样本时先查设计，不通过填空或删列绕过。

```r
source("scripts/omics_de.R")
d <- read_contrast("log2.csv", "samples.csv", "A", "B", paired = TRUE)
qc <- protein_coverage(d, paired = TRUE)
print(table(qc$coverage$complete_pairs))
with(qc$samples, plot(median_log2, missing_fraction, pch = 19, col = as.integer(factor(condition))))
```

```python
from scripts.omics_de import load_contrast, protein_coverage
x, meta = load_contrast("log2.csv", "samples.csv", "A", "B", paired=True)
samples, coverage = protein_coverage(x, meta, "A", "B", paired=True)
print(coverage.complete_pairs.value_counts())
ax = samples.plot.scatter("median_log2", "missing_fraction")
```

`reference_observed` 和 `test_observed` 分别除以该组的 `*_total`。配对时还看 `complete_pairs`。若 A 只测到供者甲、B 只测到乙，两组均有检出，能比较的配对却为零。此时报告检出覆盖，不能估计供者内差异。若某批次集中缺失，先看样本图与采集批次。低丰度依赖的缺失可按 [DEP 的诊断](https://bioconductor.org/packages/release/bioc/vignettes/DEP/inst/doc/DEP.html)和 [proDA](https://bioconductor.org/packages/release/bioc/vignettes/proDA/inst/doc/Introduction.html) 评估适用模型，报告过滤前后的蛋白数和敏感性。下方差异脚本只接收完整强度。

**公开样例**　[MSnbase](https://bioconductor.org/packages/release/bioc/html/MSnbase.html) 2.34.1 的 `naset` 有 689 行、16 列、770 个缺失。正值取 log2，用 M1/M2 前缀和列名后缀模拟两组及配对键。两端每行覆盖数、样本缺失率和中位数一致，301 行有 8 对完整观测，35 行没有完整对。此处用通道演示计数，没有把通道当供者开展差异检验。

### R 蛋白差异

对完整矩阵用 [R 脚本](../scripts/omics_de.R)执行 [limma](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf) 线性模型与经验贝叶斯方差估计。

```sh
Rscript --vanilla scripts/omics_de.R log2-protein log2.csv samples.csv --reference A --test B --outdir de-protein-r
```

结果列为 `logFC`、`P.Value` 和 `adj.P.Val`。诊断图包括样本箱线图和 `plotSA`，后者纵轴默认是残差标准差的平方根。

### Python 蛋白差异

对完整矩阵用 [Python 脚本](../scripts/omics_de.py)执行 [pylimma](https://pylimma.readthedocs.io/en/latest/) 的线性模型与经验贝叶斯方差估计。

```sh
python scripts/omics_de.py log2-protein log2.csv samples.csv --reference A --test B --outdir de-protein-py
```

结果列为 `log_fc`、`p_value` 和 `adj_p_value`。诊断图包括样本箱线图和平均丰度对残差标准差散点图。

### 蛋白交接与评估

两端都用 B 减 A 的 log2 均值差和 BH 校正。按蛋白组 ID 对齐 `results.csv`，按供者和组别核对 `samples.csv`。完整配对时均值差也等于各供者 B 减 A 的平均值。还需按 [limma 第 9.4 节](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf)核对供者效应。对完整等权配对，`residual_sd` 应等于供者内差值的样本标准差除以 √2。若诊断图提示样本整体偏移或明显的均值方差趋势，回查归一化、批次和模型。

本机用 900 个蛋白 × 8 个模拟独立样本逐行对照，limma 3.64.3 与 pylimma 0.3.0 的效应和 BH 校正后 P 值最大绝对差均小于 3 × 10⁻¹⁴。另用 600 个模拟蛋白、8 对样本对照，两项最大绝对差分别小于 9 × 10⁻¹⁵ 和 6 × 10⁻¹⁴。其他设计先查[已知差异](https://pylimma.readthedocs.io/en/latest/validation/known_differences.html)。

## 统计与建模

先界定要泛化到新个体、新队列还是后续时间。多个观测来自同一供者时按供者留出。跨队列验证先排重再留整队列，预测未来按时间分割。无法独立留出时只报告开发结果。比较条件效应前先看[批次与分组能否分开估计](research.md#批次与分组)。

以下只做一轮完整交叉验证，每个样本恰好测试一次。`d` 每行一个样本，`sample_id` 唯一，`donor` 可重复，两列用完整的文本编号，保留前导零。每个分析方案使用自己的工作目录和分折表，折数不超过供者数。任选一端生成一次 `folds.tsv`，接手或复算时直接读这份表。相同种子不能保证跨语言分折一致。

### R 供者分折

用 [rsample](https://rsample.tidymodels.org/reference/group_vfold_cv.html) 分组。[R 函数](../scripts/model_eval.R)按样本 ID 对齐分折表并检查供者归属。

```r
source("scripts/model_eval.R")
if (!file.exists("folds.tsv")) {
    set.seed(42)
    f <- donor_folds(d, n_splits = 5)
    write.table(f, "folds.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
}
f <- donor_folds(d, read.delim("folds.tsv", colClasses = "character"))
test_rows <- split(seq_len(nrow(d)), f$fold)
for (test in test_rows) {
    train <- setdiff(seq_len(nrow(d)), test)
    # 在 d[train, ] 拟合，再在 d[test, ] 上评估
}
```

### Python 供者分折

用 [GroupKFold](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.GroupKFold.html) 建表。[Python 函数](../scripts/model_eval.py)按当前行序还原测试折，行号交给 `iloc`。

```python
from pathlib import Path
import pandas as pd
from sklearn.model_selection import PredefinedSplit
from scripts.model_eval import donor_folds

if not Path("folds.tsv").exists():
    f = donor_folds(d, n_splits=5)
    f.to_csv("folds.tsv", sep="\t", index=False)
f = donor_folds(d, pd.read_csv("folds.tsv", sep="\t", dtype=str, keep_default_na=False))
cv = PredefinedSplit(f["fold"].to_numpy())
for train, test in cv.split():
    train_data, test_data = d.iloc[train], d.iloc[test]
```

### 交接与评估

两端拒绝多余或缺失的样本、供者归属改变、同一供者拆到多折和负折号。[PredefinedSplit](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.PredefinedSplit.html) 把 `-1` 留作仅训练，R 的 `split` 会把它单列作测试折。确需固定训练样本时单独定义训练名单与测试分母。

按[分折图](https://scikit-learn.org/stable/auto_examples/model_selection/plot_cv_indices.html)查供者有无重叠、每折的供者数和类别覆盖。测试折缺少某类时注明哪些指标无法计算。[标准化、特征筛选](https://scikit-learn.org/stable/common_pitfalls.html)只在训练集学习，固定变换后应用到测试集。需要调参时在外层训练集内再按同样的独立单位做[内层验证](https://scikit-learn.org/stable/auto_examples/model_selection/plot_nested_cross_validation_iris.html)，外层测试集只用于评估。按折、按种子报告[同条件排名与差值](research.md#模型评测与排名)。

**公开数据实测**　用 [ChickWeight](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/ChickWeight.html) 的 50 个个体、578 条重复测量模拟分组。R 与 Python 分别建五折表并交给另一端，打乱行序后每折仍各留出 10 个个体。将个体 `001` 的 12 行设为 `-1` 会让原生 Python 划分少测 12 行，两个接收函数都会拦下这张表。

### 异质图对照

借鉴 [Stanford CS224W 第 9、10 讲](https://web.stanford.edu/class/cs224w/)设计对照。列出每类边的起点类型、关系、终点类型、方向和来源。预测新边时，先按事实划分，移除测试边及其等价反向记录，再从训练图计算度数、邻域等特征。预测已有图上的节点标签时，另说明测试节点的哪些连接在预测时可见。

固定特征、候选池、划分和调参预算，比较只用节点特征、保留连接但共享关系参数、按关系分开建模。后两组保持边的方向与重复次数一致，报告参数量。前两组比较连接的作用，后两组比较区分关系的增益。逐种子配对看同一指标，若还改变了边集或网络容量，结论限于所比较的配置。

## 跨语言传稀疏矩阵

只交接一个稀疏计数层时，可用 [Matrix Market](https://stat.ethz.ch/R-manual/R-devel/library/Matrix/html/externalFormats.html)。它不保存行列名。下例用两份无表头的文本按原顺序各存一个轴，每行一个 ID。三份文件同批使用。重复基因符号先换成唯一特征 ID，跨捕获条码先补捕获标识。样本表、坐标与其他模态另按键交接。需要保留多个层和图时继续用原对象。

**R 写出**　取[上面的峰计数](#独立-scatac)或自己的特征 × 细胞稀疏矩阵 `counts`，使用空的工作位置。

```r
stopifnot(!is.null(rownames(counts)), !is.null(colnames(counts)),
          !anyDuplicated(rownames(counts)), !anyDuplicated(colnames(counts)))
stopifnot(dir.create("peaks-r"))
Matrix::writeMM(counts, "peaks-r/matrix.mtx")
writeLines(enc2utf8(rownames(counts)), "peaks-r/features.txt", useBytes = TRUE)
writeLines(enc2utf8(colnames(counts)), "peaks-r/cells.txt", useBytes = TRUE)
```

**Python 读取并回传**　在同一工作位置用 [SciPy 读取](https://docs.scipy.org/doc/scipy/reference/generated/scipy.io.mmread.html)，转置为细胞 × 特征。只接收时停在 `assert`。反向交接时用[写出步骤](https://docs.scipy.org/doc/scipy/reference/generated/scipy.io.mmwrite.html)，这里 `atac.X` 仍为原始计数。如果原始计数保存在指定层，应取那个层。

```python
from pathlib import Path
import anndata as ad
import pandas as pd
from scipy.io import mmread, mmwrite
from scipy.sparse import csr_matrix

src = Path("peaks-r")
cells = (src / "cells.txt").read_text(encoding="utf-8").splitlines()
features = (src / "features.txt").read_text(encoding="utf-8").splitlines()
x = csr_matrix(mmread(src / "matrix.mtx", spmatrix=True).T)
atac = ad.AnnData(x, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=features))
assert atac.obs_names.is_unique and atac.var_names.is_unique

out = Path("peaks-py")
out.mkdir()
mmwrite(out / "matrix.mtx", atac.X.T, symmetry="general")
(out / "cells.txt").write_text("\n".join(atac.obs_names) + "\n", encoding="utf-8")
(out / "features.txt").write_text("\n".join(atac.var_names) + "\n", encoding="utf-8")
```

**R 读回**　下面的断言用于原样往返。若有意改变了细胞范围或顺序，先按保留的键对齐再比。实测 323 个峰、100 个细胞、4,269 个非零元素，两轴 ID 和全部计数一致。

```r
back <- as(Matrix::readMM("peaks-py/matrix.mtx"), "CsparseMatrix")
dimnames(back) <- list(readLines("peaks-py/features.txt", encoding = "UTF-8"),
                       readLines("peaks-py/cells.txt", encoding = "UTF-8"))
stopifnot(identical(dimnames(back), dimnames(counts)), Matrix::nnzero(back - counts) == 0)
```
