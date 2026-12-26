# 组学专题分析

[轨迹与谱系](#轨迹与谱系) · [调控与通讯](#调控与通讯) · [多模态](#多模态与专题) · [bulk 转录](#bulk-转录) · [蛋白丰度](#蛋白丰度) · [统计与建模](#统计与建模) · [异质图对照](#异质图对照)

按问题选一节。同一步任选 R 或 Python，换语言时按该节说明传表。示例使用已读入的对象，打开官方教程可查数据准备和完整调用。除标明试跑的段落外，只核过来源。保留实际输入版本、样本分组、分析参数与结果表，图从同一份结果生成。

## 轨迹与谱系

已有连续状态且各阶段有可比样本，先检查状态间是否连通。仅有离散群或单个队列支撑的断点时，报告分群和证据缺口。起点须有独立依据，不能从希望得到的趋势倒推。

**R**　按 [Monocle 3 教程](https://cole-trapnell-lab.github.io/monocle3/docs/trajectories/)在已完成 UMAP、聚类与分区的 `cds` 上学习主图。仅在有独立起点依据时排序。例中 `root_id` 是当前连通分区内的唯一细胞键。

```r
cds <- monocle3::learn_graph(cds)
cds <- monocle3::order_cells(cds, root_cells = root_id)
pt <- monocle3::pseudotime(cds)
table(is.finite(pt))
monocle3::plot_cells(cds, color_cells_by = "pseudotime")
```

未连通的分区可能没有有限值。单独标记这些细胞，勿填成末端。

**Python**　参考 [Scanpy 小鼠造血教程](https://scanpy.readthedocs.io/en/stable/tutorials/trajectories/paga-paul15.html)。在已有邻居图的 AnnData 对象 `adata` 上，用分类列 `state` 看 PAGA 连通性。只有确定起点且当前子图连通时，才用已核实的唯一细胞键 `root_id` 跑 DPT。图示要求已有 UMAP 和供者列 `donor`。

```python
import scanpy as sc
sc.tl.paga(adata, groups="state")
sc.pl.paga(adata, color="state")
# 以下只在方向有依据时执行
adata.uns["iroot"] = adata.obs_names.get_loc(root_id)
sc.tl.diffmap(adata)
sc.tl.dpt(adata)
sc.pl.umap(adata, color=["state", "donor", "dpt_pseudotime"])
```

**混用与评估**　按细胞键传递供者、分区或分支、起点、算法和拟时序。同一批细胞可比较分支内排序，Monocle 3 和 DPT 的时间值不能直接拼接。按供者看阶段覆盖，变更合理起点或移去主导队列后复核顺序。方向不稳只报连通性。拟时序是相对顺序，不能据此认定祖先和后代。

**两种排序出现分歧时**　参考 [Theis Lab 成人骨髓例](https://www.sc-best-practices.org/trajectories/pseudotemporal/)，区分本次计算的 DPT 和数据自带的 Palantir。对照起点与建图条件，先报各群缺失或不可达数，再看同一分支共同可排序细胞的分布。下例的 `branch` 是已按细胞键对齐、选好分支的观测表，列名沿用教程。

```python
import numpy as np
pt = branch[["dpt_pseudotime", "palantir_pseudotime"]]
pt = pt.where(np.isfinite(pt))
print(pt.isna().groupby(branch["clusters"], observed=True).sum())
shared = pt.dropna()
print(shared.rank(pct=True).groupby(branch["clusters"], observed=True).median())
```

若某群只在一种排序中靠后，按群画两列小提琴图，检查少数离群细胞、图上断点及换起点后的差异。缺少独立依据时保留分歧。

本机用 Scanpy 1.12.6 和 igraph 1.0.0 试跑了 180 个模拟细胞、三个连续状态。PAGA 和 DPT 均可出图，所有拟时序值有限，起点为 0。绘图使用预置二维坐标，未验证 UMAP 拟合或真实谱系方向。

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
dc.mt.aucell(q, net, raw=False)
scores = q.obsm["score_aucell"]
scores.iloc[:, 0].hist(bins=30)
```

**混用与评估**　统一输出细胞键、集合名、得分和方法。R 的集合 × 细胞得分表与 Python 的细胞 × 集合方向相反。按供者与细胞类型复核，不跨实现套用阈值。没有清晰分界时保留连续分数。未达到最小覆盖数的集合不补零，富集不能证明直接调控。decoupler 2.3.1 用 300 个模拟细胞、两个集合验证了细胞顺序、分数和直方图。

### 细胞间表达关联

按样本核对细胞类型、表达层和物种适配的资源。

**R**　按 [LIANA R 教程](https://saezlab.github.io/liana/articles/liana_tutorial.html)对单个样本已设置细胞身份的对象执行 `liana::liana_wrap(obj)`，多方法结果可用 `liana::liana_aggregate()` 汇总。

**Python**　按 [LIANA 教程](https://liana.scverse.org/en/stable/tutorials/notebooks/basic_usage.html) 分样本汇总已有配体受体表达证据，按[样本点图](https://liana.scverse.org/en/stable/generated/liana.pl.dotplot_by_sample.html) 对比同一细胞类型对。

**混用与评估**　以样本、发送群、接收群、配体和受体为键，附资源版本、方法及分数方向。保持复合体定义一致，别把不同方法的名次当作相同的分数。标明点图颜色、大小及排名方向。某样本缺任一细胞群时记为不可比较，不能按零处理。比较条件时先看细胞组成与供者一致性，表达关联不能证明分泌、接触或因果。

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

**判断哪一层有帮助**　固定细胞和邻居数，比较 RNA、ADT、WNN 三张图。已有独立标签时逐细胞计算同类邻居占比，按样本和类型汇总，配合权重分布查看。若差别集中在某批次或某群，先核对检测覆盖和抗体面板能否区分该群。用联合图产生的标签只能描述该图，权重也不能解释为蛋白含量。

### 独立 scATAC

核对参考版本和峰定义。

**R**　按 [Signac 教程](https://stuartlab.org/signac/articles/pbmc_vignette.html)执行 TF-IDF、选峰与 SVD，再用 `Signac::DepthCor(obj)` 检查 LSI 分量与深度的关系。

**Python**　参考 [muon 染色质可及性教程](https://muon-tutorials.readthedocs.io/en/latest/single-cell-rna-atac/pbmc10k/2-Chromatin-Accessibility-Processing.html)。例中 `atac.X` 为细胞 × 峰计数，先记录每个细胞的峰内总计数，再用 TF-IDF 和 LSI 查看各分量是否受深度主导。

```python
import muon as mu
import pandas as pd
import numpy as np
a = atac.copy()
depth = np.asarray(a.X.sum(axis=1)).ravel()
mu.atac.pp.tfidf(a)
mu.atac.tl.lsi(a, n_comps=20)
corr = pd.DataFrame(a.obsm["X_lsi"]).corrwith(pd.Series(depth), method="spearman")
print(corr.iloc[:5])
```

**混用与评估**　按细胞键传递深度和 LSI 坐标，注明 TF-IDF 定义与选峰范围。Python 输出的索引 0 是第一个分量。LSI 轴的正负号可随分解翻转，判断深度关联强弱看相关系数的绝对值。对照批次和细胞群决定选用哪些分量，不默认删除第一维。

本机用 300 个模拟细胞、1,000 个峰核对了 20 个 LSI 分量与深度的相关性，仅验证运行与输出。

**其他输入按实际配对选择。**

| 输入 | 执行与诊断 | 解释边界 |
| --- | --- | --- |
| RNA 与 ATAC 部分配对 | 有配对多组学桥接数据，要把 ATAC 映射到 RNA 参考时，可用 R 的 [Seurat 桥接](https://satijalab.org/seurat/articles/integration_bridge)。Python 用 [MultiVI](https://docs.scvi-tools.org/en/stable/tutorials/notebooks/multimodal/MultiVI_tutorial.html) 分别标记仅 RNA、仅 ATAC 和配对样本。按测量模式和样本画联合表示，在配对部分留出实测值检验 | 不把补出的信号当作独立测量 |
| 已有 V(D)J 记录 | 按样本与条码对齐转录组。R 用 [scRepertoire](https://www.borch.dev/uploads/screpertoire/articles/combining_contigs) 的 `combineTCR` 或 `combineBCR`，Python 用 [Scirpy](https://scirpy.scverse.org/en/stable/tutorials/tutorial_3k_tcr.html) 核对链配对和克隆定义，分供者画扩增比例图 | 分母注明可判定的细胞数，未测到链不能记作独立克隆 |

其他输入查[专题方法目录](omics-catalog.md#多模态与专题)，先核对测量类型与已有标签。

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

先看各样本的缺失比例和各组检出覆盖。若缺失集中在某条件或低强度区，先查检测下限、批次和来源，按需要评估 [proDA](https://bioconductor.org/packages/release/bioc/vignettes/proDA/inst/doc/Introduction.html)。两个脚本仅接受完整强度，不做零填充。

### R 蛋白差异

用 `colMeans(is.na(log2int))` 检查已读入强度矩阵的缺失。对完整矩阵用 [R 脚本](../scripts/omics_de.R)执行 [limma](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf) 线性模型与经验贝叶斯方差估计。

```sh
Rscript --vanilla scripts/omics_de.R log2-protein log2.csv samples.csv --reference A --test B --outdir de-protein-r
```

结果列为 `logFC`、`P.Value` 和 `adj.P.Val`。诊断图包括样本箱线图和 `plotSA`，后者纵轴默认是残差标准差的平方根。

### Python 蛋白差异

用 `pandas.read_csv("log2.csv", index_col=0).isna().mean()` 查缺失。对完整矩阵用 [Python 脚本](../scripts/omics_de.py)执行 [pylimma](https://pylimma.readthedocs.io/en/latest/) 的线性模型与经验贝叶斯方差估计。

```sh
python scripts/omics_de.py log2-protein log2.csv samples.csv --reference A --test B --outdir de-protein-py
```

结果列为 `log_fc`、`p_value` 和 `adj_p_value`。诊断图包括样本箱线图和平均丰度对残差标准差散点图。

### 蛋白交接与评估

两端都用 B 减 A 的 log2 均值差和 BH 校正。按蛋白组 ID 对齐 `results.csv`，按供者和组别核对 `samples.csv`。完整配对时均值差也等于各供者 B 减 A 的平均值。还需按 [limma 第 9.4 节](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf)核对供者效应。对完整等权配对，`residual_sd` 应等于供者内差值的样本标准差除以 √2。若诊断图提示样本整体偏移或明显的均值方差趋势，回查归一化、批次和模型。

本机用 900 个蛋白 × 8 个模拟独立样本逐行对照，limma 3.64.3 与 pylimma 0.3.0 的效应和 BH 校正后 P 值最大绝对差均小于 3 × 10⁻¹⁴。另用 600 个模拟蛋白、8 对样本对照，两项最大绝对差分别小于 9 × 10⁻¹⁵ 和 6 × 10⁻¹⁴。其他设计先查[已知差异](https://pylimma.readthedocs.io/en/latest/validation/known_differences.html)。

## 统计与建模

先界定要泛化到新个体、新队列还是后续时间。多个观测来自同一供者时按供者留出。跨队列验证先排重再留整队列，预测未来按时间分割。无法独立留出时只报告开发结果。

以下示例只做一轮三折，`d` 每行一个样本，`sample_id` 唯一，`donor` 可重复，两列均为完整的文本编号。任选一端生成 `folds.tsv`，另一端直接复用。同一随机种子不能保证跨语言分折一致。

**R**　用 [group_vfold_cv](https://rsample.tidymodels.org/reference/group_vfold_cv.html) 按供者生成留出表。

```r
set.seed(42)
cv <- rsample::group_vfold_cv(d, group = donor, v = 3)
folds <- do.call(rbind, lapply(seq_along(cv$splits), function(i) {
    x <- rsample::assessment(cv$splits[[i]])
    data.frame(sample_id = x$sample_id, donor = x$donor, fold = i - 1L)
}))
write.table(folds, "folds.tsv", sep = "\t", row.names = FALSE, quote = FALSE)
```

**Python**　用 [GroupKFold](https://scikit-learn.org/stable/modules/cross_validation.html) 按供者分折。

```python
from sklearn.model_selection import GroupKFold
cv = GroupKFold(n_splits=3)
folds = d[["sample_id", "donor"]].reset_index(drop=True)
for i, (_, test) in enumerate(cv.split(d, groups=d["donor"])):
    folds.loc[test, "fold"] = i
folds["fold"] = folds["fold"].astype(int)
folds.to_csv("folds.tsv", sep="\t", index=False)
```

**混用**　收到对方的分折表时只执行对应的读入步骤。按样本 ID 重排，并检查供者与样本的对应关系，再用表内折号留出。Python 用 [PredefinedSplit](https://scikit-learn.org/stable/modules/generated/sklearn.model_selection.PredefinedSplit.html)，R 中 `test_rows` 逐折保存测试行号。

```python
from sklearn.model_selection import PredefinedSplit
import pandas as pd
f = pd.read_csv("folds.tsv", sep="\t", dtype={"sample_id": str, "donor": str})
f = f.set_index("sample_id", verify_integrity=True).loc[d["sample_id"]]
assert f["donor"].tolist() == d["donor"].tolist()
assert f.groupby("donor")["fold"].nunique().eq(1).all()
cv = PredefinedSplit(f["fold"].to_numpy())
```

```r
f <- read.delim("folds.tsv", colClasses = c("character", "character", "integer"))
stopifnot(!anyDuplicated(f$sample_id))
f <- f[match(d$sample_id, f$sample_id), ]
stopifnot(identical(f$donor, d$donor), !anyNA(f$fold),
          all(tapply(f$fold, f$donor, function(z) length(unique(z))) == 1))
test_rows <- split(seq_len(nrow(d)), f$fold)
```

本机用 9 名供者、18 个模拟样本做过 R 与 Python 双向交接。打乱行序后每折仍有 6 个测试样本，训练与测试没有供者重叠。

按[官方分折图示例](https://scikit-learn.org/stable/auto_examples/model_selection/plot_cv_indices.html) 画样本归属，检查训练与测试的个体重叠及各折类别覆盖。标准化、特征选择和调参只在对应训练集完成。固定比较口径，报告[逐折和逐种子结果](research.md#模型评测与排名)。

### 异质图对照

借鉴 [Stanford CS224W 第 9、10 讲](https://web.stanford.edu/class/cs224w/)设计对照。列出每类边的起点类型、关系、终点类型、方向和来源。预测新边时，先按事实划分，移除测试边及其等价反向记录，再从训练图计算度数、邻域等特征。预测已有图上的节点标签时，另说明测试节点的哪些连接在预测时可见。

固定特征、候选池、划分和调参预算，比较只用节点特征、保留连接但共享关系参数、按关系分开建模。后两组保持边的方向与重复次数一致，报告参数量。前两组比较连接的作用，后两组比较区分关系的增益。逐种子配对看同一指标，若还改变了边集或网络容量，结论限于所比较的配置。
