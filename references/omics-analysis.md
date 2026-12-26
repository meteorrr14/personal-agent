# 组学专题分析

[轨迹与谱系](#轨迹与谱系) · [调控与通讯](#调控与通讯) · [多模态](#多模态与专题) · [bulk 转录](#bulk-转录) · [蛋白丰度](#蛋白丰度) · [统计与建模](#统计与建模)

按问题选一节。示例使用已读入的对象，打开官方教程可查数据准备和完整调用。除标明试跑的段落外，只核过来源。保留实际输入版本、样本分组、分析参数与结果表，图从同一份结果生成。

## 轨迹与谱系

已有连续状态且各阶段有可比样本，先检查状态间是否连通。仅有离散群或单个队列支撑的断点时，报告分群和证据缺口。起点须有独立依据，不能从希望得到的趋势倒推。

**状态与顺序。** 参考 [Scanpy 小鼠造血教程](https://scanpy.readthedocs.io/en/stable/tutorials/trajectories/paga-paul15.html)。在已有邻居图的 AnnData 对象 `adata` 上，用分类列 `state` 看 PAGA 连通性。只有确定起点且当前子图连通时，才用已核实的唯一细胞键 `root_id` 跑 DPT。图示要求已有 UMAP 和供者列 `donor`。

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

按供者看阶段覆盖，变更合理起点或移去主导队列后复核顺序。方向不稳只报连通性。拟时序是相对顺序，不能据此认定祖先和后代。

本机用 Scanpy 1.12.6 和 igraph 1.0.0 试跑了 180 个模拟细胞、三个连续状态。PAGA 和 DPT 均可出图，所有拟时序值有限，起点为 0。绘图使用预置二维坐标，未验证 UMAP 拟合或真实谱系方向。

**其他证据。** 有对齐的剪接与未剪接计数才考虑 [scVelo](https://scvelo.readthedocs.io/en/stable/VelocityBasics.html)，先看各群剪接比例，再结合相图检查流线方向。已有转移矩阵和终末状态可参考 [CellRank](https://cellrank.readthedocs.io/en/stable/notebooks/tutorials/estimators/700_fate_probabilities.html) 比较命运概率，注明所依赖的方向模型。要回答克隆亲缘问题，先找独立的[谱系记录](omics-catalog.md#轨迹与谱系)。

## 调控与通讯

- **已有基因集的相对活性。** 按[单细胞指南](single-cell.md#按需扩展)核对细胞范围。用 [AUCell](https://bioconductor.org/packages/release/bioc/vignettes/AUCell/inst/doc/AUCell.html) 时，对照基因集与实测基因的交集，先在每个细胞内排名，再算 AUC。对已有结果 `cells_AUC` 用 `AUCell::AUCell_plotHist(cells_AUC[1, ])` 看分布，按供者与细胞类型复核。覆盖不足或分界不清则保留连续值与限制，不能据此确定直接调控。
- **细胞间表达关联。** 按样本核对细胞类型、表达层和物种适配的资源。按 [LIANA 教程](https://liana.scverse.org/en/stable/tutorials/notebooks/basic_usage.html) 分样本汇总已有配体受体表达证据，按[样本点图](https://liana.scverse.org/en/stable/generated/liana.pl.dotplot_by_sample.html) 对比同一细胞类型对。标明颜色、大小的量和排名方向。某样本缺任一细胞群时记为不可比较，不能按零处理。比较条件时先看细胞组成与供者一致性，表达关联不能证明分泌、接触或因果。

## 多模态与专题

**同一细胞的 RNA 与蛋白。** 核对两种测量的细胞键和顺序，分别质控和降维，保留单模态对照。按 [Seurat WNN](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis.html) 组合邻居。例中 `obj` 有 RNA 的 `pca`、蛋白的 `apca` 和 `sample` 列，维数按各自信号调整。

```r
library(Seurat)
wnn <- FindMultiModalNeighbors(obj, reduction.list = list("pca", "apca"),
                                dims.list = list(1:10, 1:5), modality.weight.name = c("RNA.weight", "ADT.weight"))
wnn <- RunUMAP(wnn, nn.name = "weighted.nn", reduction.name = "wnn.umap",
               reduction.key = "wnnUMAP_")
print(DimPlot(wnn, reduction = "wnn.umap", group.by = "sample"))
print(FeaturePlot(wnn, reduction = "wnn.umap", features = "RNA.weight"))
```

对照单模态图、样本分布和权重图。权重若集中于低质量批次，先查该模态的覆盖，再解释细胞群。本机用 300 个配对模拟细胞得到权重和图，但 R 4.5.2 加载 Seurat 5.5.1 后退出异常，尚未通过完整运行验证。

**其他输入按实际配对选择。**

| 输入 | 执行与诊断 | 解释边界 |
| --- | --- | --- |
| RNA 与 ATAC 部分配对 | 用 [MultiVI](https://docs.scvi-tools.org/en/stable/tutorials/notebooks/multimodal/MultiVI_tutorial.html) 分别标记仅 RNA、仅 ATAC 和配对样本。按测量模式和样本画联合表示，在配对部分留出实测值检验 | 不把补出的信号当作独立测量 |
| 独立 scATAC | [Signac](https://stuartlab.org/signac/articles/pbmc_vignette.html) 核对参考版本、片段或峰矩阵。TF-IDF 与 SVD 后用 `Signac::DepthCor(obj)` 查各 LSI 分量与深度的关系 | 根据相关性决定是否排除深度主导分量，不默认删除第一维 |
| 已有 V(D)J 记录 | 按样本和条码对齐转录组，用 [Scirpy](https://scirpy.scverse.org/en/stable/tutorials/tutorial_3k_tcr.html) 核对链配对和克隆定义，分供者画扩增比例图 | 分母注明可判定的细胞数，未测到链不能记作独立克隆 |

其他输入查[专题方法目录](omics-catalog.md#多模态与专题)，先核对测量类型与已有标签。

## bulk 转录

从**基因 × 样本**原始整数计数 `counts` 和行名为样本 ID 的样本表 `meta` 开始。输入为 TPM 或 log 表达时先找计数来源。单细胞数据先按[独立单位汇总](single-cell.md#pseudobulk-汇总)，每次只取一个细胞类型。

下面的 [edgeR 准似然流程](https://bioconductor.org/packages/release/workflows/vignettes/RnaSeqGeneEdgeRQL/inst/doc/edgeRQL.html) 仅适合两组独立样本、每个个体一列、无需校正其他因素的示例。`condition` 的 A 为参照，正值表示 B 更高。配对或多因素情形先[重建设计](research.md#实验设计与统计)，效应无法估计时停止组间推断。

```r
library(edgeR)
g <- factor(meta$condition, levels = c("A", "B"))
stopifnot(identical(colnames(counts), rownames(meta)), !anyNA(g), all(table(g) >= 2))
design <- model.matrix(~ g)
y <- DGEList(counts)
sel <- filterByExpr(y, design)
y <- calcNormFactors(y[sel, , keep.lib.sizes = FALSE])
plotMDS(y, labels = colnames(y), col = as.integer(g))
fit <- glmQLFit(estimateDisp(y, design), design)
res <- glmQLFTest(fit, coef = "gB")
tab <- topTags(res, n = Inf)$table
plotMD(res)
```

保留通过过滤的基因范围和 `tab` 中的 logFC、FDR。MDS 看是否由单一样本或批次主导，MD 看低丰度区效应是否不稳。需要富集时传递[可入选背景](science.md#候选列表与本地富集)。另选 [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) 时沿用同一对比，勿按显著条数择优。本机 edgeR 4.6.3 用 1,200 基因 × 8 模拟样本试跑，检查了效应方向和绘图。

## 蛋白丰度

先区分蛋白强度表和原始肽段、前体离子数据。后两者可按 [MSstats](https://bioconductor.org/packages/release/bioc/vignettes/MSstats/inst/doc/MSstatsWorkflow.html) 对齐运行批次、样本和生物学重复，汇总前后对照强度分布与缺失。技术重复不能增加个体数。

例中 `log2int` 为已归一化的**蛋白 × 样本** log2 强度矩阵，缺失已按来源标为 NA。`meta` 行名匹配样本 ID，`condition` 为 A、B 两组独立样本，无其他混杂因素。先看缺失，只有完整矩阵才继续这个 [limma 示例](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf)。有缺失时检查各组检出覆盖，若低强度更易缺失可按 [proDA](https://bioconductor.org/packages/release/bioc/vignettes/proDA/inst/doc/Introduction.html) 评估，不能把缺失补零或直接解释为不存在。

```r
library(limma)
g <- factor(meta$condition, levels = c("A", "B"))
stopifnot(identical(colnames(log2int), rownames(meta)), !anyNA(g), all(table(g) >= 2))
barplot(colMeans(is.na(log2int)), ylab = "Missing fraction")
stopifnot(all(is.finite(log2int)))
boxplot(log2int, las = 2, ylab = "log2 intensity")
fit <- eBayes(lmFit(log2int, model.matrix(~ g)))
tab <- topTable(fit, coef = "gB", number = Inf, sort.by = "none")
plotSA(fit)
```

核对样本箱线图和残差标准差随平均丰度的趋势。若差异受批次或明显的均值方差关系驱动，回查归一化与模型。报告 `tab` 的 B 相对 A 的 logFC、校正后 P 值和纳入范围。本机 limma 3.64.3 用 900 蛋白 × 8 模拟样本试跑，检查了效应方向和绘图。

## 统计与建模

先界定要泛化到新个体、新队列还是后续时间。多个观测来自同一供者时，用 [GroupKFold](https://scikit-learn.org/stable/modules/cross_validation.html) 按供者留出。跨队列验证先排重再留整队列，预测未来按时间分割。无法独立留出时只报告开发结果。

按[官方分折图示例](https://scikit-learn.org/stable/auto_examples/model_selection/plot_cv_indices.html) 画样本归属，检查训练与测试的个体重叠及各折类别覆盖。标准化、特征选择和调参只在对应训练集完成。固定比较口径，报告[逐折和逐种子结果](research.md#模型评测与排名)。
