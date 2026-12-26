# 单细胞分析

[质控](#接手数据与质控) · [聚类](#降维与聚类) · [整合](#批次与整合) · [注释](#注释与标记) · [双标记](#同细胞共检出) · [点图](#标记点图) · [组成与表达](#组成与表达) · [方法评估](#注释方法评估) · [扩展](#按需扩展)

只有 bulk 矩阵时从样本设计开始。蛋白丰度和低维表示不进 RNA 计数工具。只讲方法或补课时走[实作教学](knowledge.md#组学实作与知识库)。

## 接手数据与质控

先确定输入处在哪一步。已有审定队列、索引或表示模型时沿用当前版本。新数据按物种、组织、平台和捕获文库对照样本表，厘清个体、混样池、条件和批次。用捕获文库与条码组成唯一细胞键。无法拆分的池只保留池级信息，跨研究同名供者先核实身份。

追查全基因计数与基因 ID，核对转换前后的细胞、基因、数据层和总量。`.raw` 是快照，整数外观也不能证明来源。只有标准化值、仅高变基因或低维表示时，先找原计数或有出处的既算指标。

| 现有材料 | 要回答的问题 | 进入哪里 |
| --- | --- | --- |
| 有低计数背景条码的原始液滴矩阵 | 哪些条码有细胞证据 | [条码判定](#条码判定与环境-rna) |
| 只有已筛细胞的原始计数 | 哪些细胞需要复核 | [逐组质控](#逐组质控与评估图)，记录空液滴未重检 |
| 已有去留、评分或校正结果 | 剔除了谁、哪里异常、要不要回查 | [复核已有决定](#复核已有决定) |
| 已有可用分群 | 疑似混合信号是否来自背景或双细胞 | [环境 RNA](#条码判定与环境-rna)和[双细胞](#双细胞与异常标记)，按需回看原图 |

### 条码判定与环境 RNA

**空液滴判断的是条码。** 同一捕获内，按 [DropletUtils 实例](https://bioconductor.org/packages/release/bioc/vignettes/DropletUtils/inst/doc/DropletUtils.html)对全条码原始 UMI 矩阵 `m`（基因 × 条码）画排名曲线，核对低计数背景和高计数保留区。只有已过滤矩阵时，记录来源方处理及“未重检”，跳过此步。

```r
r <- DropletUtils::barcodeRanks(m)
i <- r$total > 0
plot(r$rank[i], r$total[i], log = "xy", pch = ".", xlab = "Barcode rank", ylab = "UMI")
set.seed(42)
e <- DropletUtils::emptyDrops(m)
table(has_fdr = !is.na(e$FDR), limited = e$Limited, useNA = "ifany")
```

按条码保留结果、背景设定及高计数规则。区分未检验、按统计证据通过和因高计数保留。结合曲线和低 RNA 群的分布复核项目判据。以上为官方接口示例，未在本机重跑。

**环境 RNA 判断的是已保留细胞中的背景贡献。** 有原始和过滤矩阵时可参考 [SoupX](https://pmc.ncbi.nlm.nih.gov/articles/PMC7763177/)，只有细胞计数时可参考 [DecontX 两种输入示例](https://bioconductor.org/packages/release/bioc/vignettes/decontX/inst/doc/decontX.html)。先分捕获看背景证据，再决定是否校正。对照同一批细胞的原始与候选校正层，看各群总量损失、清零比例及已知表达的保留。怀疑真实群受损时保留原结果并查分群和背景假设。不得直接覆盖原始计数。

### 逐组质控与评估图

用 [AnnData 环境](../README.md#单细胞与空间组学)在技能根目录执行[分组质控](../scripts/omics_qc.py)。按文库输入一份可放入内存的同物种、同面板 H5AD。没有捕获标识时可用样本代查分布，注明替代层级。大型图谱按现有完整分组取数或用已有指标。

```sh
python scripts/omics_qc.py cells.h5ad --unit capture --layer counts --outdir qc
```

细胞键用 `obs_names` 配合分组列。只有确认 X 是原始计数时才改用 `--use-x`。基因符号默认取 `var_names`，另列时加 `--symbol gene_symbol`。脚本按人鼠常见的 `MT-` 前缀识别，忽略大小写。先核实物种、注释和基因覆盖。未匹配或总计数为零时线粒体占比为 NA，部分基因缺测时不要套用全基因阈值。

每次指定新目录。`cells.tsv` 保存逐细胞总计数、检出基因数和线粒体百分数，`groups.tsv` 列出各组数量、可评数和分位数，`qc.svg` 对照中位数和 P10–P90。三列横轴不同。某组整体偏低时先核平台、分选和样本来源，必要时按 [Scanpy 教程](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html)补看组内小提琴图和总计数对检出基因数的散点图，按线粒体占比着色。图中异常是回查线索，脚本不自动删细胞。

### 双细胞与异常标记

按实际捕获区分可共同进入同一液滴的细胞，整合前查双细胞。优先核对已有标签与评分。对合适的原始计数，参照 [Scanpy 的 Scrublet 示例](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html)或 [scDblFinder 多捕获教程](https://www.bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/introduction.html)。对照各捕获的分数分布、负载信息及疑似混合标志。自动界值不稳时先标记，再结合分群与[同细胞证据](#同细胞共检出)复核。

以下用 Scanpy 1.12.6 和 scikit-image。输入为已完成条码判定、尚未归一化的细胞计数，`capture` 标识实际捕获。例中采用软件默认预期率。实际使用时按各次捕获的装载信息设定，差异大时分开运行。

```python
import scanpy as sc
q = adata.copy()
q.X = q.layers["counts"].copy()
sc.pp.scrublet(q, batch_key="capture", random_state=0)
sc.pl.scrublet_score_distribution(q)
print(q.obs.groupby("capture")["doublet_score"].describe())
```

在[分数分布图](https://scanpy.scverse.org/en/stable/api/generated/scanpy.pl.scrublet_score_distribution.html)对照实测细胞与算法生成的双细胞。若无清晰分界，保留连续分数并回查分群。两组各 180 个模拟细胞已跑通评分与绘图，未验证真实双细胞识别率。

参考 [OSCA 质控章节](https://bioconductor.org/books/release/OSCA.basic/quality-control.html)按组看离群值。明确项目决定中哪些是排除条件，哪些只作提示，哪些缺证待核。主分析按已审定规则排除待复核细胞。若某一组织、条件或稀有类型损失集中，先回看原始分布与入组差异，再决定是否调整。

### 复核已有决定

在上述环境用已有逐细胞 TSV。必需列为 `cell_id`、分组列、`n_counts`、`n_genes`、`pct_mt`（百分数，0–100，缺测用 NA）。可选列传已有保留、提示和空液滴通过状态，支持 true/false、1/0、空白或 NA。H5AD 也能从 obs 读取这些可选列。未做的检测省略对应参数，混合覆盖时未测行留空。

```sh
python scripts/omics_qc.py metrics.tsv --metrics --unit capture --keep keep --flag flagged --droplet-pass droplet_pass --outdir audit
```

分开看 `kept / decided`、未判数量、保留者中有标记的比例和已检测条码中的未通过数。无分母显示“—”。只给通过后的细胞无法还原损失。既有标记不代表剔除，多项失败可以重叠，不能相加当成总损失。核对细胞键、去留原因和矩阵索引，按组比较 QC 前后分布。对照已存结果只能验证汇总与执行口径，科学判断还需对照异常群及独立证据。

[按输入查其他方法](omics-catalog.md#单细胞读入与质控) · [批次与整合](#批次与整合) · [实测范围](../README.md#单细胞与空间组学)

## 降维与聚类

有审定标签且只需按组汇总时直接沿用。新建图谱时先留一份未整合的对照，按 [Scanpy 聚类教程](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html)从质控后的全基因计数开始。假定 `adata` 的原始计数层为 `counts`，`obs` 有捕获编号 `capture` 和用细胞键对齐的线粒体百分数 `pct_mt`。后者未测时从画图列移除。单一捕获可省略选高变基因的 `batch_key`。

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

按捕获选高变基因后，这里仍用未经批次校正的 PCA 建图。将 `capture` 和簇交叉计数，看孤立簇在其他捕获是否也有相应标记。若只见于一个捕获且质量指标异常，先回查该组的背景和双细胞。相邻分辨率下稀有群归属改变时，结合[标记与重复](#注释与标记)再定标签。UMAP 上分开本身不足以定义新类型。

本例用 Scanpy 1.12.6 和 igraph 在 360 个模拟细胞上跑通建图、分群和绘图，只核对代码和产物。

## 批次与整合

逐队列核对年龄或处理与批次的交叉覆盖。完全混杂只能描述联合差异。先看未整合结果，批次未明显干扰目标就沿用。要联合建图再按[输入选方法](omics-catalog.md#聚类与注释)，保留原计数和未整合表示。

按 [Seurat 整合对照](https://satijalab.org/seurat/articles/integration.html)分层预处理，用同一批细胞比较 PCA 基线与较保守的 RPCA，已有 Harmony 流程可直接对照。例中 `obj` 已按教程建好两套 UMAP，列名按项目替换。

```r
for (view in c("umap.unintegrated", "umap.rpca"))
  print(Seurat::DimPlot(obj, reduction = view, group.by = c("batch", "cell_type")))
```

同类细胞内查批次分离，同时核对稀有群标记、条件差异是否保留。只凭 UMAP 混得均匀不能判断优劣。生物差异消失就对照原表达，暂缓采用该整合结果。

本机 Seurat 5.5.1 在模拟坐标上生成了两张 DimPlot 和下文点图，PDF 可读，点图中 20/30 个细胞检出对应 66.67%。Rscript 退出时报 `0xC0000005`，整体未通过。未测试整合拟合或 SingleR 注释。

## 注释与标记

用未整合表达先定谱系，再分亚型。复用标记表前核对簇成员、比较对象、表达层和可测基因。子聚类后按当前成员重判。分开记录作者标签、参考预测、身份、状态和待核原因。

[标记脚本](../scripts/omics_markers.py)按 `var_names` 精确匹配。输入同物种、同面板的 H5AD 原始计数层，补零后无法识别未测基因。需同供者同条件对照时先分条件。在技能根目录用 [AnnData 环境](../README.md#单细胞与空间组学)运行，按实际列名和基因替换示例，输出到新文件。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cluster --layer counts --positive CD3D TRAC --competing CD79A MS4A1 --out markers.tsv
```

`fraction_in/out` 比较同单位簇内外检出率，分母为 `measured_in/out`。无对照或缺测时相应比例为 NA。结合表达强度比较支持与竞争标记，冲突时区分混群、[同细胞共检出](#同细胞共检出)与环境背景。证据只支持上级类型时就停在该级。脚本不自动注释、检验或删细胞。

用[点图](#标记点图)看模式，逐样本核对是否由单个样本驱动。有匹配参考时按 [SingleR 诊断](https://bioconductor.org/books/release/SingleRBook/annotation-diagnostics.html)查看预测对象 `pred`，用 `SingleR::plotScoreHeatmap(pred)` 找难区分的候选标签，保留 `pruned.labels` 中的待定项。参考不覆盖该类时不强行选最近标签。

## 同细胞共检出

两个标记检出率各为 50%，阳性细胞可以完全相同或完全不同。用同物种、同面板 H5AD 原始计数层，按 `var_names` 指定两个不同基因。技能根目录下用 [AnnData 环境](../README.md#单细胞与空间组学)运行 `--pair`。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cluster --layer counts --pair CD3D CD79A --out joint.tsv
```

逐单位、逐簇看 `neither`、`a_only`、`b_only` 和 `both`。`measured_both` 只计两基因均实测的细胞，分母为零时共检出率 `fraction_both` 为 NA。计数大于零代表检出，双阳性不足以判定身份或双细胞。

四项和应等于共同实测数。要看样本差异时，用 R 读入 `d <- read.delim("joint.tsv")`，再用 `stripchart(fraction_both ~ cluster, data = d, method = "stack", vertical = TRUE)` 画每个单位的比例，极端值回查分母。

## 标记点图

只改名称或配色可沿用原值。合并亚群须按细胞键对齐新分组，从成员细胞重算表达和检出率。例如两群各检出 9/10 和 0/90，合并为 9/100。

用 [Seurat DotPlot](https://satijalab.org/seurat/reference/dotplot) 查看有常规对数归一化 RNA 表达的对象。以下点大小为组内检出比例，颜色取还原到线性尺度后的组内均值再做 `log1p`，关闭逐基因标准化。

```r
Seurat::DotPlot(obj, features = c("CD3D", "TRAC", "CD79A", "MS4A1"),
                assay = "RNA", group.by = "cell_type", scale = FALSE)
```

按[相同成员和分母](#注释与标记)复核关键点。未测基因不可补零。若按基因缩放，合并后重做缩放并注明方向。跨图统一分类配色，保留[可编辑源稿](research.md#科研绘图与展示)。

## 组成与表达

问“某类细胞是否变多”看[组成](#细胞组成与差异丰度)。问“同类细胞内表达是否改变”先按样本[汇总计数](#pseudobulk-汇总)，已有汇总表就直接看[差异检验](#表达差异检验)。

### 细胞组成与差异丰度

固定可比母群和取样单位。只有筛过的目标群不能推全组织比例。[组成脚本](../scripts/omics_composition.py)在技能根目录用 Python 标准库运行。TSV 每行一个母群细胞，含唯一 `cell_id`、分组和类型列。未定标签显式填写并保留在母群。按需加 `--plot`。

```sh
python scripts/omics_composition.py cells.tsv --by donor condition --type cell_type --target pDC --out proportions.tsv --plot proportions.svg
```

核对每个实际观测组的 `n_target / n_parent` 和图中分母。整表无目标先核名称和输入范围。有母群但没见目标时比例为零，该类型表达仍缺测。完全缺组不补零，需和样本表对照。图中每行是一个供者在一个条件下的观测，同一供者多次出现需保留配对。

只问比例就停。有独立重复再按问题选检验。离散类型的样本比例看 [propeller](https://bioconductor.org/packages/release/bioc/vignettes/speckle/inst/doc/speckle.html)，多类型相对组成看 [scCODA](https://pertpy.scverse.org/en/stable/tutorials/notebooks/sccoda.html)，图上的局部丰度看 [Milo](https://bioconductor.org/packages/release/bioc/vignettes/miloR/inst/doc/milo_demo.html)。后两者分别需要完整组成和邻域信息，单一目标比例表不够。

### pseudobulk 汇总

用审定细胞的全基因原始计数。在技能根目录用 [AnnData 环境](../README.md#单细胞与空间组学)运行[汇总脚本](../scripts/omics_pseudobulk.py)，用新目录保存。整份对象须放入内存，大型图谱沿用项目分块流程。

```sh
python scripts/omics_pseudobulk.py cells.h5ad --by donor cell_type --metadata condition --layer counts --outdir pb
```

例中每位供者只有一个条件，`--metadata` 在组内须恒定。配对或纵向设计将条件、时间点等改放入 `--by`。确认 X 是计数时才用 `--use-x` 替换 `--layer counts`。将 `counts.csv` 的列与 `samples.csv` 的 `pseudobulk_id` 逐一对齐，核对 `n_cells`、总计数和缺组。只要求汇总时交付这两张表，不作差异判断。

已有 Seurat 对象可按[官方汇总示例](https://satijalab.org/seurat/articles/de_vignette)用 `AggregateExpression`，按生物样本和类型求和。担心组间细胞量不均时，用 `boxplot(n_cells ~ condition, data = subset(read.csv("pb/samples.csv"), cell_type == "pDC"))` 诊断单一类型，离群点回查样本。

### 表达差异检验

按细胞类型统计独立个体数，检查目标效应能否估计、残差自由度是否足够。缺重复只做描述。配对条件可用 `~ donor + condition`，个体内恒定的年龄组不能与个体固定效应同时估计。

参考 [Bioconductor 分细胞类型比较](https://bioconductor.org/books/3.19/OSCA.multisample/multi-sample-comparisons.html)，先从两张汇总表中提取同一类型。以下例子只接独立供者、无需其他协变量的两组比较。按项目替换 `pDC`、`young` 和 `old`，A 为参照，B 为比较组。

```r
m <- read.csv("pb/samples.csv", row.names = 1, colClasses = "character")
x <- as.matrix(read.csv("pb/counts.csv", row.names = 1, check.names = FALSE))
stopifnot(identical(colnames(x), rownames(m)))
meta <- subset(m, cell_type == "pDC" & condition %in% c("young", "old"))
meta$condition <- factor(meta$condition, levels = c("young", "old"), labels = c("A", "B"))
stopifnot(!anyNA(meta$donor), all(nzchar(meta$donor)), !anyDuplicated(meta$donor),
          all(table(meta$condition) >= 2))
counts <- x[, rownames(meta), drop = FALSE]
```

把 `counts` 和 `meta` 传入[edgeR 与评估图](omics-analysis.md#bulk-转录)，正的 `logFC` 表示 B 高于 A。重复数检查只拦明显不足。配对或批次设计另建模型，也可按 [DESeq2 教程](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)指定设计和对比，用 `plotMA(res)` 检查低计数区效应。本机未运行 DESeq2。

回查各供者，报告方向、效应、不确定性和多重校正范围。大类变化可能来自亚型组成，必要时在相同阶段内重比。多物种分开分析后按[同源映射](science.md#查基因与证据)对照方向。需要[富集](science.md#候选列表与本地富集)时再传检验结果。

本机用 320 个模拟细胞、8 位供者、两类细胞验证了汇总、单类型取列和 edgeR 对比方向，跨条件重复供者被独立组示例拦截。

## 注释方法评估

评估[方法](omics-catalog.md#聚类与注释)对新供者的适用性时，在筛标记、选分辨率和定阈值前按供者留出，配对样本一起划分。全体选完方案再逐一留出只能评估敏感性。缺独立标签时报告覆盖率、冲突和一致性。

有独立标签时按细胞键合并成 `d`，每位供者单独用 `table(d$truth, d$prediction, useNA = "ifany")` 核对真实类型与预测，保留拒判列。用原始计数看覆盖，按行比例看误分去向，避免多数类掩盖稀有群。

## 按需扩展

问分化方向查[轨迹与谱系](omics-analysis.md#轨迹与谱系)，找起点与方向依据。问机制查[调控与通讯](omics-analysis.md#调控与通讯)，核对分子覆盖、细胞组成和独立实验。免疫组库、scATAC 和多模态查[专题](omics-analysis.md#多模态与专题)，按测量单位和配对关系判断。

复核 pySCENIC 时，按唯一细胞键对齐 AUCell 活性与声明的细胞集合，注明缺失步骤。新推断先核对物种、基因组版本、转录因子与基序库。抽样试跑只说明流程可执行，不能代替全量推断。
