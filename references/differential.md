# 转录与蛋白差异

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

[单细胞汇总](pseudobulk.md#pseudobulk-汇总)的两张表可从任一语言传给另一端。将输入换成 `pb/counts.csv pb/samples.csv`，加 `--cell-type pDC` 只选一个类型。回查 `samples.csv` 的供者、`contrast_role` 和细胞量，对异常样本和低丰度大效应逐一看原始计数。

按特征 ID 对齐各自结果。edgeR 与 PyDESeq2 的过滤、归一化和检验不同，保留各自可检验范围及校正结果，做[富集](databases.md#候选列表与本地富集)时传对应的可入选背景。复现原版 [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) 时沿用原实现与参数。

用模拟数据核过配对、供者编号前导零与反向比较的效应变号，未检验显著性校准。PyDESeq2 若回退到均值离散度趋势，保留该提示。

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

[MSnbase](https://bioconductor.org/packages/release/bioc/html/MSnbase.html) 的 `naset` 可用列名构造演示配对。技术通道不能当供者。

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

两端核过模拟独立与配对设计的效应及校正值。复杂设计另查[已知差异](https://pylimma.readthedocs.io/en/latest/validation/known_differences.html)。
