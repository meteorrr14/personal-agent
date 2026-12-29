# 转录与蛋白差异

全量差异表可[生成候选与背景](databases.md#取名单与交集)，方向、对比和可检验范围按本次设计确定。只重画用[原结果表](figures.md#重画诊断图)。

## bulk 转录

**先看样本差异来自哪里。** 参考[哈佛 bulk 质量报告 §3–5](https://bcbio.github.io/rnaseq-reports/01_quality_assessment/quality_assessment.html)。有比对报告时，按建库方案看测序深度及外显子、内含子、rRNA 构成。只有矩阵时，从文库总量、检出基因数和样本相关性开始。用适合可视化的变换值做 PCA，把偏离样本连回批次、建库和生物学分组。若主要变化与批次一致，先看[设计能否分离两种效应](statistics.md#批次与分组)，再决定协变量或分层。单凭 PCA 偏离不删样本，不能用校正后的坐标做计数检验。

**先选设计。** 下方 RNA 和蛋白命令默认比较两组独立供者，每人一个观测，遇到重复供者会停止。若同一批供者各有 A、B 两次观测，在相应命令末尾加 `--paired`。脚本按供者编号配对，所选类型与两条件范围内，每位供者每个条件须恰有一个样本。缺一侧或重复会停止，不能把不同人的两个样本按行序配对。每组至少两位独立供者只是最低运行条件。技术重复先按平台合并，残缺配对、多时点、另有协变量或混杂因素时另行[设计比较](research.md#实验设计与统计)。

用两个 CSV，矩阵行为全基因，列为样本，首列为唯一基因 ID。样本表首列为唯一的样本 ID，顺序与矩阵列名一致，另有 `donor` 和 `condition`。核对原始整数计数来源，不能传 TPM、对数表达、插补值或校正后的表示。自定义字段按[课题列名](pseudobulk.md#课题列名不同)指定。下例在[课题目录](environment.md#从课题目录运行)执行，`--test B --reference A` 表示 B 相对 A，正效应为 B 更高。每次用新输出目录。

**配对核对。** 用供者固定效应加条件效应，检验同一供者内 B 相对 A 的变化。输出 `samples.csv` 中核对 `contrast_design`、`contrast_role` 和 `design_df_residual`。n 对完整观测的设计残差自由度为 n − 1，独立设计为总样本数减 2。这是设计层面的自由度，单基因检验或方差收缩后的自由度可能不同。RNA 诊断图用线连接同一供者的两个点，蛋白箱线图把同一供者的参照和比较样本相邻放置。若个别样本偏离，先回查供者编号、批次和质量。

供者按文本去掉首尾空格再判重、配对。`01` 和 `1` 仍是两人。空白、`NA`、`N/A`、`NaN` 按缺失处理，不能用两份未知来源的样本凑成一对。

### Python 计数差异

[Python 脚本](../scripts/omics_de.py)采用 [PyDESeq2](https://pydeseq2.readthedocs.io/en/latest/auto_examples/plot_pandas_io_example.html)。去掉所选样本全零的基因，转成样本 × 基因，[模型公式](https://pydeseq2.readthedocs.io/en/latest/generated/pydeseq2.dds.DeseqDataSet.html)默认 `~condition`，配对时为 `~donor + condition`。拟合负二项模型并做 Wald 检验。独立过滤的目标 FDR 为 0.05。

```powershell
& $py -X utf8 "$skill/scripts/omics_de.py" counts counts.csv samples.csv --reference A --test B --outdir de-rna-py
```

看 `results.csv` 的 `log2FoldChange`、`lfcSE`、`pvalue` 和 `padj`。保留异常值处理和独立过滤产生的空值。按需[从表画 PCA 与 MA 图](figures.md#重画诊断图)。用归一化计数加一取 log2 做 PCA。`samples.csv` 保留归一化因子与主成分坐标。

### 计数交接与评估

[单细胞汇总](pseudobulk.md#pseudobulk-汇总)直接接入同批输出的两张表。将输入换成 `pb/counts.csv pb/samples.csv`，加 `--cell-type pDC` 只选一个类型。回查 `samples.csv` 的供者、`contrast_role` 和细胞量，对异常样本和低丰度大效应逐一看原始计数。

保留实际受检 ID、过滤和校正范围。汇总表的基因列是 `gene_id`，可直接用 `results.csv` [取名单和同次背景](databases.md#取名单与交集)或[排序](databases.md#多证据排序)。不同实现的默认过滤和统计量可能不同。

用模拟数据核过配对、供者编号前导零与反向比较的效应变号，未检验显著性校准。PyDESeq2 若回退到均值离散度趋势，保留该提示。

## 蛋白丰度

**共用输入。** 使用已归一化的蛋白 × 样本 log2 强度和[独立组或完整配对样本表](#bulk-转录)。配对时加 `--paired`。首列保留蛋白组 ID，不用基因名覆盖。原始肽段或前体离子数据先按 [directLFQ](https://github.com/MannLabs/directlfq) 等适用流程汇总，技术重复不增加独立个体数。

### 检出覆盖与配对缺失

先读选定两组的样本表和 log2 强度矩阵。保留 `NA`，核实供应商是否另用零表示未检出。log2 尺度上的 0 也可能是有效读数。下面演示完整配对的样本表，蛋白可以缺测。独立设计把两处 `paired` 都关掉。配对表缺整位样本时先查设计，不通过填空或删列绕过。

```python
from scripts.omics_de import load_contrast, protein_coverage
x, meta = load_contrast("log2.csv", "samples.csv", "A", "B", paired=True)
samples, coverage = protein_coverage(x, meta, "A", "B", paired=True)
print(coverage.complete_pairs.value_counts())
ax = samples.plot.scatter("median_log2", "missing_fraction")
```

`reference_observed` 和 `test_observed` 分别除以该组的 `*_total`。配对时还看 `complete_pairs`。若 A 只测到供者甲、B 只测到乙，两组均有检出，能比较的配对却为零。此时报告检出覆盖，不能估计供者内差异。若某批次集中缺失，先看样本图与采集批次。缺失与丰度有关时需先评估缺失机制，报告过滤前后的蛋白数和敏感性。下方差异脚本只接收完整强度。

[MSnbase](https://bioconductor.org/packages/release/bioc/html/MSnbase.html) 的 `naset` 可用列名构造演示配对。技术通道不能当供者。

### Python 蛋白差异

对完整矩阵用 [Python 脚本](../scripts/omics_de.py)执行 [pylimma](https://pylimma.readthedocs.io/en/latest/) 的线性模型与经验贝叶斯方差估计。

```powershell
& $py -X utf8 "$skill/scripts/omics_de.py" log2-protein log2.csv samples.csv --reference A --test B --outdir de-protein-py
```

结果列为 `log_fc`、`p_value` 和 `adj_p_value`。[诊断图](figures.md#重画诊断图)包括样本箱线图和平均丰度对残差标准差散点图。

### 蛋白交接与评估

用 B 减 A 的 log2 均值差和 BH 校正。按蛋白组 ID 对齐 `results.csv`，按供者和组别核对 `samples.csv`。完整配对时均值差也等于各供者 B 减 A 的平均值。还需按 [limma 第 9.4 节](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf)核对供者效应。对完整等权配对，`residual_sd` 应等于供者内差值的样本标准差除以 √2。若诊断图提示样本整体偏移或明显的均值方差趋势，回查归一化、批次和模型。

已核过模拟独立与配对设计的效应及校正值。复杂设计另查[已知差异](https://pylimma.readthedocs.io/en/latest/validation/known_differences.html)。
