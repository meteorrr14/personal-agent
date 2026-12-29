# 代谢组实作

从已定量的峰表或确认尺度的结果矩阵接手。只有原始谱图时还需平台对应的峰提取、对齐、注释和质控记录。只有筛选名单时不重建全量 PCA 或多重校正。交付包、物种、组织与峰 ID 先看[接手指南](omics-analysis.md#非靶向代谢组)。

## 接手已填补的峰表

已有 R 质控、PQN 归一化或其他处理时，先从脚本和交付说明定位实际输入、筛选顺序、变换尺度及填补位置。工作目录缺复核材料时查交付包。优先用填补前原表统计检出。只有填补后矩阵时，需同一版本的完整填补清单或掩码，并确认缺测编码和填补含义。`peak_quality` 无法识别正数是实测还是填补。

下面用 [pandas 的 mask](https://pandas.pydata.org/docs/reference/api/pandas.DataFrame.mask.html) 把填补位置标回缺失。实际清单先核对峰和进样 ID，保留前导零。每个填补位置应唯一，筛选前的清单先按保留名单对应到目标矩阵。未匹配的键查清后再统计。

```python
import pandas as pd

filled = pd.DataFrame([[20., 20., 20., 20.]], index=["P"], columns=list("ABCD"))
cells = pd.DataFrame({"feature_id": ["P"], "sample_id": ["C"]})
flags = cells.assign(imputed=1).pivot(index="feature_id", columns="sample_id", values="imputed")
if not (flags.index.isin(filled.index).all() and flags.columns.isin(filled.columns).all()):
    raise ValueError("填补清单有未匹配的峰或进样，请核对 ID 和筛选版本")
observed = filled.mask(flags.reindex_like(filled).eq(1))
print(filled.count(axis=1), observed.count(axis=1))
```

模拟中 P 的四次进样只有三次实测。只有按原定义可判为未检出的空位才计入未检出，进样失败另列。掩码能恢复缺失位置，不能逆转归一化或消除填补对处理参数的影响。原表和清单都缺时，原始检出率未知。比较[组别与时间](omics-analysis.md#组别与时间)时，若结论依赖填补，报告这种敏感性。

## 逐峰质控

下例用[基础环境](environment.md#从课题目录运行)的[代谢组函数](../scripts/metabolomics.py)。`areas.csv` 首列 `feature_id`，其余列为进样。样本表以 `sample_id` 为键，`role` 为 sample、qc 或 blank，`batch` 为分析批次，生物样本另有 `donor` 和 `condition`。同一批按同一 QC 池核对。下例假定空值或 NA 表示未检出。零值要按供应商定义处理。

```python
import pandas as pd
from scripts.metabolomics import peak_quality, log_areas, pca, contrast
from scripts.omics_ids import unit_ids

area = pd.read_csv("areas.csv", dtype=str, keep_default_na=False).set_index("feature_id")
area = area.replace({"": None, "NA": None}).astype(float)
meta = pd.read_csv("samples.csv", dtype=str, keep_default_na=False).set_index("sample_id")
meta["batch"] = unit_ids(meta.batch)
if not meta.index.is_unique or set(area.columns) != set(meta.index):
    raise ValueError("核对进样清单和分析批次")
quality = pd.concat({k: peak_quality(area[batch.index], batch)
                     for k, batch in meta.groupby("batch")}, names=["batch", "feature_id"])
bio = meta[meta.role.eq("sample")].copy()
bio["donor"] = unit_ids(bio.donor)
detected = area[bio.index].notna().T.groupby(bio.condition).mean().T
```

`quality` 含填补前检出数、线性尺度的 QC CV%、空白与样本中位数。零均值或不足两次检出不报 CV。看 `detected` 区分普遍不稳和仅一组未检出。用空白判背景要核空白类型。高 CV、低检出或异常进样先定位原因，说明筛选依据和保留量。[mQACC 指南](https://pmc.ncbi.nlm.nih.gov/articles/PMC9420093/)。

有顺序时逐批画峰强度对进样顺序，单独标出穿插 QC。漂移校正需足够密且覆盖全程的同源 QC，用留出的 QC 判断漂移和变异是否减小。批次与条件完全重合时无法用校正证明组间差异。无校正证据保留原值。

### 缺测与漂移

先对照原始导出、峰提取状态、空白和同一标本的重测。整针普遍偏低先查进样失败，低强度处集中缺失考虑检出限，同一峰只在某批消失先查对齐或批次。只凭缺测图不能认定机制。保留填补前矩阵，报告每组检出数和总数。重复上机要区分按进样的检出率与按个体的覆盖。

例如每个供者始终属于一组，按个体看“至少一次检出”的覆盖时还需列各人的测量次数。重测越多，越容易至少检出一次。

```python
if bio[["donor", "condition"]].eq("").any().any():
    raise ValueError("先核生物样本的独立个体和分组")
if bio.groupby("donor").condition.nunique().gt(1).any():
    raise ValueError("分组改变时要按访视或配对条件分开计算")
present = area[bio.index].T.notna().groupby(bio.donor).any()
by_donor = bio.groupby("donor").condition.first()
coverage = present.groupby(by_donor).sum().T
print(by_donor.value_counts(), bio.groupby("donor").size())
```

只有真实进样顺序和同池 QC 时才试漂移。以下演示单批在 log₂ 尺度用两侧 QC 做分段线性插值。事先留出若干内侧 QC，比较其偏离训练 QC 中位数的平均绝对误差和偏离插值曲线的误差。这里只做诊断。按实际批号、进样 ID 替换示例值，顺序列用仪器记录的数值。

```python
from scripts.metabolomics import qc_drift_check
batch = meta.loc[meta.batch.eq("B1") & meta.role.isin(["qc", "sample"])]
lx, _ = log_areas(area[batch.index], "none")
drift = qc_drift_check(lx, batch, holdout=["QC03", "QC07"])
print(drift[["train_qc", "held_qc", "usable", "before_mae", "after_mae"]])
```

先核可评估数，边界外不外推。留出误差不降或只剩个别时点，就保留原值，不能把拟合曲线当校正依据。若证据支持乘性漂移，可逐峰用原 log₂ 值减拟合趋势、加回批内基准，再用未参与选法的时点验证。不要用组间差来调漂移曲线。可对照 [GPTomics 的归一化与 QC](https://github.com/GPTomics/bioSkills/blob/d91ed3d563019e649dc854c56ccd62551359488a/metabolomics/normalization-qc/SKILL.md)。

## 归一化选择

先核供应商做过什么。样本间归一化处理整体信号差异，取对数改变数据尺度，PCA 缩放控制特征权重。三步分开决定，避免把标准化矩阵再当原始峰表处理。 已做 PQN 的矩阵先查参考谱、除数及对数变换记录，确认尺度后接下游。

| 输入与假设 | 实作 |
| --- | --- |
| 已校正的正线性值，或没有充分理由改变总量 | `log_areas(area[bio.index], "none")` 只取 log₂。已是 log₂ 时直接使用，行 z 分数不能还原倍数。 |
| 有可解释的稀释或装载因子 | `log_areas(area[bio.index], "external", factors)`，`factors` 是按进样 ID 标记的正除数。不同化学类别依赖不同内标时先按对应关系校正。 |
| 大部分共同检出的峰稳定，差异主要为整体倍乘 | `"median_ratio"` 用各峰相对跨样本几何均值的比值中位数作除数。检查共同峰覆盖和因子与条件的关系。全局生物变化时可能被消掉。 |
| 总和固定的相对组成 | 比较有依据的组分比或对数比。零值先查含义。明确分母，不推断绝对浓度。见[Nutrimouse 示例](figures.md#公开数据实作)。 |

对同一份数据比较有依据的备选方案，看技术变异、独立参照和关键效应的稳定性。不要按分组最开、显著峰最多来选。[预处理比较](https://doi.org/10.1007/s11306-016-1030-9)。

## PCA 与批次

示例假定已处理技术重复，传入可比较的正值或缺失。没有稀释证据，先不调样本总量。只用研究样本拟合。无监督探索可另投影同尺度 QC，空白单查。

```python
from scripts import figure_panels as fp
import matplotlib.pyplot as plt

logx, factors = log_areas(area[bio.index], "none")
scores, weights, explained = pca(logx, scale="pareto", missing="complete")
print(explained, weights.PC1.abs().nlargest(5))
styles = {"A": (fp.BLUE, "o"), "B": (fp.ORANGE, "^")}
with plt.rc_context(fp.paper_style()):
    fig, ax = plt.subplots(figsize=(89*fp.MM, 76*fp.MM), layout="constrained")
    fp.pca_scores(ax, scores, explained, bio.condition, styles)
    ax.legend()
    fig.savefig("pca.pdf")
    plt.close(fig)
```

`center` 只中心化，`pareto` 再除以标准差的平方根，`unit` 除以标准差。低信号噪声也可能被放大。`complete` 只留拟合样本中完整且有变异的峰。报告剩余峰数。缺失可解释时用 `missing="median"` 对照，按拟合集逐峰填补，仅用于可视化。大面积或某组系统性缺测时，不用统一小值制造分群。

`scores` 行为样本，`weights` 行为特征，`explained` 为方差占比。同一坐标按条件、批次、进样顺序重看，查高权重峰、异常样本和缺失模式。整轴反号不改变几何关系。分离不能替代检验，离群不能直接作为删样依据。[统计与绘图示例](https://www.nature.com/articles/s41467-025-63751-1/figures/4)。

**投影和共同展示**　先决定能否改动坐标。沿用已拟合的轴时固定峰集、中心、缩放和载荷。默认 `complete` 下若某个 QC 缺少所需峰，列出未投影的样本，不能为了投影暗改峰集。若目的只是共同展示，`common` 先按研究与待投影样本共同可用的峰筛选，重新用研究样本拟合。此时 QC 参与了选峰，不能当独立验证。示例适用于同批、可直接取对数的可比信号。

```python
view = meta[meta.role.isin(["sample", "qc"])]
all_log, _ = log_areas(area[view.index], "none")
needed = all_log.loc[weights.index, view.index[view.role.eq("qc")]]
incomplete = needed.isna().sum()
print(incomplete[incomplete.gt(0)])
joint, common_weights, joint_var = pca(all_log, "pareto", fit_ids=bio.index, missing="common")
print(len(weights), len(common_weights), explained.PC1, joint_var.PC1)
```

训练轴示例中的 `weights` 来自上文 `complete`。重新拟合后用 `joint` 重画全部点，图注注明方差占比属于拟合集。若使用外部因子或批次校正，投影也要沿用相同变换。

## 公开峰表示例

用 [MTBLS79 的第 7 号工作簿](https://ftp.ebi.ac.uk/pub/databases/metabolights/studies/public/MTBLS79/FILES/Dataset07__SFPM.xlsx)练习“PCA 看得出分组，仪器就稳定吗”。[原文图 1](https://www.nature.com/articles/sdata201412#Fig1)确认是牛羊心肌提取物。[pmp 读表示例](https://rdrr.io/bioc/pmp/src/R/data.R)可参考去掉末行均值、把零记为缺失的做法，其中血清描述与原文不符。这里只用已过滤峰表，不复现原论文的漂移校正。

在[基础环境](environment.md#从课题目录运行)运行[组图](../examples/mtbls79.py)和[多批比较](../examples/mtbls79_compare.py)，分别输出到新目录。

```powershell
& $py -X utf8 "$skill/examples/mtbls79.py" ./Dataset07__SFPM.xlsx ./mtbls79-out
& $py -X utf8 "$skill/examples/mtbls79_compare.py" ./Dataset07__SFPM.xlsx ./mtbls79-comparison
```

8 批共 134 条生物样本记录和 38 条同池 QC。生物样本按 `Class2` 识别出 20 只动物。保留重复记录评价重测，独立样本数按动物算。第 2、3 批各测全这 20 只，取两批共同检出的峰，在第 2 批拟合缩放和 PCA，第 3 批投影到同一坐标。另取所有 QC 共同检出的峰逐批比 CV。分群清楚和技术变异可以同时出现，重测不算独立验证。

第 2、3 批共同完整峰 1,637 个，8 批 QC 共同检出 1,965 个。另看第 2 批加入 4 条 QC，原 1,767 个研究样本完整峰有 79 个在 QC 缺失，改取 1,688 个共同峰后 PC1 从 32.03% 变为 32.73%。两次拟合的点和解释率要成套使用。

## 差异与下游分析

两组、无其他协变量，用未填补的 log₂ 强度。先确认[独立单位与批次](statistics.md#批次与分组)。每个个体每条件一份。下例生物样本仅有 A、B 两组。

```python
result = contrast(logx, bio, "A", "B", paired=False)
result.join(detected.add_prefix("detected_")).to_csv("peak_effects.csv")
```

独立组用双侧 Welch 检验，同一个体完整配对用 `paired=True`，按 ID 取 B−A。对每峰保留可用观测，配对按完整对计算。查 `n_reference, n_test, n_pairs`（配对才有最后一列）、`effect`、未校正的 95% 区间与 `status`。自由度不足或无方差时不报 P。校正用下述[检验族](#检验族和拟合复核)。区分低于检出限与随机缺失，单侧未检出先报检出率和分母，不填零做倍数。

### 两组变化量之差

两组人不同，每人固定一组，有前后两份标本。无须调整其他协变量时，用未填补的 log₂ 强度按[供者编号](statistics.md#供者编号)对齐。外部表先排查无穷值。原始零值先核对未检出编码，取对数后的 0 可以是有效值。每人每次只留一份已处理技术重复的测量。`visit` 用样本表中的两个实际标签。

```python
from scripts.metabolomics import paired_changes, contrast

delta, people = paired_changes(logx, bio, before="0", after="1")
print(people.groupby("condition", observed=True).size())
print(people.loc[people.n_peaks_paired == 0])
effect = contrast(delta, people, reference="B", test="A")
print(effect[["n_reference", "n_test", "effect", "low95", "high95", "p_bh", "status"]])
```

**随访缺失**　[配对脚本](../scripts/metabolomics.py)要求样本表中每人每次恰好一行。`people` 按人给出当前峰表中基线、随访、两次共有的有效峰数（`n_peaks_before`、`n_peaks_after`、`n_peaks_paired`）。整次全空会提示供者和访视，先核原表、筛峰步骤与进样记录。两次都有值也可能没有共同峰。逐峰用两次均可测的人，按组报告有效人数和缺失情况，不补零。

[模拟例](../tests/test_metabolomics.py)中 A 组两人的变化为 2、4，B 组为 1、3。A 比 B 多升 1 个 log₂ 单位，即变化倍数之比为 2。若两组都在首批测基线、次批测随访，共同加性批次偏移在组间相减时抵消，组别特异的漂移仍能冒充效应。更多访视、协变量或缺失随访走[组别与时间](omics-analysis.md#组别与时间)。

### 同一标本跨批重测

先按批次与组别列独立个体数。暂时缺几只与整组从未同批测量是两种不同的设计。组别和批次完全重合时两种效应无法分开。按峰检查仍有无交叉，因为缺失会改变可估计性。

- **每只动物一个标本，每批重复测，两组动物不同。** 批次覆盖不齐时，用组别与分类批次作固定效应，个体作随机截距。组别效应是调整批次后的平均 log₂ 强度差，模型假设各批共享这一差值，个体内相关可由随机截距描述。对比各批方向与覆盖，交互明显或缺测依赖强度时收窄解释。
- **主要比较已指定一个完整批次。** 只用该批的一人一值做主比较，其他批看效应方向与变异。不能看结果后挑批，也不能把重复测量称作新队列。
- **同一标本同批多针。** 先查异常针。技术误差近似倍乘时可取 log₂ 均值，对应正值的几何均值。目标为平均线性读数就先在线性尺度求均值。记录有效次数和未检出处理。跨批覆盖不均时直接求平均会混入批次差。
- **同一人接受两个条件或多次随访。** 单组用配对差值。两组前后随访看[变化量之差](#两组变化量之差)，多访视看[组别与时间](omics-analysis.md#组别与时间)。重测函数只估计固定的平均组间差。单次测量的独立组若有批次等协变量，另拟合含协变量的线性模型。

```python
from scripts.metabolomics import repeated_contrast
print(bio.groupby(["batch", "condition"]).donor.nunique().unstack(fill_value=0))
fit = repeated_contrast(logx, bio, "A", "B")  # 仅生物样本，未填补，B − A
print(fit.status.value_counts())
fit.to_csv("batch_adjusted.csv")
```

[MixedLM](https://www.statsmodels.org/stable/mixed_linear.html) 以 REML、Powell 拟合。逐峰保留独立个体数、实际记录数、批次数、个体间方差和状态。只对 `tested` 给探索性的正态 Wald 区间和双侧 P。组内个体少时，增加重测次数不能弥补独立个体不足。[模拟研究](https://pubmed.ncbi.nlm.nih.gov/27620283/)显示小样本正态近似可能偏乐观。正式推断先固定目标效应和模型，改用支持 [Satterthwaite 或 Kenward–Roger](https://www.jstatsoft.org/article/view/v082i13) 的实现估计分母自由度，核对同一组别系数、自由度、区间、边界和收敛后再做整族校正。本函数未做该校准。不能把进样数当独立样本量，也不能看哪个方法显著再选方法。

### 检验族和拟合复核

`contrast` 和 `repeated_contrast` 的一次调用对应一组预先计划的比较。先按与结果无关的质控条件确定峰集，再把全表交给函数。BH 的比较数取输入行数，未检验行仅在[校正计算](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)中按 1 占位，结果表的 P 与校正 P 均为空。这样拟合失败不会缩小分母，也不能弥补原始 P 失准或选择性缺失。分块计算或跨比较共用一个检验族时，汇齐计划行后对原始 P 统一重算，不拼接分块校正值。

先查 `status` 和 `fit_note`，保留失败行。

- `too_few` 先看每组独立个体数与剩余自由度，`no_repeats` 查该峰还剩几批和多少个体有重复，`confounded` 回到该峰的分组交叉表。
- `no_residual_variance` 是没有剩余变异，`singular` 是拟合中的奇异矩阵，`not_converged` 是优化未收敛。回查原值、编码、可识别性与适用模型。
- `review_fit` 可能涉及方差边界、Hessian 或不可靠的误差估计。数值收敛且系数有限时保留 `effect` 供复核，区间和 P 留空。先核信号尺度、方差与原始个体读数。仅按非空效应筛选会把待复核项混进去，推断与绘图按 `tested` 取值。

MTBLS79 实跑有 2,488 个峰，完成检验 2,226 个，另 262 个有拟合警告，保留点估计，不报区间和 P 值。BH 分母为 2,488。与只按完成检验的峰校正相比，20 个峰的校正 P 从低于 0.05 变为不低于 0.05。这是校正口径的差异，不能说明生物学效应改变。每峰牛 6–10 只、羊 7–10 只，合计 100–134 条记录。按 `effect_check.csv` 比对第 2、3 批与全批估计，`repeated.csv` 查区间与状态。各批分别校正，不能把三张表显著项并起来解释。这些数字描述可估计性，未作显著峰认定。

方法参考 [K-Dense 的线性混合模型](https://github.com/K-Dense-AI/scientific-agent-skills/blob/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/statsmodels/references/linear_models.md#L229-L253) 与 [GPTomics 的代谢组统计](https://github.com/GPTomics/bioSkills/blob/d91ed3d563019e649dc854c56ccd62551359488a/metabolomics/statistical-analysis/SKILL.md)。本地示例用 Python，限定为上述设计。

### 解释与后续分析

**多组与重复测量**　有批次或协变量就按实验设计建模。独立样本组别×时间看交互，重复个体用能处理个体内相关性的模型。两时点完整配对可先逐个体求变化量，再按独立组比较变化量。避免逐访视拆开检验后比较显著性。[组别与时间](omics-analysis.md#组别与时间) · [单变量分析](https://www.mdpi.com/2218-1989/2/4/775)。

**从峰到结论**　用[火山图和区间图](figures.md#组学专项绘图)定位候选，回到逐个体读数和原始峰质量，核实多种离子、同位素和同分异构体。富集前把候选与可入选背景按同一物种、同一 ID 映射并去重，保留歧义。别把化合物送入基因专用库。联合分析用[标本配对](modalities.md#跨组学样本配对)，预测或 PLS-DA 的填补、缩放、筛峰与调参均限训练折，按独立个体或队列留出。
