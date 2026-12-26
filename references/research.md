# 做研究

## 选题与追问

[找创新点](#选题与创新性) · [重构问题或改写任务](#问题重构与改写) · [逐轮讨论](#方案追问)

### 选题与创新性

用一句话写出拟主张的贡献，找最接近的[正式论文和预印本](science.md#查文献与版本)，对照数据、方法与验证。指出已有工作覆盖了什么、还剩哪项增量，以及最强的竞争解释。借用外领域方法时核对原文的成立条件。深入推演可用 `idea-evaluator`。

找到相似工作时先看数据来自哪里、作者真正预测或测量了什么、用什么证据排除了已有解释。记录影响创新性判断的原文位置与检索截止日。只搜到标题或摘要时把“尚未查到”保留为检索结论。按[同一研究的多份报告](reading.md#研究与版本去重)排重。

给出一项最能区分两种解释的对照，说明什么结果会改变建议。只讨论就停在建议。明确要求验证时才按[实验设计](#实验设计与统计)执行。

### 问题重构与改写

目标有歧义时用 Reframe，从原话与项目材料中找能区分不同解释的事实，改成可检验的问题。例如“预测衰老”可能指估计新供者年龄，也可能指预测同一人的后续变化，前者要隔离供者，后者要划清预测时点与可见信息。

目标已定时用 Sharpen，保留范围，补上会改变做法的输入、对照、产物和判断依据。例如“看看新版效果”可改为“用同一份柜体源文件和相同视角比较尺寸、部件完整性与光影，注明实测范围”。科研以外也适用。只要求改写时交回可直接用的提问。

### 方案追问

要求把方案问透或 `grill-me` 时，先查可自行核实的事实。先问最影响设计的一项取舍，给建议和理由，等回答后再追问依赖它的选项。能决定下一步时收束为已定事项和待验证假设。

## 比较实验

[设计对照](#实验设计与统计) · [比模型或排名](#模型评测与排名) · [判断证据是否独立](#独立验证与结论边界)

### 实验设计与统计

从想支持的结论确定比较组、独立单位、配对关系和效应方向。检查分组是否与批次、来源等重合，能否分开估计。技术重复不增加独立样本数。按目标划分留出集，拟合和选参只用允许看到的数据。若对照不能区分解释，指出缺少的比较。

结合设计选择统计方法，列出有效样本、缺失处理、效应量和不确定性，多重比较注明校正范围。按需用 `nature-statistics`。涉及[个体内表达](single-cell.md#组成与表达)或[切片内邻域](spatial.md#切片内邻域)时沿用各自分母。

### 配对差值与不确定性

只比较一个连续读数时，先按 ID 连线画两组原值，再看每个独立单位的差值。假设各对之间独立、差值适于均值推断。表 `d` 只有 `id`、`group`（A、B）、`value` 三列，完整配对且数值有限。缺对先查原因，不按位置强配。RNA 计数或大量蛋白改走[对应差异模型](omics-analysis.md#bulk-转录)。

```r
stopifnot(!anyNA(d), !anyDuplicated(d[c("id", "group")]),
          setequal(d$group, c("A", "B")))
w <- reshape(d, timevar = "group", idvar = "id", direction = "wide")
stopifnot(!anyNA(w))
delta <- w$value.B - w$value.A
print(c(n=length(delta), mean=mean(delta), stats::t.test(delta)$conf.int))
print(range((sum(delta) - delta)/(length(delta) - 1)))
```

```python
from scipy import stats
w = d.pivot(index="id", columns="group", values="value")
assert set(w.columns) == {"A", "B"} and not w.index.hasnans and not w.isna().any().any()
delta = w.B - w.A
print(len(w), delta.mean(), stats.ttest_rel(w.B, w.A).confidence_interval())
loo = (delta.sum() - delta) / (len(delta) - 1)
print(loo.min(), loo.max())
```

[R t.test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/t.test.html) 用差值的一样本检验，[SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_rel.html) 直接传入 B、A。最后一行逐个留出一对，看结论是否由个别样本主导。这个范围只描述敏感性。样本很少、有明显离群或差值严重偏斜时，先展示所有差值，再按设计决定估计量和区间。

**公开例子**　[R 内置 sleep](https://stat.ethz.ch/R-manual/R-devel/library/datasets/html/sleep.html) 中按 ID 配对，以组 1 为 A、组 2 为 B、`extra` 为读数。打乱行序后两端均有 10 对，平均差 1.58 小时，95% 置信区间 0.70–2.46，逐对留出均值范围 1.24–1.76。若问题是两群体的变化是否不同，直接比较两组差值或检验交互项。[一组显著、另一组未显著](https://sites.stat.columbia.edu/gelman/research/published/signif4.pdf)不能回答组间差异。

### 批次与分组

拟合前先按独立样本列出批次与条件交叉表。下例只检查两个分类变量的加性设计，`d` 每行一个独立样本，`batch` 和 `condition` 均为无缺失的文本分类，各有至少两类。配对、交互或其他协变量应检查实际拟合的完整设计矩阵。

```r
print(with(d, table(batch, condition)))
X <- model.matrix(~ batch + condition, data = d)
print(c(rank = qr(X)$rank, columns = ncol(X)))
```

```python
import numpy as np
import pandas as pd

print(pd.crosstab(d["batch"], d["condition"]))
x = pd.get_dummies(d[["batch", "condition"]].astype(str), drop_first=True, dtype=float)
x.insert(0, "intercept", 1.0)
print(np.linalg.matrix_rank(x), x.shape[1])
```

**两端实测**　批次为 1、1、2、2，条件为 A、A、B、B 时矩阵秩为 2，低于 3 列。无法拆开条件与批次效应，需补交叉样本或收窄结论。改为 A、B、A、B 后秩为 3，仍要判断重复数和不确定性。参见 [DESeq2 的混杂例子](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#model-matrix-not-full-rank)与 [NumPy 秩判定](https://numpy.org/doc/stable/reference/generated/numpy.linalg.matrix_rank.html)。

### 模型评测与排名

从实际评测脚本和结果表核对基线、留出单位、可见数据、候选池、指标方向与调参预算。区分历史运行和同条件复算。只调一方或同时改多项时，结论限于实际配置。归因于单项改动前固定其余条件。

核实实际参评样本和失败、跳过对分母的影响。保留逐种子结果，划分与种子相同时配对看差值。标清刻意选择的样例和单次试跑范围。差异落在波动内时暂不判优。排名给出对象、范围、分母与方向，分开全局筛选和分支内排序。候选池或评分改变时并列原值，不能用名次差判断退步。

方法基准按需用 `benchmark-paper-template`，耗时和资源转[性能比较](engineering.md#性能与复现)。

#### 固定候选池比较排名

同一折、种子和分支中，用同一份独立验证名单比较 Top K。两个打分表必须覆盖相同的唯一候选 ID，分数有限且越高越好。候选池变了先报告各自覆盖率，需同条件复算时先固定候选池。仅查单个对象的并列名次时，对负分用 [R rank](https://stat.ethz.ch/R-manual/R-devel/library/base/html/rank.html) 或 [pandas rank](https://pandas.pydata.org/docs/reference/api/pandas.Series.rank.html) 的 `min` 和 `max`，报告最前及最后可能名次。

```r
source("scripts/model_eval.R")
a <- c(A=9, B=8, C=8, D=8, E=3, F=2)
b <- c(F=1, E=3, D=2, C=7, B=8, A=9)
compare_topk(a, b, c("B", "C", "X"), k = 3)
```

```python
import pandas as pd
from scripts.model_eval import compare_topk

a = pd.Series([9, 8, 8, 8, 3, 2], index=list("ABCDEF"))
b = pd.Series([1, 3, 2, 7, 8, 9], index=list("FEDCBA"))
print(compare_topk(a, b, ["B", "C", "X"], k=3))
```

[召回率](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.recall_score.html)的分母取预先指定的 3 个阳性（`known`）。X 未入池，池内只覆盖 2 个（`covered`）。基线中 B、C、D 并列争 2 个位置，命中 1–2 个，召回率 1/3–2/3。新版命中 2 个，召回率 2/3，尚不能断言有提升。上下界只描述并列顺序的影响。比较多个种子时另外报告波动。

### 独立验证与结论边界

按研究和队列追溯来源。合看同一研究的多库记录、预印本与正式版。不同论文复用同一队列也不增加独立人群。标出用于选基因、建图、调权或选参的材料。例如用 STRING 建图后查到同一条边只算开发证据。

**怎样核对独立性**　从候选或结论追到最初的队列编号、供者、样本和测量平台，再查它何时进入模型。若一个外部队列已用于挑选评分方式，保留它作开发比较，另找未用队列评估。样本不同但来自同一人，只能检验该人的重复测量。交集无法确定时报告已核对范围。共享预训练语料的模型还要追溯外部测试资料是否可能被预训练见过。

对照目标结论，说明独立证据能支持关联、预测还是机制，指出仍需哪项对照。仅 RNA 支持时不能写多模态互证，蛋白未检出不能断言生物学缺失。跨物种注明来源与[同源映射](science.md#查基因与证据)，功能一致性另证。

## 稿件与图

[理清论证](#论文结构与论证) · [改文字](#论文润色与修订) · [作图与展示](#科研绘图与展示) · [核对 PDF](#投稿前核对-pdf) · [评审或复核意见](#模拟审稿与意见复核)

### 论文结构与论证

从摘要或结果段提取主要主张，逐条找到支撑它的方法、对照和图表。按读者需要的证据顺序排列结果，指出缺证处应收窄哪句话或补什么比较。示例跑通不能证明课题有效，群体趋势不能写成个体内变化。结构评估交回段落顺序与关键缺口，方法论文可用 `tech-paper-template`。

准备投稿时，先查目标刊和稿件类型，再按研究设计从 [EQUATOR](https://www.equator-network.org/reporting-guidelines/) 选指南。一篇文章含多个研究环节时只对照相关部分。

| 研究设计 | 优先核对 |
| --- | --- |
| [人群观察研究 STROBE](https://www.strobe-statement.org/checklists/) | 按队列、病例对照或横断面选表。从纳入到分析人数逐步解释排除、缺失和混杂调整 |
| [临床预测 TRIPOD+AI](https://www.tripod-statement.org/scope/) | 分清开发与评估人群。预测个体风险时并看区分度、校准及不确定性。基因候选排序另走[模型评测](#模型评测与排名) |
| [动物研究 ARRIVE](https://arriveguidelines.org/arrive-guidelines/study-design/1b/explanation) | 追溯独立分配处理的单位是动物、笼还是窝。同一只动物的多次测量单列 |
| [系统综述 PRISMA](https://www.prisma-statement.org/prisma-2020-flow-diagram) | 区分检索记录、全文报告与独立研究，复算去重、排除和纳入数，列全文排除原因 |

按 [ICMJE 稿件指南](https://www.icmje.org/recommendations/browse/manuscript-preparation/preparing-for-submission.html)从主结果反查摘要。每个关键数值对回分析单位、比较方向、效应量及其不确定性。标明预先指定与探索性分析，未报告的方法不推断为已经执行。

### 论文润色与修订

以用户认可的稿本和批注为准，只改指定段落，跳过明确保留的内容。语言修改按需用 `nature-polishing`。新增版本、数字或过滤条件先查原文、代码或日志。对照改前改后的方向、限定语和图号，未经证实的补充单独说明。按要求交回改文或修订稿。

**逐句复核**　方法段把过滤方向和阈值对回实际代码，结果段核对分母与配对方向，讨论段保留“提示”“相关”等限定。若无法确定删改会否改变结论，保留原句并指出缺哪张表。例如“老年组中比例更高”来自横断面组间比较，不可润色为“每个人随年龄增长而升高”。处理审稿回复时把答复、稿内改动位置、相应证据放在一起，未做的分析明确写成限制或计划。

### 科研绘图与展示

按目标取材。PPT 分类表用紧凑短标签。新图先从结果表确认单位、分母与比较方向。改图从已认可的可编辑源稿或脚本局部调整，按需用 `nature-figure`，保留未指定面板、标题与手动位置。

- 图注按面板写明每个点代表什么、各组有效 n、误差线含义和检验。按 [Nature 初投稿要求](https://www.nature.com/nature/for-authors/initial-submission)核对时，区分独立样本与技术重复。例如 6 位供者各测 2 次，供者水平的比较仍是 6 位供者。
- 柱间距兼顾柱宽和两侧留白。白底用不透明白色。清理 PDF 时保留可编辑信息，对照前后渲染。
- 配对热图对齐样本和行列顺序，同一量共用色标，差值标方向和单位。真实零值与持平都可能为零，任一侧缺测不算差值，超时须有日志。图例、图注和结果段沿用同一配对与有效分母。

检查实际导出的文件，重点看标题与面板间距、遮挡和未改区域。遇缺字警告，回读 PDF 核对上下标、负号和基因名，修正字体后交付。

#### 投稿前核对 PDF

确认稿件阶段、期刊和最终排版宽度。例如 [Nature 终稿](https://www.nature.com/nature/for-authors/final-submission)常用单栏 89 mm、双栏 183 mm，文字和线图尽量保留可编辑矢量。按实际目标替换下例宽度。只看原尺寸时省略 `--width-mm`。从技能根目录用装有 PyMuPDF 的解释器运行[只读检查](../scripts/figure_pdf.py)。

```powershell
py -3.12 -X utf8 scripts/figure_pdf.py figure.pdf --width-mm 89
```

脚本逐页按整页等比缩放，适合一页一图。若只排入局部面板或另裁边，先取得对应范围的成图。位置框按排版后页面左上角起算，单位为毫米。

- `text_pt` 是能提取文字的估算字号范围。按 `smallest_text_bbox_mm` 找到最小文字，先辨认是否上下标。没有文本时查看图中是否用了转曲或位图。字体资源的 `font_file_found` 只说明能否取出字体文件，Type 3 和未用资源另核，文字是否可编辑需在源文件确认。
- `images` 按每次放置列出像素和两轴有效 PPI。缩至一半宽度时，10 pt 变 5 pt，原 300 PPI 的位图变 600 PPI。按[位图的实际变换](https://pymupdf.readthedocs.io/en/latest/app3.html)定位，低清区域优先换原图或缩小放置尺寸。纯矢量无需套用位图要求。

**从源图调整版面**　一次聚类示例中，Python 导出的整页宽 369.72 mm，按 89 mm 插入后 10–12 pt 缩到约 2.41–2.89 pt。应在源图重排面板和图例，再以目标宽度导出。提高位图分辨率不会放大文字。以下假设已有 ggplot 对象 `p` 或 Matplotlib 对象 `fig`，高度按版面选择。用 [ggsave](https://ggplot2.tidyverse.org/reference/ggsave.html) 或 [Figure.savefig](https://matplotlib.org/stable/api/_as_gen/matplotlib.figure.Figure.savefig.html) 分别导出，固定尺寸时关闭自动裁边。

```r
ggplot2::ggsave("figure_r.pdf", plot = p, device = grDevices::cairo_pdf,
                width = 89, height = 74, units = "mm")
```

```python
import matplotlib.pyplot as plt

with plt.rc_context({"pdf.fonttype": 42, "savefig.bbox": None}):
    fig.set_size_inches(89 / 25.4, 74 / 25.4)
    fig.savefig("figure_py.pdf")
```

再读导出件并看实际排版，尤其是图例、上下标、裁切和面板间距。两份示例实测宽度分别为 88.9 和 89.0 mm，均能提取文字。

### 核对改图前后

要求保留外观、清理 PDF 或只改局部时，原件留存，对副本和原稿在同一台机器按[相同分辨率渲染](https://pymupdf.readthedocs.io/en/latest/recipes-images.html)，用 [Pillow 像素差](https://pillow.readthedocs.io/en/stable/reference/ImageChops.html) 定位。此模式需要 PyMuPDF 和 Pillow。

```powershell
py -3.12 -X utf8 scripts/figure_pdf.py original.pdf --compare revised.pdf --dpi 300
```

先看页数和可见页框，再看同序同尺寸页面的 `changed_pages`。`bbox_mm` 是白底含批注的差异总包围框，从页面左上角量起。页数变化先对齐页码，多处修改落在同一外框内时仍要看图。局部改字却整页变化，回查页面裁切、字体替换和导出设置。`same_render` 只说明这个渲染器在该 DPI 下的外观，不能证明文字、图层、透明度或 Illustrator 编辑数据保留。需要可编辑时另查源结构。

### 模拟审稿与意见复核

明确要模拟审稿时用 `nature-reviewer`。独立评审只接收稿件、评审标准和必要材料，形成意见后再汇总。每条关键意见标出原文或图号、证据及受影响的结论。

已有意见先回查对应原文、图表和原始结果，核对数字与比较条件。依 [COPE 评审指南](https://publicationethics.org/files/Peer%20review%20guidelines.pdf)把影响核心结论的问题与可选扩展分开。说明哪一处证据支持判断、哪句话受影响、补证或缩小结论能否解决。例如训练与验证共享供者时，先收回跨供者泛化表述，确需保留该主张再要求独立供者验证。未找到实质问题时直接说明。仅评估就交回判断，获准修订后从错误来源改起，同步受影响的图文。回复审稿人时按原编号注明实际改动和位置，保留有证据支持的分歧。
