# 科研绘图

新图默认只放数据、必要轴与单位、组名、色标、图例和面板字母。省去图内标题、副标题、角落说明和脚注。方法、阈值、解释和限制放图注或正文。需要定位的对象再直接标名。已有定稿按原稿改。

新做论文图先定[读者要判断什么](#多面板与证据顺序)。有原图只改局部，直接看[按原稿改图](#按原稿改图)。已有结果表直接[画通路或网络](#通路与网络绘图)或[重画诊断](#重画诊断图)，无需重跑分析。

## 多面板与证据顺序

用一句话说清谁和谁比、主要结果及适用范围。还不能下结论时写成问题。回原表核独立单位、分母、方向与反例，再决定用什么图。若差别只来自抽样或分组，先解决分析问题。

主面板优先放最能判定问题的证据，给它足够面积。其余面板要能补上具体一步，例如解释分母、排除混杂、给出独立验证，或揭示结论在哪些条件下失效。试着拿掉一个面板，若读者没有少得到任何判断，就可删去或移入补充材料。改变结论的阴性结果留在主图。

顺着正文论证排版。并列比较用同尺度、同顺序与共同图例。不同任务可不等宽。方法示意只画读者理解比较所必需的环节。避免把分析软件各页拼成仪表盘。读者先看到的是结论性数据，标题、色块、边框和显著性星号都不应抢走注意力。

例如“老年组某类细胞信号更强”先用供者级比例与类型内表达分清[组成和表达](single-cell.md#组成与表达)。若主张是类型内上调，主图给供者级效应及区间，比例作不同解释的对照。UMAP 只在需要说明群体位置或注释边界时出现。

例如“鱼油组的 DHA/AA 为什么更高”，先展示每只小鼠的比值，再拆开 DHA 与 AA 的效应及区间。[多面板例子](../examples/figure_nutrimouse.py)的 `estimates` 和 `draw` 可分别使用。先看[原始数据与复算](#公开数据实作)，再用[面板组件](../scripts/figure_panels.py)对齐图例、字母和绘图区。

## 配色与排版

同一条件跨图复用颜色，颜色只承担一个清楚的含义。少数组可用蓝 `#176699`、橙 `#BA4D18` 配圆点、三角，辅助信息用灰。连续非负量用明度单调的顺序色，正负差异用有意义的中点和对称色限。缺测单列图例。用形状、线型或直接标注补颜色信息，避免红绿单独编码。

版式从成品宽度倒推字体和信息量。按 [Nature 终稿](https://www.nature.com/nature/for-authors/final-submission)及[图件规范](https://research-figure-guide.nature.com/figures/preparing-figures-our-specifications/)，常用 89 或 183 mm，面板小写字母 8 pt 正体加粗，其他文字 5–7 pt。其他期刊看本刊。缩小后难读就减少内容或拆图。共用边界对齐绘图区，给长标签和图例预留真实宽度。

同量的横排小图先在同一网格里安排等宽绘图区。主图配上下两张证据图时让主图跨两行，对齐整组上下边。比例尺、色条与长刻度会挤动绘图区，按实际渲染后的轴框核对。面板字母的基线与标题分别调，`panel_label(dx=…, dy=…)` 相对左上轴框以 pt 偏移。等宽只用于同类比较，证据权重不同可以不等宽。

## 从比较选图

| 要判断什么 | 画法与容易误读处 |
| --- | --- |
| 个体差异、前后变化 | 小样本画每个独立单位。配对按 ID 连线，同值点可横向错开，单侧仍可展示但不参与配对效应。分布图说明中位数、箱线范围或密度带宽。柱长表达大小时从零起。 |
| 效应大小与可信范围 | 点和区间图注明估计量、参照、置信水平和方向。差值参考线为 0，未取对数的比值用对数轴、参考线为 1。区间交叠不能代替组间检验。 |
| 趋势与关联 | 真时间保留实际间隔，随访缺失处不伪造轨迹。区分原始点、拟合线、均值置信带和个体预测带。重复测量核供者，分组趋势与合并趋势分开。 |
| 分类与排序 | 看类别基率和关心的阈值。类别不平衡时补 PR 曲线和阳性率基线。模型比较用同一留出集和预算，逐折或逐种子配对，见[排名与分母](statistics.md#计算排名区间)。 |
| 过程与机制 | 流程图标清数据、训练与留出边界。区分实测关系、模型推断和假设，箭头按证据用。删掉只起装饰作用的节点。 |

### 机制示意与图形摘要

先写清受众、目标版面、必须传达的关系和不能暗示的因果。把对象、箭头、条件与文献或实测结果对应。按过程顺序或空间关系排，实测、推断与待验证用不同线型并解释。上游模板只借结构，检查符号、方向、物种、尺度和素材许可。错误语义换素材，不能仅改标签。

示意图优先用可编辑 SVG 分组，箭头与文字独立，统一描边和对齐。需要生成式插图时先核目标刊最新政策、用户指定方式及可披露的素材。原始显微图与定量面板只用真实来源。外部服务需符合本次授权，生成图像不得充作实验观测。[Nature 的图件与 AI 政策](https://www.nature.com/nature-portfolio/editorial-policies/ai)。

## 组学专项绘图

- [PCA](metabolomics.md#pca-与批次) 标解释率，用同一组坐标分别核条件、批次和 QC，载荷回查原峰。火山图横轴标比较方向，纵轴说明原始或校正 P。未检验项另报。显示下限不能冒充精确值。
- [标记点图](cell-labels.md#标记点图)用大小表现检出率，颜色表现组内均值。跨面板固定大小与色限，按基因缩放后不能跨基因比绝对强度。UMAP 对照复用相同嵌入、坐标范围和点序策略。
- 热图标行列，变换与聚类依据写在图注。行 z 分数展示相对模式，不能读作原始丰度。配对热图对齐两轴，同量同色标，差值图单独围绕零。缺一侧就没有差值，持平为零，超时需日志。
- [空间图与显微图](spatial.md)保留比例尺、朝向、同条件强度范围和原始视野。放大图在全景中标框，分割边界叠原图。代表图旁给独立样本汇总，挑选依据写入图注。
- 富集图的图注交代候选、[可入选背景](databases.md#候选列表与本地富集)、命中数和校正范围。只画前几项要说按什么排序。通路分值和调控方向分开解释。

### 通路与网络绘图

用[组学环境](environment.md#从课题目录运行)读[已保存的表](databases.md#候选列表与本地富集)。选择一种图即可。[绘图函数](../scripts/figure_pathways.py)返回 Matplotlib Figure，脚本可同时导出 PDF、SVG 和 PNG，给新文件名。

```powershell
$fig = "$skill/scripts/figure_pathways.py"
& $py -X utf8 $fig heatmap comparison/themes.tsv --limit 12 --out heatmap.pdf heatmap.png
& $py -X utf8 $fig chord lists/membership.tsv --out overlap.svg
& $py -X utf8 $fig network comparison/themes.tsv --edges comparison/edges.tsv --members 6 --out network.pdf
& $py -X utf8 $fig ppi physical/ppi.tsv --membership modules/membership.tsv --out proteins.pdf
& $py -X utf8 $fig ppi physical/ppi.tsv --membership modules/membership.tsv --module M3 --out M3.svg
```

- **哪些名单富集到相同条目**　热图取前 `--limit` 个代表条目，用其各组自己的 −log₁₀(BH 校正 P)。按同一色阶矩阵做行列欧氏距离平均连接。颜色与展示聚类默认截到 `--cap 10`，原值和 κ 分簇不变。单行或常量轴省略树。只做图时也可把已有的完整校正值矩阵传给 `heatmap(df)`。
- **同一批基因在哪些名单出现**　[pyCirclize](https://moshi4.github.io/pyCirclize/) 弦图的扇区长度为名单大小，带宽为共同基因数，多名单共有的同一段可以接多条带。颜色不代表方向。交集数看 `pairs.tsv`。
- **哪些通路成员相近**　网络读 `themes.tsv` 和同目录的 `edges.tsv`，默认画前 8 簇，每簇最多 6 项。每点一条通路，同色同簇，大点为代表，连线依据 κ，位置只为排版。
- **哪些蛋白形成稠密模块**　从 `ppi.tsv` 画物理边，可按 MCODE 成员表着色。孤立节点留在原表，灰点为未分配。小图直接标基因，大图选 `modules.tsv` 中实际存在的模块细看。两种网络的边不能互换。

### 重画诊断图

[诊断脚本](../scripts/figure_diagnostics.py)只读取原表。RNA 用已存主成分和差异表，蛋白箱线图另读同版 log₂ 强度矩阵。单名单 ORA 用[完整 JSON](databases.md#python-本地富集)重画，`--limit` 可超过原预览条数，只展示有命中的条目。

```powershell
$draw = "$skill/scripts/figure_diagnostics.py"
& $py -X utf8 $draw ora ora.json --limit 12 --out ora.svg
& $py -X utf8 $draw qc qc-py/groups.tsv --out qc.svg
& $py -X utf8 $draw composition proportions.tsv --out proportions.svg
& $py -X utf8 $draw spatial edges.tsv --out edges.svg
& $py -X utf8 $draw de de-rna-py --out rna.pdf
& $py -X utf8 $draw de de-protein-py --matrix log2.csv --out protein.pdf
```

## 论文实例

- [Mitchell 等，Nature 2022，图 2](https://www.nature.com/articles/s41586-022-04786-y/figures/2) 与[图 3](https://www.nature.com/articles/s41586-022-04786-y/figures/3)沿用同一套系统树、时间与克隆注释编码来比较不同年龄供者。借用跨图一致性，不能把不同供者写成同一人随访。
- [脂质组与代谢组统计示例，图 4](https://www.nature.com/articles/s41467-025-63751-1/figures/4)用分解示意、样本得分、解释率和载荷回答不同问题。教学需要完整原理，研究主图只留能影响结论的部分。
- [可复跑的代谢组图](metabolomics.md#公开峰表示例)把两批重测放在同一坐标系，旁边用 QC 变异展示分群图回答不了的问题。
- [Nature Skills 的样本观察](https://github.com/Yuan1z0825/nature-skills/blob/f8896bc3cd762aedb1cd5297174574ea9e36da18/skills/nature-figure/references/nature-2026-observations.md)与[多面板设计](https://github.com/Yuan1z0825/nature-skills/blob/f8896bc3cd762aedb1cd5297174574ea9e36da18/skills/nature-figure/references/multipanel-evidence-architecture.md)供构图参考。投稿按期刊要求，避免照套示例比例和字号。

## Python 绘图模板

在[基础环境](environment.md#从课题目录运行)使用[面板函数](../scripts/figure_panels.py)。下例 `groups` 按条件存以供者 ID 为索引的 Series，`effects` 按比较名索引，列为 `effect, low95, high95`。示例比较同批供者，按实际设计换标签。

```python
import matplotlib.pyplot as plt
from scripts import figure_panels as fp

with plt.rc_context(fp.paper_style()):
    fig, (a, b) = plt.subplots(1, 2, figsize=(183*fp.MM, 76*fp.MM),
                               gridspec_kw={"width_ratios": [1.35, 1]})
    fig.subplots_adjust(left=.09, right=.97, bottom=.2, top=.85, wspace=.46)
    fp.observations(a, groups, {"pre": fp.BLUE, "post": fp.ORANGE}, paired=True)
    a.set_ylabel("Log2 intensity")
    fp.intervals(b, effects)
    b.set_xlabel("Post − pre (log2 units, 95% CI)")
    fp.panel_label(a, "a")
    fp.panel_label(b, "b")
    print(fp.layout_issues(fig, rows=[(a, b)]))
    fig.savefig("paired.pdf")
    fig.savefig("paired.svg")
    plt.close(fig)
```

换面板时可直接调用 `fp.pca_scores(ax, scores, explained, meta.condition, styles)`（`styles` 为组名到颜色与点形的字典）、`fp.volcano(ax, result.effect, result.p_bh)` 或 `delta, images = fp.paired_heatmaps(axes, before, after)`。火山图返回省略项与截断数，三张热图的前两张共用 `images[0]` 色条，第三张用 `images[2]`，标明后减前。

### 叠加区间与分组原始点

多组区间使用规范化的同一指标名，索引唯一。按首组顺序排列，后续新增项追加。单组缺测位置留空，不填零，也不按各自排序后的行号叠图。两系列按颜色与形状区分，组名入图例。下面的 `a, b` 是带有上述三列的结果表。

```python
from matplotlib.lines import Line2D
from scripts import figure_panels as fp

def overlay(ax, a, b):
    fp.intervals(ax, a, color=fp.BLUE, offset=-.12)
    fp.intervals(ax, b, null=None, color=fp.ORANGE, marker="^", offset=.12)
    ax.set_xlabel("Difference (95% CI)")
    ax.legend(handles=[Line2D([], [], color=c, marker=m, label=k)
                       for k, c, m in [("A", fp.BLUE, "o"), ("B", fp.ORANGE, "^")]])
```

独立观测分两层时，`fp.grouped_observations(ax, table, "diet", "strain", "value", categories, styles)`，其中 `categories` 按顺序给类别到显示名，`styles` 给组别到三元组（显示名、色、点形）。短线是组均值，返回各格实际展示数。按行先统一独立单位，技术重复不能靠叠点消除。图例需调用 `ax.legend()`。完整排版见下方公开实例。

### 火山图与大表

把未经显著性筛选的全表传入 `fp.volcano(ax, result.effect, result.p_bh, max_logp=12, labels=names)`。两列按特征 ID 索引，`names` 仅指定需要标注的 ID 与显示名。[adjustText](https://adjusttext.readthedocs.io/en/latest/) 在点层画好后避让标注，先定尺寸和轴范围。上限 12 只作示例，超过上限与下溢为零的点画成三角，原始数值保留。报告 `truncated`（含 `zeros`）、`omitted`、`cap`，有标注时另核 `unlabeled`。标注从两侧留白向内避让，按成品复查引线、参考线与点。极密区域可只标少量预定对象并给局部放大，保留全量主图。

密集点优先将点层栅格化或另给全量密度，保留坐标轴和文字矢量。按输入总数、缺值、无法变换、可绘制数回对原表。不能默默抽样或把效果差的记录删掉。已是 log₂ 的负效应保留符号，未变换比值才取对数。演示数据只用于讲画法，正式图缺真实输入应指出缺哪张表。

### 分类曲线与边缘分布

用[个体留出预测](ai.md#个体级嵌套验证)绘制 ROC 与 PR。每位个体一次，`outcome` 是 0/1，`probability` 是正类概率。[PR 曲线](https://scikit-learn.org/stable/modules/generated/sklearn.metrics.precision_recall_curve.html)及以下合并留出预测只作描述，跨折比较要考虑概率尺度差异。阈值在训练端选定，分类不平衡时标出阳性率。逐折均值与合并曲线面积是两个统计量。Nutrimouse 示例各折 AUC 均为 1，随机留出小鼠时合并为 0.9975，[留出整种饮食](ai.md#留出整个中心或条件)时合并为 0.8225。不同折的预测有交叉，保留足够小数位。

```python
from sklearn.metrics import roc_curve, precision_recall_curve, average_precision_score, roc_auc_score

def classification_curves(ax, pr, oof):
    y, p = oof.outcome, oof.probability
    fpr, tpr, _ = roc_curve(y, p)
    precision, recall, _ = precision_recall_curve(y, p)
    ax.plot(fpr, tpr, label=f"AUC {roc_auc_score(y, p):.4f}")
    ax.plot([0, 1], [0, 1], "--", color="0.6")
    ax.set(xlabel="False positive rate", ylabel="True positive rate")
    pr.step(recall, precision, where="post", label=f"AP {average_precision_score(y,p):.4f}")
    pr.axhline(y.mean(), color="0.6", ls="--")
    pr.set(xlabel="Recall", ylabel="Precision")
    for panel in (ax, pr):
        panel.set(xlim=(-.02, 1.02), ylim=(-.02, 1.02))
        panel.legend(loc="lower right")
```

边缘分布用于解释散点范围或分组偏移。上下共用 x，左右共用 y，按组比较时固定分箱边界。点和直方图要用同一批完整观测。只为解释相关性时保留配对关系，单独的边缘直方图不能证明相关。

```python
def marginal(fig, data, x, y):
    pairs = data[[x, y]].dropna()
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 4], width_ratios=[4, 1],
                          hspace=.04, wspace=.04)
    ax = fig.add_subplot(gs[1, 0])
    top = fig.add_subplot(gs[0, 0], sharex=ax)
    right = fig.add_subplot(gs[1, 1], sharey=ax)
    ax.scatter(pairs[x], pairs[y], s=8, alpha=.6)
    ax.set(xlabel=x, ylabel=y)
    top.hist(pairs[x], bins="auto")
    right.hist(pairs[y], bins="auto", orientation="horizontal")
    top.tick_params(labelbottom=False)
    right.tick_params(labelleft=False)
    return ax, len(pairs)
```

### 公开数据实作

[原始示例包](https://github.com/mvlearn/mvlearn/tree/main/mvlearn/datasets/nutrimouse)取 `diet.csv`、`genotype.csv`、`lipid.csv` 放入同一目录。[示例脚本](../examples/figure_nutrimouse.py)按发行版行序读入，不能用于按行猜测项目配对。用新目录输出 PDF、SVG、PNG、图注与来源表。

```powershell
& $py -X utf8 "$skill/examples/figure_nutrimouse.py" ./nutrimouse ./figure-out
```

用[肝脂肪酸占比](https://rdrr.io/bioc/mixOmics/src/R/data-nutrimouse.r)逐鼠计算 DHA/AA。主图显示五种饮食的个体分布，右图只比较鱼油与参考油，拆开比值与两个组分。每组每种基因型 4 只。敲除组 AA 的 95% 区间跨零，变化方向仍不确定。要比较两种基因型对饮食的反应，直接检验交互。见[实测范围](../README.md#工具与验证)。

**图注** 交代个体、各组有效 n、比较方向、点和线的含义。本例每点代表一只小鼠或一个效应估计，横线分别为均值或未调整的双侧 95% Welch 置信区间。方向写在轴上，分析限制保留在图注。只重排时从同次保存的表重画，沿用原图注并核对面板字母。

```python
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from examples.figure_nutrimouse import draw
from scripts import figure_panels as fp

folder = Path("figure-out")
samples = pd.read_csv(folder / "samples.csv", index_col=0)
effects = pd.read_csv(folder / "effects.csv", index_col=[0, 1])
with plt.rc_context(fp.paper_style()):
    fig = draw(samples, effects)
    fig.savefig(folder / "nutrimouse-redraw.pdf")
    plt.close(fig)
```

## 按原稿改图

从认可的可编辑稿或生成脚本局部改。说“太松”先辨柱间、组间、面板或外边距。收紧柱间兼顾柱宽和两侧留白，保留标题、手调位置和无关面板。白底用不透明白。用[同尺寸渲染差异](pdf.md#核对改图前后)定位改动，另核源文件可编辑性。

- **脚本或矢量原稿。** 先定位面板、对象和变换。脚本只改决定目标间距的坐标、宽度或刻度，避免全局重新排版。SVG 在副本上改对应组，保留 viewBox、裁剪、文字、变换与字体。跨组移动先核局部坐标系。保留原字号和可编辑标签。
- **AI 或带 Illustrator 数据的 PDF。** 先分清可编辑源层和排版预览。编辑需能读回对应源层的工具。普通 PDF 重写、扁平化、打印为 PDF 都可能丢编辑数据。只拿到扁平 PDF 时可检查、作标注或交付视觉样稿，要求保留图层时找源文件，不能宣称已保留。
- **交付。** 保留可改源文件和导出件。用同尺寸渲染差异查改动边界，差框波及其他面板就回查字体替换、自动裁边和布局。检查对象能否单独选中、标签是不是文字。不具备源层工具时注明未验证项。

## 成图与图注

按成品尺寸打开实际导出件，先看能否一眼读出主要比较与限制，再看标签、图例、数据和误差线有无互相遮挡。若读者还得在多个相同大小的格子里寻找主要结果，先改取舍与层次。要求看图直接给预览。

`layout_issues` 在 Matplotlib 的 Agg 画布提示文字越界、碰撞及指定同行或同列轴框错位。只传需要对齐的组。倾斜文字可能误报，线条遮挡、科学含义和最终字体要看[导出的 PDF](pdf.md#投稿前核对-pdf)。复核上下标、负号、基因名和原始图像。

按[图注规范](https://www.nature.com/nature/for-authors/initial-submission)写清各面板比较、点线含义、各组有效 n、独立单位、误差、检验方向和多重校正。技术重复不增加样本数。证据有缺口时保留限定语。

### 检查 SVG 示意图

需要核对画布、旋转标签或缩放后的字号时，直接取 [Nature Skills 的 audit_svg_schematic.py](https://raw.githubusercontent.com/Yuan1z0825/nature-skills/6e09c67fd12bb7e9daa1b30acaa1ce8c4f57c3fc/skills/nature-figure/scripts/audit_svg_schematic.py)。按导出图的实际物理宽度设置 SVG，脚本放在工作目录时运行 `py -3.12 -B -X utf8 audit_svg_schematic.py figure.svg --json`。按投稿目标选 `--min-pt`、`--max-pt` 和 `--max-width-mm`。返回码 1 时读 `findings` 定位问题，返回码 2 时先查参数和输入。

用 89 mm 宽、旋转 −25° 的模拟标签试过，默认设置下 6 pt 通过，4 pt 提示 `text.small`。这只验证字号判断，排版遮挡要看实际导出件。
