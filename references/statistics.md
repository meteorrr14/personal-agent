# 配对、分折与排名

## 配对差值与不确定性

只比较一个连续读数时，先按 ID 连线画两组原值，再看每个独立单位的差值。假设各对之间独立、差值适于均值推断。表 `d` 只有 `id`、`group`（A、B）、`value` 三列，完整配对且数值有限。缺对先查原因，不按位置强配。RNA 计数或大量蛋白改走[对应差异模型](differential.md#bulk-转录)。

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

## 批次与分组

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

## 计算排名区间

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

## 统计与建模

先界定要泛化到新个体、新队列还是后续时间。多个观测来自同一供者时按供者留出。跨队列验证先排重再留整队列，预测未来按时间分割。无法独立留出时只报告开发结果。比较条件效应前先看[批次与分组能否分开估计](#批次与分组)。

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
