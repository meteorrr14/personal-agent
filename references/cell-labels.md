# 标记与注释

## 注释与标记

用未整合表达先定谱系，再分亚型。复用标记表前核对簇成员、比较对象、表达层和可测基因。子聚类后按当前成员重判。分开记录作者标签、参考预测、身份、状态和待核原因。

两端均用同物种、同面板计数，按实际基因标识和簇名替换示例。需同供者同条件对照时先分条件。无法分辨未测与零的标记不纳入比较。

**R**　在技能根目录载入[标记脚本](../scripts/omics_markers.R)。用基因 × 细胞的原始计数（可为稀疏矩阵），按列名匹配 `meta` 的行名。先算所有簇，再选目标簇，保留同一供者的其余细胞作为背景。

```r
source("scripts/omics_markers.R")
markers <- marker_detection(counts, meta, "donor", "cluster",
                            positive = c("CD3D", "TRAC"), competing = c("CD79A", "MS4A1"))
subset(markers, cluster == "T")
```

**参考注释**　按 [SingleR 的单细胞参考流程](https://bioconductor.org/books/release/SingleRBook/sc-mode.html)，`test` 和 `ref` 是有 `logcounts` 的 SingleCellExperiment，`ref$annotated` 是参考类型。若参考为汇总样本，按[经典模式](https://bioconductor.org/books/release/SingleRBook/classic-mode.html)选择对应标记策略。

```r
pred <- SingleR::SingleR(test = test, ref = ref, labels = ref$annotated, de.method = "wilcox")
stopifnot(identical(rownames(pred), colnames(test)))
print(table(test$annotated, pred$pruned.labels, useNA = "ifany"))  # 测试集有原注释时
SingleR::plotScoreHeatmap(pred)
```

保留原预测、`pruned.labels` 和 `delta.next`。[自动拒判](https://bioconductor.org/books/release/SingleRBook/annotation-diagnostics.html)可能漏掉整群系统性误分。[教学子集](https://zenodo.org/records/15275834)中有未拒判却与原注释不同的细胞。复查正向、竞争标记与[参考覆盖](#注释方法评估)。

**Python**　在技能根目录用 [AnnData 环境](environment.md#python-环境)运行[标记脚本](../scripts/omics_markers.py)，按 `var_names` 精确匹配，输出到新文件。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cluster --layer counts --positive CD3D TRAC --competing CD79A MS4A1 --out markers.tsv
```

两端按 `unit`、`cluster`、`gene` 对表。`fraction_in/out` 比较同单位簇内外检出率，分母为 `measured_in/out`。无对照或缺测时相应比例为 NA。结合表达强度比较支持与竞争标记，冲突时区分混群、[同细胞共检出](#同细胞共检出)与环境背景。证据只支持上级类型时就停在该级。脚本不自动注释、检验或删细胞。

用[点图](#标记点图)看模式，逐样本核对是否由单个样本驱动。参考预测在 [Python 扩展环境](environment.md#python-扩展环境)运行，选覆盖目标组织和类型的本地 [CellTypist 模型](https://github.com/Teichlab/celltypist)。先核对基因名、物种和模型覆盖，另取质控后的全基因计数，按该工具要求归一化。使用可信本地模型时写成带正斜杠的路径，如 `./reference.pkl`，Windows 绝对路径可用 `Path(...).resolve().as_posix()`。在 [CellTypist 1.7.1](https://celltypist.readthedocs.io/en/latest/_modules/celltypist/models.html) 中，裸文件名会先查内建目录，空缓存实测触发批量下载。

```python
import celltypist
import scanpy as sc

q = adata.copy()
q.X = q.layers["counts"].copy()
sc.pp.normalize_total(q, target_sum=10000)
sc.pp.log1p(q)
pred = celltypist.annotate(q, model="./reference.pkl", mode="prob match")
print(pred.predicted_labels["predicted_labels"].value_counts())
```

[多标签模式](https://celltypist.readthedocs.io/en/latest/celltypist.annotate.html)可返回零个、一个或多个标签。结合 `pred.probability_matrix` 与标记证据复核冲突，不强制把缺乏参考的类型分到最近类。跨端传标签时保留每个细胞的原预测与待定状态。两套模型的分数和阈值分别解释。

**同一批次划分的对照**　有标注参考时也可按 [CellTypist 的训练接口](https://celltypist.readthedocs.io/en/latest/celltypist.train.html)用独立参考建模。参考 `ref` 与查询 `q` 均按上例处理，只用参考标签训练。下面的 `q.obs["annotated"]` 是留给核对的既有注释，没有既有标签时改看标记与分数分布。

```python
import celltypist
import pandas as pd
model = celltypist.train(ref, labels="annotated", n_jobs=1, max_iter=1000)
pred = celltypist.annotate(q, model=model, mode="prob match", p_thres=0.5)
labels = pred.predicted_labels["predicted_labels"].reindex(q.obs_names)
print(pd.crosstab(q.obs["annotated"], labels, dropna=False))
```

CellTypist 1.7.1 训练在 scikit-learn 1.10.0 下因 [multi_class 移除](https://scikit-learn.org/1.7/modules/generated/sklearn.linear_model.LogisticRegression.html)中断，扩展环境的 1.7.2 已跑通。单批次、两类细胞的原注释不能作为模型排名真值。

## 同细胞共检出

两个标记检出率各为 50%，阳性细胞可以完全相同或完全不同。在同一面板原始计数中选两个实测的不同基因，先按供者、簇划分，再数四种组合。

**R**　`counts` 和 `meta` 按同一细胞键对齐，`cluster` 是已定簇名。

```r
source("scripts/omics_markers.R")
joint <- marker_detection(counts, meta, "donor", "cluster", pair = c("CD3D", "CD79A"))
stopifnot(with(joint, all(neither + a_only + b_only + both == measured_both)))
```

**Python**　技能根目录下用 [AnnData 环境](environment.md#python-环境)运行 `--pair`。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cluster --layer counts --pair CD3D CD79A --out joint.tsv
```

逐单位、逐簇看 `neither`、`a_only`、`b_only` 和 `both`。`measured_both` 只计两基因均实测的细胞，分母为零时共检出率 `fraction_both` 为 NA。计数大于零代表检出，双阳性不足以判定身份或双细胞。

四项和应等于共同实测数。按单位看分布时，先 `import pandas as pd`，执行 `pd.read_csv("joint.tsv", sep="\t").plot.scatter(x="cluster", y="fraction_both")`。极端值回查分母，重叠的点回表查各样本。

## 标记点图

只改名称或配色可沿用原值。合并亚群须按细胞键对齐新分组，从成员细胞重算表达和检出率。例如两群各检出 9/10 和 0/90，合并为 9/100。

**R**　对 RNA 的 `data` 层为文库大小归一化后 `log1p` 的 Seurat 对象，执行 [Seurat 点图](https://satijalab.org/seurat/reference/dotplot)。

```r
Seurat::DotPlot(r, assay = "RNA", features = c("FCGR3A", "CLEC4C", "TCF4"),
                group.by = "cell_type", scale = FALSE)
```

**Python**　使用 [Scanpy DotPlot](https://scanpy.scverse.org/en/stable/api/generated/scanpy.pl.dotplot.html) 时，`b.X` 为未整合的文库大小归一化后 `log1p` 表达，`cell_type` 为已核对分组。点大小表示组内大于零的比例，颜色表示全组细胞的对数表达均值，包含零值。若需逐样本看，先按样本与类型组合生成分组列。

```python
import scanpy as sc
markers = ["FCGR3A", "CLEC4C", "TCF4"]
dots = sc.pl.dotplot(b, markers, groupby="cell_type", use_raw=False,
                     expression_cutoff=0, mean_only_expressed=False,
                     standard_scale=None, dot_min=0, dot_max=1, return_fig=True)
dots.savefig("markers.pdf")
```

[教学子集](https://zenodo.org/records/15275834)可用 `raw_counts` 复算。未测基因不补零。若按基因缩放，合并后重做，保留[可编辑源稿](writing.md#科研绘图与展示)。

**混用**　[Seurat](https://github.com/satijalab/seurat/blob/main/R/visualization.R) 关闭缩放后颜色取 `log1p(mean(x))`，上面的 Scanpy 用 `mean(log1p(x))`，其中 x 为线性归一化表达。只切换绘图语言时，传同一张表。两个[标记脚本](#注释与标记)都可从完整原始计数算 `mean_log1p_10k`，对应 [每细胞归一到 10,000](https://scanpy.scverse.org/en/stable/api/generated/scanpy.pp.normalize_total.html) 后再取对数的组内均值。先处理缺测计数和零文库，不要先截取标记基因。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cell_type --layer counts --positive CLEC4C TCF4 --competing FCGR3A --dot-values --out dots.tsv
```

```r
source("scripts/omics_markers.R")
# 读 Python 的结果，或直接在 R 中计算，二选一
dots <- read.delim("dots.tsv", colClasses = c(unit = "character", cluster = "character", gene = "character"))
# dots <- marker_detection(counts, meta, "donor", "cell_type", c("CLEC4C","TCF4"), "FCGR3A", dot_values = TRUE)
pdf("sample_markers.pdf", width = 8, height = 7)
marker_dotplot(dots)
dev.off()
```

叉号表示未测，空白表示检出率为零。两端按同一公式核过 60 个点，Seurat 原生色值另按其定义核对。

## 注释方法评估

评估[方法](omics-catalog.md#聚类与注释)对新供者的适用性时，在筛标记、选分辨率和定阈值前按供者留出，配对样本一起划分。全体选完方案再逐一留出只能评估敏感性。缺独立标签时报告覆盖率、冲突和一致性。

有独立标签时按细胞键合并成 `d`，在真值已知的细胞中逐供者核对预测与真实类型。用原始计数看覆盖，按行比例看误分去向，避免多数类掩盖稀有群。保留拒判和未预测项。

**R**　`lapply(split(d, d$donor), function(z) table(z$truth, z$prediction, useNA = "ifany"))`，按真实类型查看各预测列。

**Python**　按相同供者和真值范围统计。

```python
import pandas as pd
for donor, part in d.groupby("donor", observed=True):
    print(donor, pd.crosstab(part["truth"], part["prediction"].astype("string").fillna("未判")))
```
