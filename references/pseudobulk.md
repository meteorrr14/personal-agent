# 按供者汇总和检验

从技能根运行，R 与 Python 每步任选一端。本机常规 PyDESeq2 用 `%LOCALAPPDATA%` 下的 `PersonalAgent/omics/Scripts/python.exe`。LIANA+ 和 Milo 等用 `omics-extra`，按键传数据。[环境配置](environment.md)。

## pseudobulk 汇总

用审定细胞的全基因原始计数，选择一种路线汇总到新目录。两端同样输出 `counts.csv` 和 `samples.csv`。R 的 `min_cells` 与 Python 的 `--min-cells` 默认保留所有实测组。仅在设计明确时设最低细胞数，过滤后重新核对供者和配对是否完整，不把过滤掉的组记成零表达。大型图谱沿用项目分块流程。

### R 汇总

从基因 × 细胞的原始计数矩阵 `counts` 和细胞元数据 `meta` 运行[R 汇总函数](../scripts/omics_pseudobulk.R)。支持普通矩阵和 Matrix 数值型稀疏矩阵。按唯一细胞键将 `meta` 行对齐到计数列。独立供者默认按 `donor` 和 `cell_type` 求和，每组内 `condition` 须恒定。配对或重复供者直接看[分组示例](#配对比较)。已有 Seurat 对象也可按[官方例子](https://satijalab.org/seurat/articles/de_vignette)用 `AggregateExpression`，交接时另配样本表。

```r
source("scripts/omics_pseudobulk.R")
samples <- pseudobulk_counts(counts, meta, "pb")
boxplot(n_cells ~ condition, data = subset(samples, cell_type == "pDC"))
```

### Python 汇总

在技能根目录用 [AnnData 环境](environment.md#python-环境)运行[汇总脚本](../scripts/omics_pseudobulk.py)。配对时用 `--by donor cell_type condition`。只有确认 X 为原始计数时才用 `--use-x` 替换 `--layer counts`。

```sh
python scripts/omics_pseudobulk.py cells.h5ad --by donor cell_type --metadata condition --layer counts --outdir pb
```

在 Python 中先 `import pandas as pd`，用 `pd.read_csv("pb/samples.csv").query("cell_type == 'pDC'").boxplot(column="n_cells", by="condition")` 看细胞量。

**交接**　配对时把 `condition` 加入 R 的 `by` 或 Python 的 `--by`，纵向数据还要加入实际时间点。将基因 × 组的计数列与样本表 `pseudobulk_id` 逐一核对，检查 `n_cells`、总计数、离群与缺组。组 ID 只在本次输出中有效，跨运行按供者、类型、条件及其他分层列匹配。只要汇总就停在两张表。

## 配对比较

用 `pre` 作参照，按供者、细胞类型、条件汇总再查缺组。供者号和特征 ID 按文本读，保留 `01` 等前导零。

```r
source("scripts/omics_pseudobulk.R")
samples <- pseudobulk_counts(counts, meta, "paired", by = c("donor", "cell_type", "condition"))
with(subset(samples, cell_type == "pDC"), table(donor, condition))
```

检查实测组和完整供者清单。一个条件缺 pDC 时，区分整样本缺失、未检出、注释与过滤。该组表达不可填零。只在设计允许分析完整对时同步选取计数列和样本行，按 `pseudobulk_id` 对齐，注明排除、选择偏倚及剩余对数。残缺配对要全部纳入时另选模型。每组至少两位独立供者只是脚本下限。下例仅对已核对且每人两条件各一行的表运行。

```sh
python scripts/omics_de.py counts paired/counts.csv paired/samples.csv --cell-type pDC --reference pre --test post --paired --outdir de-paired
```

正效应为 post 更高。R 检验同样显式加 `--paired`，两端的独立设计都不能接重复供者。

### 缺组时核对原表

只有研究问题允许限定于完整对时，才可另存子集。不要默认删人。这里的计数是每位供者各条件下的**样本行数**，不是表达量。与原始供者名单比对，两个条件都未检出该类型的人不会出现在表内。

```python
from pathlib import Path
import pandas as pd

pb = Path("paired")
groups = pd.read_csv(pb / "samples.csv", dtype=str, keep_default_na=False)
s = groups[(groups.cell_type == "pDC") & groups.condition.isin(["pre", "post"])]
n = pd.crosstab(s.donor, s.condition).reindex(columns=["pre", "post"], fill_value=0)
print(n.loc[~n.eq(1).all(axis=1)])  # 先查缺组与重复，定下可分析的人群

# 仅当设计允许完整对、编号已核实且无重复时执行以下部分
assert n.le(1).all().all()
ids = n.index[n.eq(1).all(axis=1)]
assert len(ids) >= 2
s = s[s.donor.isin(ids)]
x = pd.read_csv(pb / "counts.csv", dtype=str, keep_default_na=False, index_col=0)
out = Path("complete")
out.mkdir()
x.loc[:, s.pseudobulk_id].to_csv(out / "counts.csv")
s.to_csv(out / "samples.csv", index=False)
```

在 `complete` 上检验时，把配对命令中的**两个**输入文件都切到这个新目录，输出另选空目录。只核对数据时停在交叉表。

## 表达差异检验

参照[分细胞类型比较](https://bioconductor.org/books/3.19/OSCA.multisample/multi-sample-comparisons.html)确认独立重复。两端都可读取任一路线的汇总表。下例限于两组独立供者、单一类型、无需其他协变量，按实际值替换 `pDC`、`young` 和 `old`。缺重复只做描述。同一批供者两次测量用[配对比较](#配对比较)。

### R 检验

用 [edgeR](differential.md#r-计数差异) 分析同一组 `counts.csv` 和 `samples.csv`。

```sh
Rscript scripts/omics_de.R counts pb/counts.csv pb/samples.csv --cell-type pDC --reference young --test old --outdir de-r
```

### Python 检验

用 [PyDESeq2](differential.md#python-计数差异) 分析同一组表。

```sh
python scripts/omics_de.py counts pb/counts.csv pb/samples.csv --cell-type pDC --reference young --test old --outdir de-py
```

**评估**　正效应表示 old 高于 young。结合[结果表和诊断图](differential.md#bulk-转录)回看各供者。每次只校正当前比较内的检验。两法的过滤、归一化和统计检验不同。大类变化可能来自亚型组成，必要时在相同阶段内重比。多物种分开分析后按[同源映射](databases.md#查基因与证据)对照方向。

若同时有细胞级和样本级的条件比较，参考 [Harvard Chan 差异分析课](https://hbctraining.github.io/Pseudobulk-for-scRNAseq-Quarto/lessons/09_DE_comparisons.html)。先对齐类型、对比方向和受检基因，单列未检验项。对仅细胞级显著的候选，画各供者的标准化表达并标出细胞数，检查是否集中在一个高回收样本。跨供者结论看能处理重复结构的模型，避免把同一批细胞的两种分析算作独立验证。
