# 按供者汇总和检验

在[课题目录](environment.md#从课题目录运行)设置 `$skill` 和 `$py`。汇总与 PyDESeq2 用基础环境。

## pseudobulk 汇总

用审定细胞的全基因原始计数，汇总到新目录，输出 `counts.csv` 和 `samples.csv`。默认保留所有实测组。仅在设计明确时用 `--min-cells` 设最低细胞数，过滤后重新核对供者和配对是否完整，不把过滤掉的组记成零表达。大型图谱沿用项目分块流程。

### Python 汇总

用[汇总脚本](../scripts/omics_pseudobulk.py)。配对时用 `--by donor cell_type condition`。只有确认 X 为原始计数时才用 `--use-x` 替换 `--layer counts`。

```powershell
& $py -X utf8 "$skill/scripts/omics_pseudobulk.py" cells.h5ad --by donor cell_type --metadata condition --layer counts --outdir pb
```

在 Python 中先 `import pandas as pd`，用 `pd.read_csv("pb/samples.csv").query("cell_type == 'pDC'").boxplot(column="n_cells", by="condition")` 看细胞量。

**交接**　配对时把 `condition` 加入 `--by`，纵向数据还要加入实际时间点。将基因 × 组的计数列与样本表 `pseudobulk_id` 逐一核对，检查 `n_cells`、总计数、离群与缺组。组 ID 只在本次输出中有效，跨运行按供者、类型、条件及其他分层列匹配。只要汇总就停在两张表。

### 课题列名不同

`--by` 和 `--metadata` 用实际列名，汇总表保留原名。接差异检验时显式对应供者、细胞类型和条件。例如已核对 `patient`、`cellclass`、`treatment` 分别对应这三项，配对汇总用 `--by patient cellclass treatment`，核对表时按这三列取值。检验命令加 `--donor-col patient --cell-type-col cellclass --condition-col treatment`，`--cell-type pDC` 仍是要分析的取值。检验输出样本表使用 `donor`、`cell_type`、`condition`，不改源表。簇号不能直接当成已审定的类型。

## 配对比较

用 `pre` 作参照，按供者、细胞类型、条件汇总再查缺组。供者号和特征 ID 按文本读，保留 `01` 等前导零。

```powershell
& $py -X utf8 "$skill/scripts/omics_pseudobulk.py" cells.h5ad --by donor cell_type condition --layer counts --outdir paired
```

### 缺组时核对原表

按供者统计各条件的样本行数，与原始名单比对。两次均未检出该类型的人不会出现在交叉表里。已核对且人群已定可直接[做配对检验](#人群确定后检验)。

```python
from pathlib import Path
import pandas as pd

pb = Path("paired")
groups = pd.read_csv(pb / "samples.csv", dtype=str, keep_default_na=False)
# 原名和标准名同时存在时先核实差异。仅名称不同时，按实际对应关系改名，例如
# groups = groups.rename(columns={"patient": "donor", "cellclass": "cell_type", "treatment": "condition"})
assert groups.columns.is_unique, "核对列名映射，避免同名列"
s = groups[(groups.cell_type == "pDC") & groups.condition.isin(["pre", "post"])]
n = pd.crosstab(s.donor, s.condition).reindex(columns=["pre", "post"], fill_value=0)
print(n.loc[~n.eq(1).all(axis=1)])
```

**只问第一步或尚未确定纳入谁，答到这里。** 命令仅给汇总与核对。后续用一句话说明继续条件，不附筛选或检验命令。缺 pDC 时先排查整样本缺失、未检出、注释与过滤，不填零。要保留残缺配对需另选模型。

### 仅在确认排除缺组后另存完整对

若研究设计允许只看完整对，且供者编号已核实，按 `pseudobulk_id` 同步筛计数列与样本行。注明排除、偏倚和剩余对数。沿用上面变量。

```python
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

### 人群确定后检验

仅对已核对且每人两条件各一行的表运行。两位供者只是脚本下限。完整对另存到 `complete` 时，两个输入都切到该目录。已改为标准列名的子集无需再传列名参数。

```powershell
& $py -X utf8 "$skill/scripts/omics_de.py" counts paired/counts.csv paired/samples.csv --cell-type pDC --reference pre --test post --paired --outdir de-paired
```

正效应为 post 更高。独立设计不能接重复供者。

## 表达差异检验

参照[分细胞类型比较](https://bioconductor.org/books/3.19/OSCA.multisample/multi-sample-comparisons.html)确认独立重复。已有符合格式的两张表就跳过汇总。下例限于两组独立供者、单一类型、无需其他协变量，按实际值替换 `pDC`、`young` 和 `old`。缺重复只做描述。同一批供者两次测量用[配对比较](#配对比较)。

### Python 检验

用 [PyDESeq2](differential.md#python-计数差异) 分析同一组表。

```powershell
& $py -X utf8 "$skill/scripts/omics_de.py" counts pb/counts.csv pb/samples.csv --cell-type pDC --reference young --test old --outdir de-py
```

**评估**　正效应表示 old 高于 young。结合[结果表和诊断图](differential.md#bulk-转录)回看各供者。每次只校正当前比较内的检验。大类变化可能来自亚型组成，必要时在相同阶段内重比。多物种分开分析后按[同源映射](databases.md#查基因与证据)对照方向。

若同时有细胞级和样本级的条件比较，参考 [Harvard Chan 差异分析课](https://hbctraining.github.io/Pseudobulk-for-scRNAseq-Quarto/lessons/09_DE_comparisons.html)。先对齐类型、对比方向和受检基因，单列未检验项。对仅细胞级显著的候选，画各供者的标准化表达并标出细胞数，检查是否集中在一个高回收样本。跨供者结论看能处理重复结构的模型，避免把同一批细胞的两种分析算作独立验证。
