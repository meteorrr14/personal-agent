# 轨迹、活性与通讯

调用 `scripts` 中的函数前先按[课题目录运行](environment.md#从课题目录运行)选环境。

## 轨迹与谱系

先在可比的群和样本里检查状态是否连续、各供者覆盖哪些阶段。只有离散群、断点仅靠一个批次连接或缺少起点依据时，先报告连通性。用已知早期阶段、采样时间或独立标记选候选根 `root_id`，记录依据和建图条件。沿用原始细胞键，子集或重排行后重新定位，不能沿用旧行号。

### Python 拟时序

从已有近邻图的 `adata` 开始。参考 [Scanpy 小鼠造血教程](https://scanpy.scverse.org/en/stable/tutorials/trajectories/paga-paul15.html)，用分类列 `state` 做 PAGA 看连接。[Python 函数](../scripts/omics_trajectory.py)只在根所在的连通分量计算扩散映射和 [DPT](https://scanpy.scverse.org/en/stable/api/generated/scanpy.tl.dpt.html)，两步使用相同维数。若使用自定义图，两步传同一 `neighbors_key`。绘图需要已有 UMAP。

```python
import scanpy as sc
from scripts.omics_trajectory import dpt_cells

sc.tl.paga(adata, groups="state")
sc.pl.paga(adata, color="state")
order_py = dpt_cells(adata, root_id, n_dcs=10)
adata.obs["time_py"] = order_py.set_index("cell_id")["pseudotime"]
sc.pl.umap(adata, color=["state", "time_py"])
order_py.to_csv("dpt.csv", index=False)
```

### 分支内排序比较

保留 `cell_id`、`method`、`root_id`、`partition` 和 `pseudotime`。分区编号仅在各自方法内有效。没有根的分区保留缺失，不能填成末端。用已核实的同一分支细胞键 `branch_ids` 选定范围，按键带回供者和阶段。跨方法或换根时只比较共同有有限值的细胞，原始时间值不可直接拼接。

按[平均秩计算 Spearman 相关](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/cor.html)，将秩除以共同可排序的细胞数。换根时直接比较两次的结果，或按细胞键读已有的排序表。

例如要判断起点选择的影响，以另一有依据的起点计算同一分支 DPT，另存为 `second_order.csv`。

```python
import pandas as pd
from scripts.omics_trajectory import compare_orders

second_order = pd.read_csv("second_order.csv", dtype={"cell_id": str, "root_id": str},
                      keep_default_na=False, na_values={"pseudotime": ["NA", ""]})
check, rho = compare_orders(order_py, second_order, branch_ids)
print(pd.crosstab(check.left_status, check.right_status), rho)
print(check[["left_rank", "right_rank"]].groupby(adata.obs["state"], observed=True).median())
```

先查未入表（`absent`）和无有限值（`nonfinite`）是否集中在某群，再读 Spearman 相关与群内秩分布。某群位置分歧时按阶段画小提琴图，换另一合理的根或移去主导队列重建图。方向不稳只报告连接。参考 [Theis Lab 骨髓例](https://www.sc-best-practices.org/trajectories/pseudotemporal/)比较本次 DPT 与预计算的 Palantir 时，注明建图和起点可能不同。排序一致也不能据此认定亲缘关系。

**公开数据实测**　从 [Paul 等的小鼠数据](https://pubmed.ncbi.nlm.nih.gov/26627738/)（`sc.datasets.paul15()`）按原注释选 7MEP 与 1–6Ery，共 1,262 个细胞。全体预置根位置 840 原为 W37022，取子集后同一位置成了 W38144。演示改用 7MEP 中的 W31105。每细胞归一到 10,000 后取 log1p，以 20 个主成分、15 个邻居建图。

倒序传表后 1,262 个细胞均可排序。1Ery 的 DPT 相对秩中位数为 0.907。换 7MEP 中的 W31121 为根，与原排序的 ρ 为 0.99898。结果仅用于核对交接和起点敏感性。

**其他证据。** 有对齐的剪接与未剪接计数才考虑 [scVelo](https://scvelo.readthedocs.io/en/stable/VelocityBasics.html)，先看各群剪接比例，再结合相图检查流线方向。已有转移矩阵和终末状态可参考 [CellRank](https://cellrank.readthedocs.io/en/stable/notebooks/tutorials/estimators/700_fate_probabilities.html) 比较命运概率，注明所依赖的方向模型。要回答克隆亲缘问题，先找独立的[谱系记录](omics-catalog.md#轨迹与谱系)。

## 调控与通讯

复核 pySCENIC 时，按唯一细胞键对齐 AUCell 活性与声明的细胞集合，注明缺失步骤。新推断先核对物种、基因组版本、转录因子与基序库。抽样试跑只说明流程可执行，不能代替全量推断。

### 基因集活性

核对物种、基因 ID 和集合覆盖。按单个细胞的表达排名看集合成员是否集中靠前。记录排名范围、并列值处理及实际参与的基因。

用 [decoupler AUCell](https://decoupler.scverse.org/en/stable/api/generated/decoupler.mt.aucell.html) 计算活性。输入 `adata.X` 为文库大小归一化、log1p 后的全基因表达，`net` 每行包含集合名 `source` 和成员基因 `target`。先按每个细胞检出基因数的分布确定排名截断 `k`，再看一个集合的得分分布。

```python
import decoupler as dc
q = adata.copy()
dc.mt.aucell(q, net[["source", "target"]], raw=False, n_up=k, tmin=5)
scores = q.obsm["score_aucell"]
scores.iloc[:, 0].hist(bins=30)
```

**评估**　统一输出细胞键、集合名、得分和方法。确认得分表为细胞 × 集合。按供者与细胞类型复核，不跨实现套用阈值。没有清晰分界时保留连续分数。未达到最小覆盖数的集合不补零，富集不能证明直接调控。跨方法比较时先统一排名截断 `k` 和入选集合。恒定得分不算秩相关。

### 有方向的转录因子活性

若关心上调与下调靶点是否共同支持同一方向，用[单变量线性模型 ULM](https://decoupler.scverse.org/en/stable/api/generated/decoupler.mt.ulm.html)。只有无方向的成员列表时用[集合活性](#基因集活性)。已在看单个基因的表达时直接用原结果。

`x` 每行一个样本或有符号对比，每列一个唯一基因，保留完整可测背景。不能只传显著基因。核对物种和 ID，`net` 包含 `source`、`target`、`weight`，正负号代表资源给出的调控方向。参考 [CollecTRI](https://decoupler.scverse.org/en/stable/api/generated/decoupler.op.collectri.html)，记下版本、复合体处理和适用范围。同一条边有冲突先查来源。确实测了的非靶基因在模型中权重为零，没测的靶点只计入资源总数。

[活性脚本](../scripts/omics_signals.py)调用 decoupler，保留输入的背景列。

```python
from scripts.omics_signals import signed_activity
scores, coverage = signed_activity(x, net, min_targets=5)
print(coverage, scores.head())
```

先看各因子的 `measured / targets`，低于最小靶点数的因子只留覆盖，不能记成零活性。沿样本或对比画得分散点图，保留方向，检查是否只靠个别大权重靶点。基因间相关、共用靶点和细胞组成都会影响得分。这个 t 值描述网络一致性，不能替代供者层检验或直接结合证据。

用 [decoupler 教学例](https://decoupler.scverse.org/en/stable/api/generated/decoupler.ds.toy.html) 的 `dc.ds.toy(seed=42)` 做示例，方向反转时得分应变号。例中的最小靶数 3 只适用于小样本演示。

### 细胞间表达关联

对每个样本分开推断。先查样本、群大小、物种、基因命名和配体受体资源，再用全基因的归一化 log1p 表达。不要把不同样本的两个群凑成一条通讯。固定资源和方法，检查复合体各亚基。以下用 20 个细胞、10% 表达比例、100 次置换做小规模演示，实际按群大小和分析目标选定。

循环前建 `tables = {}`，每轮令 `one` 为当前样本、`sid` 为样本 ID。用[扩展环境](environment.md#python-扩展环境) `omics-extra`，与常规差异分析的 `omics` 分开。[LIANA+](https://liana.scverse.org/en/stable/tutorials/notebooks/basic_usage.html) 的 `one.X` 已做归一化和 log1p，`one.obs["cell_type"]` 是细胞类型。小批试跑先看内存，评分可能把稀疏矩阵转为稠密。

```python
import liana as li
tables[sid] = li.mt.rank_aggregate(
    one, groupby="cell_type", resource_name="consensus", use_raw=False,
    min_cells=20, expr_prop=0.1, n_perms=100, seed=42, inplace=False)
```

**按样本核对**　`tables` 按样本 ID `sid` 收录已完成的结果。保留全部样本的细胞表 `cells`，列为 `sample` 和 `cell_type`。选定一条有方向的组合，按原表核实完整复合体名，使用对应打分列。

```python
from scripts.omics_signals import interaction_support
z = interaction_support(cells, tables, sender, receiver, ligand, receptor,
                        score="magnitude_rank", min_cells=20)
print(z.status.value_counts())
```

`too_few_cells` 先查缺群与组成，`no_result` 查未跑或失败的样本，`not_returned` 查资源和表达筛选，`unscored` 查分数缺失。仅把 `returned` 画到[样本点图](https://liana.scverse.org/en/stable/generated/liana.pl.dotplot_by_sample.html)，同时列出各组实际覆盖的供者。聚合排名越小越靠前，方法和候选范围不同就分开看。表达关联不能证明分泌、接触或因果。

LIANA+ 已在[教学子集](https://zenodo.org/records/15275834)试跑。比较时固定资源、版本和打分定义。批次不一定是独立供者。
