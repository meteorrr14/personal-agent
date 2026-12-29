# 原始计数、双细胞与交接

## 条码判定与环境 RNA

**空液滴判定**　按实际捕获核对全条码的原始 UMI 矩阵。区分条码是否有细胞证据和已保留细胞内的背景贡献。已有判定先沿用并[复核分母](#复核已有决定)。排名曲线显示低计数背景和高计数保留区，不能单凭曲线逐条码决定去留。

### Python 条码判定

`raw` 为单次捕获、未过滤且仅含 RNA 的 AnnData。`raw.X` 为条码 × 基因原始计数。已筛对象的 `.raw` 是快照，不能据此还原缺失条码。

```python
import numpy as np
import matplotlib.pyplot as plt
totals = np.asarray(raw.X.sum(axis=1)).ravel()
ordered = np.sort(totals[totals > 0])[::-1]
plt.loglog(np.arange(1, len(ordered) + 1), ordered, ".")
plt.xlabel("Barcode rank")
plt.ylabel("RNA UMI")
plt.savefig("barcode_rank.pdf")
```

若要同时估计含细胞概率和环境 RNA，可在独立的 [CellBender 环境](https://cellbender.readthedocs.io/en/latest/usage/index.html)对单个未过滤 10x 文库运行。下例需 CUDA，未在本机验证。

```sh
cellbender remove-background --cuda --input raw_feature_bc_matrix.h5 --output output.h5
```

看 `output_report.html` 的警告、学习曲线与背景，核对 `output_filtered.h5` 选中的条码。后验概率不能当作 [emptyDrops](https://bioconductor.org/packages/release/bioc/html/DropletUtils.html) 的 FDR。校正层单独保存，按相同细胞比较前后总量损失、清零比例与已知表达的保留。疑似损伤真实细胞群时回查背景假设。

## 逐组质控与评估图

核对物种、基因 ID 和全基因原始计数的来源。标准化值、仅高变基因或低维表示需另找原计数或既有指标。没有捕获标识时可按样本代查分布，注明层级。按人鼠常见的 `MT-` 前缀识别线粒体基因，忽略大小写。未匹配或总计数为零时比例为 NA。基因覆盖不全不能套全基因阈值。

### Python 逐组质控

在[课题目录](environment.md#从课题目录运行)用[单细胞质控脚本](../scripts/omics_qc.py)读取可放入内存、同物种同面板的 H5AD。细胞名取 `obs_names`。确认 X 为原始计数时可将 `--layer counts` 换成 `--use-x`。基因符号默认取 `var_names`，另列时加 `--symbol gene_symbol`。

```powershell
& $py -X utf8 "$skill/scripts/omics_qc.py" cells.h5ad --unit capture --layer counts --outdir qc-py
```

[按需从 groups.tsv 画图](figures.md#重画诊断图)。圆点为中位数，线为 P10–P90，各指标从 0 到该列最大 P90，横线占位表示不可评。大图谱按完整捕获分批或复用已有指标。

**评估**　每次用新目录。`cells.tsv` 保存总计数、检出基因数和线粒体百分数，`groups.tsv` 列出各组数量、可评数和分位数。诊断图对照中位数和 P10–P90，各指标的横轴独立。若整组偏低，先核平台、分选与样本来源，再按[质控教程](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html)看组内分布与计数对检出基因数的散点图，按线粒体占比着色。

## 双细胞与异常标记

按实际捕获区分可能进入同一液滴的细胞，整合前先核已有标签与分数。以下输入为已完成条码判定的原始计数。

### Python 双细胞

用 [Scanpy Scrublet](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html) 和 scikit-image。示例用软件默认预期率。实际按捕获装载情况设定，差异大时分开运行。

```python
import scanpy as sc
q = adata.copy()
q.X = q.layers["counts"].copy()
sc.pp.scrublet(q, batch_key="capture", random_state=0)
sc.pl.scrublet_score_distribution(q)
print(q.obs.groupby("capture")["doublet_score"].describe())
```

在[分数分布图](https://scanpy.scverse.org/en/stable/api/generated/scanpy.pl.scrublet_score_distribution.html)比较实测细胞与算法生成的双细胞。两组各 180 个模拟细胞跑通过评分与绘图，未验证真实识别率。

**评估**　原始分数附方法名，不能共用分数阈值。分界不清时先标记，结合分群和[同细胞证据](cell-labels.md#同细胞共检出)再判。参考 [OSCA](https://bioconductor.org/books/release/OSCA.basic/quality-control.html) 分组看离群值，按项目审定规则区分排除、提示和证据不足。某一组织、条件或稀有类型损失集中时，回查原始分布与入组差异。

## 复核已有决定

复核上一步输出的 `qc-py/cells.tsv`，外部指标表换为实际路径，使用 UTF-8。必需列为 `unit`（捕获）、`cell_id`、`n_counts`、`n_genes`、`pct_mt`（百分数，0–100）。可选 `keep` 表示最终保留，`flag` 表示提示，`droplet_pass` 表示条码通过。布尔值用 TRUE/FALSE 或 1/0，缺测用 NA 或空白。只有指标时不生成去留决定。

### Python 复核

在[同一课题目录](environment.md#从课题目录运行)执行。

```powershell
& $py -X utf8 "$skill/scripts/omics_qc.py" qc-py/cells.tsv --metrics --unit unit --outdir audit-py
```

有对应列时在命令末尾增加 `--keep keep --flag flag --droplet-pass droplet_pass`，仅传实际存在的列。H5AD 也能从 obs 读取这些列。外部表用原列名，例如 `--unit capture --flag flagged`。

**评估**　保留率是 `kept / decided`，同时报告未判数。保留者中提示率的分母是已保留且评过标记的 `flag_assessed`。空液滴未检测时 `droplet_assessed = 0`，失败数留空。仅有保留后细胞不能还原损失，多个原因可以重叠，不能相加当成总损失。

## 质控交接

下一步要从计数重算时，传原对象或[稀疏计数和两轴 ID](exchange.md#传递稀疏矩阵)，质控指标另按细胞键对齐。

按任务传必要数据。复核去留只需指标表，接着做聚类仍需原始计数。用 `unit + cell_id` 两列一起匹配。导入工具改写过条码时，先查原始映射。下面给原细胞表 `meta` 回填质控指标，两张表须覆盖相同细胞，键都按字符串读取以保留前导零。

```python
import pandas as pd
qc = pd.read_csv("qc-py/cells.tsv", sep="\t", dtype={"unit": str, "cell_id": str},
                 keep_default_na=False, na_values=["", "NA"])
keys = ["unit", "cell_id"]
joined = meta.join(qc.set_index(keys), on=keys, validate="one_to_one")
assert len(joined) == len(qc) and joined["n_counts"].notna().all()
```

保留原细胞表中全局唯一的细胞标识、供者、条件和类型。多文库属于同一供者时，汇总仍按供者。混样文库按细胞级拆分结果找供者，无法拆分的只做池级分析。确认入组后再接[汇总](pseudobulk.md#pseudobulk-汇总)。

[公开子集](https://zenodo.org/records/15275834)核对范围见[工具与验证](../README.md#工具与验证)。样本编号本身不能证明供者独立。

[按输入查其他方法](omics-catalog.md#单细胞读入与质控) · [批次与整合](cell-map.md#批次与整合) · [实测范围](environment.md#python-环境)
