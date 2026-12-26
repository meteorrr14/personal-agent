# 原始计数、双细胞与交接

## 条码判定与环境 RNA

按实际捕获核对全条码的原始 UMI 矩阵。区分条码是否有细胞证据和已保留细胞内的背景贡献。已有判定先沿用并[复核分母](#复核已有决定)。排名曲线显示低计数背景和高计数保留区，不能单凭曲线逐条码决定去留。

### R 条码判定

单次捕获的 `m` 为基因 × 条码。按 [DropletUtils](https://bioconductor.org/packages/release/bioc/vignettes/DropletUtils/inst/doc/DropletUtils.html) 查看排名曲线和检验范围。

```r
r <- DropletUtils::barcodeRanks(m)
i <- r$total > 0
plot(r$rank[i], r$total[i], log = "xy", pch = ".", xlab = "Barcode rank", ylab = "UMI")
set.seed(42)
e <- DropletUtils::emptyDrops(m)
table(has_fdr = !is.na(e$FDR), limited = e$Limited, useNA = "ifany")
```

`S4Vectors::metadata(e)$retain` 给出高计数保留界线。先区分高计数保留和依靠检验通过，再看未检验项。`Limited` 提示模拟精度受限，若影响判定就提高置换次数，不能把它当作细胞身份。计数档位太少时拐点可能无法估计，先查是否误拿了筛后矩阵或被分箱的读数，不能随意指定一个拐点。

**环境 RNA**　按 [SoupX 官方示例](https://cran.r-project.org/web/packages/SoupX/vignettes/pbmcTutorial.html) 对同次捕获准备全条码矩阵 `m`、入选细胞计数 `cells` 和按条码命名的粗分群 `cl`。先确保基因与列键一致。若群体过于均一、缺少可靠的阴性群或估计贴近搜索边界，回查标记及污染分布，暂缓采用。只有筛后矩阵时可参考 [DecontX](https://bioconductor.org/packages/release/bioc/vignettes/decontX/inst/doc/decontX.html)。

```r
stopifnot(identical(rownames(m), rownames(cells)), all(colnames(cells) %in% colnames(m)),
          !anyDuplicated(names(cl)), !anyNA(cl[colnames(cells)]))
sc <- SoupX::SoupChannel(m, cells)
sc <- SoupX::setClusters(sc, cl[colnames(cells)])
set.seed(42)
sc <- SoupX::autoEstCont(sc)
adjusted <- SoupX::adjustCounts(sc, roundToInt = TRUE)
stopifnot(identical(dimnames(adjusted), dimnames(cells)))
```

在原始和校正矩阵并排看非目标群的背景信号、目标群标记及总量。保存估计值、随机种子和原始层。污染比例按文库估计。

### Python 条码判定

`raw` 为单次捕获、未过滤且仅含 RNA 的 AnnData。X 为条码 × 基因原始计数。已筛对象的 `.raw` 是快照，不能据此还原缺失条码。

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

看 `output_report.html` 的警告、学习曲线与背景，核对 `output_filtered.h5` 选中的条码。后验概率与 emptyDrops 的 FDR 含义不同，保留各自分数和判定依据。校正层单独保存，按相同细胞比较前后总量损失、清零比例与已知表达的保留。疑似损伤真实细胞群时回查背景假设。

## 逐组质控与评估图

核对物种、基因 ID 和全基因原始计数的来源。标准化值、仅高变基因或低维表示需另找原计数或既有指标。没有捕获标识时可按样本代查分布，注明层级。两端都按人鼠常见的 `MT-` 前缀识别线粒体基因，忽略大小写。未匹配或总计数为零时比例为 NA。基因覆盖不全不能套全基因阈值。

### R 逐组质控

在技能根目录加载[质控函数](../scripts/omics_qc.R)。`counts` 为基因 × 细胞原始计数，行名为唯一基因标识，列名为细胞条码。`capture` 与列逐一对应。有 SingleCellExperiment 时可取 `counts <- SummarizedExperiment::assay(sce, "counts")` 和 `capture <- sce$capture`。

```r
source("scripts/omics_qc.R")
cells <- qc_metrics(counts, capture)
groups <- qc_report(cells, "qc-r")
```

若行名为 Ensembl ID，传 `symbols = gene_symbol`，顺序与行相同。内部用 [scuttle](https://bioconductor.org/packages/release/bioc/html/scuttle.html) 计算。诊断图为 `qc.pdf`。

### Python 逐组质控

用[质控脚本](../scripts/omics_qc.py)读取可放入内存、同物种同面板的 H5AD。细胞名取 `obs_names`。确认 X 为原始计数时可将 `--layer counts` 换成 `--use-x`。基因符号默认取 `var_names`，另列时加 `--symbol gene_symbol`。

```sh
python scripts/omics_qc.py cells.h5ad --unit capture --layer counts --outdir qc-py
```

诊断图为 `qc.svg`。大图谱按完整捕获分批或复用已有指标。

**共同评估**　每次用新目录。两端的 `cells.tsv` 保存总计数、检出基因数和线粒体百分数，`groups.tsv` 列出各组数量、可评数和分位数。诊断图对照中位数和 P10–P90，各指标的横轴独立。若整组偏低，先核平台、分选与样本来源，再按[质控教程](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html)看组内分布与计数对检出基因数的散点图，按线粒体占比着色。

## 双细胞与异常标记

按实际捕获区分可能进入同一液滴的细胞，整合前先核已有标签与分数。以下输入为已完成条码判定的原始计数。

### R 双细胞

`sce` 为 SingleCellExperiment，`colData` 的 `capture` 标明实际捕获。按 [scDblFinder 官方示例](https://plger.github.io/scDblFinder/articles/scDblFinder.html)分捕获检测。

```r
set.seed(42)
q <- scDblFinder::scDblFinder(sce, samples = "capture",
    BPPARAM = BiocParallel::SerialParam(RNGseed = 42))
table(q$capture, q$scDblFinder.class, useNA = "ifany")
boxplot(q$scDblFinder.score ~ q$capture, ylab = "Doublet score")
```

若 xgboost 3.2.1.1 报已移除的 `label` 等参数，请核对版本。[scDblFinder](https://bioconductor.org/packages/release/bioc/html/scDblFinder.html) 1.21.2 曾出现该警告，1.24.10 的本机模拟未再出现。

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

**共同评估**　原始分数附方法名，不能共用分数阈值。分界不清时先标记，结合分群和[同细胞证据](cell-labels.md#同细胞共检出)再判。参考 [OSCA](https://bioconductor.org/books/release/OSCA.basic/quality-control.html) 分组看离群值，按项目审定规则区分排除、提示和证据不足。某一组织、条件或稀有类型损失集中时，回查原始分布与入组差异。

## 复核已有决定

两端交接用 UTF-8 的 `cells.tsv`。必需列为 `unit`（捕获）、`cell_id`、`n_counts`、`n_genes`、`pct_mt`（百分数，0–100）。可选 `keep` 表示最终保留，`flag` 表示提示，`droplet_pass` 表示条码通过。布尔值用 TRUE/FALSE 或 1/0，缺测用 NA 或空白。只有指标时不生成去留决定。

### R 复核

```r
source("scripts/omics_qc.R")
cells <- read_qc("qc-py/cells.tsv")
groups <- qc_report(cells, "audit-r")
```

### Python 复核

```sh
python scripts/omics_qc.py qc-r/cells.tsv --metrics --unit unit --outdir audit-py
```

有对应列时在命令末尾增加 `--keep keep --flag flag --droplet-pass droplet_pass`，仅传实际存在的列。H5AD 也能从 obs 读取这些列。外部表用原列名，例如 `--unit capture --flag flagged`。R 导入外部表时先改成上面的列名。

**共同评估**　保留率是 `kept / decided`，同时报告未判数。保留者中提示率的分母是已保留且评过标记的 `flag_assessed`。空液滴未检测时 `droplet_assessed = 0`，失败数留空。仅有保留后细胞不能还原损失，多个原因可以重叠，不能相加当成总损失。

## 质控交接

下一步要从计数重算时，传原对象或[稀疏计数和两轴 ID](exchange.md#跨语言传稀疏矩阵)，质控指标另按细胞键对齐。

按任务传必要数据。换语言复核只传指标表，接着做聚类仍需原始计数。用 `unit + cell_id` 两列一起匹配。导入工具改写过条码时，先查原始映射。下面给原细胞表 `meta` 回填质控指标，两张表须覆盖相同细胞，键都按字符串读取以保留前导零。

```python
import pandas as pd
qc = pd.read_csv("qc-r/cells.tsv", sep="\t", dtype={"unit": str, "cell_id": str},
                 keep_default_na=False, na_values=["", "NA"])
keys = ["unit", "cell_id"]
joined = meta.join(qc.set_index(keys), on=keys, validate="one_to_one")
assert len(joined) == len(qc) and joined["n_counts"].notna().all()
```

保留原细胞表中全局唯一的细胞标识、供者、条件和类型。多文库属于同一供者时，汇总仍按供者。混样文库按细胞级拆分结果找供者，无法拆分的只做池级分析。确认入组后再接[汇总](pseudobulk.md#pseudobulk-汇总)。

传完整对象参考 [Theis Lab 互操作课](https://www.sc-best-practices.org/introduction/interoperability/)。用 `sce <- zellkonverter::readH5AD("cells.h5ad")` 后查 `SummarizedExperiment::assayNames(sce)`。将 AnnData 的 `obs`、`var` 对到 SCE 的 `colData`、`rowData`，按原始层名取 assay。计数由细胞 × 基因转为基因 × 细胞，按唯一键重排后比对逐细胞总量和同一样本同一类型的逐基因和。若不符，先查层名、转置与基因筛选，再继续建模。

[公开子集](https://zenodo.org/records/15275834)核对范围见[工具与验证](../README.md#工具与验证)。样本编号本身不能证明供者独立。

[按输入查其他方法](omics-catalog.md#单细胞读入与质控) · [批次与整合](cell-map.md#批次与整合) · [实测范围](environment.md#python-环境)
