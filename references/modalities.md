# 跨模态、ATAC 与受体

调用 `scripts` 中的函数前先按[课题目录运行](environment.md#从课题目录运行)选环境。

## 多模态与专题

### 同细胞 RNA 与蛋白

按捕获与条码唯一配对，核对两种模态的细胞顺序。分别质控、归一化和降维，保留单模态对照。少测一种模态不能补零后配对。只有同供者、不同细胞的独立蛋白组时，改按两边共有的样本或细胞群比较。

参考 [muon 加权最近邻教程](https://muon-tutorials.readthedocs.io/en/latest/cite-seq/2-CITE-seq-PBMC-5k-Weighted-Neighbours.html)。本例要求 `rna` 和 `prot` 为同一批细胞的 AnnData，样本编号在 `rna.obs["sample"]`，各模态使用自己的 `obsm["X_pca"]`。

```python
import scanpy as sc
import muon as mu
from mudata import MuData

assert rna.obs_names.is_unique and rna.obs_names.equals(prot.obs_names)
m = MuData({"rna": rna.copy(), "prot": prot.copy()})
m.obs["sample"] = rna.obs["sample"]
for a in m.mod.values():
    sc.pp.neighbors(a, use_rep="X_pca", random_state=0)
mu.pp.neighbors(m, key_added="wnn", random_state=0)
mu.tl.umap(m, neighbors_key="wnn", random_state=0)
mu.pl.umap(m, color=["sample", "rna:mod_weight", "prot:mod_weight"])
weights = m.obs[["rna:mod_weight", "prot:mod_weight"]]
```

**评估**　只画图时按细胞键传递样本、两种权重和联合坐标。要复用邻居图时另传带细胞键的加权边表，UMAP 坐标不足以还原邻居图。核对细胞顺序、每个细胞两项权重是否有限且合计接近 1。

模拟配对细胞上核过细胞键和各细胞权重和为 1，未验证优于单模态。

**判断哪一层有帮助**　固定细胞和邻居数，比较 RNA、ADT、WNN 三张图。整理好各自的邻居 ID 表后，用[同类邻居与跨批次邻居](cell-map.md#同类邻居与跨批次邻居)计算。已有独立标签时逐细胞计算同类邻居占比，按样本和类型汇总，配合权重分布查看。若差别集中在某批次或某群，先核对检测覆盖和抗体面板能否区分该群。用联合图产生的标签只能描述该图，权重也不能解释为蛋白含量。

### 同一样本的两种组学

先区分两类问题。描述不同组学是否共同变化，保留样本对应关系，用样本表 追溯个体、时间和实际测量。预测新个体的另一种读数时，用下面的双表偏最小二乘回归（PLS），以各训练折的均值为基线。同一人不同时间、不同组织能否配对由问题决定，不能只按人名或行号拼表。

输入 `x` 和 `y` 均为样本 × 特征，行名是唯一文本样本 ID。此例只接受有完整两种测量的预处理矩阵，缺整种模态或含缺测时，先查缺失与纳入偏倚，再选适用模型。传入[同一份供者分折表](statistics.md#统计与建模)和样本表 `d`。脚本按 ID 对齐两表，每折只在训练集去除恒定预测列、标准化和拟合。其他会从样本学习的预处理也应放进训练折。示例固定两个成分，调参需在内层完成。

[脚本](../scripts/omics_blocks.py)用 [PLSRegression](https://scikit-learn.org/stable/modules/generated/sklearn.cross_decomposition.PLSRegression.html)。

```python
import pandas as pd
from scripts.omics_blocks import block_predictions, block_errors
folds = pd.read_csv("folds.tsv", sep="\t", dtype=str, keep_default_na=False)
pred = block_predictions(x, y, d, folds, ncomp=2)
err = block_errors(pred)
ax = err.plot.scatter("baseline_rmse", "rmse")
ax.axline((0, 0), slope=1, linestyle="--", color="grey")
```

**评估**　按样本、折和目标对齐 `observed`、`predicted`、`baseline`。每个目标独立看留出误差，图中对角线下方表示优于基线。量纲不同的目标不混算平均误差。重复采样不均时另按供者汇总误差。查最差的折对应哪些供者、组织或批次。不要从预测能力推断调控关系。

[nutrimouse](https://www.bioconductor.org/packages/release/bioc/manuals/mixOmics/man/mixOmics.pdf) 的样本表按[供者分折](statistics.md#python-供者分折)留出个体。单次划分无法评价稳定性。

### 独立 scATAC

核对参考版本和峰定义。复算需同一峰集与细胞，已有[稀疏计数](exchange.md#传递稀疏矩阵)按轴名核对。

参考 [muon 染色质可及性教程](https://muon-tutorials.readthedocs.io/en/latest/single-cell-rna-atac/pbmc10k/2-Chromatin-Accessibility-Processing.html)。例中 `atac.X` 为细胞 × 峰计数，先记录每个细胞的峰内总计数，再用 TF-IDF 和 LSI 查看各分量是否受深度主导。

```python
import muon as mu
import pandas as pd
import numpy as np
a = atac.copy()
depth = np.asarray(a.X.sum(axis=1)).ravel()
mu.atac.pp.tfidf(a, log_tf=False, log_idf=False, log_tfidf=True, scale_factor=1e4)
mu.atac.tl.lsi(a, n_comps=20)
lsi = pd.DataFrame(a.obsm["X_lsi"], index=a.obs_names)
corr = lsi.corrwith(pd.Series(depth, index=a.obs_names), method="spearman")
print(corr.iloc[:5])
```

**评估**　按细胞键传递深度和 LSI 坐标，注明 TF-IDF 定义与选峰范围。Python 输出的索引 0 是第一个分量。LSI 轴的正负号可随分解翻转，判断深度关联强弱看相关系数的绝对值。对照批次和细胞群决定选用哪些分量，不默认删除第一维。

[Signac 方法 1](https://stuartlab.org/signac/reference/runtfidf) 对乘积取对数，muon 0.2.2 默认分别取对数。[atac_small](https://stuartlab.org/signac/reference/atac_small) 同一批细胞默认第三分量绝对秩相关仅 0.208。先对齐公式，再查深度与邻居。奇异值接近时分量还可能交换或旋转。

**其他输入按实际配对选择。**

| 输入 | 执行与诊断 | 解释边界 |
| --- | --- | --- |
| RNA 与 ATAC 部分配对 | 用 [MultiVI](https://docs.scvi-tools.org/en/stable/tutorials/notebooks/multimodal/MultiVI_tutorial.html) 分别标记仅 RNA、仅 ATAC 和配对样本。按测量模式和样本画联合表示，在配对部分留出实测值检验 | 不把补出的信号当作独立测量 |
| 已有 V(D)J 记录 | [核对链配对](#免疫受体的配对分母)，按样本与条码对齐转录组 | 分母注明可判定的细胞数，未测到链不能记作独立克隆 |

其他输入查[专题方法目录](omics-catalog.md#多模态与专题)，先核对测量类型与已有标签。

### 免疫受体的配对分母

先分开单链、单对、多链和未测细胞，再决定后续分析的分母。以下只核对已有的 TCR αβ 注释。保留原条码和样本 ID，样本间条码可能重复。全体转录组细胞作分母时，另从转录组清单左连接回去。

用 [omics-extra](environment.md#python-扩展环境)。按 [Scirpy](https://scirpy.scverse.org/en/stable/tutorials/tutorial_3k_tcr.html) 读同一批样本的 10x 注释表，`files` 是样本名到本地 CSV 路径的字典。核对纳入细胞、生产性、置信度与多链筛选条件。

```python
import pandas as pd
import scirpy as ir
parts = {}
for sid, path in files.items():
    a = ir.io.read_10x_vdj(path)
    ir.pp.index_chains(a)
    ir.tl.chain_qc(a)
    parts[sid] = a.obs["chain_pairing"]
calls = pd.concat(parts, names=["sample", "barcode"])
print(calls.value_counts(dropna=False))
paired = calls[calls == "single pair"]
```

示例已在八个样本核过单对细胞键。受体表内的单对比例不能外推到所有 T 细胞或当作克隆扩增率。
