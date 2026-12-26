# 组学专题分析

[轨迹与谱系](#轨迹与谱系) · [调控与通讯](#调控与通讯) · [多模态](#多模态与专题) · [bulk 转录](#bulk-转录) · [蛋白丰度](#蛋白丰度) · [统计与建模](#统计与建模)

按问题选一节。示例使用已读入的对象，打开官方教程可查数据准备和完整调用。除标明试跑的段落外，只核过来源。保留实际输入版本、样本分组、分析参数与结果表，图从同一份结果生成。

## 轨迹与谱系

已有连续状态且各阶段有可比样本，先检查状态间是否连通。仅有离散群或单个队列支撑的断点时，报告分群和证据缺口。起点须有独立依据，不能从希望得到的趋势倒推。

**状态与顺序。** 参考 [Scanpy 小鼠造血教程](https://scanpy.readthedocs.io/en/stable/tutorials/trajectories/paga-paul15.html)。在已有邻居图的 AnnData 对象 `adata` 上，用分类列 `state` 看 PAGA 连通性。只有确定起点且当前子图连通时，才用已核实的唯一细胞键 `root_id` 跑 DPT。图示要求已有 UMAP 和供者列 `donor`。

```python
import scanpy as sc
sc.tl.paga(adata, groups="state")
sc.pl.paga(adata, color="state")
# 以下只在方向有依据时执行
adata.uns["iroot"] = adata.obs_names.get_loc(root_id)
sc.tl.diffmap(adata)
sc.tl.dpt(adata)
sc.pl.umap(adata, color=["state", "donor", "dpt_pseudotime"])
```

按供者看阶段覆盖，变更合理起点或移去主导队列后复核顺序。方向不稳只报连通性。拟时序是相对顺序，不能据此认定祖先和后代。

本机用 Scanpy 1.12.6 和 igraph 1.0.0 试跑了 180 个模拟细胞、三个连续状态。PAGA 和 DPT 均可出图，所有拟时序值有限，起点为 0。绘图使用预置二维坐标，未验证 UMAP 拟合或真实谱系方向。

**其他证据。** 有对齐的剪接与未剪接计数才考虑 [scVelo](https://scvelo.readthedocs.io/en/stable/VelocityBasics.html)，先看各群剪接比例，再结合相图检查流线方向。已有转移矩阵和终末状态可参考 [CellRank](https://cellrank.readthedocs.io/en/stable/notebooks/tutorials/estimators/700_fate_probabilities.html) 比较命运概率，注明所依赖的方向模型。要回答克隆亲缘问题，先找独立的[谱系记录](omics-catalog.md#轨迹与谱系)。

## 调控与通讯

**已有基因集的相对活性。** 用 [decoupler AUCell](https://decoupler.scverse.org/en/stable/api/generated/decoupler.mt.aucell.html) 看基因集成员在每个细胞的表达排名中是否集中靠前。输入 `adata.X` 为文库大小归一化、log1p 后的全基因表达，`net` 每行包含集合名 `source` 和成员基因 `target`。核对物种、标识和每个集合实际覆盖的基因数。先看一个集合的分布。

```python
import decoupler as dc
q = adata.copy()
dc.mt.aucell(q, net, raw=False)
scores = q.obsm["score_aucell"]
scores.iloc[:, 0].hist(bins=30)
```

按供者与细胞类型复核。没有清晰分界时保留连续分数。未达到最小覆盖数的集合不补零，富集不能证明直接调控。复现已有 [R AUCell](https://bioconductor.org/packages/release/bioc/vignettes/AUCell/inst/doc/AUCell.html) 时沿用原排名规则和截断范围，跨实现不套用旧阈值。decoupler 2.3.1 用 300 个模拟细胞、两个集合验证了细胞顺序、分数和直方图。

**细胞间表达关联。** 按样本核对细胞类型、表达层和物种适配的资源。按 [LIANA 教程](https://liana.scverse.org/en/stable/tutorials/notebooks/basic_usage.html) 分样本汇总已有配体受体表达证据，按[样本点图](https://liana.scverse.org/en/stable/generated/liana.pl.dotplot_by_sample.html) 对比同一细胞类型对。标明颜色、大小的量和排名方向。某样本缺任一细胞群时记为不可比较，不能按零处理。比较条件时先看细胞组成与供者一致性，表达关联不能证明分泌、接触或因果。

## 多模态与专题

**同一细胞的 RNA 与蛋白。** 参考 [muon 加权最近邻教程](https://muon-tutorials.readthedocs.io/en/latest/cite-seq/2-CITE-seq-PBMC-5k-Weighted-Neighbours.html)。本例要求 `rna` 和 `prot` 为同一批细胞的 AnnData，按捕获和条码唯一配对，样本编号在 `rna.obs["sample"]`。分别质控、归一化和降维，使用各自的 `obsm["X_pca"]`。少测一种模态不能补零后配对。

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
```

将联合图与各自的邻居图对照。核对细胞顺序、每个细胞两项权重是否有限且合计接近 1。两张颜色图各有数值范围，跨图对照时读色标。若单一模态高权重集中在低质量批次，先核对该模态的检测覆盖。复现已有 [Seurat WNN](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis.html) 保留原方法和参数，不假设两套实现的邻居和权重一致。

**独立 scATAC。** 参考 [muon 染色质可及性教程](https://muon-tutorials.readthedocs.io/en/latest/single-cell-rna-atac/pbmc10k/2-Chromatin-Accessibility-Processing.html)。先核对参考版本和峰定义。例中 `atac.X` 为细胞 × 峰计数，先记录每个细胞的峰内总计数，再用 TF-IDF 和 LSI 查看各分量是否受深度主导。

```python
import muon as mu
import pandas as pd
import numpy as np
a = atac.copy()
depth = np.asarray(a.X.sum(axis=1)).ravel()
mu.atac.pp.tfidf(a)
mu.atac.tl.lsi(a, n_comps=20)
corr = pd.DataFrame(a.obsm["X_lsi"]).corrwith(pd.Series(depth), method="spearman")
print(corr.iloc[:5])
```

索引 0 是第一个分量。LSI 轴的正负号可随分解翻转，判断深度关联强弱看相关系数的绝对值。对照批次和细胞群决定选用哪些分量，不默认删除第一维。复现 [Signac](https://stuartlab.org/signac/articles/pbmc_vignette.html) 时沿用其 TF-IDF 定义和 `DepthCor`。

本机用 muon 0.2.2、MuData 0.4.2 和 Scanpy 1.12.6 试跑了 300 个配对模拟细胞。联合图保留原始细胞顺序，权重逐细胞合计为 1，UMAP 坐标和两项权重均有限。另对 300 个模拟细胞、1,000 个峰核对了 20 个 LSI 分量与深度的相关性。这些例子只验证运行与输出。

**其他输入按实际配对选择。**

| 输入 | 执行与诊断 | 解释边界 |
| --- | --- | --- |
| RNA 与 ATAC 部分配对 | 用 [MultiVI](https://docs.scvi-tools.org/en/stable/tutorials/notebooks/multimodal/MultiVI_tutorial.html) 分别标记仅 RNA、仅 ATAC 和配对样本。按测量模式和样本画联合表示，在配对部分留出实测值检验 | 不把补出的信号当作独立测量 |
| 已有 V(D)J 记录 | 按样本和条码对齐转录组，用 [Scirpy](https://scirpy.scverse.org/en/stable/tutorials/tutorial_3k_tcr.html) 核对链配对和克隆定义，分供者画扩增比例图 | 分母注明可判定的细胞数，未测到链不能记作独立克隆 |

其他输入查[专题方法目录](omics-catalog.md#多模态与专题)，先核对测量类型与已有标签。

## bulk 转录

**两独立组差异分析。** 新分析用 [PyDESeq2](https://pydeseq2.readthedocs.io/en/latest/auto_examples/plot_pandas_io_example.html) 拟合负二项模型，做 Wald 检验。用[同一个 Python 脚本](../scripts/omics_de.py)也可衔接[单细胞汇总](single-cell.md#表达差异检验)。先确定比较方向和独立重复。下例仅适用于一位供者一个观测、无需其他协变量的情形，不能解决年龄和批次完全混杂。配对、纵向或有协变量时先[重建设计](research.md#实验设计与统计)，不套两组脚本。

**约定输入。** 两个 CSV，首列分别为唯一的特征 ID 和样本 ID。矩阵为全基因 × 样本原始整数计数，列名与样本表首列顺序一致。样本表另有 `donor` 和 `condition`。TPM、对数表达、插补值和批次校正值不能当作计数。核实每个样本的计数来源，再从技能根目录运行。每次用新输出目录。

```sh
python scripts/omics_de.py counts counts.csv samples.csv --reference A --test B --outdir de-rna
```

脚本选择 A、B 两组，每组至少两个独立供者只是最低运行条件。去掉所选样本全零的基因，转成样本 × 基因，按 `~condition` 建模并明确指定 `["condition", "B", "A"]`。输出三份文件。

- `samples.csv` 核对纳入范围、参照组、归一化因子和前两个主成分。图上样本密集时查表定位。
- `results.csv` 中 `log2FoldChange` 为正表示 B 高于 A，同时看 `lfcSE`、`pvalue` 和 `padj`。保留异常值处理和独立过滤产生的空值，不能当成零。独立过滤的目标 FDR 设为 0.05。做[富集](science.md#候选列表与本地富集)时按实际可入选范围构建背景。
- `diagnostics.pdf` 用归一化计数加一取 log2 做样本 PCA，检查异常样本和批次。MA 图对照平均表达量与效应，低丰度的大效应要回看各供者计数。

复现 [edgeR 准似然检验](https://bioconductor.org/packages/release/workflows/vignettes/RnaSeqGeneEdgeRQL/inst/doc/edgeRQL.html) 或原版 [DESeq2](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) 时沿用原实现、过滤与对比设置。更换检验后重新报告效应和不确定性，不能把旧的显著性结果直接搬过来。

## 蛋白丰度

**先核对量纲和缺失。** 原始肽段与前体离子数据需先完成蛋白推断、汇总和归一化。可参考 [directLFQ](https://github.com/MannLabs/directlfq) 的输入与定量流程，沿用 [MSstats](https://bioconductor.org/packages/release/bioc/vignettes/MSstats/inst/doc/MSstatsWorkflow.html) 的项目保留原方法。技术重复不能增加独立个体数。蛋白组 ID 与基因名分开保留。

本例限于已归一化的**蛋白 × 样本 log2 强度**，矩阵和样本表沿用[两独立组输入约定](#bulk-转录)。按缺失编码读入后先看各组检出覆盖。若缺失集中在某个条件或低强度区，先查检测下限、批次和来源，按需要评估 [proDA](https://bioconductor.org/packages/release/bioc/vignettes/proDA/inst/doc/Introduction.html)。本例会停止，不做零填充。

```python
import pandas as pd
x = pd.read_csv("log2.csv", index_col=0)
x.isna().mean().plot.bar(ylabel="Missing fraction")
```

对完整矩阵使用 [pylimma](https://pylimma.readthedocs.io/en/latest/) 的线性模型与经验贝叶斯方差估计，按每个蛋白的组间系数做检验并用 BH 校正。

```sh
python scripts/omics_de.py log2-protein log2.csv samples.csv --reference A --test B --outdir de-protein
```

`results.csv` 的 `log_fc` 为 B 相对 A 的 log2 差值，`adj_p_value` 为校正后 P 值。`diagnostics.pdf` 对照各样本箱线图和平均丰度与残差标准差的关系。有整体偏移或明显均值方差趋势时，回查归一化、批次和模型。样本分组以输出的 `samples.csv` 为准。

本机用同一份 900 个蛋白 × 8 个模拟样本与 [R limma](https://bioconductor.org/packages/release/bioc/vignettes/limma/inst/doc/usersguide.pdf) 3.64.3 逐行对照。pylimma 0.3.0 的 log2 差值和 BH 校正后 P 值最大绝对差均小于 3 × 10⁻¹⁴。范围仅限上述简单设计，其他用法先查[已知差异](https://pylimma.readthedocs.io/en/latest/validation/known_differences.html)。

## 统计与建模

先界定要泛化到新个体、新队列还是后续时间。多个观测来自同一供者时，用 [GroupKFold](https://scikit-learn.org/stable/modules/cross_validation.html) 按供者留出。跨队列验证先排重再留整队列，预测未来按时间分割。无法独立留出时只报告开发结果。

按[官方分折图示例](https://scikit-learn.org/stable/auto_examples/model_selection/plot_cv_indices.html) 画样本归属，检查训练与测试的个体重叠及各折类别覆盖。标准化、特征选择和调参只在对应训练集完成。固定比较口径，报告[逐折和逐种子结果](research.md#模型评测与排名)。
