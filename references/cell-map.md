# 分群与批次

## 降维与聚类

已有审定标签且只需分组汇总时跳过。用质控后保留细胞的全基因原始计数建未整合基线。保留全基因是为了以后查标记和做汇总，PCA 只用高变基因。两端都先将每个细胞归一至 10,000 后取 log1p。主成分数看解释方差和载荷，邻居数要兼顾样本规模与小群。以下参数用于演示，单档分析在 R 中传 `resolutions = 0.6`，Python 中传 `resolutions=[0.6]`。

**R**　按 [Seurat](https://satijalab.org/seurat/articles/pbmc3k_tutorial) 的 VST 高变基因、缩放、PCA、共享近邻图和 Louvain 分群。[R 函数](../scripts/omics_cluster.R)按细胞键将 `meta` 的行对齐到基因 × 细胞的 `counts` 列，特征名若会被 Seurat 改写，先保留映射再传入。Windows 启动提示见 [R 环境](environment.md#r-环境)。

```r
source("scripts/omics_cluster.R")
r <- cluster_cells(counts, meta, n_pcs = 30, k = 15,
                   resolutions = c(0.4, 0.6, 0.8, 1, 1.2))
Seurat::DimPlot(r, group.by = "cluster_0.8")
table(r$cluster_0.8, r$cluster_1)
```

**Python**　[Scanpy](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html) 在对数归一化矩阵上按离散度选高变基因，PCA 后在近邻图上做 Leiden。[Python 函数](../scripts/omics_cluster.py)从细胞 × 基因的 `adata` 新建基线对象，`b.X` 是对数归一化表达，`b.layers["counts"]` 保留原始计数。确认 X 存原始计数时才用 `layer=None`。若研究设计需要分批次选择高变基因，给函数传入 `batch_key="capture"`（换成实际列名）。该选项只影响高变基因选择。

```python
import pandas as pd
import scanpy as sc
from scripts.omics_cluster import cluster_cells

b = cluster_cells(adata, layer="counts", n_pcs=30, k=15,
                  resolutions=[0.4, 0.6, 0.8, 1, 1.2])
sc.pl.umap(b, color=["cluster_0.8"])
print(pd.crosstab(b.obs["cluster_0.8"], b.obs["cluster_1"]))
```

### 分辨率敏感性

参考 [Harvard Chan 聚类课](https://hbctraining.github.io/Intro-to-scRNAseq/lessons/10_clustering.html)，同一端固定细胞、图、算法和种子，只改变分辨率。每档保留一列标签，避免覆盖。检查时把样本、捕获批次和质控指标分别画在同一嵌入上。已有独立标记再看各样本的检出比例，缺乏跨样本支持的细分先保留上级标签。连续状态的局部变化另见[邻域差异丰度](cell-groups.md#邻域差异丰度)。

**读交叉表**　沿行看拆分，沿列看合并。跨端导出唯一细胞键和所选标签，按键对齐后交叉制表。Seurat 与 Scanpy 的高变基因、邻域和聚类算法有差别，同号簇、同一分辨率都不能直接配对。需要下游的 `cluster` 列时，明确指定采用哪一档并保留原列。

[GSM4494902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4494902) 的两档相邻分辨率下簇数相同，成员仍有迁移。看交叉表，不能只数簇。

## 批次与整合

逐队列核对年龄或处理与批次的交叉覆盖。完全混杂只能描述联合差异。先看未整合结果，技术批次未明显干扰目标就沿用。需要联合建图时，再按[输入选方法](omics-catalog.md#聚类与注释)。

**R**　按 [Seurat v5 RPCA](https://satijalab.org/seurat/articles/integration.html) 从未拆层的 RNA 原始计数建立新对象，按技术批次 `batch` 拆层。保留原对象，比较同一批细胞的两种表示。

```r
library(Seurat)
z <- CreateSeuratObject(counts = counts, meta.data = meta)
z[["RNA"]] <- split(z[["RNA"]], f = z$batch)
z <- RunPCA(ScaleData(FindVariableFeatures(NormalizeData(z))))
z <- IntegrateLayers(z, method = RPCAIntegration, orig.reduction = "pca",
                     new.reduction = "integrated.rpca", dims = 1:20)
for (red in c("pca", "integrated.rpca")) {
    z <- RunUMAP(z, reduction = red, dims = 1:20, reduction.name = paste0("umap.", red))
    print(DimPlot(z, reduction = paste0("umap.", red), group.by = c("batch", "cell_type")))
}
```

后续选择 RPCA 时执行 `z <- FindNeighbors(z, reduction = "integrated.rpca", dims = 1:20)`，再用 `z <- FindClusters(z, resolution = 0.6, cluster.name = "cluster_rpca")`。要按整层读取计数时先用 `z <- JoinLayers(z)`，按键核对原始层。

**Python**　从[未整合对象](#降维与聚类) `b` 开始。用 [Scanpy 的 Harmony 接口](https://github.com/scverse/scanpy/blob/1.12.6/src/scanpy/external/pp/_harmony_integrate.py)和 `harmonypy==0.0.10` 调整 PCA，重建邻居图。

```python
import scanpy as sc
h = b.copy()
sc.external.pp.harmony_integrate(h, key="batch", random_state=0)
sc.pp.neighbors(h, use_rep="X_pca_harmony", random_state=0)
sc.tl.leiden(h, key_added="cluster_harmony", resolution=0.6, flavor="igraph",
             directed=False, n_iterations=2, random_state=0)
sc.tl.umap(h, random_state=0)
for obj in (b, h):
    sc.pl.umap(obj, color=["batch", "cell_type"])
```

**评估**　两例中的 `cell_type` 用独立标签或初注释。缺少标签时先比较基线簇。比较同类细胞内的批次分离，同时核对稀有群标记、已知类型的邻居组成和条件差异是否保留。生物差异消失时回查原表达，暂缓采用整合结果。后续分群要用选定的表示重建邻居图并另存簇标签。跨端传表示时，按唯一细胞键对齐各维坐标，不能从二维 UMAP 还原高维邻居图。差异检验仍取原始计数。

小样本若 Seurat 权重邻居数超过锚点细胞，先核共同类型与批次，再据实际锚点调 `k.weight`。Harmony 收敛后仍须核对图连通性与各簇的批次组成。

### 同类邻居与跨批次邻居

参考[单细胞整合指南](https://www.sc-best-practices.org/cellular-structure/integration/)，将类型保留与批次混合分开看。下例对未整合和校正后的高维表示各做一次。同一批细胞、同一邻居数，`x` 的行名和 `meta` 的行名均为唯一细胞 ID，`meta` 含 `batch` 与 `cell_type`。未知类型先标为缺失。用未参与建图的标签评测。标签来自本图时只能描述。

```r
source("scripts/omics_cluster.R")
i <- BiocNeighbors::findKNN(as.matrix(x), k = 15)$index
nn <- matrix(rownames(x)[i], nrow(x), dimnames = list(rownames(x), NULL))
z <- neighbor_support(nn, meta)
print(aggregate(z[c("fraction_same", "fraction_cross_in_type")],
                z[c("batch", "cell_type")], mean, na.rm = TRUE))
```

```python
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from scripts.omics_cluster import neighbor_support
i = NearestNeighbors(n_neighbors=15).fit(x).kneighbors(return_distance=False)
nn = pd.DataFrame(x.index.to_numpy()[i], index=x.index)
z = neighbor_support(nn, meta)
print(z.groupby(["batch", "cell_type"], observed=True)[["fraction_same", "fraction_cross_in_type"]].mean())
```

[BiocNeighbors](https://bioconductor.org/packages/release/bioc/vignettes/BiocNeighbors/inst/doc/userguide.html) 和 [scikit-learn](https://scikit-learn.org/stable/modules/generated/sklearn.neighbors.NearestNeighbors.html) 在上述用法中排除自身。已有 WNN 等实际邻居时直接传同形状的邻居 ID 表，保留建图时的度量。遇到边界距离并列，两端要逐行复算时共享同一张邻居表。

`fraction_same` 在已知标签的邻居中算同类比例，`fraction_cross_in_type` 只在同类邻居中算跨批比例。分母为零保留缺失，核对 `comparable` 和 `same_type`。按细胞类型和批次画校正前后散点，结合每群样本数与技术批次占比判断。某类只来自一批时无法评价该类的混合。混合改善但稀有群同类比例下降时，回到未校正表示和原标记复核。

用[教学子集](cell-labels.md#注释与标记)核过同一 PCA 的邻居计数。统计一致不能证明两批应该合并。
