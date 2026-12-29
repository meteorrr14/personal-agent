# 分群与批次

调用 `scripts` 中的函数前先按[课题目录运行](environment.md#从课题目录运行)选环境。

## 降维与聚类

已有审定标签且只需分组汇总时跳过。用质控后保留细胞的全基因原始计数建未整合基线。保留全基因是为了以后查标记和做汇总，PCA 只用高变基因。先将每个细胞归一至 10,000 后取 log1p。主成分数看解释方差和载荷，邻居数要兼顾样本规模与小群。以下参数用于演示，单档分析传 `resolutions=[0.6]`。

[Scanpy](https://scanpy.scverse.org/en/stable/tutorials/basics/clustering.html) 在对数归一化矩阵上按离散度选高变基因，PCA 后在近邻图上做 Leiden。[Python 函数](../scripts/omics_cluster.py)从细胞 × 基因的 `adata` 新建基线对象，`b.X` 是对数归一化表达，`b.layers["counts"]` 保留原始计数。确认 X 存原始计数时才用 `layer=None`。若研究设计需要分批次选择高变基因，给函数传入 `batch_key="capture"`（换成实际列名）。该选项只影响高变基因选择。

```python
import matplotlib.pyplot as plt
import pandas as pd
import scanpy as sc
from scripts.omics_cluster import cluster_cells

b = cluster_cells(adata, layer="counts", n_pcs=30, k=15,
                  resolutions=[0.4, 0.6, 0.8, 1, 1.2])
fig = sc.pl.umap(b, color=["cluster_0.8", "cluster_1"], show=False, return_fig=True)
fig.savefig("resolutions.pdf", bbox_inches="tight")
plt.close(fig)
print(pd.crosstab(b.obs["cluster_0.8"], b.obs["cluster_1"]))
```

### 分辨率敏感性

参考 [Harvard Chan 聚类课](https://hbctraining.github.io/Intro-to-scRNAseq/lessons/10_clustering.html)，固定细胞、图、算法和种子，只改变分辨率。每档保留一列标签，避免覆盖。检查时把样本、捕获批次和质控指标分别画在同一嵌入上。已有独立标记再看各样本的检出比例，缺乏跨样本支持的细分先保留上级标签。连续状态的局部变化另见[邻域差异丰度](cell-groups.md#邻域差异丰度)。

**读交叉表**　沿行看拆分，沿列看合并。导出唯一细胞键和所选标签，按键对齐后交叉制表。换算法或近邻图后不能直接按簇号配对。需要下游的 `cluster` 列时，明确指定采用哪一档并保留原列。

[GSM4494902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4494902) 的两档相邻分辨率下簇数相同，成员仍有迁移。看交叉表，不能只数簇。

## 批次与整合

逐队列核对年龄或处理与批次的交叉覆盖。完全混杂只能描述联合差异。先看未整合结果，技术批次未明显干扰目标就沿用。需要联合建图时，再按[输入选方法](omics-catalog.md#聚类与注释)。

从[未整合对象](#降维与聚类) `b` 开始。用 [Scanpy 的 Harmony 接口](https://github.com/scverse/scanpy/blob/1.12.6/src/scanpy/external/pp/_harmony_integrate.py)和 `harmonypy==0.0.10` 调整 PCA，重建邻居图。

```python
import matplotlib.pyplot as plt
import scanpy as sc
h = b.copy()
sc.external.pp.harmony_integrate(h, key="batch", random_state=0)
sc.pp.neighbors(h, use_rep="X_pca_harmony", n_neighbors=b.uns["neighbors"]["params"]["n_neighbors"],
                random_state=0)
sc.tl.leiden(h, key_added="cluster_harmony", resolution=0.6, flavor="igraph",
             directed=False, n_iterations=2, random_state=0)
sc.tl.umap(h, random_state=0)
label = "cell_type" if "cell_type" in b.obs else "cluster_0.6"
for tag, obj in (("baseline", b), ("harmony", h)):
    fig = sc.pl.umap(obj, color=["batch", label], show=False, return_fig=True)
    fig.savefig(f"{tag}.pdf", bbox_inches="tight")
    plt.close(fig)
```

**评估**　`cell_type` 用独立标签或初注释。没有标签时用基线簇（示例为 `cluster_0.6`）给两图上色。两次嵌入的坐标轴不固定，不能按图上点的位移判断整合效果。比较同类细胞内的批次分离，同时核对稀有群标记、已知类型的邻居组成和条件差异是否保留。生物差异消失时回查原表达，暂缓采用整合结果。后续分群要用选定的表示重建邻居图并另存簇标签。传递表示时，按唯一细胞键对齐各维坐标，不能从二维 UMAP 还原高维邻居图。差异检验仍取原始计数。

### 同类邻居与跨批次邻居

参考[单细胞整合指南](https://www.sc-best-practices.org/cellular-structure/integration/)，将类型保留与批次混合分开看。下例对未整合和校正后的高维表示各做一次。同一批细胞、同一邻居数，`x` 的行名和 `meta` 的行名均为唯一细胞 ID，`meta` 含 `batch` 与 `cell_type`。未知类型先标为缺失。用未参与建图的标签评测。标签来自本图时只能描述。

```python
import pandas as pd
from sklearn.neighbors import NearestNeighbors
from scripts.omics_cluster import neighbor_support
i = NearestNeighbors(n_neighbors=15).fit(x).kneighbors(return_distance=False)
nn = pd.DataFrame(x.index.to_numpy()[i], index=x.index)
z = neighbor_support(nn, meta)
print(z.groupby(["batch", "cell_type"], observed=True)[["fraction_same", "fraction_cross_in_type"]].mean())
```

[scikit-learn](https://scikit-learn.org/stable/modules/generated/sklearn.neighbors.NearestNeighbors.html) 在上述用法中排除自身。已有 WNN 等实际邻居时直接传同形状的邻居 ID 表，保留建图时的度量。遇到边界距离并列，复算时沿用同一张邻居表。

`fraction_same` 在已知标签的邻居中算同类比例，`fraction_cross_in_type` 只在同类邻居中算跨批比例。分母为零保留缺失，核对 `comparable` 和 `same_type`。按细胞类型和批次画校正前后散点，结合每群样本数与技术批次占比判断。某类只来自一批时无法评价该类的混合。混合改善但稀有群同类比例下降时，回到未校正表示和原标记复核。

用[教学子集](cell-labels.md#注释与标记)核过同一 PCA 的邻居计数。统计一致不能证明两批应该合并。
