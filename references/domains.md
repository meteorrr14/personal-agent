# 空间分区与自相关

## 空间域与空间变化

找组织分区时，按 [BANKSY 原文](https://pubmed.ncbi.nlm.nih.gov/38413725/)从已有表达与坐标计算邻域特征，再聚类。保留只用自身表达的对照。调整空间权重和邻域尺度后，在相同视野叠加域边界，检查组织学边界、低覆盖带及跨切片一致性。空间平滑本身不足以验证分区。

**R**　按 [BANKSY 分区](https://prabhakarlab.github.io/Banksy/articles/domain-segment.html)计算特征和分群。问单个特征是否聚集时，按片构建空间权重，按同一观测顺序传给 [spdep::moran.mc](https://r-spatial.github.io/spdep/reference/moran.mc.html) 做置换检验。

**Python**　分区用[扩展环境](environment.md#python-扩展环境)中的 [Banksy_py](https://github.com/prabhakarlab/Banksy_py)。空间自相关按切片和平台建图，用 [Squidpy](https://squidpy.scverse.org/en/stable/api/squidpy.gr.spatial_autocorr.html) 计算 Moran’s I 或 Geary’s C。

**混用与评估**　点位键随域标签一起传。需要复核统计量时，连同边表、归一化权重和孤立点处理一起传，保存检验方式与校正范围。结合表达图和计数深度图判断。若只在拼接边界出现，先复查配准和覆盖。两类细胞是否邻近另用[邻域检验](imaging.md#切片内邻域)。

### 比较空间权重

用 [Banksy 的 rings](https://prabhakarlab.github.io/Banksy/reference/rings.html) 做参数练习。它是单样本模拟数据，已知 4 组。仅本例按已知组数跑 K-means。真实数据先按切片划开，再依据组织结构和独立标注评估，不能借用模拟数据的组数。

**R**　[分区教程](https://prabhakarlab.github.io/Banksy/articles/domain-segment.html)中的邻居数和空间权重依赖平台。先保留 λ 为 0 的表达对照。按 [SpatialExperiment](https://bioconductor.org/packages/release/bioc/vignettes/SpatialExperiment/inst/doc/SpatialExperiment.html) 的列顺序取坐标。此对象自带坐标行名与细胞名不同，导出时用同一对象的细胞名标识坐标行。独立传入的坐标表必须按 ID 对齐，不能直接改行名。

```r
library(Banksy)
library(SpatialExperiment)
data("rings", package = "Banksy")
s <- scuttle::logNormCounts(rings)
xy <- spatialCoords(s)
rownames(xy) <- colnames(s)
s <- computeBanksy(s, assay_name = "logcounts", k_geom = 10, compute_agf = FALSE)
s <- runBanksyPCA(s, lambda = c(0, 0.8), npcs = 10, seed = 42)
s <- clusterBanksy(s, lambda = c(0, 0.8), npcs = 10, algo = "kmeans",
                   kmeans.centers = 4, seed = 42)
for (key in grep("^clust_", colnames(colData(s)), value = TRUE)) {
    print(mclust::adjustedRandIndex(s$cluster, s[[key]]))
    plot(xy, asp = 1, col = as.integer(factor(s[[key]])), pch = 16, main = key)
}
```

**Python**　用 `omics-extra` 中的 [pybanksy](https://github.com/prabhakarlab/Banksy_py) 分别组装两种权重的输入。将上例 `logcounts` 转为细胞 × 基因的 `AnnData`，坐标在 `a.obsm["spatial"]` 及 `a.obs` 的 `x, y`，已知模拟标签放在 `reference` 列。

```python
from banksy.initialize_banksy import initialize_banksy
from banksy.embed_banksy import generate_banksy_matrix
from sklearn.decomposition import PCA
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
bank = initialize_banksy(a, coord_keys=("x", "y", "spatial"), num_neighbours=10,
    nbr_weight_decay="scaled_gaussian", max_m=0, plt_edge_hist=False,
    plt_nbr_weights=False, plt_theta=False)
bank, _ = generate_banksy_matrix(a, bank, lambda_list=[0, 0.8], max_m=0,
    plot_std=False, save_matrix=False, verbose=False)
for lam in (0, 0.8):
    b = bank["scaled_gaussian"][lam]["adata"]
    assert b.obs_names.equals(a.obs_names)
    z = PCA(n_components=10, svd_solver="full").fit_transform(b.X)
    group = KMeans(n_clusters=4, n_init=20, random_state=42).fit_predict(z)
    print(lam, adjusted_rand_score(a.obs["reference"], group))
```

模拟环上增大邻域权重曾降低两端 ARI。邻居权重、降维、聚类细节不同，分别和自己的无空间基线比。真实切片对照边界表达、覆盖与独立组织信息。

### 单片空间自相关

要判断单个连续读数是否聚集，先画原信号、测量深度和图连边，确定分析区域内的点是否可交换。以下小例只做单片全局 Moran’s I。表 `d` 含 `donor, section, cell_id, x, y, value`。点位 ID 唯一，坐标和半径同单位。没有物理定标时保留像素或原坐标单位。每张切片单独调用，不能让不同切片共享邻居。

```r
source("scripts/omics_spatial.R")
print(moran_section(d, radius = 200, permutations = 999, seed = 42))
plot(d$x, d$y, asp = 1, pch = 16, col = hcl.colors(50)[cut(d$value, 50, labels = FALSE)])
```

```python
from scripts.omics_spatial import moran_section
print(moran_section(d, radius=200, permutations=999, seed=42))
ax = d.plot.scatter("x", "y", c="value", colormap="viridis")
ax.set_aspect("equal")
```

沿用 [spdep 邻接半径](https://r-spatial.github.io/spdep/reference/dnearneigh.html)和[行标准化权重](https://r-spatial.github.io/spdep/reference/nb2listw.html)。不连自身，移除孤立点后再中心化。按[置换原理](https://r-spatial.github.io/spdep/reference/moran.mc.html)固定图、随机重排点值。两端上尾概率均为“达到或超过观测的次数加 1”除以“置换数加 1”，只回答正聚集问题。随机数不同，置换结果允许波动。多基因或多个供选尺度要预先划清校正范围。

先看 `isolated` 和保留点上的 `components`。若孤立点多，检查单位、坐标、缺失区域和半径。分离组织或明显分区不宜全片置换，按问题重定区域。若信号图和深度图同步，先复核技术偏差。不要按最小 P 值选半径。

[小脑 Slide-seq 子集](https://github.com/dmcable/spacexr/tree/master/inst/extdata/SpatialRNA/Vignette)的两个半径得到不同的孤立点数和 I。即使消除孤立点仍可能有多个连通分量。
