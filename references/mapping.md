# 空间覆盖与点位组成

## 切片覆盖图

**R**　普通 Visium 按 [Seurat 教程](https://satijalab.org/seurat/articles/spatial_vignette.html)读入单张切片。先核实 `nCount_Spatial` 来自原始计数。

```r
library(Seurat)
brain <- Load10X_Spatial(data.dir = "outs")
SpatialFeaturePlot(brain, features = "nCount_Spatial")
```

**Python**　普通 Visium 可用 [Squidpy](https://squidpy.scverse.org/en/stable/api/squidpy.read.visium.html) 的 `a = sq.read.visium("outs")` 读入单张切片（先 `import squidpy as sq`）。已有 AnnData 可直接用。下例每次只处理一个图像键，`counts` 为全基因原始 UMI 层。多切片先分开，确保图像键、坐标和表达属于同一切片。若刚读入且确认 `a.X` 为原始计数，求和处直接用 `a.X`。

```python
import numpy as np
import matplotlib.pyplot as plt

library_id, = a.uns["spatial"]
lib = a.uns["spatial"][library_id]
image = lib["images"]["hires"]
xy = np.asarray(a.obsm["spatial"]) * lib["scalefactors"]["tissue_hires_scalef"]
n = np.asarray(a.layers["counts"].sum(axis=1)).ravel()
fig, ax = plt.subplots(figsize=(6, 5))
ax.imshow(image, origin="upper")
dots = ax.scatter(xy[:, 0], xy[:, 1], c=n, s=12, cmap="viridis")
fig.colorbar(dots, ax=ax, label="UMI / spot")
fig.savefig("coverage.png", dpi=180, bbox_inches="tight")
```

**混用与评估**　传递切片 ID、点位 ID、原图坐标、计数、图像和比例因子。按键对齐后对照同一地标。Python 例中坐标按列为原图像素 x、y，原点在左上。按 [Space Ranger 缩放说明](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/spatial-outputs)仅换算一次。已换到 hires 坐标的直接叠图。点大小只标位置。覆盖偏低先看组织边缘、背景和组织结构，若整片错位先查轴顺序与缩放。比较切片时固定颜色范围。

## 空间映射与反卷积

混合点位估计组成。先核对参考组织、类型覆盖、共同基因和计数层。缺关键类型时保留未解释信号，别强归到最近类型。已分割细胞转[标签映射](imaging.md#xenium-标签与点图)。

**R**　按 [RCTD 示例](https://satijalab.org/seurat/articles/spatial_vignette.html)用带细胞类型的参考原始计数建 `Reference`，用单片坐标和原始计数建 `SpatialRNA`。结合点位可能容纳的类型数选择模式，核对权重、分类和未确定的点。

教程的 RCTD 部分用 Slide-seq。参考 [spacexr 输出说明](https://github.com/dmcable/spacexr/blob/master/vignettes/spatial-transcriptomics.Rmd)，仅在每点至多两种类型的假设合理时用 `doublet`。先看置信分类再画类型图，保留原始结果。下面从教程的 `RCTD` 对象取展示表，按点位键接回坐标。常规 Visium 若可能混有更多类型，改评估 `full` 的权重，不能沿用下面的分类列。

```r
display <- RCTD@results$results_df
print(table(display$spot_class, useNA = "ifany"))
display$first_type[display$spot_class == "reject"] <- NA
display$second_type[display$spot_class != "doublet_certain"] <- NA
```

**Python**

- 要估计类型丰度，按 [cell2location 教程](https://cell2location.readthedocs.io/en/latest/notebooks/cell2location_tutorial.html)从已注释参考估计表达特征，再拟合未归一化空间计数。图例标明后验统计量，`q05_cell_abundance_w_sf` 是丰度的后验第 5 百分位，不能当作百分比。
- 要估计类型比例，按 [scvi-tools 的 Stereoscope](https://docs.scvi-tools.org/en/stable/api/reference/scvi.external.SpatialStereoscope.html) 对齐参考与空间原始计数的基因和顺序，先拟合带类型的单细胞参考，再拟合空间模型。用 `stereo.get_proportions(keep_noise=True)` 查看噪声项，报告比例时说明分母是否包含它。

**混用与评估**　传切片、点位、类型、估计值及其定义。RCTD 权重、丰度后验分位数与比例不能直接拼成同一列比较。先用已知组成的混合例子核对单位和偏差，再将估计图与独立组织标注、覆盖图对照。

### RCTD 版本与权重方向

同名 `spacexr` 有两种接口。上面的 GitHub 版读 `@results`。[Bioconductor 版](https://bioconductor.org/packages/release/bioc/vignettes/spacexr/inst/doc/rctd-tutorial.html)用 `createRctd` 和 `runRctd`，输出的权重为**细胞类型 × 点位**。先核对安装来源和导出函数。下面用自带的已知混合物对照两种假设。首次运行需取得官方 Q 矩阵，缓存不全应先补齐。本机 [R 扩展包](environment.md#r-环境)配有单独缓存，在专用会话加载 spacexr 前执行 `BiocFileCache::setBFCOption("CACHE", file.path(Sys.getenv("LOCALAPPDATA"), "PersonalAgent", "rctd-cache"))` 即可复用。其他机器沿用包的默认缓存。

```r
library(spacexr)
library(SpatialExperiment)
data("rctdSim")
ref <- SummarizedExperiment(assays = list(counts = rctdSim$reference_counts),
                            colData = rctdSim$reference_cell_types)
spots <- SpatialExperiment(assays = list(counts = rctdSim$spatial_rna_counts),
                           spatialCoords = rctdSim$spatial_rna_coords)
set.seed(42)
prep <- createRctd(spots, ref)
truth <- as.matrix(assay(rctdSim$proportions_spe))
for (mode in c("doublet", "full")) {
    fit <- runRctd(prep, rctd_mode = mode, max_cores = 1)
    if (mode == "doublet") print(table(fit$spot_class))
    w <- as.matrix(assay(fit, "weights"))
    stopifnot(setequal(colnames(w), colnames(truth)), setequal(rownames(w), rownames(truth)))
    print(range(colSums(w)))
    print(mean(abs(w - truth[rownames(w), colnames(w)])))
    write.csv(t(w), paste0(mode, "_weights.csv"))
}
write.csv(t(truth), "truth.csv")
```

**Python 复核**　上一步已转为点位 × 类型。核对分母后才考虑是否另外展示按行归一化的比例，保留原值和拒判状态。

```python
import pandas as pd
t = pd.read_csv("truth.csv", index_col=0)
for mode in ("doublet", "full"):
    w = pd.read_csv(f"{mode}_weights.csv", index_col=0).loc[t.index, t.columns]
    print(mode, w.sum(axis=1).agg(["min", "max"]), (w-t).abs().to_numpy().mean())
```

已用模拟三类型混合点验证两端读取，`doublet` 最多容纳两种，`full` 原始权重和也可能偏离 1。报告尺度，勿直接标百分比。
