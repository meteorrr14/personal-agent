# 空间覆盖与点位组成

## 切片覆盖图

在[空间读取环境](environment.md#空间数据读取)中，普通 Visium 可用 [Squidpy](https://squidpy.scverse.org/en/stable/api/squidpy.read.visium.html) 的 `a = sq.read.visium("outs")` 读入单张切片（先 `import squidpy as sq`）。已有 AnnData 可直接用。下例每次只处理一个图像键，`counts` 为全基因原始 UMI 层。多切片先分开，确保图像键、坐标和表达属于同一切片。若刚读入且确认 `a.X` 为原始计数，求和处直接用 `a.X`。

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

**评估**　传递切片 ID、点位 ID、原图坐标、计数、图像和比例因子。按键对齐后对照同一地标。Python 例中坐标按列为原图像素 x、y，原点在左上。按 [Space Ranger 缩放说明](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/spatial-outputs)仅换算一次。已换到 hires 坐标的直接叠图。点大小只标位置。覆盖偏低先看组织边缘、背景和组织结构，若整片错位先查轴顺序与缩放。比较切片时固定颜色范围。

### Visium HD 分箱

用[空间读取环境](environment.md#空间数据读取)打开包含 `feature_slice.h5` 和 `binned_outputs` 的目录。示例取 8 µm 分箱，替换切片标识和实际分辨率。

```python
from spatialdata_io import visium_hd
hd = visium_hd("outs", dataset_id="section1", bin_size=8, load_segmentations_only=False)
bins = hd.tables["square_008um"]
print(bins.shape, bins.obs_names[:3], bins.obsm["spatial"][:3])
```

核对表名和形状图层对应的分箱尺度，按切片与条码对齐。`bins.obsm["spatial"]` 存原图像素坐标，算实际距离先查每像素对应的微米数。一个分箱不代表一个细胞。

## 空间映射与反卷积

混合点位估计组成。先核对参考组织、类型覆盖、共同基因和计数层。缺关键类型时保留未解释信号，别强归到最近类型。已分割细胞转[标签映射](imaging.md#xenium-标签与点图)。

- 要估计类型丰度，按 [cell2location 教程](https://cell2location.readthedocs.io/en/latest/notebooks/cell2location_tutorial.html)从已注释参考估计表达特征，再拟合未归一化空间计数。图例标明后验统计量，`q05_cell_abundance_w_sf` 是丰度的后验第 5 百分位，不能当作百分比。
- 要估计类型比例，按 [scvi-tools 的 Stereoscope](https://docs.scvi-tools.org/en/stable/api/reference/scvi.external.SpatialStereoscope.html) 对齐参考与空间原始计数的基因和顺序，先拟合带类型的单细胞参考，再拟合空间模型。用 `stereo.get_proportions(keep_noise=True)` 查看噪声项，报告比例时说明分母是否包含它。

**评估**　传切片、点位、类型、估计值及其定义。RCTD 权重、丰度后验分位数与比例不能直接拼成同一列比较。先用已知组成的混合例子核对单位和偏差，再将估计图与独立组织标注、覆盖图对照。
