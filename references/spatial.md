# 空间组学分析

[平台与观察单位](#按观察单位选分析) · [覆盖图](#切片覆盖图) · [映射与反卷积](#空间映射与反卷积) · [空间域与空间变化](#空间域与空间变化) · [Xenium](#xenium-标签与点图) · [CODEX 与 IMC](#codex-与-imc) · [切片内邻域](#切片内邻域) · [邻域诊断图](#邻域诊断图) · [其他方法](#按需扩展) · [复现](#复现既有分析)

## 按观察单位选分析

从供者、切片、视野和观测 ID 对齐表达与图像。先将坐标叠到原图，用组织轮廓和多个地标核对方向、尺度、配准与可用区域。配准不清时可做表达汇总，暂停距离和边界分析。

| 数据 | 选流程与评估图 |
| --- | --- |
| Visium 混合 spot | 单片 AnnData 先画[覆盖图](#切片覆盖图)，再按问题估计点位组成。 |
| Visium HD | 用 [SpatialData 的 visium_hd](https://spatialdata.scverse.org/projects/io/en/latest/generated/spatialdata_io.visium_hd.html) 按需选择分箱或分割数据。按 [Space Ranger 输出](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/output-overview)区分 2、8、16 µm 等分箱和[分割结果](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/segmented-outputs)。记录实际尺度，在同一区域比较相邻分辨率的覆盖图。仅有分箱时不按细胞解释。 |
| Xenium 分割 RNA 细胞 | 看[实测面板、阴性对照、细胞边界和分子归属](#xenium-标签与点图)。 |
| CODEX、IMC 成像蛋白 | 对照[像素、掩膜与表型](#codex-与-imc)。强度值不进 RNA 计数模型。 |

### 切片覆盖图

普通 Visium 可用 [Squidpy](https://squidpy.scverse.org/en/stable/api/squidpy.read.visium.html) 的 `a = sq.read.visium("outs")` 读入单张切片（先 `import squidpy as sq`）。已有 AnnData 可直接用。下例每次只处理一个图像键，`counts` 为全基因原始 UMI 层。多切片先分开，确保图像键、坐标和表达属于同一切片。若刚读入且确认 `a.X` 为原始计数，求和处直接用 `a.X`。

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

例中坐标按列为原图像素 x、y，原点在左上。按 [Space Ranger 缩放说明](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/spatial-outputs)仅换算一次。已换到 hires 坐标的直接叠图。点大小只标位置。覆盖偏低先看组织边缘、背景和组织结构，若整片错位先查轴顺序与缩放。比较切片时固定颜色范围。

## 空间映射与反卷积

混合点位估计组成。先核对参考组织、类型覆盖、共同基因和计数层。缺关键类型时保留未解释信号，别强归到最近类型。已分割细胞转[标签映射](#xenium-标签与点图)。

- 要估计类型丰度，按 [cell2location 教程](https://cell2location.readthedocs.io/en/latest/notebooks/cell2location_tutorial.html)从已注释参考估计表达特征，再拟合未归一化空间计数。图例标明后验统计量，`q05_cell_abundance_w_sf` 是丰度的后验第 5 百分位，不能当作百分比。
- 要估计类型比例，按 [scvi-tools 的 Stereoscope](https://docs.scvi-tools.org/en/stable/api/reference/scvi.external.SpatialStereoscope.html) 对齐参考与空间原始计数的基因和顺序，先拟合带类型的单细胞参考，再拟合空间模型。用 `stereo.get_proportions(keep_noise=True)` 查看噪声项，报告比例时说明分母是否包含它。

先用已知组成的混合例子核对单位和偏差，再将估计图与独立组织标注、覆盖图对照。

## 空间域与空间变化

找组织分区时，用 [BANKSY 原文](https://pubmed.ncbi.nlm.nih.gov/38413725/)和[Python 实现](https://github.com/prabhakarlab/Banksy_py)从已有表达与坐标计算邻域特征，再聚类。保留只用自身表达的对照。调整空间权重和邻域尺度后，在相同视野叠加域边界，检查组织学边界、低覆盖带及跨切片一致性。空间平滑本身不足以验证分区。

问单个特征是否空间聚集时，先在各切片内按平台建图，按 [Squidpy 空间自相关](https://squidpy.scverse.org/en/stable/api/squidpy.gr.spatial_autocorr.html)选择 Moran’s I 或 Geary’s C。保存统计量、检验方式与校正范围。结合表达图和计数深度图判断。若只在拼接边界出现，先复查配准和覆盖。两类细胞是否邻近另用[邻域检验](#切片内邻域)。

## Xenium 标签与点图

用 [SpatialData 的 xenium](https://spatialdata.scverse.org/projects/io/en/latest/generated/spatialdata_io.xenium.html) 读取所需的表、分子、图像与分割掩膜。按 [Xenium 输出说明](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/analysis/xoa-output-understanding-outputs)对齐细胞表、面板与转录本。按切片或视野对照 `transcript_counts`、阴性对照计数与细胞面积分布。`total_counts` 含对照信号。异常区域将分子位置与核、细胞边界叠图。多边形是显示近似，精查原始归属看分割掩膜与转录本记录。

[参考标签转移](omics-catalog.md#空间映射与反卷积)使用共同实测基因，保留未知类。用独立样本的混淆表和实测标记复核，投票占比不能直接当正确概率。同一模型插补的表达不能独立验证其预测。关键标记未测就停在有依据的大类，候选与正式标签分开存。

画[标记点图](single-cell.md#标记点图)时按跨切片唯一细胞键对齐，按总计数归一化时先用完整实测基因面板算分母，再取标记。未测基因记缺测。屏蔽后的计数与原始信号分列展示。

## CODEX 与 IMC

按图像 ID 和掩膜标签关联细胞表与通道，分视野核对配准、背景和分割。若只有强度表，注明不能复核像素与边界。

单个视野中，`channel` 为二维原通道（如 uint16），`labels` 为同尺寸整数掩膜，0 为背景。`table` 只含本视野细胞，`label` 为整数，`intensity` 为同一通道的逐细胞汇总值。用 scikit-image [描边](https://scikit-image.org/docs/stable/api/skimage.segmentation.html#skimage.segmentation.mark_boundaries)并按[标签映射](https://scikit-image.org/docs/stable/api/skimage.util.html#skimage.util.map_array)还原强度。

```python
import numpy as np
import matplotlib.pyplot as plt
from skimage.segmentation import mark_boundaries
from skimage.util import map_array

cells = table.set_index("label")
if not cells.index.is_unique:
    raise ValueError("Duplicate labels in this image")
ids = np.unique(labels[labels > 0])
values = cells.loc[ids, "intensity"].to_numpy(dtype=float, copy=True)
mapped = map_array(labels, ids, values)
fig, ax = plt.subplots(1, 2, figsize=(8, 4), layout="constrained")
ax[0].set_title("Signal and masks")
ax[1].set_title("Cell-level values")
ax[0].imshow(mark_boundaries(channel, labels, mode="inner"))
im = ax[1].imshow(np.ma.masked_where(labels == 0, mapped), interpolation="nearest")
fig.colorbar(im, ax=ax, shrink=0.8, label="Cell intensity")
fig.savefig("mask.png", dpi=180, bbox_inches="tight")
```

左图看边界是否穿过高信号区域，右图看细胞汇总与原信号是否相符。真实零强度保留，缺标签先核对视野及过滤范围。已有表型可换用类别编码、离散色图和标签图例。

按批次比较强度分布与簇标记，核对表型是否集中于某张图或拼接边缘。阳性率需说明阈值来源，非零率只表示非零。研究多类型共同形成的邻域可参考 [CODEX 原始研究](https://pubmed.ncbi.nlm.nih.gov/32763154/)与[空间蛋白方法](omics-catalog.md#空间蛋白与图像)，两类邻边计数不足以定义这类结构。

## 切片内邻域

[本地工具](../scripts/omics_spatial.py)检验给定半径内两类已标注细胞是否比随机分配更常相邻。画全类型富集矩阵可另看 [Squidpy](https://squidpy.scverse.org/en/stable/api/squidpy.gr.nhood_enrichment.html)。最近距离、固定某类位置、避开空洞或屏障等问题另选[空间图与零模型](omics-catalog.md#空间域与邻域)。

输入带表头的 TSV，每行一个分割细胞，列为 `donor, section, cell_id, x_um, y_um, cell_type`，分区时另加 `region`。坐标单位为微米。供者和切片之间不连边。不同坐标系的视野分开运行，相邻视野合并前须配准并去重。保留其他已知类型，不为运行而强制赋型。

在技能根目录用装有 NumPy、pandas、SciPy 的 [Python 环境](../README.md#单细胞与空间组学)运行。H、E 和 10 µm 是示例，按问题预先选定类型、半径与置换范围，输出到新文件。

```sh
python scripts/omics_spatial.py cells.tsv --pair H E --radius-um 10 --permutations 999 --seed 42 --out edges.tsv --plot edges.svg
```

| 要回答的问题 | 同一命令的选项 | 图和置换范围 |
| --- | --- | --- |
| 整张切片两类是否常邻近 | 默认 | 固定坐标和类型数，片内置换所有标签 |
| 控制区室组成后是否仍邻近 | 加 `--within-region` | 整片建图，仅在区内交换标签，保留跨区边 |
| 各区室内部是否邻近 | 加 `--by-region` | 每片每区各自建图和置换，排除跨区边 |

## 邻域诊断图

在[邻域命令](#切片内邻域)加 `--plot edges.svg` 随表出图，省略则只写 TSV。换模式使用新的输出名。先看 `status`。缺输入或标签未定、细胞键重复、缺类型、无边及置换均与观测一致（`no_variation`）时列原因，不画零效应。可评时即使目标邻边为零也会显示。

保留跨区边时，界面附近的密度差也会影响观察结果。分区建图则看不到交界处跨区的关系。若问题就在组织边界，先叠加区域轮廓与邻边核实。分区不增加独立个体数。

每条无向边只计一次。图中差值为 `100 × (observed − null_mean) / n_edges` 个百分点，分母含其他类型的邻边。正值表示高于置换均值。`p_upper` 是加一校正的单侧置换概率，负值方向不据此判定排斥。多类型对、区室或半径的多重比较另做校正。组间推断回到独立个体，考虑切片嵌套、面积、密度和组成。邻近只能提示空间关联。

## 按需扩展

[读入与分割](omics-catalog.md#空间读入与分割) · [映射方法](omics-catalog.md#空间映射与反卷积) · [空间蛋白与图像](omics-catalog.md#空间蛋白与图像)

切片覆盖图和掩膜图分别用 6 个模拟点和 3 个标签核对了坐标、计数、标签顺序、零强度与背景（AnnData 0.13.5、Matplotlib 3.11.2、scikit-image 0.26.0）。[邻域统计与诊断图](../tests/test_omics_spatial.py)也只测过模拟数据。平台读入与外部模型按需另配，尚未用真实切片验证。

### 复现既有分析

已有项目沿用原对象和算法。[Seurat 的 Visium 与 RCTD 示例](https://satijalab.org/seurat/articles/spatial_vignette.html)可复现 `SpatialFeaturePlot` 和按点位容量选定的混合模型，[BANKSY 分区](https://prabhakarlab.github.io/Banksy/articles/domain-segment.html)按原空间权重和邻域参数运行，[cytomapper](https://bioconductor.org/packages/release/bioc/vignettes/cytomapper/inst/doc/cytomapper.html) 用 `plotPixels()` 和 `plotCells()` 复核图像与表型。换用另一模型需重做对照，不把不同方法的权重或分区视为等价。
