# 空间组学分析

[平台与观察单位](#按观察单位选分析) · [覆盖图](#切片覆盖图) · [映射与反卷积](#空间映射与反卷积) · [空间域与空间变化](#空间域与空间变化) · [Xenium](#xenium-标签与点图) · [CODEX 与 IMC](#codex-与-imc) · [切片内邻域](#切片内邻域) · [邻域诊断图](#邻域诊断图) · [其他方法](#按需扩展) · [复现](#复现既有分析)

## 按观察单位选分析

从供者、切片、视野和观测 ID 对齐表达与图像。先将坐标叠到原图，用组织轮廓和多个地标核对方向、尺度、配准与可用区域。配准不清时可做表达汇总，暂停距离和边界分析。

| 数据 | 选流程与评估图 |
| --- | --- |
| Visium 混合 spot | 每张切片先画[覆盖图](#切片覆盖图)，再按问题估计点位组成。 |
| Visium HD | **R** 用 [Seurat Visium HD](https://satijalab.org/seurat/articles/visiumhd_analysis_vignette) 的 `Load10X_Spatial` 指定 `bin.size`。**Python** 用 [SpatialData 的 visium_hd](https://spatialdata.scverse.org/projects/io/en/latest/generated/spatialdata_io.visium_hd.html) 按需选择分箱或分割数据。按 [Space Ranger 输出](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/output-overview)区分 2、8、16 µm 等分箱和[分割结果](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/segmented-outputs)。记录实际尺度，在同一区域比较相邻分辨率的覆盖图。仅有分箱时不按细胞解释。 |
| Xenium 分割 RNA 细胞 | 看[实测面板、阴性对照、细胞边界和分子归属](#xenium-标签与点图)。 |
| CODEX、IMC 成像蛋白 | 对照[像素、掩膜与表型](#codex-与-imc)。强度值不进 RNA 计数模型。 |

### 切片覆盖图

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

混合点位估计组成。先核对参考组织、类型覆盖、共同基因和计数层。缺关键类型时保留未解释信号，别强归到最近类型。已分割细胞转[标签映射](#xenium-标签与点图)。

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

## 空间域与空间变化

找组织分区时，按 [BANKSY 原文](https://pubmed.ncbi.nlm.nih.gov/38413725/)从已有表达与坐标计算邻域特征，再聚类。保留只用自身表达的对照。调整空间权重和邻域尺度后，在相同视野叠加域边界，检查组织学边界、低覆盖带及跨切片一致性。空间平滑本身不足以验证分区。

**R**　按 [BANKSY 分区](https://prabhakarlab.github.io/Banksy/articles/domain-segment.html)计算特征和分群。问单个特征是否聚集时，按片构建空间权重，按同一观测顺序传给 [spdep::moran.mc](https://r-spatial.github.io/spdep/reference/moran.mc.html) 做置换检验。

**Python**　分区看 [Banksy_py](https://github.com/prabhakarlab/Banksy_py)。空间自相关按切片和平台建图，用 [Squidpy](https://squidpy.scverse.org/en/stable/api/squidpy.gr.spatial_autocorr.html) 计算 Moran’s I 或 Geary’s C。

**混用与评估**　点位键随域标签一起传。需要复核统计量时，连同边表、归一化权重和孤立点处理一起传，保存检验方式与校正范围。结合表达图和计数深度图判断。若只在拼接边界出现，先复查配准和覆盖。两类细胞是否邻近另用[邻域检验](#切片内邻域)。

## Xenium 标签与点图

**R**　按 [Seurat 成像空间教程](https://satijalab.org/seurat/articles/seurat5_spatial_vignette_2.html)读取 Xenium 数据，用 `ImageDimPlot` 看标签和细胞位置。

**Python**　用 [SpatialData 的 xenium](https://spatialdata.scverse.org/projects/io/en/latest/generated/spatialdata_io.xenium.html) 读取所需的表、分子、图像与分割掩膜。

**混用与评估**　按 [Xenium 输出说明](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/analysis/xoa-output-understanding-outputs)对齐细胞表、面板与转录本。按切片或视野对照 `transcript_counts`、阴性对照计数与细胞面积分布。`total_counts` 含对照信号。异常区域将分子位置与核、细胞边界叠图。多边形是显示近似，精查原始归属看分割掩膜与转录本记录。

[参考标签转移](omics-catalog.md#空间映射与反卷积)使用共同实测基因，保留未知类。用独立样本的混淆表和实测标记复核，投票占比不能直接当正确概率。同一模型插补的表达不能独立验证其预测。关键标记未测就停在有依据的大类，候选与正式标签分开存。

画[标记点图](single-cell.md#标记点图)时按跨切片唯一细胞键对齐，按总计数归一化时先用完整实测基因面板算分母，再取标记。未测基因记缺测。屏蔽后的计数与原始信号分列展示。

## CODEX 与 IMC

按图像 ID 和掩膜标签关联细胞表与通道，分视野核对配准、背景和分割。若只有强度表，注明不能复核像素与边界。

**R**　用 [cytomapper](https://bioconductor.org/packages/release/bioc/vignettes/cytomapper/inst/doc/cytomapper.html) 的 `plotPixels()` 叠加原通道和掩膜，用 `plotCells()` 对照逐细胞强度或表型。图像 ID 和掩膜编号应与细胞表中的两列一致。

**Python**　单个视野中，`channel` 为二维原通道（如 uint16），`labels` 为同尺寸整数掩膜，0 为背景。`table` 只含本视野细胞，`label` 为整数，`intensity` 为同一通道的逐细胞汇总值。用 scikit-image [描边](https://scikit-image.org/docs/stable/api/skimage.segmentation.html#skimage.segmentation.mark_boundaries)并按[标签映射](https://scikit-image.org/docs/stable/api/skimage.util.html#skimage.util.map_array)还原强度。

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

**混用与评估**　按图像 ID 和掩膜编号传递强度表，保留像素尺寸和原通道名。左图看边界是否穿过高信号区域，右图看细胞汇总与原信号是否相符。真实零强度保留，缺标签先核对视野及过滤范围。已有表型可换用类别编码、离散色图和标签图例。

按批次比较强度分布与簇标记，核对表型是否集中于某张图或拼接边缘。阳性率需说明阈值来源，非零率只表示非零。研究多类型共同形成的邻域可参考 [CODEX 原始研究](https://pubmed.ncbi.nlm.nih.gov/32763154/)与[空间蛋白方法](omics-catalog.md#空间蛋白与图像)，两类邻边计数不足以定义这类结构。

## 切片内邻域

检验给定半径内两类已标注细胞是否比随机分配更常相邻。参考 [imcRtools 按图像置换标签](https://bioconductor.org/packages/release/bioc/vignettes/imcRtools/inst/doc/imcRtools.html)，这里每条无向边只计一次。需要全类型富集矩阵可用 [Squidpy](https://squidpy.scverse.org/en/stable/api/squidpy.gr.nhood_enrichment.html)。最近距离、固定某类位置、避开空洞或屏障等问题另选[空间图与零模型](omics-catalog.md#空间域与邻域)。

输入带表头的 TSV，每行一个分割细胞，列为 `donor, section, cell_id, x_um, y_um, cell_type`，分区时另加 `region`。供者和切片之间不连边。不同坐标系的视野分开运行，相邻视野合并前须配准并去重。保留其他已知类型，不为运行而强制赋型。跨语言直接交换同一份 TSV，按文本读取编号并保留前导零。

预先选定类型、半径与背景。下例中 H、E 和 10 µm 仅作演示。两端都按平面直线距离 ≤ 半径建图，固定坐标和各置换范围内的类型数。区室交界是关注对象时，先叠加轮廓与邻边核实配准和局部密度。

| 研究问题 | R 的 `mode` | Python 选项 | 图和置换范围 |
| --- | --- | --- | --- |
| 整张切片是否富集 | `"section"`（默认） | 默认 | 整片建图，片内交换全部标签 |
| 控制区室组成后是否仍富集 | `"within_region"` | `--within-region` | 整片建图，区内交换标签，保留跨区边 |
| 各区室内部是否富集 | `"by_region"` | `--by-region` | 每片每区独立建图和置换，排除跨区边 |

### R 片内邻域

在技能根目录载入 [R 脚本](../scripts/omics_spatial.R)。用 [spatstat.geom 的 closepairs](https://spatstat.r-universe.dev/spatstat.geom/doc/manual.html#closepairs) 提取邻边索引，`twice = FALSE` 去掉反向重复边，无需整张距离矩阵。

```r
source("scripts/omics_spatial.R")
edges <- spatial_pairs("cells.tsv", c("H", "E"), radius_um = 10,
                       permutations = 999, seed = 42, mode = "section",
                       out = "edges_r.tsv", diagnostic = TRUE)
```

### Python 片内邻域

在[Python 环境](../README.md#python-环境)运行[邻域脚本](../scripts/omics_spatial.py)，用 [SciPy query_pairs](https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.cKDTree.query_pairs.html) 提取同一半径内的不重复邻边。换模式用新文件名。

```sh
python scripts/omics_spatial.py cells.tsv --pair H E --radius-um 10 --permutations 999 --seed 42 --out edges.tsv --plot edges.svg
```

## 邻域诊断图

先看 `status`。输入缺失或标签未定、细胞键重复、缺少目标类型或无边时不检验。`no_variation` 表示区内标签固定（`n_draws = 0`），或实际抽样得到的目标边数始终与观察相同。此时 P 值留空。若置换有变化，即使观测到零条目标边也保留结果。

**R**　`diagnostic = TRUE` 逐个可评单元画置换直方图，红线为观测值。**Python**　`--plot edges.svg` 画各样本占比差值，即 `100 × (observed − null_mean) / n_edges` 个百分点，分母含其他类型的邻边。

两端表中都保留类型对、半径、模式和种子。`n_ge` 是置换计数不低于观测值的次数。按[随机置换加一校正](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html)，`p_upper = (n_ge + 1) / (n_draws + 1)` 只检验富集，负差值不能据此判定排斥。多类型对、多区室或多半径另做多重校正。组间推断回到独立供者，考虑切片嵌套、面积、密度和组成。邻近只能提示空间关联。

### 用公开坐标复核两端

[spatstat.data 的 amacrine](https://spatstat.r-universe.dev/spatstat.data/doc/manual.html#amacrine) 有 294 个兔视网膜细胞。原坐标的长度单位约为 662 µm，先用 `rescale` 还原到微米。用下面的表运行 Python 示例时，替换为 `retina.tsv --pair on off --radius-um 40`，其余参数相同，另取新的输出名。

```r
a <- spatstat.geom::rescale(spatstat.data::amacrine)
d <- data.frame(donor = "rabbit", section = "retina", cell_id = seq_len(a$n),
                x_um = a$x, y_um = a$y, cell_type = a$marks)
write.table(d, "retina.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
source("scripts/omics_spatial.R")
spatial_pairs("retina.tsv", c("on", "off"), 40, permutations = 999, seed = 42)
```

R 4.5.2（spatstat.geom 3.8.1、spatstat.data 3.1.9）与 Python 的观测结果和逐对直接计算一致，173 条邻边中 142 条为 on–off。两端置换均值各为 86.97、86.56。同种子未保证相同置换序列，逐次比较需共用按细胞键对齐的置换结果。这个例子只验证坐标、建图与计数流程。

## 按需扩展

[读入与分割](omics-catalog.md#空间读入与分割) · [映射方法](omics-catalog.md#空间映射与反卷积) · [空间蛋白与图像](omics-catalog.md#空间蛋白与图像)

切片覆盖图和掩膜图分别用 6 个模拟点和 3 个标签核对了坐标、计数、标签顺序、零强度与背景（AnnData 0.13.5、Matplotlib 3.11.2、scikit-image 0.26.0）。[R](../tests/test_omics_spatial.R) 和 [Python](../tests/test_omics_spatial.py) 在六点环上均得到 6 条 H–E 边，另用模拟数据按整片、区内置换和逐区建图核对了 5、5 和 7 组计数及状态。平台读入与外部模型按需另配，尚未验证真实组学切片的全流程。

### 复现既有分析

已有项目沿用原对象和算法。先核坐标单位、图像层级、面板、邻域定义和标签版本。用同一切片和观察单位对照两端输入后，再解释算法差异。
