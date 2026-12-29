# 成像与邻域

## Xenium 标签与点图

在[空间读取环境](environment.md#空间数据读取)用 [SpatialData 的 xenium](https://spatialdata.scverse.org/projects/io/en/latest/generated/spatialdata_io.xenium.html) 读取所需数据。若只核对细胞表达与质心，可跳过分子、图像和分割掩膜。

```python
from spatialdata_io import xenium
x = xenium("outs", cells_as_circles=True, cells_boundaries=False, nucleus_boundaries=False,
           cells_labels=False, nucleus_labels=False, transcripts=False,
           morphology_mip=False, morphology_focus=False, aligned_images=False)
cells = x.tables["table"]
print(cells.shape, cells.obs_names[:3], cells.obsm["spatial"][:3])
```

这里的质心坐标单位为 µm。叠加到掩膜像素前按该图层的坐标变换对齐。圆由质心和面积生成，不能用来判断真实边界或接触。需要复核分割时换用实测掩膜和分子坐标。

**评估**　按 [Xenium 输出说明](https://www.10xgenomics.com/support/software/xenium-onboard-analysis/latest/analysis/xoa-output-understanding-outputs)对齐细胞表、面板与转录本。按切片或视野对照 `transcript_counts`、阴性对照计数与细胞面积分布。`total_counts` 含对照信号。异常区域将分子位置与核、细胞边界叠图。多边形是显示近似，精查原始归属看分割掩膜与转录本记录。

[参考标签转移](omics-catalog.md#空间映射与反卷积)使用共同实测基因，保留未知类。用独立样本的混淆表和实测标记复核，投票占比不能直接当正确概率。同一模型插补的表达不能独立验证其预测。关键标记未测就停在有依据的大类，候选与正式标签分开存。

画[标记点图](cell-labels.md#标记点图)时按跨切片唯一细胞键对齐，按总计数归一化时先用完整实测基因面板算分母，再取标记。未测基因记缺测。屏蔽后的计数与原始信号分列展示。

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

**评估**　按图像 ID 和掩膜编号传递强度表，保留像素尺寸和原通道名。左图看边界是否穿过高信号区域，右图看细胞汇总与原信号是否相符。真实零强度保留，缺标签先核对视野及过滤范围。已有表型可换用类别编码、离散色图和标签图例。

按批次比较强度分布与簇标记，核对表型是否集中于某张图或拼接边缘。阳性率需说明阈值来源，非零率只表示非零。研究多类型共同形成的邻域可参考 [CODEX 原始研究](https://pubmed.ncbi.nlm.nih.gov/32763154/)与[空间蛋白方法](omics-catalog.md#空间蛋白与图像)，两类邻边计数不足以定义这类结构。

## 切片内邻域

检验给定半径内两类已标注细胞是否比随机分配更常相邻。参考 [imcRtools 按图像置换标签](https://bioconductor.org/packages/release/bioc/vignettes/imcRtools/inst/doc/imcRtools.html)，这里每条无向边只计一次。需要全类型富集矩阵可用 [Squidpy](https://squidpy.scverse.org/en/stable/api/squidpy.gr.nhood_enrichment.html)。最近距离、固定某类位置、避开空洞或屏障等问题另选[空间图与零模型](omics-catalog.md#空间域与邻域)。

输入带表头的 TSV，每行一个分割细胞，列为 `donor, section, cell_id, x_um, y_um, cell_type`，分区时另加 `region`。供者和切片之间不连边。不同坐标系的视野分开运行，相邻视野合并前须配准并去重。保留其他已知类型，不为运行而强制赋型。按文本读取编号并保留前导零。

预先选定类型、半径与背景。下例中 H、E 和 10 µm 仅作演示。按平面直线距离 ≤ 半径建图，固定坐标和各置换范围内的类型数。区室交界是关注对象时，先叠加轮廓与邻边核实配准和局部密度。

| 研究问题 | Python 选项 | 图和置换范围 |
| --- | --- | --- |
| 整张切片是否富集 | 默认 | 整片建图，片内交换全部标签 |
| 控制区室组成后是否仍富集 | `--within-region` | 整片建图，区内交换标签，保留跨区边 |
| 各区室内部是否富集 | `--by-region` | 每片每区独立建图和置换，排除跨区边 |

### Python 片内邻域

在[课题目录](environment.md#从课题目录运行)运行[邻域脚本](../scripts/omics_spatial.py)，用 [SciPy query_pairs](https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.cKDTree.query_pairs.html) 提取同一半径内的不重复邻边。换模式用新文件名。

```powershell
& $py -X utf8 "$skill/scripts/omics_spatial.py" cells.tsv --pair H E --radius-um 10 --permutations 999 --seed 42 --out edges.tsv --plot edges.svg
```

## 邻域诊断图

先看 `status`。输入缺失或标签未定、细胞键重复、缺少目标类型或无边时不检验。`no_variation` 表示区内标签固定（`n_draws = 0`），或实际抽样得到的目标边数始终与观察相同。此时 P 值留空。若置换有变化，即使观测到零条目标边也保留结果。

`--plot edges.svg` 或[从结果表重画](figures.md#重画诊断图)各样本占比差值，即 `100 × (observed − null_mean) / n_edges` 个百分点，分母含其他类型的邻边。

表中保留类型对、半径、模式和种子。`n_ge` 是置换计数不低于观测值的次数。按[随机置换加一校正](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.permutation_test.html)，`p_upper = (n_ge + 1) / (n_draws + 1)` 只检验富集，负差值不能据此判定排斥。多类型对、多区室或多半径另做多重校正。组间推断回到独立供者，考虑切片嵌套、面积、密度和组成。邻近只能提示空间关联。

### 用公开坐标复核

[spatstat.data 的 amacrine](https://spatstat.r-universe.dev/spatstat.data/doc/manual.html#amacrine) 有 294 个兔视网膜细胞。原坐标的长度单位约为 662 µm，先将坐标乘以相应换算系数，以微米储存为上面的 TSV。运行时，替换为 `retina.tsv --pair on off --radius-um 40`，其余参数相同，另取新的输出名。

该示例实测 173 条邻边中有 142 条为 on–off，与逐对直接计算一致。置换均值为 86.56。这里只验证坐标、建图与计数流程。
