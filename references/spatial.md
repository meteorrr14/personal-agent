# 空间组学分析

[平台与观察单位](#按观察单位选分析) · [覆盖图](mapping.md#切片覆盖图) · [映射与反卷积](mapping.md#空间映射与反卷积) · [空间域与空间变化](domains.md#空间域与空间变化) · [单片空间自相关](domains.md#单片空间自相关) · [Xenium](imaging.md#xenium-标签与点图) · [CODEX 与 IMC](imaging.md#codex-与-imc) · [切片内邻域](imaging.md#切片内邻域) · [邻域诊断图](imaging.md#邻域诊断图) · [其他方法](#按需扩展) · [复现](#复现既有分析)

## 按观察单位选分析

从供者、切片、视野和观测 ID 对齐表达与图像。先将坐标叠到原图，用组织轮廓和多个地标核对方向、尺度、配准与可用区域。配准不清时可做表达汇总，暂停距离和边界分析。

| 数据 | 选流程与评估图 |
| --- | --- |
| Visium 混合 spot | 每张切片先画[覆盖图](mapping.md#切片覆盖图)，再按问题估计点位组成。 |
| Visium HD | **R** 用 [Seurat Visium HD](https://satijalab.org/seurat/articles/visiumhd_analysis_vignette) 的 `Load10X_Spatial` 指定 `bin.size`。**Python** 用 [SpatialData 的 visium_hd](https://spatialdata.scverse.org/projects/io/en/latest/generated/spatialdata_io.visium_hd.html) 按需选择分箱或分割数据。按 [Space Ranger 输出](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/output-overview)区分 2、8、16 µm 等分箱和[分割结果](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/segmented-outputs)。记录实际尺度，在同一区域比较相邻分辨率的覆盖图。仅有分箱时不按细胞解释。 |
| Xenium 分割 RNA 细胞 | 看[实测面板、阴性对照、细胞边界和分子归属](imaging.md#xenium-标签与点图)。 |
| CODEX、IMC 成像蛋白 | 对照[像素、掩膜与表型](imaging.md#codex-与-imc)。强度值不进 RNA 计数模型。 |

## 选分析

- 混合点位查[参考映射与反卷积](mapping.md#空间映射与反卷积)。核对参考覆盖、类型数假设、权重方向与总和，分清比例与丰度。
- 问区域看[无空间基线和邻域权重](domains.md#空间域与空间变化)，问某个量是否聚集查[单片自相关](domains.md#单片空间自相关)。比较尺度时一起报告孤立点与连通分量。
- 问两类细胞是否靠近看[片内邻域](imaging.md#切片内邻域)。固定坐标单位、组织区域、边界和置换范围，不能跨片连边。邻近不等于通讯。跨供者结论按独立样本复核。

## 按需扩展

[读入与分割](omics-catalog.md#空间读入与分割) · [映射方法](omics-catalog.md#空间映射与反卷积) · [空间蛋白与图像](omics-catalog.md#空间蛋白与图像)

[R](../tests/test_omics_spatial.R) 和 [Python](../tests/test_omics_spatial.py) 已用模拟数据核过建图、计数与状态。尚未验证真实组织的全流程。

### 复现既有分析

已有项目沿用原对象和算法。先核坐标单位、图像层级、面板、邻域定义和标签版本。用同一切片和观察单位对照两端输入后，再解释算法差异。
