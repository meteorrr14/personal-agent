# 组学专题分析

先定观察单位和独立重复。复现沿用原始对象、版本与算法。选择一步进入 R 或 Python 实作，传递键、单位、方向和缺测含义。未标明实测的示例按官方文档使用，项目结论另验。

## 选方法

- **方向与谱系**　[拟时序和分支](signals.md#轨迹与谱系)需要根依据与可达性。跨方法在同一分支按唯一细胞键比排序。轨迹不证实克隆关系。
- **调控与通讯**　无符号集合看[活性](signals.md#基因集活性)，有方向看[调控因子](signals.md#有方向的转录因子活性)。[细胞间关联](signals.md#细胞间表达关联)逐样本记录候选、基因覆盖和未测原因。表达关联不能证明信号传递。
- **多组学**　同细胞 RNA＋蛋白看[联合邻居](modalities.md#同细胞-rna-与蛋白)，同一批样本的两张矩阵看[留出预测](modalities.md#同一样本的两种组学)。[独立 ATAC](modalities.md#独立-scatac)统一峰和变换公式。[VDJ](modalities.md#免疫受体的配对分母)区分单链、单对、多链、未测。
- **差异分析**　[bulk RNA](differential.md#bulk-转录)用原始整数计数，[蛋白](differential.md#蛋白丰度)核丰度尺度、缺测和完整对。细胞类型内先做[pseudobulk](pseudobulk.md)。同一供者两条件不能按独立样本检验。
- **统计与建模**　按[独立个体分折](statistics.md#统计与建模)，测试集不参与预处理拟合和调参。[图模型](statistics.md#异质图对照)对照边与特征来源。[排名](research.md#固定候选池比较排名)固定候选池。
- **交接**　按 ID 传[稀疏矩阵](exchange.md)，核对轴顺序和总量。基础 Python `omics` 做常规步骤，CellTypist、Milo、LIANA+、BANKSY 和 Scirpy 用 `omics-extra`。需要配置才看[运行环境](environment.md)。

其他入口　[单细胞](single-cell.md) · [空间](spatial.md) · [本地富集](databases.md#候选列表与本地富集) · [更多方法](omics-catalog.md)。
