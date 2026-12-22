# 单细胞分析

先看要解释的是细胞身份、相对丰度、同类细胞表达还是模型表现，按问题选一节。只有 bulk 矩阵时从样本设计开始，蛋白丰度或低维表示不能交给 RNA 计数工具。只讲方法或补课时走[实作教学](knowledge.md#组学实作与知识库)。

## 接手数据与质控

按物种、组织、技术平台和捕获文库查样本表。分清供者或动物、混样池、取样条件、文库、细胞条码。跨文库条码可重复，先对齐唯一细胞键。无法拆分的混样池只保留池级信息。跨研究合并前确认编码相同的供者是否同一人。

有已审定的队列、质控索引和表示模型就沿用。新数据逐文库看计数、特征数、线粒体比例可评性和双细胞证据，结合分选和细胞类型判断异常。记录去留依据及每组损失，按项目规则区分主分析和待复核细胞。不能为了凑细胞数把待复核群混回主分析。

追查全基因计数的生成步骤和基因 ID。`.raw` 是保存时的快照，名称或整数外观不能证明来自原始计数。核对转换前后的细胞、基因、层和总量。展示用的 log 表达、只含 HVG 的矩阵、整合嵌入各有用途。先按队列查年龄或处理与批次的交叉覆盖，完全混杂时只能描述联合差异。整合前后同时看共享类型是否对齐和稀有群是否保留。

## 注释与标记

先以未整合的表达核对谱系，再细分亚型。分开保存作者标签、参考预测、身份、状态和待核原因。用支持标记和备选身份的标记相互对照，分清同细胞共现、簇内混合和环境背景。证据只支持上级类型时就停在那一级。

在技能根目录，用装有 AnnData 的 Python 运行。Windows 本机可用 `$env:LOCALAPPDATA\PersonalAgent\omics\Scripts\python.exe`，示例用 `python` 代指该解释器。下例列名和人源基因仅示意。标记与汇总可独立使用，每次输出到新的分析目录。

```sh
python scripts/omics_markers.py cells.h5ad --unit donor --cluster cluster --layer counts --positive CD3D TRAC --competing CD79A MS4A1 --out markers.tsv
```

[标记脚本](../scripts/omics_markers.py)按 `var_names` 精确匹配。每个单位内对比该簇和其余簇，`fraction_in/out` 为实测细胞中检出比例，分母看 `measured_in/out`。没有同单位对照或基因缺测时为 `NA`。先分物种和面板，合并时填的零无法识别为未测。需同供者同条件对照时先分条件。这里没有做自动注释、显著性检验或删细胞。

需要 DotPlot 时，先对齐细胞键，注明点大小的检出分母、颜色的表达层和缩放方向。可参考 [Seurat DotPlot](https://github.com/ning2978/codex-omics-skills/tree/main/skills/render-scrna-dotplot) 的数值定义，沿用[现有图稿](research.md#稿件与图)的可编辑格式。

## 组成与表达

比较组成先定母群，保留每个独立单位的分子与分母。完整取样且有分母但没见目标类型，组成可记零，该类型表达缺测。只有筛过的目标群时不能推全组织比例。

比较同一类型的条件差异，用审定细胞的全基因原始计数。横断面示例中每位供者只属于一个组。

```sh
python scripts/omics_pseudobulk.py cells.h5ad --by donor cell_type --metadata condition --layer counts --outdir pb
```

[汇总脚本](../scripts/omics_pseudobulk.py)将计数按基因求和，`counts.csv` 的列逐一对应 `samples.csv` 的 `pseudobulk_id`。核对 `n_cells`、总计数及未覆盖的组。只在确认 X 就是计数时改用 `--use-x`。整份对象需放入内存，大型图谱用项目已有的分块读取流程。配对或纵向设计把条件、时间点等加入 `--by`，模型保留个体配对。多物种分别分析，再按[同源映射](science.md#查基因与证据)对照效应方向。

汇总完成后先数每类细胞的独立个体，检查设计能否分离目标效应及残差自由度。配对条件可用 `~ donor + condition`，个体内恒定的年龄组不能再和个体固定效应同时估计。缺重复时只做描述。再按适用模型检验，报告效应、区间和多重校正。进入[富集](science.md#候选列表与本地富集)时沿用该对比可入选的基因。大类变化可能来自亚型组成，必要时在相同阶段内重比。

## 按需扩展

下表给出选择依据。查具体入口时用[组学方法目录](omics-catalog.md)，包括暂未使用的分析。首次使用先查输入是否满足，拿已知例子核对会影响解释的结果，再按[实际验证范围](improvement.md#验证)记录。

| 问题 | 选用条件与核对重点 |
| --- | --- |
| [批次整合](https://github.com/GPTomics/bioSkills/tree/main/single-cell/batch-integration)与 [scVI](https://github.com/K-Dense-AI/scientific-agent-skills/tree/main/skills/scvi-tools) | 有共同细胞群再做方法对照。若评估新供者，按供者留出，避免参考泄漏 |
| [差异丰度](https://github.com/GPTomics/bioSkills/tree/main/single-cell/differential-abundance)与 [PyDESeq2](https://github.com/K-Dense-AI/scientific-agent-skills/tree/main/skills/pydeseq2) | 分开丰度和计数模型。传入 DE 前核对矩阵方向、样本顺序、对比方向与可估计性 |
| [轨迹、调控网络、通讯及 VDJ](https://github.com/ning2978/codex-omics-skills/tree/main/skills/single-cell/python) | 分别核对起点与方向依据、基因覆盖、细胞组成及条码配对。拟时序、推断调控和通讯分数均需独立验证 |
| [scATAC、多模态、谱系与其他单细胞专题](https://github.com/GPTomics/bioSkills/tree/main/single-cell) | 从各自的测量单位与可配对样本出发。先核实版本和数据对应关系，再选择模型 |
