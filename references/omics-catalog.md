# 组学方法目录

按问题、输入或工具名搜对应小节，如 `recall("科研工作流", "CellRank")`。查全时看原表。

[单细胞读入与质控](#单细胞读入与质控) · [聚类与注释](#聚类与注释) · [丰度与表达](#丰度与表达) · [轨迹与谱系](#轨迹与谱系) · [调控与通讯](#调控与通讯) · [多模态与专题](#多模态与专题) · [空间读入与分割](#空间读入与分割) · [空间映射与反卷积](#空间映射与反卷积) · [空间域与邻域](#空间域与邻域) · [空间蛋白与图像](#空间蛋白与图像)

[遗传与基因组](#遗传与基因组) · [蛋白与代谢](#蛋白与代谢) · [其他数据与网络](#其他数据与网络) · [统计与建模](#统计与建模) · [数据管理](#数据管理) · [环境与辅助](#环境与辅助) · [其他专题](#其他专题)

## 怎样看状态

从[任务目录](../README.md#数据分析)或本表的研究问题、输入和工具名定位一行。按[现成实现](environment.md#复用现成实现)选可用代码，[按键衔接](../README.md#步骤衔接)。上游语言照原作者标注。

[单细胞](single-cell.md)、[空间组学](spatial.md)实测见[验证记录](../README.md#工具与验证)。[切片内邻域](imaging.md#切片内邻域)采用对称双类型置换，区别于 Ning 的固定锚点。其他专题见[运行指南](omics-analysis.md)。

[数据库联查与本地 ORA](databases.md#候选列表与本地富集)已有本机入口，GSEA、GSVA 另选工具。首次使用核依赖，按已知样例确认[验证范围](improvement.md#验证)。

**146 条备查来源**　Ning 59、GPTomics 29（已归档，单细胞 17、空间 12）、K-Dense 58。68 条带脚本、29 条带示例、49 条为指南。已核对 146 个固定版本的指南入口。

Ning 原有 44 项中，38 项沿用 [b3d886b](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills)。[8688e75](https://github.com/ning2978/codex-omics-skills/commit/8688e758f604561fffe9956f11cc6d5d5f4b42d2) 更新了技能分类、标记注释、子聚类、pySCENIC、单细胞与 Xenium 点图共 6 项，新增绘图 8 项、Xenium 4 项，以及 T 细胞注释、CODEX 蛋白聚类和 scTenifoldKnk 各 1 项。已将判断方法写入[单细胞注释](cell-labels.md#注释与标记)、[按需扩展](single-cell.md#按需扩展)、[调控分析选型](signals.md#调控与通讯)与 [Xenium 标签和点图](imaging.md#xenium-标签与点图)。新版上游脚本未在本机实测。

“脚本”和“示例”指上游 `scripts/` 或 `examples/` 中有代码，可能只做输入检查。“指南”也可能含调用示例。未标本机实测的仍待验证。按该版实际文件判断，例如 [K-Dense 汇总脚本](https://github.com/K-Dense-AI/scientific-agent-skills/blob/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scanpy/scripts/pseudobulk.py) 依赖同目录的 `_common.py`，本包已有[按供者汇总](pseudobulk.md#python-汇总)。[statsmodels 指南](https://github.com/K-Dense-AI/scientific-agent-skills/blob/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/statsmodels/SKILL.md)则可直接接[库中的模型比较](omics-analysis.md#独立组的时间变化)。

## 单细胞读入与质控

[条码与背景](qc.md#条码判定与环境-rna) · [判别双细胞](qc.md#双细胞与异常标记) · [复核样本损失](qc.md#复核已有决定)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 单细胞流程 | 衔接 scRNA/snRNA 质控、聚类、注释和组间比较 | 原始计数或上游结果及样本设计 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/workflow/workflow-sc-analysis) |
| 单细胞数据读写 | 读写 10x 数据，转换 AnnData、Seurat 与 SCE 对象 | 需核对矩阵方向、基因标识和各计数层 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/data-io) |
| 单细胞格式转换 | 把 H5AD 稀疏计数和元数据转给 Seurat 或 RCTD | 计数层、唯一细胞键和基因标识 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/shared/h5ad-to-r-bridge) |
| 单细胞样本拆分 | 用 HTODemux 或 HashSolo 识别样本来源及跨样本双细胞 | 需标签计数、细胞条码和样本对应表 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/hashing-demultiplexing) |
| 单细胞质控 | 按捕获文库检查细胞质量、双细胞与环境 RNA | 原始计数、捕获批次和物种信息 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/python/sc-preprocessing-qc) |
| 单细胞双细胞识别 | 用 Scrublet 或 scDblFinder 标记疑似多细胞液滴 | 需保留捕获批次和原始计数，整合前评估 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/doublet-detection) |
| 单细胞预处理 | 用 Scanpy 或 Seurat 做质控、归一化和高变基因筛选 | 需逐样本原始计数，先核实组织与平台 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/preprocessing) |
| 组学数据 | 整理 AnnData 的 X、raw、layers，读写 H5AD 和 Zarr | 细胞×基因矩阵及行列注释 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/anndata) |
| 单细胞 | 用 Scanpy 做 scRNA-seq 质控、聚类、标记与 pseudobulk 汇总 | AnnData、原始计数及供者分组 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scanpy) |
| 单细胞 cellxgene-census | 按供者、组织或细胞类型提取 CELLxGENE 单细胞及空间数据 | 指定公开数据版本，需 Linux 或 macOS | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/cellxgene-census) |

## 聚类与注释

[固定近邻图比较分辨率](cell-map.md#分辨率敏感性) · [批次与同类邻居](cell-map.md#同类邻居与跨批次邻居) · [注释方法评估](cell-labels.md#注释方法评估)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 单细胞聚类 | 选高变基因、评估整合效果，做 Leiden 聚类和 UMAP | 质控后计数、批次信息和未整合对照 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/python/sc-integration-clustering) |
| 单细胞批次整合 | 比较 Harmony、scVI 与 BBKNN 的去批次效果及生物信号保留 | 需批次与分组信息，先排查完全混杂 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/batch-integration) |
| 单细胞聚类 | 用 Leiden 或 Louvain 比较近邻图分群及分辨率稳定性 | 需质控后的表达矩阵或低维表示 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/clustering) |
| 单细胞子聚类 | 重新聚类后逐轮复核谱系、混合信号与细胞去留依据 | 原始计数、各轮保留的细胞与簇成员、供者归属 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/single-cell/python/sc-subcluster-analysis) |
| 细胞注释与 marker | 比较同细胞共表达、竞争标记与跨供者支持，区分身份、亚型和状态 | 未整合表达、实测基因、簇成员及样本归属 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/single-cell/python/sc-marker-annotation) |
| 细胞注释 | 复核 CD4、CD8 和 γδ T 细胞的身份、亚型与功能状态 | 单细胞或细胞分辨率空间表达、实测面板及簇标签 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/t-cell-annotation) |
| 单细胞参考注释 | 用 CellTypist、SingleR 或 Azimuth 转移标签并评估置信度 | 需匹配的参考图谱或模型，允许未知类型 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/cell-annotation) |
| 单细胞标记注释 | 用 Scanpy 或 Seurat 排序簇标记，辅助人工判读细胞类型 | 需表达与簇标签，簇标记不代表组间效应 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/markers-annotation) |
| 单细胞绘图 | 用 Seurat DotPlot 画表达和检出率，合并亚群后按细胞重算 | H5AD 计数、分组映射和实测标记清单 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-scrna-dotplot) |
| 单细胞绘图 | 按分类标签与指定配色绘制 UMAP 散点图 | 已有二维坐标和对应细胞标签 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-umap) |
| 标记绘图 | 按基因与亚群分块绘制标记气泡图 | 已按相应平台计算的缩放表达值与阳性百分比 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-marker-dotplot) |
| 表达绘图 | 按基因程序与亚群顺序绘制表达热图 | 已完成转换的表达汇总长表与分组顺序 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-expression-heatmap) |
| 单细胞 scvi-tools | 用 scVI 校正批次、scANVI 注释、totalVI 或 MultiVI 整合模态 | 原始计数、批次及 CITE-seq 或 RNA/ATAC 对应信息 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scvi-tools) |
| 降维与聚类 umap-learn | 用 UMAP 或 DensMAP 比较高维数据的低维表示 | 特征矩阵及适用的距离度量 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/umap-learn) |

## 丰度与表达

[组成与单细胞汇总](cell-groups.md#组成与表达) · [Milo 邻域差异丰度](cell-groups.md#邻域差异丰度) · [bulk 计数差异与诊断图](differential.md#bulk-转录) · [本地 ORA](databases.md#候选列表与本地富集) · [多名单与通路去冗余](databases.md#多名单与通路去冗余)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 单细胞统计 | 按供者做 edgeR pseudobulk 差异分析和细胞比例比较 | 原始计数和分组设计，推断需独立重复 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/python/sc-sample-level-comparison) |
| 细胞比例与差异丰度 | 用 Milo 比较局部丰度，或用 scCODA 比较细胞组成 | 需独立生物学重复和可比的母群分母 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/differential-abundance) |
| 组成绘图 | 用连线堆叠柱图展示各组的类别构成 | 同一组类别的计数或比例，连线不代表细胞迁移 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-connected-stacked-bar) |
| 转录组 bulk-rnaseq | 整理 bulk RNA-seq 定量结果，构建基因计数表 | FASTQ 或 Salmon、STAR、featureCounts 输出 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/bulk-rnaseq) |
| 转录组 | 用 PyDESeq2 做差异表达、组间对比和 FDR 校正 | 原始计数、样本设计及生物学重复 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/pydeseq2) |
| 功能富集 pathway-enrichment | 做 GO、KEGG、Reactome 富集（ORA、GSEA）及 ssGSEA、GSVA 评分 | 基因集及适当背景、排名或表达矩阵 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/pathway-enrichment) |
| 功能富集 | 用 gget 关联基因注释、富集结果及参考表达数据 | 公开基因标识、物种与参考库 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/gget) |
| 富集绘图 | 按组别和数据库绘制通路富集条形图 | 已有通路结果、命中基因数及 FDR | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-enrichment) |

## 轨迹与谱系

[判断连通性、起点和方向证据](signals.md#轨迹与谱系) · [比较分支内排序](signals.md#分支内排序比较)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 单细胞轨迹推断 | 用 PAGA、Slingshot 或 CellRank 估计轨迹和命运概率 | 需连续状态与方向依据，拟时序不等于谱系 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/trajectory-inference) |
| 单细胞轨迹 | 用 R 的 Monocle2 构建轨迹并复核拟时序起点 | Seurat 对象、目标细胞与起点依据 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/r/sc-r-monocle2-analysis) |
| RNA 速度与轨迹 | 用 scVelo、PAGA 或 CellRank 评估分化方向与命运倾向 | 细胞图或转移模型，速度分析需剪接计数 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/python/sc-velocity-paga-cellrank-analysis) |
| RNA 速度绘图 | 将 TFvelo 或 RNA velocity 速度场画成亚群流线图 | 已拟合的速度场和对应 UMAP 坐标 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-velocity-streamlines) |
| 单细胞 | 用 scVelo 估计 RNA velocity 和相对潜在时间 | 对应的已剪接和未剪接 RNA 计数 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scvelo) |
| 谱系与克隆追踪 | 用 Cassiopeia 或 CoSpar 分析克隆关系与细胞状态 | 需已有谱系条码或可追踪的体细胞变异 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/lineage-tracing) |

## 调控与通讯

[无符号基因集](signals.md#基因集活性) · [带方向的调控边](signals.md#有方向的转录因子活性) · [按样本查通讯候选](signals.md#细胞间表达关联)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 单细胞调控 | 用 pySCENIC 推断 regulon 或复核已有 AUCell 活性，区分抽样试跑和全量推断 | 新推断需计数、物种匹配的转录因子和基序库，复核需细胞键和结果来源 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/single-cell/python/sc-pyscenic-regulon-analysis) |
| 单细胞虚拟敲除 | 用 scTenifoldKnk 预测指定细胞群内单基因敲除的网络效应 | H5AD 计数层、样本和细胞选择、单个目标基因及标识映射 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/single-cell/r/sc-sctenifoldknk) |
| 调控网络 arboreto | 用 GRNBoost2 或 GENIE3 排序候选转录因子与靶基因关联 | 表达矩阵与转录因子列表 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/arboreto) |
| 单细胞通讯 | 用 CellChat、CellPhoneDB、LIANA 或 NicheNet 评估通讯候选 | 表达、细胞类型及物种匹配的配体受体库 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/python/sc-cell-communication) |
| 单细胞通讯 | 用 LIANA、CellChat 或 NicheNet 评估配体与受体联系 | 需表达矩阵和分群，表达关联仅提示候选 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/cell-communication) |
| 单细胞代谢通讯 | 用 MEBOCOST 评估细胞间代谢物介导的候选联系 | 需分群表达数据，推断有别于实测代谢物 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/metabolite-communication) |

## 多模态与专题

[同细胞与独立测量](modalities.md#多模态与专题) · [ATAC 与深度](modalities.md#独立-scatac) · [免疫受体配对](modalities.md#免疫受体的配对分母) · [同样本的跨组学预测](modalities.md#同一样本的两种组学)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 免疫组库 V(D)J | 关联 TCR/BCR 与转录组，评估克隆扩增和多样性 | VDJ 记录、样本信息与可对齐的细胞键 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/single-cell/python/sc-multiomics-tcr-vdj-analysis) |
| scATAC-seq | 用 Signac 或 ArchR 分析可及峰及 LSI 表示 | 需片段或峰计数矩阵及参考基因组版本 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/scatac-analysis) |
| 单细胞多模态整合 | 用 WNN、totalVI 或 MultiVI 联合 RNA 与蛋白或 ATAC | 须区分同细胞配对、部分配对和非配对 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/multimodal-integration) |
| Perturb-seq | 用 Mixscape 或 SCEPTRE 评估已有扰动数据的表达差异 | 需已标注的扰动与对照数据及重复信息 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/perturb-seq) |
| 单细胞 CNV | 用 inferCNV 或 copyKAT 推断大片段拷贝数异常 | 需肿瘤单细胞表达与基因位置，核实正常参照 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/single-cell/cnv-inference) |
| 功能基因组 | 用 MAGeCK 评估已有 CRISPR 筛选数据的重复一致性和基因效应 | 已有向导计数矩阵及样本对比设计 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/mageck) |

## 空间读入与分割

[确定观察单位](spatial.md#按观察单位选分析) · [查坐标方向与覆盖](mapping.md#切片覆盖图)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 空间流程 | 按平台与分辨率选择空间组学分析步骤和交接材料 | 平台、空间单位和已有分析产物 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/shared/workflow-st-analysis) |
| 空间数据读写 | 将 Visium 或 Xenium 数据读入 AnnData 或 SpatialData | 需平台输出，核对图像、坐标系与单位 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-data-io) |
| Visium 数据准备 | 将 Visium 原始数据或 Seurat 空间对象整理为 H5AD | 点位计数、条码与对应空间坐标 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/low-resolution/visium-spot/st-data-preparation) |
| 空间预处理 | 用 Squidpy 或 Scanpy 做空间质控、过滤和归一化 | 需平台与组织覆盖信息，区分细胞和测点 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-preprocessing) |
| 高分辨率空间分箱 | 对 Visium HD、Stereo-seq 小单元分箱或按分割边界聚合 | 需亚细胞坐标和计数，关注稀疏与混合 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/high-resolution-binning) |
| Visium HD 质控 | 按分箱检查计数质量，比较阈值对组织覆盖的影响 | 分箱计数矩阵和空间坐标表 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/visium-hd/visiumhd-qc-analysis) |
| 空间图像分析 | 用 Cellpose、StarDist 或 Baysor 分割细胞或细胞核 | 需组织图像或分子坐标，核对分割边界 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/image-analysis) |
| Xenium 质控 | 逐区域核查已分割细胞的计数与合并质量，不重做分割 | 各区域已有 H5AD 和细胞、基因标识 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/xenium/xenium-roi-h5ad-qc-segmentation) |
| Xenium 质控 | 复核疑似其他谱系的基因信号，在独立计数层评估屏蔽影响 | 细胞分群、原始计数和经确认的基因清单，保留原层 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/xenium-foreign-gene-mask) |
| Xenium 分割检查 | 检查并绘制已有细胞与细胞核的多边形边界 | Xenium 细胞表和边界文件 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/xenium/xenium-segmentation-new) |
| Xenium 重分割 | 评估重分割或转录本重新归属方案，核查试跑输入 | 原始图像或转录本坐标及明确的重分割需求 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/xenium/xenium-resegmentation) |
| Xenium 空间绘图 | 裁剪各区域 DAPI 图像并叠加指定细胞标签 | 核染图像、区域范围和匹配的细胞坐标 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/xenium/xenium-roi-dapi-overlays) |
| Xenium Explorer | 整理可导入 Explorer 的原始输出文件包 | 原始实验目录、入口文件及其引用的相对路径 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/xenium-explorer-package) |
| Xenium Explorer | 将细胞类型或聚类标签导出为带配色的分组 CSV | 可与原始细胞条形码对齐的标签及颜色映射 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/xenium-explorer-cell-groups) |

## 空间映射与反卷积

[选参考和估计量](mapping.md#空间映射与反卷积)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 空间反卷积 | 用 cell2location 或 RCTD 估计混合测点的细胞组成 | 需混合测点计数及覆盖目标类型的参考 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-deconvolution) |
| 空间流程 | 规划、启动、跟踪反卷积任务并核对完成状态 | 已选方法、输入数据和运行环境 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/shared/workflow-deconvolution-run) |
| Visium 空间反卷积 | 用 cell2location 估计参考表达特征和各点细胞丰度 | 已注释单细胞参考与空间原始计数 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/low-resolution/visium-spot/algorithm-cell2location) |
| Visium 空间反卷积 | 用 RCTD 估计各空间点位的细胞类型组成 | 参考计数与类型、点位计数和坐标 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/low-resolution/visium-spot/algorithm-rctd) |
| Visium 空间绘图 | 汇总 cell2location 细胞丰度并绘制空间分布图 | 已有模型输出 spatial.h5ad | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/low-resolution/visium-spot/cell2location-result-visualization) |
| 空间映射 | 用 Tangram 将单细胞或细胞群投射至组织空间 | 单细胞参考、空间表达和共同实测基因 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/shared/algorithm-tangram) |
| Xenium 空间注释 | 核查单细胞标签向 Xenium 转移的投票、校准和未知类 | 已注释参考与分割细胞的共同实测基因 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/xenium/xenium-scrna-label-transfer) |
| Visium 空间注释 | 结合标记、组织结构与反卷积结果解释点位生态位 | Visium 表达、空间分群和组织依据 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/low-resolution/visium-spot/visium-spot-niche-annotation) |
| 空间多组学整合 | 用 WNN 联合同位测量，或用 PASTE 对齐相邻切片 | 须区分同点测量和相邻切片，核对配准 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-multiomics) |

## 空间域与邻域

[空间域与权重](domains.md#比较空间权重) · [Moran’s I](domains.md#单片空间自相关) · [片内邻域置换](imaging.md#切片内邻域)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 空间区域识别 | 用 BANKSY、BayesSpace 或 GraphST 识别连贯组织区域 | 需表达与空间位置，区域可含多种细胞 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-domains) |
| Visium HD 邻域 | 用 BANKSY 或 Squidpy 评估空间分区与邻域富集 | 有坐标、分箱尺度和样本归属的表达数据 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/visium-hd/visiumhd-spatial-domain-neighborhood) |
| 空间域与生态位 | 用 CellCharter 聚合图邻域特征并划分空间生态位 | 有空间坐标、样本标识和特征的细胞或点位 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/shared/algorithm-cellcharter) |
| Xenium 空间区域 | 划定肿瘤边界，计算细胞到边界的有符号距离并划分界面区 | 已分割细胞的注释、空间坐标和区域归属 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/spatial/high-resolution/xenium/xenium-tumor-boundary) |
| 空间邻域 | 用 Squidpy 比较固定半径、近邻和 Delaunay 建图 | 需物理坐标及切片编号，明确节点单位 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-neighbors) |
| 空间邻域 | 用 Squidpy 分析 Visium 锚点与相邻点的组成关系 | 空间邻接图、锚点定义及点位特征 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/low-resolution/visium-spot/visium-spot-squidpy-proximity) |
| Xenium 空间邻域 | 按 SCIMAP 思路分析表型邻域 RCN 和 NMF 组成模式 | 坐标、表型、区域及中心与邻居候选细胞 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/xenium/xenium-scimap-neighborhood-analysis) |
| Xenium 空间邻域 | 在既有 RCN/CN 内比较锚点到各表型的最近距离 | 邻域标签、锚点表型与同一区域坐标 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/xenium/xenium-rcn-anchor-nearest-cell-analysis) |
| 空间邻域绘图 | 绘制各 RCN 内邻居表型的富集倍数热图 | 观测值与期望值之比，或邻域分配、逐中心计数与同一区域背景 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-rcn-enrichment-heatmap) |
| 空间零模型 | 固定锚点，分区域置换细胞标签以检验邻近或共现 | 点位、区域边界和标签，不替代组间检验 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/shared/spatial-null-model) |
| 空间统计 | 用 Moran’s I、Geary’s C 或 SPARK-X 检验空间表达模式 | 需坐标和表达，明确邻域定义与零假设 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-statistics) |
| Visium 空间轨迹 | 用 stLearn 结合组织形态和表达推断空间拟时序 | Visium 点位、配准图像及起点依据 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/low-resolution/visium-spot/stlearn-spatial-trajectory) |
| 空间通讯 | 用 COMMOT 或 CellChat-spatial 分析带距离约束的候选通讯 | 需表达、类型和坐标，邻近不能证明信号传递 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-communication) |
| 空间通讯 | 用 COMMOT 评估有距离约束的配体受体通讯候选 | 实测表达、物理坐标及匹配的分子对 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/shared/algorithm-commot) |

## 空间蛋白与图像

[信号与分割标签对齐](imaging.md#codex-与-imc) · [分组点图](imaging.md#xenium-标签与点图)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 空间蛋白组 | 用 scimap 或 Squidpy 分析多通道抗体强度与空间表型 | 需图像强度及分割信息，留意通道串扰 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-proteomics) |
| 空间蛋白组 | 对 CODEX 细胞做蛋白强度聚类或复核已有簇的注释 | 已分割细胞的蛋白强度、通道面板和批次信息 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/codex-protein-clustering) |
| 空间蛋白组 | 从 CODEX、IMC 或 mIHC 细胞蛋白表分析细胞邻域 | 蛋白信号、表型、细胞坐标及区域归属 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/codex-imc/codex-imc-neighborhood-analysis) |
| 空间蛋白绘图 | 用点图展示 CODEX 或 IMC 蛋白强度和非零细胞比例 | 原始强度 H5AD 与可对齐标签，或已核实的分组统计 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-codex-dotplot) |
| 空间影像 | 用 Squidpy 提取组织图像特征并分析空间自相关 | 组织图像、坐标和空间尺度需对齐 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/shared/squidpy-spatial-image-features) |
| 空间组学 | 用 DeepSpot-M 从 H&E 病理图像预测空间表达分布 | 匹配倍率的组织图像，结果为预测值 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/deepspot-m) |
| 空间可视化 | 用 Squidpy 或 Scanpy 叠加表达、分群及组织图像 | 需坐标、比例尺和匹配图像，核实配准 | [GPTomics · 指南＋示例](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/spatial-transcriptomics/spatial-visualization) |
| 空间绘图 | 将 Visium HD 的 CellCharter 分区叠加到 H&E 图像 | 分箱标签、组织图像及坐标变换 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/spatial/high-resolution/visium-hd/visiumhd-cellcharter-visualization) |
| 空间绘图 | 用 Seurat DotPlot 显示 Xenium 标记表达和检出率，区分候选分组与正式注释 | 实测面板、计数层及按唯一细胞键对齐的标签 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/render-xenium-dotplot) |
| 空间组学 cellprofiler | 分割显微图像中的细胞核，统计细胞数和荧光强度 | 二维显微图像及通道对应关系 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/cellprofiler) |
| 空间组学 histolab | 提取全切片组织区域并做图块采样和染色标准化 | 全切片 WSI 及倍率信息 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/histolab) |
| 空间组学 pathml | 做多重组织成像定量、细胞分割和空间邻接图分析 | 切片图像、通道定义及空间尺度 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/pathml) |

## 遗传与基因组

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 遗传变异 | 用 nf-core/pacsomatic 分析肿瘤与正常样本的体细胞变异 | 配对的 PacBio HiFi 未比对 BAM | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/pacsomatic) |
| 遗传变异 | 查询 AlphaGenome Atlas 预计算的单碱基变异调控效应 | GRCh38 的公开 SNV，结果为预测值 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/alphagenome) |
| 序列分析 biopython | 解析 FASTA、GenBank、PDB 等序列与结构记录 | 已有序列或结构文件及对应注释 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/biopython) |
| 表观组学 deeptools | 分析 ATAC-seq 或 ChIP-seq 覆盖、样本相关性及区域热图 | BAM 或 bigWig 及对应参考区间 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/deeptools) |
| 序列分析 etetoolkit | 用 ETE 比较系统发育树，检查拓扑差异和基因树事件 | Newick 等树文件与一致的叶节点名 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/etetoolkit) |
| 表观组学 geniml | 核对 Region2Vec 或 scEmbed 使用的区域全集和编码方式 | BED 区间、参考全集及模型版本 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/geniml) |
| 遗传变异 genomic-coordinates | 转换基因组坐标，核对参考版本和变异表示 | 带参考组装和坐标约定的区间或变异 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/genomic-coordinates) |
| 表观组学 gtars | 统计基因组区间重叠、覆盖及一致峰集 | 同一参考组装上的 BED 或片段文件 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/gtars) |
| 遗传变异 onekgpd | 在千人基因组参考队列核对变异频率和人群分布 | GRCh38 位点及目标参考人群 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/onekgpd) |
| 序列分析 phylogenetics | 比较同源序列，评估系统发育树的拓扑和分支支持度 | 可比较的同源序列及样本标签 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/phylogenetics) |
| 遗传变异 polars-bio | 用 Polars 对 BED、VCF 和 GTF 做区间连接与最近邻注释 | 参考版本一致的基因组区间表 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/polars-bio) |
| 遗传变异 pysam | 读取 BAM、CRAM、VCF 等文件，统计区域覆盖及变异 | 比对或变异文件和相应索引 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/pysam) |
| 遗传变异 tiledbvcf | 按区域与样本查询队列 VCF 并统计等位基因频率 | 已授权的多样本 VCF 或 BCF | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/tiledbvcf) |

## 蛋白与代谢

本机[逐峰质控及归一化](metabolomics.md) · [PCA 与差异分析](metabolomics.md#pca-与批次) · [组学绘图](figures.md#组学专项绘图) · [同一标本跨批重测](metabolomics.md#同一标本跨批重测)

[肽段与蛋白丰度](differential.md#蛋白丰度) · [检出覆盖与配对缺失](differential.md#检出覆盖与配对缺失)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 代谢组 13c-metabolic-flux | 用 13C-MFA 估计稳态代谢通量及可辨识性 | 同位素示踪测量、反应模型与原子映射 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/13c-metabolic-flux) |
| 代谢组 | 用 COBRApy 做通量平衡 FBA 和通量变异 FVA 分析 | 代谢网络、通量约束及目标函数 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/cobrapy) |
| 蛋白组 | 用 ESMC 提取蛋白序列表征，比较蛋白特征 | 已有蛋白序列及版本匹配的模型 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/esm) |
| 代谢组 matchms | 分析串联质谱 MS/MS 的谱图相似度并做谱库匹配 | 带峰表和前体信息的谱图及参考库 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/matchms) |
| 代谢组 nmrglue | 处理一维 NMR 谱，校准化学位移并计算峰面积 | 一维核磁时域信号及校准信息 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/nmrglue) |
| 蛋白与代谢 pyopenms | 从 LC-MS/MS 谱图分析肽段、无标记蛋白定量与代谢特征 | mzML 等质谱文件及样本定量设计 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/pyopenms) |
| 代谢组 | 用 Tellurium 模拟代谢反应网络的时间变化 | SBML 或 Antimony 动力学模型 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/tellurium) |

## 其他数据与网络

[本地物理关联网络与 MCODE](databases.md#蛋白网络与-mcode) · [证据合并与排序](databases.md#多证据排序) · [弦图和网络图](figures.md#通路与网络绘图)

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 流式细胞术 flowio | 读取 FCS 文件，核对通道、事件矩阵和仪器元数据 | FCS 2.0、3.0 或 3.1 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/flowio) |
| 流式细胞术 flowkit | 分析流式补偿、门控策略及细胞亚群比例 | FCS 事件、补偿信息及门控定义 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/flowkit) |
| 功能基因组 | 比较 DepMap 细胞系的 Chronos 基因依赖与共依赖 | 指定数据版本、细胞系和基因 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/depmap) |
| 生物网络 | 分析 PrimeKG 的基因、疾病及表型关联路径 | 固定版本的知识图谱和节点标识 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/primekg) |
| 生物网络 | 用 NetworkX 分析调控网络的中心性、连通性与社群 | 节点、边表及方向和权重定义 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/networkx) |
| 生物网络 torch-geometric | 用 PyG 构建 GCN、GAT 或异构图模型，评估节点及边预测 | 图结构、特征和无泄漏的数据划分 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/torch-geometric) |
| 微生物组 qiime2-amplicon | 用 QIIME 2 整理 16S 扩增子 ASV 及分类注释 | 已有双端测序数据及样本表 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/qiime2-amplicon) |
| 微生物组 scikit-bio | 计算群落多样性、UniFrac 距离并做 PCoA 和 PERMANOVA | 丰度表、分组及适用的系统发育树 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scikit-bio) |

## 统计与建模

[独立组的时间变化](omics-analysis.md#独立组的时间变化) · [个体级嵌套验证](ai.md#个体级嵌套验证) · [按泛化目标划分训练和评估数据](statistics.md#统计与建模) · [比较同一候选池的排名](research.md#固定候选池比较排名) · [异质图对照](statistics.md#异质图对照)（[CS224W](https://web.stanford.edu/class/cs224w/)，需要节点、关系类型及固定的评估划分）

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 统计设计 experimental-design | 规划生物学重复、随机化、区组与多因素设计 | 研究问题、独立实验单位及混杂因素 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/experimental-design) |
| 组学数据 exploratory-data-analysis | 探索数据分布、缺失值、异常样本与信息泄漏 | 本地数据表或 HDF5 等文件 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/exploratory-data-analysis) |
| 统计分析 statistical-analysis | 选择统计检验，检查假设并报告效应量和不确定性 | 变量类型、配对关系与独立重复 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/statistical-analysis) |
| 统计设计 statistical-power | 估算样本量、统计功效及最小可检出效应 | 预期效应量、变异及显著性水平 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/statistical-power) |
| 统计分析 statsmodels | 拟合线性回归、GLM、混合效应和时间序列模型 | 结局变量、协变量及重复测量结构 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/statsmodels) |
| 统计学习 scikit-learn | 做分类、回归、聚类及按组交叉验证 | 样本特征、任务目标和分组标识 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scikit-learn) |
| 统计分析 scikit-survival | 分析右删失和竞争风险，评估生存模型的预测能力 | 随访时间、事件状态和基线变量 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/scikit-survival) |
| 统计分析 pymc | 做贝叶斯分层建模、MCMC 诊断与后验预测检查 | 观测数据、概率模型及先验假设 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/pymc) |
| 统计学习 | 用 SHAP 解释单样本或群体层面的模型预测 | 已训练模型、特征及合适的背景数据 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/shap) |
| 统计学习 aeon | 分析纵向时间序列的分类、聚类、预测与异常 | 带时间顺序的单变量或多变量序列 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/aeon) |

## 数据管理

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 组学数据 zarr-python | 用 Zarr 分块保存和按需读取多维组学矩阵 | 大数组及各维度的含义 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/zarr-python) |
| 组学数据 | 用 Dask 分块处理大于内存的矩阵和多文件数据 | 可分块的数组或分区表 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/dask) |
| 组学数据 | 用 LaminDB 追踪组学数据版本、来源和注释变更 | 数据文件、版本及字段定义 | [K-Dense · 指南](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/lamindb) |
| 组学数据 ontology-term-resolution | 用 OLS 对齐细胞类型、组织等本体术语和 ID | 原始标签及目标本体 | [K-Dense · 指南＋脚本](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills/ontology-term-resolution) |

## 环境与辅助

| 方向 | 能用来做什么 | 所需数据或判断依据 | 上游目录 |
| --- | --- | --- | --- |
| 环境与路由 | 按平台和当前进度选择分析、注释、空间数据导出或绘图方法 | 平台、已有数据或分析结果与目标产物 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills/_meta/skills-taxonomy) |
| 环境与路由 | 指导 conda、pip 环境变更和安装工具选择 | 先确认目标环境与本机安装约定 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/_meta/environment-installation-policy) |
| 环境与路由 | 规划、创建和验证 Scanpy 或 R/Seurat 基础环境 | Linux 或苹果芯片 Mac，Windows 走 WSL2 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/_meta/omics-environment-setup) |
| 环境与路由 | 核查 H5AD、Python、CUDA 和 GPU 运行环境 | 目标解释器、待分析文件与预期后端 | [Ning · 指南＋脚本](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/_meta/omics-analysis-runtime-preflight) |
| 科研审阅 | 核查组学结论、统计设计、排除理由、图表与验证证据 | 分析方案或待投稿结果及原始依据 | [Ning · 指南](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills/publication-grade-omics-analysis) |

## 其他专题

以下保留 GPTomics 相关专题的目录入口，不计入逐项收录数。

- 表达与调控　[表达矩阵](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/expression-matrix) · [差异表达](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/differential-expression) · [可变剪接](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/alternative-splicing) · [基因调控网络](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/gene-regulatory-networks) · [通路](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/pathway-analysis)
- 表观与基因组　[ATAC-seq](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/atac-seq) · [ChIP-seq](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/chip-seq) · [DNA 甲基化](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/methylation-analysis) · [Hi-C](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/hi-c-analysis) · [拷贝数](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/copy-number)
- 多模态与免疫　[多组学整合](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/multi-omics-integration) · [免疫组库](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/tcr-bcr-analysis) · [流式](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/flow-cytometry) · [成像质谱流式](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/imaging-mass-cytometry) · [蛋白质组](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/proteomics) · [代谢组](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/metabolomics)
- 实验设计与分析　[实验设计](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/experimental-design) · [临床统计](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/clinical-biostatistics) · [时间序列](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/temporal-genomics) · [可视化](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a/data-visualization)
