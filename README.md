# Personal Agent 1.0

用 [`$personal-agent`](SKILL.md) 加任务描述，或约定每次先看[工作流目录](SKILL.md#工作流目录)。接续时先查项目决定，目标明确就直达做法。

## 功能目录

按 **领域 → 专题 → 任务** 查找。点任务看步骤，也可以搜输入、软件名或目标，例如 `H5AD`、`Zotero`、`独立验证`。具体方法和脚本随用随查。

[科研思考](#科研思考) · [科研证据](#科研证据) · [数据分析](#数据分析) · [科研表达](#科研表达) · [知识与记忆](#知识与记忆) · [协作与进化](#协作与进化) · [住宅与建模](#住宅与建模) · [工程与更新](#工程与更新)

**流程**由 Agent 结合材料完成，**工具**有配套脚本或接口，**扩展**需另有应用或专项技能，**备查**保留方法与出处，用前需验证。实测范围见对应任务，定时执行需[单独配置](#使用)。

[安装与使用](#使用) · [组学方法库](references/omics-catalog.md) · [来源与借鉴](#吸纳了哪些项目) · [课程与教材](#课程与教材) · [补充目录](#补充目录) · [MITNC-1.1](#许可范围)

### 科研思考

| 专题 | 任务 | 做到哪一步 | 方式 |
| --- | --- | --- | --- |
| 明确问题 | [选题与创新性](references/research.md#选题与创新性) | 对照最接近的正式论文和预印本，找增量与关键对照。 | 流程＋扩展 |
| | [重构问题与改写任务](references/research.md#问题重构与改写) | 用 Reframe 澄清目标，用 Sharpen 改写提问，停在执行前。 | 流程 |
| | [方案追问](references/research.md#方案追问) | 逐轮厘清影响设计的取舍，区分已定事项和假设。 | 流程 |
| 比较实验 | [实验设计与统计](references/research.md#实验设计与统计) | 选独立单位、对照、配对和留出方式，识别混杂与泄漏。 | 流程＋扩展 |
| | [配对差值与不确定性](references/research.md#配对差值与不确定性) | 按个体对齐，计算配对差值、区间与逐一剔除的影响。 | R＋Python 示例 |
| | [模型评测与排名](references/research.md#模型评测与排名) | 按[供者分折](references/omics-analysis.md#统计与建模)，[比较同一候选池的排名](references/research.md#固定候选池比较排名)，报告并列时的命中范围。 | 工具＋流程 |
| | [独立验证与结论边界](references/research.md#独立验证与结论边界) | 排除重复队列和训练先验，区分关联、预测与因果。 | 流程 |

[返回目录](#功能目录)

### 科研证据

| 专题 | 任务 | 做到哪一步 | 方式 |
| --- | --- | --- | --- |
| 找论文 | [文献检索](references/science.md#查文献与版本) | 跨五个来源按主题和日期检索，保留命中来源与标识冲突。 | 工具 |
| | [每日荐文](references/reading.md#每日推荐) | 根据在研问题推荐 1–2 篇新作，只读查重，宁缺毋滥。 | 流程＋工具 |
| | [预印本发表查询](references/science.md#核对预印本版本) | 核历史题名、平台记录和 Crossref 关系，查询到此结束。 | 工具＋流程 |
| Zotero | [查重与盘点](references/reading.md#zotero) | 查原文、PDF、未分类和疑似重复，区分[同一研究和同一版本](references/reading.md#研究与版本去重)。 | 只读工具 |
| | [收藏与归类](references/reading.md#用户选定后) | 明确选中后入库并归类，只有选择精读才继续解读。 | 流程＋扩展 |
| | [补全文](references/reading.md#补全文) | 复用已有附件，缺正文时核对版本后补入。 | 流程＋扩展 |
| | [预印本周检](references/reading.md#预印本周检) | 发表后更新题录，核实正式全文后再处理旧件，保护批注。 | 工具＋扩展 |
| 阅读核验 | [原图与正文精读](references/reading.md#从图到结论) | 定位原页、图注与结果段，按指定范围解释。 | 流程＋扩展 |
| | [撤稿、更正与关注声明](references/science.md#撤稿与更正核查) | 按 PMID 或 DOI 对照 PubMed 与 Crossref，辨认原文和通知，标出查询缺口。 | 只读工具 |
| | [引用核验](references/reading.md#核对引用) | 核实文献、所引版本及原文能否支持引用句。 | 流程＋扩展 |
| 数据库 | [基因、蛋白与同源](references/science.md#查基因与证据) | 核物种、Ensembl 版本、蛋白条目及跨物种对应。 | 工具 |
| | [表达、调控与通路](references/science.md#表达与调控通路) | 联查组织表达、结合证据、关联与功能注释。 | 工具 |

[数据库与命令](#科研数据库与检索) · [Zotero 写入条件](#zotero-文献库) · [返回目录](#功能目录)

### 数据分析

先定问题和可用数据，再在每一行选 R 或 Python。可以沿一列做完，也可以从任一步接手。各模块共用一份原则、跳过条件和评估标准。[组装示例](#跨语言组装) · [R 环境](#r-环境) · [Python 环境](#python-环境) · [Python 扩展](#python-扩展环境) · [工具与验证](#工具与验证) · [组学方法库](references/omics-catalog.md)

| 专题 | 任务 | R | Python | 混用时交接 |
| --- | --- | --- | --- | --- |
| 单细胞 QC | [接手数据](references/single-cell.md#接手数据与质控) | 计数矩阵、SingleCellExperiment 或 Seurat | AnnData / H5AD | 原始层、基因 ID、捕获与条码 |
| | [空液滴与环境 RNA](references/single-cell.md#条码判定与环境-rna) | [DropletUtils、SoupX](references/single-cell.md#r-条码判定) | [排名图、CellBender](references/single-cell.md#python-条码判定) | 条码判定、原始与校正层分开 |
| | [质控指标与图](references/single-cell.md#逐组质控与评估图) | [scuttle](references/single-cell.md#r-逐组质控) | [AnnData](references/single-cell.md#python-逐组质控) | [逐细胞指标表](references/single-cell.md#质控交接) |
| | [双细胞与标记](references/single-cell.md#双细胞与异常标记) | [scDblFinder](references/single-cell.md#r-双细胞) | [Scrublet](references/single-cell.md#python-双细胞) | 原始评分、方法、标记 |
| | [复核已有决定](references/single-cell.md#复核已有决定) | [复核表与 PDF](references/single-cell.md#r-复核) | [复核表与 SVG](references/single-cell.md#python-复核) | 去留、提示、检测覆盖 |
| 图谱 | [降维与聚类](references/single-cell.md#降维与聚类) | [Seurat](scripts/omics_cluster.R) | [Scanpy](scripts/omics_cluster.py) | 细胞键、未整合对照、[分辨率敏感性](references/single-cell.md#分辨率敏感性) |
| | [批次与整合](references/single-cell.md#批次与整合) | RPCA | Harmony | 原表示与校正表示分开 |
| | [整合后邻居构成](references/single-cell.md#同类邻居与跨批次邻居) | [BiocNeighbors](scripts/omics_cluster.R) | [scikit-learn](scripts/omics_cluster.py) | 同一批细胞、原始标签、表示与邻居数 |
| | [注释与标记](references/single-cell.md#注释与标记) | [分组检出](scripts/omics_markers.R)、SingleR | [分组检出](scripts/omics_markers.py)、CellTypist | 注释、未定类型与[评估](references/single-cell.md#注释方法评估) |
| | [同细胞共检出](references/single-cell.md#同细胞共检出) | 交叉计数 | 双标记脚本 | 四类计数及可测分母 |
| | [标记点图](references/single-cell.md#标记点图) | Seurat DotPlot | Scanpy DotPlot | 检出比例、颜色定义与分组 |
| 条件比较 | [细胞组成与差异丰度](references/single-cell.md#细胞组成与差异丰度) | [组成表](scripts/omics_composition.R)、propeller、[Milo](references/single-cell.md#邻域差异丰度) | [组成表](scripts/omics_composition.py)、pertpy | 母群、供者与条件 |
| | [pseudobulk](references/single-cell.md#pseudobulk-汇总) | [Matrix 汇总](references/single-cell.md#r-汇总) | [AnnData 汇总](references/single-cell.md#python-汇总) | 计数矩阵与样本表 |
| | [细胞类型内表达](references/single-cell.md#表达差异检验) | [edgeR](references/single-cell.md#r-检验) | [PyDESeq2](references/single-cell.md#python-检验) | 选定类型、[独立或配对](references/omics-analysis.md#bulk-转录)、方向 |
| 空间组学 | [平台与观察单位](references/spatial.md#按观察单位选分析) | Seurat、cytomapper | Squidpy、SpatialData | [覆盖图](references/spatial.md#切片覆盖图)、[Xenium](references/spatial.md#xenium-标签与点图)、[成像掩膜](references/spatial.md#codex-与-imc) |
| | [空间映射与反卷积](references/spatial.md#空间映射与反卷积) | [RCTD](references/spatial.md#rctd-版本与权重方向) | cell2location、Stereoscope | 坐标、参考覆盖与估计量 |
| | [空间域与空间变化](references/spatial.md#空间域与空间变化) | [BANKSY](references/spatial.md#比较空间权重) | pybanksy、Squidpy | 点位、域标签与邻域尺度 |
| | [单片空间自相关](references/spatial.md#单片空间自相关) | [spdep](scripts/omics_spatial.R) | [SciPy](scripts/omics_spatial.py) | 坐标、半径、权重、孤立点与 Moran’s I |
| | [切片内邻域](references/spatial.md#切片内邻域) | [片内置换](references/spatial.md#r-片内邻域) | [切片与分区置换](references/spatial.md#python-片内邻域) | 边表、置换范围与[诊断图](references/spatial.md#邻域诊断图) |
| 下游分析 | [候选与富集](references/science.md#候选列表与本地富集) | [phyper](references/science.md#r-本地富集) | [离线 ORA](references/science.md#python-本地富集) | 候选、背景与同一 GMT |
| | [轨迹与谱系](references/omics-analysis.md#轨迹与谱系) | [Monocle 3](references/omics-analysis.md#r-拟时序) | [PAGA、DPT](references/omics-analysis.md#python-拟时序) | 固定根细胞，比较[分支内排序](references/omics-analysis.md#分支内排序比较) |
| | [基因集活性](references/omics-analysis.md#基因集活性) | AUCell | decoupler | 基因背景、排名截断与集合覆盖 |
| | [有方向的转录因子活性](references/omics-analysis.md#有方向的转录因子活性) | [线性模型](scripts/omics_signals.R)、decoupleR | [decoupler ULM](scripts/omics_signals.py) | 有符号网络、靶数和得分方向 |
| | [按样本查通讯候选](references/omics-analysis.md#细胞间表达关联) | [LIANA R 与覆盖表](scripts/omics_signals.R) | [LIANA+ 与覆盖表](scripts/omics_signals.py) | 发送者、接收者、复合物和未测原因 |
| 其他组学 | [多模态与专题](references/omics-analysis.md#多模态与专题) | Seurat WNN、Signac | muon、Scirpy | [配对细胞](references/omics-analysis.md#同细胞-rna-与蛋白)、[峰与深度](references/omics-analysis.md#独立-scatac) |
| | [免疫受体配对](references/omics-analysis.md#免疫受体的配对分母) | scRepertoire | Scirpy | 样本、原始条码、单链和多链去向 |
| | [同一样本的两种组学](references/omics-analysis.md#同一样本的两种组学) | [mixOmics PLS](scripts/omics_blocks.R) | [PLSRegression](scripts/omics_blocks.py) | 样本键、个体分折、留出预测和训练均值 |
| | [bulk 转录](references/omics-analysis.md#bulk-转录) | [edgeR](references/omics-analysis.md#r-计数差异) | [PyDESeq2](references/omics-analysis.md#python-计数差异) | [对比方向、过滤与校正](references/omics-analysis.md#计数交接与评估) |
| | [蛋白丰度](references/omics-analysis.md#蛋白丰度) | [limma](references/omics-analysis.md#r-蛋白差异) | [pylimma](references/omics-analysis.md#python-蛋白差异) | [配对缺失](references/omics-analysis.md#检出覆盖与配对缺失)与[强度量纲](references/omics-analysis.md#蛋白交接与评估) |
| | [统计与建模](references/omics-analysis.md#统计与建模) | [rsample](references/omics-analysis.md#r-供者分折) | [scikit-learn](references/omics-analysis.md#python-供者分折) | [批次混杂](references/research.md#批次与分组)、分折交接、[异质图对照](references/omics-analysis.md#异质图对照) |

[蛋白与代谢](references/omics-catalog.md#蛋白与代谢) · [遗传](references/omics-catalog.md#遗传与基因组) · [更多建模方法](references/omics-catalog.md#统计与建模) · [返回目录](#功能目录)

### 科研表达

| 专题 | 任务 | 做到哪一步 | 方式 |
| --- | --- | --- | --- |
| 文献汇报 | [文献报告与精读卡](references/reading.md#从论文到课题) | 按样例写研究流程、逐图结论与启发，按需制卡。 | 流程＋扩展 |
| 写稿 | [论文结构与论证](references/research.md#论文结构与论证) | 把贡献对应到方法、对照和图表，指出论证缺口。 | 流程＋扩展 |
| | [论文润色与修订](references/research.md#论文润色与修订) | 只改指定部分，保留原意、事实与限定语。 | 流程＋扩展 |
| 图表 | [科研绘图与展示](references/research.md#科研绘图与展示) | 局部改源稿、核对导出效果，按需整理 PPT 分类表。 | 流程＋扩展 |
| | [投稿前核对 PDF](references/research.md#投稿前核对-pdf) | [按排版宽度检查](scripts/figure_pdf.py)字号和位图分辨率，用 R 或 Python 重新导出。 | 只读工具＋流程 |
| | [核对改图前后](references/research.md#核对改图前后) | 逐页比较尺寸、外观与变化区域，另查可编辑性。 | 只读工具 |
| 评审 | [模拟审稿与意见复核](references/research.md#模拟审稿与意见复核) | 独立评审或回查已有意见，标明证据和结论影响。 | 流程＋扩展 |

[返回目录](#功能目录)

### 知识与记忆

| 专题 | 任务 | 做到哪一步 | 方式 |
| --- | --- | --- | --- |
| 项目记忆 | [接续与查证](references/knowledge.md#接续与记忆) | 先查决定，再按关键词定位原文和日志。 | 工具＋流程 |
| | [候选与确认](references/knowledge.md#提交与处理候选) | 比对新旧依据，按用户决定确认、替代或停用。 | 工具＋流程 |
| 笔记 | [整理 Obsidian](references/knowledge.md#整理-obsidian) | 维护属性与双链，[移动后核对 Bases 与 Canvas](references/knowledge.md#移动笔记与核对视图)。 | 流程＋扩展 |
| | [每周工作 Notebook](references/knowledge.md#每周工作-notebook) | 按期次整理进度，重跑保留手改，文献报告另交。 | 流程＋扩展 |
| | [心情记录](references/knowledge.md#心情记录) | 先交流，按意愿简记，区分自评、事件与推断。 | 流程 |
| 学习 | [方法沉淀与练习](references/knowledge.md#组学实作与知识库) | 按要求把可复算的例子补进原技术章节。 | 流程 |
| | [接续教学](references/knowledge.md#接续教学) | 从已有进度继续，换情境练习，判断能否独立运用。 | 流程 |

[共享记忆配置](#跨-agent-共享记忆) · [返回目录](#功能目录)

### 协作与进化

| 专题 | 任务 | 做到哪一步 | 方式 |
| --- | --- | --- | --- |
| 多 Agent | [并行分工](references/knowledge.md#多-agent-分工) | 分配独立问题和写入范围，汇总原始证据。 | 流程 |
| | [方案独立比较](references/knowledge.md#方案独立比较) | 同材料分别提案，交换意见后按相同依据取舍。 | 流程 |
| | [分歧复核](references/knowledge.md#分歧复核) | 从版本、口径和原始材料找出分歧来源。 | 流程 |
| 接续任务 | [交接未完任务](references/knowledge.md#交接未完任务) | 交代已验证结果、剩余问题与下一步。 | 流程 |
| | [Dot 接续](#和-dot-一起用) | 将原始要求、材料位置和操作范围转交本机 Codex。 | 扩展 |
| 改进方法 | [任务复盘](references/improvement.md#复盘) | 从具体返工找最早能避免偏差的步骤。 | 流程 |
| | [后台复盘](references/improvement.md#后台复盘) | 汇总返工和待审候选，报告可复用的改法。 | 流程＋工具 |
| | [技能修订与验证](references/improvement.md#修改) | 获准后合并重复做法，按实际影响[验证](references/improvement.md#验证)。 | 流程 |

[本机复盘配置](#本机复盘) · [返回目录](#功能目录)

### 住宅与建模

| 专题 | 任务 | 做到哪一步 | 方式 |
| --- | --- | --- | --- |
| 方案 | [住宅概念设计](references/design.md#从需求设计住宅) | 从地块与生活需求推演平立面、楼梯和动线。 | 项目扩展 |
| | [户型还原与装修](references/design.md#从户型图还原) | 从图片、CAD 或 PDF 定标还原，制作可移家具的 2D/3D 页面。 | 项目扩展 |
| | [住户动线模拟](references/design.md#住户动线模拟) | 核对模拟布局与原图，区分活动记录和重建路线。 | 项目扩展 |
| | [风水与布局偏好](references/design.md#风水与偏好) | 明确要求时做传统解读，只把选定偏好带入设计。 | 项目扩展 |
| 场景与部件 | [Blender 原生场景](references/design.md#blender-原生场景) | 默认新建与渲染，保留可编辑 .blend，按需导出 GLB。 | 需原生程序 |
| | [Sculta 参数化建模](references/design.md#家具与网页漫游) | 维护 .sculta 参数件，检查尺寸与剖面，导出 GLB。 | 项目扩展 |
| | [核对源件和导出尺寸](references/design.md#核对源件和导出尺寸) | [后台读取](scripts/blender_dimensions.py) .blend 和 GLB，核对单位、修改器与世界坐标。 | Blender 只读工具 |
| | [Three.js 网页漫游](references/design.md#网页漫游) | 替换资产，检查比例、碰撞范围与实际交互。 | 流程＋扩展 |
| | [Pascal 可编辑场景](references/design.md#编辑-pascal-场景) | 比对门窗尺寸和净宽，编辑后读回目标版本。 | 需连接 |

[项目技能位置](references/design.md) · [住宅工具来源](#住宅工具来源) · [返回目录](#功能目录)

### 工程与更新

| 专题 | 任务 | 做到哪一步 | 方式 |
| --- | --- | --- | --- |
| 排查 | [运行与集群排查](references/engineering.md#交付与运行) | 对照交付包、远端入口和日志，定位已完成阶段。 | 流程 |
| | [Slurm 数组与失败步骤](references/engineering.md#slurm-数组与失败步骤) | [读取 sacct 输出](scripts/slurm_accounting.py)，查漏项、失败步骤和异常退出。 | 只读工具 |
| | [Git 共改与热点](references/engineering.md#git-漏改与回归) | 从提交历史找容易漏改或反复变化的代码。 | 工具 |
| | [性能与复现](references/engineering.md#性能与复现) | 同输入、同工作量比较耗时、内存、体积与波动。 | 流程 |
| 维护 | [上游周检](references/engineering.md#github-项目跟踪) | 对照历史观察，判断上游变化是否影响实际使用。 | 工具＋流程 |
| | [试用与升级](references/engineering.md#试用与升级) | 隔离试用，获准后升级并核对原项目，保留回退方式。 | 流程 |

[返回目录](#功能目录)

### 补充目录

先找相应专题。已有任务补在原指南，独立用途再添一行，链接直接到步骤。跨领域复用同一处做法。新方法先在[方法库](references/omics-catalog.md)登记输入与出处，接入脚本后才标工具，并说明实际验证范围。新来源补到[来源表](#吸纳了哪些项目)。

分析任务按需写清原则与跳过条件、选型依据、可执行步骤、如何评价、诊断图能改变什么决定。按任务归档，R 与 Python 分列，共享原则和评估，注明交接的字段、单位和验证范围。优先链接原方法的官方指南、同行评议教程或基准评测。共用的步骤只维护一处。

[返回目录](#功能目录)

## 使用

首次安装到空目录需要仓库读取权限。

```sh
git clone https://github.com/meteorrr14/personal-agent.git "$HOME/.agents/skills/personal-agent"
```

已用 Git 安装时，确认本地改动后用 `git -C "$HOME/.agents/skills/personal-agent" pull --ff-only` 更新。在新会话中使用 [`$personal-agent`](SKILL.md) 加任务描述。

本机 Codex 单独安排定时任务，安装技能不会创建计划。北京时间每日 09:00 [荐文](references/reading.md#每日推荐)，周六 17:00 [查预印本](references/reading.md#预印本周检)，18:00 [整理工作 Notebook](references/knowledge.md#每周工作-notebook) 和[复盘](#本机复盘)。文献报告分开交付，PPT 由本人制作。

## 科研数据库与检索

用一个[查询入口](references/science.md)联查 Ensembl、UniProt、HPA、GTEx、STRING、Reactome、QuickGO、JASPAR、UniBind、ENCODE、AlphaFold DB 和 Open Targets。支持人鼠同源核对、批量注释及本地 GMT 富集。文献检索覆盖 PubMed、Europe PMC、OpenAlex、arXiv 和 bioRxiv，支持 bioRxiv 与 medRxiv 版本追踪。联网只提交获准检索的公开标识与关键词。批量注释会逐条查询，离线富集不传数据。

[查询脚本](scripts/science.py) 使用 Python 3.12 标准库，在仓库根目录可直接试用。

```sh
python scripts/science.py gene GATA1 --species human --sources orthologs,reactome,papers --context megakaryocyte --zotero
python scripts/science.py papers "hematopoietic aging" --limit 2
python scripts/science.py status 19717156
```

例中的 `--zotero` 会直接用查到的论文在本机只读查重，也支持批量基因。不同基因命中同一篇文章时保留各自的关联，判断独立证据时只算一次。未配置本机库可去掉该参数。

## 单细胞与空间组学

[数据分析目录](#数据分析)按任务并排给出 R 和 Python。[方法库](references/omics-catalog.md)另存 146 条上游资料。按用户指定的方法、现有对象、研究设计和已验证代码选择每一步。没有切换需求就沿用已有环境。复现已有结果时保留原算法、参数与输入版本。

### 跨语言组装

- **稀疏矩阵双向传递**　按[原始计数和两轴 ID 一起交接](references/omics-analysis.md#跨语言传稀疏矩阵)。在 Signac 和 AnnData 间核对了峰计数原样往返，样本表另按键传。
- **R 质控 → Python 聚类**　用 [scuttle](references/single-cell.md#r-逐组质控) 算指标。将 [`cells.tsv` 回填原细胞表](references/single-cell.md#质控交接)，按项目规则确定保留范围，再从同一批细胞的原始计数运行 [Scanpy](references/single-cell.md#降维与聚类)。只有指标表时可以复核，不能重建表达矩阵。
- **Python 标记表 → R 点图**　[统一检出比例和色值](references/single-cell.md#标记点图)，R 直接读 Python 导出的 TSV。
- **Python 汇总 → R 检验**　用 [AnnData 汇总](references/single-cell.md#python-汇总)，把同一次导出的 `counts.csv` 和 `samples.csv` 直接交给 [edgeR](references/single-cell.md#r-检验)。
- **R 汇总 → Python 检验**　用 [Matrix 汇总](references/single-cell.md#r-汇总)，两张表原样交给 [PyDESeq2](references/single-cell.md#python-检验)。已有可用汇总表时直接从检验开始。

配对比较在汇总时保留供者、类型和条件。完整配对在任一端检验时显式加 `--paired`，默认按独立供者比较。每次只传下一步需要的对象。质控用捕获与条码共同定位细胞，条件比较用供者识别独立重复。保留细胞到供者的映射。按键核对分组、计数层和方向，不能靠行号拼表。交接成功只说明输入可用，换统计方法须另作评价。

### R 环境

本机试用 R 4.5.2。按用到的步骤加载相应包。在技能根目录 `source("scripts/omics_qc.R")` 或 `source("scripts/omics_pseudobulk.R")` 后用函数。差异分析从命令行运行 `Rscript scripts/omics_de.R` 并传入[相应参数](references/omics-analysis.md#bulk-转录)。若 Rscript 未加入 PATH，在 PowerShell 中用 `& 'R 安装目录\bin\Rscript.exe'` 的实际路径。

Windows 下若命令行运行 `library(Seurat)` 已出结果却异常退出，先检查本进程的 `PROCESSOR_ARCHITECTURE`。[cli 3.6.6 的退出逻辑](https://github.com/r-lib/cli/blob/v3.6.6/src/thread.c#L77-L92)会读取这个值。本机在空值下单独载入 cli 即可复现。以下命令仅在缺失时为当前 PowerShell 及子进程恢复系统值，不改系统配置。需在启动 R 之前运行。

```powershell
if (-not $env:PROCESSOR_ARCHITECTURE) {
    $env:PROCESSOR_ARCHITECTURE = [Environment]::GetEnvironmentVariable('PROCESSOR_ARCHITECTURE', 'Machine')
}
```

| 任务 | 已试用版本 |
| --- | --- |
| 逐细胞指标和汇总 | scuttle 1.18.0、Matrix 1.7-5 |
| RNA 与蛋白差异 | edgeR 4.6.3、limma 3.64.3 |
| 分群、整合与点图 | Seurat 5.5.1、SeuratObject 5.4.0 |
| 拟时序与供者分折 | monocle3 1.4.26、rsample 1.3.2 |
| 空间邻域 | spatstat.geom 3.8.1、spdep 1.4.2，公开例子另用 spatstat.data 3.1.9 |
| 质控、注释与整合诊断 | DropletUtils 1.28.1、SoupX 1.6.2、scDblFinder 1.24.10、SingleR 2.10.0、BiocNeighbors 2.2.0 |
| 调控与通讯 | AUCell 1.30.1、decoupleR 2.14.0、[LIANA 0.1.14](https://github.com/saezlab/liana/tree/6cab46c54234f861ea176c3de77c4b8aa45ecb3d) |
| 丰度、染色质、免疫受体和空间域 | speckle 1.8.0、miloR 2.4.1、Signac 1.17.1、scRepertoire 2.4.0（另需 [evmix 2.12](https://cran.r-project.org/src/contrib/Archive/evmix/)）、Banksy 1.4.0 |
| 同样本多组学、缺失与空间映射 | mixOmics 6.32.0、MSnbase 2.34.1、Bioconductor spacexr 1.0.0 |

表中包含隔离试跑的版本。运行前用 `packageVersion()` 与 `find.package()` 核对实际加载项。以 [scDblFinder](references/single-cell.md#r-双细胞) 为例，在本机 xgboost 3.2.1.1 下需留意旧版参数被忽略的警告。按相应 [Bioconductor 发行版](https://bioconductor.org/install/)选包，不在已有课题环境里整体升级。

在本机 R 4.5 中需要上表的额外包时，开一个新 R 会话，在首次加载包前将独立目录放在最前。其他项目沿用各自的包库。该目录不随仓库分发，换机时按任务选包。

```r
extra <- file.path(Sys.getenv("LOCALAPPDATA"), "PersonalAgent", "R-4.5")
stopifnot(dir.exists(extra))
.libPaths(c(extra, .libPaths()))
```

### Python 环境

先用已有项目环境。无专用环境时，本机使用 `%LOCALAPPDATA%\PersonalAgent\omics\Scripts\python.exe`。在技能根目录按[直接依赖版本](scripts/requirements-omics.txt)配置，以下为 Windows PowerShell 示例。已有环境可跳过创建。

```powershell
$envDir = Join-Path $env:LOCALAPPDATA 'PersonalAgent\omics'
$py = Join-Path $envDir 'Scripts\python.exe'
if (-not (Test-Path -LiteralPath $py)) { uv venv --python 3.12 $envDir }
uv pip install --python $py -r scripts/requirements-omics.txt
& $py scripts/omics_de.py --help
```

指南示例中的 `python` 指所选环境的解释器，PowerShell 可替换成 `& $py`。基础环境用于单细胞常规步骤、bulk、蛋白、活性、轨迹和建模。CellBender 等重型工具按需另配。

#### Python 扩展环境

表内五项已在同一个 [Python 3.12 扩展环境](scripts/requirements-omics-extra.txt)跑过对应示例。用 `$extraPy`，与基础环境按细胞键或样本键交接。两份依赖中的 scikit-learn、PyDESeq2 和 AnnData 版本不同。安装时分开，已有可用环境直接选解释器。

```powershell
$extraDir = Join-Path $env:LOCALAPPDATA 'PersonalAgent\omics-extra'
$extraPy = Join-Path $extraDir 'Scripts\python.exe'
if (-not (Test-Path -LiteralPath $extraPy)) {
    uv venv --python 3.12 $extraDir
    uv pip install --python $extraPy -r scripts/requirements-omics-extra.txt
}
& $extraPy -c "import celltypist, pertpy, liana, banksy, scirpy"
```

| 任务 | 试过的主要依赖 | 适用范围 |
| --- | --- | --- |
| [训练小型参考](references/single-cell.md#注释与标记) | celltypist 1.7.1、scikit-learn 1.7.2 | 1.10.0 已移除训练还在传的参数 |
| [邻域丰度](references/single-cell.md#邻域差异丰度) | pertpy 1.4.0、PyDESeq2 0.5.4 | PyDESeq2 0.7.0 在此处缺少旧接口，bulk 仍用 0.7.0 |
| [通讯](references/omics-analysis.md#细胞间表达关联) | LIANA+ 2.1.2、AnnData 0.13.5、Scanpy 1.12.6、pandas 2.3.3 | 分样本推断与候选覆盖 |
| [空间域](references/spatial.md#比较空间权重) | pybanksy 1.3.5、AnnData 0.13.5、scikit-learn 1.7.2 | 同一表达和坐标，比较两个权重 |
| [免疫受体](references/omics-analysis.md#免疫受体的配对分母) | Scirpy 0.26.1、AnnData 0.13.5 | 只核对现成注释里的链配对 |

#### 其他工具环境

[投稿图检查](references/research.md#投稿前核对-pdf)另用 Python 3.12 和 PyMuPDF 1.28.2，[比较前后](references/research.md#核对改图前后)还使用 Pillow 13.0.0。

### 工具与验证

下表列出已落成独立脚本的模块。点击 R 或 Python 看源文件，点任务名看使用方式。实测范围只覆盖写明的数据和环节。

| 任务 | R | Python | 核对结果 |
| --- | --- | --- | --- |
| [单细胞质控](references/single-cell.md#逐组质控与评估图) | [scuttle](scripts/omics_qc.R) | [AnnData](scripts/omics_qc.py) | [公开教学子集](https://zenodo.org/records/15275834)共 9,118 个细胞，三项指标逐细胞一致，10 组汇总表已双向交接。另测了重复条码与未测状态 |
| [降维与聚类](references/single-cell.md#降维与聚类) | [Seurat](scripts/omics_cluster.R) | [Scanpy](scripts/omics_cluster.py) | [两只小鼠的骨髓子集](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4494902)共 1,832 个细胞，逐细胞 UMI 和样本一致。两端均跑通 PCA、近邻图、五档分群和 UMAP，保留各自分群 |
| [同类与跨批次邻居](references/single-cell.md#同类邻居与跨批次邻居) | [BiocNeighbors](scripts/omics_cluster.R) | [scikit-learn](scripts/omics_cluster.py) | 公开教学子集的 509 个细胞，同一份 PCA 每细胞取 15 个邻居，打乱元数据行序后计数仍一致 |
| [标记、共检出与点图](references/single-cell.md#标记点图) | [标记表与绘图](scripts/omics_markers.R) | [标记表](scripts/omics_markers.py) | 9,118 个细胞分 10 个样本、两类细胞，三个标记共 60 个点和 20 组双检出计数对齐。统一色值后误差小于 5 × 10⁻¹⁵。Seurat 原生色值另按其定义核算 |
| [细胞组成](references/single-cell.md#细胞组成与差异丰度) | [样本表](scripts/omics_composition.R) | [样本表与图](scripts/omics_composition.py) | 10 组目标比例和 20 行全类型计数对齐。骨髓 pDC 合计 742/2,556，外周血合计 350/6,562，分母只含教学子集的两类细胞 |
| [pseudobulk](references/single-cell.md#pseudobulk-汇总) | [Matrix](scripts/omics_pseudobulk.R) | [AnnData](scripts/omics_pseudobulk.py) | 320 个模拟细胞的 1,200 × 16 计数和样本表逐项一致。Python 另核过公开子集 18,926 个基因的 20 列汇总 |
| [RNA](references/omics-analysis.md#bulk-转录)与[蛋白差异](references/omics-analysis.md#蛋白丰度) | [edgeR、limma](scripts/omics_de.R) | [PyDESeq2、pylimma](scripts/omics_de.py) | 测过两独立组和 8 对完整配对。配对模拟中 80 个预设 RNA 效应方向均正确，600 个蛋白的两端效应最大绝对差小于 10⁻¹⁴。未验证显著性校准 |
| [切片内邻域](references/spatial.md#切片内邻域) | [spatstat.geom](scripts/omics_spatial.R) | [SciPy](scripts/omics_spatial.py) | [公开视网膜坐标](references/spatial.md#用公开坐标复核两端) 294 个细胞，在 40 µm 内两端与穷举均得 173 条无向边、142 条异型边。另测了三种分区方式 |
| [空间自相关](references/spatial.md#单片空间自相关) | [spdep](scripts/omics_spatial.R) | [SciPy](scripts/omics_spatial.py) | Slide-seq 示例 100 个坐标，半径 200 与 300 下，两端各得 102 与 189 条边，孤立点分别为 14 与 0 |
| [转录因子活性](references/omics-analysis.md#有方向的转录因子活性) | [线性模型](scripts/omics_signals.R) | [decoupler](scripts/omics_signals.py) | 30 个模拟观测、5 个因子，另用 decoupleR 复算，150 个得分最大绝对差小于 10⁻¹³ |
| [通讯覆盖](references/omics-analysis.md#细胞间表达关联) | [按样本核对](scripts/omics_signals.R) | [按样本核对](scripts/omics_signals.py) | 两端可复核同一张表。第三批只有 13 个 pDC，低于示例要求，保留未测原因。各自推断的结果集不同 |
| [跨组学预测](references/omics-analysis.md#同一样本的两种组学) | [mixOmics](scripts/omics_blocks.R) | [scikit-learn](scripts/omics_blocks.py) | nutrimouse 的 40 只小鼠、21 项脂肪酸，固定五折和两个成分，双方各有 8 项留出误差低于训练均值基线 |
| [配对检出](references/omics-analysis.md#检出覆盖与配对缺失) | [覆盖表](scripts/omics_de.R) | [覆盖表](scripts/omics_de.py) | MSnbase 的 689 行、16 通道中有 770 个缺失，两端均有 301 行满足演示的全部 8 对 |
| [拟时序](references/omics-analysis.md#分支内排序比较) | [Monocle 3](scripts/omics_trajectory.R) | [Scanpy DPT](scripts/omics_trajectory.py) | Paul15 小鼠造血子集共 1,262 个细胞。按细胞 ID 对齐后分支内秩相关为 0.925，R 复用了 Scanpy 的 UMAP |
| [供者分折与排名](references/omics-analysis.md#统计与建模) | [rsample 与排名](scripts/model_eval.R) | [scikit-learn 与排名](scripts/model_eval.py) | ChickWeight 的 50 个个体、578 次观测双向交接五折表。另用[并列例子](references/research.md#固定候选池比较排名)核对两端命中上下界 |
| [本地富集](references/science.md#候选列表与本地富集) | [phyper](scripts/science_enrichment.R) | [离线 ORA](scripts/science_enrichment.py) | 同一小型 GMT 中三个受检集合，两端 BH 校正一致，零命中集合计入校正 |

[批次整合](references/single-cell.md#批次与整合)另用同一批 320 个模拟细胞分别试跑 RPCA 和 Harmony，计算完成后仍有批次分离。其余方法的验证范围见各节。按[实践反馈](references/improvement.md#分析任务的实践反馈)分开记录脚本可用性、项目复核和科学结论。

在仓库根目录按修改范围运行 `python -m unittest discover -s tests` 和对应的 R 测试，例如 `Rscript --vanilla tests/test_omics_cluster.R`。Windows 先参考 [R 环境](#r-环境)。核实所需包均已安装，并检查是否有跳过的测试。PDF 相关测试使用安装了 PyMuPDF 和 Pillow 的解释器。[场景量取测试](tests/blender_scene.py)单独用 `& $blender --background --factory-startup --disable-autoexec --python-exit-code 1 --python tests/blender_scene.py` 运行，会生成临时场景。

## Zotero 文献库

[查询脚本](scripts/zotero_lookup.py)只读本机库。`--audit` 查未分类与疑似重复，`--preprints` 用 PyMuPDF 读取 PDF 首页筛候选。默认库被锁时用桌面端本地接口。仅查发表可[直接核对版本](references/science.md#核对预印本版本)，无需访问馆藏。

[选定收藏或精读](references/reading.md#用户选定后)后才入库。[写入与回读](references/reading.md#写入与回读)需桌面端可用且有授权。周检核实发表即可更新题录，取得并验证出版版全文后才替换旧 PDF。旧件有批注、笔记或引用依赖就保留两版。文献库和授权信息留在本机。

## 跨 Agent 共享记忆

本机各客户端共用[同一个入口](scripts/shared_memory.py)。[接续项目](references/knowledge.md#接续与记忆)时先看项目决定，再看同主题通用约定。新加别名也能查旧记录，遇冲突保留各自出处。新经验先进入候选，用户确认后才生效。

命令行用 Python 3.12 即可。需要 MCP 的客户端可在独立环境安装 `mcp>=1.12,<2`，把 stdio 服务 `personal_agent` 的命令设为该环境的 Python，参数依次为 [shared_memory.py](scripts/shared_memory.py) 的绝对路径、`serve`。它提供 `recall`、`propose` 和三个公开数据查询工具 `gene_evidence`、`search_papers`、`preprint_history`。确认和停用决定走[本机命令](references/knowledge.md#提交与处理候选)。不启动网络监听。

Windows 数据目录为 `%LOCALAPPDATA%\PersonalAgent`。决定保存在 `shared.sqlite3`。可在同目录用 `sources.json` 指向已有课题页、工作日志和技能规则，例如 `{"示例课题":{"aliases":["示例"],"files":["D:/Example/WORKLOG.md"]}}`。只有指定项目和关键词后才查对应文件的片段。库、来源配置和私人内容均留在仓库外。项目“科研工作流”登记本包的 `SKILL.md` 后，还会跟随入口直链补齐本包 `references` 下的指南。其他项目只查列出的文件。关键词命中给出行号和可用的小节名。

## 和 Dot 一起用

先在 [ChatGPT 打开 Dot](https://chatgpt.com/dots)，再从桌面端的 Dot 资料页[连接本机](https://learn.chatgpt.com/docs/dots/computers-and-apps)。电脑在线、桌面应用打开时，可把下面这段发给 Dot。

> 接续我的科研、周报和知识库任务时，需要本机材料就交给这台电脑的 Codex，用 `$personal-agent`。带上我的原始要求、适用项目、材料位置和本次允许的操作。记住我明确的长期偏好和项目决定，标明适用范围。临时要求只用一次。收到纠正时交回原任务处理，技能改法先给我看。先做一次只读试跑，告诉我本机实际读到的技能标题，以及它会怎样处理“上周说这次把文献放进周报，本周只说照旧”。不要再建定时任务。

试跑应由本机 Codex 报出入口标题，说明本周只整理工作 Notebook。Dot 的[私人笔记](https://learn.chatgpt.com/docs/dots/tasks-and-memory)和 Codex 记忆分别管理。项目原始依据沿用已有日志或 Obsidian 链接。

## 本机复盘

启用时在 Windows 创建 `%LOCALAPPDATA%\PersonalAgent\Review`，让本机 Codex 按[后台复盘](references/improvement.md#后台复盘)处理空标记和待审候选。只有明确交给本技能且出现纠正或返工的任务才留标记。计划可以另行指定需要[跟踪的 GitHub 项目](references/engineering.md#github-项目跟踪)，每周只读检查版本与实际影响。无新事项时安静结束。停用时暂停该计划并移走复盘目录。

## 吸纳了哪些项目

周检覆盖 **14 个方法与技能仓库、7 个[课程与教材](#课程与教材)仓库、6 个住宅相关仓库**。 来源列的固定版本指向当时参考的材料。只借鉴过方法且没有保留准确提交号时，链接指向项目或子目录。周检记录的是最近看过的上游版本，实际采用范围看第三列。

公开指南随对应步骤标出，未另设周检。科研部分补充了 [Crossref 的预印本关系](references/science.md#核对预印本版本)、[Cochrane 的研究与报告区分](references/reading.md#研究与版本去重)及各分析工具的官方示例。知识与协作吸纳 [Obsidian 和 JSON Canvas](references/knowledge.md#移动笔记与核对视图)、[W3C PROV 的来源关系](references/knowledge.md#交接未完任务)与 [Agent Skills 的对照试用](references/improvement.md#验证)。工程与住宅按 [Slurm](references/engineering.md#slurm-数组与失败步骤)、[Blender](references/design.md#核对源件和导出尺寸) 和 [glTF 与 Three.js](references/design.md#网页漫游) 的实际接口核对。

### 科研、知识与协作

| 来源 | 保留的长处 | 在本项目中的落点 | 周检范围 |
| --- | --- | --- | --- |
| [Nature Skills](https://github.com/Yuan1z0825/nature-skills/tree/4924448ea5bead6c0727f2bd28adf98a16cc32b1/skills) | 检索、取全文、读图、论文卡、核引、统计、绘图、润色、审稿 | [阅读与核引](references/reading.md)和[稿件与图](references/research.md#稿件与图)复用同一版本的原文，9 个专项按需调用，共用 `nature-shared` 资料 | 默认分支 |
| [Supervisor-Skills](https://github.com/HKUSTDial/Supervisor-Skills/tree/30759eb2fb907f7263cbae40e2d9720f5294a526) | 选题、基准比较、方法论文 | [研究判断](references/research.md)串联竞争解释、可比对照与图表，按需调用本机精简的 3 个专项（沿用其 CC BY-NC-SA 4.0 声明） | 默认分支 |
| [Google DeepMind Science Skills](https://github.com/google-deepmind/science-skills/tree/370f8f33e5bb27dffe8289ea9bdec436686613ce/skills) | 按问题选库，核对来源和原始证据 | [本地查询实现](references/science.md)覆盖 12 个数据库、5 个文献来源和离线富集 | 默认分支 |
| [Ning · codex-omics-skills](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills) | 分文库质控、竞争标记、空间平台与区域置换 | [单细胞注释](references/single-cell.md#注释与标记)与[邻域分析](references/spatial.md#切片内邻域)独立实现，原有条目保留 38 条，[更新 6 条、新增 15 条](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills)，共 59 条 | 默认分支 |
| [GPTomics · bioSkills](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a) | 区分丰度与表达、先判断混杂、区分点位和细胞 | [单细胞](references/single-cell.md)和[空间组学](references/spatial.md)借鉴选型，索引 29 项，原库已归档 | 默认分支 |
| [K-Dense · Scientific Agent Skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills) | 计数层、元数据对齐与分组求和 | 改编 [pseudobulk](scripts/omics_pseudobulk.py)，索引 58 项。三家[备查目录](references/omics-catalog.md)合计 146 条 | 默认分支 |
| [Obsidian Skills](https://github.com/obsidianmd/obsidian-skills/tree/43d0e1faa2c671b07264cfd5e2406d6f5745eba5/plugins/obsidian/skills) | 保留笔记属性、双链和原有知识结构 | [整理与教学](references/knowledge.md#整理-obsidian)，按原生格式核对 Markdown、Bases 和 Canvas，客户端运行时可用 CLI | 默认分支 |
| [TalosBrain](https://github.com/Hanhan758/talosbrain) | 本地知识来源与跨客户端交接，参考 v1.2.0 片段和[按需补证](https://github.com/Hanhan758/talosbrain/blob/cff1ad40ad6739af3b338671ed92976d3a6485f8/docs/sovereign-dual-brain/docs/RFC-001-sovereign-dual-brain.md#L120-L155) | [共享记忆](scripts/shared_memory.py)先取项目决定，再定位原文。关键词过滤有提示，候选可与生效决定的出处对照 | 默认分支 |
| [Matt Pocock Skills](https://github.com/mattpocock/skills) | 从关键取舍追问，用迁移练习判断理解 | [选题与追问](references/research.md#选题与追问)、[接续教学](references/knowledge.md#接续教学)和[复盘](references/improvement.md) | 默认分支 |
| [Lauren Tan · pstack](https://github.com/cursor/plugins/tree/main/pstack) | Reframe、Sharpen、独立提案、分工、找反例、[任务接续](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/poteto-mode/playbooks/session-pickup.md)、同条件评测与纠正复盘 | 融入[研究判断](references/research.md#选题与追问)、[协作](references/knowledge.md#协作与交接)、[复盘与盲评](references/improvement.md#验证)和[性能比较](references/engineering.md#性能与复现)，按需借鉴方法，未安装整套命令 | `pstack` |
| [Superpowers](https://github.com/obra/superpowers) | 独立分工、定位原因、审查反馈、核实完成情况 | [协作与交接](references/knowledge.md#协作与交接)、[工程追溯](references/engineering.md)和[独立复核](references/research.md#模拟审稿与意见复核)，借鉴方法，未安装整套插件 | 默认分支 |
| [Harness²](https://github.com/google-research/harness2) | 重现原问题，用[未参与修订的任务](https://github.com/google-research/harness2/blob/6868817518876de8fd170c6a8354daca273b6191/docs/EXPERIMENTS.md#task-partitions)检查能否迁移 | [改进与验证](references/improvement.md#验证)，未部署递归运行框架 | 默认分支 |
| [Ponytail](https://github.com/DietrichGebert/ponytail) | 只做会改变下一步的检查，控制修订范围，本机插件基于 [v5.4.0](https://github.com/DietrichGebert/ponytail/releases/tag/v5.4.0) | [工程判断](references/engineering.md)和[技能修改](references/improvement.md#修改)，插件及钩子单独管理 | 正式版 |
| [ANWS](https://github.com/Haaaiawd/ANWS) | 从实际交付包追查版本与关联文件，保留[原脚本出处](https://github.com/Haaaiawd/ANWS/tree/7adac294712618748be00974c3eca35a7ea7f8aa/.agent/skills/git-forensics/scripts) | [Git 共改与复杂度热点](references/engineering.md#git-漏改与回归)提供两个改编脚本。上游改名后关注 nexus-mapper 和 nexus-query 的 git_detective.py | 默认分支 |

本机 Nature 论文卡预处理已适配 Reader 的 `paper.title`、`blocks[].original_text` 和原图页码。该适配在本机 Nature 扩展，当前仓库只保留[交接规则](references/reading.md#从论文到课题)。更新专项后若出现空正文，先检查上述字段。

本机 Codex 的 [Nature 绘图](https://github.com/Yuan1z0825/nature-skills/tree/f8896bc3cd762aedb1cd5297174574ea9e36da18/skills/nature-figure)已在原版基础上更新[配对热图示例](https://github.com/Yuan1z0825/nature-skills/pull/310)和[期刊图标题间距检测](https://github.com/Yuan1z0825/nature-skills/pull/315)。用 Python 侧的 43 项上游测试核对模板、间距和面板对齐，另检查实际 PDF 中的上下标。仓库保存[绘图与文字衔接规则](references/research.md#科研绘图与展示)，专项在个人电脑单独安装。

### 课程与教材

按问题进入对应步骤。课程提供练习思路，实际分析的输入、代码与验证范围见各模块。周检跟踪讲义来源，课堂数据和作业答案不随本库分发。

| 来源 | 适用问题 | 在本项目中的落点 | 周检范围 |
| --- | --- | --- | --- |
| [Stanford CS146S](https://github.com/mihail911/modern-software-dev-assignments) | [第 3 周](https://github.com/mihail911/modern-software-dev-assignments/blob/master/week3/assignment.md)的技能在什么情况下容易误触发？ | [复盘](references/improvement.md#复盘)定位第一次偏离，改动入口后用正例、近似反例和完整任务[验证](references/improvement.md#验证) | 默认分支 |
| [MIT Missing Semester](https://github.com/missing-semester/missing-semester) | [智能体分工](https://missing.csail.mit.edu/2026/agentic-coding/)与[程序排障](https://missing.csail.mit.edu/2026/debugging-profiling/)各从哪一步开始？ | [修改](references/improvement.md#修改)时选对规则位置，[性能比较](references/engineering.md#性能与复现)先核对输出再定位耗时 | 默认分支 |
| [Harvard Chan · 单细胞](https://github.com/hbctraining/Intro-to-scRNAseq) | [聚类](https://hbctraining.github.io/Intro-to-scRNAseq/lessons/10_clustering.html)簇数一样，成员也一样吗？ | [分辨率敏感性](references/single-cell.md#分辨率敏感性)固定近邻图，追踪细胞去向 | 默认分支 |
| [Harvard Chan · pseudobulk](https://github.com/hbctraining/Pseudobulk-for-scRNAseq-Quarto) | [细胞与样本两种检验](https://hbctraining.github.io/Pseudobulk-for-scRNAseq-Quarto/lessons/09_DE_comparisons.html)为何给出不同结果？ | [表达差异检验](references/single-cell.md#表达差异检验)核对独立重复和供者间方向 | `lessons` |
| [Cambridge · 单细胞讲义](https://github.com/bioinformatics-core-shared-training/SingleCell_Seurat_Base) | [2026 年 4 月课程](https://github.com/bioinformatics-core-shared-training/SingleCell_RNAseq_Apr26)里连续状态的变化会被大类比例掩盖吗？ | [Milo 邻域差异丰度](references/single-cell.md#邻域差异丰度)按样本比较局部计数 | `Markdowns` |
| [Theis Lab · Single-cell Best Practices](https://github.com/theislab/single-cell-best-practices) | 怎样核实计数层和骨髓细胞顺序？ | [R 与 Python 交接](references/single-cell.md#质控交接)对齐细胞和基因，[轨迹与谱系](references/omics-analysis.md#轨迹与谱系)核对起点及分支内排序 | `jupyter-book` |
| [Satija Lab · Seurat](https://github.com/satijalab/seurat) | [WNN](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis) 和 [RCTD](https://satijalab.org/seurat/articles/spatial_vignette) 的权重各指什么？ | [同细胞 RNA 与蛋白](references/omics-analysis.md#同细胞-rna-与蛋白)看模态贡献，[空间反卷积](references/spatial.md#空间映射与反卷积)看点位混合及参考覆盖 | `vignettes` |

[Stanford CS224W](https://web.stanford.edu/class/cs224w/) 按课表找异质图和知识图谱课程。做[异质图对照](references/omics-analysis.md#异质图对照)时，固定数据划分与候选集，再比较保留或合并关系类型的结果。课程页按需查阅。

### 住宅工具来源

| 来源 | 用途 | 实际接入 | 周检范围 |
| --- | --- | --- | --- |
| [Architectural Concept Design](https://github.com/Mhrnqaruni/ai-agent-skill-architectural-concept-design) | 住宅概念设计、平立剖面与动线检查 | [建筑方案](references/design.md#从需求设计住宅)调用项目技能 | 默认分支 |
| [House Plan Designer](https://github.com/ZWD11/house-plan-designer) | 带尺寸的图纸转交互装修页 | [还原户型](references/design.md#从户型图还原)调用项目技能 | 默认分支 |
| [Pascal 3D](https://github.com/pascalorg/editor/tree/main/skills/pascal-3d) | 编辑与保存建筑场景 | [项目技能](references/design.md#编辑-pascal-场景)与 CLI 分别核对，[新版洞口预览](https://github.com/pascalorg/editor/commit/86cd789058fdd7f9363464b737065d2e26858017)依赖实际 MCP 工具。缺少时只读比对 | `skills/pascal-3d` |
| [堪舆子 · fengshui-master](https://github.com/voidforall/fengshui.skill/tree/v3.2.1/skills/fengshui-master) | 传统风水解读与择日 | [布局偏好](references/design.md#风水与偏好)按需调用，保留工程判断的独立性 | 正式版 |
| [Sculta](https://github.com/wrong-nebula/sculta) | 参数建模、部件检查、导出 GLB | [保留原有参数件](references/design.md#家具与网页漫游)，本机 0.4.7 保留，[0.5.1](https://github.com/wrong-nebula/sculta/releases/tag/v0.5.1) 命令行并行用于剖面与异面拉伸，MCP 单独管理 | 正式版 |
| [SimsHouse](https://github.com/ch-bas/threejs-sims-house-builder) | 住宅编辑、寻路与入住模拟 | [比对模拟布局与原图](references/design.md#住户动线模拟)，区分活动记录和重建路线 | 默认分支 |

[Blender](https://www.blender.org/releases/5-2/) 是新建模型与渲染的默认工具，原生流程由我们自行维护，参考[官方命令行](https://docs.blender.org/manual/en/latest/advanced/command_line/arguments.html)与 [glTF 导入导出](https://docs.blender.org/manual/en/latest/addons/scene_gltf2.html)。另查 [5.2 LTS 的 Windows 版本](https://download.blender.org/release/Blender5.2/)与 [Pascal CLI](https://www.npmjs.com/package/@pascal-app/cli) 的正式版本。两者独立于 GitHub 来源计数。

### 怎样跟进更新

[上游检查](scripts/check_upstreams.py)读取上方带有「周检范围」的来源表，按默认分支、指定子目录或正式版检查。周六先看上次以来的变化，再按第三列找到可能受影响的实际用法。[比较与取舍](references/engineering.md#github-项目跟踪)通过后，按授权合并相关部分，保留定制、出处和原有验证范围。

在仓库根目录运行 `python -X utf8 scripts/check_upstreams.py` 只显示状态与差异链接。加 `--record` 时只保存成功查询的版本到本机 PersonalAgent 目录，失败项保留上次记录。新增来源时在对应表追加一行，首列放 GitHub 链接，末列填“默认分支”“正式版”或用行内代码写 main 分支内的目录。

## 外部导航

[Awesome](https://github.com/sindresorhus/awesome) 仅作资源导航。已有 [Trellis](https://github.com/mindfold-ai/Trellis) 的项目沿用项目约定。Biomni 的下载包未纳入，Antigravity 全库未引入。Dot 负责转交本机任务，Zotero 负责文献管理，均不计入上表。

## 许可范围

本仓库的原创代码和文档采用 [MIT + No Capture License 1.1](LICENSE)（`LicenseRef-MITNC-1.1`）。本许可不改变仓库访问权限。已取得副本且未被条款排除的使用者可以修改、分发和商用，复制或分发时须保留版权声明、完整许可及相关标识。该许可不属于 OSI 认可的开源许可。

NC 指 No Capture。第 2 条根据公开作品训练、科研能力限制和模型访问条件等行为界定被排除方，并规定例外与恢复条件。具体范围以[仓库许可原文](LICENSE)为准。[上游版本说明](https://github.com/the-shop/mitnc/blob/v1.1/README.md)

下列三个改编脚本沿用各自的上游许可声明。课程、外部项目、数据及单独安装的工具由各自权利人授权。

## 脚本许可

[pseudobulk 汇总](scripts/omics_pseudobulk.py)改编自 K-Dense 的 Scanpy 技能，改用 SciPy 稀疏矩阵汇总。[来源与许可](scripts/LICENSE-K-Dense.txt)保留该技能及仓库的许可声明。

科研查询为独立实现。参考 Google LLC 2026 年发布的 [Science Skills](https://github.com/google-deepmind/science-skills#licensing--disclaimer) 的工作方法，增加人鼠关系、历史题名查重和本地候选背景分析。未打包上游脚本或数据库。使用第三方数据时请遵守[对应数据源的条款](https://github.com/google-deepmind/science-skills/blob/main/SKILL_LICENSES.md)。

[共改分析](scripts/git_forensics.py) 和 [热点分析](scripts/git_hotspots.py) 改编自 ANWS，保留[原 MIT 声明](scripts/LICENSE-ANWS.txt)。该声明适用于这两个脚本。
