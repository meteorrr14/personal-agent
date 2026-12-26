# Personal Agent 1.0

个人工作流。用 [`$personal-agent`](SKILL.md) 加任务描述，或在本机总指令中约定每项新任务先看[工作流目录](SKILL.md#工作流目录)。同一任务沿用已读内容，接续时先查项目决定。选中主流程后，只在需要时调用其他模块，最后按实际交付物核对。

## 功能目录

点模块看子模块，点子模块到具体做法。也可以搜软件名、输入或想得到的结果，例如 `Zotero`、`H5AD`、`独立验证`。

| 模块 | 工作流 | 你可以这样问 |
| --- | --- | --- |
| [科研思考](#科研思考) | 明确问题 → 比较解释 → 选对照 → 限定结论 | 这个想法和最新预印本差在哪？哪组对照最值得补？ |
| [科研证据](#科研证据) | 检索 → 核对版本与原文 → 查重或精读 | 查 GATA1 的人鼠同源、调控证据和论文，哪些已在 Zotero？ |
| [数据分析](#数据分析) | 确认输入 → 选方法 → 质控分析 → 核对分母 | 老年组的变化来自细胞比例，还是同类细胞内部的表达？ |
| [科研表达](#科研表达) | 定位原图或结果 → 撰写绘制 → 核对图文 | 先译图 2b 图注，再写一段能放进文献报告的结论。 |
| [知识与记忆](#知识与记忆) | 接续决定 → 找原始材料 → 整理与回读 | 接着上次的课题决定，把这个公开数据练习补进原笔记。 |
| [协作与进化](#协作与进化) | 分工或独立比较 → 复核分歧 → 交付与复盘 | 两位助手的判断相反，帮我追到原始依据。 |
| [住宅与建模](#住宅与建模) | 看原图与尺寸 → 选设计工具 → 核对实际场景 | 用这张户型图做一个能拖动家具的网页，保留原来的墙体。 |
| [工程与更新](#工程与更新) | 定位版本 → 比较变化 → 试用与取舍 | 建模工具更新了，之前的柜子能直接沿用吗？ |

[安装与使用](#使用) · [组学方法目录](references/omics-catalog.md) · [来源与借鉴](#吸纳了哪些项目) · [补充目录](#补充目录)

**怎么看使用方式**　「流程」由 Agent 结合材料完成。「工具」有配套脚本或本机接口，可用范围见对应指南。「扩展」需要相应专项技能或应用。「备查」可以查到方法和输入条件，实际使用前需另行验证。定时执行需单独配置。

### 科研思考

| 子模块 | 具体功能 | 使用方式 |
| --- | --- | --- |
| [选题与创新性](references/research.md#选题与追问) | 对照最接近的正式论文和预印本，区分数据、方法与验证上的增量。 | 流程＋扩展 |
| [问题重构与验证](references/research.md#选题与追问) | 用 Reframe 找到真正要回答的问题，用 Sharpen 明确关键假设、可检验对照和会改变判断的结果。 | 流程 |
| [方案追问](references/research.md#选题与追问) | 按需逐轮讨论关键取舍，指出哪些新信息会改变建议，收束为已定事项与待验证假设。 | 流程 |
| [实验设计与统计](references/research.md#比较实验) | 确定独立单位、对照、配对和留出方式，检查混杂、泄漏与不确定性。 | 流程＋扩展 |
| [模型评测与排名](references/research.md#比较实验) | 对齐候选池、评分方向、调参预算和随机种子，区分全局 Top 与分支内排名。 | 流程＋扩展 |
| [独立验证与结论边界](references/research.md#比较实验) | 排除重复队列和训练先验，分清关联、预测和因果，选择能区分竞争解释的验证。 | 流程 |

[返回目录](#功能目录)

### 科研证据

| 子模块 | 具体功能 | 使用方式 |
| --- | --- | --- |
| [文献检索](references/science.md#查文献与版本) | 按主题和日期检索 PubMed、Europe PMC、OpenAlex、arXiv、bioRxiv，按标识合并记录。 | 工具 |
| [每日荐文](references/reading.md#每日推荐) | 从在研问题挑选 1–2 篇新作，附原文和推荐理由。只查重，不自动入库。 | 流程＋工具 |
| [基因、蛋白与同源](references/science.md#查基因与证据) | 按物种解析符号和 ID，批量注释，核对人鼠同源、蛋白条目和结构预测。 | 工具 |
| [表达、调控与通路](references/science.md#查基因与证据) | 查组织表达、基序、结合证据、蛋白关联、GO、通路和疾病关联。可联查论文及馆藏。 | 工具 |
| [Zotero 查重与盘点](references/reading.md#zotero) | 按 DOI、PMID、arXiv、题名或条目键找原文与 PDF，列分类、未分类及疑似重复。 | 工具 · 只读 |
| [收藏与精读入库](references/reading.md#用户选定后) | 只处理选中的文章，复用或新增题录、归类、补可获取的全文。收藏不触发精读。 | 流程＋扩展 |
| [预印本追踪与周检](references/reading.md#预印本周检) | 查历史题名和正式发表线索，确认后更新题录。正式全文核验后再换旧 PDF，保护批注和引用。 | 工具＋扩展 |
| [原图与正文精读](references/reading.md#从图到结论) | 定位原页、图注与结果段，按指定子图解释设计、趋势和局限，复用原文定位。 | 流程＋扩展 |
| [引用核验](references/reading.md#核对引用) | 交叉核对文献是否存在、所引版本是否正确、原文是否支持引用句。 | 流程＋扩展 |

[数据库与命令示例](#科研数据库与检索) · [Zotero 写入条件](#zotero-文献库) · [返回目录](#功能目录)

### 数据分析

| 子模块 | 具体功能 | 使用方式 |
| --- | --- | --- |
| [方法选型](references/omics-catalog.md) | 从研究问题、平台、文件或软件名找备选，比较必需输入、上游示例与验证范围。 | 流程＋备查 |
| [单细胞读入与质控](references/single-cell.md#接手数据与质控) | 核对 H5AD 数据层、细胞键和文库归属，判断双细胞、异常和缺测如何影响纳入。 | 流程 |
| [细胞注释与 marker](references/single-cell.md#注释与标记) | 分样本比较簇内外检出率，统计两个标记在同一细胞内的共检出。按成员重算[合并后的点图](references/single-cell.md#标记点图)。 | 工具＋流程 |
| [细胞组成与差异丰度](references/omics-catalog.md#丰度与表达) | 明确母群分母、独立重复和未捕获的处理，比较 Milo、scCODA 等选项。 | 流程＋备查 |
| [pseudobulk 汇总](references/single-cell.md#组成与表达) | 按个体、细胞类型和条件汇总原始计数，输出计数表和样本表。差异检验另选模型。 | 工具 |
| [候选基因与富集](references/science.md#候选列表与本地富集) | 结合候选、实际背景和本地 GMT 做离线 ORA，核对命中成员、覆盖率和多重校正。 | 工具 |
| [空间平台与映射](references/spatial.md#按观察单位选分析) | 区分 Visium 点位、HD 分箱、Xenium 或 CODEX 分割细胞，区分 [Xenium 实测与插补](references/spatial.md#xenium-标签与点图)，按输入选择反卷积或标签转移。 | 流程＋备查 |
| [切片内邻域](references/spatial.md#切片内邻域) | 用分割细胞坐标按半径建图，计算指定类型间的邻边数，做整片或分区置换。 | 工具 · 模拟验证 |
| [轨迹与谱系](references/omics-catalog.md#轨迹与谱系) | 查拟时序、RNA 速度、命运倾向和克隆追踪，区分所需方向证据与谱系信息。 | 备查 |
| [调控与通讯](references/omics-catalog.md#调控与通讯) | 查转录因子网络、调控活性、配体受体和代谢物相关分析。 | 备查 |
| [多组学与统计专题](references/omics-catalog.md#多模态与专题) | 查 scATAC、VDJ、多模态与扰动数据分析。另有[蛋白与代谢](references/omics-catalog.md#蛋白与代谢)、[遗传](references/omics-catalog.md#遗传与基因组)、[建模](references/omics-catalog.md#统计与建模)。 | 备查 |

[三项本机工具的输入与实测范围](#单细胞与空间组学) · [全部组学方法来源](references/omics-catalog.md) · [返回目录](#功能目录)

### 科研表达

| 子模块 | 具体功能 | 使用方式 |
| --- | --- | --- |
| [文献报告与精读卡](references/reading.md#从论文到课题) | 按周报样例梳理研究流程、逐图结论与项目适用性。明确需要时再做结构化论文卡。 | 流程＋扩展 |
| [论文结构与论证](references/research.md#稿件与图) | 把贡献逐项对应到方法、对照和图表，找出证据缺口与过强表述。 | 流程＋扩展 |
| [论文润色与修订](references/research.md#稿件与图) | 按指定范围修改，核实版本、数字、过滤条件与限定语，保留已认可的写法。 | 流程＋扩展 |
| [科研绘图与展示](references/research.md#稿件与图) | 局部调整可编辑源稿或脚本，检查 PDF 与图片导出，整理适合 PPT 的分类表。 | 流程＋扩展 |
| [模拟审稿与意见复核](references/research.md#稿件与图) | 按需独立评审，核对数字及图文一致性，回查意见依据，定位应改动的结果或原文。 | 流程＋扩展 |

[返回目录](#功能目录)

### 知识与记忆

| 子模块 | 具体功能 | 使用方式 |
| --- | --- | --- |
| [项目接续与共享记忆](references/knowledge.md#接续与记忆) | 先查完整决定，再按关键词定位原文。复盘时并列新旧出处。确认、停用和替代由用户决定。 | 工具＋流程 |
| [Obsidian 整理](references/knowledge.md#整理-obsidian) | 维护现有目录、属性、双链、Bases 和 Canvas，检查移动笔记影响的读写入口。 | 流程＋扩展 |
| [方法沉淀与练习](references/knowledge.md#组学实作与知识库) | 按要求将可复算例子补进原技术章节，保留输入、判断、结果和迁移条件。 | 流程 |
| [接续教学](references/knowledge.md#接续教学) | 根据已有记录和作答找起点，换情境练习，区分记住结论与掌握判断方法。 | 流程 |
| [每周工作 Notebook](references/knowledge.md#每周工作-notebook) | 对照上期计划与本周证据，整理进展和下周计划，写回原目录。默认与文献报告分开。 | 流程＋扩展 |
| [心情记录](references/knowledge.md#心情记录) | 先交流再按意愿简记，区分本人自评、实际事件与对话推断。 | 流程 |

[共享记忆配置](#跨-agent-共享记忆) · [返回目录](#功能目录)

### 协作与进化

| 子模块 | 具体功能 | 使用方式 |
| --- | --- | --- |
| [多 Agent 分工](references/knowledge.md#协作与交接) | 拆开独立问题，明确输入、交回证据和写入范围，按依赖顺序汇总。 | 流程 |
| [方案独立比较](references/knowledge.md#协作与交接) | 同一问题有多条可行路线时，按相同材料分别提出方案，再根据实际效果取舍。 | 流程 |
| [分歧复核与交接](references/knowledge.md#协作与交接) | 找出影响判断的版本或口径差异，按需独立复核，交接未完事项和下一步。 | 流程 |
| [Dot 接续](#和-dot-一起用) | 让 Dot 转交本机 Codex，带上原始要求、材料位置与操作范围，返回依据和结论。 | 扩展 |
| [任务与后台复盘](references/improvement.md#后台复盘) | 从返工与共享候选中定位可复用的改法，按需汇报，等待用户决定。 | 流程＋工具 |
| [技能修订与验证](references/improvement.md#修改) | 授权后合并同类规则、保留定制和署名，用原案例和受影响的相邻请求[验证](references/improvement.md#验证)，主观差异难判时再做盲评。 | 流程 |

[本机复盘配置](#本机复盘) · [返回目录](#功能目录)

### 住宅与建模

| 子模块 | 具体功能 | 使用方式 |
| --- | --- | --- |
| [住宅概念设计](references/design.md#从需求设计住宅) | architectural-concept-design 从地块和生活需求推演平面、立面、楼梯与动线，检查后按需出图。 | 项目扩展 |
| [户型还原与装修](references/design.md#从户型图还原) | house-plan-designer 从图片、CAD 或 PDF 定标还原，生成可移动家具的 2D/3D 设计器。[动线模拟](references/design.md#住户动线模拟)另核对实际布局。 | 项目扩展 |
| [Pascal 可编辑场景](references/design.md#编辑-pascal-场景) | 按实际连接的工具比对门窗尺寸和净宽，编辑后读回目标版本。 | 项目扩展 · 需连接 |
| [Blender 原生场景与渲染](references/design.md#blender-原生场景) | 新建模型和渲染默认用 Blender，保存可编辑 .blend，按用途用 bpy、Cycles 或导出网页 GLB。 | 默认 · 需原生程序 |
| [Sculta 参数化建模](references/design.md#家具与网页漫游) | 维护已有 .sculta 和指定参数件，检查部件尺寸与剖面，通过 GLB 交给 Blender 或 Three.js。 | 项目扩展 |
| [风水与布局偏好](references/design.md#风水与偏好) | 明确要求时用 fengshui-master 做传统解读，将选定的布局偏好带回设计。 | 项目扩展 |

项目扩展由工作区提供。见[住宅指南](references/design.md)和[住宅工具来源](#住宅工具来源)。仓库只提供工作流，不附带这些应用或私人模型。

[返回目录](#功能目录)

### 工程与更新

| 子模块 | 具体功能 | 使用方式 |
| --- | --- | --- |
| [运行与集群排查](references/engineering.md#交付与运行) | 对照本机、打包内容、远端入口和日志，区分提交、启动、完成、回传与正式评价。 | 流程 |
| [Git 共改与热点](references/engineering.md#git-漏改与回归) | 用提交记录找可能漏改的配套文件，结合复杂度定位反复变化的代码。 | 工具 |
| [性能与复现](references/engineering.md#性能与复现) | 确认两组完成的工作与产物相当，再比较耗时、内存、体积和重复运行波动。 | 流程 |
| [GitHub 项目跟踪](references/engineering.md#github-项目跟踪) | 查实际运行版本和上游变化，按需隔离试用，保留定制与可恢复的旧版本。定期检查只读。 | 流程 |

[返回目录](#功能目录)

### 补充目录

新增功能时，先按要解决的问题找现有子模块。同一个判断只在主指南维护，跨模块直接链接。新增独立用途再加一行，写清**子模块、具体功能、使用方式**，子模块名链接到实际指南或工具。

例如以后接入新的轨迹方法，先在[组学方法目录](references/omics-catalog.md#轨迹与谱系)补输入条件和上游出处。实际接入脚本后再标为工具，写明验证到哪一步。借鉴新的外部项目时，同步补充[来源与落点](#吸纳了哪些项目)。

[返回目录](#功能目录)

## 使用

首次安装到空目录需要仓库读取权限。

```sh
git clone https://github.com/meteorrr14/personal-agent.git "$HOME/.agents/skills/personal-agent"
```

已用 Git 安装时，确认本地改动后用 `git -C "$HOME/.agents/skills/personal-agent" pull --ff-only` 更新。在新会话中使用 [`$personal-agent`](SKILL.md) 加任务描述。

按北京时间，每天 09:00 推荐 1–2 篇与当前课题有关的新文章，宁缺毋滥。文献报告独立交付。每周六 18:00 将工作 Notebook 写回 Obsidian，汇报 PPT 由本人制作。定时任务由本机 Codex 单独启用，装上技能不会自动创建计划。

## 科研数据库与检索

用一个[查询入口](references/science.md)联查 Ensembl、UniProt、HPA、GTEx、STRING、Reactome、QuickGO、JASPAR、UniBind、ENCODE、AlphaFold DB 和 Open Targets。支持人鼠同源核对、批量注释及本地 GMT 富集。文献检索覆盖 PubMed、Europe PMC、OpenAlex、arXiv 和 bioRxiv，支持 bioRxiv 与 medRxiv 版本追踪。联网只提交获准检索的公开标识与关键词。批量注释会逐条查询，离线富集不传数据。

[查询脚本](scripts/science.py) 使用 Python 3.12 标准库，在仓库根目录可直接试用。

```sh
python scripts/science.py gene GATA1 --species human --sources orthologs,reactome,papers --context megakaryocyte --zotero
python scripts/science.py papers "hematopoietic aging" --limit 2
```

例中的 `--zotero` 会直接用查到的论文在本机只读查重，也支持批量基因。不同基因命中同一篇文章时保留各自的关联，判断独立证据时只算一次。未配置本机库可去掉该参数。

## 单细胞与空间组学

[组学方法目录](references/omics-catalog.md)保留暂未使用的分析技能。按中文用途、软件英文名、平台或输入查找，打开对应原始指南和示例。目录区分上游资料、本机试用与课题验证。

按输入选模块。项目环境已满足依赖时直接复用。也可在独立的 Python 3.12 环境安装 `anndata==0.12.19`，包含这三个脚本需要的 Python 依赖。Windows 本机约定的独立解释器位置为 `%LOCALAPPDATA%\PersonalAgent\omics\Scripts\python.exe`。示例命令见对应指南。

| 工具 | 输入与输出 | 已核对到哪一步 |
| --- | --- | --- |
| [标记检出](scripts/omics_markers.py) | H5AD 计数层 → 分样本的簇内外检出率或同细胞双标记计数 | [公开教学子集](https://zenodo.org/records/15275834)中 10 个样本编号、两种标签、三个基因的 60 行结果与直接计算一致。另用 9,118 个细胞对照 FCGR3A、CLEC4C，20 组四种检出组合及共检出比例均与逐细胞计算一致 |
| [pseudobulk](scripts/omics_pseudobulk.py) | H5AD 计数层 → 全基因计数和分组信息 | 同一子集的 9,118 个细胞汇总为 20 列，按分组核对了 18,926 个基因的计数。不能据此认定有 10 位独立供者 |
| [切片内邻域](scripts/omics_spatial.py) | 分割细胞坐标表 → 指定类型对的邻边数与置换结果 | [模拟六点环](tests/test_omics_spatial.py)和分区、跨片、缺失等例子。尚未用真实切片验证 |

这些工具只在本地读取输入。批次整合、轨迹、反卷积和空间域等保留原方法入口及适用条件，按课题逐项验证。已有笔记承载原理与练习，技能维护可运行步骤。测试可在仓库根目录用 `python -m unittest discover -s tests -p "test_omics*.py"` 运行。缺少相应依赖时会跳过。

## Zotero 文献库

每日推荐只查重。明确选择“收藏”或“精读”后，自动复用或新建题录、按已有专题归类，并补齐可合法获取的正文 PDF。缺全文时保留题录并说明。只有选“精读”才进一步解读。

每周六北京时间 17:00 检查已入库的预印本。核实正式发表后立即在原条目上更新题录。暂时拿不到出版版全文就保留原 PDF，下周继续查。新 PDF 入库并验证完整可读后，才将对应的旧预印本附件移入回收站。旧件有批注、笔记或引用依赖时保留两版。

[只读查询脚本](scripts/zotero_lookup.py) 按 DOI、PMID、arXiv 编号和题名查找论文，`--audit` 列出未分类和疑似重复记录，`--preprints` 用 PyMuPDF 结合题录与 PDF 首页列出周检候选。写入使用 [Zotero 本地接口](https://www.zotero.org/support/dev/web_api/v3/local_api)，需要桌面端可用并有写入授权。文献库和授权信息留在本机。

## 跨 Agent 共享记忆

[按问题协作](references/knowledge.md#协作与交接)。例如核对一个候选基因，可分别查原始实验图、模型训练时用过的关系和留出队列结果。汇总时追到同一份材料，先排除重复来源和开发先验，再判断有哪些独立证据。冲突会改变结论时安排独立复核，最终图表和记录由指定的一方更新。

本机各客户端共用[同一个读写入口](scripts/shared_memory.py)。接手先按项目查已确认决定和原始出处。新的经验先进入候选，用户确认后才生效。同一项目、同一主题只返回当前决定，旧版保留替代关系。周六复盘同时看新候选和返工标记。

命令行用 Python 3.12 即可。需要 MCP 的客户端可在独立环境安装 `mcp>=1.12,<2`，把 stdio 服务 `personal_agent` 的命令设为该环境的 Python，参数依次为 [shared_memory.py](scripts/shared_memory.py) 的绝对路径、`serve`。它提供 `recall`、`propose` 和三个公开数据查询工具 `gene_evidence`、`search_papers`、`preprint_history`。确认和停用决定走[本机命令](references/knowledge.md#接续与记忆)。不启动网络监听。

Windows 数据目录为 `%LOCALAPPDATA%\PersonalAgent`。决定保存在 `shared.sqlite3`。可在同目录用 `sources.json` 指向已有课题页、工作日志和技能规则，例如 `{"示例课题":{"aliases":["示例"],"files":["D:/Example/WORKLOG.md"]}}`。只有指定项目和关键词后才查对应文件的片段。库、来源配置和私人内容均留在仓库外。

## 和 Dot 一起用

先在 [ChatGPT 打开 Dot](https://chatgpt.com/dots)，再从桌面端的 Dot 资料页[连接本机](https://learn.chatgpt.com/docs/dots/computers-and-apps)。电脑在线、桌面应用打开时，可把下面这段发给 Dot。

> 接续我的科研、周报和知识库任务时，需要本机材料就交给这台电脑的 Codex，用 `$personal-agent`。带上我的原始要求、适用项目、材料位置和本次允许的操作。记住我明确的长期偏好和项目决定，标明适用范围。临时要求只用一次。收到纠正时交回原任务处理，技能改法先给我看。先做一次只读试跑，告诉我本机实际读到的技能标题，以及它会怎样处理“上周说这次把文献放进周报，本周只说照旧”。不要再建定时任务。

试跑应由本机 Codex 报出入口标题，说明本周只整理工作 Notebook。Dot 的[私人笔记](https://learn.chatgpt.com/docs/dots/tasks-and-memory)和 Codex 记忆分别管理。项目原始依据沿用已有日志或 Obsidian 链接。

## 本机复盘

启用时在 Windows 创建 `%LOCALAPPDATA%\PersonalAgent\Review`，让本机 Codex 按[后台复盘](references/improvement.md#后台复盘)处理空标记和待审候选。只有明确交给本技能且出现纠正或返工的任务才留标记。计划可以另行指定需要[跟踪的 GitHub 项目](references/engineering.md#github-项目跟踪)，每周只读检查版本与实际影响。无新事项时安静结束。停用时暂停该计划并移走复盘目录。

## 吸纳了哪些项目

**方法与技能共 14 个来源，另有 6 个住宅相关仓库。** 来源列的固定版本指向当时参考的材料。只借鉴过方法且没有保留准确提交号时，链接指向项目或子目录。周检记录的是最近看过的上游版本，实际采用范围看第三列。

### 科研、知识与协作

| 来源 | 保留的长处 | 在本项目中的落点 | 周检范围 |
| --- | --- | --- | --- |
| [Nature Skills](https://github.com/Yuan1z0825/nature-skills/tree/4924448ea5bead6c0727f2bd28adf98a16cc32b1/skills) | 检索、取全文、读图、论文卡、核引、统计、绘图、润色、审稿 | [阅读与核引](references/reading.md)和[稿件与图](references/research.md#稿件与图)复用同一版本的原文，9 个专项按需调用，共用 `nature-shared` 资料 | 默认分支 |
| [Supervisor-Skills](https://github.com/HKUSTDial/Supervisor-Skills/tree/30759eb2fb907f7263cbae40e2d9720f5294a526) | 选题、基准比较、方法论文 | [研究判断](references/research.md)串联竞争解释、可比对照与图表，按需调用本机精简的 3 个专项（沿用其 CC BY-NC-SA 4.0 声明） | 默认分支 |
| [Google DeepMind Science Skills](https://github.com/google-deepmind/science-skills/tree/370f8f33e5bb27dffe8289ea9bdec436686613ce/skills) | 按问题选库，核对来源和原始证据 | [本地查询实现](references/science.md)覆盖 12 个数据库、5 个文献来源和离线富集 | 默认分支 |
| [Ning · codex-omics-skills](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills) | 分文库质控、竞争标记、空间平台与区域置换 | [单细胞注释](references/single-cell.md#注释与标记)与[邻域分析](references/spatial.md#切片内邻域)独立实现，原有条目保留 38 条，[更新 6 条、新增 15 条](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills)，共 59 条 | 默认分支 |
| [GPTomics · bioSkills](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a) | 区分丰度与表达、先判断混杂、区分点位和细胞 | [单细胞](references/single-cell.md)和[空间组学](references/spatial.md)借鉴选型，索引 29 项，原库已归档 | 默认分支 |
| [K-Dense · Scientific Agent Skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills) | 计数层、元数据对齐与分组求和 | 改编 [pseudobulk](scripts/omics_pseudobulk.py)，索引 58 项。三家[备查目录](references/omics-catalog.md)合计 146 条 | 默认分支 |
| [Obsidian Skills](https://github.com/obsidianmd/obsidian-skills/tree/43d0e1faa2c671b07264cfd5e2406d6f5745eba5/plugins/obsidian/skills) | 保留笔记属性、双链和原有知识结构 | [整理与教学](references/knowledge.md#整理-obsidian)，按需调用库内 Markdown、Bases、Canvas 和 CLI | 默认分支 |
| [TalosBrain](https://github.com/Hanhan758/talosbrain) | 本地知识来源与跨客户端交接，参考 v1.2.0 片段和[按需补证](https://github.com/Hanhan758/talosbrain/blob/cff1ad40ad6739af3b338671ed92976d3a6485f8/docs/sovereign-dual-brain/docs/RFC-001-sovereign-dual-brain.md#L120-L155) | [共享记忆](scripts/shared_memory.py)先取项目决定，再定位原文。关键词过滤有提示，候选可与生效决定的出处对照 | 默认分支 |
| [Matt Pocock Skills](https://github.com/mattpocock/skills) | 从关键取舍追问，用迁移练习判断理解 | [选题与追问](references/research.md#选题与追问)、[接续教学](references/knowledge.md#接续教学)和[复盘](references/improvement.md) | 默认分支 |
| [Lauren Tan · pstack](https://github.com/cursor/plugins/tree/main/pstack) | Reframe、Sharpen、独立提案、分工、找反例、[任务接续](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/poteto-mode/playbooks/session-pickup.md)、同条件评测与纠正复盘 | 融入[研究判断](references/research.md#选题与追问)、[协作](references/knowledge.md#协作与交接)、[复盘与盲评](references/improvement.md#验证)和[性能比较](references/engineering.md#性能与复现)，按需借鉴方法，未安装整套命令 | `pstack` |
| [Superpowers](https://github.com/obra/superpowers) | 独立分工、定位原因、审查反馈、核实完成情况 | [协作与交接](references/knowledge.md#协作与交接)、[工程追溯](references/engineering.md)和[独立复核](references/research.md#稿件与图)，借鉴方法，未安装整套插件 | 默认分支 |
| [Harness²](https://github.com/google-research/harness2) | 重现原问题，用[未参与修订的任务](https://github.com/google-research/harness2/blob/6868817518876de8fd170c6a8354daca273b6191/docs/EXPERIMENTS.md#task-partitions)检查能否迁移 | [改进与验证](references/improvement.md#验证)，未部署递归运行框架 | 默认分支 |
| [Ponytail](https://github.com/DietrichGebert/ponytail) | 只做会改变下一步的检查，控制修订范围，本机插件基于 [v5.4.0](https://github.com/DietrichGebert/ponytail/releases/tag/v5.4.0) | [工程判断](references/engineering.md)和[技能修改](references/improvement.md#修改)，插件及钩子单独管理 | 正式版 |
| [ANWS](https://github.com/Haaaiawd/ANWS) | 从实际交付包追查版本与关联文件，保留[原脚本出处](https://github.com/Haaaiawd/ANWS/tree/7adac294712618748be00974c3eca35a7ea7f8aa/.agent/skills/git-forensics/scripts) | [Git 共改与复杂度热点](references/engineering.md#git-漏改与回归)提供两个改编脚本。上游改名后关注 nexus-mapper 和 nexus-query 的 git_detective.py | 默认分支 |

本机 Nature 论文卡预处理已适配 Reader 的 `paper.title`、`blocks[].original_text` 和原图页码。该适配在本机 Nature 扩展，当前仓库只保留[交接规则](references/reading.md#从论文到课题)。更新专项后若出现空正文，先检查上述字段。

本机 Codex 的 [Nature 绘图](https://github.com/Yuan1z0825/nature-skills/tree/f8896bc3cd762aedb1cd5297174574ea9e36da18/skills/nature-figure)已在原版基础上更新[配对热图示例](https://github.com/Yuan1z0825/nature-skills/pull/310)和[期刊图标题间距检测](https://github.com/Yuan1z0825/nature-skills/pull/315)。用 Python 侧的 43 项上游测试核对模板、间距和面板对齐，另检查实际 PDF 中的上下标。仓库保存[绘图与文字衔接规则](references/research.md#稿件与图)，专项在个人电脑单独安装。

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

[上游检查](scripts/check_upstreams.py)直接读取以上两张表，按默认分支、指定子目录或正式版检查。首次运行建立观察起点。周六先看上次以来的变化，再按第三列找到可能受影响的实际用法。[比较与取舍](references/engineering.md#github-项目跟踪)通过后，按授权合并相关部分，保留定制、出处和原有验证范围。

在仓库根目录运行 `python -X utf8 scripts/check_upstreams.py` 只显示状态与差异链接。首次建立记录和周检加 `--record` 将查询成功的版本保存在本机 PersonalAgent 目录，失败项保留上次记录。新增来源时在对应表追加一行，首列放 GitHub 链接，末列填“默认分支”“正式版”或用行内代码写 main 分支内的目录。

## 外部导航

[Awesome](https://github.com/sindresorhus/awesome) 仅作资源导航。已有 [Trellis](https://github.com/mindfold-ai/Trellis) 的项目沿用项目约定。Biomni 的下载包未纳入，Antigravity 全库未引入。Dot 负责转交本机任务，Zotero 负责文献管理，均不计入上表。

## 脚本许可

[pseudobulk 汇总](scripts/omics_pseudobulk.py)改编自 K-Dense 的 Scanpy 技能，改用 SciPy 稀疏矩阵汇总。[来源与许可](scripts/LICENSE-K-Dense.txt)保留该技能及仓库的许可声明。

科研查询为独立实现。参考 Google LLC 2026 年发布的 [Science Skills](https://github.com/google-deepmind/science-skills#licensing--disclaimer) 的工作方法，增加人鼠关系、历史题名查重和本地候选背景分析。未打包上游脚本或数据库。使用第三方数据时请遵守[对应数据源的条款](https://github.com/google-deepmind/science-skills/blob/main/SKILL_LICENSES.md)。

[共改分析](scripts/git_forensics.py) 和 [热点分析](scripts/git_hotspots.py) 改编自 ANWS，保留[原 MIT 声明](scripts/LICENSE-ANWS.txt)。该声明适用于这两个脚本。
