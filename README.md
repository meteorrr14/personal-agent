# Personal Agent

面向个人科研的 Codex 技能。AI 结合课题材料判断问题，从一个入口查专业指南、调用分析代码、查阅原理和接续项目。覆盖文献、组学、科研绘图与写作，也支持工程协作和住宅建模。

[使用](#使用) · [工作方式](#工作方式) · [功能目录](#功能目录) · [本机配置](#本机配置) · [工具与验证](#工具与验证) · [借鉴项目](#吸纳了哪些项目) · [许可](#许可范围)

## 使用

把仓库克隆到本机技能目录，打开新的 Codex 会话。

```sh
git clone https://github.com/meteorrr14/personal-agent.git "$HOME/.agents/skills/personal-agent"
```

已有副本时先检查本地改动，再用 `git -C "$HOME/.agents/skills/personal-agent" pull --ff-only` 更新。

在 Codex 里直接描述想解决的问题。

> `$personal-agent` 处理组的单核细胞标记信号更强，是单核细胞占比变高了，还是这类细胞内的表达变了？

用同一批供者分别比较[母群中的细胞比例](references/cell-groups.md#细胞组成与差异丰度)和[单核细胞内的表达](references/pseudobulk.md#表达差异检验)。两者都可能变化。已有结果表时，可以跳过计算，[直接重画诊断图](references/figures.md#重画诊断图)。

### 工作方式

AI 负责[理解问题](references/intent.md)、提出假设、权衡证据。遇到新问题，也可以探索目录以外的方法。

| 组成 | 在科研中做什么 |
| --- | --- |
| [Skill](SKILL.md#工作流目录) | 按问题选读[专业指南](#功能目录)，了解方法的适用条件、操作步骤和结果边界 |
| [技能库](#工具与验证) | 组合现有脚本和[复算示例](#从原表复算到论文图)，把分析与绘图分开。项目保留[输入、环境和复算命令](references/environment.md#复算关键结果) |
| [Obsidian 知识库](references/notes.md#组学实作与知识库) | 在自己的学科笔记里解释为什么这样做、哪些条件会改变结论，链接回可复算的代码 |
| [跨 Agent 共享记忆](#跨-agent-共享记忆) | 在同一台电脑上共享经确认的决定。接续时按项目读取，当前结果仍回原表核对 |

克隆仓库即可阅读指南和代码。知识库与记忆按需在本机接入，私人笔记、项目资料和决定保存在仓库外。

## 功能目录

| 想做什么 | 从这里开始 |
| --- | --- |
| 设计课题，判断证据够不够 | [科研思考](#科研思考) · [文献与数据库](#科研证据) |
| 接手数据，做分析或整理成论文图 | [数据分析](#数据分析) · [科研表达](#科研表达) |
| 接续项目，把经验整理成可复用的方法 | [知识与记忆](#知识与记忆) · [协作与进化](#协作与进化) |
| 设计空间，维护代码或运行环境 | [住宅与建模](#住宅与建模) · [工程与更新](#工程与更新) |

### 科研思考

- **立项**　[重构研究问题](references/research.md#问题重构与改写) · [选题与创新性](references/research.md#选题与创新性) · [方案追问](references/research.md#方案追问)
- **实验与评估**　[实验设计与统计](references/research.md#实验设计与统计) · [配对样本量](references/statistics.md#配对样本量) · [配对差值与不确定性](references/statistics.md#配对差值与不确定性) · [供者分折](references/statistics.md#统计与建模) · [模型评测与排名](references/research.md#模型评测与排名) · [同一候选池的排名](references/research.md#固定候选池比较排名) · [独立验证与结论边界](references/research.md#独立验证与结论边界) · [综述空白与项目书](references/research.md#综述空白与项目书)
- **AI 科研**　[按研究问题选方法](references/ai.md#按研究问题选方法) · [个体级嵌套验证](references/ai.md#个体级嵌套验证) · [留出整个中心或条件](references/ai.md#留出整个中心或条件) · [强化学习](references/decisions.md#强化学习) · [Python 读表模拟](references/decisions.md#python-读表模拟) · [智能体评测](references/decisions.md#智能体评测)

### 科研证据

- **文献**　[文献检索](references/science.md#查文献与版本) · [每日荐文](references/reading.md#每日推荐) · [预印本发表查询](references/science.md#核对预印本版本) · [撤稿与更正](references/science.md#撤稿与更正核查) · [原图与正文精读](references/paper.md#从图到结论) · [引用核验](references/paper.md#核对引用)
- **[Zotero](#zotero-文献库)**　[查重与盘点](references/reading.md#zotero) · [区分研究与版本](references/reading.md#研究与版本去重) · [收藏与归类](references/reading.md#用户选定后) · [补全文](references/zotero.md#补全文) · [预印本周检](references/reading.md#预印本周检)
- **数据库**　[基因、蛋白与同源](references/databases.md#查基因与证据) · [表达、调控与通路](references/databases.md#表达与调控通路) · [基因富集](references/databases.md#候选列表与本地富集) · [多名单与通路去冗余](references/databases.md#多名单与通路去冗余) · [查询命令](#科研数据库与检索)

[本地查重](scripts/zotero_lookup.py)只读。选定收藏或精读后入库。预印本转正先更新题录，核实正式全文再换旧 PDF，有批注或引用依赖时保留两版。

### 数据分析

新分析和绘图优先用 Python，[无合适替代时用 R](references/environment.md#何时才用-r)。复现已有课题保留原方法。按样本和特征 ID 衔接不同工具。[组学方法目录](references/omics-catalog.md)收录 146 条备查来源，其中 68 条附脚本、29 条附示例、49 条为指南。[本机验证范围](#工具与验证)单独记录。

| 专题 | 方法与步骤 |
| --- | --- |
| 组学项目 | [公司交付包与分析方案](references/omics-analysis.md#组学项目接手与交付) · [非靶向代谢组](references/omics-analysis.md#非靶向代谢组) · [跨组学样本配对](references/modalities.md#跨组学样本配对) · [组别与时间](references/omics-analysis.md#组别与时间) · [组间差距是否变化](references/omics-analysis.md#独立组的时间变化) |
| 代谢组 | [接手已填补的峰表](references/metabolomics.md#接手已填补的峰表) · [逐峰质控](references/metabolomics.md#逐峰质控) · [缺测与漂移](references/metabolomics.md#缺测与漂移) · [归一化选择](references/metabolomics.md#归一化选择) · [PCA 与批次](references/metabolomics.md#pca-与批次) · [公开峰表](references/metabolomics.md#公开峰表示例) · [差异与下游分析](references/metabolomics.md#差异与下游分析) · [两组变化量之差](references/metabolomics.md#两组变化量之差) · [跨批重测](references/metabolomics.md#同一标本跨批重测) |
| 单细胞 QC | [AnnData / H5AD](references/single-cell.md#接手数据与质控) · [空液滴与环境 RNA](references/qc.md#条码判定与环境-rna) · [质控指标与图](references/qc.md#逐组质控与评估图) · [双细胞检测](references/qc.md#双细胞与异常标记) · [复核去留](references/qc.md#复核已有决定) |
| 分群与注释 | [降维与聚类](references/cell-map.md#降维与聚类) · [批次与整合](references/cell-map.md#批次与整合) · [邻居构成](references/cell-map.md#同类邻居与跨批次邻居) · [分辨率敏感性](references/cell-map.md#分辨率敏感性) · [注释与标记](references/cell-labels.md#注释与标记) · [同细胞共检出](references/cell-labels.md#同细胞共检出) · [标记点图](references/cell-labels.md#标记点图) |
| 条件比较 | [细胞组成与差异丰度](references/cell-groups.md#细胞组成与差异丰度) · [Milo 邻域检验](references/cell-groups.md#邻域差异丰度) · [pseudobulk](references/pseudobulk.md#pseudobulk-汇总) · [细胞类型内表达](references/pseudobulk.md#表达差异检验) |
| 空间组学 | [平台与观察单位](references/spatial.md#按观察单位选分析) · [空间映射与反卷积](references/mapping.md#空间映射与反卷积) · [空间域与空间变化](references/domains.md#空间域与空间变化) · [单片空间自相关](references/domains.md#单片空间自相关) · [切片内邻域](references/imaging.md#切片内邻域) |
| 轨迹与调控 | [轨迹与谱系](references/signals.md#轨迹与谱系) · [分支内排序](references/signals.md#分支内排序比较) · [基因集活性](references/signals.md#基因集活性) · [转录因子活性](references/signals.md#有方向的转录因子活性) · [细胞通讯](references/signals.md#细胞间表达关联) |
| 多组学 | [多模态与专题](references/modalities.md#多模态与专题) · [RNA 与蛋白](references/modalities.md#同细胞-rna-与蛋白) · [scATAC](references/modalities.md#独立-scatac) · [免疫受体配对](references/modalities.md#免疫受体的配对分母) · [跨组学预测与供者等权评估](references/modalities.md#同一样本的两种组学) |
| 其他分析 | [bulk 转录](references/differential.md#bulk-转录) · [蛋白丰度](references/differential.md#蛋白丰度) · [scikit-learn](references/statistics.md#python-供者分折) · [批次混杂](references/statistics.md#批次与分组) · [异质图对照](references/statistics.md#异质图对照) · [统计与建模](references/statistics.md#统计与建模) |

<details>
<summary>查看 Python 环境、步骤衔接与实作示例</summary>

#### Python 环境

[基础环境](references/environment.md#python-环境)用于常规分析。已有结果可从[当次代码和环境复算](references/environment.md#复算关键结果)。CellTypist、Milo、LIANA+、BANKSY 和 Scirpy 见[扩展环境](references/environment.md#python-扩展环境)，Visium、Visium HD 与 Xenium 见[空间数据读取](references/environment.md#空间数据读取)。

#### 步骤衔接

- **单细胞 QC**　[按捕获计算指标](references/qc.md#python-逐组质控)，用 `groups.tsv` [画分组图](references/figures.md#重画诊断图)，按捕获和条码把 `cells.tsv` [回填到细胞表](references/qc.md#质控交接)。[分群](references/cell-map.md#降维与聚类)仍用审定细胞的原始计数。
- **注释到图表**　[标记点图](references/cell-labels.md#标记点图)换组后按细胞键重算。[稀疏计数](references/exchange.md#传递稀疏矩阵)附两轴 ID。
- **按供者检验**　[AnnData 汇总](references/pseudobulk.md#python-汇总)的 `counts.csv` 与 `samples.csv` 一起给 [PyDESeq2](references/pseudobulk.md#python-检验)。配对保留条件，核完整对后加 `--paired`。
- **随访数据的两种用法**　比较两组的变化幅度，看[组别与时间的交互](references/omics-analysis.md#组别与时间)。评估模型能否推广到新供者，按供者分折，再比较[按人和按测量计算的误差](references/modalities.md#同一样本的两种组学)。
- **差异到通路**　[差异表](references/differential.md) → [方向名单与交集](references/databases.md#取名单与交集) → [富集与归并](references/databases.md#多名单与通路去冗余)。筛选目录可直接连用，比较前逐组核对可入选基因。
- **网络与候选**　[物理互作边 → MCODE](references/databases.md#蛋白网络与-mcode)。[候选排序](references/databases.md#多证据排序)直接读差异表或外部证据，可限定名单，缺测与不可入选项分开保留。
- **已有结果只作图**　[聚类热图、弦图、通路与蛋白网络](references/figures.md#通路与网络绘图) · [QC、组成、邻域和差异诊断](references/figures.md#重画诊断图)。从表重画不重复检验。

- **条码与细胞质量**　[排名图与 CellBender](references/qc.md#python-条码判定) · [Scrublet](references/qc.md#python-双细胞) · [复核去留](references/qc.md#python-复核)
- **注释与组成**　[分组检出](scripts/omics_markers.py) · [注释评估](references/cell-labels.md#注释方法评估) · [组成表](scripts/omics_composition.py) · [供者点图](references/cell-groups.md#细胞组成与差异丰度)
- **空间**　[覆盖图](references/mapping.md#切片覆盖图) · [Xenium](references/imaging.md#xenium-标签与点图) · [成像掩膜](references/imaging.md#codex-与-imc) · [切片与分区置换](references/imaging.md#python-片内邻域) · [诊断图](references/imaging.md#邻域诊断图)
- **差异检验**　[PyDESeq2](references/differential.md#python-计数差异) · [pylimma](references/differential.md#python-蛋白差异) · [对比方向、过滤与校正](references/differential.md#计数交接与评估) · [配对缺失](references/differential.md#检出覆盖与配对缺失) · [强度量纲](references/differential.md#蛋白交接与评估)
- **下游**　[离线 ORA](references/databases.md#python-本地富集) · [PAGA、DPT](references/signals.md#python-拟时序) · [decoupler ULM](references/signals.md#有方向的转录因子活性) · [LIANA+ 与覆盖表](references/signals.md#细胞间表达关联)
- **其他方法**　[蛋白与代谢](references/omics-catalog.md#蛋白与代谢) · [遗传](references/omics-catalog.md#遗传与基因组) · [更多建模方法](references/omics-catalog.md#统计与建模)

</details>

### 科研表达

- **读论文**　[每周文献阅读报告](references/paper.md#每周文献阅读报告) · [课题借鉴与精读卡](references/paper.md#从论文到课题) · [为一句话找依据](references/paper.md#为一句话找依据) · [汇报素材](references/paper.md#读后使用)
- **写论文**　[论文结构与论证](references/writing.md#论文结构与论证) · [论文润色与修订](references/writing.md#论文润色与修订) · [模拟审稿与意见复核](references/writing.md#模拟审稿与意见复核) · [审稿回复](references/writing.md#逐条回复审稿人) · [数据与代码](references/writing.md#数据与代码可用性) · [技术材料](references/writing.md#从论文整理技术材料)
- **论文绘图**　[科学问题与多面板](references/figures.md#多面板与证据顺序) · [配色排版](references/figures.md#配色与排版) · [选图型](references/figures.md#从比较选图) · [组学专项](references/figures.md#组学专项绘图) · [论文实例](references/figures.md#论文实例)
- **作图与改图**　[Python 模板](references/figures.md#python-绘图模板) · [效应区间与原始点](references/figures.md#叠加区间与分组原始点) · [火山图](references/figures.md#火山图与大表) · [分类曲线](references/figures.md#分类曲线与边缘分布) · [示意图](references/figures.md#机制示意与图形摘要) · [公开数据组图](references/figures.md#公开数据实作) · [局部改图](references/figures.md#按原稿改图) · [成图与图注](references/figures.md#成图与图注) · [SVG 字号](references/figures.md#检查-svg-示意图) · [PDF 尺寸](references/pdf.md#投稿前核对-pdf) · [渲染差异](references/pdf.md#核对改图前后)

### 知识与记忆

- **项目**　[接续与查证](references/knowledge.md#接续与记忆) · [候选与确认](references/knowledge.md#提交与处理候选) · [跨 Agent 共享记忆](#跨-agent-共享记忆)
- **笔记与学习**　[整理 Obsidian](references/notes.md#整理-obsidian) · [移动笔记与核对视图](references/notes.md#移动笔记与核对视图) · [心情记录](references/notes.md#心情记录) · [组学练习](references/notes.md#组学实作与知识库) · [接续教学](references/notes.md#接续教学) · [实验与分析记录](references/notes.md#实验与分析记录)
- **周报**　[每周工作 Notebook](references/knowledge.md#每周工作-notebook) 交 Markdown，文献阅读报告交 Word。两份[分别审核](references/knowledge.md#周报审核与归档)后转 PDF 归档。

### 协作与进化

- **分工**　[并行分工](references/collaboration.md#多-agent-分工) · [方案独立比较](references/collaboration.md#方案独立比较) · [分歧复核](references/collaboration.md#分歧复核) · [交接未完任务](references/collaboration.md#交接未完任务) · [Dot 接续](#和-dot-一起用)
- **改进**　[任务复盘](references/improvement.md#复盘) · [后台复盘](references/improvement.md#后台复盘) · [逐步本地化](references/improvement.md#逐步本地化) · [过时内容维护](references/improvement.md#过时内容维护) · [修订工作流](references/improvement.md#修改) · [验证改动](references/improvement.md#验证) · [精简前对照](references/improvement.md#精简之前) · [回放案例](references/improvement.md#取用案例)

### 住宅与建模

- **[住宅](references/design.md)**　[住宅概念设计](references/design.md#从需求设计住宅) · [户型还原与装修](references/design.md#从户型图还原) · [住户动线模拟](references/design.md#住户动线模拟) · [风水与布局偏好](references/design.md#风水与偏好) · [Pascal 可编辑场景](references/design.md#编辑-pascal-场景)
- **建模**　[查找与改造家具](references/modeling.md#家具与实物对照) · [SketchUp（SU）与可编辑 SKP](references/modeling.md#sketchup-原生模型) · [Blender 原生场景](references/modeling.md#blender-原生场景) · [可运行的木桌示例](references/modeling.md#独立建模示例) · [Sculta 参数化建模](references/modeling.md#家具与网页漫游) · [核对尺寸与导出](references/modeling.md#核对源件和导出尺寸) · [后台量取脚本](scripts/blender_dimensions.py)
- **展示**　[同机位对照](references/rendering.md#同机位对照) · [Cycles 效果图与动画](references/rendering.md#cycles-出图) · [Three.js 网页漫游](references/modeling.md#网页漫游) · [Atlas 装修预览](references/rendering.md#atlas-写实预览) · [3DGS 与 Spark](references/rendering.md#生成与回看) · [UE5 服务器漫游](references/rendering.md#ue5-服务器漫游)

先查项目资产、原厂和主流免费社区，核许可并试导入。没有合用模型再建。

Cycles 已用本机 CPU 试渲染，Atlas 已验证[相机和深度的本地导出](scripts/blender_atlas.py)。GPU 服务器、在线生成、3DGS 和 UE5 漫游仍待实测。

### 工程与更新

- **排查**　[运行与集群排查](references/engineering.md#交付与运行) · [Slurm 数组与失败步骤](references/operations.md#slurm-数组与失败步骤) · [读取 sacct 输出](scripts/slurm_accounting.py) · [Git 共改与热点](references/operations.md#git-漏改与回归) · [性能与复现](references/engineering.md#性能与复现)
- **维护**　[上游周检](references/engineering.md#github-项目跟踪) · [试用与升级](references/operations.md#试用与升级) · [补充目录](#补充目录) · [跟进上游](#怎样跟进更新)

## 本机配置

直接使用指南只需安装这个技能。运行分析时按任务准备[相应的 Python 环境](references/environment.md#python-环境)，从[课题目录](references/environment.md#从课题目录运行)调用脚本。文献库、共享记忆和定时任务按需配置。

<details>
<summary>论文与数据库查询 · Zotero</summary>

### 科研数据库与检索

[文献检索](references/science.md)覆盖 PubMed、Europe PMC、OpenAlex、arXiv、bioRxiv，另支持 bioRxiv 和 medRxiv 版本追踪。基因与蛋白可查 Ensembl、UniProt、HPA、GTEx、STRING、Reactome、QuickGO、JASPAR、UniBind、ENCODE、AlphaFold DB 和 Open Targets。

[查询脚本](scripts/science.py)仅外查获准公开的标识和关键词。Python 3.12 标准库可查询或用 [`enrich --json`](references/databases.md#python-本地富集)保存单名单全部检验。[组学环境](references/environment.md#从课题目录运行)支持 `enrich --out` 多名单比较与通路归并。已有结果可[单独作图](references/figures.md#通路与网络绘图)。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" gene GATA1 --species human --sources orthologs,reactome,papers --context megakaryocyte --zotero
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" papers "hematopoietic aging" --limit 2
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" status 19717156
```

### Zotero 文献库

`--zotero` 用于本机查重。同文可关联多个基因，独立证据计一次。

[只读脚本](scripts/zotero_lookup.py)用 `--audit` 查未分类和疑似重复，用 `--preprints` 借助 PyMuPDF 读取 PDF 首页筛候选。库被锁时改用桌面端本地接口。[写入与回读](references/zotero.md#写入与回读)需要桌面端和授权。

</details>

<details>
<summary>本机共享记忆 · Dot 交接 · 定时复盘</summary>

### 跨 Agent 共享记忆

多个客户端连接同一份[本机记忆库](scripts/shared_memory.py)。先读项目和通用决定，再按问题查方法。新经验可提交为候选，由用户[确认后生效](references/knowledge.md#提交与处理候选)。

命令行使用 Python 3.12。Windows 默认把记忆保存在 `%LOCALAPPDATA%\PersonalAgent\shared.sqlite3`。若要联查方法，在同目录的 `sources.json` 登记本机绝对路径。下面的项目名和路径均为示例。

```json
{
  "科研工作流": {
    "files": ["C:/Users/USERNAME/.agents/skills/personal-agent/SKILL.md"],
    "knowledge": ["D:/Vault/统计", "D:/Vault/组学"]
  },
  "示例课题": {
    "aliases": ["示例"],
    "library": "科研工作流",
    "files": ["D:/Example/WORKLOG.md"]
  }
}
```

`files` 登记本项目原文。将 `library` 设为“科研工作流”，即可共用安装目录中的指南、脚本、示例和 `knowledge` 指定的 Markdown 笔记。项目原文和决定各自保留。项目名和别名要唯一。

```powershell
$memory = "$HOME/.agents/skills/personal-agent/scripts/shared_memory.py"
py -3.12 -B -X utf8 $memory recall "示例"
py -3.12 -B -X utf8 $memory recall "示例" "变化量之差"
```

第一条查询返回已确认的决定。第二条按关键词筛选决定和资料，给出文件路径、行号或链接来源。下表列出几种[检索方式](references/knowledge.md#按问题查方法)。

| 查询词 | 可以找到什么 |
| --- | --- |
| `单细胞QC`、`单细胞质控` | [适用条件](references/single-cell.md#接手数据与质控)和[指标计算](scripts/omics_qc.py) |
| `DE`、`差异表达` | [实验设计与输入要求](references/differential.md#bulk-转录)和[差异检验](scripts/omics_de.py) |
| `变化量之差`、`跨批重测` | 分清[同一个人前后采样](references/metabolomics.md#两组变化量之差)与[同一管标本换批测量](references/metabolomics.md#同一标本跨批重测) |
| `omics_blocks`、`block_errors` | [跨组学预测代码](scripts/omics_blocks.py)与[重复访视如何改变结论](references/modalities.md#同一样本的两种组学) |

**接入 MCP**　在独立环境安装 `mcp>=1.12,<2`，用该环境的 Python 启动 stdio 服务 `personal_agent`，依次传入 `scripts/shared_memory.py` 的绝对路径和 `serve`。提供 `recall`、`propose`、`gene_evidence`、`search_papers`、`preprint_history`。更新后若客户端仍返回旧结果，用上面的命令对照，并重新连接服务。

### 和 Dot 一起用

在 [ChatGPT 打开 Dot](https://chatgpt.com/dots) 并[连接电脑](https://learn.chatgpt.com/docs/dots/computers-and-apps)。本机在线、桌面端打开时，可先试一次只读交接。

> 请让本机 Codex 用 `$personal-agent` 接续。上周临时把文献并入周报，本周说“照旧”，应交什么？先不写文件。

预期只整理工作 Notebook。一次性的要求不沿用，Dot 的[私人笔记](https://learn.chatgpt.com/docs/dots/tasks-and-memory)和本机记忆分别管理。

### 本机复盘

以下为个人配置示例，使用北京时间。每天 09:00 [推荐本领域新文](references/reading.md#每日推荐)，周六 17:00 查预印本，18:00 整理工作 Notebook 和复盘。安装技能不会创建这些计划。

启用本机复盘时创建 `%LOCALAPPDATA%\PersonalAgent\Review`，由宿主计划按[后台复盘](references/improvement.md#后台复盘)处理标记和候选。周检结合[上游变更](references/engineering.md#github-项目跟踪)和[实际报错](references/improvement.md#过时内容维护)提出维护建议，修改技能和发布更新需另行授权。停用时暂停计划并移走目录。

</details>

## 工具与验证

本机在 2026-12-29 运行了 161 项 Python 测试，全部通过（[复验命令](#其他验证)）。另用 26 组查询对照命令行和新建的 MCP 连接，返回内容一致。以下示例说明验证所用的数据和能支持的结论。

### 从原表复算到论文图

[Nutrimouse 示例](examples/figure_nutrimouse.py)用 40 只小鼠的公开数据，比较两种基因型下鱼油饮食相对参考饮食的效应。图中同时展示 DHA 与 AA 的比值和两个组分，便于判断比值变化来自哪一项。[数据来源与运行命令](references/figures.md#公开数据实作)

在独立目录用 Python 3.12 复算。仅复制三份原始表、示例脚本、[统计函数](scripts/metabolomics.py)、[编号处理](scripts/omics_ids.py)和[绘图函数](scripts/figure_panels.py)，使用已安装的[依赖](scripts/requirements-omics.txt)。重画时可直接用 `samples.csv` 和 `effects.csv`，不再拟合。

| 核对内容 | 复算结果 |
| --- | --- |
| 样本 | 40 行样本表一致，10 组各 4 只 |
| 统计结果 | 6 项效应量、95% 置信区间、原始及校正 P 值的最大绝对差均为 0 |
| 图与图注 | PDF 为 183 × 76 mm。新版从原表绘制和用结果表重画，180 dpi 渲染像素一致。图注沿用原文 |

这次验证覆盖同机隔离复算。换操作系统、字体或数据集后的结果仍需分别核实。

### 其他验证

- **方法与示例**　2026-12-29 整合时跑过当时 40 份指南中的 53 段 Python 示例，部分依赖课题文件或前文变量。另用 pandas [还原模拟缺失位置](references/metabolomics.md#接手已填补的峰表)，用 statsmodels [比较模拟组间差距](references/omics-analysis.md#独立组的时间变化)。
- **图件检查**　[面板测试](tests/test_figure_panels.py)覆盖指标错序、同值点、分组缺测与差值色标。[PDF 检查](scripts/figure_pdf.py)定位尺寸、部分遮挡和改动区域。[SVG 字号检查](references/figures.md#检查-svg-示意图)直接调用 Nature Skills 的脚本。最终仍需看成品并核对证据。
- **AI 与决策**　[两步读表模拟](scripts/reading_policy.py)比较 Q-learning 和 SARSA 的策略回报。[按题比较](scripts/agent_eval.py)区分有据回答、正确停止、无据断言与执行失败。两例只需 Python 标准库。[用法及来源](references/decisions.md)

<details>
<summary>工作流对照 · 个人约定在哪些任务中有帮助</summary>

[题库](evals/requests.jsonl)收录 83 道任务，和[判断依据](evals/expectations.jsonl)分开保存。实际对照覆盖其中一部分，见[同题盲评与实跑](references/decisions.md#一次实际对照)及[新情境对照](references/decisions.md#哪些地方需要个人指南)。

另用 Gemini Neon XHigh 在四个独立会话中比较两道问题，每题分别提供技能入口或只提供题面。

- **代谢组分块校正**　没有指南时，模型列出了两种可能的分母。给出技能入口后，模型查到[预先约定的检验族](references/metabolomics.md#检验族和拟合复核)，按全部六个峰统一校正，得到与代码一致的结果。
- **模型比较主图**　两种情况下都发现模型覆盖的样本不同，不能直接比较准确率。两份回答都把旧模型在部分样本上表现较差解释成了样本本身更难，这一推断仍需验证。

这两题展示了具体约定怎样影响回答，无法据此推断模型的整体准确率或创造力有所提高。

</details>

<details>
<summary>组学脚本 · 教学数据与模拟数据的实测结果</summary>

| 任务 | Python | 核对结果 |
| --- | --- | --- |
| [单细胞质控](references/qc.md#逐组质控与评估图) | [指标计算](scripts/omics_qc.py) · [按表作图](scripts/figure_diagnostics.py) | [公开教学子集](https://zenodo.org/records/15275834)共 9,118 个细胞，10 组的 3 项指标共 30 个图中点位与分组表一致。筛后数据无法重新判定空液滴 |
| [降维与聚类](references/cell-map.md#降维与聚类) | [Scanpy](scripts/omics_cluster.py) | [两只小鼠的骨髓子集](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4494902)共 1,832 个细胞，逐细胞 UMI 和样本一致。跑通 PCA、近邻图、五档分群和 UMAP，保留各档标签 |
| [同类与跨批次邻居](references/cell-map.md#同类邻居与跨批次邻居) | [scikit-learn](scripts/omics_cluster.py) | 公开教学子集的 509 个细胞，同一份 PCA 每细胞取 15 个邻居，打乱元数据行序后计数仍一致 |
| [标记、共检出与点图](references/cell-labels.md#标记点图) | [标记表](scripts/omics_markers.py) | 9,118 个细胞分 10 个样本、两类细胞，三个标记共 60 个点和 20 组双检出计数对齐。点图颜色取含零值的归一化对数表达均值 |
| [细胞组成](references/cell-groups.md#细胞组成与差异丰度) | [样本表与图](scripts/omics_composition.py) | 10 组目标比例和 20 行全类型计数对齐。骨髓 pDC 合计 742/2,556，外周血合计 350/6,562，分母只含教学子集的两类细胞。另用 4 位模拟供者核过点图与零占比 |
| [pseudobulk](references/pseudobulk.md#pseudobulk-汇总) | [AnnData](scripts/omics_pseudobulk.py) | 320 个模拟细胞的 1,200 × 16 计数和样本表逐项一致。另核过公开子集 18,926 个基因的 20 列汇总。配对示例用 8 位模拟供者、前后各一次，复核了 500 × 16 的原始计数和后续检验。离散度趋势回退到均值拟合，未验证统计性能 |
| [RNA](references/differential.md#bulk-转录)与[蛋白差异](references/differential.md#蛋白丰度) | [PyDESeq2、pylimma](scripts/omics_de.py) | 测过两独立组和 8 对完整配对。配对模拟中 80 个预设 RNA 效应方向均正确，600 个蛋白的历史复算效应最大绝对差小于 10⁻¹⁴。未验证显著性校准 |
| [切片读取与覆盖图](references/mapping.md#切片覆盖图) | [Squidpy、SpatialData、SpatialData-IO](scripts/requirements-omics-spatial.txt) | Visium、[HD 分箱](references/mapping.md#visium-hd-分箱)与 [Xenium 细胞表](references/imaging.md#xenium-标签与点图)各 4 个模拟观测，ID、坐标和计数吻合。普通 Visium 另核过覆盖图缩放。未测真实分割与大图 |
| [切片内邻域](references/imaging.md#切片内邻域) | [SciPy](scripts/omics_spatial.py) | [公开视网膜坐标](references/imaging.md#用公开坐标复核) 294 个细胞，在 40 µm 内与穷举均得 173 条无向边、142 条异型边。另测了三种分区方式 |
| [空间自相关](references/domains.md#单片空间自相关) | [SciPy](scripts/omics_spatial.py) | Slide-seq 示例 100 个坐标，半径 200 与 300 下，分别得到 102 与 189 条边，孤立点分别为 14 与 0 |
| [转录因子活性](references/signals.md#有方向的转录因子活性) | [decoupler](scripts/omics_signals.py) | 30 个模拟观测、5 个因子，另用 decoupleR 复算，150 个得分最大绝对差小于 10⁻¹³ |
| [通讯覆盖](references/signals.md#细胞间表达关联) | [按样本核对](scripts/omics_signals.py) | 按样本核过候选覆盖。第三批只有 13 个 pDC，低于示例要求，保留未测原因 |
| [跨组学预测](references/modalities.md#同一样本的两种组学) | [scikit-learn](scripts/omics_blocks.py) | Nutrimouse 的 40 只小鼠、21 项脂肪酸，固定五折和两个成分，8 项留出误差低于训练均值基线。840 行预测转成文本、打乱行序再读入，逐项目标的误差一致 |
| [接手留出预测表](tests/test_omics_blocks.py) | [block_errors](scripts/omics_blocks.py) | 模拟重复访视可让模型与基线的优劣随权重反转。脚本能拦截同一样本和目标重复、同一供者跨折、目标名缺失。训练时的数据泄漏仍需查拟合记录 |
| [标本配对](references/modalities.md#跨组学样本配对) | pandas 示例 | 模拟两表乱序、各缺一侧，保留两对和两条单侧记录。配对键重复或未知访视会停止 |
| [代谢组](references/metabolomics.md) | [Python 函数](scripts/metabolomics.py)、[PCA 与 QC](examples/mtbls79.py)、[跨批比较](examples/mtbls79_compare.py) | MTBLS79 的 2,488 个峰，8 批 38 条 QC、20 只动物的 134 条测量记录。跨批模型 2,226 个提供探索性检验、262 个保留估计待复核，[多重校正](references/metabolomics.md#检验族和拟合复核)保留全部计划峰。模拟验证[留出 QC 诊断](tests/test_metabolomics.py)，未验证原始谱图处理、真实漂移校正或小样本显著性校准 |
| [随访与缺失](references/metabolomics.md#两组变化量之差) | [paired_changes](scripts/metabolomics.py) · [模拟输入](tests/test_metabolomics.py) | 核对单峰缺值、整次访视全空、两次没有共同峰三种情形。遇到无穷值时在配对相减前停止，提示检查原始零值和未检出编码 |
| [配对检出](references/differential.md#检出覆盖与配对缺失) | [覆盖表](scripts/omics_de.py) | MSnbase 的 689 行、16 通道中有 770 个缺失，有 301 行满足演示的全部 8 对 |
| [拟时序](references/signals.md#分支内排序比较) | [Scanpy DPT](scripts/omics_trajectory.py) | Paul15 小鼠造血子集共 1,262 个细胞。更换同阶段起点后 DPT 的分支内秩相关为 0.99898 |
| [供者分折与排名](references/statistics.md#统计与建模) | [scikit-learn 与排名](scripts/model_eval.py) | ChickWeight 的 50 个个体、578 次观测已核对五折表。另用[并列例子](references/research.md#固定候选池比较排名)核对命中上下界 |
| [嵌套验证](references/ai.md#个体级嵌套验证) | [Nutrimouse 分类](examples/nutrimouse_validation.py) | 21 个脂肪酸相对量预测基因型。同一批 40 只小鼠按个体或整种饮食留出，比较逐折排序与概率误差，导出分组结果和可编辑组图。未做跨队列验证 |
| [本地富集](references/databases.md#候选列表与本地富集) | [离线 ORA](scripts/science_enrichment.py)、[多名单及去冗余](scripts/science_themes.py) | [PBMC3k 与 Reactome 94](references/databases.md#多名单与通路去冗余) 8 类细胞、每类 2,589 项，131 条通路归为 21 个主题。用 SciPy 和 scikit-learn 核过校正值、相似度与分组，另测过零命中及无达标项。未做网站等效验证 |
| [交集与候选排序](scripts/science_lists.py) | [名单、证据与排序](references/databases.md#多证据排序) | 8 份各 50 个标记的名单合并得 308 个基因。以名单数和网络度作演示，288 个有完整数据，20 个缺测留空。只核过计算，不据此判断生物学预测能力 |
| [物理关联与模块](references/databases.md#蛋白网络与-mcode) | [NetworkX](scripts/science_network.py) | 人类 STRING v12.0 物理边分数 ≥700，288 个映射节点中有 136 个孤立，1,038 条边，9 个稠密模块共 80 个基因。模块未作生物学确证 |
| [按表重画](references/figures.md#通路与网络绘图) | [Matplotlib 与 pyCirclize](scripts/figure_pathways.py) · [诊断图](scripts/figure_diagnostics.py) | PBMC3k 的聚类热图、弦图、通路网络、蛋白总图及单个模块，均从结果表导出 PDF、SVG、PNG。RNA 和蛋白模拟分别检出预设的 20 个上调与 20 个下调，另从表生成诊断图 |

[Harmony](references/cell-map.md#批次与整合) 在 320 个模拟细胞上完成整合后仍有批次分离。[历史复算记录](https://github.com/meteorrr14/personal-agent/tree/f42444c10b5ea7d7d8fc4938527f195f9e184e9e#工具与验证) · [如何区分运行结果与科研结论](references/improvement.md#分析任务的实践反馈)

</details>

<details>
<summary>从仓库根目录运行测试 · Python 与 Blender</summary>

在本机 PowerShell 用[组学环境](references/environment.md#python-环境)和实际 Blender 路径。其他安装位置替换这两个路径。

```powershell
$py = "$env:LOCALAPPDATA/PersonalAgent/omics/Scripts/python.exe"
$blender = "D:/blender/Tools/Blender/blender.exe"
& $py -B -X utf8 -m unittest discover -s tests
& $blender -b --factory-startup --disable-autoexec --python-exit-code 1 --python tests/blender_scene.py
& $blender -b --factory-startup --disable-autoexec --python-exit-code 1 --python tests/blender_atlas.py
```

核对跳过项和缺失依赖。PDF 测试需 PyMuPDF 和 Pillow。[场景量取](tests/blender_scene.py)与[相机深度测试](tests/blender_atlas.py)在本地运行。Blender 5.2.6 已核过偏移机位、毫米换算、前景遮挡、平墙深度、空背景和同机位 Cycles 轮廓。

</details>

## 吸纳了哪些项目

优先[复用成熟库和上游脚本](references/environment.md#复用现成实现)，反复用到的适配再[逐步纳入本地技能](references/improvement.md#逐步本地化)。按“本地用法”找已接入的步骤，[方法目录](references/omics-catalog.md)保留备选。周检跟踪上游变化，更新前核对适用性。

[组学项目接手与交付](references/omics-analysis.md#组学项目接手与交付)结合 [Harvard Chan Bioinformatics Core](https://hsph.harvard.edu/research/bioinformatics/platforms/) 的 [bcbioR](https://github.com/bcbio/bcbioR)（MIT）及分组学报告模板、[华大 Dr.Tom 官方操作手册](https://biosys.bgi.com/help/)与 Bo Wen 等的 [metaX](https://github.com/wenbostar/metaX)（LGPL-2）。借鉴分析与报告方法，未引入上游代码。平台操作、软件论文和本地实测分别注明。

<details>
<summary>科研、知识与协作 · 15 个仓库</summary>

### 科研、知识与协作

| 来源 | 借鉴内容 | 本地用法 | 周检范围 |
| --- | --- | --- | --- |
| [Nature Skills](https://github.com/Yuan1z0825/nature-skills/tree/4924448ea5bead6c0727f2bd28adf98a16cc32b1/skills) | 读稿、统计、绘图与审阅 | 从[文献](references/reading.md)定位原图，让[稿件和图表](references/writing.md#稿件与图)与[引用](references/paper.md#核对引用)对应同一版原文。按[论文主张组图](references/figures.md)、[检查 SVG](references/figures.md#检查-svg-示意图)并[复核结论](references/writing.md#模拟审稿与意见复核) | 默认分支 |
| [Supervisor-Skills](https://github.com/HKUSTDial/Supervisor-Skills/tree/30759eb2fb907f7263cbae40e2d9720f5294a526) | 选题与基准设计 | [选题](references/research.md#选题与创新性)看关键反例，[评测](references/research.md#模型评测与排名)固定比较条件，[写作](references/writing.md#论文结构与论证)对齐主张和图表。仅参考方法，原许可 CC BY-NC-SA 4.0 | 默认分支 |
| [Google DeepMind Science Skills](https://github.com/google-deepmind/science-skills/tree/370f8f33e5bb27dffe8289ea9bdec436686613ce/skills) | 按问题选库 | [检索论文和数据库](references/science.md)，按[表达、结合或功能](references/databases.md#表达与调控通路)追溯原始研究 | 默认分支 |
| [Metascape · MSBio](https://github.com/data2code/msbio/tree/604af374b8685d1bdd8150bd6e0da2a606711fce) | [多名单比较与通路聚类](https://www.nature.com/articles/s41467-019-09234-6) | [通路归并](references/databases.md#多名单与通路去冗余) · [MCODE](references/databases.md#蛋白网络与-mcode) · [证据排序](references/databases.md#多证据排序) · [弦图和网络图](references/figures.md#通路与网络绘图)。独立实现，未引入受[原许可](https://github.com/data2code/msbio/blob/604af374b8685d1bdd8150bd6e0da2a606711fce/LICENSE)限制的源码或数据库 | 默认分支 |
| [Ning · codex-omics-skills](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills) | 分文库质控与空间分析 · [59 项索引](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills) | 独立实现[竞争标记核对](references/cell-labels.md#注释与标记)和[片内置换](references/imaging.md#切片内邻域) | 默认分支 |
| [GPTomics · bioSkills](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a) | 分析单位 · 29 项索引 | 区分[细胞组成与类型内表达](references/single-cell.md#组成与表达)，辨别空间[点位与细胞](references/spatial.md#按观察单位选分析)。参考[代谢组预处理](references/metabolomics.md#归一化选择)与[嵌套验证](references/ai.md#个体级嵌套验证) | 默认分支 |
| [K-Dense · Scientific Agent Skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills) | 分组汇总 · 58 项索引 | [按供者、类型与条件汇总](references/pseudobulk.md#pseudobulk-汇总)原始计数，改编 [pseudobulk](scripts/omics_pseudobulk.py) 脚本。借鉴[混合效应模型](references/metabolomics.md#同一标本跨批重测)处理跨批重测，用 [statsmodels](references/omics-analysis.md#独立组的时间变化) 比较独立组的时间变化 | 默认分支 |
| [Obsidian Skills](https://github.com/obsidianmd/obsidian-skills/tree/43d0e1faa2c671b07264cfd5e2406d6f5745eba5/plugins/obsidian/skills) | 属性与双链 | [整理原笔记](references/notes.md#整理-obsidian)，移动后核对[反链、Bases 视图和 Canvas](references/notes.md#移动笔记与核对视图) | 默认分支 |
| [TalosBrain](https://github.com/Hanhan758/talosbrain) | 跨客户端交接与[按需补证](https://github.com/Hanhan758/talosbrain/blob/cff1ad40ad6739af3b338671ed92976d3a6485f8/docs/sovereign-dual-brain/docs/RFC-001-sovereign-dual-brain.md#L120-L155) | [共享记忆](scripts/shared_memory.py)先查[项目决定](references/knowledge.md#接续与记忆)，保留出处，候选单独确认 | 默认分支 |
| [Matt Pocock Skills](https://github.com/mattpocock/skills) | [项目共用术语](https://github.com/mattpocock/skills/blob/688f28b1fffc493a91d0d92f4a41ec1a8a853194/skills/engineering/domain-modeling/SKILL.md)与迁移练习 | [原话与字段](references/intent.md)冲突时用实例辨义，[追问关键取舍](references/research.md#方案追问)，[续课](references/notes.md#接续教学)时换例练习 | 默认分支 |
| [Lauren Tan · pstack](https://github.com/cursor/plugins/tree/main/pstack) | [复述目标](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/in-your-own-words/SKILL.md)、[Reframe](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/reframe/SKILL.md)、[Sharpen](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/sharpen/SKILL.md)、[任务接续](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/poteto-mode/playbooks/session-pickup.md) | [复述](references/intent.md#先复述)、[找术语](references/intent.md#找专业术语)、[写要求](references/intent.md#改成能执行的要求)各按需用。用原材料和可观察的结果[验证](references/improvement.md#验证)，重复错误尽量从[实现](references/engineering.md)解决 | `pstack` |
| [Superpowers](https://github.com/obra/superpowers) | 独立评审与问题定位 | 先[复核证据](references/collaboration.md#分歧复核)，再做[工程追溯](references/engineering.md)或[审稿复核](references/writing.md#模拟审稿与意见复核)。让旧错误在[测试](references/improvement.md#修改)中重现 | 默认分支 |
| [Harness²](https://github.com/google-research/harness2) | 用[未参与修订的任务](https://github.com/google-research/harness2/blob/6868817518876de8fd170c6a8354daca273b6191/docs/EXPERIMENTS.md#task-partitions)复测 | [改进工作流](references/improvement.md#验证)后分别试原请求和新场景 | 默认分支 |
| [Ponytail](https://github.com/DietrichGebert/ponytail) | 精简改动 · [v5.4.0](https://github.com/DietrichGebert/ponytail/releases/tag/v5.4.0) | [排错](references/engineering.md)和[修订](references/improvement.md#修改)先找已有实现，只做能改变下一步的检查 | 正式版 |
| [ANWS](https://github.com/Haaaiawd/ANWS) | Git [脚本](https://github.com/Haaaiawd/ANWS/tree/7adac294712618748be00974c3eca35a7ea7f8aa/.agent/skills/git-forensics/scripts) | 从[历史共改与热点](references/operations.md#git-漏改与回归)定位漏改，再核对实际调用 | 默认分支 |

[Nature 绘图](https://github.com/Yuan1z0825/nature-skills/tree/f8896bc3cd762aedb1cd5297174574ea9e36da18/skills/nature-figure)的[配对热图示例](https://github.com/Yuan1z0825/nature-skills/pull/310)和[期刊图标题间距检测](https://github.com/Yuan1z0825/nature-skills/pull/315)用于[图表核对](references/writing.md#科研绘图与展示)。[多面板证据组织](references/figures.md#多面板与证据顺序)与[图型选择](references/figures.md#从比较选图)借鉴原方法，绘图代码为独立实现。对照原版的[绘图用例](https://github.com/Yuan1z0825/nature-skills/blob/f8896bc3cd762aedb1cd5297174574ea9e36da18/skills/nature-figure/evals/evals.json)重写了 20 个场景，沿用本包的语言选择、工具授权和交付范围。对照文件的 `source` 指原场景 ID。

[Lauren Tan 对技能精简的建议](https://x.com/poteto/status/2128595523787431957)与 [pstack 的实测方法](https://github.com/cursor/plugins/blob/main/pstack/skills/create-verification-skill/SKILL.md)用于改进[方法验证](references/improvement.md#验证)。例如对同一张图，能检查的尺寸交给脚本，面板是否支持主张要结合原始结果判断。

</details>

<details>
<summary>课程与教材 · 7 个仓库及 Stanford CS224W</summary>

### 课程与教材

| 来源 | 适用问题 | 本地用法 | 周检范围 |
| --- | --- | --- | --- |
| [Stanford CS146S](https://github.com/mihail911/modern-software-dev-assignments) | [第 3 周](https://github.com/mihail911/modern-software-dev-assignments/blob/master/week3/assignment.md)的技能在什么情况下容易误触发？ | [复盘](references/improvement.md#复盘)定位第一次偏离，改动入口后用正例、近似反例和完整任务[验证](references/improvement.md#验证) | 默认分支 |
| [MIT Missing Semester](https://github.com/missing-semester/missing-semester) | [智能体分工](https://missing.csail.mit.edu/2026/agentic-coding/)与[程序排障](https://missing.csail.mit.edu/2026/debugging-profiling/)各从哪一步开始？ | [修改](references/improvement.md#修改)时选对规则位置，[性能比较](references/engineering.md#性能与复现)先核对输出再定位耗时 | 默认分支 |
| [Harvard Chan · 单细胞](https://github.com/hbctraining/Intro-to-scRNAseq) | [聚类](https://hbctraining.github.io/Intro-to-scRNAseq/lessons/10_clustering.html)簇数一样，成员也一样吗？ | [分辨率敏感性](references/cell-map.md#分辨率敏感性)固定近邻图，追踪细胞去向 | 默认分支 |
| [Harvard Chan · pseudobulk](https://github.com/hbctraining/Pseudobulk-for-scRNAseq-Quarto) | [细胞与样本两种检验](https://hbctraining.github.io/Pseudobulk-for-scRNAseq-Quarto/lessons/09_DE_comparisons.html)为何给出不同结果？ | [表达差异检验](references/pseudobulk.md#表达差异检验)核对独立重复和供者间方向 | `lessons` |
| [Cambridge · 单细胞讲义](https://github.com/bioinformatics-core-shared-training/SingleCell_Seurat_Base) | [2026 年 4 月课程](https://github.com/bioinformatics-core-shared-training/SingleCell_RNAseq_Apr26)里连续状态的变化会被大类比例掩盖吗？ | [Milo 邻域差异丰度](references/cell-groups.md#邻域差异丰度)按样本比较局部计数 | `Markdowns` |
| [Theis Lab · Single-cell Best Practices](https://github.com/theislab/single-cell-best-practices) | 怎样核实计数层和骨髓细胞顺序？ | [计数与细胞键交接](references/qc.md#质控交接)对齐细胞和基因，[轨迹与谱系](references/signals.md#轨迹与谱系)核对起点及分支内排序 | `jupyter-book` |
| [Satija Lab · Seurat](https://github.com/satijalab/seurat) | [WNN](https://satijalab.org/seurat/articles/weighted_nearest_neighbor_analysis) 和 [RCTD](https://satijalab.org/seurat/articles/spatial_vignette) 的权重各指什么？ | [同细胞 RNA 与蛋白](references/modalities.md#同细胞-rna-与蛋白)看模态贡献，[空间反卷积](references/mapping.md#空间映射与反卷积)看点位混合及参考覆盖 | `vignettes` |

[Stanford CS224W](https://web.stanford.edu/class/cs224w/) 的[异质图对照](references/statistics.md#异质图对照)固定划分和候选集，比较保留与合并关系类型的结果。该课程页按需查阅。

</details>

<details>
<summary>住宅与建模 · 6 个跟踪仓库、SketchUp 方法与渲染工具</summary>

### 住宅工具来源

| 来源 | 用途 | 本地用法 | 周检范围 |
| --- | --- | --- | --- |
| [Architectural Concept Design](https://github.com/Mhrnqaruni/ai-agent-skill-architectural-concept-design) | 概念设计 | 用同一[建筑方案](references/design.md#从需求设计住宅)核对平面、立面、剖面与动线 | 默认分支 |
| [House Plan Designer](https://github.com/ZWD11/house-plan-designer) | 户型还原 | 按[已知尺寸还原](references/design.md#从户型图还原)，用另一处尺寸复核 | 默认分支 |
| [Pascal 3D](https://github.com/pascalorg/editor/tree/main/skills/pascal-3d) | 编辑与保存 | 核对[可编辑源与保存结果](references/design.md#编辑-pascal-场景)，[新版洞口预览](https://github.com/pascalorg/editor/commit/86cd789058fdd7f9363464b737065d2e26858017)需对应的 MCP 工具 | `skills/pascal-3d` |
| [堪舆子 · fengshui-master](https://github.com/voidforall/fengshui.skill/tree/v3.2.1/skills/fengshui-master) | 传统布局偏好 | 明确要求时才作[传统解读](references/design.md#风水与偏好)，工程判断另列 | 正式版 |
| [Sculta](https://github.com/wrong-nebula/sculta) | 参数化部件 | [核对参数源、导出尺寸与贴图](references/modeling.md#家具与网页漫游)。保留旧版复算路径，升级前查 [0.6.0 的 GLB 与 UV 变化](https://github.com/wrong-nebula/sculta/releases/tag/v0.6.0) | 正式版 |
| [SimsHouse](https://github.com/ch-bas/threejs-sims-house-builder) | 入住模拟 | [比较模拟布局](references/design.md#住户动线模拟)时区分真实活动记录与重建路线 | 默认分支 |

[SketchUp 原生模型](references/modeling.md#sketchup-原生模型)以 [2395115107-stack · SketchUp Modeler](https://github.com/2395115107-stack/sketchup-modeler/blob/main/SKILL.md) 的部件组织与改动范围预览为主要参考。[Mentat-Uran · SketchUp Architect（MIT）](https://github.com/Mentat-Uran/sketchup-architect-skill/blob/main/SKILL.md) 用于户型案例、分层面积与入口可达性，[dasfink · Furniture Design（项目声明 MIT）](https://github.com/dasfink/sketchup-mcp/blob/feat/furniture-tools/skills/furniture-design-sketchup/SKILL.md) 用于板件、共用定义与尺寸复核，[Jasper Hartong · SketchUp Code（MIT）](https://github.com/jasperhartong/sketchup-code/blob/main/.cursor/skills/refactor-with-validation/SKILL.md) 用于限定范围的改前改后对照。四个项目仅借鉴方法，本机通过 SketchUp C API 读写，未复制上游实现或启用桌面桥接。

未指定建模软件时，新建模型和渲染默认用 [Blender](https://www.blender.org/releases/5-2/)，参考[官方命令行](https://docs.blender.org/manual/en/latest/advanced/command_line/arguments.html)与 [glTF 导入导出](https://docs.blender.org/manual/en/latest/addons/scene_gltf2.html)。另查 [5.2 LTS 的 Windows 版本](https://download.blender.org/release/Blender5.2/)和 [Pascal CLI](https://www.npmjs.com/package/@pascal-app/cli)，两者单独计数。

| 参考 | 用在什么地方 |
| --- | --- |
| [Blender Cycles](https://docs.blender.org/manual/en/5.0/render/cycles/baking.html) 与 [Three.js](https://threejs.org/docs/pages/MeshStandardMaterial.html) | [静态间接光与动态部件分开处理](references/modeling.md#网页漫游)，对照材质和光照贴图。 |
| World Labs [Atlas Chisel](https://docs.atlas.worldlabs.ai/depth-guided-generation)、[相机约定](https://docs.atlas.worldlabs.ai/cameras-and-posed-images) 与 [Spark](https://sparkjs.dev/) | [按原机位试装修](references/rendering.md#atlas-写实预览)。[Martel](https://worldlabs.ai/blog/martel) 的网格生成只作研究备查。 |
| Epic [Lumen](https://dev.epicgames.com/documentation/en-us/unreal-engine/lumen-technical-details-in-unreal-engine) 与 [Pixel Streaming](https://dev.epicgames.com/documentation/en-us/unreal-engine/unreal-engine-pixel-streaming-reference) | [实时漫游](references/rendering.md#ue5-服务器漫游)独立核对图形渲染、编码和交互。 |

</details>

<details>
<summary>维护目录 · 跟进上游 · 外部导航</summary>

### 补充目录

从自然问题链接到选法依据，再指向可直接使用的库、脚本或示例。暂未使用的留在[方法库](references/omics-catalog.md)，按[实际产物](references/improvement.md#验证)标明验证范围。项目保留复算材料，Obsidian [讲原理和案例](references/notes.md#组学实作与知识库)。

### 怎样跟进更新

在仓库根目录运行 [`py -3.12 -X utf8 scripts/check_upstreams.py`](scripts/check_upstreams.py) 查看差异。`--record` 只保存成功查询的版本，失败项保留上次记录。新增来源时，首列放 GitHub 链接，第三列指向本地用法，末列填“默认分支”“正式版”或以行内代码标出 main 下的子目录。

周检按[实际调用与过时内容](references/improvement.md#过时内容维护)判断影响，获准后[合并改动](references/engineering.md#github-项目跟踪)，保留定制、署名和许可。

### 外部导航

[Awesome](https://github.com/sindresorhus/awesome) 只用于发现资源。已有 [Trellis](https://github.com/mindfold-ai/Trellis) 的项目沿用项目约定。

</details>

## 许可范围

原创代码和文档采用 [MIT + No Capture License 1.1](LICENSE)（`LicenseRef-MITNC-1.1`）。NC 指 No Capture。该许可允许未被排除的使用者商用，非 OSI 认可的开源许可。排除条件、例外与恢复见第 2 条。复制或分发时保留版权声明、完整许可及相关标识。[上游版本说明](https://github.com/the-shop/mitnc/blob/v1.1/README.md)

### 脚本许可

- [pseudobulk 汇总](scripts/omics_pseudobulk.py)改编自 K-Dense 的 Scanpy 技能，保留[上游许可](scripts/LICENSE-K-Dense.txt)。
- [共改分析](scripts/git_forensics.py)和[热点分析](scripts/git_hotspots.py)改编自 ANWS，保留[原 MIT 声明](scripts/LICENSE-ANWS.txt)。
- [科研查询](scripts/science.py)参考 Google DeepMind 的 [Science Skills](https://github.com/google-deepmind/science-skills#licensing--disclaimer) 独立实现。数据库和外部工具遵循[各自条款](https://github.com/google-deepmind/science-skills/blob/main/SKILL_LICENSES.md)。
