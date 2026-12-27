# Personal Agent 1.0

在 Codex 里用 `$personal-agent` 说出目标。它会结合项目材料和你确认过的决定，选择[工作流](SKILL.md#工作流目录)。拿不准术语时，也可以先让它[把原话改成专业提问](references/intent.md)。

> `$personal-agent` 处理组的单核细胞标记信号更强，是单核细胞占比变高了，还是这类细胞内的表达变了？

先按供者比较两组的[细胞比例](references/cell-groups.md#细胞组成与差异丰度)，再取出单核细胞，按供者和条件[汇总计数](references/pseudobulk.md#pseudobulk-汇总)，检验表达差异。

[安装与使用](#使用) · [功能目录](#功能目录) · [工具与验证](#工具与验证) · [项目与课程来源](#吸纳了哪些项目) · [许可](#许可范围)

## 功能目录

[科研思考](#科研思考) · [科研证据](#科研证据) · [数据分析](#数据分析) · [科研表达](#科研表达) · [知识与记忆](#知识与记忆) · [协作与进化](#协作与进化) · [住宅与建模](#住宅与建模) · [工程与更新](#工程与更新)

### 科研思考

- **立项**　[重构研究问题](references/research.md#问题重构与改写) · [选题与创新性](references/research.md#选题与创新性) · [方案追问](references/research.md#方案追问)
- **实验与评估**　[实验设计与统计](references/research.md#实验设计与统计) · [配对差值与不确定性](references/statistics.md#配对差值与不确定性) · [供者分折](references/statistics.md#统计与建模) · [模型评测与排名](references/research.md#模型评测与排名) · [同一候选池的排名](references/research.md#固定候选池比较排名) · [独立验证与结论边界](references/research.md#独立验证与结论边界)

### 科研证据

- **文献**　[文献检索](references/science.md#查文献与版本) · [每日荐文](references/reading.md#每日推荐) · [预印本发表查询](references/science.md#核对预印本版本) · [撤稿与更正](references/science.md#撤稿与更正核查) · [原图与正文精读](references/paper.md#从图到结论) · [引用核验](references/paper.md#核对引用)
- **[Zotero](#zotero-文献库)**　[查重与盘点](references/reading.md#zotero) · [区分研究与版本](references/reading.md#研究与版本去重) · [收藏与归类](references/reading.md#用户选定后) · [补全文](references/zotero.md#补全文) · [预印本周检](references/reading.md#预印本周检)
- **数据库**　[基因、蛋白与同源](references/databases.md#查基因与证据) · [表达、调控与通路](references/databases.md#表达与调控通路) · [富集分析](references/databases.md#候选列表与本地富集) · [查询命令](#科研数据库与检索)

[本地查重](scripts/zotero_lookup.py)只读。选定收藏或精读后才入库。预印本正式发表后更新题录，拿到并核实正式全文再替换旧 PDF。有批注、笔记或引用依赖时保留两版。

### 数据分析

分析和绘图优先用 Python，只有在[没有合适替代](references/environment.md#何时才用-r)时才对该步骤用 R。[组学方法库](references/omics-catalog.md)另列 146 项备选方法，具体实测范围见[验证记录](#工具与验证)。

| 专题 | 方法与步骤 |
| --- | --- |
| 单细胞 QC | [AnnData / H5AD](references/single-cell.md#接手数据与质控) · [空液滴与环境 RNA](references/qc.md#条码判定与环境-rna) · [质控指标与图](references/qc.md#逐组质控与评估图) · [双细胞检测](references/qc.md#双细胞与异常标记) · [复核去留](references/qc.md#复核已有决定) |
| 分群与注释 | [降维与聚类](references/cell-map.md#降维与聚类) · [批次与整合](references/cell-map.md#批次与整合) · [邻居构成](references/cell-map.md#同类邻居与跨批次邻居) · [分辨率敏感性](references/cell-map.md#分辨率敏感性) · [注释与标记](references/cell-labels.md#注释与标记) · [同细胞共检出](references/cell-labels.md#同细胞共检出) · [标记点图](references/cell-labels.md#标记点图) |
| 条件比较 | [细胞组成与差异丰度](references/cell-groups.md#细胞组成与差异丰度) · [Milo 邻域检验](references/cell-groups.md#邻域差异丰度) · [pseudobulk](references/pseudobulk.md#pseudobulk-汇总) · [细胞类型内表达](references/pseudobulk.md#表达差异检验) |
| 空间组学 | [平台与观察单位](references/spatial.md#按观察单位选分析) · [空间映射与反卷积](references/mapping.md#空间映射与反卷积) · [空间域与空间变化](references/domains.md#空间域与空间变化) · [单片空间自相关](references/domains.md#单片空间自相关) · [切片内邻域](references/imaging.md#切片内邻域) |
| 轨迹与调控 | [轨迹与谱系](references/signals.md#轨迹与谱系) · [分支内排序](references/signals.md#分支内排序比较) · [基因集活性](references/signals.md#基因集活性) · [转录因子活性](references/signals.md#有方向的转录因子活性) · [细胞通讯](references/signals.md#细胞间表达关联) |
| 多组学 | [多模态与专题](references/modalities.md#多模态与专题) · [RNA 与蛋白](references/modalities.md#同细胞-rna-与蛋白) · [scATAC](references/modalities.md#独立-scatac) · [免疫受体配对](references/modalities.md#免疫受体的配对分母) · [跨组学预测](references/modalities.md#同一样本的两种组学) |
| 其他分析 | [bulk 转录](references/differential.md#bulk-转录) · [蛋白丰度](references/differential.md#蛋白丰度) · [scikit-learn](references/statistics.md#python-供者分折) · [批次混杂](references/statistics.md#批次与分组) · [异质图对照](references/statistics.md#异质图对照) · [统计与建模](references/statistics.md#统计与建模) |

<details>
<summary>查看 Python 环境、步骤衔接与实作示例</summary>

#### Python 环境

[基础环境](references/environment.md#python-环境)用于常规分析。CellTypist、Milo、LIANA+、BANKSY 和 Scirpy 见[扩展环境](references/environment.md#python-扩展环境)，Visium、Visium HD 与 Xenium 见[空间数据读取](references/environment.md#空间数据读取)。

#### 步骤衔接

- **质控到聚类**　从 AnnData 的原始计数提取[分捕获指标](references/qc.md#python-逐组质控)。按捕获与条码[回填细胞表](references/qc.md#质控交接)，仅用审定细胞的原始计数做[分群](references/cell-map.md#降维与聚类)。只有指标表不能重建矩阵。
- **注释到图表**　[标记点图](references/cell-labels.md#标记点图)使用相同分组和表达层。换组后按细胞键回到成员重算。[稀疏计数](references/exchange.md#传递稀疏矩阵)同时传特征和细胞 ID。
- **按供者汇总到检验**　[AnnData 汇总](references/pseudobulk.md#python-汇总)产生的 `counts.csv` 和 `samples.csv` 一起交给 [PyDESeq2](references/pseudobulk.md#python-检验)。配对时在汇总中保留条件，核对完整供者后显式加 `--paired`。已有可用汇总表就直接接检验。

- **质控**　[排名图、CellBender](references/qc.md#python-条码判定) · [逐组质控](references/qc.md#python-逐组质控) · [逐细胞指标表](references/qc.md#质控交接) · [Scrublet](references/qc.md#python-双细胞) · [复核表与 SVG](references/qc.md#python-复核)
- **注释与组成**　[分组检出](scripts/omics_markers.py) · [注释评估](references/cell-labels.md#注释方法评估) · [组成表](scripts/omics_composition.py) · [供者点图](references/cell-groups.md#细胞组成与差异丰度)
- **空间**　[覆盖图](references/mapping.md#切片覆盖图) · [Xenium](references/imaging.md#xenium-标签与点图) · [成像掩膜](references/imaging.md#codex-与-imc) · [切片与分区置换](references/imaging.md#python-片内邻域) · [诊断图](references/imaging.md#邻域诊断图)
- **差异检验**　[PyDESeq2](references/differential.md#python-计数差异) · [pylimma](references/differential.md#python-蛋白差异) · [独立或配对](references/differential.md#bulk-转录) · [对比方向、过滤与校正](references/differential.md#计数交接与评估) · [配对缺失](references/differential.md#检出覆盖与配对缺失) · [强度量纲](references/differential.md#蛋白交接与评估)
- **下游**　[离线 ORA](references/databases.md#python-本地富集) · [PAGA、DPT](references/signals.md#python-拟时序) · [decoupler ULM](scripts/omics_signals.py) · [LIANA+ 与覆盖表](scripts/omics_signals.py)
- **其他方法**　[蛋白与代谢](references/omics-catalog.md#蛋白与代谢) · [遗传](references/omics-catalog.md#遗传与基因组) · [更多建模方法](references/omics-catalog.md#统计与建模)

</details>

### 科研表达

- **读论文**　[每周文献阅读报告](references/paper.md#每周文献阅读报告) · [课题借鉴与精读卡](references/paper.md#从论文到课题)
- **写论文**　[论文结构与论证](references/writing.md#论文结构与论证) · [论文润色与修订](references/writing.md#论文润色与修订) · [模拟审稿与意见复核](references/writing.md#模拟审稿与意见复核)
- **图表**　[科研绘图与展示](references/writing.md#科研绘图与展示) · [投稿前核对 PDF](references/pdf.md#投稿前核对-pdf) · [检查字号和分辨率](scripts/figure_pdf.py) · [核对改图前后](references/pdf.md#核对改图前后)

### 知识与记忆

- **项目**　[接续与查证](references/knowledge.md#接续与记忆) · [候选与确认](references/knowledge.md#提交与处理候选) · [跨 Agent 共享记忆](#跨-agent-共享记忆)
- **笔记与学习**　[整理 Obsidian](references/notes.md#整理-obsidian) · [移动笔记与核对视图](references/notes.md#移动笔记与核对视图) · [心情记录](references/notes.md#心情记录) · [组学练习](references/notes.md#组学实作与知识库) · [接续教学](references/notes.md#接续教学)
- **周报**　[每周工作 Notebook](references/knowledge.md#每周工作-notebook) 交 Markdown，文献阅读报告交 Word。两份[分别审核](references/knowledge.md#周报审核与归档)后转 PDF 归档。

### 协作与进化

- **分工**　[并行分工](references/collaboration.md#多-agent-分工) · [方案独立比较](references/collaboration.md#方案独立比较) · [分歧复核](references/collaboration.md#分歧复核) · [交接未完任务](references/collaboration.md#交接未完任务) · [Dot 接续](#和-dot-一起用)
- **改进**　[任务复盘](references/improvement.md#复盘) · [后台复盘](references/improvement.md#后台复盘) · [修订工作流](references/improvement.md#修改) · [验证改动](references/improvement.md#验证)

### 住宅与建模

- **[住宅](references/design.md)**　[住宅概念设计](references/design.md#从需求设计住宅) · [户型还原与装修](references/design.md#从户型图还原) · [住户动线模拟](references/design.md#住户动线模拟) · [风水与布局偏好](references/design.md#风水与偏好) · [Pascal 可编辑场景](references/design.md#编辑-pascal-场景)
- **建模**　[查找与改造家具](references/modeling.md#家具与实物对照) · [Blender 原生场景](references/modeling.md#blender-原生场景) · [Sculta 参数化建模](references/modeling.md#家具与网页漫游) · [核对尺寸与导出](references/modeling.md#核对源件和导出尺寸) · [后台量取脚本](scripts/blender_dimensions.py)
- **展示**　[同机位对照](references/rendering.md#同机位对照) · [Cycles 效果图与动画](references/rendering.md#cycles-出图) · [Three.js 网页漫游](references/modeling.md#网页漫游) · [Atlas 装修预览](references/rendering.md#atlas-写实预览) · [3DGS 与 Spark](references/rendering.md#生成与回看) · [UE5 服务器漫游](references/rendering.md#ue5-服务器漫游)

新家具先查项目资产和原厂模型，按需查 3D Warehouse、Blendkit 或 Sketchfab。核实许可并试导入，能复用就只改必要部件，没有合适的再建模。

Cycles 已用本机 CPU 试渲染，Atlas 已验证[相机和深度的本地导出](scripts/blender_atlas.py)。GPU 服务器、在线生成、3DGS 和 UE5 漫游仍待实测。

### 工程与更新

- **排查**　[运行与集群排查](references/engineering.md#交付与运行) · [Slurm 数组与失败步骤](references/operations.md#slurm-数组与失败步骤) · [读取 sacct 输出](scripts/slurm_accounting.py) · [Git 共改与热点](references/operations.md#git-漏改与回归) · [性能与复现](references/engineering.md#性能与复现)
- **维护**　[上游周检](references/engineering.md#github-项目跟踪) · [试用与升级](references/operations.md#试用与升级) · [补充目录](#补充目录) · [跟进上游](#怎样跟进更新)

## 使用

首次安装需有仓库读取权限，目标目录应为空。安装后打开新会话，需要跑脚本时[从课题目录运行](references/environment.md#从课题目录运行)。

```sh
git clone https://github.com/meteorrr14/personal-agent.git "$HOME/.agents/skills/personal-agent"
```

已有 Git 副本时，先确认本地改动，再运行 `git -C "$HOME/.agents/skills/personal-agent" pull --ff-only`。定时任务和外部应用需要单独配置。

<details>
<summary>论文与数据库查询 · Zotero</summary>

### 科研数据库与检索

[文献检索](references/science.md)覆盖 PubMed、Europe PMC、OpenAlex、arXiv、bioRxiv，另支持 bioRxiv 和 medRxiv 版本追踪。基因与蛋白可查 Ensembl、UniProt、HPA、GTEx、STRING、Reactome、QuickGO、JASPAR、UniBind、ENCODE、AlphaFold DB 和 Open Targets。

[查询脚本](scripts/science.py)使用 Python 3.12 标准库。联网仅发送获准检索的公开标识和关键词，批量注释逐条查询，GMT 富集在本地完成。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" gene GATA1 --species human --sources orthologs,reactome,papers --context megakaryocyte --zotero
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" papers "hematopoietic aging" --limit 2
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" status 19717156
```

### Zotero 文献库

`--zotero` 用检索结果查重，未配置本机库时省略。同一篇论文与多个基因的关联分别保留，计独立证据时只算一次。

[只读脚本](scripts/zotero_lookup.py)用 `--audit` 查未分类和疑似重复，用 `--preprints` 借助 PyMuPDF 读取 PDF 首页筛候选。库被锁时改用桌面端本地接口。[写入与回读](references/zotero.md#写入与回读)需要桌面端和授权。

</details>

<details>
<summary>本机共享记忆 · Dot 交接 · 定时复盘</summary>

### 跨 Agent 共享记忆

各客户端共用[本机记忆库](scripts/shared_memory.py)。[接续项目](references/knowledge.md#接续与记忆)时优先采用项目决定，新经验经用户确认后才生效。确认、替代和停用走[本机命令](references/knowledge.md#提交与处理候选)。

命令行需要 Python 3.12。接入 MCP 时，在独立环境安装 `mcp>=1.12,<2`。将 stdio 服务 `personal_agent` 的命令设为该环境的 Python，参数依次为 `scripts/shared_memory.py` 的绝对路径和 `serve`。可用工具包括 `recall`、`propose`、`gene_evidence`、`search_papers`、`preprint_history`。

Windows 在 `%LOCALAPPDATA%\PersonalAgent` 下保存 `shared.sqlite3`。可在同目录的 `sources.json` 中登记原文，私人文件和配置留在仓库外。

```json
{"示例课题":{"aliases":["示例"],"files":["D:/Example/WORKLOG.md"]}}
```

同时指定项目和关键词才检索原文，结果带行号和小节名。“科研工作流”登记 `SKILL.md` 后还会查入口链接的指南及对应 SOP。其他项目只查列出的文件。

### 和 Dot 一起用

在 [ChatGPT 打开 Dot](https://chatgpt.com/dots) 并[连接电脑](https://learn.chatgpt.com/docs/dots/computers-and-apps)。本机在线、桌面端打开时，可先试一次只读交接。

> 把原始问题、项目、材料路径和允许的操作交给本机 Codex，用 `$personal-agent` 处理。上周临时把文献放进周报，本周只说“照旧”。请说明本周要交什么，先不要写文件。

预期只整理工作 Notebook。一次性的要求不沿用，Dot 的[私人笔记](https://learn.chatgpt.com/docs/dots/tasks-and-memory)和本机记忆分别管理。

### 本机复盘

本机的计划按北京时间运行。每天 09:00 荐文，周六 17:00 查预印本，18:00 整理工作 Notebook 和复盘。安装技能不会创建这些计划。

启用复盘时创建 `%LOCALAPPDATA%\PersonalAgent\Review`，按[后台复盘](references/improvement.md#后台复盘)处理返工标记和待审候选。没有新事项时不打扰。停用时暂停对应计划并移走复盘目录。

</details>

## 工具与验证

下面的记录说明哪些步骤跑过、用了什么数据。完整的方法比较和独立验证要看具体课题。

<details>
<summary>组学脚本 · 教学数据与模拟数据的实测结果</summary>

| 任务 | Python | 核对结果 |
| --- | --- | --- |
| [单细胞质控](references/qc.md#逐组质控与评估图) | [AnnData](scripts/omics_qc.py) | [公开教学子集](https://zenodo.org/records/15275834)共 9,118 个细胞，三项指标逐细胞一致，核过 10 组汇总表。另测了重复条码与未测状态 |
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
| [跨组学预测](references/modalities.md#同一样本的两种组学) | [scikit-learn](scripts/omics_blocks.py) | nutrimouse 的 40 只小鼠、21 项脂肪酸，固定五折和两个成分，有 8 项留出误差低于训练均值基线 |
| [配对检出](references/differential.md#检出覆盖与配对缺失) | [覆盖表](scripts/omics_de.py) | MSnbase 的 689 行、16 通道中有 770 个缺失，有 301 行满足演示的全部 8 对 |
| [拟时序](references/signals.md#分支内排序比较) | [Scanpy DPT](scripts/omics_trajectory.py) | Paul15 小鼠造血子集共 1,262 个细胞。更换同阶段起点后 DPT 的分支内秩相关为 0.99898 |
| [供者分折与排名](references/statistics.md#统计与建模) | [scikit-learn 与排名](scripts/model_eval.py) | ChickWeight 的 50 个个体、578 次观测已核对五折表。另用[并列例子](references/research.md#固定候选池比较排名)核对命中上下界 |
| [本地富集](references/databases.md#候选列表与本地富集) | [离线 ORA](scripts/science_enrichment.py) | 同一小型 GMT 中三个受检集合，核过 BH 校正，零命中集合计入校正 |

[Harmony](references/cell-map.md#批次与整合) 在 320 个模拟细胞上完成整合后仍有批次分离。[历史复算记录](https://github.com/meteorrr14/personal-agent/tree/f42444c10b5ea7d7d8fc4938527f195f9e184e9e#工具与验证) · [如何区分运行结果与科研结论](references/improvement.md#分析任务的实践反馈)

</details>

<details>
<summary>从仓库根目录运行测试 · Python 与 Blender</summary>

```sh
python -m unittest discover -s tests
blender -b --factory-startup --disable-autoexec --python-exit-code 1 --python tests/blender_scene.py
blender -b --factory-startup --disable-autoexec --python-exit-code 1 --python tests/blender_atlas.py
```

核对跳过项和缺失依赖。PDF 测试需 PyMuPDF 和 Pillow。[场景量取](tests/blender_scene.py)与[相机深度测试](tests/blender_atlas.py)在本地运行。Blender 5.2.6 已核过偏移机位、毫米换算、前景遮挡、平墙深度、空背景和同机位 Cycles 轮廓。

</details>

## 吸纳了哪些项目

日常只加载 Personal Agent。下面列出借鉴的方法、改编的脚本和对应指南。固定版本链接指向参考时的材料，周检只报告上游变化。

<details>
<summary>科研、知识与协作 · 14 个仓库</summary>

### 科研、知识与协作

| 来源 | 借鉴内容 | 本地用法 | 周检范围 |
| --- | --- | --- | --- |
| [Nature Skills](https://github.com/Yuan1z0825/nature-skills/tree/4924448ea5bead6c0727f2bd28adf98a16cc32b1/skills) | 精读、核引与写作 | 从[文献](references/reading.md)定位原图，让[稿件和图表](references/writing.md#稿件与图)与[引用](references/paper.md#核对引用)对应同一版原文 | 默认分支 |
| [Supervisor-Skills](https://github.com/HKUSTDial/Supervisor-Skills/tree/30759eb2fb907f7263cbae40e2d9720f5294a526) | 选题与基准设计 | [选题](references/research.md#选题与创新性)看关键反例，[评测](references/research.md#模型评测与排名)固定比较条件，[写作](references/writing.md#论文结构与论证)对齐主张和图表。仅参考方法，原许可 CC BY-NC-SA 4.0 | 默认分支 |
| [Google DeepMind Science Skills](https://github.com/google-deepmind/science-skills/tree/370f8f33e5bb27dffe8289ea9bdec436686613ce/skills) | 按问题选库 | [检索论文和数据库](references/science.md)，按[表达、结合或功能](references/databases.md#表达与调控通路)追溯原始研究 | 默认分支 |
| [Ning · codex-omics-skills](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills) | 分文库质控与空间分析 · [59 项索引](https://github.com/ning2978/codex-omics-skills/tree/8688e758f604561fffe9956f11cc6d5d5f4b42d2/skills) | 独立实现[竞争标记核对](references/cell-labels.md#注释与标记)和[片内置换](references/imaging.md#切片内邻域) | 默认分支 |
| [GPTomics · bioSkills](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a) | 分析单位 · 29 项索引 | 区分[细胞组成与类型内表达](references/single-cell.md#组成与表达)，辨别空间[点位与细胞](references/spatial.md#按观察单位选分析) | 默认分支 |
| [K-Dense · Scientific Agent Skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills) | 分组汇总 · 58 项索引 | [按供者、类型与条件汇总](references/pseudobulk.md#pseudobulk-汇总)原始计数，改编 [pseudobulk](scripts/omics_pseudobulk.py) 脚本 | 默认分支 |
| [Obsidian Skills](https://github.com/obsidianmd/obsidian-skills/tree/43d0e1faa2c671b07264cfd5e2406d6f5745eba5/plugins/obsidian/skills) | 属性与双链 | [整理原笔记](references/notes.md#整理-obsidian)，移动后核对[反链、Bases 视图和 Canvas](references/notes.md#移动笔记与核对视图) | 默认分支 |
| [TalosBrain](https://github.com/Hanhan758/talosbrain) | 跨客户端交接与[按需补证](https://github.com/Hanhan758/talosbrain/blob/cff1ad40ad6739af3b338671ed92976d3a6485f8/docs/sovereign-dual-brain/docs/RFC-001-sovereign-dual-brain.md#L120-L155) | [共享记忆](scripts/shared_memory.py)先查[项目决定](references/knowledge.md#接续与记忆)，保留出处，候选单独确认 | 默认分支 |
| [Matt Pocock Skills](https://github.com/mattpocock/skills) | [项目共用术语](https://github.com/mattpocock/skills/blob/688f28b1fffc493a91d0d92f4a41ec1a8a853194/skills/engineering/domain-modeling/SKILL.md)与迁移练习 | [原话与字段](references/intent.md)冲突时用实例辨义，[追问关键取舍](references/research.md#方案追问)，[续课](references/notes.md#接续教学)时换例练习 | 默认分支 |
| [Lauren Tan · pstack](https://github.com/cursor/plugins/tree/main/pstack) | [复述目标](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/in-your-own-words/SKILL.md)、[Reframe](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/reframe/SKILL.md)、[Sharpen](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/sharpen/SKILL.md)、[任务接续](https://github.com/cursor/plugins/blob/aa9d1dfec8a1e0a24e6cd71fb4f85d8ce66e75cb/pstack/skills/poteto-mode/playbooks/session-pickup.md) | [复述](references/intent.md#先复述)、[找术语](references/intent.md#找专业术语)、[写要求](references/intent.md#改成能执行的要求)分开处理，再按需[协作](references/collaboration.md#协作与交接)、[验证](references/improvement.md#验证)和[比较性能](references/engineering.md#性能与复现) | `pstack` |
| [Superpowers](https://github.com/obra/superpowers) | 独立评审与问题定位 | 先[复核证据](references/collaboration.md#分歧复核)，再做[工程追溯](references/engineering.md)或[审稿复核](references/writing.md#模拟审稿与意见复核) | 默认分支 |
| [Harness²](https://github.com/google-research/harness2) | 用[未参与修订的任务](https://github.com/google-research/harness2/blob/6868817518876de8fd170c6a8354daca273b6191/docs/EXPERIMENTS.md#task-partitions)复测 | [改进工作流](references/improvement.md#验证)后分别试原请求和新场景 | 默认分支 |
| [Ponytail](https://github.com/DietrichGebert/ponytail) | 精简改动 · [v5.4.0](https://github.com/DietrichGebert/ponytail/releases/tag/v5.4.0) | [排错](references/engineering.md)和[修订](references/improvement.md#修改)先找已有实现，只做能改变下一步的检查 | 正式版 |
| [ANWS](https://github.com/Haaaiawd/ANWS) | Git [脚本](https://github.com/Haaaiawd/ANWS/tree/7adac294712618748be00974c3eca35a7ea7f8aa/.agent/skills/git-forensics/scripts) | 从[历史共改与热点](references/operations.md#git-漏改与回归)定位漏改，再核对实际调用 | 默认分支 |

[Nature 绘图](https://github.com/Yuan1z0825/nature-skills/tree/f8896bc3cd762aedb1cd5297174574ea9e36da18/skills/nature-figure)的[配对热图示例](https://github.com/Yuan1z0825/nature-skills/pull/310)和[期刊图标题间距检测](https://github.com/Yuan1z0825/nature-skills/pull/315)用于[图表核对](references/writing.md#科研绘图与展示)。成品按导出的 PDF 检查间距、面板和上下标。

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
<summary>住宅与建模 · 6 个仓库及渲染工具</summary>

### 住宅工具来源

| 来源 | 用途 | 本地用法 | 周检范围 |
| --- | --- | --- | --- |
| [Architectural Concept Design](https://github.com/Mhrnqaruni/ai-agent-skill-architectural-concept-design) | 概念设计 | 用同一[建筑方案](references/design.md#从需求设计住宅)核对平面、立面、剖面与动线 | 默认分支 |
| [House Plan Designer](https://github.com/ZWD11/house-plan-designer) | 户型还原 | 按[已知尺寸还原](references/design.md#从户型图还原)，用另一处尺寸复核 | 默认分支 |
| [Pascal 3D](https://github.com/pascalorg/editor/tree/main/skills/pascal-3d) | 编辑与保存 | 核对[可编辑源与保存结果](references/design.md#编辑-pascal-场景)，[新版洞口预览](https://github.com/pascalorg/editor/commit/86cd789058fdd7f9363464b737065d2e26858017)需对应的 MCP 工具 | `skills/pascal-3d` |
| [堪舆子 · fengshui-master](https://github.com/voidforall/fengshui.skill/tree/v3.2.1/skills/fengshui-master) | 传统布局偏好 | 明确要求时才作[传统解读](references/design.md#风水与偏好)，工程判断另列 | 正式版 |
| [Sculta](https://github.com/wrong-nebula/sculta) | 参数化部件 | 沿用[参数源并核对导出尺寸](references/modeling.md#家具与网页漫游)，[0.5.1](https://github.com/wrong-nebula/sculta/releases/tag/v0.5.1) 支持剖面与异面拉伸 | 正式版 |
| [SimsHouse](https://github.com/ch-bas/threejs-sims-house-builder) | 入住模拟 | [比较模拟布局](references/design.md#住户动线模拟)时区分真实活动记录与重建路线 | 默认分支 |

新建模型和渲染默认用 [Blender](https://www.blender.org/releases/5-2/)，参考[官方命令行](https://docs.blender.org/manual/en/latest/advanced/command_line/arguments.html)与 [glTF 导入导出](https://docs.blender.org/manual/en/latest/addons/scene_gltf2.html)。另查 [5.2 LTS 的 Windows 版本](https://download.blender.org/release/Blender5.2/)和 [Pascal CLI](https://www.npmjs.com/package/@pascal-app/cli)，两者单独计数。

| 参考 | 用在什么地方 |
| --- | --- |
| [Blender Cycles](https://docs.blender.org/manual/en/5.0/render/cycles/baking.html) 与 [Three.js](https://threejs.org/docs/pages/MeshStandardMaterial.html) | [静态间接光与动态部件分开处理](references/modeling.md#网页漫游)，对照材质和光照贴图。 |
| World Labs [Atlas Chisel](https://docs.atlas.worldlabs.ai/depth-guided-generation)、[相机约定](https://docs.atlas.worldlabs.ai/cameras-and-posed-images) 与 [Spark](https://sparkjs.dev/) | [按原机位试装修](references/rendering.md#atlas-写实预览)。[Martel](https://worldlabs.ai/blog/martel) 的网格生成只作研究备查。 |
| Epic [Lumen](https://dev.epicgames.com/documentation/en-us/unreal-engine/lumen-technical-details-in-unreal-engine) 与 [Pixel Streaming](https://dev.epicgames.com/documentation/en-us/unreal-engine/unreal-engine-pixel-streaming-reference) | [实时漫游](references/rendering.md#ue5-服务器漫游)独立核对图形渲染、编码和交互。 |

</details>

<details>
<summary>维护目录 · 跟进上游 · 外部导航</summary>

### 补充目录

新增任务放到对应专题，只链接一个主指南。实作与验收写入 SOP，原理与练习留在知识库。[方法库](references/omics-catalog.md)登记备选项的输入和出处，按[原请求与相邻任务](references/improvement.md#验证)验证后标明适用范围。

### 怎样跟进更新

在仓库根目录运行 [`python -X utf8 scripts/check_upstreams.py`](scripts/check_upstreams.py) 查看差异。`--record` 只保存成功查询的版本，失败项保留上次记录。新增来源时，首列放 GitHub 链接，第三列指向本地用法，末列填“默认分支”“正式版”或以行内代码标出 main 下的子目录。

结合[实际调用和产物](references/improvement.md#实践反馈)判断影响，按授权[合并改动](references/engineering.md#github-项目跟踪)，保留定制、署名和许可。

### 外部导航

[Awesome](https://github.com/sindresorhus/awesome) 只用于发现资源。已有 [Trellis](https://github.com/mindfold-ai/Trellis) 的项目沿用项目约定。

</details>

## 许可范围

原创代码和文档采用 [MIT + No Capture License 1.1](LICENSE)（`LicenseRef-MITNC-1.1`）。NC 指 No Capture。该许可允许未被排除的使用者商用，非 OSI 认可的开源许可。排除条件、例外与恢复见第 2 条。复制或分发时保留版权声明、完整许可及相关标识。[上游版本说明](https://github.com/the-shop/mitnc/blob/v1.1/README.md)

### 脚本许可

- [pseudobulk 汇总](scripts/omics_pseudobulk.py)改编自 K-Dense 的 Scanpy 技能，保留[上游许可](scripts/LICENSE-K-Dense.txt)。
- [共改分析](scripts/git_forensics.py)和[热点分析](scripts/git_hotspots.py)改编自 ANWS，保留[原 MIT 声明](scripts/LICENSE-ANWS.txt)。
- [科研查询](scripts/science.py)参考 Google DeepMind 的 [Science Skills](https://github.com/google-deepmind/science-skills#licensing--disclaimer) 独立实现。数据库和外部工具遵循[各自条款](https://github.com/google-deepmind/science-skills/blob/main/SKILL_LICENSES.md)。
