---
name: personal-agent
description: "按个人工作流接续项目、查证据和交付成果。适用于科研选题、文献与 Zotero、组学分析、论文图表、Notebook 与 Obsidian、跨 Agent 协作、住宅与 Blender 建模、项目排查和更新。"
---

# Personal Agent 1.0

新任务先扫目录。目标明确就直达做法，只知道对象时查[专题与任务](README.md#功能目录)。例如提到 Zotero 先分清查重、收藏和周检。查询不触发写入，讨论不启动执行。无匹配按常规处理。

接续项目或交接时，先按[接续与记忆](references/knowledge.md#接续与记忆)查本机 `personal_agent.recall`。同一任务复用已核实的材料和指南。

## 工作流目录

- **科研思考**　[选题、重构与追问](references/research.md#选题与追问) · [比较实验](references/research.md#比较实验) · [配对效应与区间](references/research.md#配对差值与不确定性) · [独立验证](references/research.md#独立验证与结论边界) · [分折](references/omics-analysis.md#统计与建模)与[排名](references/research.md#固定候选池比较排名)
- **科研证据**　[搜文献](references/science.md#查文献与版本) · [查撤稿与更正](references/science.md#撤稿与更正核查) · [查数据库](references/science.md#查基因与证据) · [每日荐文](references/reading.md#每日推荐) · [Zotero 查重](references/reading.md#zotero) · [同研究多版本](references/reading.md#研究与版本去重) · [收藏或精读](references/reading.md#用户选定后) · [查发表](references/science.md#核对预印本版本)或[预印本周检](references/reading.md#预印本周检)
- **数据分析**　按任务[逐步选择 R 或 Python](README.md#数据分析)，可[混合组装](README.md#跨语言组装)。复现已有结果沿用原方法。Windows 下先看 [R 环境](README.md#r-环境)。选 Python 做 CellTypist、Milo、LIANA+、BANKSY 和 Scirpy 时用[扩展环境](README.md#python-扩展环境)。按输入查[单细胞](references/single-cell.md) · [空间组学](references/spatial.md) · [候选与富集](references/science.md#候选列表与本地富集) · [轨迹、调控、通讯、bulk 与多组学](references/omics-analysis.md) · 选方法时查[组学方法库](references/omics-catalog.md)
- **科研表达**　[读原图与图注](references/reading.md#从图到结论) · [文献报告](references/reading.md#从论文到课题) · [写稿、润色、绘图与评审](references/research.md#稿件与图) · [投稿图 PDF](references/research.md#投稿前核对-pdf) · [核对改图前后](references/research.md#核对改图前后)
- **知识与记忆**　[每周 Notebook](references/knowledge.md#每周工作-notebook) · [整理 Obsidian](references/knowledge.md#整理-obsidian)与[核对视图](references/knowledge.md#移动笔记与核对视图) · [接续教学](references/knowledge.md#接续教学) · [课程与练习](README.md#课程与教材)
- **协作与进化**　[分工、独立比较与交接](references/knowledge.md#协作与交接) · [复盘](references/improvement.md#复盘) · [分析实践反馈](references/improvement.md#分析任务的实践反馈) · [修订与验证](references/improvement.md#修改)
- **住宅与建模**　[设计与户型还原](references/design.md) · 新建用 [Blender](references/design.md#blender-原生场景)，已有参数件沿用 [Sculta](references/design.md#家具与网页漫游) · [核对导出尺寸](references/design.md#核对源件和导出尺寸)
- **工程与更新**　[排查运行与版本](references/engineering.md) · [Slurm 任务状态](references/engineering.md#slurm-数组与失败步骤) · [性能比较](references/engineering.md#性能与复现) · [跟踪 GitHub](references/engineering.md#github-项目跟踪)

## 执行与交付

按需读对应步骤和前置条件。跨任务传递原始材料、版本、比较条件与出处。只做会改变下一步的检查。默认简洁中文，结论在前，沿用已认可的术语、图号和版式。任务无需落盘时直接回答，另存 Markdown 报告须明确提出。

用户明确交给本技能的任务（含 Dot）有纠正或可避免的返工时，修正后按[后台复盘](references/improvement.md#后台复盘)留标记。自动查目录、普通交付与复盘本身跳过。
