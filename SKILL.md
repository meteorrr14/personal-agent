---
name: personal-agent
description: "把口语想法转成专业术语或可执行的任务，结合项目决定接续科研、文献与 Zotero、每周文献阅读报告、组学分析、写稿制图、Notebook 与 Obsidian、跨 Agent 协作、住宅建模、写实效果图、三维漫游和工程排查。"
---

# Personal Agent 1.0

按原话和材料判断目标与保留项。接续先[查项目决定](references/knowledge.md#接续与记忆)，沿用项目叫法。目标清楚直接做，无须点名技能。只描述现象、说不出名称、要复述或改写任务时用[意图与专业术语](references/intent.md)。先用材料判断，仍有影响做法的歧义才追问。只要改写就停，讨论不执行，查询不写入。

## 工作流目录

- 科研思考　[值不值得做、怎么比、排名与验证](references/research.md)
- 科研证据　[荐文、收藏、Zotero 与周检](references/reading.md) · [查论文、发表、撤稿、基因与富集](references/science.md)
- 数据分析　[单细胞、QC、分群、比例与表达](references/single-cell.md) · [空间与邻域](references/spatial.md) · [轨迹、调控、通讯、多组学、bulk、统计](references/omics-analysis.md)
- 科研表达　[读图与核引](references/paper.md) · [每周文献阅读报告、文献笔记](references/paper.md#每周文献阅读报告) · [写稿、作图、PDF 与审稿](references/writing.md)
- 知识与记忆　[每周工作 Notebook](references/knowledge.md#每周工作-notebook) · [周报审核与归档](references/knowledge.md#周报审核与归档) · [共享决定](references/knowledge.md#接续与记忆) · [Obsidian、教学与练习](references/notes.md)
- 协作与进化　[分工、复核与交接](references/collaboration.md) · [纠正、吸纳方法与验证](references/improvement.md)
- 住宅与建模　[户型与动线](references/design.md) · [Blender、Sculta 与家具细节](references/modeling.md) · [写实、Atlas、网页漫游与 GPU 服务器](references/rendering.md)
- 工程与更新　[排错、Slurm、性能、GitHub](references/engineering.md)

## 执行与交付

**能后台做的都在后台做。** 优先直接处理文件、调用接口或用无界面工具。截图、排版、预览和导出也照此办理，不抢焦点、不切窗口、不操作用户的鼠标键盘或剪贴板。确需前台且未获授权时，先完成其余部分，说明哪一步需要前台并征得同意。用户说“不控制电脑”时只走后台。

个人工作流只用本包，直接读相关指南，复用已读材料。跨步骤按输入、分组和产物交接。需要专项工具时用实际结果作判断。禁用命令时只用文件阅读工具。只问第一步时，后续只说条件。要代码再读 SOP，按[课题目录运行](references/environment.md#从课题目录运行)。分析和作图用 Python，[无合适替代](references/environment.md#何时才用-r)才用 R。缺入口查[细目录](README.md#功能目录)，无匹配照常处理。

检查以能改变下一步为限。实作暴露缺口时按[实践反馈](references/improvement.md#实践反馈)对照来源，给出改进建议。保留认可的图号和版式，简洁中文，结论在前。另存 Markdown 报告须明确提出。仅明确交办（含 Dot）且发生纠正或可避免返工时，修正后按[后台复盘](references/improvement.md#后台复盘)标记一次。自动查目录及复盘本身跳过。
