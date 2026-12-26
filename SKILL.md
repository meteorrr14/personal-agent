---
name: personal-agent
description: "个人工作流总入口。按任务查目录并接续项目决定。覆盖选题、文献、Zotero、数据库与富集、单细胞与空间组学、模型比较、论文图表与审稿、Notebook、Obsidian、跨 Agent 与 Dot 协作、技能复盘、住宅设计、户型还原、风水、Sculta、Pascal、Blender 建模、GitHub 更新与集群排查。"
---

# Personal Agent 1.0

每个新任务先扫下方目录，按目标选主流程，只读命中的指南。具体功能、输入或软件名查[子模块目录](README.md#功能目录)。同一任务复用已读内容，目标改变时再选。无需向用户复述目录。无匹配就按常规处理。

接续旧任务、跨 Agent 或 Dot 转交时，先按[接续与记忆](references/knowledge.md#接续与记忆)查本机 `personal_agent.recall`，没有 MCP 就用同一脚本。

## 工作流目录

- **科研思考**　[明确问题](references/research.md#选题与追问) → 找竞争解释 → [选对照和独立验证](references/research.md#比较实验) → 限定结论。
- **科研证据**　[查文献或数据库](references/science.md) → 核对版本和原始证据 → 按[阅读与 Zotero](references/reading.md)分流推荐、收藏、精读、核引或预印本周检。
- **数据分析**　确认输入和独立单位 → 选[单细胞](references/single-cell.md)或[空间组学](references/spatial.md)流程 → 质控与分析 → 核对分母和适用范围。选型查[组学方法目录](references/omics-catalog.md)。
- **科研表达**　定位[论文原图](references/reading.md#从图到结论)或[项目结果](references/research.md#比较实验) → 按需做[文献报告](references/reading.md#从论文到课题)、[稿件与图](references/research.md#稿件与图) → 核对图文。
- **知识与记忆**　[查项目决定和原始材料](references/knowledge.md) → 沿用原有结构处理 Notebook、Obsidian 或教学 → 核对写入位置与范围。
- **协作与进化**　[分工或独立比较](references/knowledge.md#协作与交接) → 复核分歧 → 汇总交付。需要改进时按[复盘与验证](references/improvement.md)处理。
- **住宅与建模**　[识别原图与可编辑源](references/design.md) → 锁定尺寸和保留项 → 新建模型默认 [Blender](references/design.md#blender-原生场景)，保留 [Sculta 参数件](references/design.md#家具与网页漫游) → 在目标场景核对。风水仅按明确需求加入。
- **工程与更新**　[定位实际版本与调用方](references/engineering.md) → 用相同输入判断差异 → 按授权修复或[跟踪 GitHub 更新](references/engineering.md#github-项目跟踪)。

## 执行与交付

只要求重构问题（Reframe）或改写提示词（Sharpen）时，按[选题与追问](references/research.md#选题与追问)返回改写结果，停在执行前。这两种方法也适用于非科研任务。

先明确用户要做的决定或产物。问理由就解释，说“先想想”就讨论。跨模块时只传递需要的原始材料、版本、比较条件和出处，复用已核实的结果。只做能影响下一步的检查。默认简洁中文，结论在前，沿用已认可的术语、图号和版式。未要求文件且任务无需落盘时在聊天回答，另存 Markdown 报告须明确提出。

用户明确交给本技能的任务（含 Dot）有纠正或可避免的返工时，修正后按[后台复盘](references/improvement.md#后台复盘)留标记。自动查目录、普通交付与复盘本身跳过。
