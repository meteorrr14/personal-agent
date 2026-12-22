# Personal Agent 1.0

面向个人科研和知识工作的 Codex Skill。用一个入口处理跨任务请求，按需读取相关指南。

> `$personal-agent` 先译图 2b 的图注，再说这个方法能不能用在我们的独立队列里，给我一段能放进周报的话。

这类请求先定位图文，再对照项目的样本设计，最后按周报格式给出一段结论。若原方法依赖同一供者的配对测量，就说明独立队列还能比较什么，以及哪些结论需要配对数据。

## 使用

首次安装到空目录需要仓库读取权限。

```sh
git clone https://github.com/meteorrr14/personal-agent.git "$HOME/.agents/skills/personal-agent"
```

已用 Git 安装时，确认本地改动后用 `git -C "$HOME/.agents/skills/personal-agent" pull --ff-only` 更新。在新会话中使用 [`$personal-agent`](SKILL.md) 加任务描述。

| 你可以这样说 | 对应指南 |
| --- | --- |
| 想看细胞分化方向，只有表达矩阵，还有哪些方法可选？ | [按问题查组学方法与备选工具](references/omics-catalog.md) |
| 今天有什么论文值得我看？ | [每日推荐](references/reading.md#每日推荐) |
| 同一供者里，哪些 marker 支持这群细胞的标签？能按条件汇总吗？ | [单细胞注释与个体层比较](references/single-cell.md) |
| 两类细胞都在血管周围，同一组织区内还更常相邻吗？ | [空间数据与邻域置换](references/spatial.md) |
| 用公开数据复现这一步，补进已有的 Obsidian 练习。 | [组学实作与知识库](references/knowledge.md#组学实作与知识库) |
| 查 GATA1 的人鼠同源关系、调控证据及对应论文。 | [科研数据库](references/science.md#查基因与证据) |
| 用我实际筛选的候选池做基因集富集。 | [离线富集](references/science.md#候选列表与本地富集) |
| 这篇存过吗？找一下原来的 PDF。 | [Zotero 查重与全文定位](references/reading.md#zotero) |
| 库里的预印本正式发表了吗？ | [预印本周检](references/reading.md#预印本周检) |
| 收藏昨天的第一篇，精读第二篇的图 3。 | [收藏与精读](references/reading.md#用户选定后) |
| 换个 Agent 接着上次的决定做。 | [共享记忆与任务交接](references/knowledge.md#接续与记忆) |
| 照旧整理本周工作。 | [每周工作 Notebook](references/knowledge.md#每周工作-notebook) |
| 只讲这张图，每个子图能支持什么结论？ | [读论文](references/reading.md) |
| 帮我挑实验设计的漏洞，重点看供者划分。 | [做研究](references/research.md) |
| 接着上次的进度，换个例子让我练习。 | [接续工作](references/knowledge.md) |
| 本地通过了，集群为何还在跑旧脚本？ | [工程追溯与 Git 命令](references/engineering.md) |
| 复盘这次返工，先别改文件。 | [改进做法](references/improvement.md) |

按北京时间，每天 09:00 推荐 1–2 篇与当前课题有关的新文章，宁缺毋滥。文献报告独立交付。每周六 18:00 将工作 Notebook 写回 Obsidian，汇报 PPT 由本人制作。定时任务由本机 Codex 单独启用，装上技能不会自动创建计划。

## 科研数据库与检索

用一个[查询入口](references/science.md)联查 Ensembl、UniProt、HPA、GTEx、STRING、Reactome、QuickGO、JASPAR、UniBind、ENCODE、AlphaFold DB 和 Open Targets。支持人鼠同源核对、批量注释及本地 GMT 富集。文献检索覆盖 PubMed、Europe PMC、OpenAlex、arXiv 和 bioRxiv，支持 bioRxiv 与 medRxiv 版本追踪。联网只提交获准检索的公开标识与关键词。批量注释会逐条查询，离线富集不传数据。

[查询脚本](scripts/science.py) 使用 Python 3.12 标准库，在仓库根目录可直接试用。

```sh
python scripts/science.py gene GATA1 --species human --sources orthologs,reactome,papers --context megakaryocyte
python scripts/science.py papers "hematopoietic aging" --limit 2
```

## 单细胞与空间组学

[组学方法目录](references/omics-catalog.md)保留暂未使用的分析技能。按中文用途、软件英文名、平台或输入查找，打开对应原始指南和示例。上游有代码、本机已试用、课题已验证分别记录。

按输入选模块。项目环境已满足依赖时直接复用。也可在独立的 Python 3.12 环境安装 `anndata==0.12.19`，包含这三个脚本需要的 Python 依赖。Windows 本机约定的独立解释器位置为 `%LOCALAPPDATA%\PersonalAgent\omics\Scripts\python.exe`。示例命令见对应指南。

| 工具 | 输入与输出 | 已核对到哪一步 |
| --- | --- | --- |
| [标记检出](scripts/omics_markers.py) | H5AD 计数层 → 同一供者或样本内的簇内外检出率 | [公开教学子集](https://zenodo.org/records/15275834)中 10 个样本编号、两种标签、三个基因的 60 行结果与直接计算一致 |
| [pseudobulk](scripts/omics_pseudobulk.py) | H5AD 计数层 → 全基因计数和分组信息 | 同一子集的 9,118 个细胞汇总为 20 列，按分组核对了 18,926 个基因的计数。不能据此认定有 10 位独立供者 |
| [切片内邻域](scripts/omics_spatial.py) | 分割细胞坐标表 → 指定类型对的邻边数与置换结果 | [模拟六点环](tests/test_omics_spatial.py)和分区、跨片、缺失等例子。尚未用真实切片验证 |

这些工具只在本地读取输入。批次整合、轨迹、反卷积和空间域等保留原方法入口及适用条件，按课题逐项验证。已有笔记承载原理与练习，技能维护可运行步骤。测试可在仓库根目录用 `python -m unittest discover -s tests -p "test_omics*.py"` 运行。缺少相应依赖时会跳过。

## Zotero 文献库

每日推荐只查重。明确选择“收藏”或“精读”后，自动复用或新建题录、按已有专题归类，并补齐可合法获取的正文 PDF。缺全文时保留题录并说明。只有选“精读”才进一步解读。

每周六北京时间 17:00 检查已入库的预印本。核实正式发表后立即在原条目上更新题录。暂时拿不到出版版全文就保留原 PDF，下周继续查。新 PDF 入库并验证完整可读后，才将对应的旧预印本附件移入回收站。旧件有批注、笔记或引用依赖时保留两版。

[只读查询脚本](scripts/zotero_lookup.py) 按 DOI、PMID、arXiv 编号和题名查找论文，`--audit` 列出未分类和疑似重复记录，`--preprints` 用 PyMuPDF 结合题录与 PDF 首页列出周检候选。写入使用 [Zotero 本地接口](https://www.zotero.org/support/dev/web_api/v3/local_api)，需要桌面端可用并有写入授权。文献库和授权信息留在本机。

## 跨 Agent 共享记忆

本机各客户端共用[同一个读写入口](scripts/shared_memory.py)。接手先按项目查已确认决定和原始出处。新的经验先进入候选，用户确认后才生效。同一项目、同一主题只返回当前决定，旧版保留替代关系。周六复盘同时看新候选和返工标记。

命令行用 Python 3.12 即可。需要 MCP 的客户端可在独立环境安装 `mcp>=1.12,<2`，把 stdio 服务 `personal_agent` 的命令设为该环境的 Python，参数依次为 [shared_memory.py](scripts/shared_memory.py) 的绝对路径、`serve`。它提供 `recall`、`propose` 和三个公开数据查询工具 `gene_evidence`、`search_papers`、`preprint_history`。确认和停用决定走[本机命令](references/knowledge.md#接续与记忆)。不启动网络监听。

Windows 数据目录为 `%LOCALAPPDATA%\PersonalAgent`。决定保存在 `shared.sqlite3`。可在同目录用 `sources.json` 指向已有课题页、工作日志和技能规则，例如 `{"示例课题":{"aliases":["示例"],"files":["D:/Example/WORKLOG.md"]}}`。只有指定项目和关键词后才查对应文件的片段。库、来源配置和私人内容均留在仓库外。

## 和 Dot 一起用

先在 [ChatGPT 打开 Dot](https://chatgpt.com/dots)，再从桌面端的 Dot 资料页[连接本机](https://learn.chatgpt.com/docs/dots/computers-and-apps)。电脑在线、桌面应用打开时，可把下面这段发给 Dot。

> 接续我的科研、周报和知识库任务时，需要本机材料就交给这台电脑的 Codex，用 `$personal-agent`。带上我的原始要求、适用项目、材料位置和本次允许的操作。记住我明确的长期偏好和项目决定，标明适用范围。临时要求只用一次。收到纠正时交回原任务处理，技能改法先给我看。先做一次只读试跑，告诉我本机实际读到的技能标题，以及它会怎样处理“上周说这次把文献放进周报，本周只说照旧”。不要再建定时任务。

试跑应由本机 Codex 报出入口标题，说明本周只整理工作 Notebook。Dot 的[私人笔记](https://learn.chatgpt.com/docs/dots/tasks-and-memory)和 Codex 记忆分别管理。项目原始依据沿用已有日志或 Obsidian 链接。

## 本机复盘

启用时在 Windows 创建 `%LOCALAPPDATA%\PersonalAgent\Review`，让本机 Codex 按[后台复盘](references/improvement.md#后台复盘)处理空标记和待审候选。只有明确交给本技能且出现纠正或返工的任务才留标记。无新事项时安静结束。停用时暂停该计划并移走复盘目录。

## 吸纳了哪些项目

| 来源 | 融入的做法 |
| --- | --- |
| [Ning · codex-omics-skills](https://github.com/ning2978/codex-omics-skills/tree/b3d886b043ef4d28e53728481ccc301780d99bc6/skills) | 分文库质控、正向和竞争标记、按空间平台选择方法、分区置换。标记与邻域脚本按本工作流独立实现 |
| [GPTomics · bioSkills](https://github.com/GPTomics/bioSkills/tree/d91ed3d563019e649dc854c56ccd62551359488a) | 区分组成与表达，比较前判断混杂，按点位或细胞选空间分析。仓库已归档，示例需核实版本和数据层 |
| [K-Dense · Scientific Agent Skills](https://github.com/K-Dense-AI/scientific-agent-skills/tree/e4e38c16181e688f379e7fbe287a9fae882b447d/skills) | AnnData 计数层、分组求和与元数据对齐，差异分析前核对样本与设计 |
| [Google DeepMind Science Skills](https://github.com/google-deepmind/science-skills/tree/370f8f33e5bb27dffe8289ea9bdec436686613ce/skills) | 按来源选库、跨库核对标识、精简证据输出，从已完成工作中提炼可复用步骤 |
| [Nature Skills](https://github.com/Yuan1z0825/nature-skills) | 对照原图与原文，按需配合文献、统计、绘图和润色技能 |
| [Supervisor-Skills](https://github.com/HKUSTDial/Supervisor-Skills) | 从竞争解释、评测公平性和证据链判断选题与论文主张 |
| [Obsidian Skills](https://github.com/obsidianmd/obsidian-skills) | 沿用现有笔记、双链、Bases 视图和 Canvas |
| [Ponytail](https://github.com/DietrichGebert/ponytail) | 先找具体失败，控制修改和验证范围 |
| [ANWS](https://github.com/Haaaiawd/ANWS) | 追溯实际交付包，分析 Git 共改与复杂度热点 |
| [TalosBrain](https://github.com/Hanhan758/talosbrain) | 本地 MCP 共享项目决定，按来源检索，区分临时要求与长期偏好，候选经确认后替代旧决定 |
| [Harness²](https://github.com/google-research/harness2) | 用相同输入比较改动前后，再用相邻任务检查副作用 |
| [Matt Pocock Skills](https://github.com/mattpocock/skills) | 按需追问方案、接续教学、任务复盘和精简指令 |

指南可独立使用，专项技能按需另装。已有 [Trellis](https://github.com/mindfold-ai/Trellis) 的项目沿用其工作流。

## 外部导航

[Awesome · 按主题浏览资源清单](https://github.com/sindresorhus/awesome) 仅作导航。

## 脚本许可

[pseudobulk 汇总](scripts/omics_pseudobulk.py)改编自 K-Dense 的 Scanpy 技能，改用 SciPy 稀疏矩阵汇总。[来源与许可](scripts/LICENSE-K-Dense.txt)保留该技能及仓库的许可声明。

科研查询为独立实现。参考 Google LLC 2026 年发布的 [Science Skills](https://github.com/google-deepmind/science-skills#licensing--disclaimer) 的工作方法，增加人鼠关系、历史题名查重和本地候选背景分析。未打包上游脚本或数据库。使用第三方数据时请遵守[对应数据源的条款](https://github.com/google-deepmind/science-skills/blob/main/SKILL_LICENSES.md)。

[共改分析](scripts/git_forensics.py) 和 [热点分析](scripts/git_hotspots.py) 改编自 ANWS，保留[原 MIT 声明](scripts/LICENSE-ANWS.txt)。该声明适用于这两个脚本。
