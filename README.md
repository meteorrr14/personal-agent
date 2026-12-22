# Personal Agent

一套面向个人科研与知识工作的 Codex Skill。用 `$personal-agent` 指定任务，按需读取相关方法。读一张图就聚焦这张图，比较两版实验就先对齐数据和评价口径。

> 例｜这次 GMP 分支排名从 12 变到 47，能说模型变差了吗？
>
> 先确认两次排的是同一个分支、同一批候选，且打分方法一致。如果一次是分支排名，一次是全局排名，现有数字无法支持模型退步的结论。下一步应在共同候选池中用相同的分支指标重算。

## 吸纳了哪些项目

| 项目 | 采用的部分 | 在本仓库中的形式 |
| --- | --- | --- |
| [Nature Skills](https://github.com/Yuan1z0825/nature-skills) | 原文与子图定位、主张与证据的对应、统计审查、科研绘图和润色 | 读论文和写稿时按需配合已安装的专项技能 |
| [Supervisor-Skills](https://github.com/HKUSTDial/Supervisor-Skills) | 选题推演、基线公平性、泛化评测、方法论文论证 | 结合个人科研流程，按需调用选题、评测和方法论文三个技能 |
| [Ponytail](https://github.com/DietrichGebert/ponytail) | 围绕具体失败做最小有效改动，只做能影响下一步决策的检查 | 融入工程处理原则，不附带插件或钩子 |
| [Obsidian Skills](https://github.com/obsidianmd/obsidian-skills) | 维护双链与属性、Bases 视图、Canvas 和运行中的库 | 在知识库内按任务配合相应扩展，保留原有目录和入口 |
| [Harness²](https://github.com/google-research/harness2) | 根据执行证据定位失败，在相同输入下比较新旧方案，再看相邻任务有无退步 | 提炼为用户发起的技能复盘方法，未部署递归执行框架 |
| [TalosBrain](https://github.com/Hanhan758/talosbrain) | 区分临时要求、项目决定和长期偏好，关联笔记时保留依据 | 融入知识整理规则，未安装后台服务，不自动写入长期记忆 |
| [Matt Pocock Skills](https://github.com/mattpocock/skills) | [方案追问](https://github.com/mattpocock/skills/blob/main/skills/productivity/grill-me/SKILL.md)、[任务复盘](https://github.com/mattpocock/skills/blob/main/skills/engineering/retro/SKILL.md)、[指令编写](https://github.com/mattpocock/skills/blob/main/skills/productivity/writing-for-agents/SKILL.md)、[接续教学](https://github.com/mattpocock/skills/blob/main/skills/productivity/teach/SKILL.md) | 将四种做法融入现有指南。需要时用自然语言提出，不额外安装插件或注册斜杠命令 |
| [ANWS](https://github.com/Haaaiawd/ANWS) | Git 共改、复杂度热点、从源码追溯实际交付包 | 随仓库提供两个本地改编的 Python 脚本，构建检查经验写入工程指南 |

个人定制主要体现在逐子图汇报、多组学与造血分支排名的比较、周报和文献记录分开管理，以及区分本地测试、集群运行和正式验证。项目若已使用 [Trellis](https://github.com/mindfold-ai/Trellis)，继续沿用项目约定。

## 外部导航

[Awesome · 按主题浏览资源清单](https://github.com/sindresorhus/awesome) 仅供查找外部资源，不参与技能执行或自动收录。

## 如何使用

在已有授权的机器上，首次安装到空目录可运行以下命令。

```sh
git clone https://github.com/meteorrr14/personal-agent.git "$HOME/.agents/skills/personal-agent"
```

若已通过 Git 安装，更新前先确认本地改动，再执行 `git -C "$HOME/.agents/skills/personal-agent" pull --ff-only`。在 Codex 新会话中输入 `$personal-agent` 和任务。以下几类请求分别对应五份按需读取的指南。

| 请求示例 | 对应指南 |
| --- | --- |
| 先翻译图注，再讲每个子图做了什么、能说明什么。 | [文献精读](references/reading.md) |
| 帮我比较这两组模型，指出哪些差异能归因于方法。 | [科研判断](references/research.md) |
| 帮我把验证方案问透，先追问会改变实验设计的关键决定。 | [方案追问](references/research.md#按需追问方案) |
| 接着上次的内容教我供者划分，先换个例子让我试试。 | [接续教学](references/knowledge.md#接续教学) |
| 参照上周的格式整理进展，标出还在运行的实验。 | [知识与记忆](references/knowledge.md) |
| 本地运行正常，集群却在用旧脚本，帮我查交付包。 | [工程追溯](references/engineering.md) |
| 上次报告漏了图 3d，帮我复盘。先别改。 | [任务复盘](references/improvement.md#复盘一次任务) |
| 我只问一张图，怎么每次都生成全文报告？帮我改一下技能。 | [指令改进](references/improvement.md#让指令在合适的任务中生效) |

入口见 [SKILL.md](SKILL.md)。核心指南可以单独使用。外部技能和服务按需另装，仓库不含个人笔记、研究数据或账号配置。

## Git 分析工具

在要分析的 Git 仓库根目录运行。下例使用 PowerShell 和 Python 3.12，将 `$file` 换成目标文件的仓库相对路径。共改分析依赖 Git，热点分析另需 `lizard`，示例用 `uv` 在隔离环境运行。

```powershell
$skill = Join-Path $HOME '.agents/skills/personal-agent'
$file = 'src/model.py'
py -3.12 -X utf8 "$skill/scripts/git_forensics.py" --repo . --focus "$file" --days 180
uv run --no-project --isolated --python 3.12 --with lizard python -X utf8 "$skill/scripts/git_hotspots.py" --repo . --days 180
```

共改频率和复杂度用于选择值得检查的文件，实际依赖要回到代码和提交差异确认。

## 来源与许可

[git_forensics.py](scripts/git_forensics.py) 和 [git_hotspots.py](scripts/git_hotspots.py) 源自 ANWS 的 Git 分析工具，保留 [原 MIT 许可声明](scripts/LICENSE-ANWS.txt)。该声明仅对应上述脚本。其他项目在此列出方法来源或可选配合关系，未打包分发它们的完整技能、插件或模型。
