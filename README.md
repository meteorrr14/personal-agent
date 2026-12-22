# Personal Agent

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
| 只讲这张图，每个子图能支持什么结论？ | [读论文](references/reading.md) |
| 帮我挑实验设计的漏洞，重点看供者划分。 | [做研究](references/research.md) |
| 接着上次的进度，换个例子让我练习。 | [接续工作](references/knowledge.md) |
| 本地通过了，集群为何还在跑旧脚本？ | [工程追溯与 Git 命令](references/engineering.md) |
| 复盘这次返工，先别改文件。 | [改进做法](references/improvement.md) |

## 吸纳了哪些项目

| 来源 | 融入的做法 |
| --- | --- |
| [Nature Skills](https://github.com/Yuan1z0825/nature-skills) | 对照原图与原文，按需配合文献、统计、绘图和润色技能 |
| [Supervisor-Skills](https://github.com/HKUSTDial/Supervisor-Skills) | 从竞争解释、评测公平性和证据链判断选题与论文主张 |
| [Obsidian Skills](https://github.com/obsidianmd/obsidian-skills) | 沿用现有笔记、双链、Bases 视图和 Canvas |
| [Ponytail](https://github.com/DietrichGebert/ponytail) | 先找具体失败，控制修改和验证范围 |
| [ANWS](https://github.com/Haaaiawd/ANWS) | 追溯实际交付包，分析 Git 共改与复杂度热点 |
| [TalosBrain](https://github.com/Hanhan758/talosbrain) | 分开处理临时要求、项目决定和长期偏好 |
| [Harness²](https://github.com/google-research/harness2) | 用相同输入比较改动前后，再用相邻任务检查副作用 |
| [Matt Pocock Skills](https://github.com/mattpocock/skills) | 按需追问方案、接续教学、任务复盘和精简指令 |

指南可独立使用，专项技能按需另装。已有 [Trellis](https://github.com/mindfold-ai/Trellis) 的项目沿用其工作流。安装不会启动后台任务、写入长期记忆或自动修改技能。

## 外部导航

[Awesome · 按主题浏览资源清单](https://github.com/sindresorhus/awesome) 仅作导航。

## 脚本许可

[共改分析](scripts/git_forensics.py) 和 [热点分析](scripts/git_hotspots.py) 改编自 ANWS，保留[原 MIT 声明](scripts/LICENSE-ANWS.txt)。该声明适用于这两个脚本。
