# 工程追溯

先明确可观察的异常和最后一次正常结果。沿实际输入、代码、运行环境和交付物追到最早产生差异的地方。先试能区分原因的一项检查，再改来源，用同一输入核对结果。已有定位证据就直接修正，按[验证范围](improvement.md#验证)判断是否需要再测相邻用法。

接手陌生仓库时沿用项目的 AGENTS.md 和已有 Trellis 约定。从一次典型任务找到实际入口、可运行的最小示例和预期输出。[评估仓库是否方便接手](https://github.com/mihail911/modern-software-dev-assignments/blob/master/week5/assignment.md)时，指出哪一步需要猜、缺什么信息、怎样从产物确认补齐。

## 交付与运行

查集群问题先看项目服务器指南和成功脚本。沿实际入口核对工作目录、解释器、依赖及资源路径。Python 和 R 看实际加载位置。怀疑版本错配时直接读包内成员，对照部署目录和运行日志。Windows 生成的 Slurm 与 shell 脚本要在交付包内确认 LF 换行。

报告证据能确认的最新阶段，区分本地测试、远端提交、启动、完成、结果回传与正式评价。只审查时不提交作业。

设计或修订 [MCP 工具](https://github.com/mihail911/modern-software-dev-assignments/blob/master/week2/assignment.md)时，用一次真实衔接来检验接口。例如查找结果给出的编号应能直接用于读取。编号无效就指出需更正的字段，临时限流才按服务提示稍后重试。检验查询时止于读取。

### Slurm 数组与失败步骤

在有权限的集群上，按[作业数组](https://slurm.schedmd.com/job_array.html)展开查看等待和运行的任务，再从 [sacct](https://slurm.schedmd.com/sacct.html) 查已记账的步骤。下例把编号换成提交回执上的作业号。可直接把第二条的输出带回本地。查步骤时保留 `.batch`、`.extern` 和编号步骤，不加 `-X`。

```sh
squeue --array -j 12345
sacct --array -nP -j 12345 -o JobID,State,ExitCode,DerivedExitCode
```

要核对一批任务，用[只读汇总](../scripts/slurm_accounting.py)处理以上四列的原始输出。若有提交清单，用 `--expected expected.txt`，每行一个真实任务号，如 `12345_7`。没有清单就去掉该参数。

```powershell
py -3.12 -X utf8 scripts/slurm_accounting.py sacct.txt --expected expected.txt
```

`observed` 按任务数，子步骤不另算。先看 `missing`、`unexpected` 和 `inspect`。查不到先核对集群、时间窗与记账延迟。父行即使是 `COMPLETED 0:0`，仍可能有非零[派生退出码](https://slurm.schedmd.com/job_exit_code.html)或失败步骤。按具体步骤回查日志与脚本是否传回错误，区分[内存不足、超时和取消](https://slurm.schedmd.com/job_state_codes.html)。汇总只覆盖能读到的记录，`completed` 还须对照预期产物和结果表，不能直接据此重投或宣称实验有效。

## 性能与复现

先确认关心的是耗时、吞吐、内存、体积还是输出质量。用同一代表输入复现当前做法，核对输出是否完整、工作量是否一致，再比较耗时。固定设备、版本以外的配置和并发，区分首次启动、缓存命中与稳定运行。差异接近波动时复测，并给出波动范围。记录能重跑的入口和条件，单次局部加速不推断全流程收益。模型效果按[模型评测与排名](research.md#模型评测与排名)判断。

找不到瓶颈时先分段计时。若耗时集中在 Python 计算，可用 [`python -m cProfile -s cumulative script.py`](https://docs.python.org/3/library/profile.html) 定位。累计耗时高而自身耗时低就追下游，调用次数异常多就查重复工作。改后关闭分析器再计时。其他环境按 [MIT 性能分析讲义](https://missing.csail.mit.edu/2026/debugging-profiling/)选工具。

要[降低 Agent 成本](https://github.com/mihail911/modern-software-dev-assignments/blob/master/week6/assignment.md)时，先看消耗集中在反复读材料、工具返回还是重试。只改对应环节，在未用于调试的同类任务上比较两版。两版都交付正确且完整才比总成本，包含子任务和重试。缺少计费数据时只报实测用量或耗时。

## GitHub 项目跟踪

周检只跟踪已指定的项目。按[来源表与运行命令](../README.md#怎样跟进更新)检查默认分支、main 下的指定目录或正式版，另查 Blender 5.2 LTS 与 Pascal CLI。表格末列为“周检范围”。只在安排记录时用 `--record` 保存成功查询的版本。查询失败指出缺口，记录表示上次观察，实际安装版本另查。

有变动时按[来源表](../README.md#吸纳了哪些项目)第三列定位本机用法。目录订阅只看指定路径。借鉴的方法看能否减少已有错误，备查条目核实名称、输入和来源，改编代码对照旧原版、本地与上游新版。只查更新就说明实际影响，周检无新事项时安静结束。

### 试用与升级

先沿调用路径区分源码、程序、MCP 服务、项目技能和定制文件。核对实际加载版本、工作树与跟踪分支。查上游正式发布和变更说明，源码部署或无发行版才按提交比较。

需要区分“已经部署”和“上游有更新”时，先核对实际程序来源和版本。源码仓库有跟踪分支时，用 `git status --short --branch` 看本地修改，获准刷新远端引用后再按 [rev-list](https://git-scm.com/docs/git-rev-list) 运行 `git rev-list --left-right --count 'HEAD...@{upstream}'`。左列是本地独有提交，右列是跟踪分支独有提交。两边都有时先定位本地定制，不能按单向落后处理。未刷新过的跟踪分支只代表上次获取的状态。

只为影响当前用途的变化做隔离试用，用同一份输入另存输出。比如 Sculta 要分看部件、尺寸、网格、材质和最终网页，预览变化不能证明网页质量变化。技能行为按[同条件试用](improvement.md#验证)判断。

获准升级后，保留原版本、路径与本地定制，按需更新程序、接口或指南。核实原项目入口加载了目标版本、代表任务可用，说明替换范围与恢复方式。出现回归就沿用原配置。

## Git 漏改与回归

先看 diff 和实际调用。怀疑漏改配套文件时查[共改记录](../scripts/git_forensics.py)，要挑出反复变动的复杂代码时再看[热点](../scripts/git_hotspots.py)。在仓库根运行，替换目标相对路径。热点另需 `lizard`，下例用 `uv` 隔离运行。

```powershell
$skill = Join-Path $HOME '.agents/skills/personal-agent'
$file = 'src/model.py'
py -3.12 -X utf8 "$skill/scripts/git_forensics.py" --repo . --focus "$file" --days 180
uv run --no-project --isolated --python 3.12 --with lizard python -X utf8 "$skill/scripts/git_hotspots.py" --repo . --days 180
```

单文件以目标文件的修改提交数为分母。去掉 `--focus` 和文件名可看全局，分母取两文件中较大的修改提交数。默认单文件不限频率，全局最低频率为 0.3。可用 `--threshold` 调整，筛选后按次数取前 `--top` 条。样本少、浅克隆或批量导入会影响解释。共改频率与热点只帮助选读，判断是否漏改要回到代码。

**文件改过名**　以上统计按历史路径分开计。若刚重命名就出现“只改过一次”，先用 [git log](https://git-scm.com/docs/git-log) 单文件追踪，再按旧路径补看配套改动。改名提交可能同时涉及两边，别把次数简单相加。

```powershell
git -c core.quotePath=false log --follow --name-status --format="%h %cs %s" -- "$file"
```

本地两次提交试例中，中文文件名和空格均能读取。Python 文件第二次改名，新名只有一次记录，配套 R 文件有两次。[Lizard](https://github.com/terryyin/lizard) 1.26.2 读取了两种语言。热点只包含当前存在且解析器支持的文件，数据表与已删除文件需要另查。
