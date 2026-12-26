# 集群记账与版本核对

## Slurm 数组与失败步骤

在有权限的集群上，按[作业数组](https://slurm.schedmd.com/job_array.html)展开查看等待和运行的任务，再从 [sacct](https://slurm.schedmd.com/sacct.html) 查已记账的步骤。下例把编号换成提交回执上的作业号。可直接把第二条的输出带回本地。查步骤时保留 `.batch`、`.extern` 和编号步骤，不加 `-X`。

```sh
squeue --array -j 12345
sacct --array -nP -j 12345 -o JobID,State,ExitCode,DerivedExitCode
```

要核对一批任务，用[只读汇总](../scripts/slurm_accounting.py)处理以上四列的原始输出。若有提交清单，用 `--expected expected.txt`，每行一个真实任务号，如 `12345_7`。没有清单就去掉该参数。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/slurm_accounting.py" sacct.txt --expected expected.txt
```

`observed` 按任务数，子步骤不另算。先看 `missing`、`unexpected` 和 `inspect`。查不到先核对集群、时间窗与记账延迟。父行即使是 `COMPLETED 0:0`，仍可能有非零[派生退出码](https://slurm.schedmd.com/job_exit_code.html)或失败步骤。按具体步骤回查日志与脚本是否传回错误，区分[内存不足、超时和取消](https://slurm.schedmd.com/job_state_codes.html)。汇总只覆盖能读到的记录，`completed` 还须对照预期产物和结果表，不能直接据此重投或宣称实验有效。

## 试用与升级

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

本地两次提交试例中，中文文件名和空格均能读取。其中一个文件第二次改名，新名只有一次记录，未改名的配套文件有两次。[Lizard](https://github.com/terryyin/lizard) 1.26.2 读取了两种语言。热点只包含当前存在且解析器支持的文件，数据表与已删除文件需要另查。
