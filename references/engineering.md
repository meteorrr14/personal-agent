# 工程追溯

先明确可观察的异常和最后一次正常结果。沿实际输入、代码、运行环境和交付物追到最早产生差异的地方。先试能区分原因的一项检查，再改来源，用同一输入核对结果。已有定位证据就直接修正，按[验证范围](improvement.md#验证)判断是否需要再测相邻用法。沿用项目的 AGENTS.md 和已有 Trellis 约定。

## 交付与运行

查集群问题先看项目服务器指南和成功脚本。沿实际入口核对工作目录、解释器、依赖及资源路径。Python 和 R 看实际加载位置。怀疑版本错配时直接读包内成员，对照部署目录和运行日志。Windows 生成的 Slurm 与 shell 脚本要在交付包内确认 LF 换行。

报告证据能确认的最新阶段，区分本地测试、远端提交、启动、完成、结果回传与正式评价。只审查时不提交作业。

## Git 漏改与回归

先看 diff 和实际调用。怀疑漏改配套文件时查[共改记录](../scripts/git_forensics.py)，要挑出反复变动的复杂代码时再看[热点](../scripts/git_hotspots.py)。在仓库根运行，替换目标相对路径。热点另需 `lizard`，下例用 `uv` 隔离运行。

```powershell
$skill = Join-Path $HOME '.agents/skills/personal-agent'
$file = 'src/model.py'
py -3.12 -X utf8 "$skill/scripts/git_forensics.py" --repo . --focus "$file" --days 180
uv run --no-project --isolated --python 3.12 --with lizard python -X utf8 "$skill/scripts/git_hotspots.py" --repo . --days 180
```

单文件以目标文件的修改提交数为分母。去掉 `--focus` 和文件名可看全局，分母取两文件中较大的修改提交数。默认单文件不限频率，全局最低频率为 0.3。可用 `--threshold` 调整，筛选后按次数取前 `--top` 条。样本少、浅克隆或批量导入会影响解释。共改频率与热点只帮助选读，判断是否漏改要回到代码。
