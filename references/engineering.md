# 工程追溯

延续 Ponytail 的小范围修改原则。先确定具体失败、受影响的入口和能改变下一步的证据。能从当前命令或产物定位时就从那里开始。遵循当前项目的 AGENTS.md。已使用 Trellis 的项目沿用原有工作流。

## 交付包与集群

从实际运行命令追到解释器、工作目录、入口脚本、依赖和资源文件。源码、打包结果、部署目录和已运行版本可能不同。多组件项目按工作区清单判断构建边界。Python 和 R 要对照实际加载路径，避免仅凭包名推断使用了哪一份代码。

查集群交付问题时先看项目服务器指南和最近成功的脚本。针对漏文件或版本错配，列出包内成员再读对应入口。Windows 生成的 Slurm 和 shell 脚本要写 LF，核对压缩包内的实际字节。远端提交、开始运行、训练完成、结果回传和正式评价分别报告。有本地测试时说明覆盖范围，单纯审查不提交作业。

## Git 漏改与回归

先看相关 diff 和历史。怀疑配套文件漏改时，按需运行 [共改脚本](../scripts/git_forensics.py)。在目标仓库根目录执行，`$skill` 设为本技能所在目录，`$file` 是相对仓库根的路径。Windows 优先用 Python 3 启动器。

```powershell
py -3.12 -X utf8 "$skill\scripts\git_forensics.py" --repo . --focus "$file" --days 180
```

单文件频率以目标文件发生变化的提交数为分母。需要全局共改时才去掉 `--focus "$file"`，此时按两个文件中较大的提交次数计算。浅克隆、历史少或批量导入都会影响解释。用实际调用和 diff 判断是否漏改，不能按频率自动宣布存在缺陷。

只在定位反复改动的复杂代码时用 [热点脚本](../scripts/git_hotspots.py)。它另需 `lizard`，可用 `uv run --no-project --isolated --python 3.12 --with lizard python -X utf8 "$skill\scripts\git_hotspots.py" --repo . --days 180`。修改次数乘以最大圈复杂度只用于挑选值得阅读的文件。

保留自 [ANWS](https://github.com/Haaaiawd/ANWS) 的两份本机定制脚本和交付检查经验。脚本许可见 [MIT 声明](../scripts/LICENSE-ANWS.txt)。
