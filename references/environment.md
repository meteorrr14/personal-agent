# 分析环境

## Python 环境

先用已有项目环境。无专用环境时，本机使用 `%LOCALAPPDATA%\PersonalAgent\omics\Scripts\python.exe`。在技能根目录按[直接依赖版本](../scripts/requirements-omics.txt)配置，以下为 Windows PowerShell 示例。已有环境可跳过创建。

```powershell
$envDir = Join-Path $env:LOCALAPPDATA 'PersonalAgent\omics'
$py = Join-Path $envDir 'Scripts\python.exe'
if (-not (Test-Path -LiteralPath $py)) { uv venv --python 3.12 $envDir }
uv pip install --python $py -r scripts/requirements-omics.txt
& $py scripts/omics_de.py --help
```

指南示例中的 `python` 指所选环境的解释器，PowerShell 可替换成 `& $py`。基础环境用于单细胞常规步骤、bulk、蛋白、活性、轨迹和建模。CellBender 等重型工具按需另配。

### Python 扩展环境

表内五项已在同一个 [Python 3.12 扩展环境](../scripts/requirements-omics-extra.txt)跑过对应示例。用 `$extraPy`，与基础环境按细胞键或样本键交接。两份依赖中的 scikit-learn、PyDESeq2 和 AnnData 版本不同。安装时分开，已有可用环境直接选解释器。

```powershell
$extraDir = Join-Path $env:LOCALAPPDATA 'PersonalAgent\omics-extra'
$extraPy = Join-Path $extraDir 'Scripts\python.exe'
if (-not (Test-Path -LiteralPath $extraPy)) {
    uv venv --python 3.12 $extraDir
    uv pip install --python $extraPy -r scripts/requirements-omics-extra.txt
}
& $extraPy -c "import celltypist, pertpy, liana, banksy, scirpy"
```

| 任务 | 试过的主要依赖 | 适用范围 |
| --- | --- | --- |
| [训练小型参考](cell-labels.md#注释与标记) | celltypist 1.7.1、scikit-learn 1.7.2 | 1.10.0 已移除训练还在传的参数 |
| [邻域丰度](cell-groups.md#邻域差异丰度) | pertpy 1.4.0、PyDESeq2 0.5.4 | PyDESeq2 0.7.0 在此处缺少旧接口，bulk 仍用 0.7.0 |
| [通讯](signals.md#细胞间表达关联) | LIANA+ 2.1.2、AnnData 0.13.5、Scanpy 1.12.6、pandas 2.3.3 | 分样本推断与候选覆盖 |
| [空间域](domains.md#比较空间权重) | pybanksy 1.3.5、AnnData 0.13.5、scikit-learn 1.7.2 | 同一表达和坐标，比较两个权重 |
| [免疫受体](modalities.md#免疫受体的配对分母) | Scirpy 0.26.1、AnnData 0.13.5 | 只核对现成注释里的链配对 |

### 其他工具环境

[投稿图检查](pdf.md#投稿前核对-pdf)另用 Python 3.12 和 PyMuPDF 1.28.2，[比较前后](pdf.md#核对改图前后)还使用 Pillow 13.0.0。

## 何时才用 R

默认只走 Python。先按输入、要估计的量和输出定义找替代。缺包、课程用 R 或手里有旧代码，都不足以换语言。只需完成同一研究目标时，选可用的 Python 方法并注明实际方法。

若确需保留某个算法的原始定义或读取专有对象，查明目前没有满足要求的 Python 实现后，仅那一步用 R。例如复现 [emptyDrops](https://bioconductor.org/packages/release/bioc/html/DropletUtils.html) 的检验不能交付 CellBender 的后验概率，复核 [RCTD](https://github.com/dmcable/spacexr) 的权重也不能拿其他方法的丰度代替。说明缺口，按原方法保留版本、单位和标识，结果按键带回 Python。普通任务不做双份复算。

旧项目或笔记中的脚本（如 `omics_pseudobulk.R`）可从[历史快照](https://github.com/meteorrr14/personal-agent/tree/f42444c10b5ea7d7d8fc4938527f195f9e184e9e/scripts)查原实现。
