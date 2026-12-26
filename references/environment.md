# R 和 Python 运行环境

## R 环境

本机试用 R 4.5.2。按用到的步骤加载相应包。在技能根目录 `source("scripts/omics_qc.R")` 或 `source("scripts/omics_pseudobulk.R")` 后用函数。差异分析从命令行运行 `Rscript scripts/omics_de.R` 并传入[相应参数](differential.md#bulk-转录)。若 Rscript 未加入 PATH，在 PowerShell 中用 `& 'R 安装目录\bin\Rscript.exe'` 的实际路径。

Windows 下若命令行运行 `library(Seurat)` 已出结果却异常退出，先检查本进程的 `PROCESSOR_ARCHITECTURE`。[cli 3.6.6 的退出逻辑](https://github.com/r-lib/cli/blob/v3.6.6/src/thread.c#L77-L92)会读取这个值。本机在空值下单独载入 cli 即可复现。以下命令仅在缺失时为当前 PowerShell 及子进程恢复系统值，不改系统配置。需在启动 R 之前运行。

```powershell
if (-not $env:PROCESSOR_ARCHITECTURE) {
    $env:PROCESSOR_ARCHITECTURE = [Environment]::GetEnvironmentVariable('PROCESSOR_ARCHITECTURE', 'Machine')
}
```

| 任务 | 已试用版本 |
| --- | --- |
| 逐细胞指标和汇总 | scuttle 1.18.0、Matrix 1.7-5 |
| RNA 与蛋白差异 | edgeR 4.6.3、limma 3.64.3 |
| 分群、整合与点图 | Seurat 5.5.1、SeuratObject 5.4.0 |
| 拟时序与供者分折 | monocle3 1.4.26、rsample 1.3.2 |
| 空间邻域 | spatstat.geom 3.8.1、spdep 1.4.2，公开例子另用 spatstat.data 3.1.9 |
| 质控、注释与整合诊断 | DropletUtils 1.28.1、SoupX 1.6.2、scDblFinder 1.24.10、SingleR 2.10.0、BiocNeighbors 2.2.0 |
| 调控与通讯 | AUCell 1.30.1、decoupleR 2.14.0、[LIANA 0.1.14](https://github.com/saezlab/liana/tree/6cab46c54234f861ea176c3de77c4b8aa45ecb3d) |
| 丰度、染色质、免疫受体和空间域 | speckle 1.8.0、miloR 2.4.1、Signac 1.17.1、scRepertoire 2.4.0（另需 [evmix 2.12](https://cran.r-project.org/src/contrib/Archive/evmix/)）、Banksy 1.4.0 |
| 同样本多组学、缺失与空间映射 | mixOmics 6.32.0、MSnbase 2.34.1、Bioconductor spacexr 1.0.0 |

表中包含隔离试跑的版本。运行前用 `packageVersion()` 与 `find.package()` 核对实际加载项。以 [scDblFinder](qc.md#r-双细胞) 为例，在本机 xgboost 3.2.1.1 下需留意旧版参数被忽略的警告。按相应 [Bioconductor 发行版](https://bioconductor.org/install/)选包，不在已有课题环境里整体升级。

在本机 R 4.5 中需要上表的额外包时，开一个新 R 会话，在首次加载包前将独立目录放在最前。其他项目沿用各自的包库。该目录不随仓库分发，换机时按任务选包。

```r
extra <- file.path(Sys.getenv("LOCALAPPDATA"), "PersonalAgent", "R-4.5")
stopifnot(dir.exists(extra))
.libPaths(c(extra, .libPaths()))
```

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
