# 空间组学分析

先确认每个点代表什么，再选方法。结合组织切片核对坐标方向、物理尺度、配准和可用区域。保留供者、切片、视野、区域与观测 ID 的关系。不同坐标系的视野独立建图。相邻视野先确认已配准且重叠区去重。

## 按观察单位选分析

| 手头的数据 | 能回答的问题与关键限制 |
| --- | --- |
| Visium 等混合 spot | 空间域、空间变化基因和细胞组成可分别研究。做反卷积先查参考是否覆盖相关组织与类型，确认共同基因和原始层。缺少类型时检查残差与已知组织结构，不强行解释相近类型的权重 |
| Visium HD 等分箱 | 保留 bin 尺寸和覆盖率，换相邻尺度看结构是否稳定。只有经分割和归属检查后才能把节点解释为细胞 |
| Xenium 等分割 RNA 细胞 | 回到组织图和分子位置核对边界、阴性对照、分子归属和面板覆盖。用[单细胞参考](single-cell.md#注释与标记)转移标签时检查独立样本、混淆类型和未知类。投票占比不能直接解释为正确概率 |
| CODEX、IMC 等成像蛋白 | 先查各通道背景、配准、分割和批次，再看表型与空间邻域。强度值不走 RNA 计数模型 |

## 切片内邻域

要问“两种已标注细胞是否比随机分配更常相邻”，选定一对类型和有依据的半径。计数同一张切片内不同类型间的无向边，每条只计一次。若问题是最近距离、固定一类的位置、避开组织空洞或跨屏障，需换相应的图或零模型。

[邻域工具](../scripts/omics_spatial.py)读取带表头的 TSV，每行一个分割细胞。列为 `donor, section, cell_id, x_um, y_um, cell_type`，分区置换另需 `region`。坐标已换算为微米。保留其他已知类型，先检查缺失和未定标签，不为运行而强制赋型。遇未知标签、重复键或缺坐标时检查 `status`。

使用包含 NumPy、pandas 和 SciPy 的 Python。Windows 本机可用 `$env:LOCALAPPDATA\PersonalAgent\omics\Scripts\python.exe`。以下在技能根目录执行。

```sh
python scripts/omics_spatial.py cells.tsv --pair H E --radius-um 10 --permutations 999 --seed 42 --out edges.tsv
```

H、E 和 10 微米是示例。每个供者的每张切片单独建图，固定几何和类型数，置换所有标签。若两类都集中在某个组织区室，加 `--within-region` 在预先定义的区内交换标签，图仍保留跨区边。根据研究问题选零模型，不按哪个结果更显著来选择。

`observed` 与 `null_mean` 比较指定类型对的边数。`p_upper` 为含加一校正的单侧置换概率。若本次置换与观测全相同，`no_variation` 不报概率。缺一类或无边也不能估计。多对或多半径探索需另处理多重比较。切片内邻近只能提示空间关联。组间推断回到独立个体，并考虑多切片嵌套、组织面积、密度和细胞组成。

## 按需扩展

按数据类型或平台名查[组学方法目录](omics-catalog.md)。例如查 Xenium 能分别找到分割、图像叠加、注释转移和邻域分析。

- [混合点位](https://github.com/ning2978/codex-omics-skills/tree/main/skills/spatial/low-resolution/visium-spot)可查 RCTD 与 cell2location。后者的[教程](https://cell2location.readthedocs.io/en/latest/notebooks/cell2location_tutorial.html)要求未归一化的空间计数。先用已知组成的混合例子核对丰度单位和漏掉参考类型时的偏差。
- [高分辨率平台](https://github.com/ning2978/codex-omics-skills/tree/main/skills/spatial/high-resolution)按实际平台选择分割复核或标签转移。[空间专题](https://github.com/GPTomics/bioSkills/tree/main/spatial-transcriptomics)可查空间域、图像、多组学与邻域分析。用已知组织区和独立视野核对，检查尺度变化是否改变结论。
- [分层置换与其他空间算法](https://github.com/ning2978/codex-omics-skills/tree/main/skills/spatial/shared)含固定锚点等不同检验。上述本地工具做对称的双类型检验。其他方法保留为待试选项，只在实际验证后[补入对应实作](knowledge.md#组学实作与知识库)。
