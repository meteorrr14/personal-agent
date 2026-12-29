# 基因、通路和本地富集

只查询公开或获准检索的标识和关键词，私人数据留在本机。分清无匹配、不适用和查询失败。单次联查可用 `gene_evidence`，本地富集用 [science.py](../scripts/science.py)。

## 查基因与证据

按项目确定人或鼠，输入标准符号或 Ensembl 基因 ID。核对物种、Ensembl 身份、组装版本与已审阅的 UniProt 条目。别名有歧义先核标准名。蛋白未唯一匹配时说明 `gene.issues`，继续可做的基因级查询。转录本、蛋白异构体和样本表达需另证。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" gene GATA1 --species human --sources ids,orthologs,string,afdb
```

`ids` 查身份，`orthologs` 保留一对多及多对多同源。`string` 区分功能关联、实验支持与文本挖掘，`afdb` 返回预测模型目录。按物种列 ID 和来源，不把首条当唯一同源。

输入带版本的基因 ID 时保留 `requested_id`，`ensembl_version` 来自[当前查询](https://rest.ensembl.org/documentation/info/lookup)。收到 `version_note` 时回到建矩阵时的 GTF 或对应的[注释版本](https://www.ensembl.org/info/genome/stable_ids/index.html)。实查 `ENSG00000102145.1` 返回 GATA1、GRCh38 和版本 17，不能据此把旧版边界当成已复现。

批量时将符号换为 `--file public_genes.txt`。文件无表头，每行一个可公开查询的符号或 ID。按输入顺序去重，逐条联网，返回 JSON 行。大列表先在本机按物种和分支整理，再选必要候选补查。

## 表达与调控通路

用基因符号或 Ensembl ID 指明物种，先核返回的[基因身份](#查基因与证据)。按问题组合 `--sources`，默认查同源、Reactome 和 QuickGO。`--limit` 调整返回条数。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" gene GATA1 --species human --sources reactome,quickgo,papers --context megakaryocyte
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" gene Gata1 --species mouse --sources jaspar,unibind,encode
```

| 问题 | 来源 | 可以说明什么 |
| --- | --- | --- |
| 组织表达 | `hpa,gtex` | 仅人类。HPA 分开读 RNA 与蛋白。GTEx v10 给组织中位 TPM，不能外推至单细胞 |
| 转录调控 | `jaspar,unibind,encode` | 依次查基序档案、结合数据集、已发布的 TF ChIP-seq 实验目录。位点、靶基因和方向另核 |
| 通路与功能 | `reactome,quickgo` | 标明推断通路，保留 GO 限定词、证据代码和文献。单基因通路归属不作富集 |
| 人类疾病 | `opentargets` | 聚合关联分值不代表因果效应或个人风险 |

**证据边界**　QuickGO 先读[限定词](https://geneontology.org/docs/go-annotations/)和[证据代码](https://geneontology.org/docs/guide-go-evidence-codes/)。带 NOT 的注释不得当阳性，IEA 与实验注释分列。同一篇文章贡献的多个 GO 项目只算一个文献来源。[STRING](https://string-db.org/help/faq/) 的不同证据通道可能复用同一资料，不能把综合分当直接物理结合。核对条件和对象后再决定是否进入[独立验证](research.md#独立验证与结论边界)。

`papers` 在 PubMed 与 Europe PMC 查符号、物种和可选的 `--context`。联查馆藏时加 `--zotero`，批量仅扫描一次。按基因保留 `evidence.papers.papers` 中各文献的来源和 `zotero_candidates`。复核文献源错误和查重状态，逐篇核实研究对象，区分[独立证据与开发先验](research.md#独立验证与结论边界)。

## 候选列表与本地富集

[从差异表取名单与交集](#取名单与交集) · [多名单去冗余](#多名单与通路去冗余) · [PPI 与 MCODE](#蛋白网络与-mcode) · [候选排序](#多证据排序) · [从表作图](figures.md#通路与网络绘图)

每个对比用实际可入选的基因作背景，按阈值和方向取候选。保留原表效应、校正值和 ID 映射。标记检出率、汇总计数和邻域概率不能当差异名单。背景不明只做注释，不以命中集或全基因组代替。跨组比较先看[背景是否可比](#多名单与通路去冗余)。

离线运行。候选与背景无表头，每行一个符号或 ID。[GMT](https://docs.gsea-msigdb.org/GSEA/Data_Formats/) 每行用制表符分隔集合名、描述与成员。候选、背景和集合内的重复基因只计一次。集合名须唯一，遇到重名先核对版本和来源。三份输入须同物种、同标识体系，大小写精确匹配。物种参数不转换 ID。

对与背景有交集的每个集合做单侧超几何检验，将零命中集合也纳入同一 GMT 内的 [BH 校正](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)，再按 `limit` 展示有命中的集合。核对背景、命中数、注释覆盖与 `p_bh`，按 ID 回查原表中的驱动成员。跨分支或物种合并报告时另定检验范围。富集只表明过度代表，不能证明通路激活。

### 取名单与交集

在[组学环境](environment.md#从课题目录运行)对每份[全量差异表](differential.md#计数交接与评估)单独取名单。已有名单可直接求交集，截断表无法还原背景。

```powershell
$sc = "$skill/scripts/science.py"
& $py -X utf8 $sc candidates deCD8/results.csv --gene gene_id --min-abs 1 --out CD8
& $py -X utf8 $sc candidates deNK/results.csv --gene gene_id --min-abs 1 --out NK
& $py -X utf8 $sc overlap --hits CD8/up.txt NK/up.txt --out lists
```

`--gene` 用实际 ID 列。默认读 `log2FoldChange` 和 `padj`。蛋白先解决蛋白组与基因的映射，再用 `--effect log_fc --adjusted adj_p_value`。多对一先落实基因级统计口径，不按最小 P 挑一行。

`features.tsv` 留全表。效应与校正值均有效才进 `eligible.txt`。按课题设 `--max-bh` 和 `--min-abs`，分方向写 `up.txt`、`down.txt`。空名单仅在 `selection.json` 记 0。名单与背景留在同一目录。上述组名为 `CD8_up`、`NK_up`，也可写 `--hits CD8=CD8/up.txt NK=NK/up.txt`。

[名单交集](../scripts/science_lists.py)保留逐基因 `membership.tsv`、精确组合 `patterns.tsv`、两两命中与 Jaccard `pairs.tsv`、并集 `union.txt`。同一基因可同时计入多对，不能加总各对的交集。只知道名单时做描述，推断重叠是否超出随机期望还需背景和抽样设计。

### Python 本地富集

**富集背景**　核对[筛选](../scripts/science_lists.py)产生的 `eligible.txt` 和[实际比较](../scripts/science.py)采用的背景。候选都在背景内只说明没有越界。假设可入选 1,000 个基因中有 50 个集合成员，100 个候选随机期望命中 5 个。把另外 1,000 个无入选机会且不属该集合的基因放进背景，期望就降至 2.5。先查分母再解读倍数。

按 [GO 参考集说明](https://geneontology.org/docs/go-enrichment-analysis/)确定入选范围。单名单快速 ORA 用标准库，外部名单需给 `--background`。`--json` 保存全部检验，含零命中。终端按 `--limit` 预览有命中的条目，不指定 `--json` 时重定向标准输出也保留全量。用[完整 JSON 重画](figures.md#重画诊断图)，只需即时看图可把 `--json ora.json` 换为 `--plot ora.svg`。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" enrich --hits top.txt --background eligible.txt --gmt reference.gmt --species human --json ora.json --limit 5
```

**评估**　按集合名核对 `terms`。图中竖线表示候选数 × 集合在背景中的成员数 ÷ 背景数，条形表示实际命中。超过期望不代表显著。低覆盖先回查 ID 和注释版本。有全量排序且关心整体偏移时可改查 [GSEA 指南](https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/)，不能把截断的候选表当作完整排序。

**示例实测**　模拟输入去重后有 5 个背景基因，4 个在 GMT 内。3 个受检集合中有 1 个零命中，另 1 个完全在背景外的集合不计入。2 个命中集合的原始 P 值为 0.10、0.30，BH 校正后为 0.30、0.45。换成唯一未覆盖的候选时，仍检验 3 项，预览为空。

### 多名单与通路去冗余

“像 Metascape 一样合并重复通路”或“几组富集放在一起看”，用[本地比较](../scripts/science_themes.py)。同物种、同标识体系、同筛选口径，上下调分开。代谢物走[化合物映射](metabolomics.md#解释与后续分析)。

多名单比较或单名单归并用[组学环境](environment.md#从课题目录运行)和 `--out`。程序逐组比对筛选目录中的 `eligible.txt`，显式背景也须一致。即使候选都在背景内，背景成员不同也应分开分析，或回原表按共同范围重选。外部名单先核实各自背景再传 `--background`。`--limit` 只限制预览。

```powershell
& $py -X utf8 "$skill/scripts/science.py" enrich --hits CD8/up.txt NK/up.txt --gmt ReactomePathways.gmt --species human --out comparison --limit 12
```

先看 `summary.json` 的各组注释覆盖和 `terms.tsv` 的完整检验。每组独立用同一 GMT 做 ORA 和 BH，含零命中。默认保留至少一组同时满足 `--max-bh 0.05` 和 `--min-hits 3` 的条目。没有达标项时保留全部检验，不画热图。若结论横跨多组，另行定义联合校正范围。

**归并依据**　在所有候选基因的并集上比较两条通路的成员向量，用 1 − Cohen κ 作距离，按[平均连接](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html)聚类，默认在 `--kappa 0.3` 切树。两条都覆盖全部候选时合并相同向量，κ 无定义，不记边。每簇选达标记录中原始 P 最小的条目作代表，同值按名称。代表仅用于展示，不计算簇 P 值。

**读结果**　`themes.tsv` 保留主题内每个条目和各组自己的 BH 值。`gmt_description` 保留 GMT 第二列，如 Reactome 编号。`n_passing` 和 `passing_lists` 记录该条目达标的名单数和组名，`n_shared` 和 `shared_genes` 取这些名单的共同命中，只有一组时留空。沿 `terms.tsv` 的 `genes` 回查各组的效应、方向与证据。共富集可以由不同基因驱动，一组达标另一组未达标也不能证明组间差异。

`gene_themes.tsv` 逐基因汇总实际命中的不同主题，仅计该名单中达标且确实命中的条目。无注释留空。`edges.tsv` 可按 source、target、kappa 导入 Cytoscape，边表示成员相似，可跨簇。蛋白互作另用 [PPI](#蛋白网络与-mcode)。

**复算示例**　解压 [Reactome 第 94 版 GMT](https://download.reactome.org/94/ReactomePathways.gmt.zip)，用 [Scanpy PBMC3k](https://scanpy.readthedocs.io/en/stable/generated/scanpy.datasets.pbmc3k_processed.html) 自带的 8 类细胞排名各取前 50。原对象用数字键按 louvain 类别顺序保存排名，来自 raw 的 13,714 个基因。演示注释，不能据此推断供者间差异。

```python
from pathlib import Path
import scanpy as sc
from scripts.science_lists import overlap
from scripts.science_themes import compare

a = sc.datasets.pbmc3k_processed()
ranks = a.uns["rank_genes_groups"]["names"]
groups = {label: set(ranks[str(i)][:50]) for i, label in enumerate(a.obs.louvain.cat.categories)}
overlap(groups, Path("pbmc_lists"))
report = compare(groups, set(a.raw.var_names), Path("ReactomePathways.gmt"), "human", Path("pbmc_themes"))
```

在新目录复算后，用 `pbmc_lists/union.txt` 建网，从 `pbmc_lists/membership.tsv` 画弦图，从 `pbmc_themes/themes.tsv` 画热图。各组检验 2,589 项，131 条达标通路归成 21 个主题。以 Peptide chain elongation 为例，CD4 T 细胞命中 35 个基因，树突细胞命中 4 个，交集为 0。可对比 Endosomal/Vacuolar pathway，CD8 T 与 NK 共同命中 4 个基因。

**方法来源**　参考 [Zhou 等，2019](https://www.nature.com/articles/s41467-019-09234-6) 与 [MSBio 公开代码](https://github.com/data2code/msbio/blob/604af374b8685d1bdd8150bd6e0da2a606711fce/go.py#L836-L936)，本地独立实现。发表使用这些方法的结果时引用原论文。这里使用自备 GMT、分名单校正与本地阈值，未复现网站数据库和合并名单重算。需跑原版时按[许可](https://github.com/data2code/msbio/blob/604af374b8685d1bdd8150bd6e0da2a606711fce/LICENSE)申请[官方容器及数据](https://metascape.org/msbio/)。

### 蛋白网络与 MCODE

输入一份符号名单、[并集](#取名单与交集)或已筛选的无向互作边表。单基因 STRING 查询可含功能关联，建物理网络用同物种同版本的 [STRING 下载表](https://version-12-0.string-db.org/cgi/download?species_text=Homo+sapiens)。下例用人类 v12.0 的 [protein.info](https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz) 和 [protein.physical.links](https://stringdb-downloads.org/download/protein.physical.links.v12.0/9606.protein.physical.links.v12.0.txt.gz)，文件保存在课题目录，基因不外传。

```powershell
$sc = "$skill/scripts/science.py"
& $py -X utf8 $sc ppi --genes lists/union.txt --taxon 9606 --info 9606.protein.info.v12.0.txt.gz --links 9606.protein.physical.links.v12.0.txt.gz --min-score 700 --out physical
& $py -X utf8 $sc mcode --edges physical/ppi.tsv --nodes physical/nodes.tsv --out modules
```

[本地建网](../scripts/science_network.py)只保留输入基因间的边，按 preferred_name 精确匹配。下载表分值为 0–1000，重复反向边取高值。先查 `nodes.tsv` 的未匹配、歧义和已匹配但无边的节点。共复合体证据不能直接推出两者结合或调控方向。

已有网络可直接从 `mcode` 开始。TSV 用 `source`、`target`，先筛置信度。可选 `--nodes` 的 `gene` 列可保留孤立节点。按 [Bader 与 Hogue](https://doi.org/10.1186/1471-2105-4-2) 的邻域加权方法用 NetworkX 独立实现。忽略自环和边权，度至少 2 的节点按闭邻域最高 k 核的 k × 密度计分。高分种子向外扩展，默认邻居分数不低于种子的 80%（`--node-cut 0.2`），深度上限 100。保留含 2 核的簇（`--min-core 2`），剪去末梢，不向外补点。模块按节点数 × 密度排序。[参数解释](https://mcode.readthedocs.io/en/latest/Tuning.html)。并列按度和 ID 处理，未对齐 MSBio 的种子优化或插件全部选项。

`modules.tsv` 留种子、大小、得分与成员，`membership.tsv` 留每个节点和模块号。`M1.txt` 等可独立回查表达或做富集。若问“该模块在入网候选中富集什么”，以实际有机会入模块的候选作背景，保留网络筛选偏倚的限定。若无稠密模块，保留空结果。模块是待验证的结构线索。

### 多证据排序

参考 [MSBio 的证据汇总](https://github.com/data2code/msbio/blob/604af374b8685d1bdd8150bd6e0da2a606711fce/ms/meta_engine.py#L566-L670)。CSV 或 TSV 每行一个唯一 `gene` 或 `gene_id`。每个来源预选一列和方向。名单数和从并集建网的度数仅作描述，不当作独立验证。可换成独立实测列。

```powershell
& $py -X utf8 "$skill/scripts/science.py" rank --source lists lists/membership.tsv n_lists high --source graph physical/nodes.tsv degree high --out priorities
& $py -X utf8 "$skill/scripts/science.py" rank --genes CD8/up.txt --source de deCD8/results.csv log2FoldChange high --source validation validation.csv score high --out cd8-rank
```

`--genes` 限定名单，省略时在所有来源共同测得、可入选的基因中排。原始差异表按效应和校正值判断资格，也可将示例中的 `deCD8/results.csv log2FoldChange` 换成 `CD8/features.tsv effect`。`eligible` 为假不排，可入选不等于显著。

[平均名次](https://pmc.ncbi.nlm.nih.gov/articles/PMC6235700/)按来源等权，`high` 高者优先，`low` 反之。并列取平均，真实零值保留。`ranking.tsv` 保留原值和分项名次，`ineligible`（不可入选）和 `missing`（缺数据）不占名次。按 `sources.tsv` 更换或去掉一类证据，看头部是否稳定。排序不证明显著性或因果，正式评估看[独立证据](research.md#独立验证与结论边界)。
