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

对同一物种、细胞类型和对比，从差异结果取实际可入选的基因作背景，按既定阈值和方向取候选。保留原表的效应、校正值和 ID 映射。标记检出率、pseudobulk 计数和邻域概率不能直接当差异基因名单。背景不明只做注释，不能用命中集自身或默认全基因组代替。

R 和 Python 均可离线运行。候选与背景无表头，每行一个符号或 ID。[GMT](https://docs.gsea-msigdb.org/GSEA/Data_Formats/) 每行用制表符分隔集合名、描述与成员。候选、背景和集合内的重复基因只计一次。集合名须唯一，遇到重名先核对版本和来源。三份输入须同物种、同标识体系，大小写精确匹配。物种参数不转换 ID。

对与背景有交集的每个集合做单侧超几何检验，将零命中集合也纳入同一 GMT 内的 [BH 校正](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/p.adjust.html)，再按 `limit` 展示有命中的集合。核对背景、命中数、注释覆盖与 `p_bh`，按 ID 回查原表中的驱动成员。跨分支或物种合并报告时另定检验范围。富集只表明过度代表，不能证明通路激活。

### R 本地富集

在技能根目录载入 [R 脚本](../scripts/science_enrichment.R)。输入与下方 Python 命令相同。命中 k 个成员时用 [phyper](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/Hypergeometric.html) 从 k−1 取严格上尾，计入观测到的 k。

```r
source("scripts/science_enrichment.R")
ora <- local_enrichment("top.txt", "eligible.txt", "reference.gmt", "human", limit = 10)
ora[c("hits", "background", "annotated_hits", "annotated_background", "tests")]
ora$terms
```

### Python 本地富集

[GO 官方参考集说明](https://geneontology.org/docs/go-enrichment-analysis/)用于判断哪些基因有资格被选中。这里用本地 GMT 自行计算，不依赖官网默认物种背景。加 `--plot ora.svg` 可将实际命中与背景期望画在同一图上，校正范围仍是全部受检集合。下例从技能根目录运行，使用新文件名。

```sh
python scripts/science.py enrich --hits top.txt --background eligible.txt --gmt reference.gmt --species human --plot ora.svg
```

**混用与评估**　按集合名对照两端的 `terms`。R 的 `ora$all_terms` 另含零命中项。Python 图中竖线表示候选数 × 集合在背景中的成员数 ÷ 背景数，条形表示实际命中。超过期望不代表显著。低覆盖先回查 ID 和注释版本。有全量排序且关心整体偏移时可改查 [GSEA 指南](https://docs.gsea-msigdb.org/GSEA/GSEA_User_Guide/)，不能把截断的候选表当作完整排序。

**双端实测**　模拟输入去重后有 5 个背景基因，其中 4 个在 GMT 内。3 个受检集合中有 1 个零命中，另 1 个完全在背景外的集合未计入。两端对 2 个命中集合的原始 P 值均为 0.10、0.30，BH 校正后为 0.30、0.45。换成唯一未覆盖的候选时，两端仍检验 3 项，展示表为空。
