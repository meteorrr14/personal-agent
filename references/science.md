# 科研数据库

[检索论文](#查文献与版本) · [核实发表](#核对预印本版本) · [撤稿与更正](#撤稿与更正核查) · [基因与同源](#查基因与证据) · [表达、调控与通路](#表达与调控通路) · [离线富集](#候选列表与本地富集)

只外查公开或获准检索的标识与关键词。病例、样本、矩阵、内部排名和未公开的设计留在本机。按来源区分查询失败 `errors`、不适用 `skipped` 和查无结果。给出可追溯的 ID 或原文链接。

可用本机 MCP 的 `search_papers`、`preprint_history`、`gene_evidence`。批量、本地富集或匹配馆藏用 [science.py](../scripts/science.py)。`--zotero` 只读本机默认库，`errors.zotero` 表示查重失败。换库另用 [Zotero 查重](reading.md#zotero)。本模块不写库。

## 查文献与版本

按公开关键词和日期检索。每源分别限量，不限开放获取。要确认馆藏时加 `--zotero`。

```powershell
$since = (Get-Date).AddDays(-7).ToString('yyyy-MM-dd')
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" papers 'hematopoietic aging' --since $since --limit 3
```

`--sources pubmed,europepmc,openalex,arxiv,biorxiv` 可取所需来源。bioRxiv 主题经 Europe PMC 索引，两者有重叠且可能延迟。按 DOI、PMID、arXiv ID 合并，查原文核实首发与正式发表日期。核对各源错误和 `version_errors`。`zotero_candidates` 中的 `title_v1` 等仅表示旧题名命中，须核作者与内容。

**时效与复现**　输出保留查询日期、起始日期、每源上限、各库命中数和同一条目的 `source_dates`。日期冲突时查出版方首发记录。[PubMed 的发表日期与建档日期](https://pubmed.ncbi.nlm.nih.gov/help/)涵义不同，补查延迟收录时可在 PubMed 单独用 `[crdt]` 查建档，再核首发。某源刚好达到上限时可能有遗漏，完整检索要拆分时间窗或到原库翻页。综述按 [PRISMA-S](https://www.prisma-statement.org/prisma-search)保留来源、实际检索式、日期、筛选、导出和去重过程。日常荐文只取适用部分。

## 核对预印本版本

用预印本 DOI 查 bioRxiv 历次题名与正式发表线索，medRxiv 加 `--server medrxiv`。周检加 `--zotero` 在本机同时匹配旧题名和正式记录。arXiv 直接看期刊引用与正式 DOI。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" preprint '10.1101/2024.01.25.577152'
```

脚本交叉看 [bioRxiv 的版本和出版接口](https://api.biorxiv.org/)及 [Crossref 的预印本关联](https://www.crossref.org/blog/discovering-relationships-between-preprints-and-journal-articles/)。只沿 `is-preprint-of` 取正式 DOI 候选。实查 `10.1101/380089`，三个来源均指向 `10.1016/j.neuroimage.2019.01.011`。同一条出版线索可能被多库同步。再用各版公开题名和作者交叉查出版社、PubMed 或正式论文集，平台无关联也查。凭明确的版本链接或一致的作者、研究内容与数据核实同一工作。仅同名、录用消息、会议摘要或预印本新版不足以认定转正。返回正式出处或未确认的原因，查重失败单独注明。仅查询时到此为止。

## 撤稿与更正核查

先锁定引用版本。用一个公开 PMID 或 DOI [查出版后变化](../scripts/science_status.py)，预印本与期刊版分开核对。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" status 19717156
```

按 [PubMed 关联规则](https://www.nlm.nih.gov/bsd/policy/errata.html)与 [Crossref 方向](https://www.crossref.org/documentation/retrieve-metadata/retraction-watch/)看各自的 `records`。`updated_by` 列出针对当前论文的通知，`updates` 指当前记录更新了哪些旧文。PubMed 的 `flags` 还会区分撤稿原文与撤稿通知。Crossref 的 `same_doi` 表示原标识下有更新，不能当成另一篇通知。

- `review_links` 先核题名和方向，读出版方通知。已撤论文不支撑原论断。有关注声明时说明未决风险并另找依据。更正时查受影响的图表、数值及修订后的结论，再判断引用句能否保留。
- `no_indexed_notice` 只表示两库本次均查到题录且未见相关标记。`unverified` 表示未见标记且覆盖不足。任何结果均检查 `unavailable`（无匹配或缺 DOI）和 `errors`（查询失败、匹配有歧义等），关键论断还要核对期刊原页。

**公开实例**　[原文 19717156](https://pubmed.ncbi.nlm.nih.gov/19717156/) 的 `RetractionIn` 指向[通知 27326436](https://pubmed.ncbi.nlm.nih.gov/27326436/)，反查通知为 `RetractionOf`。实测 Crossref 的出版商记录标为 `erratum`，Retraction Watch 另有同 DOI 撤稿标记。两者都保留，不能据单条标签把撤稿降为勘误。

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
