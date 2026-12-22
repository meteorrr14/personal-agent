# 科研数据库

先确认问题、物种和需要的证据。只查询公开或获准对外检索的基因标识、文献标识与关键词。内部排名、病例、样本、实验矩阵和未公开的研究设计留在本机。个人库查重只在本机进行。本模块不写 Zotero。

有 `personal_agent` MCP 时可用 `gene_evidence`、`search_papers`、`preprint_history`。联查后要在本机查重、批量查询或离线富集时用 [science.py](../scripts/science.py)。以下命令在同一 PowerShell 会话运行。

```powershell
$science = Join-Path $HOME '.agents/skills/personal-agent/scripts/science.py'
py -3.12 -X utf8 $science gene GATA1 --species human --sources orthologs,reactome,quickgo,papers --context megakaryocyte --zotero
py -3.12 -X utf8 $science gene Gata1 --species mouse --sources jaspar,unibind,encode
```

## 查基因与证据

输入标准符号或 Ensembl 基因 ID，物种从项目或用户要求确定。先查 Ensembl 身份和组装版本，按物种及基因 ID 匹配已审阅的 UniProt 条目。别名有歧义时回查标准名。一个基因未唯一匹配蛋白时继续做可完成的基因级查询，说明 `gene.issues`。转录本、蛋白异构体和实际样本表达需另证。

| 问题 | `--sources` | 结论边界 |
| --- | --- | --- |
| 身份与跨物种 | `ids`、`orthologs` | 保留一对多及多对多关系，不把首条当唯一同源 |
| 表达 | `hpa,gtex` | 人类 HPA 分开读 RNA 与蛋白。GTEx v10 给组织中位 TPM，不能外推到单细胞 |
| 转录调控 | `jaspar,unibind,encode` | 依次查基序档案、结合数据集、已发布的 TF ChIP-seq 实验目录。具体位点、靶基因和功能方向另核 |
| 通路与功能 | `reactome,quickgo` | 标注推断通路，保留 GO 限定词、证据代码、文献。单基因通路归属不作富集 |
| 蛋白关联与结构 | `string,afdb` | 区分功能关联、实验支持与文本挖掘。AlphaFold DB 返回预测模型目录 |
| 人类疾病关联 | `opentargets` | 聚合关联分值不能解释成因果效应或个人风险 |
| 同步检索论文 | `papers` | 在 PubMed 与 Europe PMC 查符号、物种与可选的 `--context`，逐篇核实研究对象 |

默认查同源、Reactome 和 QuickGO。结果只摘录部分记录，`--limit` 可调整。分清 `errors`、`skipped` 和正常查询的空结果。回答时给出结论、物种和可追溯的 ID 或来源。汇总多库记录时按[实验比较](research.md#比较实验)区分独立依据和开发先验。

联查了 `papers` 又要确认是否已收藏时，在单基因或 `--file` 命令加 `--zotero`。复用 `evidence.papers.papers` 里的结果，按基因保留各自的 `zotero_candidates` 和来源。批量查重先暂存本批结果，再读一次本机个人库。注意文献源的局部错误与顶层 `errors.zotero`。查重不写入，收藏和精读按[用户选定后](reading.md#用户选定后)处理。

## 候选列表与本地富集

从已有差异结果进入时，按物种、细胞类型和单个对比取出实际可入选的基因作背景。按课题既定阈值和方向取候选，在原表保留效应、校正值和 ID 映射。回查驱动富集的成员时用同一 ID 连回原表。标记检出率、pseudobulk 计数和邻域概率都不能直接当差异基因名单。

大列表先在本机按物种和分支整理。仅对可公开检索的符号或 ID 使用 `gene --file`，逐条联网，按输入顺序去重，每行返回一条 JSON。先对齐 ID，再对需要解释的候选补查证据。

```powershell
py -3.12 -X utf8 $science gene --file public_genes.txt --species human --sources ids,orthologs
py -3.12 -X utf8 $science enrich --hits top.txt --background eligible.txt --gmt reference.gmt --species human
```

`enrich` 完全离线。候选与背景各一列、无表头、每行一个符号或 ID。GMT 每行依次为集合名、描述、成员，以制表符分隔。三份输入必须同物种、同标识体系，按原大小写精确匹配。物种参数是声明，不自动转换。不能用命中集自己或默认全基因组代替背景。若背景不明，先做注释，不报富集显著性。

每个与背景有交集的基因集做单侧超几何检验，零命中也参与同一 GMT 内的 BH 校正，再按 `--limit` 展示有命中的集合。核对背景、命中数、注释覆盖及 `p_bh`。报告分支或跨物种合并分析时另定检验范围。富集只表示过度代表，不能证明通路激活。

## 查文献与版本

```powershell
$since = (Get-Date).AddDays(-7).ToString('yyyy-MM-dd')
py -3.12 -X utf8 $science papers 'hematopoietic aging' --since $since --limit 3 --zotero
py -3.12 -X utf8 $science preprint '10.1101/2024.01.25.577152' --zotero
```

`papers` 可按需用 `--sources pubmed,europepmc,openalex,arxiv,biorxiv` 选择来源。每源分别限量，不强制开放获取。bioRxiv 主题检索借助 Europe PMC 的预印本索引，存在收录延迟，两者有重叠。DOI、PMID、arXiv ID 用于合并同一题录。跨源日期口径不同，首发与正式版必须查原文。

`preprint` 直接查 bioRxiv 历次题名和发表关联，medRxiv 加 `--server medrxiv`。平台未返回正式 DOI 仍须查期刊或会议。查重时 `--zotero` 会本地匹配标识、题名和可获取的历史版本，`title_v1` 等仅表示旧题名相同。命中后核对作者和研究内容，不能自动合并或删附件。查重失败时标明缺口。收藏、精读和周检写入沿用[文献规则](reading.md#zotero)。
