# 科研数据库

[检索论文](#查文献与版本) · [核实发表](#核对预印本版本) · [撤稿与更正](#撤稿与更正核查) · [基因与同源](databases.md#查基因与证据) · [表达、调控与通路](databases.md#表达与调控通路) · [离线富集](databases.md#候选列表与本地富集)

只外查公开或获准检索的标识与关键词。病例、样本、矩阵、内部排名和未公开的设计留在本机。按来源区分查询失败 `errors`、不适用 `skipped` 和查无结果。给出可追溯的 ID 或原文链接。

“这个基因靠不靠谱”先从课题确定要核身份、组织表达、调控还是功能。按[证据类型选库](databases.md#表达与调控通路)，用已核实的物种与标准名回查原文。多个数据库复用同一实验只算一个出处。问模型能否独立验证时再查[数据是否参与开发](research.md#独立验证与结论边界)。

本机 MCP 用 `search_papers` 找论文，`preprint_history` 查版本，`gene_evidence` 查公开基因。批量、本地富集或匹配馆藏用 [science.py](../scripts/science.py)。`--zotero` 只读本机默认库，`errors.zotero` 表示查重失败。换库另用 [Zotero 查重](reading.md#zotero)。本模块不写库。

“做个富集”按手头数据选。筛选名单和可入选背景走[本地 ORA](databases.md#候选列表与本地富集)，[多组比较与通路去冗余](databases.md#多名单与通路去冗余)要求共同可入选背景。完整的有方向排序或逐样本打分查[备选 GSEA、GSVA](omics-catalog.md#丰度与表达)，逐细胞打分走[集合活性](signals.md#基因集活性)。

[名单交集](databases.md#取名单与交集)、[PPI 与 MCODE](databases.md#蛋白网络与-mcode)、[多证据排序](databases.md#多证据排序)按问题组合。已有分析表直接[重画](figures.md#通路与网络绘图)。

## 查文献与版本

题名叫法不一时把用户所说的对象、过程和终点换成论文常用词与同义词，拆成可复查的检索式。用已知相关论文检查漏检，命中过宽先核对象和研究设计。每源分别限量，不限开放获取。要确认馆藏时加 `--zotero`。

```powershell
$since = (Get-Date).AddDays(-7).ToString('yyyy-MM-dd')
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/science.py" papers 'hematopoietic aging' --since $since --limit 3
```

`--sources pubmed,europepmc,openalex,arxiv,biorxiv` 可取所需来源。bioRxiv 主题经 Europe PMC 索引，两者有重叠且可能延迟。按 DOI、PMID、arXiv ID 合并。bioRxiv 和 medRxiv 的不同版号按基础 DOI 查重，`version_dois` 保留检索到的带版号标识。引用前查对应版本和正式发表日期。期刊 DOI 另行核实。核对各源错误和 `version_errors`。`zotero_candidates` 中的 `title_v1` 等仅表示旧题名命中，须核作者与内容。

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
