# Zotero 操作

## 查库与盘点

查重或盘点时，只在本机后台用 [zotero_lookup.py](../scripts/zotero_lookup.py) 读个人库。传入全部已知标识与完整题名，任一匹配只算候选。核对作者、题名和版本，返回条目链接、分类和本地 PDF 状态。失败不能判为未收录。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/zotero_lookup.py" --doi '10.1093/procel/pwag064' --title 'The lifelong transcriptomic landscape of human blood cells'
```

也支持 `--pmid`、`--arxiv`、`--key`。`--collections` 列有效集合，`--audit` 列未分类、相同 DOI 与疑似同题记录。仅默认库 `D:/zotero` 被锁时会切换到本机只读接口。换库用本脚本的 `--data`，不能用 `science.py --zotero` 指向其他库。

## 合并与核对

题录去重和证据去重分别判断。相同 DOI 或 PMID 但另一个标识冲突时，检索结果中的 `conflicting_ids` 保留双方，先查出版页、撤稿或更正，再决定归属。相同题名仅作线索。查库也识别带版号的预印本和单独存放的 arXiv 编号。缺 DOI 时可从 bioRxiv 或 medRxiv 的正文链接识别预印本，有明确 DOI 时以该字段为准。

同一研究可以有预印本、正式论文和补充报告。按 [Cochrane 的多报告处理](https://www.cochrane.org/authors/handbooks-and-manuals/handbook/current/chapter-05)对照作者、队列号、纳入时间、人数与终点，再按研究计数。两个版本若图号、人数或结论变化，注明所引版本和替换理由。只有明确授权合并时才用 [Zotero 的合并功能](https://www.zotero.org/support/duplicate_detection)，先选保留字段，合并后核对分类、标签、附件、笔记与批注。不同稿件版本不按普通重复条目自动处理。

新增或补分类先按[用户选定范围](reading.md#用户选定后)核对。旧条目补分类只提交键、当前版本和合并后的集合列表。

## 补全文

按条目键看现有附件，已有可读正文就复用。按题名、作者、版本与 DOI 或会议出处，从出版方或有权访问的存档获取全文。对照出版页核对文件首页、版本、页数和正文，排除登录页、摘要和补充材料。补出版版时也排除作者接受稿和预印本。

回读父条目后[添加附件](#写入与回读)，打开库内文件确认完整可读。失败保留题录与原件，说明缺口。补全文不自动删除旧件，周检替换按[预印本周检](#扫描与更新)处理。

批量补全文时按条目键区分已在库、找到可读正文、仅有其他版本、需访问权限、无全文线索和获取失败。能接续时只重试缺口，查库失败不新增。需要机构授权时停在可访问的出处，不能把登录响应保存成 PDF。

## 写入与回读

Zotero 10 及以上版本支持本地写入。只在已授权的范围内用 [Zotero 本地接口](https://www.zotero.org/support/dev/web_api/v3/local_api)，不直接改数据库。保留原分类、标签、笔记、批注和附件。合并、删除或替换须有对应授权。

从 `http://127.0.0.1:23119/api/users/0/` 读集合、条目和当前版本。确需更改才用响应的 `Zotero-Server-ID` 向 `/api/local/authorize` 申请写入。单次授权只留内存，不代开长期权限。可批量提交到 `items`，逐条核对结果并回读条目、集合和附件。受限或版本变化时保留原件，说明缺口，只重试未完成项。

**遇到冲突**　[本地对象版本](https://www.zotero.org/support/dev/web_api/v3/local_api)仅对当前数据库有效。写入和授权请求都要带 `Zotero-Server-ID`。遇到 412 时先核对实例，实例改变就丢弃缓存键和版本，重新读目标库。同一实例再按[写入响应](https://www.zotero.org/support/dev/web_api/v3/write_requests)检查版本冲突、已提交的请求与逐项失败。保留刚增加的分类和标签，只补仍缺的项目。超时也先查重再重试。

## 扫描与更新

周六重新扫描个人库，用 PyMuPDF 查 PDF 首页，结合题录和附件标题找候选。只查发表时不运行写入步骤。

```powershell
py -3.12 -X utf8 "$HOME/.agents/skills/personal-agent/scripts/zotero_lookup.py" --preprints
```

- **核实发表。** 对 `check_publication`（含类型误标）用公开标识、题名和作者[核实是否为同一研究](science.md#核对预印本版本)。未确认不改。
- **先更新题录。** 用正式 DOI、PMID 和题名[查重](reading.md#zotero)，失败暂停。已有正式条目就复用，不自动合并。否则用原键与当前版本[更新](#写入与回读)类型、题名、作者、期刊或会议、日期、卷期页码或文章号、标识和链接，清理失效预印本引用字段，保留自填内容及关联。无需等正式全文。
- **再核对附件。** 对本次转正和 `check_pdf`、`missing_pdf` 中确由预印本转正的记录，检查父条目下所有 PDF。`unreadable` 是附件键，先核原件，暂不可读不算缺失。按[补全文](#补全文)复用或补齐出版版。未取得或验证失败时保留旧件，加“待补全文”标签，下周继续。
- **有正式全文才替换。** 在库内打开并确认正式 PDF 完整后，移除“待补全文”标签。[Zotero 阅读器批注可能只在库内](https://www.zotero.org/support/kb/annotations_in_database)。检查对应旧预印本附件的子项、内嵌批注和笔记引用，有依赖或无法确认就留两版。否则只将该旧 PDF 移入 Zotero 回收站，不覆盖文件、不清空回收站。写入失败保留原件。

有更新或阻塞才报篇名、正式来源、题录和附件进度。未查完说明范围。无变化时安静结束，不另写报告或并入 Notebook。
