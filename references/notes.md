# 知识库与学习

## 心情记录

先交流，再按用户意愿简记。保留本人自评，分开事实与推断，记不清的留空。

## 整理 Obsidian

“整理一下”“看着重复”先分清是重复入口、视图筛选重叠，还是笔记内容重复。前两种只调导航或筛选。合并正文前对照独有段落和反链。沿用当前库的命名与日期约定，保留稳定路径、有用属性和正文。相同标签只帮助发现候选，建立关联要说明共享的证据、方法或冲突。日记改期保留目标日内容。迁移位置同步核对首页、详情与读写脚本，保存后重读落点。

若当前库已加载 [Obsidian 专项工具](https://github.com/obsidianmd/obsidian-skills/tree/43d0e1faa2c671b07264cfd5e2406d6f5745eba5/plugins/obsidian/skills)，按需用 `obsidian-markdown`、`obsidian-bases`、`json-canvas` 或 `obsidian-cli`。缺少扩展时按下方原生格式工作。

### 移动笔记与核对视图

先抽一篇有反链的笔记试改。[内部链接](https://obsidian.md/help/links)中 `[[方法/QC#配对|质控]]` 的路径、标题和显示文字各有用途，移动只改路径。保留块 ID、嵌入和原显示文字，重名用库内完整路径。[属性类型](https://obsidian.md/help/properties)由同名属性共享，避免把日期改成混合说明、把列表拼成字符串。[Canvas 文件节点](https://jsoncanvas.org/spec/1.0/)分别保存 `file` 和 `subpath`，保留节点 ID 和连线。

如 [Obsidian CLI](https://obsidian.md/help/cli) 已启用且客户端正在运行，可替换下例库名和路径，移动前后分别查。比较原来的引用者、目标标题和视图里的实际笔记。已有坏链与本次新增分开看。

```powershell
obsidian vault="示例" backlinks path="方法/QC.md" format=json
obsidian vault="示例" base:query path="导航/方法.base" view="常用" format=paths
```

反链正常但笔记从视图消失，查 [Bases](https://obsidian.md/help/bases/syntax) 的 `file.inFolder()`、属性值和视图过滤条件。整库与当前视图的筛选同时生效。离线先在获准检查的库目录查画布和含路径的笔记、视图，再对照实际读写脚本。下例为 Windows PowerShell，最后一行用 ripgrep 找路径字面量。替换示例路径和文件夹。

```powershell
$old = '方法/QC.md'
Get-ChildItem -LiteralPath . -File -Recurse -Filter *.canvas | ForEach-Object {
    $canvas = $_.FullName
    $nodes = (Get-Content -LiteralPath $canvas -Encoding utf8 -Raw | ConvertFrom-Json).nodes
    $nodes | Where-Object { $_.type -eq 'file' -and $_.file -eq $old } |
        Select-Object @{N='canvas';E={$canvas}}, id, file, subpath
}
rg -n -F -g '*.base' -g '*.md' -e '方法/QC' -e 'file.inFolder("方法")' .
```

同名文件按完整路径区分。此处能定位直接路径和对应标题，短链接、别名及公式运算结果仍需回到库中核对。未实际查看视图就只说明静态检查结果。

## 组学实作与知识库

实际分析按[单细胞](single-cell.md)、[空间组学](spatial.md)或[其他组学](omics-analysis.md)选工具。技能维护可复用脚本、调用入口和判断条件，项目保留本次配置、输入版本、图表与结论。学习从库中“资源库 MOC → 常规处理 SOP”或“组学全流程导航 → 按问题复算”定位原理和练习。只读对应问题链接的技术小节，切勿把整卷带入任务。

用户要求完善知识库时，在原技术章节用一个可复算的公开或模拟例子讲清输入、选择依据、结果核对和换数据后会变的判断。沿用已有标题和双链，核对跳转和数字。资源库只补入口，项目结果留在课题记录。日常分析、问答和复盘不自行改库。

获准整合新方法时，暂时用不到的也登记到[组学方法目录](omics-catalog.md)，按来源和路径去重，写明用途、输入与原始入口。区分示例跑通、公开数据复现和本项目验证。升级工作流按[改进做法](improvement.md#修改)保留证据。

## 接续教学

“上次学到哪”从实际做过的题接续，读过不代表掌握。普通提问直接解释。请求教学或练习时，用已有记录和实际作答确定起点。找原课看[课程与教材](../README.md#课程与教材)，找本机例题从「资源库 MOC → 从公开课到研究练习」进入。新知识先示范一个判断，续课先换个条件让用户试做。根据答案指出哪步成立、哪步需要调整，再选下一题。例如讲过技术重复后，给出两名供者各测三次的情境，请用户判断独立单位。用能否独立迁移判断掌握程度。

按[间隔练习与主动提取](https://ies.ed.gov/ncee/wwc/PracticeGuide/1)续课时先不提示上次答案。上例下一次可改成“两名供者各有治疗前后两个样本、每个样本测三次”，请用户画出配对关系并说明独立单位。能认出两对、说清技术重复如何归并，再换成缺失一个时间点的情况。答错只回到混淆的那一步。
