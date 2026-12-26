# 住宅与建模

新建场景默认用 [Blender](modeling.md#blender-原生场景)。保留已有项目的源格式与查看器，按任务选[住宅概念](#从需求设计住宅)、[户型还原](#从户型图还原)、[Pascal](#编辑-pascal-场景)、[Sculta](modeling.md#家具与网页漫游)、[网页漫游](modeling.md#网页漫游)、[动线](#住户动线模拟)或[风水](#风水与偏好)。

接续时按[项目来源](knowledge.md#接续与记忆)或工作区约定定位根目录。按需读项目内 `.agents/skills/<名称>/SKILL.md`，据此定位脚本和素材。项目技能不必在全局列表中。缺少程序、技能或连接时说明影响范围。

先对照原图与认可版本，沿用单位、参照边、朝向和已定墙体、开口、设备。区分实测、图示与估算。局部调整从可编辑源改起，保留其余位置与视角。结构和施工可行性须由相应专业人员复核。

## 从需求设计住宅

从地块、房间需求和生活动线出发，用 `architectural-concept-design`。先明确必须保留的条件、可调整项和会改变布局的缺口，用同一份设计数据表达空间、门窗与楼梯。检查通行、门扇冲突、采光、面积和退界，按要求从该版本生成平面、立面、剖面或三维方案。

先在[概念设计工具](https://github.com/Mhrnqaruni/ai-agent-skill-architectural-concept-design/tree/main/skills/architectural-concept-design)目录用 `python scripts/concept.py check <项目>/design.json --json` 核对当前方案。工具按输入的边界和规则判断，地块未知时不能从示例继承限制。[公开住宅](https://github.com/Mhrnqaruni/ai-agent-skill-architectural-concept-design/blob/main/examples/family-house/design.json)原例两层各 82.08 m²，未报问题。在副本中仅将两侧退界从 3 m 改为 5 m，实测两处距离均为 3.30 m，两项都报错。面积未变，仍需改布局或核实输入的退界条件。

## 从户型图还原

有户型图、CAD、DXF 或 PDF，想还原原房并摆放家具时，用 `house-plan-designer`。用已知尺寸定标，核对总长与分段、墙体、门窗开向、楼梯和不可改范围。缺尺寸时标注假设，保留 HouseSpec 源数据。按需求生成装修设计器，核对 2D 与 3D 一致性，实际试移家具并检查保留项。只要讨论或平面时不生成整套页面。

[按图源选方法](https://github.com/ZWD11/house-plan-designer/blob/main/SKILL.md)。矢量 PDF 或 DXF 先查线段、图层和单位。扫描件先校正透视，再沿横纵两个方向分别匹配尺寸线，区分净尺寸和轴线尺寸。原图加布置图时先用共有墙角配准再叠加家具。总长与分段不符，回到刻度、墙厚或所用图纸，保留待核实的段。

在该工具的 `scripts` 目录用 [Axis](https://github.com/ZWD11/house-plan-designer/blob/main/scripts/axismap.py) 试算。示例中 3 个刻度对应两段各 2 m，按全长直接换算，中间墙面会偏 40 mm。实际还需用未参与定标的一段尺寸核对。

```python
from axismap import Axis, chain
x = Axis(chain([0, 98, 200], [2000, 2000]))
print(x(49), x(98), x(200))  # mm, 1000 / 2000 / 4000
```

## 编辑 Pascal 场景

需要可继续编辑的 Pascal 工程时读 `pascal-3d`，先确认 MCP 连接、可用工具和目标项目。改门窗前按楼层和对象对照原尺寸与拟改值，核对墙高、窗台和门扇打开后的通行净宽。服务提供 `review_openings` 时可只读预览，否则读回墙和洞口自行比对。只问方案时停在对照结果。按指定范围修改后核对最终位置和尺寸，保存并读回版本与编辑器链接。连接不可用时说明缺口，不能将静态导出当成可编辑项目。

按 [Pascal 接口说明](https://github.com/pascalorg/editor/blob/main/skills/pascal-3d/SKILL.md)预览直墙上的矩形门窗，先读楼层和节点。每次只提议改宽、高或窗台高度中的一个。即使返回 `ready`，也只是预览。落地后从保存响应或项目状态取真实编辑器地址。

## 建模选择

新建用 [Blender](modeling.md#blender-原生场景) 保留源对象。已有参数件沿用 [Sculta](modeling.md#家具与网页漫游)。导出后按[世界尺寸](modeling.md#核对源件和导出尺寸)和[最终页面](modeling.md#网页漫游)分别核对。

## 住户动线模拟

将原户型转换为 SimsHouse 布局时，核对家具是否为适配寻路网格而移动。比较方案时固定住户和随机种子，区分模拟产生的活动事件与事后按活动点重建的路线。后者只作示意，原户型的通行净宽要回到原图量取。若同一起终点只在移动家具后可达，保留两版家具坐标，分别检查导航网格和实体间隙，结论限于能走通的那个布局。

## 风水与偏好

仅在明确要求风水、堪舆、择日等传统解读时读 `fengshui-master`。按具体问题取所需朝向、测量基准和时间等资料，缺关键输入时不编造方位或盘局。按技能的计算脚本取结果，将传统解释与可实测的采光、通风、动线分开。只把用户选择的建议带回设计，不推断健康、财富等实际结果。仅关心摆放时，先把偏好写成具体可试的改动，例如“坐下能看见门”。沿用同一门扇范围、视点与家具尺寸比较方案。
