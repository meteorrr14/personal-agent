# 住宅与建模

新建场景默认用 [Blender](#blender-原生场景)。保留已有项目的源格式与查看器，按任务选[住宅概念](#从需求设计住宅)、[户型还原](#从户型图还原)、[Pascal](#编辑-pascal-场景)、[Sculta](#家具与网页漫游)、[网页漫游](#网页漫游)、[动线](#住户动线模拟)或[风水](#风水与偏好)。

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

## Blender 原生场景

用项目 `blender` 技能或本机 Blender。先读原 `.blend` 和生成它的 `bpy` 脚本，确认尺寸、单位、相机和材质。脚本生成的项目优先改源脚本，先检查输出位置，避免覆盖用户原作。新建时按可独立修改的构件组织对象和集合，保留参数、修改器和材质节点。

自动处理优先用 Blender 自带 Python 后台运行，指定脚本异常时退出。保存可编辑 `.blend`，在副本上验证。看几何时核对主要尺寸、位置和遮挡，出效果图时先用固定相机低采样试渲染，按用途做材质、灯光与 Cycles 渲染。交付网页再导出 GLB，在目标页面检查比例、材质与交互。GLB 不能恢复原始节点、修改器或脚本。

版本不兼容时保留原工具。更新按[试用与升级](engineering.md#试用与升级)比较同一长期支持系列，先试现有场景与导出链路。

### 核对源件和导出尺寸

在技能根用本机 Blender 路径，按需把 `desk.glb` 改为 `scene.blend`，加 `--object leg` 单查该名称的网格实例。用单独的后台进程运行[量取脚本](../scripts/blender_dimensions.py)，不保存场景。

```powershell
& $blender --background --factory-startup --disable-autoexec --python-exit-code 1 --python scripts/blender_dimensions.py -- desk.glb
```

读 `MESH_BOUNDS`，用 `min_xyz`、`max_xyz` 判断接地、朝向和偏移。[求值后网格](https://github.com/blender/blender/blob/main/doc/python_api/examples/bpy.types.Depsgraph.1.py)包含视图中的修改器，每个[对象实例](https://github.com/blender/blender/blob/main/doc/python_api/examples/bpy.types.Depsgraph.6.py)用自己的世界变换。结果为当前帧、当前视图层的网格沿世界轴的外包尺寸，旋转件的外包宽不等于板材长度。多实例同名时合并量取，曲线、渲染时置换和精确碰撞另查。`unit` 为 `BU` 时先核实一单位对应的长度。原生示例覆盖了父对象旋转、毫米换算、阵列修改器、隐藏网格和集合实例。

## 家具与网页漫游

已有或指定 `.sculta` 参数件用 `sculta`。沿用参数，明确单位与坐标轴。按部件命名，严格检查几何、尺寸和间隙，多部件一起导出时使用 `--scene`。保留可编辑源。通过 GLB 导入 Blender 后核对尺度、方向、材质和部件边界，再做场景与渲染。

按图复现时先锁定外形尺寸、安装面和活动间隙。查看柜内结构可用剖面，立面轮廓可沿厚度方向拉伸。要沿曲面布置凸纹或饰条时查 `map_surface`。先确认运行的版本支持所用语法，参见 [Sculta 0.5.1](https://github.com/wrong-nebula/sculta/releases/tag/v0.5.1)。五金嵌入与装配干涉按实际几何判断。

### 网页漫游

装入现有 Three.js 房间前，先核对引用的资产路径、比例、朝向和位置。只替换对应部件，通行变化时同步碰撞范围。检查用户实际打开的页面、视角与交互。命令行预览的灯光与网页渲染分开判断。遇到无法严格导入的旧合并场景，保留原场景并在查看器挂载独立部件。

按 [glTF 规范](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html)核对米制长度和竖直轴。Three.js 载入后先 `root.updateWorldMatrix(true, true)`，再用 [Box3](https://threejs.org/docs/pages/Box3.html) 的 `new THREE.Box3().setFromObject(root, true)` 读世界边界。网页还给模型加了父级缩放或旋转时，再比较挂载前后。

**两部件试例**　把下面两行存为 `desk.sculta`，运行 `sculta eval --strict --unit mm --scene -o desk.glb desk.sculta`。Sculta 0.4.7、0.5.1 分别导出的 GLB 都保留两件。Blender 5.2.6 的 XYZ 约为 1.20、0.60、0.75 m，Three.js r180 的 XYZ 约为 1.20、0.75、0.60 m。支腿落地，顶面接桌板底面。按不对称的支腿位置再核对前后方向。此例只核过几何与装载，材质、交互和漫游仍需看目标页面。

```text
top = box(1200,600,30,at=(0,0,735))
leg = box(40,40,720,at=(520,220,360))
```

### 旧模型复用

问旧模型能否沿用时，沿项目引用找到实际生成程序和原文件。分开判断源文件能否继续编辑、能否重新导出、现有 GLB 能否照常展示。涉及新版本先看[项目跟踪](engineering.md#github-项目跟踪)。

## 住户动线模拟

将原户型转换为 SimsHouse 布局时，核对家具是否为适配寻路网格而移动。比较方案时固定住户和随机种子，区分模拟产生的活动事件与事后按活动点重建的路线。后者只作示意，原户型的通行净宽要回到原图量取。若同一起终点只在移动家具后可达，保留两版家具坐标，分别检查导航网格和实体间隙，结论限于能走通的那个布局。

## 风水与偏好

仅在明确要求风水、堪舆、择日等传统解读时读 `fengshui-master`。按具体问题取所需朝向、测量基准和时间等资料，缺关键输入时不编造方位或盘局。按技能的计算脚本取结果，将传统解释与可实测的采光、通风、动线分开。只把用户选择的建议带回设计，不推断健康、财富等实际结果。仅关心摆放时，先把偏好写成具体可试的改动，例如“坐下能看见门”。沿用同一门扇范围、视点与家具尺寸比较方案。
