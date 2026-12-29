# 建模与交付

“换一件”“做得更像实物”先看[家具与实物对照](#家具与实物对照)。按现有源或指定格式选择 [SketchUp（SU）](#sketchup-原生模型)、[Blender](#blender-原生场景) 或 [Sculta](#家具与网页漫游)。效果图、AI 试装和服务器漫游按[用途选渲染方式](rendering.md)。

## 家具与实物对照

先看用户素材和项目资产。没有合用的模型且已知品牌型号时，先查原厂三维文件。商品图只作参考。需要社区模型时，按中英文名称找免费可下载的文件。家具优先查 [3D Warehouse](https://3dwarehouse.sketchup.com/)，Blender 原生资产优先查 [Blendkit](https://www.blendkit.com/)（原 BlenderKit），通用物件可查 [Sketchfab](https://sketchfab.com/)。

核对许可并试导入，检查轮廓、尺寸、贴图和运行负担。找到合用的就停，不必逐站搜完。保留原网格与材质，只补缺件或改指定部分。记录来源、作者、许可和修改说明。离线分享另核文件能否再分发。

没有合用资产再建模。选一件近景常见的家具，按实物正侧视图定比例、厚度、弧度及受力连接。明确哪些是指定型号、哪些只借鉴风格。不同参考共用脚本时，对照各自能认出型号的部位再决定复用范围。

- 支架和五金沿连续路径做截面过渡，按实物收口、倒角。用侧面或剖面看紧固件、调节钮和支柱的最近表面，分清接合与活动间隙。整体外包尺寸正常也可能有小件悬空。
- 软包先做缝线分区、受压轮廓和靠垫相互接触，再加褶皱。网背用薄面和包边，近景看孔隙与透光，远景看是否闪烁。网纹贴在厚实软垫上仍会挡住背景。

用中性侧光看正背面与接头特写，再放到实际观看距离试一遍。对照参考改最明显的偏差，单件成立后再复用。只评估时给出证据和建议，保留原工程。

## SketchUp 原生模型

用户说“用 SU 做”“交可编辑 SKP”，或要改已有 SketchUp 模型时走这里。只问能否迁移就评估现有源和导出物。只改网页漫游时沿用项目入口。换家具仍先[找实物模型并试导入](#家具与实物对照)。

先分清源文件和展示文件。GLB 若按材质或空间分块合并，导入后不会还原柜门、层板或参数。回到平面尺寸和部件源，先拿一个不对称单元试转，核对方向、洞口、净空和能否单改，再扩到房间。保留原工程。网页的灯光、碰撞、交互要在原查看器另验。

云庭和树院的 SU 局部修改以 [SketchUp Modeler 的改动预览方法](https://github.com/2395115107-stack/sketchup-modeler/blob/main/SKILL.md)为主要参考。先按同一份部件源比较改前、改后，列出目标实例、必须联动的对象和保持不动的邻件。把共享定义、材质和父组纳入判断。改窗宽要联动洞口、窗框、玻璃和相邻墙垛，保留另一扇窗。发现计划外改动或顶层重建会抹掉手工调整，先缩小修改范围，核对源与现状。整屋布局见[住宅概念](design.md#从需求设计住宅)。

本机住宅项目从根目录运行。板式家具和直墙样段可用 `Tools/SketchUp/skp_parts.py`，它直接调用 SketchUp 2027 Windows 版随附的 [C API](https://extensions.sketchup.com/developers/sketchup_c_api/sketchup/index.html)，仅支持示例所用的长方体部件和已命名组。按毫米给局部原点和宽深高，X 向右、Y 向后、Z 向上，写入时转英寸。项目平面若以左上为原点、Y 向下，先统一坐标并用偏置部件复核。用新文件路径验证写入、重开和单件移动。

对本工具生成的单层、轴对齐长方体，在 `skp_parts.session()` 内用 `panel_edit.plan(before, after, allowed)` 比较两组 `Part`，再用 `panel_edit.revise(source, dest, title, before, after, allowed)` 写新文件。`allowed` 按用户指定部件和必要联动件列出组内唯一实例名，不能从全部差异倒推。仅支持移动和改尺寸。移动保留实例，尺寸变化另配定义。保存后重开，核对同组未改件的标识、尺寸、位置、饰面和标签。重名、锁定、共享父组、源尺寸过期或与同组板件穿插时先解决冲突。任意网格、跨组碰撞及门扇活动范围另验。

```powershell
$sample = Join-Path $env:TEMP ("skp-demo-" + (Get-Date -Format yyyyMMdd-HHmmss) + ".skp")
py -3.12 -B -X utf8 Tools/SketchUp/cabinet_demo.py $sample
```

验证窗墙联动时，另用 `py -3.12 -B -X utf8 Tools/SketchUp/wall_demo.py 云庭 新文件.skp`，也可选树院。读取当前平面洞口，窗框简化，在临时副本连续移窗、改宽并核对墙面缺口。输出保留原尺寸，组名分别为“云庭北墙样段”和“树院北墙样段”。

接网页时，对这类单层纯色部件组可运行下列命令。脚本用本机 Node、项目内的 Three.js、Playwright 和 Chrome，读取 SKP 的面、实例位姿和透视相机，在同目录写出 GLB 与 PNG。用两套住宅的 Three.js 加载器逐件对照 SKP 包围盒和透明度，另查盒体面向。只对总尺寸会漏掉柜内隔板错位。预览图来自 Three.js。复杂嵌套或贴图模型另走 [SketchUp 桌面导出](https://help.sketchup.com/en/sketchup/working-gltf-files)。

```powershell
py -3.12 -B -X utf8 Tools/SketchUp/export_panels.py $sample '双挂区样柜'
```

按楼层、房间和独立家具分组，重复件同型同尺寸才共用定义，标签给组或实例，裸边和面保持未标记。改位置只动实例，单改造型先分离共享定义，包括共享的父级。在桌面编辑器里用 [Ruby API](https://ruby.sketchup.com/) 时确认编辑上下文，一次操作可撤销，按面法向确定推拉方向。

用新句柄重开文件，核目标和未改邻件的标识、尺寸、位置、闭合、饰面与标签。尺寸改动对照正交视图，形态看斜视与接头近景。单改层板时同时比对另一块。只有几何数据时写明未验外观。后台文件检查与桌面视口分开说明。

## Blender 原生场景

用本机 Blender。先读原 `.blend` 和生成它的 `bpy` 脚本，确认尺寸、单位、相机和材质。脚本生成的项目优先改源脚本，先检查输出位置，避免覆盖用户原作。新建时按可独立修改的构件组织对象和集合，保留参数、修改器和材质节点。

用 Blender 自带 Python 后台运行，指定脚本异常时退出。核对主要尺寸、位置和遮挡，保存可编辑 `.blend`，在副本上验证。出效果图走 [Cycles](rendering.md#cycles-出图)，交付网页再导出 GLB。GLB 不能恢复原始节点、修改器或脚本。

版本不兼容时保留原工具。更新按[试用与升级](operations.md#试用与升级)比较同一长期支持系列，先试现有场景与导出链路。

### 独立建模示例

没有课题里的建模脚本时，可用[木桌示例](../examples/blender_desk.py)练习从尺寸到可编辑模型的完整流程。该脚本为已定尺寸的教学场景，真实家具仍需先[核实物和可用模型](#家具与实物对照)。从空场景以米为单位，桌板和横档沿长度走木纹，腿在连接处保持截面，向下收细。保留独立部件、倒角、材质节点、灯光与相机。

```powershell
$skill = "$HOME/.agents/skills/personal-agent"
$blender = 'D:\blender\Tools\Blender\blender.exe'
& $blender --background --factory-startup --disable-autoexec --threads 4 --python-exit-code 1 --python "$skill/examples/blender_desk.py" -- ./desk-output
```

把输出路径换为新目录，其他电脑改为实际 Blender 可执行文件。用[尺寸脚本](#核对源件和导出尺寸)分别读 `desk.blend` 和 `desk.glb`。在 Blender 5.2.6 后台实跑，二者各有 9 件可见网格，外包 1.20 × 0.60 × 0.75 m，最低点 0 m。再看 `desk.png` 的脚底接地、桌板高光和接缝。GLB 仅用素色材质核对形体，需要还原程序木纹应先烘焙贴图再复查网页。该练习不证明其他场景的写实质量。

### 核对源件和导出尺寸

在模型目录用本机 Blender 路径，按需把 `desk.glb` 改为 `scene.blend`，加 `--object leg` 单查该名称的网格实例。用单独的后台进程运行[量取脚本](../scripts/blender_dimensions.py)，不保存场景。

```powershell
& $blender --background --factory-startup --disable-autoexec --python-exit-code 1 --python "$HOME/.agents/skills/personal-agent/scripts/blender_dimensions.py" -- desk.glb
```

读 `MESH_BOUNDS`，用 `min_xyz`、`max_xyz` 判断接地、朝向和偏移。[求值后网格](https://github.com/blender/blender/blob/main/doc/python_api/examples/bpy.types.Depsgraph.1.py)包含视图中的修改器，每个[对象实例](https://github.com/blender/blender/blob/main/doc/python_api/examples/bpy.types.Depsgraph.6.py)用自己的世界变换。结果为当前帧、当前视图层的网格沿世界轴的外包尺寸，旋转件的外包宽不等于板材长度。多实例同名时合并量取，曲线、渲染时置换和精确碰撞另查。`unit` 为 `BU` 时先核实一单位对应的长度。原生示例覆盖了父对象旋转、毫米换算、阵列修改器、隐藏网格和集合实例。

## 家具与网页漫游

已有或指定 `.sculta` 参数件用 Sculta 命令行工具。沿用参数，明确单位与坐标轴。按部件命名，严格检查几何、尺寸和间隙，多部件一起导出时使用 `--scene`。保留可编辑源。通过 GLB 导入 Blender 后核对尺度、方向、材质和部件边界，再做场景与渲染。

按图复现时先锁定外形尺寸、安装面和活动间隙。查看柜内结构可用剖面，立面轮廓可沿厚度方向拉伸。要沿曲面布置凸纹或饰条时查 `map_surface`。先用 `sculta --version` 看实际运行的版本。需要新语法而默认版本较旧，本机可从住宅项目根目录指定 `& .\Sculta\0.5.1\sculta.exe`，更新前保留已有参数源并试导出。参见 [Sculta 0.5.1](https://github.com/wrong-nebula/sculta/releases/tag/v0.5.1)。五金嵌入与装配干涉按实际几何判断。

[Sculta 0.6.0](https://github.com/wrong-nebula/sculta/releases/tag/v0.6.0) 调整了 GLB 细三角面的导出和自动 UV。升级试用时先用原参数件对照薄边缺口，贴图依赖旧自动 UV 的部件需重新烘焙。`hull` 或 `imprint` 的几何输出可能随版本改变，复算旧件沿用原版。以下试例仅覆盖列出的实测版本。

### 网页漫游

普通离线漫游沿用 Three.js。网页看起来平时，先做[同机位对照](rendering.md#同机位对照)。静态墙地可用 [Cycles 烘焙](https://docs.blender.org/manual/en/5.0/render/cycles/baking.html)间接光，单独传递贴图和匹配的 UV，在 [Three.js 材质](https://threejs.org/docs/pages/MeshStandardMaterial.html)显式挂载 `lightMap`。检查是否已用顶点色烘焙同一层光，避免重复压暗。可挪动家具另做接触阴影，移走后地面不留旧影。

装入现有 Three.js 房间前，先核对引用的资产路径、比例、朝向和位置。只替换对应部件，通行变化时同步碰撞范围。检查用户实际打开的页面、视角与交互。命令行预览的灯光与网页渲染分开判断。遇到无法严格导入的旧合并场景，保留原场景并在查看器挂载独立部件。

按 [glTF 规范](https://registry.khronos.org/glTF/specs/2.0/glTF-2.0.html)核对米制长度和竖直轴。Three.js 载入后先 `root.updateWorldMatrix(true, true)`，再用 [Box3](https://threejs.org/docs/pages/Box3.html) 的 `new THREE.Box3().setFromObject(root, true)` 读世界边界。网页还给模型加了父级缩放或旋转时，再比较挂载前后。

**两部件试例**　把下面两行存为 `desk.sculta`，运行 `sculta eval --strict --unit mm --scene -o desk.glb desk.sculta`。Sculta 0.4.7、0.5.1 分别导出的 GLB 都保留两件。Blender 5.2.6 的 XYZ 约为 1.20、0.60、0.75 m，Three.js r180 的 XYZ 约为 1.20、0.75、0.60 m。支腿落地，顶面接桌板底面。按不对称的支腿位置再核对前后方向。此例只核过几何与装载，材质、交互和漫游仍需看目标页面。

```text
top = box(1200,600,30,at=(0,0,735))
leg = box(40,40,720,at=(520,220,360))
```

### 旧模型复用

问旧模型能否沿用时，沿项目引用找到实际生成程序和原文件。分开判断源文件能否继续编辑、能否重新导出、现有 GLB 能否照常展示。涉及新版本先看[项目跟踪](engineering.md#github-项目跟踪)。
