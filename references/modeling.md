# 建模与交付

“换一件”“做得更像实物”先看[家具与实物对照](#家具与实物对照)。只改尺寸走[原生场景](#blender-原生场景)或 [Sculta](#家具与网页漫游)。效果图、AI 试装和服务器漫游按[用途选渲染方式](rendering.md)。

## 家具与实物对照

先看用户素材和项目资产。没有合用的模型且已知品牌型号时，先查原厂三维文件。商品图只作参考。需要社区模型时，按中英文名称找免费可下载的文件。家具优先查 [3D Warehouse](https://3dwarehouse.sketchup.com/)，Blender 原生资产优先查 [Blendkit](https://www.blendkit.com/)（原 BlenderKit），通用物件可查 [Sketchfab](https://sketchfab.com/)。

核对许可并试导入，检查轮廓、尺寸、贴图和运行负担。找到合用的就停，不必逐站搜完。保留原网格与材质，只补缺件或改指定部分。记录来源、作者、许可和修改说明。离线分享另核文件能否再分发。

没有合用资产再建模。选一件近景常见的家具，按实物正侧视图定比例、厚度、弧度及受力连接。明确哪些是指定型号、哪些只借鉴风格。不同参考共用脚本时，对照各自能认出型号的部位再决定复用范围。

- 支架和五金沿连续路径做截面过渡，按实物收口、倒角。用侧面或剖面看紧固件、调节钮和支柱的最近表面，分清接合与活动间隙。整体外包尺寸正常也可能有小件悬空。
- 软包先做缝线分区、受压轮廓和靠垫相互接触，再加褶皱。网背用薄面和包边，近景看孔隙与透光，远景看是否闪烁。网纹贴在厚实软垫上仍会挡住背景。

用中性侧光看正背面与接头特写，再放到实际观看距离试一遍。对照参考改最明显的偏差，单件成立后再复用。只评估时给出证据和建议，保留原工程。

## Blender 原生场景

用本机 Blender。先读原 `.blend` 和生成它的 `bpy` 脚本，确认尺寸、单位、相机和材质。脚本生成的项目优先改源脚本，先检查输出位置，避免覆盖用户原作。新建时按可独立修改的构件组织对象和集合，保留参数、修改器和材质节点。

用 Blender 自带 Python 后台运行，指定脚本异常时退出。核对主要尺寸、位置和遮挡，保存可编辑 `.blend`，在副本上验证。出效果图走 [Cycles](rendering.md#cycles-出图)，交付网页再导出 GLB。GLB 不能恢复原始节点、修改器或脚本。

版本不兼容时保留原工具。更新按[试用与升级](operations.md#试用与升级)比较同一长期支持系列，先试现有场景与导出链路。

### 核对源件和导出尺寸

在模型目录用本机 Blender 路径，按需把 `desk.glb` 改为 `scene.blend`，加 `--object leg` 单查该名称的网格实例。用单独的后台进程运行[量取脚本](../scripts/blender_dimensions.py)，不保存场景。

```powershell
& $blender --background --factory-startup --disable-autoexec --python-exit-code 1 --python "$HOME/.agents/skills/personal-agent/scripts/blender_dimensions.py" -- desk.glb
```

读 `MESH_BOUNDS`，用 `min_xyz`、`max_xyz` 判断接地、朝向和偏移。[求值后网格](https://github.com/blender/blender/blob/main/doc/python_api/examples/bpy.types.Depsgraph.1.py)包含视图中的修改器，每个[对象实例](https://github.com/blender/blender/blob/main/doc/python_api/examples/bpy.types.Depsgraph.6.py)用自己的世界变换。结果为当前帧、当前视图层的网格沿世界轴的外包尺寸，旋转件的外包宽不等于板材长度。多实例同名时合并量取，曲线、渲染时置换和精确碰撞另查。`unit` 为 `BU` 时先核实一单位对应的长度。原生示例覆盖了父对象旋转、毫米换算、阵列修改器、隐藏网格和集合实例。

## 家具与网页漫游

已有或指定 `.sculta` 参数件用 Sculta 命令行工具。沿用参数，明确单位与坐标轴。按部件命名，严格检查几何、尺寸和间隙，多部件一起导出时使用 `--scene`。保留可编辑源。通过 GLB 导入 Blender 后核对尺度、方向、材质和部件边界，再做场景与渲染。

按图复现时先锁定外形尺寸、安装面和活动间隙。查看柜内结构可用剖面，立面轮廓可沿厚度方向拉伸。要沿曲面布置凸纹或饰条时查 `map_surface`。先确认运行的版本支持所用语法，参见 [Sculta 0.5.1](https://github.com/wrong-nebula/sculta/releases/tag/v0.5.1)。五金嵌入与装配干涉按实际几何判断。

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
