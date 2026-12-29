# 住宅写实与漫游

按交付选择一条。要看原设计落成的样子用 [Cycles](#cycles-出图)，试装修风格用 [Atlas](#atlas-写实预览)，浏览器离线走动用 [Three.js](modeling.md#网页漫游)，高画质实时交互再评估 [UE5](#ue5-服务器漫游)。问服务器能否用，先分清出图和实时串流。只做选型时说明条件即可。

## 同机位对照

“像玩具”“换引擎会好吗”先查最终页面实际加载的模型、材质和灯光。取一个常用视角和一个近景，固定机位、视场角、画幅和物件版本，每次只改一项。若只能比较不同房间的截图，明确哪些判断还需复核。

1. 先看中性光下的轮廓、厚度、接地和接缝。折角、悬空或缺件回到[单件建模](modeling.md#家具与实物对照)。换光不会补齐结构。
2. 看材质样片和实际尺度。木纹顺板材，布纹在弯角不拉伸。区分颜色、粗糙度和法线，后两者按非颜色数据读取。用掠射光看倒角、高光和纹理，用逆光看网布与窗纱。
3. 原场景立体、网页平淡时，先把导出的 GLB 重新载入，核[材质转换](https://docs.blender.org/manual/en/latest/addons/scene_gltf2.html)、法线和贴图，再查网页的环境反射、阴影、曝光和色调映射。若走动卡顿，先实测最慢视角，再减远处细节或改光照方案。保留高精度源。

## Cycles 出图

先定窗外主光、室内反弹光和相机高度。低采样试一帧，检查窗边高光、暗处层次、椅脚接地和玻璃反射。比较材料时固定曝光。光照合理后再提高采样，确认降噪没有抹掉织物。动画另看连续帧有无闪烁。

本机或 GPU 服务器均可后台出图。用副本带齐纹理、外链库、字体和缓存，核 Blender 版本、渲染设备与可用显存。集群按项目约定申请计算节点，只用分配的设备。先试最重机位的一帧，读回图像并核设备、峰值显存与耗时，再决定是否批量分帧。仅有 CPU 结果时只说明流程跑通。

在工程目录用[后台命令](https://docs.blender.org/manual/en/5.2/advanced/command_line/arguments.html)。下例假定服务器的 `blender` 已在 PATH，使用第 1 帧、全新输出目录和可用的 NVIDIA CUDA 后端。本机 PowerShell 以[实际路径](modeling.md#独立建模示例)的 `& $blender` 替换命令名。按实际设备设置，出图参数放在 `-f` 前。

```sh
blender -b --factory-startup --disable-autoexec room.blend -E CYCLES -o //preview/frame-#### -F PNG -f 1 -- --cycles-device CUDA --cycles-print-stats
```

## Atlas 写实预览

已有模型想换装修，用 [Atlas Chisel](https://docs.atlas.worldlabs.ai/atlas-chisel-tutorial) 的相机和深度约束布局。保留原墙体、门窗和家具大形，先试一间房。只换风格时给深度、机位和目标材质描述，省略原配色图。需要保留原图局部时用已知区域掩码。已有满意的照片要换视角则用 [Atlas 的新视图生成](https://worldlabs.ai/atlas)。

### 本地准备相机与深度

在简化副本选好当前帧的透视相机、16∶9 全幅、方形像素和实际单位。只留要约束的可见网格，按需把曲线转网格。玻璃、天空球和不想固定的摆件从副本移开。[导出工具](../scripts/blender_atlas.py)按当前视图层的网格取首个交点，视为不透明，忽略材质、景深与渲染置换。将 `$blender` 设为带 OpenImageIO 的 Blender 程序路径，在工程目录运行，指定新输出目录。

```powershell
& $blender -b --factory-startup --disable-autoexec room.blend --python-exit-code 1 --python "$HOME/.agents/skills/personal-agent/scripts/blender_atlas.py" -- ./view-01
```

本地得到 `camera.json` 和 `depth.exr`。按[相机约定](https://docs.atlas.worldlabs.ai/cameras-and-posed-images)转为 Y 向上的 RUB 位姿，按[深度约定](https://docs.atlas.worldlabs.ai/depth-guided-generation)输出 1280×720 单通道平面深度，单位米，天空为零。对照同机位轮廓和已知距离，错位先查画幅、朝向与单位。

### 生成与回看

本地导出不联网。获准外传、使用账户和相应额度后，才上传必要材料。用 [atlasChisel](https://docs.atlas.worldlabs.ai/api-reference/atlas-chisel) 时把相机对象放进 `targetFrames[].camera`，EXR 上传所得引用放进 `depth.depthAsset`。先对照门窗、家具和遮挡，再看相邻视角。跑偏只作氛围参考，认可的设计回到源模型实现。生成图不能证明尺寸或替代可编辑工程。

可选的 [Atlas Blender 扩展](https://github.com/worldlabsai/skills/blob/main/skills/atlas-blender/references/setup.md)需 Blender 5.3 及以上，与上述本地导出分开。已有 3D 高斯泼溅（3DGS）可用 [Spark](https://sparkjs.dev/) 在 Three.js 展示，绕到遮挡后检查空洞，行走碰撞另用几何体。[Martel](https://worldlabs.ai/blog/martel) 的直接生成网格与物理材质路线留作研究参考。

## UE5 服务器漫游

要边走边看动态光照，先在小房间试 [UE5 Lumen](https://dev.epicgames.com/documentation/en-us/unreal-engine/lumen-technical-details-in-unreal-engine)。能跑 CUDA 训练的机器也可能缺少硬件视频编码器。核对实际分配的 GPU、可用显存和驱动，分别试图形接口与[视频编码](https://dev.epicgames.com/documentation/en-us/unreal-engine/unreal-engine-pixel-streaming-reference)（如 NVIDIA NVENC）。还需允许持续运行图形应用和连通浏览器，只有批处理权限时优先离线渲染。

在获准环境启用 Pixel Streaming，打包应用，启动与引擎匹配的信令和网页服务。无显示器时可用 `-RenderOffscreen`。按实际信令地址设置 `-PixelStreamingURL`。先在内网浏览器验证画面与键鼠回传，跨网按 [WebRTC 连通性](https://dev.epicgames.com/documentation/en-us/unreal-engine/hosting-and-networking-guide-for-pixel-streaming-in-unreal-engine)判断是否需要 TURN 中继。

同一路线看转身、穿门和强反射处，分开记服务端帧耗时、编码延迟和网络卡顿。先定位慢在哪一段。无法稳定交互时保留[本地网页](modeling.md#网页漫游)，高质量视角单独出图。
