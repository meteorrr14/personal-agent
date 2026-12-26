"""Run with Blender --background --factory-startup --python-exit-code 1 --python tests/blender_atlas.py."""
import json
from math import pi
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import bpy
import numpy as np
import OpenImageIO as oiio

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.blender_atlas import export


bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
scene.unit_settings.system = "METRIC"
scene.unit_settings.scale_length = 0.001
scene.render.resolution_x, scene.render.resolution_y = 1920, 1080
bpy.ops.object.camera_add(location=(1000, -2000, 1600), rotation=(pi / 2, 0, 0))
cam = scene.camera = bpy.context.object
cam.data.clip_end = 10000
cam.data.lens = cam.data.sensor_width = 36
cam.data.shift_x, cam.data.shift_y = 0.05, 0.025

# A front-facing wall 4 m away and a smaller block at 2 m in its upper left.
for center, size in [((1000, 2050, 1600), (3000, 100, 1400)), ((500, 50, 1850), (200, 100, 200))]:
    bpy.ops.mesh.primitive_cube_add(size=1, location=center)
    bpy.context.object.dimensions = size
bpy.context.view_layer.update()

with TemporaryDirectory() as folder:
    output = Path(folder) / "camera"
    export(output)
    camera = json.loads((output / "camera.json").read_text(encoding="utf-8"))
    intr, pose = camera["intrinsics"], camera["extrinsics"]
    assert (intr["width"], intr["height"]) == (1280, 720)
    np.testing.assert_allclose([intr[k] for k in ("fx", "fy", "cx", "cy")], [1280, 1280, 576, 392], atol=1e-4)
    assert pose["coordinateSystem"] == "rub"
    np.testing.assert_allclose(pose["position"], [1, 1.6, 2], atol=1e-6)
    np.testing.assert_allclose(pose["quaternion"], [0, 0, 0, 1], atol=1e-6)
    image = oiio.ImageBuf(str(output / "depth.exr"))
    pixels = image.get_pixels()
    assert pixels.shape == (720, 1280, 1), pixels.shape
    assert np.count_nonzero(pixels) == 960 * 448
    # Principal point, wall edge, foreground, reflected pixel, sky.
    np.testing.assert_allclose(pixels[[392, 392, 232, 552, 0], [576, 975, 256, 256, 576], 0],
                               [4, 4, 2, 4, 0], atol=1e-5)
    image.clear()

    cam.data.type = "ORTHO"
    try:
        export(output)
    except ValueError as error:
        assert "perspective" in str(error)
    else:
        raise AssertionError("Orthographic plans cannot be used as pinhole views")
print("Atlas camera and planar EXR passed locally")
