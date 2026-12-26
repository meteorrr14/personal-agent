"""Run inside factory-startup Blender, with --background --python-exit-code 1."""
from math import pi
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import bpy
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.blender_dimensions import load, measure

bpy.ops.wm.read_factory_settings(use_empty=True)
scene = bpy.context.scene
scene.unit_settings.system = "METRIC"
scene.unit_settings.scale_length = 0.001
bpy.ops.mesh.primitive_cube_add(size=1)
piece = bpy.context.object
piece.name = "Bench"
piece.scale = (1200, 600, 750)
empty = bpy.data.objects.new("Root", None)
scene.collection.objects.link(empty)
empty.location = (1000, 0, 375)
empty.rotation_euler.z = pi / 2
piece.parent = empty
array = piece.modifiers.new("Pair", "ARRAY")
array.count = 2
array.relative_offset_displace = (1, 0, 0)
bpy.ops.mesh.primitive_cube_add(size=5000)
bpy.context.object.hide_viewport = True
with TemporaryDirectory() as folder:
    path = Path(folder) / "bench.blend"
    bpy.ops.wm.save_as_mainfile(filepath=str(path))
    load(path)
    dims = measure()
    assert dims["mesh_instances"] == 1 and dims["unit"] == "m", dims
    np.testing.assert_allclose(dims["size_xyz"], [0.6, 2.4, 0.75], atol=1e-6)
    np.testing.assert_allclose(dims["min_xyz"], [0.7, -0.6, 0], atol=1e-6)
    bpy.context.scene.unit_settings.system = "NONE"
    assert measure("Bench")["unit"] == "BU"

bpy.ops.wm.read_factory_settings(use_empty=True)
bpy.context.scene.unit_settings.system = "METRIC"
source = bpy.data.collections.new("Source")
bpy.ops.mesh.primitive_cube_add(size=1)
part = bpy.context.object
part.name = "Module"
bpy.context.scene.collection.objects.unlink(part)
source.objects.link(part)
for x in [0, 3]:
    bpy.ops.object.collection_instance_add(collection=source.name, location=(x, 0, 0))
instances = measure("Module")
assert instances["mesh_instances"] == 2, instances
np.testing.assert_allclose(instances["size_xyz"], [4, 1, 1], atol=1e-6)
print("Blender evaluated bounds passed")
