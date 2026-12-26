"""Run in headless Blender with -- scene.blend|part.glb [--object name]. No files saved."""
import argparse
import json
from pathlib import Path
import sys

import bpy
import numpy as np


def measure(name=None):
    """World-axis bounds of the evaluated mesh vertices in the current view layer."""
    scene = bpy.context.scene
    units = scene.unit_settings
    metric = units.system != "NONE"
    scale = units.scale_length if metric else 1.0
    low, high = np.full(3, np.inf), np.full(3, -np.inf)
    count = 0
    for item in bpy.context.evaluated_depsgraph_get().object_instances:
        obj = item.object
        if obj.type != "MESH" or not item.show_self or (name and obj.name != name):
            continue
        vertices = obj.data.vertices
        if not len(vertices):
            continue
        points = np.empty(3 * len(vertices), dtype=np.float32)
        vertices.foreach_get("co", points)
        matrix = np.asarray(item.matrix_world)
        world = points.reshape(-1, 3) @ matrix[:3, :3].T + matrix[:3, 3]
        low = np.minimum(low, world.min(axis=0))
        high = np.maximum(high, world.max(axis=0))
        count += 1
    if not count:
        raise ValueError(f"No evaluated mesh vertices found for {name or 'the view layer'}")
    return dict(frame=scene.frame_current, mesh_instances=count, unit="m" if metric else "BU",
                min_xyz=(low * scale).tolist(), max_xyz=(high * scale).tolist(),
                size_xyz=((high - low) * scale).tolist())


def load(path):
    path = path.resolve()
    if path.suffix.lower() == ".blend":
        bpy.ops.wm.open_mainfile(filepath=str(path), load_ui=False, use_scripts=False)
    elif path.suffix.lower() == ".glb":
        bpy.ops.wm.read_factory_settings(use_empty=True)
        bpy.context.scene.unit_settings.system = "METRIC"
        bpy.context.scene.unit_settings.scale_length = 1
        bpy.ops.import_scene.gltf(filepath=str(path))
    else:
        raise ValueError("Expected a .blend or .glb file")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--object", help="Only include instances of this object name")
    args = parser.parse_args(sys.argv[sys.argv.index("--") + 1:])
    load(args.file)
    print("MESH_BOUNDS", json.dumps(measure(args.object), ensure_ascii=False))


if __name__ == "__main__":
    main()
