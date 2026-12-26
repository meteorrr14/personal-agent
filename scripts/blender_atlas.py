"""Export a local Atlas Chisel camera and planar EXR from a Blender mesh blockout.

In a background Blender process open the .blend first, then run this script
with -- NEW_DIRECTORY. No sign-in, API requests or changes to the project.
https://docs.atlas.worldlabs.ai/depth-guided-generation
https://docs.atlas.worldlabs.ai/cameras-and-posed-images
"""
import json
from math import pi
from pathlib import Path
import sys

import bpy
from mathutils import Matrix, Vector
from mathutils.bvhtree import BVHTree
import numpy as np
import OpenImageIO as oiio


WIDTH, HEIGHT = 1280, 720


def camera_mesh(graph, view, scale):
    """Visible mesh instances in camera space, in metres. All surfaces are opaque."""
    points, faces = [], []
    for item in graph.object_instances:
        obj = item.object
        if obj.type != "MESH" or not item.show_self or obj.hide_render:
            continue
        mesh = obj.data
        transform = view @ item.matrix_world
        start = len(points)
        points.extend((transform @ v.co) * scale for v in mesh.vertices)
        faces.extend(tuple(start + i for i in tri.vertices) for tri in mesh.loop_triangles)
    if not faces:
        raise ValueError("No visible mesh faces in the blockout")
    return BVHTree.FromPolygons(points, faces, all_triangles=True)


def export(directory):
    scene = bpy.context.scene
    render = scene.render
    if not scene.camera or scene.camera.data.type != "PERSP":
        raise ValueError("Select a perspective scene camera for Atlas Chisel")
    if (render.pixel_aspect_x != render.pixel_aspect_y or render.use_border
            or render.resolution_x * 9 != render.resolution_y * 16):
        raise ValueError("Frame the copy at 16:9 with square pixels and no render region")
    if scene.unit_settings.system == "NONE":
        raise ValueError("Set the scene's physical units and scale first")
    scale = scene.unit_settings.scale_length
    graph = bpy.context.evaluated_depsgraph_get()
    cam = scene.camera.evaluated_get(graph)
    p = cam.calc_matrix_camera(graph, x=WIDTH, y=HEIGHT)
    fx, fy = WIDTH * p[0][0] / 2, HEIGHT * p[1][1] / 2
    cx, cy = WIDTH * (1 - p[0][2]) / 2, HEIGHT * (1 + p[1][2]) / 2

    # Both cameras look along local -Z. Only the world changes, (x,y,z) -> (x,z,-y).
    pose = cam.matrix_world.normalized()
    rub = Matrix.Rotation(-pi / 2, 4, "X") @ pose
    q = rub.to_quaternion()
    camera = dict(intrinsics=dict(width=WIDTH, height=HEIGHT, fx=fx, fy=fy, cx=cx, cy=cy),
                  extrinsics=dict(coordinateSystem="rub", position=list(rub.translation * scale),
                                  quaternion=[q.x, q.y, q.z, q.w]))

    tree = camera_mesh(graph, pose.inverted(), scale)
    near, far = cam.data.clip_start * scale, cam.data.clip_end * scale
    depth = np.zeros((HEIGHT, WIDTH), dtype=np.float32)
    xs = [(col + 0.5 - cx) / fx for col in range(WIDTH)]
    for row in range(HEIGHT):
        y = (cy - row - 0.5) / fy
        for col, x in enumerate(xs):
            ray = Vector((x, y, -1))
            hit = tree.ray_cast(ray * near, ray)[0]
            if hit is not None and -hit.z <= far:
                depth[row, col] = -hit.z  # Planar Z, not distance along the ray.
    if not depth.any():
        raise ValueError("No surfaces in this camera's view and clip range")

    directory.mkdir(parents=True, exist_ok=False)
    image = oiio.ImageBuf(oiio.ImageSpec(WIDTH, HEIGHT, 1, oiio.FLOAT))
    image.set_pixels(image.roi, depth.reshape(HEIGHT, WIDTH, 1))
    if not image.write(str(directory / "depth.exr")):
        raise RuntimeError(image.geterror())
    (directory / "camera.json").write_text(json.dumps(camera, indent=2) + "\n", encoding="utf-8")
    print("ATLAS_LOCAL", directory, scene.frame_current, cam.name)


if __name__ == "__main__":
    export(Path(sys.argv[sys.argv.index("--") + 1]).resolve())
