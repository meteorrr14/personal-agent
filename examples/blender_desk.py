"""Blender 5.2. Original small writing desk, metres. Run in a new background process."""
from pathlib import Path
import sys

import bpy
from mathutils import Vector


def material(name, rgb, roughness, grain=None):
    mat = bpy.data.materials.new(name)
    mat.diffuse_color = (*rgb, 1)
    nodes, link = mat.node_tree.nodes, mat.node_tree.links.new
    surface = nodes.get("Principled BSDF")
    surface.inputs["Base Color"].default_value = (*rgb, 1)
    surface.inputs["Roughness"].default_value = roughness
    if grain:
        uv = nodes.new("ShaderNodeTexCoord")
        scale = nodes.new("ShaderNodeVectorMath")
        scale.operation = "MULTIPLY"
        scale.inputs[1].default_value = grain
        noise = nodes.new("ShaderNodeTexNoise")
        noise.inputs["Scale"].default_value = 1.
        noise.inputs["Detail"].default_value = 3.5
        ramp = nodes.new("ShaderNodeValToRGB")
        for e, p, f in zip(ramp.color_ramp.elements, (.24, .76), (.66, 1.24)):
            e.position, e.color = p, (*[v*f for v in rgb], 1.)
        bump = nodes.new("ShaderNodeBump")
        bump.inputs["Strength"].default_value = .12
        bump.inputs["Distance"].default_value = .00045
        for node, loc in zip((uv,scale,noise,ramp,bump),
                             ((-1110,90),(-875,90),(-650,90),(-405,180),(-375,-160))):
            node.location = loc
        link(uv.outputs["Object"],scale.inputs[0])
        link(scale.outputs[0],noise.inputs["Vector"])
        link(noise.outputs["Fac"],ramp.inputs["Fac"])
        link(noise.outputs["Fac"],bump.inputs["Height"])
        link(bump.outputs[0],surface.inputs["Normal"])
        link(ramp.outputs["Color"],surface.inputs["Base Color"])
    return mat


def board(name, size, center, mat, radius=.002, taper_start=None):
    x, y, z = (v/2 for v in size)
    # Full thickness at the rail joints. Taper only below the shoulder.
    levels = [(-z,1.),(z,1.)] if taper_start is None else [
        (-z,.51),(taper_start-center[2],1.),(z,1.)]
    vertices = [(a*s,b*s,h) for h,s in levels for a,b in [(-x,-y),(x,-y),(x,y),(-x,y)]]
    faces = [(3,2,1,0),tuple(range(len(vertices)-4,len(vertices)))]
    for offset in range(0,len(vertices)-4,4):
        for i in range(4):
            a, b = offset+i, offset+(i+1)%4
            faces.append((a,b,b+4,a+4))
    mesh = bpy.data.meshes.new(name)
    mesh.from_pydata(vertices, [], faces)
    mesh.update()
    part = bpy.data.objects.new(name, mesh)
    bpy.context.collection.objects.link(part)
    part.location = center
    part.data.materials.append(mat)
    edge = part.modifiers.new("Edge radius", "BEVEL")
    edge.width, edge.segments, edge.harden_normals = radius, 5, True
    part.modifiers.new("Flat panel normals", "WEIGHTED_NORMAL")
    return part


def aim(obj, target):
    obj.rotation_euler = (Vector(target)-obj.location).to_track_quat('-Z','Y').to_euler()


def main(folder):
    folder.mkdir(parents=True,exist_ok=False)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.unit_settings.system = "METRIC"
    scene.unit_settings.scale_length = 1.
    w, d, h, top = 1.2, .6, .75, .032
    wood = (.34,.145,.058)
    long = material("Oak lengthwise", wood, .4, (4,122,138))
    cross = material("Oak crosswise", wood, .4, (110,4,125))
    vertical = material("Oak upright", wood, .45, (112,104,4))
    under = h-top
    board("Top",(w,d,top),(0,0,h-top/2),long,.008)
    # Inset tapered supports and rails meet at the shoulder. Keep all parts editable.
    leg, drop = .052, .088
    x, y = w/2-.065, d/2-.06
    for sx in (-1,1):
        for sy in (-1,1):
            board(f"Leg {sx} {sy}",(leg,leg,under),(sx*x,sy*y,under/2),
                  vertical,.003,taper_start=under-drop-.012)
        board(f"End rail {sx}",(.024,2*y-leg,drop),(sx*x,0,under-drop/2),cross)
        board(f"Apron {sx}",(2*x-leg,.024,drop),(0,sx*y,under-drop/2),long)
    pieces = list(scene.objects)
    # Export a geometry preview. GLB gets constant PBR swatches, not procedural wood.
    simple = material("Oak swatch",wood,.42)
    original = [o.data.materials[0] for o in pieces]
    for part in pieces:
        part.data.materials[0] = simple
    bpy.ops.export_scene.gltf(filepath=str(folder/"desk.glb"),export_format="GLB",export_apply=True)
    for part, mat in zip(pieces,original):
        part.data.materials[0] = mat
    # Hidden in the modelling view, present for shadows in the render.
    bpy.ops.mesh.primitive_plane_add(size=200)
    floor = bpy.context.object
    floor.name = "Studio floor"
    floor.data.materials.append(material("Linen",(.62,.60,.55),.78))
    floor.hide_set(True)
    scene.world = bpy.data.worlds.new("Studio fill")
    scene.world.color = (.38,.40,.45)
    for pos,power,size in [((-1.8,-1.7,2.7),220,1.7),((.65,1.5,2.1),115,1.4)]:
        bpy.ops.object.light_add(type="AREA",location=pos)
        light = bpy.context.object
        light.data.energy, light.data.size = power,size
        aim(light,(0,0,.45))
    bpy.ops.object.camera_add(location=(1.6,-2.34,1.55))
    scene.camera = bpy.context.object
    scene.camera.data.lens = 59
    aim(scene.camera,(0,0,.355))
    scene.render.engine = 'CYCLES'
    scene.cycles.samples = 24
    scene.cycles.use_denoising = True
    scene.render.resolution_x,scene.render.resolution_y = 960,720
    scene.render.resolution_percentage = 100
    scene.render.filepath = str(folder/"desk.png")
    bpy.ops.wm.save_as_mainfile(filepath=str(folder/"desk.blend"))
    bpy.ops.render.render(write_still=True)


if __name__ == "__main__":
    main(Path(sys.argv[sys.argv.index("--")+1]).resolve())
