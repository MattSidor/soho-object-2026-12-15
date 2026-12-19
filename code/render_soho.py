"""Render NASA's 3D model of SOHO for Figure 7, and measure where its instruments are.

The model is data/soho-model/soho.glb: see data/README.md. Needs Blender 4 or later.

Usage: blender --background --factory-startup --python code/render_soho.py -- measure
       writes data/soho-model-parts.csv and data/soho-model/mesh.npz, which source_depth.py needs
       blender --background --factory-startup --python code/render_soho.py
       writes assets/soho-side.webp and assets/soho-front.webp, with the areas and the volume from source_depth.py
"""
import csv
import sys
from pathlib import Path

import bpy
import numpy as np
from mathutils import Matrix, Vector

ROOT = Path(__file__).resolve().parent.parent
SPAN = 9.5                                                     # m, tip to tip of the solar panels
# Views: direction from SOHO to the eye, up, middle of the picture (m), width and height of the picture (m), px per m
VIEWS = {"side": ((1, -1, .95), (0, 0, 1), (0, 0, .46), (8.8, 5.7), 200), "front": ((0, 0, 1), (0, 1, 0), (.1, -.04, 0), (2.4, 2.24), 400)}
REAR = 1.35                                                    # m from the back: parts behind this are left out of the front view
# Parts to measure: pieces of the model whose middle is within 0.06 m of these places (Y, Z, m) and that reach the front
PARTS = {"LASCO": ((.38, -.79),), "SUMER": ((-.355, -.845),), "UVCS": ((.915, 0),), "EIT": ((.785, .5),), "CDS": ((0, .785),),
         "GOLF": ((-.77, .08),), "MDI": ((-.77, -.39),)}


def load():
    """The model in meters: X toward UVCS (SOHO's +Y), Y toward CDS (+Z), Z toward the Sun (+X)."""
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.ops.import_scene.gltf(filepath=str(ROOT / "data/soho-model/soho.glb"))
    obj = next(o for o in bpy.context.scene.objects if o.type == "MESH")
    points = np.array([obj.matrix_world @ v.co for v in obj.data.vertices])
    size = SPAN/np.ptp(points[:, 0])
    obj.data.transform(Matrix.Scale(size, 4) @ obj.matrix_world)
    obj.matrix_world = Matrix.Identity(4)
    return obj


def pieces(mesh):
    """Corners of each connected piece, joining corners at the same place."""
    points = np.array([v.co for v in mesh.vertices])
    _, same = np.unique(points.round(4), axis=0, return_inverse=True)
    same = same.ravel()
    parent = list(range(same.max() + 1))

    def root(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for face in mesh.polygons:
        first = root(same[face.vertices[0]])
        for v in face.vertices[1:]:
            parent[root(same[v])] = first
    label = np.array([root(a) for a in same])
    return [points[label == k] for k in np.unique(label)]


def measure(obj):
    found = [(p.min(0), p.max(0)) for p in pieces(obj.data)]
    top = max(hi[2] for _, hi in found)
    with open(ROOT / "data/soho-model-parts.csv", "w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(["part", "y_m", "z_m", "width_y_m", "width_z_m", "front_x_m"])
        shield = next((lo, hi) for lo, hi in found if hi[2] > top - .03 and 1.2 < (hi - lo)[0] < 1.5 and hi[2] - lo[2] < .02)
        rows = {"sunshield": [shield]}
        for name, places in PARTS.items():
            rows[name] = [(lo, hi) for lo, hi in found if hi[2] > top - .4 and any(np.hypot(*((lo + hi)[:2]/2 - q)) < .06 for q in places)]
        for name, boxes in rows.items():
            lo, hi = np.min([b[0] for b in boxes], 0), np.max([b[1] for b in boxes], 0)
            out.writerow([name, *("%.3f" % (v + 0) for v in (*((lo + hi)/2)[:2], *(hi - lo)[:2], hi[2]))])


def save_mesh(obj):
    """The model's triangles, in meters: Y, Z, X in SOHO's axes."""
    obj.data.calc_loop_triangles()
    np.savez_compressed(ROOT / "data/soho-model/mesh.npz", points=np.array([v.co for v in obj.data.vertices], np.float32),
                        triangles=np.array([t.vertices for t in obj.data.loop_triangles], np.int32))


def paint(obj):
    """Join the corners, round the curved parts, and give each material a matt color a little lighter than the model's."""
    bpy.context.view_layer.objects.active = obj
    obj.select_set(True)
    if obj.data.has_custom_normals:
        bpy.ops.mesh.customdata_custom_splitnormals_clear()
    bpy.ops.object.mode_set(mode="EDIT")
    bpy.ops.mesh.select_all(action="SELECT")
    bpy.ops.mesh.remove_doubles(threshold=.0005)
    bpy.ops.mesh.normals_make_consistent(inside=False)
    bpy.ops.object.mode_set(mode="OBJECT")
    bpy.ops.object.shade_smooth_by_angle(angle=np.radians(35))
    for k, m in enumerate(list(obj.data.materials)):
        node = next(n for n in m.node_tree.nodes if n.type == "BSDF_PRINCIPLED")
        color = np.array(node.inputs["Base Color"].default_value[:3])
        color = color*.55 if "Solar" in m.name and "Backing" not in m.name else color*.8 + .12
        new = bpy.data.materials.new("matt-" + m.name)
        new.use_nodes = True
        tree = new.node_tree
        tree.nodes.clear()
        diffuse, out = tree.nodes.new("ShaderNodeBsdfDiffuse"), tree.nodes.new("ShaderNodeOutputMaterial")
        diffuse.inputs["Color"].default_value = (*color, 1)
        tree.links.new(diffuse.outputs[0], out.inputs["Surface"])
        obj.data.materials[k] = new


def mark_areas():
    """Color the surfaces where the debris may have started: solid red at the front end, red stripes at the rear."""
    areas = bpy.data.images.load(str(ROOT / "data/soho-source-areas.png"))
    areas.colorspace_settings.name = "Non-Color"
    uvcs = next(r for r in csv.DictReader(open(ROOT / "data/soho-model-parts.csv")) if r["part"] == "UVCS")
    for m in bpy.data.materials:
        if not m.name.startswith("matt-"):
            continue
        nodes, links = m.node_tree.nodes, m.node_tree.links

        def node(kind, *inputs, out=0, **settings):
            n = nodes.new("ShaderNode" + kind)
            for k, v in settings.items():
                setattr(n, k, v)
            for i, v in enumerate(inputs):
                if isinstance(v, bpy.types.NodeSocket):
                    links.new(v, n.inputs[i])
                elif v is not None:
                    n.inputs[i].default_value = v
            return n.outputs[out]

        def do(operation, *inputs):
            return node("Math", *inputs, operation=operation)

        def both(*factors):
            f = factors[0]
            for g in factors[1:]:
                f = do("MULTIPLY", f, g)
            return f

        def mix(color, factor, over):
            n = nodes.new("ShaderNodeMix")
            n.data_type = "RGBA"
            links.new(factor, n.inputs[0])
            for socket, v in ((n.inputs[6], color), (n.inputs[7], (*over, 1))):
                if isinstance(v, bpy.types.NodeSocket):
                    links.new(v, socket)
                else:
                    socket.default_value = v
            return n.outputs[2]

        geometry = nodes.new("ShaderNodeNewGeometry")
        place, normal = nodes.new("ShaderNodeSeparateXYZ"), nodes.new("ShaderNodeSeparateXYZ")
        links.new(geometry.outputs["Position"], place.inputs[0])
        links.new(geometry.outputs["True Normal"], normal.inputs[0])
        y, z, x = place.outputs
        up = do("GREATER_THAN", do("ABSOLUTE", normal.outputs[2]), .3)
        at = node("CombineXYZ", do("DIVIDE", do("ADD", y, 1.), 4.), do("DIVIDE", do("ADD", z, 1.5), 4.))      # as in source_depth.py
        picture = node("TexImage", at, image=areas, extension="CLIP")
        split = nodes.new("ShaderNodeSeparateColor")
        links.new(picture, split.inputs[0])
        front, deck, panel = (do("GREATER_THAN", c, .5) for c in split.outputs)
        tube = do("LESS_THAN", do("SQRT", do("ADD", do("POWER", do("SUBTRACT", y, float(uvcs["y_m"])), 2.), do("POWER", do("SUBTRACT", z, float(uvcs["z_m"])), 2.))), .2)
        solid = both(front, do("GREATER_THAN", x, 2.25), do("MAXIMUM", up, tube))       # the inside of UVCS counts as its front
        deck = both(deck, do("GREATER_THAN", x, .6), do("LESS_THAN", x, 1.4))
        panel = both(panel, do("GREATER_THAN", x, -.05), do("LESS_THAN", x, .25))
        stripe = do("GREATER_THAN", do("FRACT", do("MULTIPLY", do("ADD", do("SUBTRACT", y, z), 10.), 7.)), .42)
        striped = both(do("MAXIMUM", deck, panel), up, stripe)
        diffuse = next(n for n in nodes if n.type == "BSDF_DIFFUSE")
        color = mix(tuple(diffuse.inputs["Color"].default_value), do("MULTIPLY", solid, .85), (.56, .012, .012))
        links.new(mix(color, do("MULTIPLY", striped, .9), (.62, .015, .015)), diffuse.inputs["Color"])


def add_volume():
    """The region that 95% of the traced paths cross, as a faint blue skin."""
    a = np.linspace(0, 2*np.pi, 96, endpoint=False)
    corners = []
    for r in csv.DictReader(open(ROOT / "data/soho-traced-volume.csv")):
        x, y, z, long, short, turn = (float(v) for v in r.values())
        c, s = np.cos(np.radians(turn)), np.sin(np.radians(turn))
        corners += [(y + long*np.cos(t)*c - short*np.sin(t)*s, z + long*np.cos(t)*s + short*np.sin(t)*c, max(x, .01)) for t in a]
    n = len(a)
    faces = [(i + j, i + (j + 1) % n, i + n + (j + 1) % n, i + n + j) for i in range(0, len(corners) - n, n) for j in range(n)]
    mesh = bpy.data.meshes.new("volume")
    mesh.from_pydata(corners, [], faces)
    skin = bpy.data.materials.new("volume")
    skin.use_nodes = True
    nodes, links = skin.node_tree.nodes, skin.node_tree.links
    nodes.clear()
    blue, clear, mix, out = (nodes.new("ShaderNode" + k) for k in ("Emission", "BsdfTransparent", "MixShader", "OutputMaterial"))
    blue.inputs[0].default_value = (.10, .22, .62, 1)
    mix.inputs[0].default_value = .13
    links.new(clear.outputs[0], mix.inputs[1])
    links.new(blue.outputs[0], mix.inputs[2])
    links.new(mix.outputs[0], out.inputs["Surface"])
    mesh.materials.append(skin)
    volume = bpy.data.objects.new("volume", mesh)
    volume.visible_shadow = volume.visible_diffuse = False
    bpy.context.scene.collection.objects.link(volume)
    return volume


def close_uvcs():
    """The model's UVCS is two open tubes with walls of no thickness, which cannot be seen end on. Add a rim and an inner wall."""
    gold = next(m for m in bpy.data.materials if m.name.startswith("matt-goldBumpBlinn"))
    y, z, width = next((float(q["y_m"]), float(q["z_m"]), float(q["width_y_m"])) for q in csv.DictReader(open(ROOT / "data/soho-model-parts.csv")) if q["part"] == "UVCS")
    a = np.linspace(0, 2*np.pi, 96, endpoint=False)
    ring = lambda radius, x: [(y + radius*np.cos(t), z + radius*np.sin(t), x) for t in a]
    corners = ring(width/2, 3.068) + ring(.185, 3.068) + ring(.185, 2.3)
    n = len(a)
    faces = [(i, (i + 1) % n, n + (i + 1) % n, n + i) for i in range(n)] + [tuple(range(2*n, 3*n))]
    mesh = bpy.data.meshes.new("rim")
    mesh.from_pydata(corners, [], faces)
    mesh.materials.append(gold)
    bpy.context.scene.collection.objects.link(bpy.data.objects.new("rim", mesh))


def drop_rear(obj):
    """Remove the rear section and the solar panels."""
    import bmesh
    b = bmesh.new()
    b.from_mesh(obj.data)
    bmesh.ops.delete(b, geom=[f for f in b.faces if max(v.co.z for v in f.verts) < REAR], context="FACES")
    b.to_mesh(obj.data)
    b.free()


def render(name):
    toward, up, middle, (width, height), scale = VIEWS[name]
    scene = bpy.context.scene
    back, up = Vector(toward).normalized(), Vector(up)
    right = up.cross(back).normalized()
    turn = Matrix((right, back.cross(right), back)).transposed()
    camera = bpy.data.objects.new(name, bpy.data.cameras.new(name))
    camera.data.type, camera.data.ortho_scale = "ORTHO", max(width, height)
    camera.matrix_world = Matrix.Translation(Vector(middle) + back*30) @ turn.to_4x4()
    scene.collection.objects.link(camera)
    scene.camera = camera
    light = bpy.data.objects.new("key", bpy.data.lights.new("key", "SUN"))
    light.data.energy, light.data.angle = 2.6, .15
    light.matrix_world = (turn @ Vector((-.45, .65, .75))).to_track_quat("Z", "Y").to_matrix().to_4x4()
    scene.collection.objects.link(light)
    r = scene.render
    r.resolution_x, r.resolution_y, r.film_transparent = round(width*scale), round(height*scale), True
    r.image_settings.file_format, r.image_settings.color_mode, r.image_settings.quality = "WEBP", "RGBA", 88
    r.filepath = str(ROOT / ("assets/soho-%s.webp" % name))
    bpy.ops.render.render(write_still=True)
    bpy.data.objects.remove(light)


def main():
    obj = load()
    if "measure" in sys.argv:
        measure(obj)
        save_mesh(obj)
        return
    paint(obj)
    scene = bpy.context.scene
    scene.render.engine = "CYCLES"
    scene.cycles.samples, scene.cycles.use_denoising, scene.cycles.seed = 128, True, 0
    scene.view_settings.view_transform = "Standard"
    scene.world = bpy.data.worlds.new("sky")
    scene.world.use_nodes = True
    scene.world.node_tree.nodes["Background"].inputs[0].default_value = (1, 1, 1, 1)
    scene.world.node_tree.nodes["Background"].inputs[1].default_value = .75
    close_uvcs()
    mark_areas()
    volume = add_volume()
    render("side")
    bpy.data.objects.remove(volume)
    drop_rear(obj)
    render("front")


if __name__ == "__main__":
    try:
        main()
    except Exception as e:
        print("FAILED:", repr(e))
        raise SystemExit(1) from e
