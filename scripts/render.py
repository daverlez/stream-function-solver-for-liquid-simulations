"""
Renders the meshes written by sfs_export: the liquid in a cut-away grey container, on a white
background with soft shadows.

    blender -b -P scripts/render.py -- MESHES_DIRECTORY [--output DIRECTORY]
        [--view {surface,particles,split}] [--liquid {water,opaque}] [--engine {eevee,cycles}]
        [--resolution WIDTH HEIGHT] [--samples N] [--frames FIRST LAST] [--zoom Z]

The camera frames the container: its bounding box, seen from the same direction in every scene,
fills the image (the whole domain if there is no container). --zoom moves the camera closer (above
1) or further (below 1).

--liquid picks the look of the liquid surface: clear water that refracts the container, with a
slight blue tint that grows with depth, or an opaque glossy blue as in the figures of Ando et al.
2015. Water only looks right with Cycles, so it is the default with Cycles and opaque is the
default with Eevee. With water, the sun is sharper and the white background lights the scene only
dimly (the camera still sees it white, also through the water), so that the sun dominates: its
caustics show where it shines through splashes onto the walls, but under calm water they need far
more samples than path tracing can afford and average out to a flat shade.

Rigid bodies (recordings of scenes with moving objects) are drawn from their own meshes, moved to
their pose in each frame, in a matte fabric colour; those that never move, like a scripted ramp at
rest, in the grey of the container.

--view picks what is drawn: the liquid surface (default), the FLIP particles as small spheres
coloured by the stream function, or both as in the paper's Figure 1, the particles in the half of
the domain with the smaller x (on the left of the image) and the surface in the other half. The
last two need a recording with particles.

On macOS, `blender` is /Applications/Blender.app/Contents/MacOS/Blender. Needs Blender 4.2 or
newer. Writes one PNG per frame to DIRECTORY (default: the renders folder next to
MESHES_DIRECTORY) and, if ffmpeg is on the PATH, encodes them into DIRECTORY/video.mp4.

Eevee (the default) rasterizes and takes about a second per 1280x720 frame on a laptop GPU;
Cycles path traces the same scene, much slower but with physically based light transport.
"""

import argparse
import bmesh
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import bpy
from mathutils import Matrix, Vector

LIQUID_COLOR = (0.01, 0.07, 0.26, 1.0)
LIQUID_ROUGHNESS = 0.15
WATER_IOR = 1.333
WATER_ROUGHNESS = 0.02
WATER_TINT = (0.7, 0.9, 1.0, 1.0)
WATER_ABSORPTION = 1.0
CONTAINER_COLOR = (0.5, 0.5, 0.5, 1.0)
CONTAINER_ROUGHNESS = 0.6
BODY_COLOR = (0.45, 0.13, 0.07, 1.0)
BODY_ROUGHNESS = 0.8
GROUND_COLOR = (0.8, 0.8, 0.8, 1.0)
GROUND_ROUGHNESS = 0.9
SMOOTHING_ANGLE = math.radians(50)
PARTICLE_RADIUS_IN_CELLS = 0.2
PARTICLE_ROUGHNESS = 0.5
SPLIT_POSITION = 0.5

CAMERA_AZIMUTH = math.radians(20)
CAMERA_ELEVATION = math.radians(25)
CAMERA_LENS = 40
CAMERA_ZOOM = 1.1

SUN_DIRECTION = Vector((-0.5, -0.6, 1.0)).normalized()
SUN_STRENGTH = 3.0
SUN_ANGLE = math.radians(12)
WATER_SUN_ANGLE = math.radians(3)
WATER_SUN_STRENGTH = 4.0
WATER_AMBIENT = 0.3

GPU_BACKENDS = ("OPTIX", "CUDA", "HIP", "METAL", "ONEAPI")
CYCLES_BOUNCES = {"max_bounces": 32, "diffuse_bounces": 4, "glossy_bounces": 8,
                  "transmission_bounces": 24, "volume_bounces": 2,
                  "transparent_max_bounces": 16}


def parse_arguments():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    parser = argparse.ArgumentParser(prog="blender -b -P scripts/render.py --")
    parser.add_argument("meshes", type=Path, help="directory written by sfs_export")
    parser.add_argument("--output", type=Path, help="where the PNGs and the video go")
    parser.add_argument("--view", choices=("surface", "particles", "split"), default="surface")
    parser.add_argument("--liquid", choices=("water", "opaque"))
    parser.add_argument("--engine", choices=("eevee", "cycles"), default="eevee")
    parser.add_argument("--resolution", type=int, nargs=2, default=(1280, 720),
                        metavar=("WIDTH", "HEIGHT"))
    parser.add_argument("--samples", type=int, default=64)
    parser.add_argument("--frames", type=int, nargs=2, metavar=("FIRST", "LAST"))
    parser.add_argument("--zoom", type=float, default=CAMERA_ZOOM)
    args = parser.parse_args(argv)
    if args.liquid is None:
        args.liquid = "water" if args.engine == "cycles" else "opaque"
    return args


def to_blender(point):
    return Vector((point[0], -point[2], point[1]))


TO_BLENDER = Matrix(((1, 0, 0), (0, 0, -1), (0, 1, 0)))


def read_poses(path):
    poses = []
    for line in path.read_text().splitlines():
        numbers = [float(value) for value in line.split()]
        poses.append([numbers[i:i + 12] for i in range(0, len(numbers), 12)])
    return poses


def pose_matrix(pose):
    rotation = Matrix([pose[3:6], pose[6:9], pose[9:12]])
    return (Matrix.Translation(TO_BLENDER @ Vector(pose[:3])) @
            (TO_BLENDER @ rotation @ TO_BLENDER.transposed()).to_4x4())


def node_tree(datablock):
    if datablock.node_tree is None:
        datablock.use_nodes = True
    return datablock.node_tree


def make_material(name, color, roughness):
    material = bpy.data.materials.new(name)
    bsdf = node_tree(material).nodes["Principled BSDF"]
    bsdf.inputs["Base Color"].default_value = color
    bsdf.inputs["Roughness"].default_value = roughness
    return material


def make_water_material():
    material = make_material("Water", (1, 1, 1, 1), WATER_ROUGHNESS)
    nodes = material.node_tree.nodes
    bsdf = nodes["Principled BSDF"]
    bsdf.inputs["Transmission Weight"].default_value = 1.0
    bsdf.inputs["IOR"].default_value = WATER_IOR
    absorption = nodes.new("ShaderNodeVolumeAbsorption")
    absorption.inputs["Color"].default_value = WATER_TINT
    absorption.inputs["Density"].default_value = WATER_ABSORPTION
    material.node_tree.links.new(absorption.outputs["Volume"],
                                 nodes["Material Output"].inputs["Volume"])
    return material


def make_cutaway(material):
    nodes = material.node_tree.nodes
    links = material.node_tree.links
    geometry = nodes.new("ShaderNodeNewGeometry")
    transparent = nodes.new("ShaderNodeBsdfTransparent")
    mix = nodes.new("ShaderNodeMixShader")
    links.new(geometry.outputs["Backfacing"], mix.inputs["Fac"])
    links.new(nodes["Principled BSDF"].outputs["BSDF"], mix.inputs[1])
    links.new(transparent.outputs["BSDF"], mix.inputs[2])
    links.new(mix.outputs["Shader"], nodes["Material Output"].inputs["Surface"])
    return material


def make_particle_material():
    material = make_material("Particles", (1, 1, 1, 1), PARTICLE_ROUGHNESS)
    nodes = material.node_tree.nodes
    color = nodes.new("ShaderNodeAttribute")
    color.attribute_name = "Col"
    base_color = nodes["Principled BSDF"].inputs["Base Color"]
    material.node_tree.links.new(color.outputs["Color"], base_color)
    return material


def make_particle_nodes(material, radius, keep_below_x):
    tree = bpy.data.node_groups.new("Particles", "GeometryNodeTree")
    tree.interface.new_socket("Geometry", in_out="INPUT", socket_type="NodeSocketGeometry")
    tree.interface.new_socket("Geometry", in_out="OUTPUT", socket_type="NodeSocketGeometry")
    nodes, links = tree.nodes, tree.links
    geometry = nodes.new("NodeGroupInput").outputs[0]

    if keep_below_x is not None:
        position = nodes.new("GeometryNodeInputPosition")
        separate = nodes.new("ShaderNodeSeparateXYZ")
        beyond = nodes.new("ShaderNodeMath")
        beyond.operation = "GREATER_THAN"
        beyond.inputs[1].default_value = keep_below_x
        delete = nodes.new("GeometryNodeDeleteGeometry")
        links.new(position.outputs["Position"], separate.inputs["Vector"])
        links.new(separate.outputs["X"], beyond.inputs[0])
        links.new(geometry, delete.inputs["Geometry"])
        links.new(beyond.outputs["Value"], delete.inputs["Selection"])
        geometry = delete.outputs["Geometry"]

    to_points = nodes.new("GeometryNodeMeshToPoints")
    to_points.inputs["Radius"].default_value = radius
    set_material = nodes.new("GeometryNodeSetMaterial")
    set_material.inputs["Material"].default_value = material
    links.new(geometry, to_points.inputs["Mesh"])
    links.new(to_points.outputs["Points"], set_material.inputs["Geometry"])
    links.new(set_material.outputs["Geometry"], nodes.new("NodeGroupOutput").inputs[0])
    return tree


def vertex_count(ply_path):
    with open(ply_path, "rb") as ply:
        for line in ply:
            if line.startswith(b"element vertex"):
                return int(line.split()[2])
            if line.startswith(b"end_header"):
                break
    return 0


def import_ply(path, name):
    if vertex_count(path) == 0:
        return None
    bpy.ops.object.select_all(action="DESELECT")
    bpy.ops.wm.ply_import(filepath=str(path), forward_axis="NEGATIVE_Z", up_axis="Y")
    mesh_object = bpy.context.selected_objects[0]
    mesh_object.name = name
    return mesh_object


def cut_below(mesh_object, x):
    mesh = bmesh.new()
    mesh.from_mesh(mesh_object.data)
    bmesh.ops.bisect_plane(mesh, geom=mesh.verts[:] + mesh.edges[:] + mesh.faces[:],
                           plane_co=(x, 0, 0), plane_no=(1, 0, 0), clear_inner=True)
    mesh.to_mesh(mesh_object.data)
    mesh.free()


def import_mesh(path, name, material, keep_from_x=None):
    mesh_object = import_ply(path, name)
    if mesh_object is None:
        return None
    if keep_from_x is not None:
        cut_below(mesh_object, keep_from_x)
    mesh_object.data.materials.append(material)
    mesh_object.data.shade_smooth()
    mesh_object.data.set_sharp_from_angle(angle=SMOOTHING_ANGLE)
    return mesh_object


def import_particles(path, nodes):
    particles = import_ply(path, "Particles")
    if particles is not None:
        particles.modifiers.new("Spheres", "NODES").node_group = nodes
    return particles


def remove(mesh_object):
    mesh = mesh_object.data
    bpy.data.objects.remove(mesh_object)
    bpy.data.meshes.remove(mesh)


def use_gpu_if_available(scene):
    preferences = bpy.context.preferences.addons["cycles"].preferences
    for backend in GPU_BACKENDS:
        try:
            preferences.compute_device_type = backend
        except TypeError:
            continue
        preferences.get_devices()
        devices = [device for device in preferences.devices if device.type == backend]
        if devices:
            for device in devices:
                device.use = True
            scene.cycles.device = "GPU"
            return backend
    scene.cycles.device = "CPU"
    return "CPU"


def setup_render(scene, args):
    scene.render.resolution_x, scene.render.resolution_y = args.resolution
    scene.render.resolution_percentage = 100
    scene.render.image_settings.file_format = "PNG"
    scene.view_settings.view_transform = "Standard"
    if args.engine == "eevee":
        engines = bpy.types.RenderSettings.bl_rna.properties["engine"].enum_items.keys()
        scene.render.engine = "BLENDER_EEVEE_NEXT" if "BLENDER_EEVEE_NEXT" in engines \
            else "BLENDER_EEVEE"
        scene.eevee.taa_render_samples = args.samples
        scene.eevee.use_raytracing = True
    else:
        scene.render.engine = "CYCLES"
        scene.cycles.samples = args.samples
        scene.cycles.use_denoising = True
        for setting, bounces in CYCLES_BOUNCES.items():
            setattr(scene.cycles, setting, bounces)
        scene.cycles.caustics_reflective = True
        scene.cycles.caustics_refractive = True
        print(f"Cycles renders on {use_gpu_if_available(scene)}", flush=True)


def setup_world(scene, ambient):
    world = bpy.data.worlds.new("Studio")
    nodes = node_tree(world).nodes
    links = world.node_tree.links
    background = nodes["Background"]
    background.inputs["Color"].default_value = (1, 1, 1, 1)
    background.inputs["Strength"].default_value = 1.0
    scene.world = world
    if ambient == 1.0:
        return

    dim = nodes.new("ShaderNodeBackground")
    dim.inputs["Color"].default_value = (1, 1, 1, 1)
    dim.inputs["Strength"].default_value = ambient
    light_path = nodes.new("ShaderNodeLightPath")
    bounced = nodes.new("ShaderNodeMath")
    bounced.operation = "ADD"
    links.new(light_path.outputs["Diffuse Depth"], bounced.inputs[0])
    links.new(light_path.outputs["Glossy Depth"], bounced.inputs[1])
    straight = nodes.new("ShaderNodeMath")
    straight.operation = "LESS_THAN"
    straight.inputs[1].default_value = 0.5
    links.new(bounced.outputs["Value"], straight.inputs[0])
    seen = nodes.new("ShaderNodeMath")
    seen.operation = "MAXIMUM"
    through_water = nodes.new("ShaderNodeMath")
    through_water.operation = "MULTIPLY"
    links.new(light_path.outputs["Is Transmission Ray"], through_water.inputs[0])
    links.new(straight.outputs["Value"], through_water.inputs[1])
    links.new(light_path.outputs["Is Camera Ray"], seen.inputs[0])
    links.new(through_water.outputs["Value"], seen.inputs[1])
    mix = nodes.new("ShaderNodeMixShader")
    links.new(seen.outputs["Value"], mix.inputs["Fac"])
    links.new(dim.outputs["Background"], mix.inputs[1])
    links.new(background.outputs["Background"], mix.inputs[2])
    links.new(mix.outputs["Shader"], nodes["World Output"].inputs["Surface"])


def setup_stage(scene, low, high, sun_strength, sun_angle):
    center = (low + high) / 2
    size = (high - low).length

    bpy.ops.mesh.primitive_plane_add(size=50 * size, location=(center.x, center.y, low.z))
    ground = make_material("Ground", GROUND_COLOR, GROUND_ROUGHNESS)
    bpy.context.object.data.materials.append(ground)

    light_data = bpy.data.lights.new("Key", "SUN")
    light_data.energy = sun_strength
    light_data.angle = sun_angle
    light = bpy.data.objects.new("Key", light_data)
    light.rotation_euler = (-SUN_DIRECTION).to_track_quat("-Z", "Y").to_euler()
    scene.collection.objects.link(light)


def bounds(mesh_object):
    bpy.context.view_layer.update()
    corners = [mesh_object.matrix_world @ Vector(corner) for corner in mesh_object.bound_box]
    return Vector(map(min, *corners)), Vector(map(max, *corners))


def setup_camera(scene, low, high, zoom):
    center = (low + high) / 2
    size = (high - low).length
    camera_data = bpy.data.cameras.new("Camera")
    camera_data.lens = CAMERA_LENS
    camera = bpy.data.objects.new("Camera", camera_data)
    direction = Vector((math.sin(CAMERA_AZIMUTH) * math.cos(CAMERA_ELEVATION),
                        -math.cos(CAMERA_AZIMUTH) * math.cos(CAMERA_ELEVATION),
                        math.sin(CAMERA_ELEVATION)))
    aspect = scene.render.resolution_y / scene.render.resolution_x
    half_fov = math.atan(camera_data.sensor_width / 2 / camera_data.lens * min(1, aspect))
    camera.location = center + direction * (0.5 * size / math.sin(half_fov) / zoom)
    camera.rotation_euler = (-direction).to_track_quat("-Z", "Y").to_euler()
    scene.collection.objects.link(camera)
    scene.camera = camera


def encode_video(output, first, count, frames_per_second):
    ffmpeg = shutil.which("ffmpeg")
    if ffmpeg is None:
        print("ffmpeg not found on the PATH: no video written", flush=True)
        return
    video = output / "video.mp4"
    subprocess.run([ffmpeg, "-y", "-loglevel", "error",
                    "-framerate", str(frames_per_second),
                    "-start_number", str(first),
                    "-i", str(output / "frame_%05d.png"),
                    "-frames:v", str(count),
                    "-vf", "scale=trunc(iw/2)*2:trunc(ih/2)*2",
                    "-c:v", "libx264", "-pix_fmt", "yuv420p", str(video)], check=True)
    print(f"video written to {video}", flush=True)


def main():
    args = parse_arguments()
    manifest = json.loads((args.meshes / "meshes.json").read_text())
    frame_count = manifest["frameCount"]
    first, last = args.frames or (0, frame_count - 1)
    if not 0 <= first <= last < frame_count:
        sys.exit(f"frames must satisfy 0 <= FIRST <= LAST < {frame_count}")
    particles_pattern = manifest.get("particlesPattern")
    if args.view != "surface" and not particles_pattern:
        sys.exit(f"--view {args.view} needs a recording with FLIP particles")
    default_output = "renders" if args.view == "surface" else f"renders-{args.view}"
    output = args.output or args.meshes.parent / default_output
    output.mkdir(parents=True, exist_ok=True)

    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    setup_render(scene, args)
    water = args.liquid == "water"
    setup_world(scene, WATER_AMBIENT if water else 1.0)
    corners = [to_blender(manifest["domainMin"]), to_blender(manifest["domainMax"])]
    domain = Vector(map(min, *corners)), Vector(map(max, *corners))
    setup_stage(scene, *domain,
                WATER_SUN_STRENGTH if water else SUN_STRENGTH,
                WATER_SUN_ANGLE if water else SUN_ANGLE)
    low_x, high_x = manifest["domainMin"][0], manifest["domainMax"][0]
    split_x = low_x + SPLIT_POSITION * (high_x - low_x) if args.view == "split" else None

    container_material = make_cutaway(
        make_material("Container", CONTAINER_COLOR, CONTAINER_ROUGHNESS))

    def import_container(path):
        container = import_mesh(path, "Container", container_material)
        if container:
            container.visible_shadow = False
            container.visible_diffuse = False
            container.visible_glossy = water
            container.visible_transmission = water
        return container

    container = import_container(args.meshes / manifest["solid"])
    setup_camera(scene, *(bounds(container) if container else domain), args.zoom)

    body_material = make_material("Body", BODY_COLOR, BODY_ROUGHNESS)
    still_material = make_material("Still body", CONTAINER_COLOR, CONTAINER_ROUGHNESS)
    body_paths = manifest.get("bodies", [])
    poses = read_poses(args.meshes / manifest["bodyPoses"]) if body_paths else []
    bodies = []
    for index, path in enumerate(body_paths):
        still = all(pose[index] == poses[0][index] for pose in poses)
        body = import_mesh(args.meshes / path, f"Body {index}",
                           still_material if still else body_material)
        bodies.append((body, body.matrix_world.copy()) if body else None)
    liquid_material = make_water_material() if water else \
    make_material("Liquid", LIQUID_COLOR, LIQUID_ROUGHNESS)

    particle_nodes = None
    if args.view != "surface":
        radius = PARTICLE_RADIUS_IN_CELLS * manifest["cellSize"]
        particle_nodes = make_particle_nodes(make_particle_material(), radius, split_x)

    for frame in range(first, last + 1):
        shown = []
        for index, body in enumerate(bodies):
            if body and frame < len(poses):
                body[0].matrix_world = pose_matrix(poses[frame][index]) @ body[1]
        if args.view != "particles":
            liquid_path = args.meshes / (manifest["liquidPattern"] % frame)
            shown.append(import_mesh(liquid_path, "Liquid", liquid_material, split_x))
        if particle_nodes:
            particles_path = args.meshes / (particles_pattern % frame)
            shown.append(import_particles(particles_path, particle_nodes))
        scene.render.filepath = str(output / f"frame_{frame:05d}.png")
        bpy.ops.render.render(write_still=True)
        for mesh_object in shown:
            if mesh_object:
                remove(mesh_object)
        print(f"rendered frame {frame} ({frame - first + 1} / {last - first + 1})", flush=True)

    encode_video(output, first, last - first + 1, manifest["framesPerSecond"] or 30)


main()
