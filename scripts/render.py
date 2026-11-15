"""
Renders the meshes written by sfs_export in the style of the figures of Ando et al. 2015: a blue,
glossy liquid in a cut-away grey container, on a white background with soft shadows.

    blender -b -P scripts/render.py -- MESHES_DIRECTORY [--output DIRECTORY]
        [--engine {eevee,cycles}] [--resolution WIDTH HEIGHT] [--samples N] [--frames FIRST LAST]

On macOS, `blender` is /Applications/Blender.app/Contents/MacOS/Blender. Needs Blender 4.2 or
newer. Writes one PNG per frame to DIRECTORY (default: the renders folder next to
MESHES_DIRECTORY) and, if ffmpeg is on the PATH, encodes them into DIRECTORY/video.mp4.

Eevee (the default) rasterizes and takes about a second per 1280x720 frame on a laptop GPU;
Cycles path traces the same scene, much slower but with physically based light transport.
"""

import argparse
import json
import math
import shutil
import subprocess
import sys
from pathlib import Path

import bpy
from mathutils import Vector

LIQUID_COLOR = (0.01, 0.07, 0.26, 1.0)
LIQUID_ROUGHNESS = 0.15
CONTAINER_COLOR = (0.5, 0.5, 0.5, 1.0)
CONTAINER_ROUGHNESS = 0.6
GROUND_COLOR = (0.8, 0.8, 0.8, 1.0)
GROUND_ROUGHNESS = 0.9
SMOOTHING_ANGLE = math.radians(50)

CAMERA_AZIMUTH = math.radians(20)
CAMERA_ELEVATION = math.radians(25)
CAMERA_LENS = 40
CAMERA_ZOOM = 1.1

SUN_DIRECTION = Vector((-0.5, -0.6, 1.0)).normalized()
SUN_STRENGTH = 3.0
SUN_ANGLE = math.radians(12)

GPU_BACKENDS = ("OPTIX", "CUDA", "HIP", "METAL", "ONEAPI")


def parse_arguments():
    argv = sys.argv[sys.argv.index("--") + 1:] if "--" in sys.argv else []
    parser = argparse.ArgumentParser(prog="blender -b -P scripts/render.py --")
    parser.add_argument("meshes", type=Path, help="directory written by sfs_export")
    parser.add_argument("--output", type=Path, help="where the PNGs and the video go")
    parser.add_argument("--engine", choices=("eevee", "cycles"), default="eevee")
    parser.add_argument("--resolution", type=int, nargs=2, default=(1280, 720),
                        metavar=("WIDTH", "HEIGHT"))
    parser.add_argument("--samples", type=int, default=64)
    parser.add_argument("--frames", type=int, nargs=2, metavar=("FIRST", "LAST"))
    return parser.parse_args(argv)


def to_blender(point):
    return Vector((point[0], -point[2], point[1]))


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


def vertex_count(ply_path):
    with open(ply_path, "rb") as ply:
        for line in ply:
            if line.startswith(b"element vertex"):
                return int(line.split()[2])
            if line.startswith(b"end_header"):
                break
    return 0


def import_mesh(path, name, material):
    if vertex_count(path) == 0:
        return None
    bpy.ops.object.select_all(action="DESELECT")
    bpy.ops.wm.ply_import(filepath=str(path), forward_axis="NEGATIVE_Z", up_axis="Y")
    mesh_object = bpy.context.selected_objects[0]
    mesh_object.name = name
    mesh_object.data.materials.append(material)
    mesh_object.data.shade_smooth()
    mesh_object.data.set_sharp_from_angle(angle=SMOOTHING_ANGLE)
    return mesh_object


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
        print(f"Cycles renders on {use_gpu_if_available(scene)}", flush=True)


def setup_world(scene):
    world = bpy.data.worlds.new("Studio")
    background = node_tree(world).nodes["Background"]
    background.inputs["Color"].default_value = (1, 1, 1, 1)
    background.inputs["Strength"].default_value = 1.0
    scene.world = world


def setup_stage(scene, low, high):
    center = (low + high) / 2
    size = (high - low).length

    bpy.ops.mesh.primitive_plane_add(size=50 * size, location=(center.x, center.y, low.z))
    ground = make_material("Ground", GROUND_COLOR, GROUND_ROUGHNESS)
    bpy.context.object.data.materials.append(ground)

    light_data = bpy.data.lights.new("Key", "SUN")
    light_data.energy = SUN_STRENGTH
    light_data.angle = SUN_ANGLE
    light = bpy.data.objects.new("Key", light_data)
    light.rotation_euler = (-SUN_DIRECTION).to_track_quat("-Z", "Y").to_euler()
    scene.collection.objects.link(light)

    camera_data = bpy.data.cameras.new("Camera")
    camera_data.lens = CAMERA_LENS
    camera = bpy.data.objects.new("Camera", camera_data)
    direction = Vector((math.sin(CAMERA_AZIMUTH) * math.cos(CAMERA_ELEVATION),
                        -math.cos(CAMERA_AZIMUTH) * math.cos(CAMERA_ELEVATION),
                        math.sin(CAMERA_ELEVATION)))
    aspect = scene.render.resolution_y / scene.render.resolution_x
    half_fov = math.atan(camera_data.sensor_width / 2 / camera_data.lens * min(1, aspect))
    camera.location = center + direction * (0.5 * size / math.sin(half_fov) / CAMERA_ZOOM)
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
    output = args.output or args.meshes.parent / "renders"
    output.mkdir(parents=True, exist_ok=True)

    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    setup_render(scene, args)
    setup_world(scene)
    corners = [to_blender(manifest["domainMin"]), to_blender(manifest["domainMax"])]
    setup_stage(scene, Vector(map(min, *corners)), Vector(map(max, *corners)))

    container_material = make_cutaway(
        make_material("Container", CONTAINER_COLOR, CONTAINER_ROUGHNESS))
    container = import_mesh(args.meshes / manifest["solid"], "Container", container_material)
    if container:
        container.visible_shadow = False
        container.visible_diffuse = False
        container.visible_glossy = False
        container.visible_transmission = False
    liquid_material = make_material("Liquid", LIQUID_COLOR, LIQUID_ROUGHNESS)

    for frame in range(first, last + 1):
        liquid_path = args.meshes / (manifest["liquidPattern"] % frame)
        liquid = import_mesh(liquid_path, "Liquid", liquid_material)
        scene.render.filepath = str(output / f"frame_{frame:05d}.png")
        bpy.ops.render.render(write_still=True)
        if liquid:
            remove(liquid)
        print(f"rendered frame {frame} ({frame - first + 1} / {last - first + 1})", flush=True)

    encode_video(output, first, last - first + 1, manifest["framesPerSecond"] or 30)


main()
