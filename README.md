# Stream Function Solver

Implementation of *A Stream Function Solver for Liquid Simulations* (R. Ando, N. Thuerey,
C. Wojtan, ACM TOG 34(4), SIGGRAPH 2015) for the Physically-Based Simulation course. 

## Requirements

- CMake ≥ 3.25 and [Ninja](https://ninja-build.org/)
- A C++20 compiler. Tested so far: Apple Clang 17 and Homebrew LLVM Clang 23 on macOS (arm64).
- Git and an internet connection for the first configure: all dependencies are downloaded
  automatically.
- [Git LFS](https://git-lfs.com) before cloning or pulling (`brew install git-lfs`, then
  `git lfs install` once): the meshes of the scenes with objects, such as the couch, are stored
  with it. Without it, Git checks out small text placeholders and those scenes fail to load. In a
  clone made without it, run `git lfs pull` afterwards.
- **Linux**: GLFW needs the X11 and OpenGL development packages, e.g. on Ubuntu
  `sudo apt install xorg-dev libgl-dev`.
- **Windows**: run CMake from a *Developer PowerShell* so that Ninja finds MSVC.
- Optional, for rendering videos: [Blender](https://www.blender.org) ≥ 4.2 and
  [ffmpeg](https://ffmpeg.org) (on macOS: `brew install --cask blender` and `brew install ffmpeg`).

## Build, test, run

```sh
cmake --preset relwithdebinfo          # configure
cmake --build --preset relwithdebinfo  # build everything
ctest --preset relwithdebinfo          # run the unit tests
./build/relwithdebinfo/bin/sfs_app     # start the viewer
```

| Preset           | Use it for                                                              |
|------------------|-------------------------------------------------------------------------|
| `debug`          | stepping through code in a debugger (Eigen is *very* slow without optimization) |
| `relwithdebinfo` | day-to-day development: optimized, but still debuggable                 |
| `release`        | final simulation runs and timings                                       |
| `asan`           | hunting memory errors and undefined behaviour (Address + UB sanitizers) |

Each preset builds into `build/<preset>/` with its own copy of the dependencies. VS Code (CMake
Tools extension) and CLion detect the presets automatically, and `compile_commands.json` is
generated for clangd.

### Sanitizers on macOS

On macOS 26, AddressSanitizer from Xcode's Apple Clang 17 hangs at startup, even for an empty
program. Use Homebrew's LLVM (`brew install llvm`) for the C++ code instead, with a personal
preset in `CMakeUserPresets.json` (git-ignored, because the paths are machine-specific):

```json
{
    "version": 6,
    "configurePresets": [{
        "name": "asan-llvm",
        "inherits": "asan",
        "cacheVariables": {
            "CMAKE_C_COMPILER": "/usr/bin/clang",
            "CMAKE_CXX_COMPILER": "/opt/homebrew/opt/llvm/bin/clang++"
        }
    }],
    "buildPresets": [{ "name": "asan-llvm", "configurePreset": "asan-llvm" }],
    "testPresets": [{ "name": "asan-llvm", "configurePreset": "asan-llvm" }]
}
```

The C compiler stays Apple Clang: GLFW's Objective-C code built with LLVM 23 doesn't link with
Apple's linker. Only our own C++ targets are instrumented anyway.

## Recording and rendering

Tick **Record** in the viewer's panel to save the run, 30 frames per simulated second, to
`output/recordings/<scene>_<date>-<time>/` (relative to the directory the viewer was started
from). The **Recordings** section of the panel replays them, and so does
`sfs_app --replay RECORDING_DIRECTORY`.

Long or large runs can be recorded without the viewer, into the same directory:

```sh
cd build/relwithdebinfo/bin
./sfs_run --scene closed-tank --resolution 32 --transport flip --projector stream-function --time 6
```

`sfs_run --help` lists the options: the scene, the resolution (cells per unit length), the
transport, the projector, `--time` to stop at a simulated time and `--max-dt`. It prints one line
per recorded frame, with the time step, the solver iterations, the change in liquid volume and
the time left. It stops when fewer than 5 GB are left on the disk; Ctrl-C finishes the current
frame and stops.

Rendering a recording takes two steps: `sfs_export` turns every frame into meshes (marching cubes
on the level sets, saved as PLY files), and a Blender script renders them in the style of the
paper's figures:

```sh
BLENDER=/Your/Path/To/Blender
./build/relwithdebinfo/bin/sfs_export RECORDING_DIRECTORY
$BLENDER -b -P scripts/render.py -- RECORDING_DIRECTORY/meshes
```

For recordings with FLIP particles, `sfs_export` rebuilds the liquid surface from the particles
on a grid twice as fine as the simulation's (Zhu and Bridson 2005): the simulated level set has
cell-sized lumps that flicker from frame to frame and breaks thin streams into pieces.
`sfs_export RECORDING_DIRECTORY --raw` meshes the simulated level set as it is.

The `renders` folder gets one PNG per frame and, if ffmpeg is on the `PATH`, `video.mp4`. Options
of `render.py` go after the `--`:

| Option                             | Default                       | Notes                                                    |
|------------------------------------|-------------------------------|----------------------------------------------------------|
| `--view surface\|particles\|split` | `surface`                     | `particles` draws the FLIP particles coloured by the stream function (normalized per frame, as in the paper); `split` draws them in the half of the domain with the smaller x and the liquid surface in the other half, like Figure 1 of the paper. Both need a recording made with FLIP |
| `--liquid water\|opaque`           | `water` with Cycles, `opaque` with Eevee | `water` is clear and refracts the container, with a light blue tint that grows with depth, lit mostly by a sharp sun (caustics show on the walls behind splashes, not under calm water); it needs Cycles and 256 samples or more. `opaque` is the glossy blue of the paper's figures |
| `--engine eevee\|cycles`           | `eevee`                       | Eevee rasterizes, about a second per 1280x720 frame; Cycles path traces (slower, and its first run compiles the GPU kernels for about a minute) |
| `--resolution W H`                 | `1280 720`                    | `--resolution 640 360 --samples 16` gives a quick preview |
| `--samples N`                      | `64`                          |                                                          |
| `--frames FIRST LAST`              | all frames                    |                                                          |
| `--zoom Z`                         | `1.1`                         | the camera frames the container (the whole domain if there is none); above 1 moves it closer |
| `--output DIRECTORY`               | `RECORDING_DIRECTORY/renders` | `renders-particles` and `renders-split` for the other views |

Colours, camera and lights are constants at the top of `scripts/render.py`.

## Dependencies

| Library                                              | Version  | Used for                                                     |
|------------------------------------------------------|----------|--------------------------------------------------------------|
| [Eigen](https://eigen.tuxfamily.org)                 | 5.0.1    | vectors and matrices, sparse matrices and solvers (CG, ...)  |
| [oneTBB](https://github.com/uxlfoundation/oneTBB)    | 2023.1.0 | multithreading (linked into `sfs::core`, not used yet)       |
| [Polyscope](https://polyscope.run)                   | 2.6.1    | viewer for particles, grids and meshes; bundles ImGui, GLFW, glm |
| [GoogleTest](https://github.com/google/googletest)   | 1.18.0   | unit tests                                                   |

Polyscope brings its own ImGui: any `ImGui::` call in `Viewer::drawGui()` shows up in the
viewer's side panel. For 2D simulations there are `registerPointCloud2D`, `registerCurveNetwork2D`
and the `polyscope::view::setNavigateStyle(polyscope::NavigateStyle::Planar)` camera.

To upgrade a dependency, change its tag (and `URL_HASH`, where there is one) in
`cmake/Dependencies.cmake`.

## CMake options

| Option                   | Default | Description                                                   |
|--------------------------|---------|---------------------------------------------------------------|
| `SFS_BUILD_APP`          | `ON`    | build the viewer; turn off on machines without OpenGL         |
| `SFS_BUILD_TESTS`        | `ON`    | build the unit tests                                          |
| `SFS_WARNINGS_AS_ERRORS` | `OFF`   | treat compiler warnings as errors                             |
| `SFS_ENABLE_SANITIZERS`  | `OFF`   | AddressSanitizer + UndefinedBehaviorSanitizer (set by `asan`) |

## Code style

Formatting is defined in `.clang-format` (Google-based, 4-space indent, 100 columns); run
`clang-format -i <files>` before committing. Naming used so far: `PascalCase` for types,
`camelCase` for functions and variables, an `m_` prefix for private members (`m_time`), and
everything inside `namespace sfs`.

