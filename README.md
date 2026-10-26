# Stream Function Solver

Implementation of *A Stream Function Solver for Liquid Simulations* (R. Ando, N. Thuerey,
C. Wojtan, ACM TOG 34(4), SIGGRAPH 2015) for the Physically-Based Simulation course.

## Requirements

- CMake ≥ 3.25 and [Ninja](https://ninja-build.org/)
- A C++20 compiler. Tested so far: Apple Clang 17 and Homebrew LLVM Clang 23 on macOS (arm64).
- Git and an internet connection for the first configure: all dependencies are downloaded
  automatically.
- **Linux**: GLFW needs the X11 and OpenGL development packages, e.g. on Ubuntu
  `sudo apt install xorg-dev libgl-dev`.
- **Windows**: run CMake from a *Developer PowerShell* so that Ninja finds MSVC.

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

test commit
