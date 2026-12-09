#include <cstdio>
#include <fstream>
#include <stdexcept>

#include "core/fluid_state.hpp"
#include "core/io/mesh_export.hpp"
#include "core/io/ply.hpp"
#include "core/io/recording.hpp"
#include "core/surface/surface_mesh.hpp"
#include "core/visualization.hpp"

namespace sfs {
namespace {

constexpr Real solidInsetInCells = 0.05;

std::filesystem::path framePath(const std::filesystem::path& directory, const char* kind,
                                Index frame) {
    char name[32];
    std::snprintf(name, sizeof name, "frame_%05lld.ply", static_cast<long long>(frame));
    return directory / kind / name;
}

void writeManifest(const std::filesystem::path& path, const RecordingReader& recording,
                   const MacGrid& grid, bool hasParticles, bool smoothSurface, bool movingSolids) {
    const Vec3 low = grid.origin();
    const Vec3 high = low + grid.cellSize() * grid.resolution().cast<Real>();
    std::ofstream manifest(path);
    if (!manifest) throw std::runtime_error("cannot write " + path.string());

    manifest << "{\n"
             << "  \"format\": \"sfs-meshes\",\n"
             << "  \"version\": 1,\n"
             << "  \"framesPerSecond\": " << recording.framesPerSecond() << ",\n"
             << "  \"frameCount\": " << recording.frameCount() << ",\n"
             << "  \"cellSize\": " << grid.cellSize() << ",\n"
             << "  \"domainMin\": [" << low[0] << ", " << low[1] << ", " << low[2] << "],\n"
             << "  \"domainMax\": [" << high[0] << ", " << high[1] << ", " << high[2] << "],\n"
             << "  \"solid\": \"solid.ply\",\n"
             << "  \"liquidPattern\": \"liquid/frame_%05d.ply\",\n"
             << "  \"smoothSurface\": " << (smoothSurface ? "true" : "false") << ",\n"
             << "  \"particlesPattern\": "
             << (hasParticles ? "\"particles/frame_%05d.ply\"" : "null") << ",\n"
             << "  \"solidPattern\": "
             << (movingSolids ? "\"solid/frame_%05d.ply\"" : "null") << "\n"
             << "}\n";
}

}

void exportMeshes(const std::filesystem::path& recordingDirectory,
                  const std::filesystem::path& outputDirectory, bool smoothSurface,
                  const std::function<void(Index written, Index total)>& onFrame) {
    const RecordingReader recording(recordingDirectory);
    std::filesystem::create_directories(outputDirectory / "liquid");

    FluidState state;
    bool hasParticles = false;
    bool movingSolids = recording.hasMovingObjects();
    if (movingSolids)
        std::filesystem::create_directories(outputDirectory / "solid");


    for (Index frame = 0; frame < recording.frameCount(); ++frame) {
        recording.load(frame, state);
        const Real inset = solidInsetInCells * state.grid.cellSize();
        if (frame == 0) {
            writePly(outputDirectory / "solid.ply", solidSurfaceMesh(state, inset));
            hasParticles = state.particles.size() > 0;
            if (hasParticles) std::filesystem::create_directories(outputDirectory / "particles");
        }

        if (movingSolids)
            writePly(framePath(outputDirectory,"solid", frame), solidSurfaceMesh(state, inset));

        writePly(framePath(outputDirectory, "liquid", frame),
                 liquidSurfaceMesh(state, smoothSurface));
        if (hasParticles)
            writePly(framePath(outputDirectory, "particles", frame), state.particles.positions,
                     streamFunctionColors(state));
        if (onFrame) onFrame(frame + 1, recording.frameCount());
    }

    writeManifest(outputDirectory / "meshes.json", recording, state.grid, hasParticles,
                  smoothSurface, movingSolids);
}

}
