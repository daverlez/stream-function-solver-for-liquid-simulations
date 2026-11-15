#include <cstdio>
#include <fstream>
#include <stdexcept>

#include "core/fluid_state.hpp"
#include "core/io/mesh_export.hpp"
#include "core/io/ply.hpp"
#include "core/io/recording.hpp"
#include "core/surface/surface_mesh.hpp"

namespace sfs {
namespace {

constexpr Real solidInsetInCells = 0.05;

std::filesystem::path liquidPath(const std::filesystem::path& directory, Index frame) {
    char name[32];
    std::snprintf(name, sizeof name, "frame_%05lld.ply", static_cast<long long>(frame));
    return directory / "liquid" / name;
}

void writeManifest(const std::filesystem::path& path, const RecordingReader& recording,
                   const MacGrid& grid) {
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
             << "  \"liquidPattern\": \"liquid/frame_%05d.ply\"\n"
             << "}\n";
}

}

void exportMeshes(const std::filesystem::path& recordingDirectory,
                  const std::filesystem::path& outputDirectory,
                  const std::function<void(Index written, Index total)>& onFrame) {
    const RecordingReader recording(recordingDirectory);
    std::filesystem::create_directories(outputDirectory / "liquid");

    FluidState state;
    for (Index frame = 0; frame < recording.frameCount(); ++frame) {
        recording.load(frame, state);
        if (frame == 0) {
            const Real inset = solidInsetInCells * state.grid.cellSize();
            writePly(outputDirectory / "solid.ply", solidSurfaceMesh(state, inset));
        }
        writePly(liquidPath(outputDirectory, frame), liquidSurfaceMesh(state));
        if (onFrame) onFrame(frame + 1, recording.frameCount());
    }

    writeManifest(outputDirectory / "meshes.json", recording, state.grid);
}

}
