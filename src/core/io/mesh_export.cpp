#include <cstdio>
#include <deque>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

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
                   const MacGrid& grid, bool hasParticles, bool smoothSurface, int bodyCount) {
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
             << "  \"bodies\": [";
    for (int body = 0; body < bodyCount; ++body)
        manifest << (body == 0 ? "" : ", ") << "\"bodies/body_" << body << ".ply\"";
    manifest << "],\n"
             << "  \"bodyPoses\": " << (bodyCount > 0 ? "\"bodies/poses.txt\"" : "null") << "\n"
             << "}\n";
}

}

void exportMeshes(const std::filesystem::path& recordingDirectory,
                  const std::filesystem::path& outputDirectory, bool smoothSurface,
                  const std::function<void(Index written, Index total)>& onFrame) {
    const RecordingReader recording(recordingDirectory);
    std::filesystem::create_directories(outputDirectory / "liquid");

    FluidState solids;
    applyFrame(readFrame(recordingDirectory / "static.sfsf"), solids);
    writePly(outputDirectory / "solid.ply",
             solidSurfaceMesh(solids, solidInsetInCells * solids.grid.cellSize()));

    int bodyCount = 0;
    const std::filesystem::path bodies = recordingDirectory / "bodies";
    if (std::filesystem::exists(bodies / "poses.txt")) {
        std::filesystem::create_directories(outputDirectory / "bodies");
        const auto copy = [&](const std::string& name) {
            std::filesystem::copy_file(bodies / name, outputDirectory / "bodies" / name,
                                       std::filesystem::copy_options::overwrite_existing);
        };
        copy("poses.txt");
        for (; std::filesystem::exists(bodies / ("body_" + std::to_string(bodyCount) + ".ply"));
             ++bodyCount)
            copy("body_" + std::to_string(bodyCount) + ".ply");
    }

    struct LoadedFrame {
        FluidState state;
        VecX smoothPhi;
    };
    std::deque<LoadedFrame> window;
    Index nextToLoad = 0;
    bool hasParticles = false;
    const Index frameCount = recording.frameCount();
    for (Index frame = 0; frame < frameCount; ++frame) {
        for (; nextToLoad < frameCount && nextToLoad <= frame + surfaceBlendRadius; ++nextToLoad) {
            LoadedFrame& loaded = window.emplace_back();
            recording.load(nextToLoad, loaded.state);
            if (nextToLoad == 0) {
                hasParticles = loaded.state.particles.size() > 0;
                if (hasParticles)
                    std::filesystem::create_directories(outputDirectory / "particles");
            }
            if (hasParticles)
                writePly(framePath(outputDirectory, "particles", nextToLoad),
                         loaded.state.particles.positions, streamFunctionColors(loaded.state));
            if (smoothSurface && hasParticles) loaded.smoothPhi = smoothLiquidPhi(loaded.state);
        }

        const std::size_t current = window.size() - static_cast<std::size_t>(nextToLoad - frame);
        const FluidState& state = window[current].state;
        if (smoothSurface && hasParticles) {
            std::vector<const VecX*> neighbours;
            for (const LoadedFrame& loaded : window) neighbours.push_back(&loaded.smoothPhi);
            writePly(framePath(outputDirectory, "liquid", frame),
                     smoothLiquidMesh(state, blendOverTime(neighbours, current,
                                                           state.grid.cellSize())));
        } else {
            writePly(framePath(outputDirectory, "liquid", frame), liquidSurfaceMesh(state));
        }
        if (onFrame) onFrame(frame + 1, frameCount);

        if (current == surfaceBlendRadius) window.pop_front();
    }

    writeManifest(outputDirectory / "meshes.json", recording, solids.grid, hasParticles,
                  smoothSurface, bodyCount);
}

}
