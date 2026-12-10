#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>

#include "core/io/mesh_export.hpp"
#include "core/io/recording.hpp"
#include "core/io/ply.hpp"
#include "core/simulation.hpp"
#include "core/surface/surface_mesh.hpp"

namespace sfs {
namespace {

namespace fs = std::filesystem;

fs::path makeTemporaryDirectory(const std::string& name) {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    const fs::path directory =
        fs::temp_directory_path() / ("sfs_test_" + name + "_" + std::to_string(stamp));
    fs::create_directories(directory);
    return directory;
}

std::string readFile(const fs::path& path) {
    std::ifstream in(path);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

TEST(MeshExport, WritesTheSolidOnceAndTheLiquidOfEveryFrame) {
    const fs::path recording = makeTemporaryDirectory("export");
    {
        Simulation simulation({}, makeDamBreakScene(16));
        RecordingWriter writer(recording, 30, simulation);
        for (int frame = 1; frame < 3; ++frame) {
            simulation.advanceTo(writer.nextFrameTime());
            writer.record(simulation);
        }
    }

    const fs::path output = recording / "meshes";
    Index reported = 0;
    exportMeshes(recording, output, true, [&](Index written, Index total) {
        EXPECT_EQ(written, reported + 1);
        EXPECT_EQ(total, 3);
        reported = written;
    });

    EXPECT_EQ(reported, 3);
    EXPECT_TRUE(fs::exists(output / "solid.ply"));
    EXPECT_TRUE(fs::exists(output / "liquid" / "frame_00000.ply"));
    EXPECT_TRUE(fs::exists(output / "liquid" / "frame_00002.ply"));
    EXPECT_FALSE(fs::exists(output / "liquid" / "frame_00003.ply"));

    const std::string manifest = readFile(output / "meshes.json");
    EXPECT_NE(manifest.find("\"frameCount\": 3,"), std::string::npos);
    EXPECT_NE(manifest.find("\"framesPerSecond\": 30,"), std::string::npos);
    EXPECT_NE(manifest.find("\"domainMax\": [1, 1, 1],"), std::string::npos);
    EXPECT_NE(manifest.find("\"smoothSurface\": true,"), std::string::npos);

    fs::remove_all(recording);
}

TEST(MeshExport, BlendsEachSmoothSurfaceWithTheFramesAroundIt) {
    const fs::path recording = makeTemporaryDirectory("export_blend");
    {
        Simulation simulation({.transport = TransportType::Flip}, makeDamBreakScene(16));
        RecordingWriter writer(recording, 30, simulation);
        for (int frame = 1; frame < 7; ++frame) {
            simulation.advanceTo(writer.nextFrameTime());
            writer.record(simulation);
        }
    }

    const fs::path output = recording / "meshes";
    exportMeshes(recording, output, true);

    const RecordingReader reader(recording);
    std::vector<FluidState> states(7);
    std::vector<VecX> phis;
    for (Index frame = 0; frame < 7; ++frame) {
        reader.load(frame, states[frame]);
        phis.push_back(smoothLiquidPhi(states[frame]));
    }
    for (const Index frame : {0, 3, 6}) {
        std::vector<const VecX*> window;
        for (Index other = std::max<Index>(0, frame - 2); other <= std::min<Index>(6, frame + 2);
             ++other)
            window.push_back(&phis[other]);
        const std::size_t current = static_cast<std::size_t>(frame - std::max<Index>(0, frame - 2));
        const fs::path expected = recording / "expected.ply";
        const Real h = states[frame].grid.cellSize();
        writePly(expected, smoothLiquidMesh(states[frame], blendOverTime(window, current, h)));
        const std::string name = "frame_0000" + std::to_string(frame) + ".ply";
        EXPECT_EQ(readFile(output / "liquid" / name), readFile(expected)) << name;
    }

    fs::remove_all(recording);
}

TEST(MeshExport, ThrowsWithoutARecording) {
    const fs::path directory = makeTemporaryDirectory("export_empty");
    EXPECT_THROW(exportMeshes(directory, directory / "meshes", true), std::runtime_error);
    fs::remove_all(directory);
}

}
}
