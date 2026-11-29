#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>

#include "core/io/mesh_export.hpp"
#include "core/io/recording.hpp"
#include "core/simulation.hpp"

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

TEST(MeshExport, ThrowsWithoutARecording) {
    const fs::path directory = makeTemporaryDirectory("export_empty");
    EXPECT_THROW(exportMeshes(directory, directory / "meshes", true), std::runtime_error);
    fs::remove_all(directory);
}

}
}
