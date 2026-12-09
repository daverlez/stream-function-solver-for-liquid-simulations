#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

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

Real maxDifference(const VecX& a, const VecX& b) {
    return a.size() == b.size() ? (a - b).cwiseAbs().maxCoeff() : Real{1e30};
}

TEST(Recording, FrameRoundTripKeepsStateToFloatPrecision) {
    Simulation sim({}, makeDamBreakScene(16));
    for (int s = 0; s < 5; ++s) sim.step();
    FluidState original = sim.state();
    original.particles.positions = {Vec3(0.1, 0.2, 0.3), Vec3(0.4, 0.5, 0.6)};
    original.particles.velocities = {Vec3(1, 2, 3), Vec3(-1, -2, -3)};

    const fs::path directory = makeTemporaryDirectory("roundtrip");
    writeFrame(directory / "static.sfsf", captureStaticFields(original));
    writeFrame(directory / "frame.sfsf",
               captureDynamicFields(original, sim.time(), sim.stepCount()));

    FluidState loaded;
    applyFrame(readFrame(directory / "static.sfsf"), loaded);
    const Frame frame = readFrame(directory / "frame.sfsf");
    applyFrame(frame, loaded);

    EXPECT_EQ(frame.time, sim.time());
    EXPECT_EQ(frame.step, sim.stepCount());
    EXPECT_EQ(loaded.grid.resolution(), original.grid.resolution());
    EXPECT_EQ(loaded.grid.cellSize(), original.grid.cellSize());
    EXPECT_LT(maxDifference(loaded.liquidPhi, original.liquidPhi), 1e-6);
    EXPECT_LT(maxDifference(loaded.u, original.u), 1e-6);
    EXPECT_LT(maxDifference(loaded.solidPhi, original.solidPhi), 1e-6);
    EXPECT_LT(maxDifference(loaded.openFaceFractions, original.openFaceFractions), 1e-6);
    ASSERT_EQ(loaded.particles.size(), 2u);
    EXPECT_TRUE(loaded.particles.positions[1].isApprox(original.particles.positions[1], 1e-6));
    EXPECT_TRUE(loaded.particles.velocities[0].isApprox(original.particles.velocities[0], 1e-6));

    fs::remove_all(directory);
}

TEST(Recording, UnknownFieldsAreKeptInTheFrameAndIgnoredByTheState) {
    FluidState state;
    state.allocate(MacGrid(Vec3i(3, 4, 5), 0.5));
    Frame frame = captureDynamicFields(state, 1.5, 7);
    frame.fields.push_back(
        {"psi", FieldLocation::Edge, 1, std::vector<float>(state.grid.edgeCount(), 2.0f)});

    const fs::path directory = makeTemporaryDirectory("extensible");
    writeFrame(directory / "frame.sfsf", frame);
    const Frame loaded = readFrame(directory / "frame.sfsf");

    const FrameField* psi = loaded.find("psi");
    ASSERT_NE(psi, nullptr);
    EXPECT_EQ(psi->location, FieldLocation::Edge);
    EXPECT_EQ(psi->values.size(), static_cast<std::size_t>(state.grid.edgeCount()));
    EXPECT_NO_THROW(applyFrame(loaded, state));

    fs::remove_all(directory);
}

TEST(Recording, ReadFrameRejectsInvalidFiles) {
    const fs::path directory = makeTemporaryDirectory("invalid");
    FluidState state;
    state.allocate(MacGrid(Vec3i(3, 4, 5), 0.5));

    std::ofstream(directory / "garbage.sfsf") << "this is not a frame";
    EXPECT_THROW((void)readFrame(directory / "garbage.sfsf"), std::runtime_error);

    writeFrame(directory / "truncated.sfsf", captureDynamicFields(state, 0, 0));
    fs::resize_file(directory / "truncated.sfsf", fs::file_size(directory / "truncated.sfsf") / 2);
    EXPECT_THROW((void)readFrame(directory / "truncated.sfsf"), std::runtime_error);

    Frame wrongSize = captureDynamicFields(state, 0, 0);
    wrongSize.fields[0].values.pop_back();
    writeFrame(directory / "wrong_size.sfsf", wrongSize);
    EXPECT_THROW((void)readFrame(directory / "wrong_size.sfsf"), std::runtime_error);

    EXPECT_THROW((void)readFrame(directory / "missing.sfsf"), std::runtime_error);

    fs::remove_all(directory);
}

TEST(Recording, WriterAndReaderRoundTripARun) {
    const fs::path directory = makeTemporaryDirectory("run");
    Simulation sim({}, makeDamBreakScene(16));
    std::vector<VecX> recordedPhi;
    {
        RecordingWriter writer(directory, 30, sim);
        recordedPhi.push_back(sim.state().liquidPhi);
        for (int f = 1; f <= 4; ++f) {
            sim.advanceTo(writer.nextFrameTime());
            writer.record(sim);
            recordedPhi.push_back(sim.state().liquidPhi);
        }
        EXPECT_EQ(writer.frameCount(), 5);
    }

    const RecordingReader reader(directory);
    EXPECT_EQ(reader.frameCount(), 5);
    EXPECT_NEAR(reader.framesPerSecond(), 30.0, 1e-9);
    EXPECT_TRUE(fs::exists(directory / "run.json"));

    FluidState state;
    EXPECT_NEAR(reader.load(3, state), 3.0 / 30, 1e-12);
    EXPECT_LT(maxDifference(state.liquidPhi, recordedPhi[3]), 1e-6);
    EXPECT_EQ(state.solidPhi.size(), state.grid.nodeCount());
    EXPECT_THROW((void)reader.load(5, state), std::out_of_range);

    fs::remove_all(directory);
}

TEST(Recording, ReaderRejectsDirectoriesWithoutARecording) {
    const fs::path directory = makeTemporaryDirectory("empty");
    EXPECT_THROW(RecordingReader{directory}, std::runtime_error);
    fs::remove_all(directory);
}

TEST(Recording, NewRecordingDirectoryIsNamedAfterTheSceneAndTime) {
    const std::filesystem::path directory = newRecordingDirectory("Closed tank");
    const std::string name = directory.filename().string();

    EXPECT_EQ(directory.parent_path(), recordingsRoot());
    EXPECT_EQ(recordingsRoot(), std::filesystem::path("output") / "recordings");
    ASSERT_EQ(name.size(), std::string("closed-tank_YYYYMMDD-HHMMSS").size());
    EXPECT_EQ(name.substr(0, 12), "closed-tank_");
    EXPECT_EQ(name[20], '-');
}

}
}
