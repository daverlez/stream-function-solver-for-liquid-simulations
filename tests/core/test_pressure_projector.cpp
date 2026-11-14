#include <gtest/gtest.h>

#include <cmath>

#include "core/diagnostics.hpp"
#include "core/scenes/scene.hpp"
#include "core/simulation.hpp"

namespace sfs {
namespace {

Scene makePoolScene(Real depth, Real tilt) {
    Scene scene = makeDamBreakScene(16);
    scene.name = "Pool";
    scene.liquid = [depth, tilt](const Vec3& p) {
        return (p.y() - depth - tilt * (p.x() - 0.5)) / std::sqrt(1 + tilt * tilt);
    };
    return scene;
}

Simulation makePoolSimulation(Real tilt) {
    return Simulation(
        {.transport = TransportType::SemiLagrangian, .projector = ProjectorType::Pressure},
        makePoolScene(0.3, tilt));
}

TEST(PressureProjector, FlatPoolStaysAtRest) {
    Simulation sim = makePoolSimulation(0.0);
    const Real initialVolume = liquidVolume(sim.state());

    for (int step = 0; step < 60; ++step) sim.step();

    EXPECT_LT(sim.state().u.cwiseAbs().maxCoeff(), 1e-6);
    EXPECT_NEAR(liquidVolume(sim.state()), initialVolume, 1e-9);
}

TEST(PressureProjector, SubCellTiltDrivesFlow) {
    Simulation sim = makePoolSimulation(0.04);

    for (int step = 0; step < 50; ++step) sim.step();

    EXPECT_GT(sim.state().u.cwiseAbs().maxCoeff(), 0.01);
}

TEST(PressureProjector, TiltedPoolKeepsItsVolume) {
    Simulation sim = makePoolSimulation(0.04);
    const Real initialVolume = liquidVolume(sim.state());

    for (int step = 0; step < 150; ++step) sim.step();

    EXPECT_NEAR(liquidVolume(sim.state()) / initialVolume, 1.0, 0.01);
    EXPECT_LT(maxLiquidDivergence(sim.state()), 1e-4);
}

TEST(PressureProjector, ReportsStats) {
    Simulation sim = makePoolSimulation(0.04);
    sim.step();

    const FluidState& state = sim.state();
    const Vec3i& res = state.grid.resolution();
    Index liquidCells = 0;
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) liquidCells += state.isLiquidCell({i, j, k});

    const ProjectionStats& stats = sim.lastProjectionStats();
    EXPECT_EQ(stats.unknowns, liquidCells);
    EXPECT_GT(stats.unknowns, 0);
    EXPECT_GT(stats.iterations, 0);
    EXPECT_LT(stats.residual, 2e-6);
    EXPECT_GE(stats.assemblySeconds, 0.0);
    EXPECT_GT(stats.solveSeconds, 0.0);
}

}
}
