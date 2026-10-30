#include <gtest/gtest.h>

#include "core/simulation.hpp"

namespace sfs {
namespace {

TEST(Simulation, StepAdvancesTime) {
    Simulation sim({.maxDt = 0.01});
    sim.step();
    sim.step();

    EXPECT_EQ(sim.stepCount(), 2);
    EXPECT_DOUBLE_EQ(sim.time(), 0.02);
}

TEST(Simulation, ResetRestoresInitialState) {
    Simulation sim;
    sim.step();
    sim.reset();

    EXPECT_EQ(sim.stepCount(), 0);
    EXPECT_EQ(sim.time(), 0.0);
}

TEST(Simulation, ResetSamplesScene) {
    Simulation sim;
    const FluidState& state = sim.state();
    const MacGrid& grid = state.grid;

    EXPECT_EQ(grid.resolution(), sim.scene().resolution);
    EXPECT_LT(state.liquidPhi[grid.cellIndex(2, 2, 16)], 0);
    EXPECT_GT(state.liquidPhi[grid.cellIndex(28, 2, 16)], 0);
    EXPECT_LT(state.solidPhi[grid.nodeIndex(0, 0, 0)], 0);
    EXPECT_GT(state.solidPhi[grid.nodeIndex(16, 16, 16)], 0);
}

TEST(Simulation, AllCompinationSteps) {
    for (auto transport : {TransportType::SemiLagrangian, TransportType::Flip})
        for (auto projector : {ProjectorType::Pressure, ProjectorType::StreamFunction}) {
            Simulation sim({.transport = transport, .projector = projector},
                            makeDamBreakScene(8));
            sim.step();
            EXPECT_EQ(sim.stepCount(), 1);
        }
}

TEST(Simulation, SetScene) {
    Simulation sim;
    sim.step();
    sim.setScene(makeScene(SceneType::AirBubble, 16));

    EXPECT_EQ(sim.stepCount(), 0);
    EXPECT_EQ(sim.time(), 0.0);
    EXPECT_EQ(sim.scene().name, "Air bubble");
    EXPECT_EQ(sim.state().grid.resolution(), Vec3i::Constant(16));
}

}
}
