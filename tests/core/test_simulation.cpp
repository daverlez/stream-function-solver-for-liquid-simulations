#include <gtest/gtest.h>

#include "core/simulation.hpp"

namespace sfs {
namespace {

TEST(Simulation, StepAdvancesTime) {
    Simulation sim({.dt = 0.01});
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

}
}
