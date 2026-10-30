#include <gtest/gtest.h>

#include "core/fluid_state.hpp"

namespace sfs {
namespace {

TEST(FluidState, Allocate) {
    FluidState state;
    state.particles.positions.push_back(Vec3::Zero());
    state.particles.velocities.push_back(Vec3::Zero());

    state.allocate(MacGrid(Vec3i(3, 4, 5), 0.5));

    EXPECT_EQ(state.u.size(), state.grid.faceCount());
    EXPECT_EQ(state.liquidPhi.size(), state.grid.cellCount());
    EXPECT_EQ(state.solidPhi.size(), state.grid.nodeCount());
    EXPECT_EQ(state.openFaceFractions.size(), state.grid.faceCount());
    EXPECT_EQ(state.u.cwiseAbs().maxCoeff(), 0.0);
    EXPECT_EQ(state.openFaceFractions.minCoeff(), 1.0);
    EXPECT_EQ(state.particles.size(), 0);
}

}
}