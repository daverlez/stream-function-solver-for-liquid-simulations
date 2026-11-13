#include <gtest/gtest.h>

#include <vector>

#include "core/fluid_state.hpp"
#include "core/grid/sampling.hpp"
#include "core/scenes/scene.hpp"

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

FluidState makeState(const Scene& scene) {
    FluidState state;
    state.allocate(scene.makeGrid());
    state.liquidPhi = sampleAtCells(state.grid, scene.liquid);
    state.solidPhi = sampleAtNodes(state.grid, scene.solid);
    return state;
}

TEST(FluidState, LiquidCellsExcludeAirAndWalls) {
    const FluidState state = makeState(makeDamBreakScene(32));

    EXPECT_TRUE(state.isLiquidCell({2, 2, 16}));
    EXPECT_FALSE(state.isLiquidCell({28, 2, 16}));
    EXPECT_FALSE(state.isLiquidCell({0, 2, 16}));
    EXPECT_TRUE(state.isSolidCell({0, 2, 16}));
}

TEST(FluidState, MasksMatchPerCellQueries) {
    const FluidState state = makeState(makeDamBreakScene(20));

    const std::vector<bool> isSolid = state.solidMask();
    const std::vector<bool> isLiquid = state.liquidMask(isSolid);

    const Vec3i& res = state.grid.resolution();
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                const Index cell = state.grid.cellIndex(i, j, k);
                const bool wall = i == 0 || j == 0 || k == 0 || i == res[0] - 1 ||
                                  j == res[1] - 1 || k == res[2] - 1;
                EXPECT_EQ(isSolid[cell], wall);
                EXPECT_EQ(isSolid[cell], state.isSolidCell({i, j, k}));
                EXPECT_EQ(isLiquid[cell], state.isLiquidCell({i, j, k}));
            }
}

}
}