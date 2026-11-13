#include <gtest/gtest.h>

#include <vector>

#include "core/diagnostics.hpp"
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

TEST(FluidState, CellClassificationMatchesDiagnostics) {
    const Scene scene = makeDamBreakScene(20);
    FluidState state;
    state.allocate(scene.makeGrid());
    state.liquidPhi = sampleAtCells(state.grid, scene.liquid);
    state.solidPhi = sampleAtNodes(state.grid, scene.solid);

    const std::vector<bool> isSolid = state.isSolidCell();
    const std::vector<bool> isFluid = state.isFluidCell(isSolid);

    const Vec3i& res = state.grid.resolution();
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                const Index cell = state.grid.cellIndex(i, j, k);
                const bool wall = i == 0 || j == 0 || k == 0 || i == res[0] - 1 ||
                                  j == res[1] - 1 || k == res[2] - 1;
                EXPECT_EQ(isSolid[cell], wall);
                EXPECT_EQ(isFluid[cell], isLiquidCell(state, i, j, k));
            }
}

}
}