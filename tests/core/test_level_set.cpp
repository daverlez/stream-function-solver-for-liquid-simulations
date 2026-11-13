#include <gtest/gtest.h>

#include <vector>

#include "core/grid/mac_grid.hpp"
#include "core/grid/sampling.hpp"
#include "core/surface/level_set.hpp"

namespace sfs {
namespace {

TEST(LevelSet, ExtrapolateIntoSolidsCopiesNeighbours) {
    const MacGrid grid(Vec3i::Constant(6), 1.0);
    std::vector<bool> isSolid(grid.cellCount(), false);
    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 6; ++j) isSolid[grid.cellIndex(0, j, k)] = true;

    VecX phi = sampleAtCells(grid, [](const Vec3& p) { return p.y() - 2.5; });
    const VecX before = phi;
    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 6; ++j) phi[grid.cellIndex(0, j, k)] = 100;

    extrapolateIntoSolids(grid, isSolid, phi, 1);

    EXPECT_LT((phi - before).cwiseAbs().maxCoeff(), 1e-12);
}

TEST(LevelSet, ExtrapolateIntoSolidsReachesCornersWithMorePasses) {
    const MacGrid grid(Vec3i::Constant(6), 1.0);
    std::vector<bool> isSolid(grid.cellCount(), false);
    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 6; ++j)
            for (int i = 0; i < 6; ++i)
                if (i == 0 || j == 0) isSolid[grid.cellIndex(i, j, k)] = true;

    VecX phi = VecX::Constant(grid.cellCount(), -1.0);
    const Index corner = grid.cellIndex(0, 0, 3);
    phi[corner] = 100;

    VecX onePass = phi;
    extrapolateIntoSolids(grid, isSolid, onePass, 1);
    EXPECT_EQ(onePass[corner], 100);

    VecX twoPasses = phi;
    extrapolateIntoSolids(grid, isSolid, twoPasses, 2);
    EXPECT_EQ(twoPasses[corner], -1.0);
}

}
}
