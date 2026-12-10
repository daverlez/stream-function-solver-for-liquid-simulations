#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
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

TEST(LevelSet, RedistanceRestoresScaledPlane) {
    const MacGrid grid(Vec3i::Constant(16), 1.0 / 16);
    VecX phi = sampleAtCells(grid, [](const Vec3& p) { return 3 * (p.x() - 0.37); });

    redistance(grid, phi);

    const VecX exact = sampleAtCells(grid, [](const Vec3& p) { return p.x() - 0.37; });
    EXPECT_LT((phi - exact).cwiseAbs().maxCoeff(), 1e-9);
}

TEST(LevelSet, RedistanceApproximatesSphereAndKeepsSigns) {
    const MacGrid grid(Vec3i::Constant(32), 1.0 / 32);
    const Vec3 center(0.47, 0.52, 0.5);
    const Real radius = 0.3;
    const Real h = grid.cellSize();

    VecX phi = sampleAtCells(grid, [&](const Vec3& p) {
        return (p - center).squaredNorm() - radius * radius;
    });
    const VecX before = phi;
    redistance(grid, phi);

    const VecX exact =
        sampleAtCells(grid, [&](const Vec3& p) { return (p - center).norm() - radius; });
    Real maxError = 0;
    for (Index cell = 0; cell < phi.size(); ++cell) {
        EXPECT_EQ(phi[cell] < 0, before[cell] < 0);
        if (std::abs(exact[cell]) < 4 * h)
            maxError = std::max(maxError, std::abs(phi[cell] - exact[cell]));
    }
    EXPECT_LT(maxError, 0.5 * h);
}

TEST(LevelSet, RedistanceNearZeroMatchesRedistanceNearTheZeroLevel) {
    const MacGrid grid(Vec3i::Constant(32), 1.0 / 32);
    const Vec3 center(0.47, 0.52, 0.5);
    const Real radius = 0.3;
    const Real h = grid.cellSize();
    const int layers = 3;

    VecX near = sampleAtCells(grid, [&](const Vec3& p) {
        return (p - center).squaredNorm() - radius * radius;
    });
    const VecX before = near;
    VecX everywhere = near;
    redistanceNearZero(grid, near, layers);
    redistance(grid, everywhere);

    for (Index cell = 0; cell < near.size(); ++cell) {
        EXPECT_EQ(near[cell] < 0, before[cell] < 0);
        if (std::abs(everywhere[cell]) < 1.5 * h)
            EXPECT_NEAR(near[cell], everywhere[cell], 0.05 * h);
        else if (std::abs(everywhere[cell]) > (layers + 1) * h)
            EXPECT_EQ(std::abs(near[cell]), (layers + 1) * h);
    }
}

TEST(LevelSet, RedistanceWithoutInterfaceLeavesPhiUnchanged) {
    const MacGrid grid(Vec3i::Constant(8), 1.0 / 8);
    VecX phi = VecX::Constant(grid.cellCount(), 3.0);

    redistance(grid, phi);

    EXPECT_EQ(phi.minCoeff(), 3.0);
    EXPECT_EQ(phi.maxCoeff(), 3.0);
}

}
}
