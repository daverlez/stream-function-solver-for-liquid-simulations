#include <gtest/gtest.h>

#include <cmath>

#include "core/scenes/scene.hpp"

namespace sfs {
namespace {

TEST(Scene, BoxSignedDistance) {
    const Vec3 lo(0, 0, 0);
    const Vec3 hi(1, 1, 1);

    EXPECT_DOUBLE_EQ(boxSignedDistance(Vec3::Constant(0.5), lo, hi), -0.5);
    EXPECT_DOUBLE_EQ(boxSignedDistance(Vec3(0.5, 0.5, 0.9), lo, hi), -0.1);
    EXPECT_DOUBLE_EQ(boxSignedDistance(Vec3(1.0, 0.5, 0.5), lo, hi), 0.0);
    EXPECT_DOUBLE_EQ(boxSignedDistance(Vec3(2, 0.5, 0.5), lo, hi), 1.0);
    EXPECT_DOUBLE_EQ(boxSignedDistance(Vec3(2, 2, 0.5), lo, hi), std::sqrt(2.0));
}

TEST(Scene, DamBreakRegions) {
    const Scene scene = makeDamBreakScene(32);
    const Real h = scene.cellSize;

    EXPECT_LT(scene.liquid(Vec3(0.2, 0.2, 0.5)), 0);
    EXPECT_GT(scene.liquid(Vec3(0.8, 0.2, 0.5)), 0);
    EXPECT_GT(scene.liquid(Vec3(0.2, 0.8, 0.5)), 0);

    EXPECT_GT(scene.solid(Vec3(0.5, 0.5, 0.5)), 0);
    EXPECT_LT(scene.solid(Vec3(0.5 * h, 0.5, 0.5)), 0);
    EXPECT_LT(scene.solid(Vec3(0.5, 1 - 0.5 * h, 0.5)), 0);
}

TEST(Scene, DamBreakUnitCube) {
    const Scene scene = makeDamBreakScene(16);
    const MacGrid grid = scene.makeGrid();

    EXPECT_EQ(grid.resolution(), Vec3i::Constant(16));
    EXPECT_TRUE(grid.nodePosition(16, 16, 16).isApprox(Vec3::Constant(1)));
}

}
}