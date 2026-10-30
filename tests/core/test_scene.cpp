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

TEST(Scene, SphereSignedDistance) {
    const Vec3 c(1, 2, 3);

    EXPECT_DOUBLE_EQ(sphereSignedDistance(c, c, 0.5), -0.5);
    EXPECT_DOUBLE_EQ(sphereSignedDistance(Vec3(1.5, 2, 3), c, 0.5), 0.0);
    EXPECT_DOUBLE_EQ(sphereSignedDistance(Vec3(1, 4, 3), c, 0.5), 1.5);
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

TEST(Scene, SphereDropRegions) {
    const Scene scene = makeSphereDropScene();

    EXPECT_LT(scene.liquid(Vec3(0.5, 0.1, 0.5)), 0);
    EXPECT_LT(scene.liquid(Vec3(0.5, 0.7, 0.5)), 0);
    EXPECT_GT(scene.liquid(Vec3(0.5, 0.45, 0.5)), 0);
    EXPECT_GT(scene.liquid(Vec3(0.5, 0.95, 0.5)), 0);
}

TEST(Scene, AirBubbleRegions) {
    const Scene scene = makeAirBubbleScene();

    EXPECT_GT(scene.liquid(Vec3(0.5, 0.3, 0.5)), 0);
    EXPECT_LT(scene.liquid(Vec3(0.2, 0.3, 0.5)), 0);
    EXPECT_LT(scene.liquid(Vec3(0.5, 0.6, 0.5)), 0);
    EXPECT_GT(scene.liquid(Vec3(0.5, 0.9, 0.5)), 0);
}

TEST(Scene, AllUnitCube) {
    for (auto type : {SceneType::DamBreak, SceneType::SphereDrop, SceneType::AirBubble}) {
        const Scene scene = makeScene(type, 16);
        const Real h = scene.cellSize;
        const MacGrid grid = scene.makeGrid();

        EXPECT_EQ(scene.resolution, Vec3i::Constant(16));
        EXPECT_GT(scene.solid(Vec3(0.5, 0.5, 0.5)), 0);
        EXPECT_LT(scene.solid(Vec3(0.5, 0.5 * h, 0.5)), 0);
        EXPECT_TRUE(grid.nodePosition(16, 16, 16).isApprox(Vec3::Constant(1)));
    }
}

}
}