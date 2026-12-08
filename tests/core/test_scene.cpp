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

TEST(Scene, ClosedTankIsTwiceAsWideAndHighAsDeep) {
    const Scene scene = makeClosedTankScene(16);
    const MacGrid grid = scene.makeGrid();

    EXPECT_EQ(scene.resolution, Vec3i(32, 32, 16));
    EXPECT_TRUE(grid.nodePosition(32, 32, 16).isApprox(Vec3(2, 2, 1)));
}

TEST(Scene, ClosedTankWallHasEightHoles) {
    const Scene scene = makeClosedTankScene(32);
    const Real h = scene.cellSize;
    const Real width = 2 - 2 * h;
    const Real tankHeight = 0.86 * width;

    Real wallBack = 0;
    Real wallFront = 0;
    for (Real z = 2 * h; z < 1 - 2 * h; z += h / 8)
        if (scene.solid(Vec3(1.0, 0.8, z)) < 0) {
            if (wallBack == 0) wallBack = z;
            wallFront = z;
        }
    ASSERT_GT(wallFront, wallBack);
    const Real middle = (wallBack + wallFront) / 2;

    for (const Real column : {0.19, 0.40, 0.61, 0.83})
        EXPECT_GT(scene.solid(Vec3(h + column * width, h + 0.37 * tankHeight, middle)), 0);
    for (const Real column : {0.20, 0.41, 0.61, 0.83})
        EXPECT_GT(scene.solid(Vec3(h + column * width, h + 0.15 * tankHeight, middle)), 0);
    EXPECT_LT(scene.solid(Vec3(h + 0.5 * width, h + 0.37 * tankHeight, middle)), 0);
    EXPECT_LT(scene.solid(Vec3(h + 0.19 * width, h + 0.6 * tankHeight, middle)), 0);
}

TEST(Scene, ClosedTankIsFullAndCoveredWithALayerInFront) {
    const Scene scene = makeClosedTankScene(32);
    const Real h = scene.cellSize;
    const Real ceiling = h + 0.86 * (2 - 2 * h);

    EXPECT_LT(scene.liquid(Vec3(1, ceiling - h, 0.1)), 0);
    EXPECT_GT(scene.solid(Vec3(1, ceiling - h, 0.1)), 0);
    EXPECT_LT(scene.solid(Vec3(1, ceiling + h, 0.1)), 0);
    EXPECT_GT(scene.solid(Vec3(1, ceiling + 4 * h, 0.1)), 0);
    EXPECT_LT(scene.liquid(Vec3(1, 1.5 * h, 0.9)), 0);
    EXPECT_GT(scene.liquid(Vec3(1, 0.3, 0.9)), 0);
}

TEST(Scene, ClosedTankLevelsAtTheMiddleOfTheTopRow) {
    const Scene scene = makeClosedTankScene(64);
    const MacGrid grid = scene.makeGrid();
    const Vec3i& res = grid.resolution();
    const Real h = scene.cellSize;

    Real volume = 0;
    Real floor = 0;
    for (int k = 0; k < res[2]; ++k)
        for (int i = 0; i < res[0]; ++i) {
            floor += scene.solid(grid.cellCenter(i, 1, k)) > 0 ? h * h : 0;
            for (int j = 0; j < res[1]; ++j) {
                const Vec3 p = grid.cellCenter(i, j, k);
                if (scene.solid(p) > 0 && scene.liquid(p) < 0) volume += h * h * h;
            }
        }

    const Real topRow = 0.37 * 0.86 * (2 - 2 * h);
    EXPECT_NEAR(volume / floor, topRow, h);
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