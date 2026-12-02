#include <gtest/gtest.h>

#include <cmath>
#include <numbers>

#include "core/diagnostics.hpp"
#include "core/grid/sampling.hpp"
#include "core/operators/operators.hpp"
#include "core/scenes/scene.hpp"

namespace sfs {
namespace {

FluidState makeEmptyState() {
    FluidState state;
    state.allocate(MacGrid(Vec3i(3, 4, 5), 0.5, Vec3(1, 2, 3)));
    return state;
}

FluidState makeState(const Scene& scene) {
    FluidState state;
    state.allocate(scene.makeGrid());
    state.liquidPhi = sampleAtCells(state.grid, scene.liquid);
    state.solidPhi = sampleAtNodes(state.grid, scene.solid);
    return state;
}

TEST(Diagnostics, CellDivergenceOfLinearField) {
    FluidState state = makeEmptyState();
    state.u = sampleAtFaces(state.grid,
        [](const Vec3& p) { return Vec3(2 * p.x(), - p.y(), 3 * p.z()); }
    );

    const VecX div = cellDivergence(state);     // Expected: 4.0 at every cell
    EXPECT_LT((div - VecX::Constant(state.grid.cellCount(), 4.0)).cwiseAbs().maxCoeff(), 1e-10);
}

TEST(Diagnostics, CellDivergenceMatchesTheDivergenceOperator) {
    FluidState state = makeEmptyState();
    state.u = VecX::Random(state.grid.faceCount());
    state.openFaceFractions = 0.5 * (VecX::Random(state.grid.faceCount()).array() + 1);

    const VecX expected = divergence(state.grid) * state.openFaceFractions.cwiseProduct(state.u);
    EXPECT_LT((cellDivergence(state) - expected).cwiseAbs().maxCoeff(), 1e-12);
}

TEST(Diagnostics, CellDivergenceIgnoresClosedFaces) {
    FluidState state = makeEmptyState();
    const MacGrid& grid = state.grid;
    state.u.setOnes();
    state.openFaceFractions[grid.faceIndex(0, 2, 1, 1)] = 0;

    const VecX div = cellDivergence(state);
    EXPECT_NEAR(div[grid.cellIndex(1, 1, 1)], -2.0, 1e-10);
    EXPECT_NEAR(div[grid.cellIndex(2, 1, 1)], 2.0, 1e-10);
    EXPECT_NEAR(div[grid.cellIndex(0, 1, 1)], 0.0, 1e-10);
}

TEST(Diagnostics, CellDivergenceCountsTheFluxOfAMovingBody) {
    FluidState state;
    state.allocate(MacGrid(Vec3i(12, 12, 12), 0.1));
    const MacGrid& grid = state.grid;
    RigidBody ball;
    ball.shape = [](const Vec3& p) { return p.norm() - 0.25; };
    ball.centerOfMass = Vec3(0.61, 0.58, 0.63);
    ball.velocity = Vec3(1, -2, 0.5);
    state.rigidBodies.push_back(ball);
    state.solidPhi = sampleAtNodes(grid, [&](const Vec3& p) { return ball.signedDistance(p); });
    state.openFaceFractions = computeOpenFaceFractions(grid, state.solidPhi);
    state.u = sampleAtFaces(grid, [&](const Vec3&) { return ball.velocity; });

    const VecX div = cellDivergence(state);
    for (int k = 1; k < 11; ++k)
        for (int j = 1; j < 11; ++j)
            for (int i = 1; i < 11; ++i) EXPECT_NEAR(div[grid.cellIndex(i, j, k)], 0, 1e-10);
}

TEST(Diagnostics, ExactCellVelocitiesForLinearFields) {
    FluidState state = makeEmptyState();
    const MacGrid& grid = state.grid;
    const VectorField field = [](const Vec3& p) {
        return Vec3(p.x() * p.y(), p.y() - p.z(), 3 * p.z() + p.x());
    };
    state.u = sampleAtFaces(state.grid, field);

    const std::vector<Vec3> velocities = cellVelocities(state);
    EXPECT_EQ(velocities.size(), grid.cellCount());
    EXPECT_TRUE(velocities[grid.cellIndex(2, 1, 4)].isApprox(field(grid.cellCenter(2, 1, 4))));
    EXPECT_TRUE(velocities[grid.cellIndex(0, 3, 0)].isApprox(field(grid.cellCenter(0, 3, 0))));
}

TEST(Diagnostics, CellSpeed) {
    FluidState state = makeEmptyState();
    state.u = sampleAtFaces(state.grid,
        [](const Vec3&) { return Vec3(3, 0, 4); }
    );

    const VecX speeds = cellSpeeds(state);
    EXPECT_NEAR(speeds.minCoeff(), 5.0, 1e-10);
    EXPECT_NEAR(speeds.maxCoeff(), 5.0, 1e-10);
}

TEST(Diagnostics, MaxLiquidDivergence) {
    FluidState state = makeState(makeDamBreakScene(32));
    const MacGrid& grid = state.grid;

    state.u[grid.faceIndex(0, 28,16, 16)] = 100;
    EXPECT_EQ(maxLiquidDivergence(state), 0.0); // Divergence in air, not in liquid

    state.u[grid.faceIndex(0, 5, 5, 16)] = 1;
    EXPECT_NEAR(maxLiquidDivergence(state), 32.0, 1e-10);
}

TEST(Diagnostics, LiquidVolumeOfDamBreak) {
    const FluidState state = makeState(makeDamBreakScene(32));
    const Real h = state.grid.cellSize();

    EXPECT_NEAR(liquidVolume(state), (0.4 - h) * (0.6 - h) * (1 - 2 * h), 1e-3);
}

TEST(Diagnostics, LiquidVolumeOfAirBubble) {
    const FluidState state = makeState(makeAirBubbleScene(32));
    const Real h = state.grid.cellSize();
    const Real pool = (0.8 - h) * (1 - 2 * h) * (1 - 2 * h);
    const Real bubble = 4.0 / 3.0 * std::numbers::pi * 0.15 * 0.15 * 0.15;

    EXPECT_NEAR(liquidVolume(state), pool - bubble, 1e-3);
}

}
}