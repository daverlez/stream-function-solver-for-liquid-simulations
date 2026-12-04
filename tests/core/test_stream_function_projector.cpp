#include <gtest/gtest.h>

#include <Eigen/Geometry>
#include <numbers>

#include "core/diagnostics.hpp"
#include "core/fluid_state.hpp"
#include "core/grid/sampling.hpp"
#include "core/operators/operators.hpp"
#include "core/projection/stream_function_projector.hpp"
#include "core/scenes/scene.hpp"

namespace sfs {
namespace {

FluidState makeClosedBox(int resolution) {
    const Scene scene = makeDamBreakScene(resolution);
    FluidState state;
    state.allocate(scene.makeGrid());
    state.liquidPhi = sampleAtCells(state.grid, scene.liquid);
    state.solidPhi = sampleAtNodes(state.grid, scene.solid);
    return state;
}

TEST(StreamFunction, ClosedFacesWalls) {
    FluidState state = makeClosedBox(8);
    const MacGrid& grid = state.grid;
    state.openFaceFractions[grid.faceIndex(0, 3, 3, 3)] = 0.005;
    state.openFaceFractions[grid.faceIndex(0, 4, 3, 3)] = 0.5;
    const std::vector<bool> closed = closedFaceMask(state);

    EXPECT_TRUE(closed[grid.faceIndex(0, 0, 3, 3)]);
    EXPECT_TRUE(closed[grid.faceIndex(0, 1, 3, 3)]);
    EXPECT_TRUE(closed[grid.faceIndex(0, 3, 3, 3)]);
    EXPECT_FALSE(closed[grid.faceIndex(0, 2, 3, 3)]);
    EXPECT_FALSE(closed[grid.faceIndex(0, 4, 3, 3)]);
    EXPECT_TRUE(closed[grid.faceIndex(0, 7, 3, 3)]);
    EXPECT_TRUE(closed[grid.faceIndex(0, 8, 3, 3)]);
}

TEST(StreamFunction, BasisHasOneUnknownPerEdgeInsideTheFluid) {
    const FluidState state = makeClosedBox(8);
    const SparseMatrix Z = streamFunctionBasis(state.grid, closedFaceMask(state));

    EXPECT_EQ(Z.rows(), state.grid.edgeCount());
    EXPECT_EQ(Z.cols(), 3 * 6 * 5 * 5);
    EXPECT_EQ(Z.nonZeros(), Z.cols());
    EXPECT_EQ(Z.sum(), Z.cols());
}

TEST(StreamFunction, NoVelocityThroughClosedFaces) {
    FluidState state = makeClosedBox(8);
    state.openFaceFractions[state.grid.faceIndex(1, 3, 4, 3)] = 0;
    const std::vector<bool> closed = closedFaceMask(state);
    const SparseMatrix Z = streamFunctionBasis(state.grid, closed);

    const VecX u = curl(state.grid) * Z * VecX::Random(Z.cols());
    for (Index face = 0; face < state.grid.faceCount(); ++face)
        if (closed[face]) EXPECT_EQ(u[face], 0.0);
    EXPECT_GT(u.cwiseAbs().maxCoeff(), 0.0);
}

TEST(StreamFunction, CurlOfTheRigidStreamFunctionIsTheRigidVelocity) {
    const MacGrid grid(Vec3i(5, 6, 7), 0.1, Vec3(-0.2, 0.3, 0.1));
    const Vec3 centerOfMass(0.03, 0.62, 0.41);
    const SparseMatrix C = curl(grid);

    for (int motion = 0; motion < 6; ++motion) {
        const Eigen::Matrix<Real, 6, 1> velocities = Eigen::Matrix<Real, 6, 1>::Unit(motion);
        const Vec3 angular = velocities.head<3>();
        const Vec3 linear = velocities.tail<3>();

        const VecX psi = sampleAtEdges(grid, [&](const Vec3& p) -> Vec3 {
            return rigidStreamFunction(p - centerOfMass) * velocities;
        });
        const VecX expected = sampleAtFaces(grid, [&](const Vec3& p) -> Vec3 {
            return angular.cross(p - centerOfMass) + linear;
        });

        EXPECT_LT((C * psi - expected).cwiseAbs().maxCoeff(), 1e-12) << "motion " << motion;
    }
}

FluidState makeClosedBoxWithBall(int resolution) {
    FluidState state = makeClosedBox(resolution);
    RigidBody ball;
    ball.shape = [](const Vec3& p) { return p.norm() - 0.2; };
    ball.centerOfMass = Vec3(0.51, 0.48, 0.53);
    ball.scripted = true;
    ball.velocity = Vec3(0.3, 1, -0.2);
    ball.angularVelocity = Vec3(0.5, 2, -1);
    state.rigidBodies.push_back(ball);

    const VecX ballPhi =
        sampleAtNodes(state.grid, [&](const Vec3& p) { return ball.signedDistance(p); });
    state.solidPhi = state.solidPhi.cwiseMin(ballPhi);
    state.openFaceFractions = computeOpenFaceFractions(state.grid, state.solidPhi);
    return state;
}

TEST(StreamFunction, SolidMotionMovesTheFacesClosedByABodyAndNoOthers) {
    const FluidState state = makeClosedBoxWithBall(16);
    const MacGrid& grid = state.grid;
    const RigidBody& ball = state.rigidBodies.front();
    const std::vector<bool> closed = closedFaceMask(state);
    const SolidMotion motion = solidMotion(state, closed);
    const VecX velocities = bodyVelocities(state);
    const VecX faceVelocity = motion.faceVelocity * velocities;
    const VecX curlOfPsi = curl(grid) * motion.psi * velocities;
    const VecX bodyVelocity =
        sampleAtFaces(grid, [&](const Vec3& p) { return ball.velocityAt(p); });
    const VecX distance = sampleAtFaces(
        grid, [&](const Vec3& p) -> Vec3 { return Vec3::Constant(ball.signedDistance(p)); });

    int bodyFaces = 0;
    for (Index face = 0; face < grid.faceCount(); ++face) {
        if (!closed[face]) continue;
        const bool ofTheBall = distance[face] < 2 * grid.cellSize();
        const Real expected = ofTheBall ? bodyVelocity[face] : 0;
        bodyFaces += ofTheBall;
        EXPECT_NEAR(faceVelocity[face], expected, 1e-12);
        EXPECT_NEAR(curlOfPsi[face], expected, 1e-12);
    }
    EXPECT_GT(bodyFaces, 0);
}

TEST(StreamFunction, SolidMotionLeavesTheUnknownEdgesAtZero) {
    const FluidState state = makeClosedBoxWithBall(16);
    const std::vector<bool> closed = closedFaceMask(state);
    const SolidMotion motion = solidMotion(state, closed);
    const VecX psi = motion.psi * bodyVelocities(state);
    const VecX psiOnUnknowns = streamFunctionBasis(state.grid, closed).transpose() * psi;

    EXPECT_EQ(psiOnUnknowns.cwiseAbs().maxCoeff(), 0.0);
    EXPECT_GT(psi.cwiseAbs().maxCoeff(), 0.0);
}

TEST(StreamFunction, SolidMotionCoversEveryPartlyCoveredFace) {
    const FluidState state = makeClosedBoxWithBall(16);
    const MacGrid& grid = state.grid;
    const RigidBody& ball = state.rigidBodies.front();
    const SolidMotion motion = solidMotion(state, closedFaceMask(state));
    const VecX faceVelocity = motion.faceVelocity * bodyVelocities(state);
    const VecX bodyVelocity =
        sampleAtFaces(grid, [&](const Vec3& p) { return ball.velocityAt(p); });
    const VecX distance = sampleAtFaces(
        grid, [&](const Vec3& p) -> Vec3 { return Vec3::Constant(ball.signedDistance(p)); });

    int coveredFaces = 0;
    for (Index face = 0; face < grid.faceCount(); ++face) {
        if (state.openFaceFractions[face] == 1 || distance[face] > 2 * grid.cellSize()) continue;
        ++coveredFaces;
        EXPECT_NEAR(faceVelocity[face], bodyVelocity[face], 1e-12);
    }
    EXPECT_GT(coveredFaces, 0);
}

FluidState makeFullBoxWithBall(int resolution, const Vec3& velocity, const Vec3& angularVelocity) {
    FluidState state = makeClosedBoxWithBall(resolution);
    state.liquidPhi.setConstant(-1);
    state.rigidBodies.front().velocity = velocity;
    state.rigidBodies.front().angularVelocity = angularVelocity;
    return state;
}

std::vector<bool> facesNextToFluidCells(const FluidState& state) {
    const MacGrid& grid = state.grid;
    const std::vector<bool> isSolid = state.solidMask();
    std::vector<bool> result(grid.faceCount(), false);
    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i faceRes = grid.faceResolution(axis);
        for (int k = 0; k < faceRes[2]; ++k)
            for (int j = 0; j < faceRes[1]; ++j)
                for (int i = 0; i < faceRes[0]; ++i) {
                    const Vec3i high(i, j, k);
                    const Vec3i low = high - Vec3i::Unit(axis);
                    if (low[axis] < 0 || high[axis] == faceRes[axis] - 1) continue;
                    result[grid.faceIndex(axis, high)] =
                        !isSolid[grid.cellIndex(low)] || !isSolid[grid.cellIndex(high)];
                }
    }
    return result;
}

Real liquidEnergy(const FluidState& state) {
    const std::vector<bool> closed = closedFaceMask(state);
    const Real h = state.grid.cellSize();
    Real energy = 0;
    for (Index face = 0; face < state.grid.faceCount(); ++face)
        if (!closed[face])
            energy += state.openFaceFractions[face] * state.u[face] * state.u[face] * h * h * h / 2;
    return energy;
}

TEST(StreamFunction, LiquidAroundAMovingBodyIsDivergenceFreeAndMeetsItsVelocity) {
    FluidState state = makeFullBoxWithBall(16, Vec3(0.3, 1, -0.2), Vec3(0.5, 2, -1));
    const MacGrid& grid = state.grid;
    const std::vector<bool> closed = closedFaceMask(state);
    const std::vector<bool> nextToFluid = facesNextToFluidCells(state);
    const RigidBody& ball = state.rigidBodies.front();
    const VecX bodyVelocity =
        sampleAtFaces(grid, [&](const Vec3& p) { return ball.velocityAt(p); });
    const VecX distance = sampleAtFaces(
        grid, [&](const Vec3& p) -> Vec3 { return Vec3::Constant(ball.signedDistance(p)); });
    StreamFunctionProjector().project(state, 0.01);

    EXPECT_LT(maxLiquidDivergence(state), 1e-10);
    int bodyFaces = 0;
    for (Index face = 0; face < grid.faceCount(); ++face) {
        if (!closed[face] || !nextToFluid[face]) continue;
        const bool ofTheBall = distance[face] < 2 * grid.cellSize();
        bodyFaces += ofTheBall;
        EXPECT_NEAR(state.u[face], ofTheBall ? bodyVelocity[face] : 0, 1e-12);
    }
    EXPECT_GT(bodyFaces, 0);
}

TEST(StreamFunction, ProjectingTwiceAroundAMovingBodyChangesNothing) {
    FluidState state = makeFullBoxWithBall(16, Vec3(0.3, 1, -0.2), Vec3(0.5, 2, -1));
    const std::vector<bool> nextToFluid = facesNextToFluidCells(state);
    StreamFunctionProjector projector;
    projector.project(state, 0.01);
    const VecX once = state.u;
    state.psi.setZero();
    projector.project(state, 0.01);

    for (Index face = 0; face < state.grid.faceCount(); ++face)
        if (nextToFluid[face]) EXPECT_NEAR(state.u[face], once[face], 1e-4);
}

TEST(StreamFunction, MovingBallDragsItsAddedMassAlong) {
    FluidState state = makeFullBoxWithBall(32, Vec3(0.3, 1, -0.2), Vec3::Zero());
    StreamFunctionProjector().project(state, 0.01);

    const Real displaced = 4.0 / 3.0 * std::numbers::pi * 0.2 * 0.2 * 0.2;
    const Real ballOfLiquid = displaced * Vec3(0.3, 1, -0.2).squaredNorm() / 2;
    EXPECT_NEAR(liquidEnergy(state) / ballOfLiquid, 0.6, 0.06);
}

TEST(StreamFunction, SpinningBallBarelyMovesTheLiquid) {
    FluidState state = makeFullBoxWithBall(32, Vec3::Zero(), Vec3(0.5, 5, 1));
    StreamFunctionProjector().project(state, 0.01);

    const Real displaced = 4.0 / 3.0 * std::numbers::pi * 0.2 * 0.2 * 0.2;
    const Real ballOfLiquid = 0.4 * displaced * 0.2 * 0.2 * Vec3(0.5, 5, 1).squaredNorm() / 2;
    EXPECT_LT(liquidEnergy(state) / ballOfLiquid, 0.02);
}

constexpr Real gravityStep = 9.81 * 0.01;

FluidState makeFullBoxWithFreeBall(int resolution, Real density) {
    FluidState state = makeFullBoxWithBall(resolution, Vec3(0, -gravityStep, 0), Vec3::Zero());
    state.rigidBodies.front().scripted = false;
    state.rigidBodies.front().density = density;
    state.u.segment(state.grid.faceOffset(1), state.grid.faceCount(1)).setConstant(-gravityStep);
    return state;
}

Real accelerationAfterOneStep(int resolution, Real density) {
    FluidState state = makeFullBoxWithFreeBall(resolution, density);
    StreamFunctionProjector().project(state, 0.01);
    return state.rigidBodies.front().velocity.y() / gravityStep;
}

TEST(StreamFunction, SubmergedBallAsDenseAsTheLiquidStaysPut) {
    FluidState state = makeFullBoxWithFreeBall(16, 1);
    StreamFunctionProjector().project(state, 0.01);

    const RigidBody& ball = state.rigidBodies.front();
    EXPECT_LT(ball.velocity.norm(), 1e-4 * gravityStep);
    EXPECT_LT(ball.angularVelocity.norm(), 1e-4 * gravityStep);
    EXPECT_LT(maxLiquidDivergence(state), 1e-10);
}

TEST(StreamFunction, SubmergedLightBallRisesAndHeavyBallSinks) {
    const Real light = accelerationAfterOneStep(16, 0.5);
    const Real heavy = accelerationAfterOneStep(16, 3);

    EXPECT_GT(light, 0.4);
    EXPECT_LT(light, 0.55);
    EXPECT_GT(heavy, -0.6);
    EXPECT_LT(heavy, -0.5);
}

TEST(StreamFunction, ScriptedBallKeepsItsVelocityAndFreeBallIsPushed) {
    FluidState state = makeClosedBox(24);
    state.liquidPhi.setConstant(-1);
    RigidBody ball;
    ball.shape = [](const Vec3& p) { return p.norm() - 0.12; };
    ball.centerOfMass = Vec3(0.3, 0.5, 0.5);
    ball.velocity = Vec3(1, 0, 0);
    ball.scripted = true;
    state.rigidBodies.push_back(ball);
    ball.centerOfMass = Vec3(0.7, 0.5, 0.5);
    ball.velocity = Vec3::Zero();
    ball.scripted = false;
    state.rigidBodies.push_back(ball);
    for (const RigidBody& body : state.rigidBodies)
        state.solidPhi = state.solidPhi.cwiseMin(sampleAtNodes(
            state.grid, [&](const Vec3& p) { return body.signedDistance(p); }));
    state.openFaceFractions = computeOpenFaceFractions(state.grid, state.solidPhi);
    StreamFunctionProjector().project(state, 0.01);

    EXPECT_EQ(state.rigidBodies[0].velocity, Vec3(1, 0, 0));
    EXPECT_EQ(state.rigidBodies[0].angularVelocity, Vec3::Zero());
    EXPECT_GT(state.rigidBodies[1].velocity.x(), 0.01);
    EXPECT_LT(maxLiquidDivergence(state), 1e-10);
}

TEST(StreamFunction, FreeBallInTheAirKeepsItsVelocity) {
    FluidState state = makeFullBoxWithFreeBall(16, 0.5);
    state.liquidPhi = sampleAtCells(state.grid, [](const Vec3& p) { return p.y() - 0.15; });
    state.rigidBodies.front().velocity = Vec3(0.2, -0.5, 0.1);
    state.rigidBodies.front().angularVelocity = Vec3(1, 0, 2);
    StreamFunctionProjector().project(state, 0.01);

    EXPECT_LT((state.rigidBodies.front().velocity - Vec3(0.2, -0.5, 0.1)).norm(), 1e-12);
    EXPECT_LT((state.rigidBodies.front().angularVelocity - Vec3(1, 0, 2)).norm(), 1e-12);
}

}
}
