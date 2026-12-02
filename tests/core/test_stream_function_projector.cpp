#include <gtest/gtest.h>

#include <Eigen/Geometry>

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

}
}
