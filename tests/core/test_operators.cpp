#include <gtest/gtest.h>

#include <functional>

#include "core/grid/mac_grid.hpp"
#include "core/operators/operators.hpp"

namespace sfs {
namespace {

MacGrid makeGrid() { return MacGrid(Vec3i(3, 4, 5), 0.5, Vec3(1, 2, 3)); }

/// Helper: given a vector field, samples components into grid faces.
VecX sampleFaces(const MacGrid& grid, const std::function<Vec3(const Vec3&)>& field) {
    VecX u(grid.faceCount());

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i res = grid.faceResolution(axis);
        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i)
                    u[grid.faceIndex(axis, i, j, k)] = field(grid.facePosition(axis, i, j, k))[axis];
    }
    return u;
}

/// Helper: given a vector field, samples components into grid edges.
VecX sampleEdges(const MacGrid& grid, const std::function<Vec3(const Vec3&)>& field) {
    VecX psi(grid.edgeCount());

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i res = grid.edgeResolution(axis);
        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i)
                    psi[grid.edgeIndex(axis, i, j, k)] =
                        field(grid.edgePosition(axis, i, j, k))[axis];
    }
    return psi;
}

/// Helper: given a scalar field, samples components into grid nodes.
VecX sampleNodes(const MacGrid& grid, const std::function<Real(const Vec3&)>& field) {
    VecX phi(grid.nodeCount());
    const Vec3i res = grid.nodeResolution();

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i)
                phi[grid.nodeIndex(i, j, k)] = field(grid.nodePosition(i, j, k));

    return phi;
}

/// Helper: given a scalar field, samples components into grid cells.
VecX sampleCells(const MacGrid& grid, const std::function<Real(const Vec3&)>& field) {
    VecX p(grid.cellCount());
    const Vec3i& res = grid.resolution();

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i)
                p[grid.cellIndex(i, j, k)] = field(grid.cellCenter(i, j, k));

    return p;
}

TEST(Operators, DivergenceShape) {
    const MacGrid grid = makeGrid();
    const SparseMatrix D = divergence(grid);

    EXPECT_EQ(D.rows(), grid.cellCount());
    EXPECT_EQ(D.cols(), grid.faceCount());
    EXPECT_EQ(D.nonZeros(), 6 * grid.cellCount());
}

TEST(Operators, DivergenceOfLinearField) {
    const MacGrid grid = makeGrid();
    const VecX u = sampleFaces(grid,
        [](const Vec3& p) { return Vec3(2 * p.x(), -p.y(), 3 * p.z()); });

    // The expected divergence is 4 everywhere.
    const VecX div = divergence(grid) * u;
    EXPECT_LT((div - VecX::Constant(grid.cellCount(), 4.0)).cwiseAbs().maxCoeff(), 1e-10);
}

TEST(Operators, CurlShape) {
    const MacGrid grid = makeGrid();
    const SparseMatrix C = curl(grid);

    EXPECT_EQ(C.rows(), grid.faceCount());
    EXPECT_EQ(C.cols(), grid.edgeCount());
    EXPECT_EQ(C.nonZeros(), 4 * grid.faceCount());
}

TEST(Operators, CurlOfLinearField) {
    const MacGrid grid = makeGrid();
    const VecX psi = sampleEdges(grid, [](const Vec3& p) {
          return Vec3(2 * p.z() + 7 * p.y(), 3 * p.x() + 11 * p.z(), 5 * p.y() + 13 * p.x());
    });
    const VecX expected = sampleFaces(grid,
        [](const Vec3&) { return Vec3(-6, -11, -4); });

    const VecX u = curl(grid) * psi;
    EXPECT_LT((u - expected).cwiseAbs().maxCoeff(), 1e-10);
}

TEST(Operators, DivergenceOfCurlIsZero) {
    const MacGrid grid = makeGrid();
    const SparseMatrix DC = divergence(grid) * curl(grid);

    EXPECT_LT(DC.norm(), 1e-12);
}

TEST(Operators, NodeGradientShape) {
    const MacGrid grid = makeGrid();
    const SparseMatrix G = nodeGradient(grid);

    EXPECT_EQ(G.rows(), grid.edgeCount());
    EXPECT_EQ(G.cols(), grid.nodeCount());
    EXPECT_EQ(G.nonZeros(), 2 * grid.edgeCount());
}

TEST(Operators, NodeGradientOfLinearField) {
    const MacGrid grid = makeGrid();
    const VecX phi = sampleNodes(grid,
        [](const Vec3& p) { return 2 * p.x() - 3 * p.y() + 5 * p.z(); });
    const VecX expected = sampleEdges(grid,
        [](const Vec3&) { return Vec3(2, -3, 5);});

    const VecX grad = nodeGradient(grid) * phi;
    EXPECT_LT((grad - expected).cwiseAbs().maxCoeff(), 1e-10);
}

TEST(Operators, CurlOfNodeGradientIsZero) {
    const MacGrid grid = makeGrid();
    const SparseMatrix CG = curl(grid) * nodeGradient(grid);

    EXPECT_LT(CG.norm(), 1e-12);
}

TEST(Operators, CellGradientShape) {
    const MacGrid grid = makeGrid();
    const SparseMatrix G = cellGradient(grid);

    EXPECT_EQ(G.rows(), grid.faceCount());
    EXPECT_EQ(G.cols(), grid.cellCount());
    EXPECT_EQ(G.nonZeros(), 6 * grid.cellCount());
}

TEST(Operators, CellGradientOfLinearField) {
    // Test on interior faces
    const MacGrid grid = makeGrid();
    const VecX p = sampleCells(grid,
        [](const Vec3& p) { return 2 * p.x() - 3 * p.y() + 5 * p.z(); });
    const Vec3 expected(2, -3, 5);

    const VecX grad = cellGradient(grid) * p;

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i res = grid.faceResolution(axis);
        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i) {
                    const Vec3i n(i, j, k);
                    if (n[axis] == 0 || n[axis] == res[axis] - 1) continue;
                    EXPECT_NEAR(grad[grid.faceIndex(axis, n)], expected[axis], 1e-10);
                }
    }
}

}
}