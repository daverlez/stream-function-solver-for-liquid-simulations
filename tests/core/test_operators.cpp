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

}
}