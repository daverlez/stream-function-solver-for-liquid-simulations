#include <vector>

#include "core/operators/operators.hpp"

namespace sfs {

SparseMatrix divergence(const MacGrid& grid) {
    auto triplets{divergenceTriplets(grid)};

    SparseMatrix D(grid.cellCount(), grid.faceCount());
    D.setFromTriplets(triplets.begin(), triplets.end());
    return D;
}

std::vector<Eigen::Triplet<Real>> divergenceTriplets(const MacGrid& grid) {
    const Vec3i& res = grid.resolution();
    const Real invH = 1.0 / grid.cellSize();

    std::vector<Eigen::Triplet<Real>> triplets;
    triplets.reserve(6 * grid.cellCount());

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                const Index cell = grid.cellIndex(i, j, k);
                for (int axis = 0; axis < 3; ++axis) {
                    Vec3i high(i, j, k);
                    ++high[axis];
                    // low = (i, j, k)

                    triplets.emplace_back(cell,
                        grid.faceIndex(axis, high[0], high[1], high[2]), invH);
                    triplets.emplace_back(cell,
                        grid.faceIndex(axis, i, j, k), -invH);
                }
            }

    return triplets;
}

SparseMatrix curl(const MacGrid& grid) {
    const Real invH = 1.0 / grid.cellSize();

    std::vector<Eigen::Triplet<Real>> triplets;
    triplets.reserve(4 * grid.faceCount());

    for (int a = 0; a < 3; ++a) {
        const int b = (a + 1) % 3;
        const int c = (a + 2) % 3;
        const Vec3i eb = Vec3i::Unit(b);
        const Vec3i ec = Vec3i::Unit(c);
        const Vec3i res = grid.faceResolution(a);

        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i) {
                    const Vec3i n(i, j, k);
                    const Index face = grid.faceIndex(a, n);

                    triplets.emplace_back(face, grid.edgeIndex(b, n), invH);
                    triplets.emplace_back(face, grid.edgeIndex(c, n + eb), invH);
                    triplets.emplace_back(face, grid.edgeIndex(b, n + ec), -invH);
                    triplets.emplace_back(face, grid.edgeIndex(c, n), -invH);
                }
    }

    SparseMatrix C(grid.faceCount(), grid.edgeCount());
    C.setFromTriplets(triplets.begin(), triplets.end());
    return C;
}

SparseMatrix nodeGradient(const MacGrid& grid) {
    const Real invH = 1.0 / grid.cellSize();

    std::vector<Eigen::Triplet<Real>> triplets;
    triplets.reserve(2 * grid.edgeCount());

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i e = Vec3i::Unit(axis);
        const Vec3i res = grid.edgeResolution(axis);

        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i) {
                    const Vec3i n(i, j, k);
                    const Index edge = grid.edgeIndex(axis, n);
                    triplets.emplace_back(edge, grid.nodeIndex(n + e), invH);
                    triplets.emplace_back(edge, grid.nodeIndex(n), -invH);
                }
    }

    SparseMatrix G(grid.edgeCount(), grid.nodeCount());
    G.setFromTriplets(triplets.begin(), triplets.end());
    return G;
}

SparseMatrix cellGradient(const MacGrid& grid) {
    SparseMatrix G = divergence(grid).transpose();
    G *= -1;
    return G;
}

}