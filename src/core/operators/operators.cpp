#include <vector>

#include "core/operators/operators.hpp"

namespace sfs {

SparseMatrix divergence(const MacGrid& grid) {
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

    SparseMatrix D(grid.cellCount(), grid.faceCount());
    D.setFromTriplets(triplets.begin(), triplets.end());
    return D;
}

}