#include "core/projection/stream_function_projector.hpp"
#include "core/fluid_state.hpp"
#include "core/operators/operators.hpp"

namespace sfs {

namespace {
constexpr Real minOpenFaceFraction = 0.01;
}

std::vector<bool> closedFaceMask(const FluidState& state) {
    const MacGrid& grid = state.grid;
    const std::vector<bool> isSolid = state.solidMask();
    std::vector<bool> closedFaces(grid.faceCount());

    for (int axis = 0; axis < 3; axis++) {
        const Vec3i faceRes = grid.faceResolution(axis);
        for (int k = 0; k < faceRes[2]; k++)
            for (int j = 0; j < faceRes[1]; j++)
                for (int i = 0; i < faceRes[0]; i++) {
                    const Vec3i high(i, j, k);
                    const Vec3i low = high - Vec3i::Unit(axis);
                    const Index faceIdx = grid.faceIndex(axis, high);
                    closedFaces[faceIdx] =
                        low[axis] < 0 ||
                        high[axis] == faceRes[axis] - 1 ||
                        isSolid[grid.cellIndex(low)] ||
                        isSolid[grid.cellIndex(high)] ||
                        state.openFaceFractions[faceIdx] < minOpenFaceFraction;
                }
    }

    return closedFaces;
}

SparseMatrix streamFunctionProjection(const MacGrid& grid, const std::vector<bool>& closedFaces) {
    const auto isClosed = [&](int axis, const Vec3i& face) {
        const Vec3i faceRes = grid.faceResolution(axis);
        if ((face.array() < 0).any() || (face.array() >= faceRes.array()).any()) return false;
        return static_cast<bool>(closedFaces[grid.faceIndex(axis, face)]);
    };

    std::vector<Eigen::Triplet<Real>> triplets;
    Index unknowns = 0;

    for (int axis = 0; axis < 3; axis++) {
        const Vec3i edgeRes = grid.edgeResolution(axis);
        for (int k = 0; k < edgeRes[2]; k++)
            for (int j = 0; j < edgeRes[1]; j++)
                for (int i = 0; i < edgeRes[0]; i++) {
                    const Vec3i node(i, j, k);
                    bool fixed = false;
                    for (const int normal : {(axis + 1) % 3, (axis + 2) % 3}) {
                        const int across = 3 - axis - normal;
                        fixed =
                            fixed ||
                            isClosed(normal, node)  ||
                            isClosed(normal, node - Vec3i::Unit(across));
                    }
                    if (!fixed) triplets.emplace_back(grid.edgeIndex(axis, node), unknowns++, 1.0);
                }
    }

    SparseMatrix Z(grid.edgeCount(), unknowns);
    Z.setFromTriplets(triplets.begin(), triplets.end());
    return Z;
}

}