#include "core/fluid_state.hpp"

#include <algorithm>
#include <array>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"
#include "core/grid/sampling.hpp"

namespace sfs {

void FluidState::allocate(const MacGrid& newGrid) {
    grid = newGrid;
    u = VecX::Zero(grid.faceCount());
    liquidPhi = VecX::Zero(grid.cellCount());
    solidPhi = VecX::Zero(grid.nodeCount());
    openFaceFractions = VecX::Ones(grid.faceCount());
    psi.resize(0);
    particles.clear();

    staticSolidPhi = VecX::Zero(grid.nodeCount());
}

Real FluidState::velocityComponentAt(int axis, Vec3 position) const {
    Vec3 off(0.5, 0.5, 0.5);
    off(axis) = 0.0;

    const Vec3i dim{grid.faceResolution(axis)};
    Vec3 q = (position - grid.origin()) / grid.cellSize() - off;

    for (int a = 0; a < 3; ++a) q(a) = std::clamp(q(a), Real(0), Real(dim(a) - 1));

    // low face
    int i = std::min(static_cast<int>(q(0)), std::max(dim(0) - 2, 0));
    int j = std::min(static_cast<int>(q(1)), std::max(dim(1) - 2, 0));
    int k = std::min(static_cast<int>(q(2)), std::max(dim(2) - 2, 0));
    Real r = q(0) - i, s = q(1) - j, t = q(2) - k;

    // high face
    const int i1 = std::min(i + 1, dim(0) - 1);
    const int j1 = std::min(j + 1, dim(1) - 1);
    const int k1 = std::min(k + 1, dim(2) - 1);

    auto at = [&](int a, int b, int c) { return u(grid.faceIndex(axis, a, b, c)); };

    // trilinear interpolation
    return (1 - r) * (1 - s) * (1 - t) * at(i, j, k) + r * (1 - s) * (1 - t) * at(i1, j, k) +
           (1 - r) * s * (1 - t) * at(i, j1, k) + r * s * (1 - t) * at(i1, j1, k) +
           (1 - r) * (1 - s) * t * at(i, j, k1) + r * (1 - s) * t * at(i1, j, k1) +
           (1 - r) * s * t * at(i, j1, k1) + r * s * t * at(i1, j1, k1);
}

Vec3 FluidState::velocityAt(const Vec3& position) const {
    return {velocityComponentAt(0, position), velocityComponentAt(1, position),
            velocityComponentAt(2, position)};
}

Vec3 FluidState::streamFunctionAt(const Vec3& position) const {
    if (psi.size() != grid.edgeCount()) return Vec3::Zero();

    Vec3 result;
    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i dim = grid.edgeResolution(axis);
        Vec3 q = (position - grid.origin()) / grid.cellSize();
        q[axis] -= 0.5;
        q = q.cwiseMax(Vec3::Zero()).cwiseMin((dim - Vec3i::Ones()).cast<Real>());
        const Vec3i low = q.cast<int>().cwiseMin((dim - Vec3i::Constant(2)).cwiseMax(0));
        const Vec3 t = q - low.cast<Real>();

        Real value = 0;
        for (int corner = 0; corner < 8; ++corner) {
            const Vec3i offset(corner & 1, (corner >> 1) & 1, corner >> 2);
            const Vec3i edge = (low + offset).cwiseMin(dim - Vec3i::Ones());
            Real weight = 1;
            for (int a = 0; a < 3; ++a) weight *= offset[a] ? t[a] : 1 - t[a];
            value += weight * psi(grid.edgeIndex(axis, edge));
        }
        result[axis] = value;
    }
    return result;
}
bool FluidState::isSolidCell(const Vec3i& cell) const {
    Real sum{};
    for (int a{}; a <= 1; a++)
        for (int b{}; b <= 1; b++)
            for (int c{}; c <= 1; c++) sum += solidPhi(grid.nodeIndex(cell + Vec3i(a, b, c)));
    return sum / 8 < 0;
}

bool FluidState::isLiquidCell(const Vec3i& cell) const {
    return !isSolidCell(cell) && liquidPhi(grid.cellIndex(cell)) < 0;
}

std::vector<bool> FluidState::solidMask() const {
    const auto res{grid.resolution()};
    std::vector<bool> result(grid.cellCount());

    for (int k{}; k < res(2); k++)
        for (int j{}; j < res(1); j++)
            for (int i{}; i < res(0); i++) result[grid.cellIndex(i, j, k)] = isSolidCell({i, j, k});

    return result;
}

std::vector<bool> FluidState::liquidMask(const std::vector<bool>& solidMask) const {
    const auto cellCount{grid.cellCount()};
    std::vector<bool> result(cellCount);

    for (Index cell = 0; cell < cellCount; ++cell)
        result[cell] = !solidMask[cell] && liquidPhi(cell) < 0;

    return result;
}
void FluidState::updateSolids() {
    solidPhi = staticSolidPhi;
    for (const RigidBody& body : rigidBodies) {
        solidPhi = solidPhi.cwiseMin(
            sampleAtNodes(grid, [&](const Vec3& p) {
                return body.signedDistance(p);
            })
        );
    }

    openFaceFractions = computeOpenFaceFractions(grid, solidPhi);
}

}
