#include <algorithm>
#include <cmath>

#include "core/diagnostics.hpp"
#include "core/operators/operators.hpp"

namespace sfs {

namespace {

Real solidPhiAtCell(const FluidState& state, int i, int j, int k) {
    Real sum = 0;
    for (int dk = 0; dk <= 1; ++dk)
        for (int dj = 0; dj <= 1; ++dj)
            for (int di = 0; di <= 1; ++di)
                sum += state.solidPhi[state.grid.nodeIndex(i + di, j + dj, k + dk)];

    sum /= 8;
    return sum;
}

}

bool isLiquidCell(const FluidState& state, int i, int j, int k) {
    const Real liquidPhi = state.liquidPhi[state.grid.cellIndex(i, j, k)];
    return liquidPhi < 0 && solidPhiAtCell(state, i, j, k) > 0;
}

VecX cellDivergence(const FluidState& state) {
    const VecX flux = state.openFaceFractions.cwiseProduct(state.u);
    return divergence(state.grid) * flux;
}

std::vector<Vec3> cellVelocities(const FluidState& state) {
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();
    std::vector<Vec3> velocities(grid.cellCount());

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                const Vec3i n(i, j, k);
                Vec3& velocity = velocities[grid.cellIndex(n)];
                for (int axis = 0; axis < 3; ++axis) {
                    const Index lo = grid.faceIndex(axis, n);
                    const Index hi = grid.faceIndex(axis, n + Vec3i::Unit(axis));
                    velocity[axis] = 0.5 * (state.u[lo] + state.u[hi]);
                }
            }

    return velocities;
}

VecX cellSpeeds(const FluidState& state) {
    const std::vector<Vec3> velocities = cellVelocities(state);
    VecX speeds(state.grid.cellCount());
    for (int i = 0; i < speeds.size(); ++i) speeds[i] = velocities[i].norm();

    return speeds;
}

Real maxLiquidDivergence(const FluidState& state) {
    const VecX div = cellDivergence(state);
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();
    Real maxDivergence = 0;

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                if (!isLiquidCell(state, i, j, k)) continue;
                maxDivergence = std::max(maxDivergence, std::abs(div[grid.cellIndex(i, j, k)]));
            }

    return maxDivergence;
}

Real liquidVolume(const FluidState& state) {
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();
    const Real h = grid.cellSize();
    Real filledCells = 0;

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                if (solidPhiAtCell(state, i, j, k) <= 0) continue;
                const Real liquidPhi = state.liquidPhi[grid.cellIndex(i, j, k)];
                filledCells += std::clamp(0.5 - liquidPhi / h, 0.0, 1.0);
            }

    return filledCells * h * h * h;
}

}