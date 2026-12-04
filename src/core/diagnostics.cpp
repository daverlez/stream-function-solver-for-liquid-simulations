#include "core/diagnostics.hpp"
#include "core/projection/stream_function_projector.hpp"

#include <algorithm>
#include <cmath>
#include <iterator>

namespace sfs {

VecX cellDivergence(const FluidState& state) {
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();
    const Real invH = 1 / grid.cellSize();
    VecX div(grid.cellCount());
    VecX flux = state.openFaceFractions.cwiseProduct(state.u);

    if (!state.rigidBodies.empty()) {
        const SolidMotion solids = solidMotion(state, closedFaceMask(state));
        const VecX faceVelocity = solids.faceVelocity * bodyVelocities(state);
        flux.array() += (1 - state.openFaceFractions.array()) * faceVelocity.array();
    }

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                const Vec3i c(i, j, k);
                Real outflow = 0;
                for (int axis = 0; axis < 3; ++axis) {
                    const Index low = grid.faceIndex(axis, c);
                    const Index high = grid.faceIndex(axis, c + Vec3i::Unit(axis));
                    outflow += flux[high] - flux[low];
                }
                div[grid.cellIndex(c)] = outflow * invH;
            }

    return div;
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
                if (!state.isLiquidCell({i, j, k})) continue;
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
                if (state.isSolidCell({i, j, k})) continue;
                const Real liquidPhi = state.liquidPhi[grid.cellIndex(i, j, k)];
                filledCells += std::clamp(0.5 - liquidPhi / h, 0.0, 1.0);
            }

    return filledCells * h * h * h;
}

}