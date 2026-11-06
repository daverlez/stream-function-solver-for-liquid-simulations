#include <core/common/types.hpp>
#include <core/transport/semi_lagrangian.hpp>
#include <tbb/parallel_for.h>

#include "core/fluid_state.hpp"

namespace sfs {

void SemiLagrangian::initialize(FluidState& /*state*/) {}

void SemiLagrangian::afterProjection(FluidState& state, Real /*dt*/) {
    m_enforceBoundaries(state);
}

void SemiLagrangian::m_enforceBoundaries(FluidState& state) {
    const auto& grid = state.grid;
    const Vec3i res = grid.resolution();
    const auto isSolid = state.isSolidCell();

    for (int axis = 0; axis < 3; axis++) {
        const Vec3i faceRes = grid.faceResolution(axis);
        for (int k = 0; k < faceRes(2); k++) {
            for (int j = 0; j < faceRes(1); j++) {
                for (int i = 0; i < faceRes(0); i++) {
                    Vec3i high{i, j, k};
                    Vec3i low = high;
                    low(axis) -= 1;

                    const bool hasLow = low(axis) >= 0;
                    const bool hasHigh = high(axis) < res(axis);

                    // Faccia di bordo griglia o contro un solido → velocità nulla
                    if (!hasLow || !hasHigh || isSolid[grid.cellIndex(low)] ||
                        isSolid[grid.cellIndex(high)]) {
                        state.u(grid.faceIndex(axis, i, j, k)) = 0;
                    }
                }
            }
        }
    }
}

void SemiLagrangian::beforeProjection(FluidState& state, Real dt) {
    const auto& grid{state.grid};
    const auto& u{state.u};

    VecX newU = VecX::Zero(u.size());

    for (int axis = 0; axis < 3; axis++) {
        const Vec3i faceRes = grid.faceResolution(axis);
        tbb::parallel_for(0, faceRes(2), [&](int k) {
            for (int j = 0; j < faceRes(1); j++) {
                for (int i = 0; i < faceRes(0); i++) {
                    Vec3 position = grid.facePosition(axis, i, j, k);
                    Vec3 v1 = state.velocityAt(position);
                    Vec3 mid = position - 0.5 * dt * v1;
                    Vec3 v2 = state.velocityAt(mid);
                    Vec3 startingPos = position - dt * v2;

                    newU(grid.faceIndex(axis, i, j, k)) =
                        state.velocityComponentAt(axis, startingPos);
                }
            }
        });
    }
    state.u = std::move(newU);

    m_enforceBoundaries(state);
}
}