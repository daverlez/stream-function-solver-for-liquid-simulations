#include <vector>

#include <core/fluid_state.hpp>
#include <core/surface/level_set.hpp>
#include <core/surface/semi_lagr_surf.hpp>
#include <tbb/parallel_for.h>

#include "core/grid/interpolation.hpp"

namespace sfs {
void SemiLagrSurface::update(FluidState& state, Real dt) {
    const auto& grid{state.grid};
    const auto& res{grid.resolution()};

    const auto& oldPhi{state.liquidPhi};
    VecX newPhi(oldPhi.size());

    tbb::parallel_for(0, res(2), [&](int k) {
        for (int j = 0; j < res(1); j++) {
            for (int i = 0; i < res(0); i++) {
                Vec3 position = grid.cellCenter(i, j, k);

                Vec3 v1 = state.velocityAt(position);
                Vec3 mid = position - 0.5 * dt * v1;
                Vec3 v2 = state.velocityAt(mid);
                Vec3 startingPos = position - dt * v2;

                newPhi(grid.cellIndex(i, j, k)) = trilinearInter(startingPos, oldPhi, grid);
            }
        }
    });

    state.liquidPhi = std::move(newPhi);

    const std::vector<bool> isSolid = state.solidMask();
    extrapolateIntoSolids(grid, isSolid, state.liquidPhi, m_solidExtrapolationPasses);

    if (++m_stepsRedistance >= m_redistanceInterval) {
        redistance(grid, state.liquidPhi);
        m_stepsRedistance = 0;
    }
}
}
