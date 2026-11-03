#include <core/transport/semi_lagrangian.hpp>
#include <algorithm>
#include <cmath>

#include "core/fluid_state.hpp"

namespace sfs {
    static Real trilinearInter(Vec3 position, const VecX& values, const MacGrid& grid) {
        const auto& res{grid.resolution()};

        Vec3 adjustedPos = position - Vec3(0.5, 0.5, 0.5);

        int i{static_cast<int>(std::floor(adjustedPos(0)))};
        int j{static_cast<int>(std::floor(adjustedPos(1)))};
        int k{static_cast<int>(std::floor(adjustedPos(2)))};

        int i0 = std::clamp(i,   0, res(0) - 1);
        int j0 = std::clamp(j,   0, res(1) - 1);
        int k0 = std::clamp(k,   0, res(2) - 1);

        int i1 = std::clamp(i+1, 0, res(0) - 1);
        int j1 = std::clamp(j+1, 0, res(1) - 1);
        int k1 = std::clamp(k+1, 0, res(2) - 1);

        Real r{adjustedPos(0) - i};
        Real s{adjustedPos(1) - j};
        Real t{adjustedPos(2) - k};

        Real c000 = values(grid.cellIndex(i0, j0, k0));
        Real c100 = values(grid.cellIndex(i1, j0, k0));
        Real c010 = values(grid.cellIndex(i0, j1, k0));
        Real c110 = values(grid.cellIndex(i1, j1, k0));
        Real c001 = values(grid.cellIndex(i0, j0, k1));
        Real c101 = values(grid.cellIndex(i1, j0, k1));
        Real c011 = values(grid.cellIndex(i0, j1, k1));
        Real c111 = values(grid.cellIndex(i1, j1, k1));

        return (1 - r) * (1 - s) * (1 - t) * c000 +
               r       * (1 - s) * (1 - t) * c100 +
               (1 - r) * s       * (1 - t) * c010 +
               r       * s       * (1 - t) * c110 +
               (1 - r) * (1 - s) * t       * c001 +
               r       * (1 - s) * t       * c101 +
               (1 - r) * s       * t       * c011 +
               r       * s       * t       * c111;
    }
}

void sfs::SemiLagrangian::beforeProjection(FluidState& state, Real dt) {
    auto& orLiquidPhi{state.liquidPhi};
    const auto& orU{state.u};
    const auto& res{state.grid.resolution()};
    const auto& grid{state.grid};

    VecX density;
    density.resize(orLiquidPhi.size());

    for (int i{}; i < res(0); i++) {
        for (int j{}; j < res(1); j++){
            for (int k{}; k < res(2); k++) {
                Vec3 position{i + 0.5, j + 0.5, k + 0.5};

                Vec3 velocity;
                velocity.x() = 0.5 * (orU(grid.faceIndex(0, i, j, k)) + orU(grid.faceIndex(0, i + 1, j, k)));
                velocity.y() = 0.5 * (orU(grid.faceIndex(1, i, j, k)) + orU(grid.faceIndex(1, i, j + 1, k)));
                velocity.z() = 0.5 * (orU(grid.faceIndex(2, i, j, k)) + orU(grid.faceIndex(2, i, j, k + 1)));

                Vec3 startingPos = position - dt * velocity;

                Index idx{grid.cellIndex(i, j, k)};
                density(idx) = trilinearInter(startingPos, orLiquidPhi, grid);
            }
        }
    }
    state.liquidPhi = density;
}