#include <core/common/types.hpp>
#include <core/transport/semi_lagrangian.hpp>

#include "core/fluid_state.hpp"

namespace sfs {
namespace {
Real trilinearInter(Vec3 position, const VecX& values, const MacGrid& grid) {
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


void SemiLagrangian::initialize(FluidState& /*state*/) {

}

void SemiLagrangian::afterProjection(FluidState& /*state*/, Real /*dt*/) {

}

VecX SemiLagrangian::m_advectPhi(FluidState& state, Real dt) {
    const auto& grid{state.grid};
    const auto& res{grid.resolution()};

    const auto& oldPhi{state.liquidPhi};
    VecX newPhi;
    newPhi.resize(oldPhi.size());
    for (int i{}; i < res(0); i++) {
        for (int j{}; j < res(1); j++) {
            for (int k{}; k < res(2); k++) {
                Vec3 position{i + 0.5, j + 0.5, k + 0.5};
                Vec3 v1{state.velocityAt(position)};

                Vec3 mid{position - 0.5*dt*v1};
                Vec3 v2{state.velocityAt(mid)};

                Vec3 startingPos{position - dt*v2};

                newPhi(grid.cellIndex(i, j, k)) = trilinearInter(startingPos, oldPhi, grid);
            }
        }
    }
    return newPhi;
}

VecX SemiLagrangian::m_advectU(FluidState& state, Real dt) {
    const auto& grid{state.grid};
    const auto& u{state.u};

    VecX newU;
    newU.resize(u.size());

    for (int d{}; d < 3; d++) {
        const Vec3i faceRes{grid.faceResolution(d)};

        Vec3 offset(0.5, 0.5, 0.5);
        offset(d) = 0.0;

        for (int i{}; i < faceRes(0); i++) {
            for (int j{}; j < faceRes(1); j++) {
                for (int k{}; k < faceRes(2); k++) {
                    Vec3 position = Vec3(i, j, k) + offset;
                    Vec3 v1{state.velocityAt(position)};

                    Vec3 mid{position - 0.5*dt*v1};
                    Vec3 v2{state.velocityAt(mid)};

                    Vec3 startingPos{position - dt*v2};
                    newU(grid.faceIndex(d, i, j, k)) = state.velocityComponentAt(d, startingPos);
                }
            }
        }

    }

    return newU;
}
void SemiLagrangian::m_enforceBoundaries(FluidState& state) {
    constexpr Real eps{1e-6};

    //if the face is a wall, set its velocity to zero
    for (Index f=0; f < state.u.size(); f++) {
        if (state.openFaceFractions(f) <= eps)
            state.u(f) = 0;
    }

}

void SemiLagrangian::beforeProjection(FluidState& state, Real dt) {

    //advect velocity
    auto newU = m_advectU(state, dt);

    //advect Phi
    auto newPhi = m_advectPhi(state, dt);

    state.liquidPhi = std::move(newPhi);
    state.u = std::move(newU);

    m_enforceBoundaries(state);

}
}