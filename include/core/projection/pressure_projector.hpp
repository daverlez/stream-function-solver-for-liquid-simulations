#pragma once

#include <core/common/types.hpp>
#include <core/grid/mac_grid.hpp>
#include <core/projection/projector.hpp>

#include "core/fluid_state.hpp"

namespace sfs {
class PressureProjector : public Projector {
public:
    ProjectionStats project(FluidState& state, Real dt) override;

private:
    static VecX m_solvedLiquidPhi(const FluidState& state, const std::vector<bool>& isSolid);

    static VecX m_computeWeights(const FluidState& state, const std::vector<bool>& isSolid);

    static VecX m_computeRHS(const FluidState& state, const VecX& weights,
                             const std::vector<Index>& dof, Index numLiquidCells);
    static void m_updateVelocity(FluidState& state, const VecX& pressure,
                                 const std::vector<Index>& dof, const VecX& weights,
                                 const VecX& liquidPhi);

    static std::pair<SparseMatrix, std::vector<Index>> m_buildLiquidMatrix(
        const MacGrid& grid, const std::vector<bool>& isLiquid, const VecX& weights,
        const VecX& liquidPhi);

    // TODO : What is the rho of the fluid
    static constexpr Real m_rho{1.0};
    static constexpr int m_extrapolationLayers{4};
    static constexpr Real m_solverTolerance{1e-6};
    static constexpr Real m_occupiedCellDepth{0.5};

    VecX m_previousPressure;
};
}
