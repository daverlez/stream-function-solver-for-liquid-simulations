#pragma once

#include <vector>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"

#include "projector.hpp"

namespace sfs {

struct FluidState;

/*
 * Returns one flag per face: true if no velocity may cross it. A face is closed if:
 *  - it lies on the boundary of the grid
 *  - one of its two cells is solid (FluidState::isSolidCell)
 *  - if less than 1% of its area is open (Section 5.1 from the paper)
 */
std::vector<bool> closedFaceMask(const FluidState& state);

/*
 * The matrix [Z] from the paper (equation 15) for static solids (TODO revise in the future)
 * Size: edgeCount x unknowns, mapping unknowns of the stream function solve to psi on every edge.
 * Every edge on the border of a closed surface is fixed to zero, so the curl of psi vanishes on
 * closed faces; other edges get their own unknown (single 1 in in the corresponding slot).
 *
 * (TODO when implementing rigid body coupling: in solids, switch to setting psi to gradient of
 * scalar field, following paper implementation).
 */
SparseMatrix streamFunctionBasis(const MacGrid& grid, const std::vector<bool>& closedFaces);

class StreamFunctionProjector : public Projector {
public:
    /*
     * Projection with a stream function: solvers for psi on the edges and sets u = curl psi.
     *
     * (TODO: the current version treats the whole domain as liquid. Free surface to be added)
     */
    ProjectionStats project(FluidState& state, Real dt) override;
private:
    static constexpr Real m_solverTolerance = 1e-6;
}

}