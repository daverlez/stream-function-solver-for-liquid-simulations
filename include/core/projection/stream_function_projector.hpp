#pragma once

#include <vector>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"
#include "core/projection/projector.hpp"

namespace sfs {

struct FluidState;

/*
 * Returns one flag per face: true if no velocity may cross it. A face is closed if:
 *  - it lies on the boundary of the grid
 *  - one of its two cells is solid (FluidState::isSolidCell)
 *  - less than 1% of its area is open (Section 5.1 from the paper)
 */
std::vector<bool> closedFaceMask(const FluidState& state);

/*
 * The matrix [Z] from the paper (equation 15) for static solids (TODO revise in the future)
 * Size: edgeCount x unknowns, mapping unknowns of the stream function solve to psi on every edge.
 * Every edge on the border of a closed face is fixed to zero, so the curl of psi vanishes on
 * closed faces; other edges get their own unknown (single 1 in the corresponding slot).
 *
 * (TODO when implementing rigid body coupling: in solids, switch to setting psi to gradient of
 * scalar field, following paper implementation).
 */
SparseMatrix streamFunctionBasis(const MacGrid& grid, const std::vector<bool>& closedFaces);

/*
 * Densities relative to the liquid density (Sections 3 and 5.1 from the paper): 1 in the liquid,
 * 0 in the air, in between close to the surface.
 *
 *  - faces             liquid part of the segment between the centers of the two cells, computed
 *                      from liquidPhi (ghost fluid style, as in the pressure projector). At least
 *                      1% if one of the two cells is liquid, 0 otherwise: only the faces whose
 *                      velocity is kept get a density, the others are extrapolated
 *  - nodes             average liquid fraction of the 8 cells around the node, each one estimated
 *                      as clamp(0.5 - liquidPhi / h, 0, 1), set to 0 if below 1%. Only used to
 *                      weight the regularizer, which does not change the velocity
 *
 * Faces and nodes on the boundary of the grid get 0.
 */
struct Densities {
    VecX faces;
    VecX nodes;
};

Densities liquidDensities(const FluidState& state);

class StreamFunctionProjector : public Projector {
public:
    /*
     * Projection with a stream function: solves for psi on the edges and sets u = curl psi, which
     * is divergence free in every liquid cell, regardless of the accuracy of the solve.
     *
     * psi = Z x minimizes the kinetic energy of u* - curl psi, with the divergence of psi as a
     * regularizer (equations 9-12 from the paper):
     *
     *          (Z^T C^T [rho / A] C Z + Z^T D^T [rho W] D Z) x = Z^T C^T [rho] u*
     *
     *  - C, D          curl and edge-to-node divergence
     *  - rho           face and node densities (liquidDensities)
     *  - A             open fraction of each face
     *  - W             1 on nodes whose edges are all unknowns, 0 next to solids, where the
     *                  regularizer is dropped (as in the paper)
     *
     * On open faces, u = (C psi) / A. Unknowns in the air have a zero row: they keep psi from the
     * previous step, and the solve starts from the previous psi (equation 16 from the paper).
     * Faces not touching any liquid cell then get velocities extrapolated from the liquid, as in
     * the pressure projector (Section 5.3 from the paper).
     */
    ProjectionStats project(FluidState& state, Real dt) override;

private:
    static constexpr Real m_solverTolerance = 1e-6;
    static constexpr int m_extrapolationLayers = 4;

    VecX m_psi;
};

}