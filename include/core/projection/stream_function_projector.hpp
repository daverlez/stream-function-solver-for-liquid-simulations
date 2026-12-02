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
 *  - if less than 1% of its area is open (Section 5.1 from the paper)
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

/*
 * The stream function of a rigid motion (equation 14 in the paper, without the gradient of
 * the scalar field), as a matrix. relPosition is the vector from the center of mass to the point
 * (x_rel in the paper).
 *
 * Note: The u_c bloc has the opposite sign of the paper, whose version gives the velocity
 * w x x_rel - u_c.
 */
Eigen::Matrix<Real, 3, 6> rigidStreamFunction(const Vec3& relPosition);

/*
 *  * faceVelocity      velocity of the body at the face whose center is inside a body
 *                      or closer than 0.75h (constexpr in .cpp) to it; 0 on other faces.
 *  * psi               rigid stream function of the body on the four edges around those of
 *                      such faces, so that the curl of psi is faceVelocity there; 0 on other edges.
 */
struct SolidMotion {
    VecX faceVelocity;
    VecX psi;
};

SolidMotion solidMotion(const FluidState& state, const std::vector<bool>& closedFaces);


class StreamFunctionProjector : public Projector {
public:
    explicit StreamFunctionProjector(Real solverTolerance = 1e-6)
        : m_solverTolerance(solverTolerance) {}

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
     * Z, C Z, D Z and W only depend on the solids: as in Algorithm 1 from the paper, they are
     * computed on the first call and again only when the closed faces change.
     *
     * Eigen's conjugate gradient with a MIC(0) preconditioner solves for the change of psi from
     * the previous step (equation 19 from the paper), so its stopping test ||r|| < tol ||b||
     * becomes the one of the paper, ||r|| / ||r0|| < solverTolerance. The paper uses 1e-4; here it
     * makes the dam break unstable (with semi-Lagrangian advection), so the default is 1e-6.
     * Unknowns in the air have a zero row and are left out of the solve. Afterwards, psi is reset
     * to 0 on every edge that does not border a face with liquid: it only moves air, whose
     * velocities are extrapolated anyway, and only the regularizer holds it. Through the warm
     * start it would otherwise grow without bound and, once the liquid reaches it, make ||r0||
     * so large that the relative tolerance leaves errors of several percent.
     *
     * psi is kept in state.psi, so that it is recorded with the other fields. On open faces,
     * u = (C psi) / A. Faces not touching any liquid cell then get velocities
     * extrapolated from the liquid, as in the pressure projector (Section 5.3 from the paper).
     */
    ProjectionStats project(FluidState& state, Real dt) override;

private:
    void m_updateBasis(const MacGrid& grid, const std::vector<bool>& closedFaces);

    static constexpr Index m_maxIterations = 1000;
    static constexpr int m_extrapolationLayers = 4;

    Real m_solverTolerance;
    std::vector<bool> m_closedFaces;
    SparseMatrix m_Z;
    SparseMatrix m_curlZ;
    SparseMatrix m_divergenceZ;
    VecX m_regularizerWeights;
};

}
