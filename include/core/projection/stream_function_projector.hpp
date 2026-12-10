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
 * How the bodies move the faces and edges they cover, as matrices to multiply by bodyVelocities:
 *  * faceVelocity      velocity of the body at the face whose center is inside a body
 *                      or closer than 0.75h (constexpr in .cpp) to it; 0 on other faces.
 *  * psi               rigid stream function of the body on the four edges around those of
 *                      such faces, so that the curl of psi is faceVelocity there; 0 on other edges.
 *
 * A face within reach of several bodies moves with the nearest one, and an edge around closed faces
 * of several bodies with the first of them, so that their velocities never add up.
 */
struct SolidMotion {
    SparseMatrix faceVelocity;
    SparseMatrix psi;
};

/*
 * The velocities of all the bodies of the state, one after the other: (w, u_c) of each body.
 */
VecX bodyVelocities(const FluidState& state);

/*
 * Inverse of bodyVelocities: writes (w, u_c) of each body back into the state.
 */
void setBodyVelocities(FluidState& state, const VecX& velocities);

SolidMotion solidMotion(const FluidState& state, const std::vector<bool>& closedFaces);


class StreamFunctionProjector : public Projector {
public:
    explicit StreamFunctionProjector(Real solverTolerance = 1e-6)
        : m_solverTolerance(solverTolerance) {}

    /*
     * Projection with a stream function: solves for psi on the edges and sets u = curl psi, which
     * is divergence free in every liquid cell, regardless of the accuracy of the solve. The free
     * rigid bodies are solved for in the same system (Section 4.3 from the paper).
     *
     * The unknowns are x, psi on the free edges, and dy, the change of the velocities y = (w, uc)
     * of the free bodies; psi = Z x + B y. They minimize the kinetic energy of the liquid and of
     * the bodies, with the divergence of psi as a regularizer (equations 9-12 from the paper):
     *
     *          [ K              (C Z)^T R G ] [ x  ]   [ (C Z)^T R t ]
     *          [ G^T R (C Z)    G^T R G + M ] [ dy ] = [ G^T R t     ]
     *
     *  - C, D          curl and edge-to-node divergence
     *  - rho, A        face and node densities (liquidDensities), open fraction of each face
     *  - R             rho / A on the open faces, 0 on the closed ones
     *  - K             (C Z)^T R (C Z) + (D Z)^T [rho W] (D Z), with W 1 on nodes whose edges are
     *                  all unknowns and 0 next to solids, where the regularizer is dropped
     *  - B, V          psi and face velocities of the bodies per unit of y (solidMotion)
     *  - G             C B - (1 - A) V for the free bodies: the flux their velocities move
     *  - t             A u* - (C B - (1 - A) V) y, with y before the projection
     *  - M             density of each free body times V^T V over the faces it covers (all of a
     *                  closed face, 1 - A of an open one): a body as dense as the liquid stays put
     *
     * Scripted bodies keep their velocities. Afterwards, u = (C psi - (1 - A) V y) / A on open
     * faces and V y on closed ones.
     *
     * Z, C Z, D Z and W only depend on the solids: they are computed on the first call and again
     * only when the closed faces change.
     */
    ProjectionStats project(FluidState& state, Real dt) override;

private:
    void m_updateBasis(const MacGrid& grid, const std::vector<bool>& closedFaces);

    static constexpr Index m_maxIterations = 1000;
    static constexpr int m_extrapolationLayers = 4;

    Real m_solverTolerance;
    std::vector<bool> m_closedFaces;
    SparseMatrix m_Z;
    SparseMatrix m_curl;
    SparseMatrix m_curlZ;
    SparseMatrix m_divergenceZ;
    VecX m_regularizerWeights;
};

}
