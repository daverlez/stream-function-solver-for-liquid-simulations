#pragma once

#include <vector>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"
#include "core/particles/particles.hpp"
#include "core/rigid_body.hpp"

namespace sfs {

/*
 * The data shared by all simulation stages. Every field is a flat vector indexed by the grid:
 *
 *  - u                     one value per face: the velocity component normal to the face
 *  - liquidPhi             one value per cell: signed distance to the liquid surface, negative
 *                          inside the liquid
 *  - solidPhi              one value per node: signed distance to the solids, negative inside them
 *  - openFaceFractions     one value per face: the fraction of the face area not covered by solids
 *                          (1 = fully open, 0 = wall
 *  - psi                   one value per edge: the stream function of the last projection, each
 *                          edge storing its component along the edge; empty when the projector
 *                          does not compute one
 *  - particles             FLIP particles; empty when transport does not use them.
 */
struct FluidState {
    MacGrid grid;
    VecX u;
    VecX liquidPhi;
    VecX solidPhi;
    VecX openFaceFractions;
    VecX psi;
    Particles particles;
    std::vector<RigidBody> rigidBodies;
    VecX staticSolidPhi;

    void allocate(const MacGrid& newGrid);

    /*
     *  Returns the `axis` component of the velocity at an arbitrary world position,
     *  by trilinear interpolation of the face values stored in `u`.                    *
     */
    [[nodiscard]] Real velocityComponentAt(int axis, Vec3 position) const;

    /*
     * Returns the full velocity vector (u, v, w) at an arbitrary world positio
     */
    [[nodiscard]] Vec3 velocityAt(const Vec3& position) const;

    /*
     * Returns the stream function at an arbitrary world position, by trilinear interpolation of
     * the edge values stored in `psi`: each component from the edges along its axis. Zero when
     * psi is empty.
     */
    [[nodiscard]] Vec3 streamFunctionAt(const Vec3& position) const;

    /*
     * The single definition of solid and liquid cells, used by the solver, the diagnostics and the
     * viewer alike.
     *
     *  - solid     solidPhi averaged over the 8 corners of the cell (its value at the cell centre,
     *              by trilinear interpolation) is negative.
     *  - liquid    not solid, and liquidPhi at the cell centre is negative. The solid test matters
     *              because liquid shapes reach into the walls on purpose.
     *
     * The masks answer the same questions for every cell, in the grid's linear order.
     */
    [[nodiscard]] bool isSolidCell(const Vec3i& cell) const;
    [[nodiscard]] bool isLiquidCell(const Vec3i& cell) const;
    [[nodiscard]] std::vector<bool> solidMask() const;
    [[nodiscard]] std::vector<bool> liquidMask(const std::vector<bool>& solidMask) const;

    void updateSolids();
};

}
