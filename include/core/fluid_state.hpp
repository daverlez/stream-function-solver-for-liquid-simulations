#pragma once

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"
#include "core/particles/particles.hpp"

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
 *  - particles             FLIP particles; empty when transport does not use them.
 */
struct FluidState {
    MacGrid grid;
    VecX u;
    VecX liquidPhi;
    VecX solidPhi;
    VecX openFaceFractions;
    Particles particles;

    void allocate(const MacGrid& newGrid);

    Real velocityComponentAt(int axis, Vec3 position);
    Vec3 velocityAt(const Vec3& position);
};

}