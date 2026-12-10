#pragma once

#include <vector>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"

namespace sfs {

/*
 * Gives solid cells a level-set value taken from the non-solid cells next to them, one layer per
 * pass: each solid cell with non-solid (or already filled) face neighbours takes their average.
 * Non-solid cells are left untouched.
 *
 * Solid cells are never advected meaningfully (the velocity there is zero), so without this they
 * keep stale values that leak into the fluid through interpolation and show up as liquid stuck to
 * the walls.
 */
void extrapolateIntoSolids(const MacGrid& grid, const std::vector<bool>& isSolid, VecX& phi,
                           int passes);

/*
 * Turns the cell-centred phi back into a signed distance (|grad phi| = 1) without moving its zero
 * level, and keeps the sign of every cell.
 *
 *  1. Cells with a neighbour of opposite sign get the distance to the zero level, estimated from
 *     where phi crosses zero between the two cell centres (linear interpolation), combined over
 *     the three axes as the distance to a plane through those crossings. These cells are frozen.
 *  2. All other cells are filled by fast sweeping: eight passes over the grid, one per diagonal
 *     direction, each solving |grad phi| = 1 from the neighbours already computed. The eight
 *     passes are run twice.
 *
 * If phi has no zero crossing, it is left unchanged.
 */
void redistance(const MacGrid& grid, VecX& phi);

/*
 * Like redistance, but only near the zero level, for when nothing farther matters: the cells of
 * step 1 and the `layers` layers of face neighbours around them get the distance, filled layer by
 * layer outwards (twice), and all other cells get (layers + 1) h, with their sign kept. Its cost
 * grows with the area of the zero level, not with the size of the grid.
 */
void redistanceNearZero(const MacGrid& grid, VecX& phi, int layers);

}
