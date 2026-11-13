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

}
