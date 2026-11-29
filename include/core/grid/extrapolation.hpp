#pragma once

#include <vector>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"

namespace sfs {

/*
 * Extends the face velocities u from the liquid into the air, one layer of faces per pass.
 *
 * Every face is classified from the two cells it separates:
 *  - fixed     on the domain boundary or next to a solid cell. Left untouched.
 *  - known     next to at least one liquid cell. Left untouched, used as a source.
 *  - unknown   between two air cells.
 *
 * In each pass, every unknown face that has known neighbours (the six faces of the same axis next
 * to it) takes their average and becomes known. Faces still unknown after all passes are set to
 * zero. Advection and surface tracking read velocities near the surface from the air side, so they
 * need these values instead of zeros.
 */
void extrapolateVelocity(const MacGrid& grid, const std::vector<bool>& isLiquid,
                         const std::vector<bool>& isSolid, VecX& u, int layers);

void extrapolateVelocityFaces(const MacGrid& grid, const std::vector<bool>& valid,
                         const std::vector<bool>& isSolid, VecX& u, int layers);

}
