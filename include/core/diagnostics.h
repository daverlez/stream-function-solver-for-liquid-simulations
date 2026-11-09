#pragma once

#include <vector>

#include "core/common/types.hpp"
#include "core/fluid_state.hpp"

namespace sfs {

/// Returns true if cell (i, j, k) holds liquid.
[[nodiscard]] bool isLiquidCell(const FluidState& state, int i, int j, int k);

/*
 * Returns a vector of size cellCount: one value per cell, net flow out of the cell per unit volume,
 * counting each face only for its open fraction.
 */
[[nodiscard]] VecX cellDivergence(const FluidState& state);

/// Returns one Vec3 per cell, reporting the velocity at its center.
[[nodiscard]] std::vector<Vec3> cellVelocities(const FluidState& state);

/// Returns one value per cell, reporting the length of the velocity vector at its center.
[[nodiscard]] VecX cellSpeeds(const FluidState& state);

/// Returns the largest absolute divergence among liquid cells.
[[nodiscard]] Real maxLiquidDivergence(const FluidState& state);

/// Returns an estimate of the liquid volume.
[[nodiscard]] Real liquidVolume(const FluidState& state);

}