#pragma once

#include <vector>

#include "core/common/types.hpp"

namespace sfs {

struct FluidState;

/*
 * One colour per FLIP particle, as in the paper's figures: "the particles are color-coded to
 * visualize the three components of the stream function (normalized per frame)". Red, green and
 * blue are the x, y and z components of psi at the particle, each mapped linearly from its 2nd
 * percentile among the particles of the frame (0) to its 98th (1), and clamped beyond. With the
 * plain minimum and maximum, the few particles of the fastest flow (e.g. a jet) squeeze all the
 * others into a narrow, greyish band. A component with the same value at every particle, e.g.
 * when the projector computes no stream function, gives 0.5.
 */
[[nodiscard]] std::vector<Vec3> streamFunctionColors(const FluidState& state);
[[nodiscard]] VecX visibleLiquidPhi(const FluidState& state);
}
