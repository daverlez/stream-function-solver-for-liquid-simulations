#include "core/visualization.hpp"

#include <algorithm>
#include <cstddef>

#include "core/fluid_state.hpp"

namespace sfs {
namespace {

constexpr Real clippedFraction = 0.02;

Real quantile(std::vector<Real>& values, Real fraction) {
    const auto position = static_cast<std::ptrdiff_t>(fraction * (values.size() - 1));
    std::nth_element(values.begin(), values.begin() + position, values.end());
    return values[position];
}

}

std::vector<Vec3> streamFunctionColors(const FluidState& state) {
    const std::size_t count = state.particles.size();
    std::vector<Vec3> colors;
    colors.reserve(count);
    for (const Vec3& position : state.particles.positions)
        colors.push_back(state.streamFunctionAt(position));
    if (count == 0) return colors;

    std::vector<Real> values(count);
    for (int axis = 0; axis < 3; ++axis) {
        for (std::size_t n = 0; n < count; ++n) values[n] = colors[n][axis];
        const Real low = quantile(values, clippedFraction);
        const Real high = quantile(values, 1 - clippedFraction);
        for (Vec3& color : colors)
            color[axis] = high > low
                              ? std::clamp((color[axis] - low) / (high - low), Real{0}, Real{1})
                              : Real{0.5};
    }
    return colors;
}

}
