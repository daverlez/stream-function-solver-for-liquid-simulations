#pragma once

#include <core/surface/liquid_surface.hpp>

namespace sfs {
class SemiLagrSurface : public LiquidSurface {
    void update(FluidState& state, Real dt) override;

    static constexpr int m_solidExtrapolationPasses{3};
    static constexpr int m_redistanceInterval{5};
    int m_stepsRedistance{};
};
}
