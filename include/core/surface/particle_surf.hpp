#pragma once

#include <core/surface/liquid_surface.hpp>

namespace sfs {
class ParticleSurface : public LiquidSurface {

    void update(FluidState& state, Real dt) override;

    static constexpr int m_solidExtrapolationPasses{3};
};
}