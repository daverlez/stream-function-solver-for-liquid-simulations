#pragma once

#include <core/surface/liquid_surface.hpp>

namespace sfs {

class ParticleSurface : public LiquidSurface {

    void update(FluidState& state, Real dt) override;

    static constexpr int m_solidExtrapolationPasses{3};

    static constexpr Real m_r_scale{0.5};

    static constexpr Real m_loneParticleDepth{0.1};

};

}