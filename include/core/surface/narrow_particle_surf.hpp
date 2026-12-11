#pragma once

#include <core/surface/liquid_surface.hpp>

#include <random>

namespace sfs {

class NarrowParticleSurface : public LiquidSurface {
public:

    void update(FluidState& state, Real dt) override;

    static constexpr int m_solidExtrapolationPasses{3};

    static constexpr Real m_r_scale{0.5};

    static constexpr Real m_loneParticleDepth{0.1};

    static constexpr Real m_band_width{2};

    static constexpr Real m_margin{1};

private:
    Real m_prevDt = 0;

};

}