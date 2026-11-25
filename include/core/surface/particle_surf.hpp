#pragma once

#include <core/surface/liquid_surface.hpp>

namespace sfs {
/*
 * Liquid surface rebuilt from the FLIP particles at every step: liquidPhi is the signed distance
 * to the union of spheres of radius m_r_scale * h around the particles, then extended into the
 * solids and redistanced as in SemiLagrSurface.
 *
 * Particles are seeded 8 per cell, about h/2 apart, so no point of a seeded cell is farther than
 * 0.43h from a particle: a radius of h/2 is just enough to keep the liquid closed, while gaps of
 * about a cell or more stay open. Those gaps matter with the stream function projector, where air
 * that enters the liquid (e.g. through a hole) pushes the particles apart; a larger radius covers
 * that air and makes the liquid grow instead.
 */
class ParticleSurface : public LiquidSurface {

    void update(FluidState& state, Real dt) override;

    static constexpr int m_solidExtrapolationPasses{3};

    static constexpr Real m_r_scale{0.5};

};
}