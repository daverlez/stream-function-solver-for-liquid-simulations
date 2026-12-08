#pragma once

#include <core/common/types.hpp>
#include <core/transport/velocity_transport.hpp>


namespace sfs {

/*
 * Moves the particles back towards perCell particles per cell wherever the liquid lies more than
 * `depth` cells below its surface (liquidPhi < -depth h). Velocities are not changed.
 *
 * The density of a cell is the number of particles in it and in its non-solid face neighbours,
 * divided by perCell times the number of these cells. phi solves -Laplacian(phi) = 1 - density in
 * grid units, on the cells that hold particles, with phi = 0 in the empty cells and no flux
 * through solid faces. The source is 0 near the surface and next to empty cells, where a lower
 * density is expected. Each particle then moves by h^2 grad(phi), interpolated like the velocity,
 * which to first order brings the density back to 1.
 *
 * Advection with an interpolated velocity is not exactly divergence free, so the particles drift
 * apart over time. With the stream function projector, whose velocities are always divergence
 * free, nothing else brings them back together, and the liquid grows. Flip runs it after pushing
 * apart the particles closer than m_separation h: the correction alone slowly packs the layer just
 * below the surface, which it leaves alone, and the separation undoes that.
 */
void correctParticleDensity(FluidState& state, Real perCell, Real depth);

class Flip: public VelocityTransport {
public:

    void initialize(FluidState&) override;

    void beforeProjection(FluidState& state, Real dt) override;

    void afterProjection(FluidState& state, Real dt) override;

    static constexpr Real m_alpha{0.95};

    static constexpr Real m_eps{1e-12};

    static constexpr Real m_separation{0.4};

    static constexpr Real m_particlesPerCell{8};

    static constexpr Real m_densityDepth{1.5};

private:

    VecX m_uOld;

};
}