#pragma once

#include <core/common/types.hpp>
#include <core/transport/velocity_transport.hpp>


namespace sfs {
class NarrowBandFlip: public VelocityTransport {
public:

    void initialize(FluidState&) override;

    void beforeProjection(FluidState& state, Real dt) override;

    void afterProjection(FluidState& state, Real dt) override;

    static constexpr Real m_alpha{0.95};

    static constexpr Real m_eps{1e-12};

    static constexpr Real m_separation{0.3};

    static constexpr Real m_w_smooth{0.1};

private:

    VecX m_uOld;
    Real m_prevDt = 0;

};
}