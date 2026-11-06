#pragma once

#include <core/common/types.hpp>
#include <core/transport/velocity_transport.hpp>


namespace sfs {
class SemiLagrangian : public VelocityTransport {
public:

    void initialize(FluidState&) override;

    void beforeProjection(FluidState& state, Real dt) override;

    void afterProjection(FluidState& state, Real dt) override;

    TransportType type() override {
        return TransportType::Flip;
    }
private:
    void m_enforceBoundaries(FluidState& state);
};
}