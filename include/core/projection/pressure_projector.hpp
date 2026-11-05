#pragma once

#include <core/common/types.hpp>
#include <core/projection/projector.hpp>

namespace sfs {
class PressureProjector : public Projector{
public:
    ProjectionStats project(FluidState& state, Real dt) override;

    ProjectorType type() override {
        return ProjectorType::Pressure;
    }
};
}