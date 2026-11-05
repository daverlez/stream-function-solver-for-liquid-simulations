#include "core/projection/pressure_projector.hpp"

#include <Eigen/Sparse>
#include <core/fluid_state.hpp>

namespace sfs {

ProjectionStats PressureProjector::project(FluidState& /*state*/, Real /*dt*/) {
    //TODO
    return {};
}
}