#pragma once

#include "core/common/types.hpp"

namespace sfs {

struct FluidState;

/*
 * How velocity is carried from one timestep to the next. Every step, the simulation calls:
 *
 *          beforeProjection -> body forces -> projection -> afterProjection
 *
 * Semi-Lagrangian: velocity lives on the grid. beforeProjection advects u through itself,
 * afterProjection does nothing.
 *
 * FLIP: velocity lives on the particles. beforeProjection transfers particle velocities to the
 * grid and saves a copy of u. afterProjection adds the change of u to the particle velocities and
 * moves the particles.
 *
 * initialize is called once after the scene has been set up, e.g. to seed particles.
 */

enum class TransportType { SemiLagrangian, Flip };

class VelocityTransport {
public:
    virtual ~VelocityTransport() = default;

    virtual void initialize(FluidState&) {}
    virtual void beforeProjection(FluidState& state, Real dt) = 0;
    virtual void afterProjection(FluidState& state, Real dt) = 0;
    virtual TransportType type() = 0;
};

}