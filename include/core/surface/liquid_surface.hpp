#pragma once

#include "core/common/types.hpp"

namespace sfs {

struct FluidState;

/*
 * Keeps state.liquidPhi up to date. Called once per step, before the transport hooks.
 *
 * Full-volume FLIP: rebuild liquidPhi from the particle positions.
 *
 * Semi-Lagrangian and narrow-band FLIP: advect liquidPhi with u, and redistance it from time to
 * time so that it stays a signed distance.
 */
class LiquidSurface {
public:
    virtual ~LiquidSurface() = default;

    virtual void update(FluidState& state, Real dt) = 0;
};

}