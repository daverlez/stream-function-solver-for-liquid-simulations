#pragma once

#include <core/surface/liquid_surface.hpp>

namespace sfs {
class SemiLagrSurface : public LiquidSurface {

    void update(FluidState& state, Real dt) override;
};
}