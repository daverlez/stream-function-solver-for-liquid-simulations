#include "core/fluid_state.hpp"

namespace sfs {

void FluidState::allocate(const MacGrid& newGrid) {
    grid = newGrid;
    u = VecX::Zero(grid.faceCount());
    liquidPhi = VecX::Zero(grid.cellCount());
    solidPhi = VecX::Zero(grid.nodeCount());
    openFaceFractions = VecX::Ones(grid.faceCount());
    particles.clear();
}

}