#pragma once

#include "core/common/types.hpp"

namespace sfs {

struct FluidState;

/*
 * Some stats related to the solver. Might be useful to report results similarly to the paper.
 */
struct ProjectionStats {
    Index unknowns = 0;
    Index iterations = 0;
    Real residual = 0;
    Real assemblySeconds = 0;
    Real solveSeconds = 0;
};

enum class ProjectorType { Pressure, StreamFunction };

/*
 * Makes state.u divergence free inside the liquid, with no flow through solid walls. It does not
 * depend on how the liquid is tracked, as it reads only the geometry parameters liquidPhi and
 * openFaceFractions.
 *
 * Pressure: solve for one pressure per cell, then subtract its gradient from u.
 *
 * Stream Function: solve for psi on the edges, then set u = curl psi.
 */
class Projector {
public:
    virtual ~Projector() = default;

    virtual ProjectionStats project(FluidState& state, Real dt) = 0;
    virtual ProjectorType type() = 0;
};

}
