#include "core/simulation.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "core/grid/sampling.hpp"

namespace sfs {

Simulation::Simulation(SimulationSettings settings, Scene scene)
    : m_settings(settings), m_scene(std::move(scene)) {
    reset();
}

void Simulation::step() {
    stepBy(computeTimeSetp());
}

void Simulation::advanceTo(Real targetTime) {
    const Real epsilon = 1e-12 * std::max(Real{1}, std::abs(targetTime));
    while (targetTime - m_time > epsilon) {
        const Real remaining = targetTime - m_time;
        const Real dt = computeTimeSetp();
        if (dt >= remaining) {
            stepBy(remaining);
            m_time = targetTime;
        } else {
            stepBy(2 * dt > remaining ? remaining / 2 : dt);
        }
    }
}

void Simulation::stepBy(Real dt) {
    if (m_surface) m_surface->update(m_state, dt);
    if (m_transport) m_transport->beforeProjection(m_state, dt);
    applyBodyForces(dt);
    if (m_projector) m_lastProjection = m_projector->project(m_state, dt);
    if (m_transport) m_transport->afterProjection(m_state, dt);

    m_lastDt = dt;
    m_time += dt;
    ++m_stepCount;
}

void Simulation::reset() {
    m_state.allocate(m_scene.makeGrid());
    m_state.liquidPhi = sampleAtCells(m_state.grid, m_scene.liquid);
    m_state.solidPhi = sampleAtNodes(m_state.grid, m_scene.solid);
    m_state.openFaceFractions = computeOpenFaceFractions(m_state.grid, m_state.solidPhi);

    m_transport = makeTransport(m_settings.transport);
    m_surface = makeSurface(m_settings.transport);
    m_projector = makeProjector(m_settings.projector);

    if (m_transport) m_transport->initialize(m_state);

    m_time = 0;
    m_stepCount = 0;
    m_lastDt = 0;
    m_lastProjection = {};
}

void Simulation::setScene(Scene scene) {
    m_scene = std::move(scene);
    reset();
}

Real Simulation::computeTimeSetp() const {
    const Real h = m_state.grid.cellSize();
    // Accounting for speed gained from gravity during the step, from Bridson's book.
    const Real maxSpeed =
        m_state.u.cwiseAbs().maxCoeff() + std::sqrt(5 * h * m_settings.gravity.norm());

    if (maxSpeed <= 0) return m_settings.maxDt;
    return std::min(m_settings.maxDt, m_settings.cflNumber * h / maxSpeed);
}

void Simulation::applyBodyForces(Real dt) {
    for (int axis = 0; axis < 3; ++axis)
        m_state.u.segment(m_state.grid.faceOffset(axis), m_state.grid.faceCount(axis)).array() +=
            dt * m_settings.gravity[axis];
}

}
