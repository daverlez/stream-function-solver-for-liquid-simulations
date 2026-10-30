#include <utility>

#include "core/simulation.hpp"
#include "core/grid/sampling.hpp"

namespace sfs {

Simulation::Simulation(SimulationSettings settings, Scene scene)
    : m_settings(settings), m_scene(std::move(scene)) {
    reset();
}

void Simulation::step() {
    m_time += m_settings.dt;
    ++m_stepCount;
}

void Simulation::reset() {
    m_state.allocate(m_scene.makeGrid());
    m_state.liquidPhi = sampleAtCells(m_state.grid, m_scene.liquid);
    m_state.solidPhi = sampleAtNodes(m_state.grid, m_scene.solid);

    m_time = 0;
    m_stepCount = 0;
}

}
