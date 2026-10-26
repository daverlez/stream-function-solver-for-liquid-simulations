#include "core/simulation.hpp"

namespace sfs {

Simulation::Simulation(SimulationSettings settings) : m_settings(settings) {
    reset();
}

void Simulation::step() {
    m_time += m_settings.dt;
    ++m_stepCount;
}

void Simulation::reset() {
    m_time = 0;
    m_stepCount = 0;
}

}
