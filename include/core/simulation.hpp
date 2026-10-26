#pragma once

#include "core/common/types.hpp"

namespace sfs {

struct SimulationSettings {
    Real dt = 1.0 / 60.0;
};

class Simulation {
public:
    explicit Simulation(SimulationSettings settings = {});

    void step();
    void reset();

    [[nodiscard]] Real time() const { return m_time; }
    [[nodiscard]] Index stepCount() const { return m_stepCount; }

    [[nodiscard]] const SimulationSettings& settings() const { return m_settings; }
    [[nodiscard]] SimulationSettings& settings() { return m_settings; }

private:
    SimulationSettings m_settings;
    Real m_time = 0;
    Index m_stepCount = 0;
};

}
