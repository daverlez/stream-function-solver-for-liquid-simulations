#pragma once

#include "core/fluid_state.hpp"
#include "core/common/types.hpp"
#include "core/scenes/scene.hpp"

namespace sfs {

struct SimulationSettings {
    Real dt = 1.0 / 60.0;
};

class Simulation {
public:
    explicit Simulation(SimulationSettings settings = {}, Scene scene = makeDamBreakScene());

    void step();
    void reset();

    [[nodiscard]] Real time() const { return m_time; }
    [[nodiscard]] Index stepCount() const { return m_stepCount; }

    [[nodiscard]] const SimulationSettings& settings() const { return m_settings; }
    [[nodiscard]] SimulationSettings& settings() { return m_settings; }
    [[nodiscard]] const FluidState& state() const { return m_state; }
    [[nodiscard]] const Scene& scene() const { return m_scene; }

private:
    SimulationSettings m_settings;
    Scene m_scene;
    FluidState m_state;
    Real m_time = 0;
    Index m_stepCount = 0;
};

}
