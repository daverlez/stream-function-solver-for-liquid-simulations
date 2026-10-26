#include "app/viewer.hpp"

#include <imgui.h>
#include <polyscope/polyscope.h>

#include "core/simulation.hpp"

namespace sfs::app {

Viewer::Viewer(Simulation& simulation) : m_simulation(simulation) {}

void Viewer::run() {
    polyscope::options::programName = "Stream Function Solver";
    polyscope::init();
    polyscope::state::userCallback = [this] { drawGui(); };

    updateVisualization();
    polyscope::show();
}

void Viewer::drawGui() {
    if (ImGui::Button(m_playing ? "Pause" : "Play")) m_playing = !m_playing;
    ImGui::SameLine();
    const bool stepOnce = ImGui::Button("Step");
    ImGui::SameLine();
    if (ImGui::Button("Reset")) {
        m_playing = false;
        m_simulation.reset();
        updateVisualization();
    }

    auto dt = static_cast<float>(m_simulation.settings().dt);
    if (ImGui::SliderFloat("dt", &dt, 1e-4f, 1e-1f, "%.4f", ImGuiSliderFlags_Logarithmic)) {
        m_simulation.settings().dt = dt;
    }

    ImGui::Text("t = %.3f s  (step %lld)", m_simulation.time(),
                static_cast<long long>(m_simulation.stepCount()));

    if (m_playing || stepOnce) {
        m_simulation.step();
        updateVisualization();
    }
}

void Viewer::updateVisualization() {}

}
