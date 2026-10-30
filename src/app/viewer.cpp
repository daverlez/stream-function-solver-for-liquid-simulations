#include <imgui.h>
#include <polyscope/polyscope.h>
#include <polyscope/surface_mesh.h>
#include <polyscope/volume_grid.h>

#include "app/viewer.hpp"
#include "core/simulation.hpp"

namespace sfs::app {

namespace {

glm::vec3 toGlm(const Vec3& v) {
    const Eigen::Vector3f f = v.cast<float>();
    return {f.x(), f.y(), f.z()};
}

glm::uvec3 toGlm(const Vec3i& v) {
    return { static_cast<unsigned>(v.x()),
                static_cast<unsigned>(v.y()),
                static_cast<unsigned>(v.z()) };
}

}

Viewer::Viewer(Simulation& simulation) : m_simulation(simulation) {}

void Viewer::run() {
    polyscope::options::programName = "Stream Function Solver";
    polyscope::init();
    polyscope::state::userCallback = [this] { drawGui(); };

    registerGrids();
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
        registerGrids();
        updateVisualization();
    }

    auto maxDt = static_cast<float>(m_simulation.settings().maxDt);
    if (ImGui::SliderFloat("max dt", &maxDt, 1e-4f, 1e-1f, "%.4f", ImGuiSliderFlags_Logarithmic)) {
        m_simulation.settings().maxDt = maxDt;
    }

    ImGui::Text("t = %.3f s  (step %lld)", m_simulation.time(),
                static_cast<long long>(m_simulation.stepCount()));

    if (m_playing || stepOnce) {
        m_simulation.step();
        updateVisualization();
    }
}

void Viewer::registerGrids() {
    const FluidState& state = m_simulation.state();
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();

    m_liquidGrid = polyscope::registerVolumeGrid(
        "liquid",
        toGlm(res),
        toGlm(grid.cellCenter(0, 0, 0)),
        toGlm(grid.cellCenter(res[0] - 1, res[1] - 1, res[2] - 1))
    );

    auto* solidGrid = polyscope::registerVolumeGrid(
        "solid",
        toGlm(grid.nodeResolution()),
        toGlm(grid.nodePosition(0, 0, 0)),
        toGlm(grid.nodePosition(res[0], res[1], res[2]))
    );

    auto* solidPhi = solidGrid->addNodeScalarQuantity("solid phi", state.solidPhi);
    solidPhi->setIsosurfaceLevel(0.0f);
    solidPhi->registerIsosurfaceAsMesh("solid surface")
            ->setSurfaceColor({0.6f, 0.6f, 0.6f})
            ->setTransparency(0.25f);
    solidGrid->setEnabled(false);
}

void Viewer::updateVisualization() {
    const FluidState& state = m_simulation.state();

    auto* liquidPhi = m_liquidGrid->addNodeScalarQuantity("liquid phi", state.liquidPhi);
    liquidPhi->setGridcubeVizEnabled(false);
    liquidPhi->setIsosurfaceLevel(0.0f);
    liquidPhi->setIsosurfaceColor({0.2f, 0.5f, 0.9f});
    liquidPhi->setIsosurfaceVizEnabled(true);
    liquidPhi->setEnabled(true);
}

}
