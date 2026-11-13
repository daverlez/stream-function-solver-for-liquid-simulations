#include "app/viewer.hpp"

#include <cstddef>
#include <string>
#include <algorithm>
#include <vector>

#include <imgui.h>
#include <polyscope/point_cloud.h>
#include <polyscope/polyscope.h>
#include <polyscope/surface_mesh.h>
#include <polyscope/volume_grid.h>
#include <polyscope/slice_plane.h>

#include "core/diagnostics.hpp"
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

// Helper: shows an ImGui drop-down for any picked enum.
template <typename Enum, std::size_t N>
bool enumCombo(const char* label, Enum& value, const char* const (&names)[N]) {
    int index = static_cast<int>(value);
    if (!ImGui::Combo(label, &index, names, static_cast<int>(N))) return false;
    value = static_cast<Enum>(index);
    return true;
}

void showCellField(polyscope::VolumeGrid* grid, const std::string& name,
                    const VecX& values, polyscope::DataType type) {
    grid->addCellScalarQuantity(name, values, type)->setEnabled(true);
}

void showNodeField(polyscope::VolumeGrid* grid, const std::string& name,
                    const VecX& values, polyscope::DataType type) {
    grid->addNodeScalarQuantity(name, values, type)->setEnabled(true);
}

}

Viewer::Viewer(Simulation& simulation) : m_simulation(simulation) {
    m_simulation.setScene(makeScene(m_sceneType, m_resolution));
}

void Viewer::run() {
    polyscope::options::programName = "Stream Function Solver";
    polyscope::init();
    polyscope::state::userCallback = [this] { drawGui(); };

    const MacGrid& grid = m_simulation.state().grid;
    const Vec3 center = grid.origin() + 0.5 * grid.cellSize() * grid.resolution().cast<Real>();
    m_slicePlane = polyscope::addSceneSlicePlane();
    m_slicePlane->setPose(toGlm(center), {0.0f, 0.0f, -1.0f});
    m_slicePlane->setDrawPlane(false);
    m_slabPlane = polyscope::addSceneSlicePlane();
    m_slabPlane->setDrawPlane(false);

    startRun();
    polyscope::show();
}

void Viewer::drawGui() {
    SimulationSettings& settings = m_simulation.settings();
    syncSlabPlane();

    if (ImGui::Button(m_playing ? "Pause" : "Play")) m_playing = !m_playing;
    ImGui::SameLine();
    const bool stepOnce = ImGui::Button("Step");
    ImGui::SameLine();
    bool reset = ImGui::Button("Reset");

    reset |= enumCombo("Transport", settings.transport, {"Semi-Lagrangian", "Flip"});
    reset |= enumCombo("Projector", settings.projector, {"Pressure", "StreamFunction"});

    bool sceneChanged = enumCombo("Scene", m_sceneType, {"Dam break", "Dam break holes", "Sphere drop", "Air bubble"});
    ImGui::SliderInt("Resolution", &m_resolution, 8, 128);
    sceneChanged |= ImGui::IsItemDeactivatedAfterEdit();

    if (sceneChanged)
        m_simulation.setScene(makeScene(m_sceneType, m_resolution));
    else if (reset)
        m_simulation.reset();

    if (reset || sceneChanged) {
        m_playing = false;
        m_blewUp = false;
        startRun();
    }

    auto maxDt = static_cast<float>(settings.maxDt);
    if (ImGui::SliderFloat("max dt", &maxDt, 1e-4f, 1e-1f, "%.4f", ImGuiSliderFlags_Logarithmic))
        settings.maxDt = maxDt;

    if (enumCombo("Field", m_fieldView,
        {"None", "Liquid phi", "Solid phi", "Divergence", "Speed"}))
        updateFieldView();

    if (ImGui::Checkbox("Velocity Arrows", &m_showVelocity)) updateVelocityArrows();

    if ((m_playing || stepOnce) && !m_blewUp) {
        m_simulation.step();

        if (!m_simulation.isFinite()) {
            m_blewUp = true;
            m_playing = false;
        }

        updateVisualization();
        updateHealth();
    }

    drawStats();
}

void Viewer::drawStats() {
    ImGui::Separator();
    ImGui::Text("t = %.3f s   step %lld   dt = %.5f",
        m_simulation.time(),
        static_cast<long long>(m_simulation.stepCount()),
        m_simulation.lastDt());

    const ProjectionStats& stats = m_simulation.lastProjectionStats();
    ImGui::Text("Projection: %lld unknowns, %lld iterations",
        static_cast<long long>(stats.unknowns),
        static_cast<long long>(stats.iterations));
    ImGui::Text("Residual %.2e   assembly %.1f ms   solve %.1f ms",
        stats.residual,
        1e3 * stats.assemblySeconds,
        1e3 * stats.solveSeconds);

    const Real volumeChange =
        m_initialVolume > 0 ? 100 * (m_liquidVolume / m_initialVolume - 1) : 0;
    ImGui::Text("Liquid: max divergence %.2e   volume %.4f (%+.2f%%)",
        m_maxDivergence, m_liquidVolume, volumeChange);

    if (m_blewUp)
        ImGui::TextColored(ImVec4(1.0f, 0.3f, 0.3f, 1.0f),
            "Velocity is no longer finite. Reset to continue.");
}

void Viewer::startRun() {
    registerGrids();
    updateVisualization();
    updateHealth();
    m_initialVolume = m_liquidVolume;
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
    m_liquidGrid->setIgnoreSlicePlane(m_slabPlane->name, true);

    m_fieldGrid = polyscope::registerVolumeGrid(
        "fields",
        toGlm(grid.nodeResolution()),
        toGlm(grid.nodePosition(0, 0, 0)),
        toGlm(grid.nodePosition(res[0], res[1], res[2]))
    );

    auto* solidPhi = m_fieldGrid->addNodeScalarQuantity("solid phi", state.solidPhi);
    solidPhi->setIsosurfaceLevel(0.0f);
    solidPhi->registerIsosurfaceAsMesh("solid surface")
            ->setSurfaceColor({0.6f, 0.6f, 0.6f})
            ->setTransparency(0.25f)
            ->setIgnoreSlicePlane(m_slabPlane->name, true);
}

void Viewer::updateVisualization() {
    const FluidState& state = m_simulation.state();

    auto* liquidPhi = m_liquidGrid->addNodeScalarQuantity("liquid phi", state.liquidPhi);
    liquidPhi->setGridcubeVizEnabled(false);
    liquidPhi->setIsosurfaceLevel(0.0f);
    liquidPhi->setIsosurfaceColor({0.2f, 0.5f, 0.9f});
    liquidPhi->setIsosurfaceVizEnabled(true);
    liquidPhi->setEnabled(true);

    if (state.particles.size() > 0)
        polyscope::registerPointCloud("particles", state.particles.positions)
            ->setIgnoreSlicePlane(m_slabPlane->name, true);
    else
        polyscope::removePointCloud("particles");

    updateFieldView();
    updateVelocityArrows();
}

void Viewer::updateHealth() {
    const FluidState& state = m_simulation.state();
    m_maxDivergence = maxLiquidDivergence(state);
    m_liquidVolume = liquidVolume(state);
}

void Viewer::updateFieldView() {
    using polyscope::DataType;

    const FluidState& state = m_simulation.state();
    const bool visible = m_fieldView != FieldView::None;

    m_fieldGrid->removeAllQuantities();
    m_fieldGrid->setEnabled(visible);
    m_slicePlane->setActive(visible);
    m_slicePlane->setDrawWidget(visible);
    m_slabPlane->setActive(visible);

    switch (m_fieldView) {
        case FieldView::None:
            return;
        case FieldView::LiquidPhi:
            showCellField(m_fieldGrid, "liquid phi", state.liquidPhi, DataType::SYMMETRIC);
            return;
        case FieldView::SolidPhi:
            showNodeField(m_fieldGrid, "solid phi", state.solidPhi, DataType::SYMMETRIC);
            return;
        case FieldView::Divergence:
            showCellField(m_fieldGrid, "divergence", cellDivergence(state), DataType::SYMMETRIC);
            return;
        case FieldView::Speed:
            showCellField(m_fieldGrid, "speed", cellSpeeds(state), DataType::MAGNITUDE);
            return;
    }
}

void Viewer::syncSlabPlane() {
    const glm::vec3 normal = m_slicePlane->getNormal();
    const auto h = static_cast<float>(m_simulation.state().grid.cellSize());
    m_slabPlane->setPose(m_slicePlane->getCenter() + h * normal, -normal);
}

void Viewer::updateVelocityArrows() {
    const FluidState& state = m_simulation.state();
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();
    const int stride = std::max(1, res.maxCoeff() / 16);

    std::vector<Vec3> positions;
    std::vector<Vec3> vectors;
    if (m_showVelocity) {
        const std::vector<Vec3> velocities = cellVelocities(state);
        for (int k = stride / 2; k < res[2]; k += stride)
            for (int j = stride / 2; j < res[1]; j += stride)
                for (int i = stride / 2; i < res[0]; i += stride) {
                    if (!state.isLiquidCell({i, j, k})) continue;
                    positions.push_back(grid.cellCenter(i, j, k));
                    vectors.push_back(velocities[grid.cellIndex(i, j, k)]);
                }
    }

    m_liquidGrid->setEnabled(!m_showVelocity);

    if (positions.empty()) {
        polyscope::removePointCloud("velocity");
        return;
    }

    auto* arrows = polyscope::registerPointCloud("velocity", positions);
    arrows->setPointRadius(0.002);
    arrows->setIgnoreSlicePlane(m_slicePlane->name, true);
    arrows->setIgnoreSlicePlane(m_slabPlane->name, true);
    arrows->addVectorQuantity("velocity", vectors)->setVectorLengthScale(0.025)->setEnabled(true);
}

}
