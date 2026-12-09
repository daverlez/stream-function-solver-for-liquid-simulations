#include "app/viewer.hpp"

#include <algorithm>
#include <cctype>
#include <cstddef>
#include <ctime>
#include <exception>
#include <filesystem>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include <imgui.h>
#include <polyscope/point_cloud.h>
#include <polyscope/polyscope.h>
#include <polyscope/slice_plane.h>
#include <polyscope/surface_mesh.h>
#include <polyscope/volume_grid.h>

#include "core/diagnostics.hpp"
#include "core/simulation.hpp"
#include "core/visualization.hpp"

namespace sfs::app {

namespace {

glm::vec3 toGlm(const Vec3& v) {
    const Eigen::Vector3f f = v.cast<float>();
    return {f.x(), f.y(), f.z()};
}

glm::uvec3 toGlm(const Vec3i& v) {
    return {static_cast<unsigned>(v.x()), static_cast<unsigned>(v.y()),
            static_cast<unsigned>(v.z())};
}

// Helper: shows an ImGui drop-down for any picked enum.
template <typename Enum, std::size_t N>
bool enumCombo(const char* label, Enum& value, const char* const (&names)[N]) {
    int index = static_cast<int>(value);
    if (!ImGui::Combo(label, &index, names, static_cast<int>(N))) return false;
    value = static_cast<Enum>(index);
    return true;
}

void showCellField(polyscope::VolumeGrid* grid, const std::string& name, const VecX& values,
                   polyscope::DataType type) {
    grid->addCellScalarQuantity(name, values, type)->setEnabled(true);
}

void showNodeField(polyscope::VolumeGrid* grid, const std::string& name, const VecX& values,
                   polyscope::DataType type) {
    grid->addNodeScalarQuantity(name, values, type)->setEnabled(true);
}

const std::filesystem::path recordingsRoot = std::filesystem::path("output") / "recordings";

std::filesystem::path makeRecordingDirectory(const std::string& sceneName) {
    std::string name;
    for (const char c : sceneName)
        name += c == ' ' ? '-' : static_cast<char>(std::tolower(static_cast<unsigned char>(c)));

    const std::time_t now = std::time(nullptr);
    char stamp[32];
    std::strftime(stamp, sizeof stamp, "%Y%m%d-%H%M%S", std::localtime(&now));
    return recordingsRoot / (name + "_" + stamp);
}

}

Viewer::Viewer(Simulation& simulation) : m_simulation(simulation) {
    m_simulation.setScene(makeScene(m_sceneType, m_resolution));
}

void Viewer::openReplay(const std::filesystem::path& directory) {
    RecordingReader reader(directory);
    FluidState state;
    const Real time = reader.load(0, state);

    stopRecording();
    m_replay.emplace(std::move(reader));
    m_replayDirectory = directory;
    m_replayState = std::move(state);
    m_replayFrame = 0;
    m_replayTime = time;
    m_replayClock = 0;
    m_playing = false;
    m_message.clear();

    if (m_liquidGrid) startRun();
}

void Viewer::returnToLive() {
    m_replay.reset();
    m_playing = false;
    m_message.clear();
    refreshRecordings();
    startRun();
}

void Viewer::run() {
    polyscope::options::programName = "Stream Function Solver";
    polyscope::init();
    polyscope::state::userCallback = [this] { drawGui(); };

    const MacGrid& grid = displayedState().grid;
    const Vec3 center = grid.origin() + 0.5 * grid.cellSize() * grid.resolution().cast<Real>();
    m_slicePlane = polyscope::addSceneSlicePlane();
    m_slicePlane->setPose(toGlm(center), {0.0f, 0.0f, -1.0f});
    m_slicePlane->setDrawPlane(false);
    m_slabPlane = polyscope::addSceneSlicePlane();
    m_slabPlane->setDrawPlane(false);

    refreshRecordings();
    startRun();
    polyscope::show();
}

void Viewer::drawGui() {
    syncSlabPlane();

    if (m_replay)
        drawReplayControls();
    else
        drawLiveControls();

    drawViewControls();
    drawStats();
}

void Viewer::drawLiveControls() {
    SimulationSettings& settings = m_simulation.settings();

    if (ImGui::Button(m_playing ? "Pause" : "Play")) m_playing = !m_playing;
    ImGui::SameLine();
    const bool stepOnce = ImGui::Button(m_recorder ? "Next frame" : "Step");
    ImGui::SameLine();
    bool reset = ImGui::Button("Reset");

    reset |= enumCombo("Transport", settings.transport, {"Semi-Lagrangian", "Flip"});
    reset |= enumCombo("Projector", settings.projector, {"Pressure", "StreamFunction"});

    bool sceneChanged =
        enumCombo("Scene", m_sceneType,
                  {"Dam break", "Dam break holes", "Sphere drop", "Air bubble", "HourGlass",
                   "Oblique dam", "Closed tank", "Paddle", "Box drop", "Couch"});
    ImGui::SliderInt("Resolution", &m_resolution, 8, 128);
    sceneChanged |= ImGui::IsItemDeactivatedAfterEdit();

    if (sceneChanged)
        m_simulation.setScene(makeScene(m_sceneType, m_resolution));
    else if (reset)
        m_simulation.reset();

    if (reset || sceneChanged) {
        m_playing = false;
        m_blewUp = false;
        stopRecording();
        startRun();
    }

    auto maxDt = static_cast<float>(settings.maxDt);
    if (ImGui::SliderFloat("max dt", &maxDt, 1e-4f, 1e-1f, "%.4f", ImGuiSliderFlags_Logarithmic))
        settings.maxDt = maxDt;
    if (ImGui::InputFloat("Stop at (s)", &m_stopTime, 0.5f, 5.0f, "%.2f"))
        m_stopTime = std::max(m_stopTime, 0.0f);
    ImGui::SetItemTooltip(
        "Pauses, and closes the recording, once the simulation reaches this time. 0: never.");

    bool recording = m_recorder.has_value();
    if (ImGui::Checkbox("Record", &recording)) {
        if (recording)
            startRecording();
        else
            stopRecording();
    }
    if (m_recorder) {
        ImGui::SameLine();
        ImGui::Text("%lld frames -> %s", static_cast<long long>(m_recorder->frameCount()),
                    m_recorder->directory().string().c_str());
    }

    drawRecordingsBrowser();
    if (m_replay) return;

    if ((m_playing || stepOnce) && !m_blewUp) advanceLive();
}

void Viewer::drawRecordingsBrowser() {
    if (!ImGui::CollapsingHeader("Recordings")) return;

    if (m_recordings.empty()) {
        ImGui::TextUnformatted("No recordings in output/recordings yet.");
    } else {
        m_selectedRecording =
            std::clamp(m_selectedRecording, 0, static_cast<int>(m_recordings.size()) - 1);
        const std::string selected = m_recordings[m_selectedRecording].filename().string();
        if (ImGui::BeginCombo("##recording", selected.c_str())) {
            for (int i = 0; i < static_cast<int>(m_recordings.size()); ++i) {
                const std::string name = m_recordings[i].filename().string();
                if (ImGui::Selectable(name.c_str(), i == m_selectedRecording))
                    m_selectedRecording = i;
            }
            ImGui::EndCombo();
        }
        ImGui::SameLine();
        if (ImGui::Button("Open")) {
            const std::filesystem::path directory = m_recordings[m_selectedRecording];
            try {
                openReplay(directory);
            } catch (const std::exception& error) {
                m_message = std::string("Could not open recording: ") + error.what();
            }
        }
    }

    if (ImGui::Button("Refresh")) refreshRecordings();
}

void Viewer::drawReplayControls() {
    ImGui::Text("Replaying %s", m_replayDirectory.filename().string().c_str());
    if (ImGui::Button("Back to live")) {
        returnToLive();
        return;
    }

    const Index last = m_replay->frameCount() - 1;

    if (ImGui::Button(m_playing ? "Pause" : "Play")) {
        m_playing = !m_playing;
        m_replayClock = 0;
        if (m_playing && m_replayFrame == last) showReplayFrame(0);
    }

    int frame = static_cast<int>(m_replayFrame);
    if (ImGui::SliderInt("Frame", &frame, 0, static_cast<int>(last))) {
        m_playing = false;
        showReplayFrame(frame);
    }

    if (!m_playing) return;

    const Real fps =
        m_replay->framesPerSecond() > 0 ? m_replay->framesPerSecond() : m_recordingFramesPerSecond;
    m_replayClock += ImGui::GetIO().DeltaTime;
    const auto due = static_cast<Index>(m_replayClock * fps);
    if (due == 0) return;

    m_replayClock -= static_cast<Real>(due) / fps;
    const Index next = std::min(m_replayFrame + due, last);
    if (next == last) m_playing = false;
    showReplayFrame(next);
}

void Viewer::drawViewControls() {
    if (enumCombo("Field", m_fieldView, {"None", "Liquid phi", "Solid phi", "Divergence", "Speed"}))
        updateFieldView();

    if (ImGui::Checkbox("Velocity Arrows", &m_showVelocity)) updateVelocityArrows();
}

void Viewer::drawStats() {
    ImGui::Separator();

    if (m_replay) {
        ImGui::Text("Replay: frame %lld / %lld   t = %.3f s", static_cast<long long>(m_replayFrame),
                    static_cast<long long>(m_replay->frameCount() - 1), m_replayTime);
    } else {
        ImGui::Text("t = %.3f s   step %lld   dt = %.5f", m_simulation.time(),
                    static_cast<long long>(m_simulation.stepCount()), m_simulation.lastDt());

        const ProjectionStats& stats = m_simulation.lastProjectionStats();
        ImGui::Text("Projection: %lld unknowns, %lld iterations",
                    static_cast<long long>(stats.unknowns),
                    static_cast<long long>(stats.iterations));
        ImGui::Text("Residual %.2e   assembly %.1f ms   solve %.1f ms", stats.residual,
                    1e3 * stats.assemblySeconds, 1e3 * stats.solveSeconds);
    }

    const Real volumeChange =
        m_initialVolume > 0 ? 100 * (m_liquidVolume / m_initialVolume - 1) : 0;
    ImGui::Text("Liquid: max divergence %.2e   volume %.4f (%+.2f%%)", m_maxDivergence,
                m_liquidVolume, volumeChange);

    if (m_blewUp)
        ImGui::TextColored(ImVec4(1.0f, 0.3f, 0.3f, 1.0f),
                           "Velocity is no longer finite. Reset to continue.");

    if (!m_message.empty())
        ImGui::TextColored(ImVec4(1.0f, 0.3f, 0.3f, 1.0f), "%s", m_message.c_str());
}

void Viewer::startRun() {
    registerGrids();
    updateVisualization();
    updateHealth();
    m_initialVolume = m_liquidVolume;
}

void Viewer::startRecording() {
    m_playing = false;
    m_blewUp = false;
    m_message.clear();
    m_simulation.reset();
    startRun();

    try {
        m_recorder.emplace(makeRecordingDirectory(m_simulation.scene().name),
                           m_recordingFramesPerSecond, m_simulation);
    } catch (const std::exception& error) {
        m_recorder.reset();
        m_message = std::string("Could not start recording: ") + error.what();
    }
}

void Viewer::stopRecording() {
    if (!m_recorder) return;
    m_recorder.reset();
    refreshRecordings();
}

void Viewer::refreshRecordings() {
    namespace fs = std::filesystem;

    m_recordings.clear();
    std::error_code error;
    for (const fs::directory_entry& entry : fs::directory_iterator(recordingsRoot, error))
        if (entry.is_directory(error) && fs::exists(entry.path() / "static.sfsf", error))
            m_recordings.push_back(entry.path());

    const auto stamp = [](const fs::path& path) {
        const std::string name = path.filename().string();
        return name.substr(name.find_last_of('_') + 1);
    };
    std::sort(m_recordings.begin(), m_recordings.end(),
              [&](const fs::path& a, const fs::path& b) { return stamp(a) > stamp(b); });
    m_selectedRecording = 0;
}

void Viewer::advanceLive() {
    try {
        if (m_recorder) {
            m_simulation.advanceTo(m_recorder->nextFrameTime());
            m_recorder->record(m_simulation);
        } else {
            m_simulation.step();
        }
    } catch (const std::exception& error) {
        stopRecording();
        m_playing = false;
        m_message = std::string("Recording stopped: ") + error.what();
    }

    if (!m_simulation.isFinite()) {
        m_blewUp = true;
        m_playing = false;
    }

    if (m_stopTime > 0 && m_simulation.time() >= m_stopTime - 1e-9) {
        m_playing = false;
        if (m_recorder) {
            m_message = "Stop time reached: recording closed after " +
                        std::to_string(m_recorder->frameCount()) + " frames";
            stopRecording();
        }
    }

    std::error_code error;
    if (m_recorder &&
        std::filesystem::space(m_recorder->directory(), error).available < m_minimumFreeBytes &&
        !error) {
        m_playing = false;
        m_message = "Less than 5 GB left on the disk: recording closed after " +
                    std::to_string(m_recorder->frameCount()) + " frames";
        stopRecording();
    }

    updateVisualization();
    updateHealth();
}

void Viewer::showReplayFrame(Index frame) {
    try {
        m_replayTime = m_replay->load(frame, m_replayState);
        m_replayFrame = frame;
    } catch (const std::exception& error) {
        m_playing = false;
        m_message = error.what();
        return;
    }

    updateVisualization();
    updateHealth();
}

const FluidState& Viewer::displayedState() const {
    return m_replay ? m_replayState : m_simulation.state();
}
void Viewer::registerSolidSurfaces() {
    auto* solidPhi = m_fieldGrid->addNodeScalarQuantity("solid phi", displayedState().solidPhi);

    solidPhi->setIsosurfaceLevel(0.0f);
    solidPhi->registerIsosurfaceAsMesh("solid surface")->setSurfaceColor({0.6f, 0.6f, 0.6f})
    ->setTransparency(0.25f)->setIgnoreSlicePlane(m_slabPlane->name, true);
}

void Viewer::registerGrids() {
    const FluidState& state = displayedState();
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();

    m_liquidGrid =
        polyscope::registerVolumeGrid("liquid", toGlm(res), toGlm(grid.cellCenter(0, 0, 0)),
                                      toGlm(grid.cellCenter(res[0] - 1, res[1] - 1, res[2] - 1)));
    m_liquidGrid->setIgnoreSlicePlane(m_slabPlane->name, true);

    m_fieldGrid = polyscope::registerVolumeGrid("fields", toGlm(grid.nodeResolution()),
                                                toGlm(grid.nodePosition(0, 0, 0)),
                                                toGlm(grid.nodePosition(res[0], res[1], res[2])));

    // auto* solidPhi = m_fieldGrid->addNodeScalarQuantity("solid phi", state.solidPhi);
    // solidPhi->setIsosurfaceLevel(0.0f);
    // solidPhi->registerIsosurfaceAsMesh("solid surface")
    //     ->setSurfaceColor({0.6f, 0.6f, 0.6f})
    //     ->setTransparency(0.25f)
    // ->setIgnoreSlicePlane(m_slabPlane->name, true);
    registerSolidSurfaces();
}

void Viewer::updateVisualization() {
    const FluidState& state = displayedState();
    if (m_replay || !state.rigidBodies.empty())
        registerSolidSurfaces();

    auto* liquidPhi = m_liquidGrid->addNodeScalarQuantity("liquid phi", visibleLiquidPhi(state));
    liquidPhi->setGridcubeVizEnabled(false);
    liquidPhi->setIsosurfaceLevel(0.0f);
    liquidPhi->setIsosurfaceColor({0.2f, 0.5f, 0.9f});
    liquidPhi->setIsosurfaceVizEnabled(true);
    liquidPhi->setEnabled(true);

    if (state.particles.size() > 0) {
        auto* particles = polyscope::registerPointCloud("particles", state.particles.positions);
        particles->setIgnoreSlicePlane(m_slabPlane->name, true);
        if (state.psi.size() == state.grid.edgeCount())
            particles->addColorQuantity("stream function", streamFunctionColors(state))
                ->setEnabled(true);
    } else {
        polyscope::removePointCloud("particles");
    }

    updateFieldView();
    updateVelocityArrows();
}

void Viewer::updateHealth() {
    const FluidState& state = displayedState();
    m_maxDivergence = maxLiquidDivergence(state);
    m_liquidVolume = liquidVolume(state);
}

void Viewer::updateFieldView() {
    using polyscope::DataType;

    const FluidState& state = displayedState();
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
    const auto h = static_cast<float>(displayedState().grid.cellSize());
    m_slabPlane->setPose(m_slicePlane->getCenter() + h * normal, -normal);
}

void Viewer::updateVelocityArrows() {
    const FluidState& state = displayedState();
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
