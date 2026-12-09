#pragma once

#include <cstdint>
#include <filesystem>
#include <optional>
#include <string>
#include <vector>

#include "core/common/types.hpp"
#include "core/fluid_state.hpp"
#include "core/io/recording.hpp"
#include "core/scenes/scene.hpp"

namespace polyscope {
class VolumeGrid;
class SlicePlane;
}

namespace sfs {
class Simulation;
}

namespace sfs::app {

enum class FieldView { None, LiquidPhi, SolidPhi, Divergence, Speed };

class Viewer {
public:
    explicit Viewer(Simulation& simulation);

    /*
     * Switches the viewer to replay mode: instead of simulating, it shows the frames of a recording
     * made with the Record checkbox. Can be called before run() or while running (the Recordings
     * section of the panel does that). Throws std::runtime_error if the directory does not hold a
     * valid recording, leaving the viewer unchanged.
     */
    void openReplay(const std::filesystem::path& directory);

    void run();

private:
    void drawGui();
    void drawLiveControls();
    void drawRecordingsBrowser();
    void drawReplayControls();
    void drawViewControls();
    void drawStats();
    void startRun();
    void startRecording();
    void stopRecording();
    void refreshRecordings();
    void returnToLive();
    void advanceLive();
    void showReplayFrame(Index frame);
    void registerGrids();
    void updateVisualization();
    void updateHealth();
    void updateFieldView();
    void syncSlabPlane();
    void updateVelocityArrows();
    [[nodiscard]] const FluidState& displayedState() const;

    void registerSolidSurfaces();

    Simulation& m_simulation;
    polyscope::VolumeGrid* m_liquidGrid = nullptr;
    polyscope::VolumeGrid* m_fieldGrid = nullptr;
    polyscope::SlicePlane* m_slicePlane = nullptr;
    polyscope::SlicePlane* m_slabPlane = nullptr;

    bool m_playing = false;
    bool m_blewUp = false;
    SceneType m_sceneType = SceneType::DamBreak;
    FieldView m_fieldView = FieldView::None;
    bool m_showVelocity = false;

    int m_resolution = 32;
    float m_stopTime = 0;
    Real m_maxDivergence = 0;
    Real m_liquidVolume = 0;
    Real m_initialVolume = 0;

    std::optional<RecordingWriter> m_recorder;
    std::optional<RecordingReader> m_replay;
    std::filesystem::path m_replayDirectory;
    std::vector<std::filesystem::path> m_recordings;
    int m_selectedRecording = 0;
    FluidState m_replayState;
    Index m_replayFrame = 0;
    Real m_replayTime = 0;
    Real m_replayClock = 0;
    std::string m_message;

    static constexpr Real m_recordingFramesPerSecond = 30;
    static constexpr std::uintmax_t m_minimumFreeBytes = 5'000'000'000;
};

}
