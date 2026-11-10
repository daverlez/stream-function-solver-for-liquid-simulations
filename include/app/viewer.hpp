#pragma once

#include "core/common/types.hpp"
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

    void run();

private:
    void drawGui();
    void drawStats();
    void startRun();
    void registerGrids();
    void updateVisualization();
    void updateHealth();
    void updateFieldView();
    void syncSlabPlane();
    void updateVelocityArrows();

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
    Real m_maxDivergence = 0;
    Real m_liquidVolume = 0;
    Real m_initialVolume = 0;
};

}
