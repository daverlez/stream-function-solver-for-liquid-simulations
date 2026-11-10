#pragma once

#include "core/common/types.hpp"
#include "core/scenes/scene.hpp"

namespace polyscope {
class VolumeGrid;
}

namespace sfs {
class Simulation;
}

namespace sfs::app {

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

    Simulation& m_simulation;
    polyscope::VolumeGrid* m_liquidGrid = nullptr;
    bool m_playing = false;
    bool m_blewUp = false;
    SceneType m_sceneType = SceneType::DamBreak;
    int m_resolution = 32;
    Real m_maxDivergence = 0;
    Real m_liquidVolume = 0;
    Real m_initialVolume = 0;
};

}
