#pragma once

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
    void updateVisualization();

    Simulation& m_simulation;
    bool m_playing = false;
};

}
