#include "app/viewer.hpp"
#include "core/simulation.hpp"

int main() {
    sfs::Simulation simulation;
    sfs::app::Viewer viewer(simulation);
    viewer.run();
    return 0;
}
