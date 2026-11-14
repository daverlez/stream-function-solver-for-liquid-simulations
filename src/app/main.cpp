#include <exception>
#include <iostream>
#include <string>

#include "app/viewer.hpp"
#include "core/simulation.hpp"

int main(int argc, char** argv) {
    sfs::Simulation simulation;
    sfs::app::Viewer viewer(simulation);

    if (argc == 3 && std::string(argv[1]) == "--replay") {
        try {
            viewer.openReplay(argv[2]);
        } catch (const std::exception& error) {
            std::cerr << "cannot open recording: " << error.what() << '\n';
            return 1;
        }
    } else if (argc != 1) {
        std::cerr << "usage: sfs_app [--replay RECORDING_DIRECTORY]\n";
        return 1;
    }

    viewer.run();
    return 0;
}
