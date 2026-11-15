#include <exception>
#include <filesystem>
#include <iostream>

#include "core/io/mesh_export.hpp"

int main(int argc, char** argv) {
    if (argc != 2 && argc != 3) {
        std::cerr << "usage: sfs_export RECORDING_DIRECTORY [OUTPUT_DIRECTORY]\n"
                  << "(the meshes go to RECORDING_DIRECTORY/meshes by default)\n";
        return 1;
    }
    const std::filesystem::path recording = argv[1];
    const std::filesystem::path output = argc == 3 ? argv[2] : recording / "meshes";

    try {
        sfs::exportMeshes(recording, output, [](sfs::Index written, sfs::Index total) {
            std::cout << "\rexported frame " << written << " / " << total << std::flush;
        });
    } catch (const std::exception& error) {
        std::cerr << "\nexport failed: " << error.what() << '\n';
        return 1;
    }

    std::cout << "\nmeshes written to " << output.string() << '\n';
    return 0;
}
