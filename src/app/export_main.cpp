#include <exception>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "core/io/mesh_export.hpp"

int main(int argc, char** argv) {
    std::vector<std::string> arguments(argv + 1, argv + argc);
    const bool raw = std::erase(arguments, "--raw") > 0;
    if (arguments.empty() || arguments.size() > 2) {
        std::cerr << "usage: sfs_export RECORDING_DIRECTORY [OUTPUT_DIRECTORY] [--raw]\n"
                  << "(the meshes go to RECORDING_DIRECTORY/meshes by default; --raw meshes the\n"
                  << "simulated liquid level set instead of rebuilding it from the particles)\n";
        return 1;
    }
    const std::filesystem::path recording = arguments[0];
    const std::filesystem::path output =
        arguments.size() == 2 ? std::filesystem::path(arguments[1]) : recording / "meshes";

    try {
        sfs::exportMeshes(recording, output, !raw, [](sfs::Index written, sfs::Index total) {
            std::cout << "\rexported frame " << written << " / " << total << std::flush;
        });
    } catch (const std::exception& error) {
        std::cerr << "\nexport failed: " << error.what() << '\n';
        return 1;
    }

    std::cout << "\nmeshes written to " << output.string() << '\n';
    return 0;
}
