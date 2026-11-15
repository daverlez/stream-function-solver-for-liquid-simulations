#pragma once

#include <filesystem>

#include "core/surface/surface_mesh.hpp"

namespace sfs {

/*
 * Writes the mesh as a binary little-endian PLY file (float positions, int indices), which
 * Blender, MeshLab and ParaView import directly. Throws std::runtime_error if the file cannot be
 * written.
 */
void writePly(const std::filesystem::path& path, const TriangleMesh& mesh);

}
