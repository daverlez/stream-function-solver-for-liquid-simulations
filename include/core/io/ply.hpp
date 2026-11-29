#pragma once

#include <filesystem>
#include <vector>

#include "core/surface/surface_mesh.hpp"

namespace sfs {

/*
 * Writes the mesh as a binary little-endian PLY file (float positions, int indices), which
 * Blender, MeshLab and ParaView import directly. Throws std::runtime_error if the file cannot be
 * written.
 */
void writePly(const std::filesystem::path& path, const TriangleMesh& mesh);

/*
 * Writes a point cloud with one colour per point, in the same format (float positions, one uchar
 * per colour channel). Colours are given in [0, 1]. Throws std::invalid_argument if there are not
 * as many colours as points, and std::runtime_error if the file cannot be written.
 */
void writePly(const std::filesystem::path& path, const std::vector<Vec3>& points,
              const std::vector<Vec3>& colors);

}
