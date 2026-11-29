#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>

#include "core/io/ply.hpp"

namespace sfs {

static_assert(std::endian::native == std::endian::little);

void writePly(const std::filesystem::path& path, const TriangleMesh& mesh) {
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("cannot write " + path.string());

    out << "ply\n"
        << "format binary_little_endian 1.0\n"
        << "element vertex " << mesh.vertices.size() << "\n"
        << "property float x\n"
        << "property float y\n"
        << "property float z\n"
        << "element face " << mesh.triangles.size() << "\n"
        << "property list uchar int vertex_indices\n"
        << "end_header\n";

    for (const Vec3& vertex : mesh.vertices) {
        const float position[3] = {float(vertex.x()), float(vertex.y()), float(vertex.z())};
        out.write(reinterpret_cast<const char*>(position), sizeof(position));
    }
    for (const Vec3i& triangle : mesh.triangles) {
        const std::uint8_t count = 3;
        const std::int32_t indices[3] = {triangle[0], triangle[1], triangle[2]};
        out.write(reinterpret_cast<const char*>(&count), sizeof(count));
        out.write(reinterpret_cast<const char*>(indices), sizeof(indices));
    }

    if (!out) throw std::runtime_error("cannot write " + path.string());
}

void writePly(const std::filesystem::path& path, const std::vector<Vec3>& points,
              const std::vector<Vec3>& colors) {
    if (colors.size() != points.size())
        throw std::invalid_argument("one colour per point expected in " + path.string());
    std::ofstream out(path, std::ios::binary);
    if (!out) throw std::runtime_error("cannot write " + path.string());

    out << "ply\n"
        << "format binary_little_endian 1.0\n"
        << "element vertex " << points.size() << "\n"
        << "property float x\n"
        << "property float y\n"
        << "property float z\n"
        << "property uchar red\n"
        << "property uchar green\n"
        << "property uchar blue\n"
        << "end_header\n";

    for (std::size_t n = 0; n < points.size(); ++n) {
        const float position[3] = {float(points[n].x()), float(points[n].y()),
                                   float(points[n].z())};
        std::uint8_t color[3];
        for (int channel = 0; channel < 3; ++channel)
            color[channel] = static_cast<std::uint8_t>(
                std::lround(255 * std::clamp(colors[n][channel], Real{0}, Real{1})));
        out.write(reinterpret_cast<const char*>(position), sizeof(position));
        out.write(reinterpret_cast<const char*>(color), sizeof(color));
    }

    if (!out) throw std::runtime_error("cannot write " + path.string());
}

}
