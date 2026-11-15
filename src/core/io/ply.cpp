#include <bit>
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

}
