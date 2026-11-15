#include <gtest/gtest.h>

#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>

#include "core/io/ply.hpp"

namespace sfs {
namespace {

namespace fs = std::filesystem;

fs::path makeTemporaryPath(const std::string& name) {
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    return fs::temp_directory_path() / ("sfs_test_" + name + "_" + std::to_string(stamp) + ".ply");
}

std::string readFile(const fs::path& path) {
    std::ifstream in(path, std::ios::binary);
    return {std::istreambuf_iterator<char>(in), std::istreambuf_iterator<char>()};
}

TEST(Ply, WritesHeaderFollowedByBinaryData) {
    TriangleMesh tetrahedron;
    tetrahedron.vertices = {Vec3(0, 0, 0), Vec3(1, 0, 0), Vec3(0, 1, 0), Vec3(0, 0, 1)};
    tetrahedron.triangles = {Vec3i(0, 2, 1), Vec3i(0, 1, 3), Vec3i(0, 3, 2), Vec3i(1, 2, 3)};
    const fs::path path = makeTemporaryPath("tetrahedron");
    writePly(path, tetrahedron);
    const std::string file = readFile(path);
    fs::remove(path);

    const std::string header =
        "ply\n"
        "format binary_little_endian 1.0\n"
        "element vertex 4\n"
        "property float x\n"
        "property float y\n"
        "property float z\n"
        "element face 4\n"
        "property list uchar int vertex_indices\n"
        "end_header\n";
    const std::size_t vertexBytes = 4 * 3 * sizeof(float);
    const std::size_t faceBytes = 4 * (1 + 3 * sizeof(std::int32_t));
    ASSERT_EQ(file.size(), header.size() + vertexBytes + faceBytes);
    EXPECT_EQ(file.substr(0, header.size()), header);

    const char* secondVertexBytes = file.data() + header.size() + 3 * sizeof(float);
    float secondVertex[3];
    std::memcpy(secondVertex, secondVertexBytes, sizeof(secondVertex));
    EXPECT_EQ(secondVertex[0], 1.0f);
    EXPECT_EQ(secondVertex[1], 0.0f);
    EXPECT_EQ(secondVertex[2], 0.0f);

    const char* lastFace = file.data() + file.size() - (1 + 3 * sizeof(std::int32_t));
    std::int32_t lastIndices[3];
    std::memcpy(lastIndices, lastFace + 1, sizeof(lastIndices));
    EXPECT_EQ(lastFace[0], 3);
    EXPECT_EQ(lastIndices[0], 1);
    EXPECT_EQ(lastIndices[1], 2);
    EXPECT_EQ(lastIndices[2], 3);
}

TEST(Ply, ThrowsWhenTheFileCannotBeWritten) {
    const fs::path path = makeTemporaryPath("missing").replace_extension() / "mesh.ply";
    EXPECT_THROW(writePly(path, TriangleMesh{}), std::runtime_error);
}

}
}
