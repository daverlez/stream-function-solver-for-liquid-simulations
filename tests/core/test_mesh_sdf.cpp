#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <fstream>
#include <string>

#include "core/geometry/mesh_sdf.hpp"

namespace fs = std::filesystem;

namespace sfs {
namespace {

TEST(MeshSdf, ReadObjLoadsCouch) {
    fs::path path = fs::path(SFS_SOURCE_DIR) / "output" / "meshes" / "couch_tri.obj";
    if (!fs::exists(path)) GTEST_SKIP() << "missing " << path;

    const auto mesh = geometry::readObj(path);

    ASSERT_GT(mesh.vertices.size(), 0);
    ASSERT_GT(mesh.triangles.size(), 0);
}

    

}  // namespace
}  // namespace sfs
