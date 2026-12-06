#pragma once
#include <vector>

#include <__filesystem/filesystem_error.h>
#include <core/common/types.hpp>

#include "core/grid/mac_grid.hpp"
#include "core/surface/surface_mesh.hpp"

namespace sfs::geometry {

struct PreparedMesh {
    TriangleMesh mesh;
    Real radius = 0;
};

TriangleMesh readObj(std::filesystem::path& path);
PreparedMesh prepareMesh(TriangleMesh mesh, Real size);
std::vector<Vec3> contactPoints(const TriangleMesh& mesh, int maxPoints = 256);

class MeshSdf {
public:
    MeshSdf(const TriangleMesh& mesh, Real dx, int padding = 3);
    [[nodiscard]] Real operator()(const Vec3& p) const;

private:
    MacGrid m_grid;
    VecX m_phi;
};
}