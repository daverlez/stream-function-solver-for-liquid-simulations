#include <gtest/gtest.h>

#include <Eigen/Geometry>
#include <algorithm>
#include <map>
#include <numbers>
#include <utility>

#include "core/grid/sampling.hpp"
#include "core/surface/surface_mesh.hpp"

namespace sfs {
namespace {

Real enclosedVolume(const TriangleMesh& mesh) {
    Real volume = 0;
    for (const Vec3i& t : mesh.triangles)
        volume += mesh.vertices[t[0]].dot(mesh.vertices[t[1]].cross(mesh.vertices[t[2]])) / 6;
    return volume;
}

bool isClosed(const TriangleMesh& mesh) {
    std::map<std::pair<int, int>, int> uses;
    for (const Vec3i& t : mesh.triangles)
        for (int e = 0; e < 3; ++e) ++uses[{t[e], t[(e + 1) % 3]}];
    for (const auto& [edge, count] : uses) {
        const auto twin = uses.find({edge.second, edge.first});
        if (count != 1 || twin == uses.end() || twin->second != 1) return false;
    }
    return true;
}

TEST(SurfaceMesh, NoZeroCrossingGivesNoTriangles) {
    const MacGrid lattice(Vec3i(4, 4, 4), 0.25);
    const TriangleMesh mesh = marchingCubes(lattice, VecX::Ones(lattice.nodeCount()));
    EXPECT_TRUE(mesh.vertices.empty());
    EXPECT_TRUE(mesh.triangles.empty());
}

TEST(SurfaceMesh, PlaneGetsOneVertexPerCrossedEdge) {
    const MacGrid lattice(Vec3i(5, 6, 7), 0.1);
    const VecX phi = sampleAtNodes(lattice, [](const Vec3& p) { return p.y() - 0.33; });
    const TriangleMesh mesh = marchingCubes(lattice, phi);

    EXPECT_EQ(mesh.vertices.size(), 6 * 8);
    EXPECT_EQ(mesh.triangles.size(), 2 * 5 * 7);
    for (const Vec3& vertex : mesh.vertices) EXPECT_NEAR(vertex.y(), 0.33, 1e-12);
}

TEST(SurfaceMesh, SphereIsClosedAndFacesOutwards) {
    const MacGrid lattice(Vec3i(20, 20, 20), 0.05);
    const Vec3 centre(0.52, 0.47, 0.5);
    const Real radius = 0.3;
    const VecX phi = sampleAtNodes(lattice,
        [&](const Vec3& p) { return (p - centre).norm() - radius; }
    );
    const TriangleMesh mesh = marchingCubes(lattice, phi);

    EXPECT_TRUE(isClosed(mesh));
    const Real exact = 4.0 / 3.0 * std::numbers::pi * radius * radius * radius;
    EXPECT_NEAR(enclosedVolume(mesh), exact, 0.03 * exact);
    for (const Vec3& vertex : mesh.vertices) EXPECT_NEAR((vertex - centre).norm(), radius, 0.005);
}

TEST(SurfaceMesh, AmbiguousCubesStillGiveAClosedMesh) {
    const MacGrid lattice(Vec3i(12, 12, 12), 1.0);
    VecX phi = VecX::Random(lattice.nodeCount());
    for (int k = 0; k <= 12; ++k)
        for (int j = 0; j <= 12; ++j)
            for (int i = 0; i <= 12; ++i)
                if (std::min({i, j, k}) == 0 || std::max({i, j, k}) == 12)
                    phi[lattice.nodeIndex(i, j, k)] = 1;

    EXPECT_TRUE(isClosed(marchingCubes(lattice, phi)));
}

}
}
