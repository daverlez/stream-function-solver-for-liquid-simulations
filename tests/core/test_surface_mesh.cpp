#include <gtest/gtest.h>

#include <Eigen/Geometry>
#include <algorithm>
#include <map>
#include <numbers>
#include <random>
#include <utility>

#include "core/fluid_state.hpp"
#include "core/grid/sampling.hpp"
#include "core/scenes/scene.hpp"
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

FluidState makeState(const Scene& scene) {
    FluidState state;
    state.allocate(scene.makeGrid());
    state.liquidPhi = sampleAtCells(state.grid, scene.liquid);
    state.solidPhi = sampleAtNodes(state.grid, scene.solid);
    return state;
}

std::pair<Vec3, Vec3> bounds(const TriangleMesh& mesh) {
    Vec3 low = Vec3::Constant(1e30);
    Vec3 high = Vec3::Constant(-1e30);
    for (const Vec3& vertex : mesh.vertices) {
        low = low.cwiseMin(vertex);
        high = high.cwiseMax(vertex);
    }
    return {low, high};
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

TEST(SurfaceMesh, LiquidMeshIsClosedAndStopsAtTheWalls) {
    const FluidState state = makeState(makeDamBreakScene(32));
    const Real h = state.grid.cellSize();
    const TriangleMesh mesh = liquidSurfaceMesh(state);

    EXPECT_TRUE(isClosed(mesh));
    const Real exact = (0.4 - h) * (0.6 - h) * (1 - 2 * h);
    EXPECT_NEAR(enclosedVolume(mesh), exact, 0.02 * exact);

    const auto [low, high] = bounds(mesh);
    EXPECT_LT((low - Vec3::Constant(h)).cwiseAbs().maxCoeff(), 1e-9);
    EXPECT_LT((high - Vec3(0.4, 0.6, 1 - h)).cwiseAbs().maxCoeff(), 1e-9);
}

TEST(SurfaceMesh, SmoothSurfaceOfAPoolStaysLevelUpToTheWalls) {
    FluidState state = makeState(makeDamBreakScene(32));
    const Real h = state.grid.cellSize();
    const Vec3i& res = state.grid.resolution();
    const Real level = 0.3;
    std::mt19937 random(1);
    std::uniform_real_distribution<Real> jitter(-0.125, 0.125);
    for (int k = 1; k < res[2] - 1; ++k)
        for (int j = 1; j < res[1] - 1; ++j)
            for (int i = 1; i < res[0] - 1; ++i)
                for (int corner = 0; corner < 8; ++corner) {
                    Vec3 position = state.grid.origin();
                    for (int a = 0; a < 3; ++a)
                        position[a] += h * (Vec3i(i, j, k)[a] + 0.25 + 0.5 * ((corner >> a) & 1) +
                                            jitter(random));
                    if (position.y() < level) state.particles.positions.push_back(position);
                }
    const TriangleMesh mesh = liquidSurfaceMesh(state, true);

    EXPECT_TRUE(isClosed(mesh));
    const Real exact = (level - h) * (1 - 2 * h) * (1 - 2 * h);
    EXPECT_NEAR(enclosedVolume(mesh), exact, 0.03 * exact);

    Real middle = 0;
    Real besideWalls = 0;
    int middleCount = 0;
    int besideWallsCount = 0;
    for (const Vec3& vertex : mesh.vertices) {
        if (vertex.y() < level - 2 * h) continue;
        const Real fromWall =
            std::min({vertex.x() - h, 1 - h - vertex.x(), vertex.z() - h, 1 - h - vertex.z()});
        if (fromWall > 3 * h) {
            middle += vertex.y();
            ++middleCount;
        } else if (fromWall > 0.2 * h && fromWall < h) {
            besideWalls += vertex.y();
            ++besideWallsCount;
        }
    }
    ASSERT_GT(middleCount, 0);
    ASSERT_GT(besideWallsCount, 0);
    EXPECT_NEAR(besideWalls / besideWallsCount, middle / middleCount, 0.1 * h);
}

TEST(SurfaceMesh, BlendOverTimeAveragesJitterButStaysNearTheCurrentFrame) {
    const Real h = 0.1;
    std::vector<VecX> frames;
    for (int frame = 0; frame < 5; ++frame) {
        VecX phi(2);
        phi[0] = 0.3 + (frame % 2 == 0 ? 0.1 : -0.1) * h;
        phi[1] = frame == 2 ? -0.5 * h : 2 * h;
        frames.push_back(phi);
    }
    std::vector<const VecX*> window;
    for (const VecX& phi : frames) window.push_back(&phi);

    const VecX blended = blendOverTime(window, 2, h);
    EXPECT_NEAR(blended[0], 0.3, 1e-12);
    EXPECT_NEAR(blended[1], -0.25 * h, 1e-12);

    const VecX first = blendOverTime({window[2], window[3], window[4]}, 0, h);
    EXPECT_NEAR(first[0], 0.3 + (6 - 4 + 1) / 11.0 * 0.1 * h, 1e-12);
}

TEST(SurfaceMesh, SolidMeshIsInsetAndFacesTheFluid) {
    const FluidState state = makeState(makeDamBreakScene(32));
    const Real h = state.grid.cellSize();
    const Real inset = 0.1 * h;
    const TriangleMesh mesh = solidSurfaceMesh(state, inset);

    EXPECT_TRUE(isClosed(mesh));
    const Real side = 1 - 2 * (h - inset);
    EXPECT_NEAR(enclosedVolume(mesh), -side * side * side, 1e-3);

    const auto [low, high] = bounds(mesh);
    EXPECT_LT((low - Vec3::Constant(h - inset)).cwiseAbs().maxCoeff(), 1e-9);
    EXPECT_LT((high - Vec3::Constant(1 - h + inset)).cwiseAbs().maxCoeff(), 1e-9);
}

}
}
