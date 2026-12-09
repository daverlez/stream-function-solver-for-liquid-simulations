#include <cassert>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

#include <core/geometry/mesh_sdf.hpp>
#include <igl/centroid.h>
#include <igl/readOBJ.h>
#include <igl/signed_distance.h>
#include <core/geometry/mesh_sdf.hpp>

namespace sfs::geometry {
namespace {
Eigen::Matrix<Real, Eigen::Dynamic, 3> buildVerticesMatrix(const std::vector<Vec3>& vertices) {
    Eigen::Matrix<Real, Eigen::Dynamic, 3> matrix(vertices.size(), 3);

    for (size_t i{}; i < vertices.size(); i++) {
        matrix.row(i) = vertices[i];
    }
    return matrix;
}

Eigen::Matrix<int, Eigen::Dynamic, 3> buildFaceMatrix(const std::vector<Vec3i>& faces) {
    Eigen::Matrix<int, Eigen::Dynamic, 3> matrix(faces.size(), 3);

    for (size_t i{}; i < faces.size(); i++)
        matrix.row(i) = faces[i];
    return matrix;
}
}
TriangleMesh readObj(const std::filesystem::path& path) {
    std::vector<std::vector<Real>> V;
    std::vector<std::vector<int>> F;
    if (!igl::readOBJ(path.string(), V, F) || V.empty() || F.empty())
        throw std::runtime_error("cannot read OBJ file " + path.string());

    TriangleMesh mesh;
    mesh.vertices.reserve(V.size());
    for (const auto& vert : V)
        mesh.vertices.emplace_back(vert[0], vert[1], vert[2]);

    for (const auto& face : F) {
        for (size_t i(1); i+1 < face.size(); i++)
            mesh.triangles.emplace_back(face[0], face[i], face[i+1]);
    }

    if (mesh.triangles.empty())
        throw std::runtime_error("unable to load mesh in " + path.string());
    return mesh;
}
PreparedMesh prepareMesh(TriangleMesh mesh, Real size) {
    Vec3 low, high;
    low = mesh.vertices.front();
    high = mesh.vertices.front();

    for (const auto& vert : mesh.vertices) {
        low = low.cwiseMin(vert);
        high = high.cwiseMax(vert);
    }

    Real scale = size / (high - low).maxCoeff();
    for (auto& v : mesh.vertices)
        v *= scale;

    const auto matrixVertices = buildVerticesMatrix(mesh.vertices);
    const auto matrixFaces = buildFaceMatrix(mesh.triangles);

    Eigen::Matrix<Real, 1, 3> centroid;
    Real volume = 0;
    igl::centroid(matrixVertices, matrixFaces, centroid, volume);

    Vec3 center = centroid.transpose();

    if (!std::isfinite(volume) || std::abs(volume) < 1e-12)
        center = 0.5 * scale * (low + high);

    Real radius = 0;
    for (auto& v : mesh.vertices) {
        v -= center;
        radius = std::max(radius, v.norm());
    }
    return {std::move(mesh), radius};
}
std::vector<Vec3> contactPoints(const TriangleMesh& mesh, int maxPoints) {
    const Real goldenAngle = std::numbers::pi * (3 - std::sqrt(Real{5}));
    std::vector<bool> chosen(mesh.vertices.size(), false);
    std::vector<Vec3> points;
    for (int i = 0; i < maxPoints; ++i) {
        const Real y = 1 - 2 * (i + Real{0.5}) / maxPoints;
        const Real ring = std::sqrt(1 - y * y);
        const Vec3 direction(ring * std::cos(goldenAngle * i), y, ring * std::sin(goldenAngle * i));

        std::size_t furthest = 0;
        for (std::size_t v = 1; v < mesh.vertices.size(); ++v)
            if (mesh.vertices[v].dot(direction) > mesh.vertices[furthest].dot(direction))
                furthest = v;
        if (chosen[furthest]) continue;
        chosen[furthest] = true;
        points.push_back(mesh.vertices[furthest]);
    }
    return points;
}

MeshSdf::MeshSdf(const TriangleMesh& mesh, Real dx, int padding) {
    Vec3 low = mesh.vertices.front();
    Vec3 high = low;
    for (const auto& v : mesh.vertices) {
        low = low.cwiseMin(v);
        high = high.cwiseMax(v);
    }

    const Vec3i cells = ((high - low) / dx).array().ceil().cast<int>().matrix() +
                        Vec3i::Constant(2 * padding);
    m_grid = MacGrid(cells, dx, low - Vec3::Constant(padding * dx));

    const Vec3i res = m_grid.nodeResolution();
    Eigen::Matrix<Real, Eigen::Dynamic, 3> points(m_grid.nodeCount(), 3);
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i)
                points.row(m_grid.nodeIndex(i, j, k)) = m_grid.nodePosition(i, j, k).transpose();

    const auto vertices = buildVerticesMatrix(mesh.vertices);
    const auto faces = buildFaceMatrix(mesh.triangles);

    Eigen::Matrix<Real, Eigen::Dynamic, 1> S;
    Eigen::Matrix<int, Eigen::Dynamic, 1> I;
    Eigen::Matrix<Real, Eigen::Dynamic, 3> C;
    Eigen::Matrix<Real, Eigen::Dynamic, 3> N;
    igl::signed_distance(points, vertices, faces,
                         igl::SIGNED_DISTANCE_TYPE_FAST_WINDING_NUMBER, S, I, C, N);
    m_phi = S;
}
Real MeshSdf::operator()(const Vec3& p) const {
    const auto res = m_grid.nodeResolution();
    const Vec3 g = (p - m_grid.origin()) / m_grid.cellSize();
    const Vec3 clamped = g.cwiseMax(Vec3::Zero()).cwiseMin((res - Vec3i::Ones()).cast<Real>());
    const Real outside = m_grid.cellSize() * (g - clamped).norm();
    const Vec3i low = clamped.cast<int>().cwiseMin(res - Vec3i::Constant(2));
    const Vec3 t = clamped - low.cast<Real>();

    Real value = 0;
    for (int corner = 0; corner < 8; ++corner) {
        const Vec3i offset(corner & 1, (corner >> 1) & 1, corner >> 2);
        Real weight = 1;
        for (int a = 0; a < 3; ++a)
            weight *= offset[a] ? t[a] : 1 - t[a];
        value += weight * m_phi[m_grid.nodeIndex(low + offset)];
    }
    return value + outside;
}
}
