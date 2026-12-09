#include "core/rigid_body.hpp"

#include <algorithm>

namespace sfs {

void computeMassProperties(RigidBody& body, int samples) {
    if (body.radius <= 0) return;

    const Real dx = 2 * body.radius / samples;
    Real volume = 0;
    Eigen::Matrix<Real, 3, 3> inertia = Eigen::Matrix<Real, 3, 3>::Zero();
    for (int k = 0; k < samples; ++k)
        for (int j = 0; j < samples; ++j)
            for (int i = 0; i < samples; ++i) {
                const Vec3 r = dx * Vec3(i + 0.5, j + 0.5, k + 0.5) - Vec3::Constant(body.radius);
                const Real inside = std::clamp(Real{0.5} - body.shape(r) / dx, Real{0}, Real{1});
                if (inside == 0) continue;
                const Real cellVolume = inside * dx * dx * dx;
                volume += cellVolume;
                inertia += cellVolume * (r.squaredNorm() * Eigen::Matrix<Real, 3, 3>::Identity() -
                                         r * r.transpose());
            }
    if (volume <= 0) return;

    body.mass = body.density * volume;
    body.inertia = body.density * inertia;
}

TriangleMesh surfaceMesh(const RigidBody& body, int samples) {
    if (body.mesh) return *body.mesh;
    if (body.radius <= 0) return {};

    constexpr int padding = 2;
    const Real dx = 2 * body.radius / samples;
    const MacGrid lattice(Vec3i::Constant(samples + 2 * padding), dx,
                          Vec3::Constant(-body.radius - padding * dx));
    const Vec3i nodes = lattice.nodeResolution();
    VecX values(lattice.nodeCount());
    for (int k = 0; k < nodes[2]; ++k)
        for (int j = 0; j < nodes[1]; ++j)
            for (int i = 0; i < nodes[0]; ++i)
                values[lattice.nodeIndex(i, j, k)] = body.shape(lattice.nodePosition(i, j, k));
    return marchingCubes(lattice, values);
}

}
