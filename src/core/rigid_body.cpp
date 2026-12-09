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

}
