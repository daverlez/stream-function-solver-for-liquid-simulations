#include <algorithm>

#include "core/scenes/scene.hpp"

namespace sfs {

Real boxSignedDistance(const Vec3& p, const Vec3& lo, const Vec3& hi) {
    // https://iquilezles.org/articles/distfunctions/
    const Vec3 d = (lo - p).cwiseMax(p - hi);
    return d.cwiseMax(0.0).norm() + std::min(d.maxCoeff(), 0.0);
}

Scene makeDamBreakScene(int resolution) {
    const Real h = 1.0 / resolution;

    Scene scene;
    scene.name = "Dam Break";
    scene.resolution = Vec3i::Constant(resolution);
    scene.cellSize = h;

    /*
     * Note: the liquid column SDF reaches into places where there are solids (e.g. into the solid
     * cells in the boundary, and even outside the domain). This is intended: liquidPhi should
     * measure the distance to the free surface, not to the places where the liquid touches a wall
     * (these are described by solidPhi).
     * In general, the correct test when asking "is this point liquid?" is
     *      liquidPhi < 0 && solidPhi > 0
     */
    scene.liquid = [](const Vec3& p) {
        return boxSignedDistance(p, Vec3::Constant(-1), Vec3(0.4, 0.6, 2));
    };
    scene.solid = [h](const Vec3& p) {
        return -boxSignedDistance(p, Vec3::Constant(h), Vec3::Constant(1 - h));
    };

    return scene;
}

}