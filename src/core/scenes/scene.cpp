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
    scene.liquid = [h](const Vec3& p) {
        return boxSignedDistance(p, Vec3::Constant(-1), Vec3(0.4, 0.6, 2));
    };
    scene.solid = [h](const Vec3& p) {
        return -boxSignedDistance(p, Vec3::Constant(h), Vec3::Constant(1 - h));
    };
}

}