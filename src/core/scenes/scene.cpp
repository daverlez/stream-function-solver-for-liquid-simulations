#include <algorithm>

#include "core/scenes/scene.hpp"

namespace sfs {
namespace {

Scene makeClosedUnitCube(std::string name, int resolution) {
    const Real h = 1.0 / resolution;

    Scene scene;
    scene.name = std::move(name);
    scene.resolution = Vec3i::Constant(resolution);
    scene.cellSize = h;
    scene.solid = [h](const Vec3& p) {
        return -boxSignedDistance(p, Vec3::Constant(h), Vec3::Constant(1 - h));
    };
    return scene;
}

Real poolSignedDistance(const Vec3& p, Real depth) {
    return boxSignedDistance(p, Vec3::Constant(-1), Vec3(2, depth, 2));
}

}


Real boxSignedDistance(const Vec3& p, const Vec3& lo, const Vec3& hi) {
    // https://iquilezles.org/articles/distfunctions/
    const Vec3 d = (lo - p).cwiseMax(p - hi);
    return d.cwiseMax(0.0).norm() + std::min(d.maxCoeff(), 0.0);
}

Real sphereSignedDistance(const Vec3& p, const Vec3& center, Real radius) {
    return (p - center).norm() - radius;
}

Scene makeDamBreakHoles(int resolution) {
    Scene scene = makeDamBreakScene(resolution);
    scene.name = "Dam break with holes";
    auto container = scene.solid;

    scene.solid = [container](const Vec3& p) {
        Real slab = boxSignedDistance(p, Vec3(0.4, -1, -1), Vec3(0.5, 2, 2));
        // if another gap is desired (rectangular and at the bottom of the dam)
        // Real bottomGap = boxSignedDistance(p, Vec3(0.3, -1, -1), Vec3(0.6, 0.25, 2)); 
        Real hole = std::hypot(p.y() - 0.1, p.z() - 0.5) - 0.1;
        Real wall = std::max({slab, -hole});
        return std::min(container(p), wall);
    };

    return scene;
}

Scene makeDamBreakScene(int resolution) {
    Scene scene = makeClosedUnitCube("Dam break", resolution);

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
    return scene;
}

Scene makeSphereDropScene(int resolution) {
    Scene scene = makeClosedUnitCube("Sphere drop", resolution);
    scene.liquid = [](const Vec3& p) {
        return std::min(poolSignedDistance(p, 0.3),
                        sphereSignedDistance(p, Vec3(0.5, 0.7, 0.5), 0.15));
    };
    return scene;
}

Scene makeAirBubbleScene(int resolution) {
    Scene scene = makeClosedUnitCube("Air bubble", resolution);
    scene.liquid = [](const Vec3& p) {
        return std::max(poolSignedDistance(p, 0.8),
                        -sphereSignedDistance(p, Vec3(0.5, 0.3, 0.5), 0.15));
    };
    return scene;
}

Scene makeScene(SceneType type, int resolution) {
    switch (type) {
        case SceneType::DamBreak:
            return makeDamBreakScene(resolution);
        case SceneType::DamBreakHoles:
            return makeDamBreakHoles(resolution);
        case SceneType::SphereDrop:
            return makeSphereDropScene(resolution);
        case SceneType::AirBubble:
            return makeAirBubbleScene(resolution);
    }
    return makeDamBreakScene(resolution);
}

}