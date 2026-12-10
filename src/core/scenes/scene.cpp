#include "core/scenes/scene.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <vector>

#include <Eigen/Geometry>

#include <core/common/types.hpp>
#include <core/geometry/mesh_sdf.hpp>
#include <memory>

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

std::vector<Vec3> boxEdgePoints(const Vec3& half, Real spacing) {
    std::vector<Vec3> points;
    for (int axis = 0; axis < 3; ++axis) {
        const int b = (axis + 1) % 3;
        const int c = (axis + 2) % 3;
        const int samples = std::max(1, static_cast<int>(std::ceil(2 * half[axis] / spacing)));
        for (int edge = 0; edge < 4; ++edge) {
            Vec3 point;
            point[b] = edge & 1 ? half[b] : -half[b];
            point[c] = edge & 2 ? half[c] : -half[c];
            for (int i = axis == 0 ? 0 : 1; i <= (axis == 0 ? samples : samples - 1); ++i) {
                point[axis] = half[axis] * (2.0 * i / samples - 1);
                points.push_back(point);
            }
        }
    }
    return points;
}

constexpr Real tankHeightOfWidth = 0.86;
constexpr Real levelOfTankHeight = 0.37;
constexpr Real layerOfTankHeight = 0.04;
constexpr Real tankWallInCells = 2;

enum class HoleShape { Diamond, Star, Circle };

struct Hole {
    HoleShape shape;
    Real column;
    Real row;
};

constexpr Hole tankHoles[] = {
    {HoleShape::Diamond, 0.19, 0.37}, {HoleShape::Star, 0.40, 0.37},
    {HoleShape::Diamond, 0.61, 0.37}, {HoleShape::Star, 0.83, 0.37},
    {HoleShape::Star, 0.20, 0.15},    {HoleShape::Circle, 0.41, 0.15},
    {HoleShape::Star, 0.61, 0.15},    {HoleShape::Circle, 0.83, 0.15},
};

Real squareSignedDistance(const Vec2& p, Real halfSide) {
    const Vec2 d = p.cwiseAbs() - Vec2::Constant(halfSide);
    return d.cwiseMax(0.0).norm() + std::min(d.maxCoeff(), 0.0);
}

Real starSignedDistance(Vec2 p, Real radius, Real innerRatio) {
    // https://iquilezles.org/articles/distfunctions2d/
    const Vec2 k1(0.809016994375, -0.587785252292);
    const Vec2 k2(-k1.x(), k1.y());
    p.x() = std::abs(p.x());
    p -= 2 * std::max(k1.dot(p), 0.0) * k1;
    p -= 2 * std::max(k2.dot(p), 0.0) * k2;
    p.x() = std::abs(p.x());
    p.y() -= radius;
    const Vec2 ba = innerRatio * Vec2(-k1.y(), k1.x()) - Vec2(0, 1);
    const Real t = std::clamp(p.dot(ba) / ba.dot(ba), 0.0, radius);
    const Real side = p.y() * ba.x() - p.x() * ba.y();
    return (p - t * ba).norm() * ((side > 0) - (side < 0));
}

Real holeSignedDistance(const Hole& hole, const Vec2& offset, Real width) {
    switch (hole.shape) {
        case HoleShape::Diamond: {
            const Vec2 turned(offset.x() + offset.y(), offset.y() - offset.x());
            return squareSignedDistance(turned / std::numbers::sqrt2, 0.06 * width);
        }
        case HoleShape::Star:
            return starSignedDistance(offset, 0.088 * width, 0.5);
        case HoleShape::Circle:
            return offset.norm() - 0.075 * width;
    }
    return offset.norm();
}

}

void addObj(Scene& scene, const ObjSolid& solid) {
    const std::filesystem::path file =
        std::filesystem::path(SFS_SOURCE_DIR) / "output" / "meshes" / solid.file;
    const geometry::PreparedMesh prepared =
        geometry::prepareMesh(geometry::readObj(file), solid.size);

    const auto sdf = std::make_shared<const geometry::MeshSdf>(prepared.mesh, scene.cellSize / 2);

    if (solid.kind == ObjKind::Obstacle) {
        scene.solid = [previous = scene.solid, sdf, position = solid.position,
                       rotation = solid.rotation](const Vec3& p) {
            return std::min(previous(p), (*sdf)(rotation.transpose() * (p - position)));
        };
        return;
    }

    RigidBody body;
    body.shape = [sdf](const Vec3& p) {
        return (*sdf)(p);
    };

    body.radius = prepared.radius;
    body.contactPoints = geometry::contactPoints(prepared.mesh);
    body.mesh = std::make_shared<const TriangleMesh>(prepared.mesh);
    body.density = solid.density;
    body.scripted = solid.scripted;
    body.centerOfMass = solid.position;
    body.rotation = solid.rotation;
    body.velocity = solid.velocity;
    body.angularVelocity = solid.angularVelocity;

    scene.bodies.push_back(body);
}

Real boxSignedDistance(const Vec3& p, const Vec3& lo, const Vec3& hi) {
    // https://iquilezles.org/articles/distfunctions/
    const Vec3 d = (lo - p).cwiseMax(p - hi);
    return d.cwiseMax(0.0).norm() + std::min(d.maxCoeff(), 0.0);
}

Real sphereSignedDistance(const Vec3& p, const Vec3& center, Real radius) {
    return (p - center).norm() - radius;
}

Real cylinderSignedDistance(const Vec3& p, const Vec3& a, const Vec3& b, Real r) {
    // https://iquilezles.org/articles/distfunctions/
    const Vec3 ba = b - a;
    const Vec3 pa = p - a;
    const Real baba = ba.dot(ba);
    const Real paba = pa.dot(ba);
    const Real x = (pa * baba - ba * paba).norm() - r * baba;
    const Real y = std::abs(paba - baba * 0.5) - baba * 0.5;
    const Real x2 = x * x;
    const Real y2 = y * y * baba;
    const Real d =
        (std::max(x, y) < 0.0) ? -std::min(x2, y2) : ((x > 0.0 ? x2 : 0.0) + (y > 0.0 ? y2 : 0.0));
    return ((d > 0) - (d < 0)) * std::sqrt(std::abs(d)) / baba;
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

Scene makeHourglassScene(int resolution) {
    Scene scene = makeClosedUnitCube("hourglass", resolution);

    const Vec3 upperCenter(0.5, 0.75, 0.5);  // from 0.55 to 0.95
    const Vec3 lowerCenter(0.5, 0.25, 0.5);  // from 0.05 to 0.45
    const Real chamberRadius = 0.2;

    const Vec3 channelBottom(0.5, 0.4, 0.5);
    const Vec3 channelTop(0.5, 0.56, 0.5);
    const Real channelRadius = std::max(0.03, 2.5 * scene.cellSize);

    scene.solid = [=](const Vec3& p) {
        const Real cavity =
            std::min({sphereSignedDistance(p, upperCenter, chamberRadius),
                      sphereSignedDistance(p, lowerCenter, chamberRadius),
                      cylinderSignedDistance(p, channelBottom, channelTop, channelRadius)});
        return -cavity;  // solid everywhere except inside the cavity
    };

    scene.liquid = [=](const Vec3& p) {
        const Real sphere = sphereSignedDistance(p, upperCenter, chamberRadius);
        const Real belowCenter = p.y() - upperCenter.y();  // negative below the sphere's center
        return std::max(sphere, belowCenter);
    };
    return scene;
}

Scene makeObliqueDamScene(int resolution, Real angleDegrees) {
    Scene scene = makeClosedUnitCube("Oblique dam", resolution);

    const Real angle = angleDegrees * std::numbers::pi / 180;
    const Real cosA = std::cos(angle);
    const Real sinA = std::sin(angle);

    // Block on the floor, in its own frame: 0.1 thick (x), 0.4 long (z), 0.5 tall. It reaches
    // below the floor so that it merges with the container wall.
    const Vec3 blockCenter(0.65, 0, 0.5);
    const Vec3 blockLo(-0.05, -1, -0.2);
    const Vec3 blockHi(0.05, 0.5, 0.2);

    auto container = scene.solid;
    scene.solid = [=](const Vec3& p) {
        const Vec3 d = p - blockCenter;
        // Rotation about y, into the block's frame
        const Vec3 q(cosA * d.x() - sinA * d.z(), d.y(), sinA * d.x() + cosA * d.z());
        return std::min(container(p), boxSignedDistance(q, blockLo, blockHi));
    };

    // The column leaves a gap before the block. Like in makeDamBreakScene, it reaches into the
    // walls on purpose.
    scene.liquid = [](const Vec3& p) {
        return boxSignedDistance(p, Vec3::Constant(-1), Vec3(0.35, 0.6, 2));
    };
    return scene;
}

Scene makeClosedTankScene(int resolution) {
    const Real h = 1.0 / resolution;
    Scene scene;
    scene.name = "Closed tank";
    scene.resolution = Vec3i(2 * resolution, 2 * resolution, resolution);
    scene.cellSize = h;

    const Vec3 low = Vec3::Constant(h);
    const Vec3 high = Vec3(2, 2, 1) - Vec3::Constant(h);
    const Real width = high.x() - low.x();
    const Real thickness = tankWallInCells * h;
    const Real tankHeight = tankHeightOfWidth * width;
    const Real ceiling = low.y() + tankHeight;
    const Real layer = layerOfTankHeight * tankHeight;
    const Real level = levelOfTankHeight * tankHeight;
    const Real depths = high.z() - low.z() - thickness;
    const Real wallBack = low.z() + depths * (level - layer) / (tankHeight - layer);
    const Real wallFront = wallBack + thickness;

    const auto holes = [=](const Vec3& p) {
        Real nearest = std::numeric_limits<Real>::max();
        for (const Hole& hole : tankHoles) {
            const Vec2 center(low.x() + hole.column * width, low.y() + hole.row * tankHeight);
            const Vec2 offset = Vec2(p.x(), p.y()) - center;
            nearest = std::min(nearest, holeSignedDistance(hole, offset, width));
        }
        return nearest;
    };

    scene.solid = [=](const Vec3& p) {
        const Real container = -boxSignedDistance(p, low, high);
        const Real wall =
            boxSignedDistance(p, Vec3(-1, -1, wallBack), Vec3(3, ceiling + thickness, wallFront));
        const Real lid =
            boxSignedDistance(p, Vec3(-1, ceiling, -1), Vec3(3, ceiling + thickness, wallFront));
        return std::min({container, std::max(wall, -holes(p)), lid});
    };
    scene.liquid = [=](const Vec3& p) {
        const Real tank = boxSignedDistance(p, Vec3::Constant(-1), Vec3(3, ceiling, wallBack));
        const Real floor =
            boxSignedDistance(p, Vec3(-1, -1, wallFront), Vec3(3, low.y() + layer, 2));
        return std::min(tank, floor);
    };
    return scene;
}

Scene makePaddleScene(int resolution) {
    Scene scene = makeClosedUnitCube("Paddle", resolution);
    scene.liquid = [](const Vec3& p) {
        return poolSignedDistance(p, 0.5);
    };

    const Vec3 half(0.05, 0.3, 0.15);
    RigidBody paddle;
    paddle.shape = [half](const Vec3& p) {
        return boxSignedDistance(p, -half, half);
    };
    paddle.radius = half.norm();
    paddle.scripted = true;
    paddle.velocity = Vec3(0.4, 0, 0);
    paddle.centerOfMass = Vec3(0.25, 0.45, 0.5);
    paddle.contactPoints = boxEdgePoints(half, scene.cellSize);

    scene.bodies.push_back(paddle);
    return scene;
}

Scene makeBoxDropScene(int resolution) {
    Scene scene = makeClosedUnitCube("Box drop", resolution);
    scene.liquid = [](const Vec3& p) { return poolSignedDistance(p, 0.5); };

    const Vec3 half(0.1, 0.06, 0.1);
    RigidBody box;
    box.shape = [half](const Vec3& p) { return boxSignedDistance(p, -half, half); };
    box.radius = half.norm();
    box.density = 0.5;
    box.scripted = false;
    box.centerOfMass = Vec3(0.5, 0.8, 0.5);
    box.rotation = Eigen::AngleAxis<Real>(0.15, Vec3::UnitZ()).toRotationMatrix();
    box.contactPoints = boxEdgePoints(half, scene.cellSize);

    scene.bodies.push_back(box);
    return scene;
}

Scene makeCouchScene(int resolution) {
    Scene scene = makeClosedUnitCube("Couch", resolution);
    scene.liquid = [](const Vec3& p) { return poolSignedDistance(p, 0.4); };
    addObj(scene, {.file = "couch.obj", .size = 0.4,
                   .position = Vec3(0.5, 0.75, 0.5), .density = 0.6});
    return scene;
}

Scene makeBunnyScene(int resolution) {
    const Real h = 1.0 / resolution;
    Scene scene;
    scene.name = "Bunny";
    scene.resolution = Vec3i(4 * resolution, 2 * resolution, resolution);
    scene.cellSize = h;

    constexpr Real level = 0.75;
    constexpr Real pillarRadius = 0.05;
    constexpr Real pillarTop = 1.1;
    constexpr Real bubbleRadius = 0.1;
    constexpr Real rampStart = 2.9;
    constexpr Real rampTop = 1;

    const Vec3 low = Vec3::Constant(h);
    const Vec3 high = Vec3(4, 2, 1) - Vec3::Constant(h);
    scene.solid = [=](const Vec3& p) {
        Real solid = -boxSignedDistance(p, low, high);
        for (int n = 0; n < 7; ++n) {
            const Vec3 base(1.25 + 0.2 * n, -1, n % 2 == 0 ? 0.4 : 0.6);
            const Vec3 top(base.x(), pillarTop, base.z());
            solid = std::min(solid, cylinderSignedDistance(p, base, top, pillarRadius));
        }
        return solid;
    };
    scene.liquid = [=](const Vec3& p) {
        Real liquid = std::min(boxSignedDistance(p, Vec3::Constant(-1), Vec3(5, level, 2)),
                               boxSignedDistance(p, Vec3::Constant(-1), Vec3(0.9, 1.35, 2)));
        for (int n = 0; n < 8; ++n) {
            const bool back = n % 2 == 0;
            const Vec3 center(1 + 0.5 * (n / 2), back ? 0.35 : 0.25, back ? 0.18 : 0.82);
            liquid = std::max(liquid, -sphereSignedDistance(p, center, bubbleRadius));
        }
        return liquid;
    };

    const Vec3 foot(rampStart, 0, 0);
    const Vec3 center((rampStart + 8) / 3, rampTop / 3, 0.5);
    const Vec3 slope = Vec3(-rampTop, 4 - rampStart, 0).normalized();
    RigidBody ramp;
    ramp.shape = [=](const Vec3& q) {
        const Vec3 p = q + center;
        return std::max(boxSignedDistance(p, foot, Vec3(4, rampTop, 1)), slope.dot(p - foot));
    };
    ramp.scripted = true;
    ramp.centerOfMass = center;
    for (const Real z : {0.0, 1.0})
        for (const Vec3& corner : {Vec3(rampStart, 0, z), Vec3(4, 0, z), Vec3(4, rampTop, z)}) {
            ramp.contactPoints.push_back(corner - center);
            ramp.radius = std::max(ramp.radius, (corner - center).norm());
        }
    scene.bodies.push_back(ramp);

    addObj(scene, {.file = "bunny.obj", .size = 0.5, .position = Vec3(3.55, 1.15, 0.5),
                   .density = 1.5});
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
        case SceneType::Hourglass:
            return makeHourglassScene(resolution);
        case SceneType::ObliqueDam:
            return makeObliqueDamScene(resolution);
        case SceneType::ClosedTank:
            return makeClosedTankScene(resolution);
        case SceneType::Paddle:
            return makePaddleScene(resolution);
        case SceneType::BoxDrop:
            return makeBoxDropScene(resolution);
        case SceneType::Couch:
            return makeCouchScene(resolution);
        case SceneType::Bunny:
            return makeBunnyScene(resolution);
    }
    return makeDamBreakScene(resolution);
}

}
