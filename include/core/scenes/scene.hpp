#pragma once

#include <functional>
#include <string>

#include <core/common/types.hpp>
#include "core/grid/mac_grid.hpp"
#include <core/rigid_body.hpp>
#include <filesystem>

namespace sfs {

/*
 * The initial conditions of the simulation, independent of the methods used to run it.
 *
 *  - resolution, cellsize  grid parameters, with origin (0, 0, 0). the domain spans over
 *                          [0, resolution * cellSize] along each axis.
 *  - liquid                SDF to the initial liquid, negative inside of it
 *  - solid                 SDF to the solids, negative inside them.
 *
 * Boundary convention: the container is part of the solid SDF. Walls are one cell thick on the
 * inside of the domain (for an example, check makeDamBreakScene).
 */
struct Scene {
    std::string name;
    Vec3i resolution = Vec3i::Constant(32);
    Real cellSize = 1.0 / 32;
    SignedDistance liquid;
    SignedDistance solid;

    std::vector<RigidBody> bodies;

    [[nodiscard]] MacGrid makeGrid() const { return MacGrid(resolution, cellSize); }
};

enum class SceneType { DamBreak, DamBreakHoles, SphereDrop, AirBubble, Hourglass, ObliqueDam, Paddle,
                       BoxDrop, Couch };

enum class ObjKind{Body, Obstacle};

struct ObjSolid {
    std::filesystem::path file;
    ObjKind kind = ObjKind::Body;

    Real size = 0.2;
    Vec3 position = Vec3{0.5, 0.5, 0.5};
    Vec3 velocity = Vec3::Zero();
    Vec3 angularVelocity = Vec3::Zero();
    Eigen::Matrix<Real, 3, 3> rotation = Eigen::Matrix<Real, 3, 3>::Identity();
    Real density = 1;
    bool scripted = false;
};
void addObj(Scene& scene, const ObjSolid& solid);
/*
 * Signed distance from p to the AABB [lo, hi]: negative inside, zero on its surface, positive
 * outside.
 */
[[nodiscard]] Real boxSignedDistance(const Vec3& p, const Vec3& lo, const Vec3& hi);

/*
 * Signed distance from p to the sphere of the given center and radius.
 */
[[nodiscard]] Real sphereSignedDistance(const Vec3& p, const Vec3& center, Real radius);

/*
 * Makes a scene enclosed in a unit cube (convention in this codebase: y-up), with a slab of liquid
 * resting on the floor against the low-x wall, spanning the full depth in z.
 */
[[nodiscard]] Scene makeDamBreakScene(int resolution = 32);

/*
 * Just like makeDamBreakScene, but the fluid can only go through a circular hole.
 */
[[nodiscard]] Scene makeDamBreakHoles(int resolution = 32);

/*
 * Makes a scene enclosed in a unit cube (y-up), with a ball of liquid falling into a shallow pool.
 */
[[nodiscard]] Scene makeSphereDropScene(int resolution = 32);

/*
 * Makes a scene enclosed in a unit cube, with a spherical pocket of air trapper near the bottom
 * of a deep pool. A solver that ignores air (p = 0 in air) lets the pocket collapse; a velocity
 * field that is divergence free in the air too should preserve it.
 */
[[nodiscard]] Scene makeAirBubbleScene(int resolution = 32);

[[nodiscard]] Scene makeHourglassScene(int resolution = 32);

/*
 * Makes a scene enclosed in a unit cube (y-up): a dam-break column of liquid collapses towards a
 * solid block lying on the floor. The block is turned by angleDegrees about the vertical axis, so
 * its walls cut diagonally through the grid cells (partially open faces).
 */
[[nodiscard]] Scene makeObliqueDamScene(int resolution = 32, Real angleDegrees = 50);

[[nodiscard]] Scene makePaddleScene(int resolution = 32);

/*
 * Makes a scene enclosed in a unit cube (y-up): a free box, lighter than the liquid and slightly
 * tilted, falls from above onto a pool, splashes and ends up floating.
 */
[[nodiscard]] Scene makeBoxDropScene(int resolution = 32);


[[nodiscard]] Scene makeCouchScene(int resolution = 32);


/*
 * Makes the scene of the given type
 */
[[nodiscard]] Scene makeScene(SceneType type, int resolution = 32);

}
