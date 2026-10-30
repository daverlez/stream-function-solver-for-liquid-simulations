#pragma once

#include <functional>
#include <string>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"

namespace sfs {

using SignedDistance = std::function<Real(const Vec3&)>;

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

    [[nodiscard]] MacGrid makeGrid() const { return MacGrid(resolution, cellSize); }
};

/*
 * Signed distance from p to the AABB [lo, hi]: negative inside, zero on its surface, positive outside.
 */
[[nodiscard]] Real boxSignedDistance(const Vec3& p, const Vec3& lo, const Vec3& hi);

/*
 * Makes a scene enclosed in a unit cube (convention in this codebase: y-up), with a slab of liquid
 * resting on the floor against the low-x wall, spanning the full depth in z.
 */
[[nodiscard]] Scene makeDamBreakScene(int resolution = 32);

}