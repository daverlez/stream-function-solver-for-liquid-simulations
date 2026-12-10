#pragma once

#include <vector>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"

namespace sfs {

struct FluidState;

struct TriangleMesh {
    std::vector<Vec3> vertices;
    std::vector<Vec3i> triangles;
};

/*
 * Marching cubes [Lorensen and Cline 1987]: triangulates the zero level of a field given at the
 * nodes of `lattice`. Every lattice edge whose two nodes have different signs gets one vertex, at
 * the linearly interpolated zero crossing, shared by all triangles around that edge, so a closed
 * zero level gives a closed mesh. Triangles are counter-clockwise seen from the positive side:
 * their normals point out of the negative region.
 *
 * Cube corners are numbered x + 2y + 4z and cube edges 4 * axis + b, where the two bits of b are
 * the edge's offsets along the other two axes (lower axis first). For each of the 256 sign
 * patterns of the corners, the lookup table (from MarchingCubeCpp, public domain, also used by
 * Polyscope) stores the triangle count in its lowest 4 bits, followed by three 4-bit edge numbers
 * per triangle.
 */
TriangleMesh marchingCubes(const MacGrid& lattice, const VecX& nodeValues);

/*
 * The surface of the liquid: the zero level of a cell-centred level set, cut off where it enters
 * the solids so that the mesh stays closed where the liquid touches a wall. The level set is
 * meshed on the lattice whose nodes are the cell centres, with solidPhi interpolated there
 * (trilinearly from the nodes: the average of the eight corners, as in FluidState::isSolidCell).
 *
 * By default, or when the state has no particles, the level set is liquidPhi.
 *
 * With `smooth` and FLIP particles, it is rebuilt from the particles on a grid twice as fine, as
 * in [Zhu and Bridson 2005]: phi(x) = |x - xbar(x)| - r, where xbar(x) is the average of the
 * particles within R = 2h of x, weighted by (1 - |x - x_i|^2 / R^2)^3, and r = R / 4 keeps the
 * surface of a flat pool where its particles end. A lone particle becomes a sphere of radius h/2,
 * as in ParticleSurface. liquidPhi samples spheres of radius h/2 only at the cell centres, which
 * gives cell-sized lumps that flicker as the particles move and breaks a stream thinner than a
 * cell into pieces. Air pockets narrower than about R are filled in.
 *
 * Next to a wall, xbar only sees particles on the liquid side, which pulls the surface away
 * from the wall and makes it noisy there: the line where the liquid meets the glass came out
 * ragged. As for walls in SPH, every particle closer than R to a solid is also mirrored across
 * it, along the gradient of solidPhi, so that the surface meets the walls at a right angle and
 * phi reaches into the solids, as liquidPhi does. An image that lands less than half as deep in
 * the solid as its particle is far from it is dropped: the wall is too thin or bends too much
 * there, and the image could show through on the other side. At an edge between two walls a
 * particle is mirrored across the nearer one only, so the surface still dips a little there.
 *
 * The particles still sit irregularly at the scale of their spacing, which shows as small bumps
 * on calm liquid and wrinkles along the walls. phi is then smoothed near its zero level within a
 * band, after the idea of [Bhattacharya et al. 2015]: it is turned into a distance there
 * (redistanceNearZero), then each cell is moved halfway to the average of its six neighbours, 32
 * times, but never more than h/4 from where it started. The bumps flatten, while a stream
 * thicker than the band keeps its shape (a band of h/2 already cut a falling jet into dozens of
 * pieces), and the volume changes by less than 0.2% on the hourglass.
 */
TriangleMesh liquidSurfaceMesh(const FluidState& state, bool smooth = false);

/*
 * The surface of the solids, moved `inset` into them so that it does not coincide with the liquid
 * surface where the liquid touches a wall (two coinciding surfaces flicker when rendered). Its
 * normals point out of the solids, into the fluid domain.
 */
TriangleMesh solidSurfaceMesh(const FluidState& state, Real inset);

}
