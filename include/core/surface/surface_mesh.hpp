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
 * The surface of the liquid: the zero level of liquidPhi, cut off where it enters the solids so
 * that the mesh stays closed where the liquid touches a wall. liquidPhi lives at cell centres, so
 * it is meshed on the lattice whose nodes are the cell centres; solidPhi is taken at the cell
 * centres as the average of the eight corners, as in FluidState::isSolidCell.
 */
TriangleMesh liquidSurfaceMesh(const FluidState& state);

/*
 * The surface of the solids, moved `inset` into them so that it does not coincide with the liquid
 * surface where the liquid touches a wall (two coinciding surfaces flicker when rendered). Its
 * normals point out of the solids, into the fluid domain.
 */
TriangleMesh solidSurfaceMesh(const FluidState& state, Real inset);

}
