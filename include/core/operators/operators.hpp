#pragma once

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"

namespace sfs {

/*
 * Storing the divergence operator as a sparse matrix D of size cellCount x faceCount.
 * Maps face velocities to one value per cell.
 *
 * The divergence of a cell is outflow minus inflow, divided by the cell size h. Hence, each
 * row of the matrix has 6 non-zeros, which are either 1/h or -1/h.
 *
 *          (div u)(i, j, k) = sum_axis ( u[high_face] - u[low_face]) / h
 *
 * The low face along axis is (axis, i, j, k). The high face is the same index plus 1 along axis.
 */
[[nodiscard]] SparseMatrix divergence(const MacGrid& grid);

/* same as above, just return the triplets instead of the fully build sparse matrix */
[[nodiscard]] std::vector<Eigen::Triplet<Real>> divergenceTriplets(const MacGrid& grid);

/*
 * Storing the curl operator as a sparse matrix C of size faceCount x edgeCount.
 * Maps edge values (the vector potential psi) to one value per face (the velocity component normal
 * to that face).
 *
 * For a face along axis a with low corner node n = (i, j, k), let b = (a + 1) % 3 and
 * c = (a + 2) % 3, so that (a, b, c) is a cyclic permutation of (x, y, z). The face is bounded by
 * four edges: two along b and two along c. The curl si the circulation of psi aorund the face,
 * walked counterclockwise when looking from +a (right-hand rule), divided by the cell size h.
 * Hence, each row of the matrix has 4 non-zeros, which are either 1/h or -1/h.
 *
 *          (curl psi)_a = ( psi_b[n] - psi_b[n + e_c] + psi_c[n + e_b] - psi_c[n] ) / h
 *
 * where e_b and e_c are the unit steps along b and c. For a = x this is d(psi_z)/dy - d(psi_y)/dz.
 *
 * Every edge of a cell is shared by two of its faces, which walk it in opposite directions, so
 * divergence(grid) * curl(grid) is exactly zero.
 */
[[nodiscard]] SparseMatrix curl(const MacGrid& grid);


/*
 * Storing the gradient of node values as a sparse matrix G of size edgeCount x nodeCount.
 * Maps one value per node to one value per edge (the component of the gradient along the edge).
 *
 * Edge (axis, i, j, k) goes from node n = (i, j, k) to node n + e_axis, where e_axis is the unit
 * steps along the axis, so its value is the difference between end and start nodes, divided by the
 * cell size h.
 * Hence, each row of the matrix has 2 non-zeros, 1/h and -1/h.
 *
 *          (grad phi)[edge (axis, n)] = (phi[n + e_axis] - phi[n]) / h
 *
 * Going around the four edges of any face, each node is entered once and left once, so
 * curl(grid) * nodeGradient(grid) is exactly zero.
 *
 * This is the gauge freedom of the stream function: psi and psi + G * phi produce the same velocity
 * for any node field phi.
 */
[[nodiscard]] SparseMatrix nodeGradient(const MacGrid& grid);


/*
 * Storing the gradient of cell values as a sparse matrix G of size faceCount x cellCount.
 * Maps one value per cell (e.g. the pressure) to one value per face (the component of the gradient
 * normal to that face).
 *
 * Face (axis, i, j, k) separates cell n = (i, j, k) (high side) from cell n - e_axis (low side),
 * where e_axis is the unit step along the axis, so on interior faces its value is the difference
 * between the two, divided by the cell size h.
 *
 *          (grad p)[face (axis, n)] = (p[n] - p[n - e_axis]) / h
 *
 * The matrix is defined as G = -D^T, the discrete counterpart of integration by parts. This makes
 * the pressure solve matrix D W D^T symmetric. Each column of the matrix has two non-zeros, 1/h
 * and -1/h.
 *
 * A face on the domain boundary has a cell on one side only, so its row has a single non-zero, as
 * if p were zero outside the domain. Solid walls are not handled here: they get zero weight in the
 * projection, so their rows drop out.
 */
[[nodiscard]] SparseMatrix cellGradient(const MacGrid& grid);

}