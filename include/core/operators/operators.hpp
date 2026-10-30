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

}