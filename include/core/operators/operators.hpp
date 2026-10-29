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

}