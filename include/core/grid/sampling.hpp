#pragma once

#include <functional>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"

namespace sfs {

using ScalarField = std::function<Real(const Vec3&)>;
using VectorField = std::function<Vec3(const Vec3&)>;

/*
 * Evaluates a scalar field at every cell center (cellCount values), in the grid's linear order.
 */
[[nodiscard]] VecX sampleAtCells(const MacGrid& grid, const ScalarField& field);

/*
 * Evaluates a scalar field at every node (nodeCount values), in the grid's linear order.
 */
[[nodiscard]] VecX sampleAtNodes(const MacGrid& grid, const ScalarField& field);

/*
 * Evaluates a vector field at every face (faceCount values), following the face stacking order.
 */
[[nodiscard]] VecX sampleAtFaces(const MacGrid& grid, const VectorField& field);

/*
 * Evaluates a vector field at every edge (edgeCount values), following the edge stacking order.
 */
[[nodiscard]] VecX sampleAtEdges(const MacGrid& grid, const VectorField& field);

/*
 * Evaluates a vector field at every faces, in order to fill the openFaceFractions vector in
 * FluidState
 */

[[nodiscard]] VecX computeOpenFaceFractions(const MacGrid& grid, const VecX& solidPhi);
}
