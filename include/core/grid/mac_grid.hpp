#pragma once

#include <array>

#include "core/common/types.hpp"

namespace sfs {

/********************************* ======== Conventions ======== *********************************
 * Here follows the conventions used in this MAC grid implementation                             *
 *                                                                                               *
 *  - Cell (i, j, k) covers [i, i+1] x [j, j+1] x [k, k+1] in units of the cell size, offset     *
 *    by origin.                                                                                 *
 *                                                                                               *
 *  - Face (axis, i, j, k) is the face on the low side of cell (i, j, k) along axis. Example:    *
 *    - (0, i, j, k) is the left face of the cell                                                *
 *    - (0, i+1, j, k) is the right face of the cell                                             *
 *    Along an axis there is one more face than there are cells, so the x-faces have resolution  *
 *    (nx+1, ny, nz), and similarly for the other axis.                                          *
 *                                                                                               *
 *  - All face values live in one stacked vector: first every x-face, then every y-face, finally *
 *    every z-face. faceOffset(axis) is where each block starts. This lets a single VecX u hold  *
 *    the whole velocity field, useful for multiplications with sparse matrices.                 *
 *                                                                                               *
 *  - Linear order is i + nx * (j + ny * k).                                                     *
 *                                                                                               *
 ************************************************************************************************/

class MacGrid {
public:
    MacGrid() = default;
    MacGrid(const Vec3i& resolution, Real cellSize, const Vec3& origin = Vec3::Zero()) :
        m_resolution(resolution), m_cellSize(cellSize), m_origin(origin) {
        m_faceOffsets[0] = 0;
        for (int axis = 0; axis < 3; ++axis)
            m_faceOffsets[axis + 1] = m_faceOffsets[axis] + count(faceResolution(axis));
    }

    [[nodiscard]] const Vec3i& resolution() const { return m_resolution; }
    [[nodiscard]] Real cellSize() const { return m_cellSize; }
    [[nodiscard]] const Vec3& origin() const { return m_origin; }

    /// Returns the resolution of faces along an axis (e.g. for x-faces: (nx+1, ny, nz)).
    [[nodiscard]] Vec3i faceResolution(int axis) const {
        Vec3i res = m_resolution;
        ++res[axis];
        return res;
    }

    [[nodiscard]] Index cellCount() const { return count(m_resolution); }
    [[nodiscard]] Index faceCount() const { return m_faceOffsets[3]; }
    [[nodiscard]] Index faceCount(int axis) const { return count(faceResolution(axis)); }
    [[nodiscard]] Index faceOffset(int axis) const { return m_faceOffsets[axis]; }

    [[nodiscard]] Index cellIndex(int i, int j, int k) const {
        return linear(m_resolution, i, j, k);
    }

    /// (i, j, k) are coordinates of the axis-face. The index follows the specified linear order.
    [[nodiscard]] Index faceIndex(int axis, int i, int j, int k) const {
        return m_faceOffsets[axis] + linear(faceResolution(axis), i, j, k);
    }

private:
    static Index count(const Vec3i& r) {
        return Index{r[0]} * r[1] * r[2];
    }

    static Index linear(const Vec3i& r, int i, int j, int k) {
        return i + Index{r[0]} * (j + Index{r[1]} * k);
    }

    Vec3i m_resolution = Vec3i::Zero();
    Real m_cellSize = 0;
    Vec3 m_origin = Vec3::Zero();
    std::array<Index, 4> m_faceOffsets{};
};

}