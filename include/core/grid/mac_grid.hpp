#pragma once

#include <array>

#include "core/common/types.hpp"

namespace sfs {

/********************************* ======== Conventions ======== *********************************
 * Here follows the conventions used in this MAC grid implementation                             *
 *                                                                                               *
 *  - Cell (i, j, k) covers [i, i+1] x [j, j+1] x [k, k+1] in units of the cell size, offset     *
 *    by origin.                                                                                 *
 *    Reported world position: its center.                                                       *
 *                                                                                               *
 *  - Face (axis, i, j, k) is the face on the low side of cell (i, j, k) along axis. Example:    *
 *    - (0, i, j, k) is the left face of the cell                                                *
 *    - (0, i+1, j, k) is the right face of the cell                                             *
 *    Along an axis there is one more face than there are cells, so the x-faces have resolution  *
 *    (nx+1, ny, nz), and similarly for the other axes.                                          *
 *    Reported world position: the center of the face.                                           *
 *                                                                                               *
 *  - Node (i, j, k) is the low corner of cell (i, j, k). There are (nx+1, ny+1, nz+1) of them.  *
 *    Reported world position: origin + cellSize * (i, j, k).                                    *
 *                                                                                               *
 *  - Edge (axis, i, j, k) goes from node (i, j, k) to the next along the axis. Example          *
 *    - (0, i, j, k) goes from node (i, j, k) to node (i+1, j, k)                                *
 *    - (1, i, j, k) goes from node (i, j, k) to node (i, j+1, k)                                *
 *    Along an axis there's one edge fewer than there are nodes, therefore x-edges have          *
 *    resolution (nx, ny+1, nz+1), and similarly for the other axes.                             *
 *    Reported world position: its midpoint, up along the axis.                                  *
 *                                                                                               *
 *  - All face values live in one stacked vector: first every x-face, then every y-face, finally *
 *    every z-face. faceOffset(axis) is where each block starts. This lets a single VecX u hold  *
 *    the whole velocity field, useful for multiplications with sparse matrices.                 *
 *                                                                                               *
 *  - Edges are stacked the same way: all x-edges, then all y-edges, then all z-edges, so a      *
 *    single VecX psi has edgeCount() entries.                                                   *
 *                                                                                               *
 *  - Cells and nodes come in a single kind, with no axis. The linear index runs over the whole  *
 *    range, hence they have no offset.                                                          *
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

        m_edgeOffsets[0] = 0;
        for (int axis = 0; axis < 3; ++axis)
            m_edgeOffsets[axis + 1] = m_edgeOffsets[axis] + count(edgeResolution(axis));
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

    /// Returns the resolution of nodes (nx+1, ny+1, nz+1).
    [[nodiscard]] Vec3i nodeResolution() const { return m_resolution + Vec3i(1, 1, 1); }

    /// Returns the resolution of edges along an axis (e.g. for x-edges: (nx, ny+1, nz+1)).
    [[nodiscard]] Vec3i edgeResolution(int axis) const {
        Vec3i res = nodeResolution();
        --res[axis];
        return res;
    }

    [[nodiscard]] Index cellCount() const { return count(m_resolution); }
    [[nodiscard]] Index faceCount() const { return m_faceOffsets[3]; }
    [[nodiscard]] Index faceCount(int axis) const { return count(faceResolution(axis)); }
    [[nodiscard]] Index nodeCount() const { return count(nodeResolution()); }
    [[nodiscard]] Index edgeCount() const { return m_edgeOffsets[3]; }
    [[nodiscard]] Index edgeCount(int axis) const {return count(edgeResolution(axis)); }

    [[nodiscard]] Index faceOffset(int axis) const { return m_faceOffsets[axis]; }
    [[nodiscard]] Index edgeOffset(int axis) const { return m_edgeOffsets[axis]; }

    [[nodiscard]] Index cellIndex(int i, int j, int k) const {
        return linear(m_resolution, i, j, k);
    }
    [[nodiscard]] Index cellIndex(const Vec3i& ijk) const {
        return cellIndex(ijk[0], ijk[1], ijk[2]);
    }

    [[nodiscard]] Index faceIndex(int axis, int i, int j, int k) const {
        return m_faceOffsets[axis] + linear(faceResolution(axis), i, j, k);
    }
    [[nodiscard]] Index faceIndex(int axis, const Vec3i& ijk) const {
        return faceIndex(axis, ijk[0], ijk[1], ijk[2]);
    }

    [[nodiscard]] Index nodeIndex(int i, int j, int k) const {
        return linear(nodeResolution(), i, j, k);
    }
    [[nodiscard]] Index nodeIndex(const Vec3i& ijk) const {
        return nodeIndex(ijk[0], ijk[1], ijk[2]);
    }

    [[nodiscard]] Index edgeIndex(int axis, int i, int j, int k) const {
        return m_edgeOffsets[axis] + linear(edgeResolution(axis), i, j, k);
    }
    [[nodiscard]] Index edgeIndex(int axis, const Vec3i& ijk) const {
        return edgeIndex(axis, ijk[0], ijk[1], ijk[2]);
    }

    [[nodiscard]] Vec3 cellCenter(int i, int j, int k) const {
        return nodePosition(i, j, k) + Vec3::Constant(0.5 * m_cellSize);
    }

    [[nodiscard]] Vec3 facePosition(int axis, int i, int j, int k) const {
        Vec3 p = cellCenter(i, j, k);
        p[axis] -= 0.5 * m_cellSize;
        return p;
    }

    [[nodiscard]] Vec3 nodePosition(int i, int j, int k) const {
        return m_origin + m_cellSize * Vec3(i, j, k);
    }

    [[nodiscard]] Vec3 edgePosition(int axis, int i, int j, int k) const {
        Vec3 p = nodePosition(i, j, k);
        p[axis] += 0.5 * m_cellSize;
        return p;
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
    std::array<Index, 4> m_edgeOffsets{};
};

}