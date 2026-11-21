#include "core/grid/sampling.hpp"

#include "core/fluid_state.hpp"

namespace sfs {

VecX sampleAtCells(const MacGrid& grid, const ScalarField& field) {
    VecX values(grid.cellCount());
    const Vec3i& res = grid.resolution();

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i)
                values[grid.cellIndex(i, j, k)] = field(grid.cellCenter(i, j, k));

    return values;
}

VecX sampleAtNodes(const MacGrid& grid, const ScalarField& field) {
    VecX values(grid.nodeCount());
    const Vec3i& res = grid.nodeResolution();

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i)
                values[grid.nodeIndex(i, j, k)] = field(grid.nodePosition(i, j, k));

    return values;
}

VecX sampleAtFaces(const MacGrid& grid, const VectorField& field) {
    VecX values(grid.faceCount());

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i res = grid.faceResolution(axis);
        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i)
                    values[grid.faceIndex(axis, i, j, k)] =
                        field(grid.facePosition(axis, i, j, k))[axis];
    }
    return values;
}

VecX sampleAtEdges(const MacGrid& grid, const VectorField& field) {
    VecX values(grid.edgeCount());

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i res = grid.edgeResolution(axis);
        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i)
                    values[grid.edgeIndex(axis, i, j, k)] =
                        field(grid.edgePosition(axis, i, j, k))[axis];
    }
    return values;
}

namespace {
// Fraction of the segment [a, b] where phi < 0, assuming phi varies linearly along it.
Real fractionInside(Real a, Real b) {
    if (a < 0 && b < 0) return 1;
    if (a < 0) return a / (a - b);
    if (b < 0) return b / (b - a);
    return 0;
}

Real fractionInside(std::array<Real, 4> corners) {
    const int inside = static_cast<int>(
        std::count_if(corners.begin(), corners.end(), [](Real p) { return p < 0; }));

    if (inside == 4) return 1;
    if (inside == 0) return 0;

    if (inside == 1) {
        while (corners[0] >= 0) std::rotate(corners.begin(), corners.begin() + 1, corners.end());
        return Real{0.5} * fractionInside(corners[0], corners[3]) *
               fractionInside(corners[0], corners[1]);
    }

    if (inside == 3) {
        while (corners[0] < 0) std::rotate(corners.begin(), corners.begin() + 1, corners.end());
        const Real a{1 - fractionInside(corners[0], corners[3])};
        const Real b{1 - fractionInside(corners[0], corners[1])};
        return 1 - Real{0.5} * a * b;
    }

    // inside == 2
    while (corners[0] >= 0 || !(corners[1] < 0 || corners[2] < 0))
        std::rotate(corners.begin(), corners.begin() + 1, corners.end());

    if (corners[1] < 0)  // adjacent: the covered region is a trapezoid
        return Real{0.5} *
               (fractionInside(corners[0], corners[3]) + fractionInside(corners[1], corners[2]));

    auto& c = corners;
    // Diagonally opposite: the sign at the centre decides whether the middle is solid.
    const Real middle = Real{0.25} * (c[0] + c[1] + c[2] + c[3]);
    if (middle < 0) {
        // Solid band through the middle, two open triangles at corners l1 and l3.
        const Real openArea =
            Real{0.5} * (1 - fractionInside(c[0], c[3])) * (1 - fractionInside(c[2], c[3])) +
            Real{0.5} * (1 - fractionInside(c[0], c[1])) * (1 - fractionInside(c[2], c[1]));
        return 1 - openArea;
    }
    // Open middle, two solid triangles at corners l0 and l2.
    return Real{0.5} * fractionInside(c[0], c[1]) * fractionInside(c[0], c[3]) +
           Real{0.5} * fractionInside(c[2], c[1]) * fractionInside(c[2], c[3]);
}
}
VecX computeOpenFaceFractions(const MacGrid& grid, const VecX& solidPhi) {
    VecX fractions(grid.faceCount());
    const auto& res{grid.resolution()};

    for (int axis{}; axis < 3; axis++) {
        const int a1 = (axis + 1) % 3, a2 = (axis + 2) % 3;
        const Vec3i e1 = Vec3i::Unit(a1);
        const Vec3i e2 = Vec3i::Unit(a2);

        const auto faceRes{grid.faceResolution(axis)};

        for (int k{}; k < faceRes(2); k++) {
            for (int j{}; j < faceRes(1); j++) {
                for (int i{}; i < faceRes(0); i++) {
                    const Vec3i n(i, j, k);
                    const Index f{grid.faceIndex(axis, n)};

                    if (n[axis] == 0 || n[axis] == res[axis]) {
                        fractions[f] = 0;
                        continue;
                    }

                    const std::array<Real, 4> corners{
                        solidPhi[grid.nodeIndex(n)], solidPhi[grid.nodeIndex(n + e1)],
                        solidPhi[grid.nodeIndex(n + e1 + e2)], solidPhi[grid.nodeIndex(n + e2)]};

                    fractions[f] = std::clamp(1 - fractionInside(corners), Real{0}, Real{1});
                }
            }
        }
    }
    return fractions;
}

}
