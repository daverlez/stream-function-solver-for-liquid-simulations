#include "core/grid/sampling.hpp"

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
                    values[grid.faceIndex(axis, i, j, k)] = field(grid.facePosition(axis, i, j, k))[axis];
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

}