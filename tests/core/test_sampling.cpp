#include <gtest/gtest.h>

#include "core/grid/sampling.hpp"

namespace sfs {
namespace {

Real scalarField(const Vec3& p) { return p.x() + 10 * p.y() + 100 * p.z(); }
Vec3 vectorField(const Vec3& p) { return Vec3(2 * p.x(), -p.y(), 3 * p.z()); }

TEST(Sampling, AtCells) {
    const MacGrid grid(Vec3i(3, 4, 5), 0.5, Vec3(1, 2, 3));
    const VecX values = sampleAtCells(grid, scalarField);

    EXPECT_EQ(values.size(), grid.cellCount());
    EXPECT_DOUBLE_EQ(values[grid.cellIndex(2, 1, 4)], scalarField(grid.cellCenter(2, 1, 4)));
}

TEST(Sampling, AtNodes) {
    const MacGrid grid(Vec3i(3, 4, 5), 0.5, Vec3(1, 2, 3));
    const VecX values = sampleAtNodes(grid, scalarField);

    EXPECT_EQ(values.size(), grid.nodeCount());
    EXPECT_DOUBLE_EQ(values[grid.nodeIndex(2, 1, 4)], scalarField(grid.nodePosition(2, 1, 4)));
}

TEST(Sampling, AtFaces) {
    const MacGrid grid(Vec3i(3, 4, 5), 0.5, Vec3(1, 2, 3));
    const VecX values = sampleAtFaces(grid, vectorField);

    EXPECT_EQ(values.size(), grid.faceCount());

    Index faceIndex = grid.faceIndex(0, 2, 1, 4);
    Vec3 facePosition = grid.facePosition(0, 2, 1, 4);

    EXPECT_DOUBLE_EQ(values[faceIndex], vectorField(facePosition)[0]);
}

TEST(Sampling, AtEdges) {
    const MacGrid grid(Vec3i(3, 4, 5), 0.5, Vec3(1, 2, 3));
    const VecX values = sampleAtEdges(grid, vectorField);

    EXPECT_EQ(values.size(), grid.edgeCount());

    Index edgeIndex = grid.edgeIndex(0, 2, 1, 4);
    Vec3 edgePosition = grid.edgePosition(0, 2, 1, 4);

    EXPECT_DOUBLE_EQ(values[edgeIndex], vectorField(edgePosition)[0]);
}

}
}