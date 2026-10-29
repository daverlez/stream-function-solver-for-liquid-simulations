#include <gtest/gtest.h>

#include <vector>

#include "core/grid/mac_grid.hpp"

namespace sfs {
namespace {

MacGrid makeGrid() { return MacGrid(Vec3i(3, 4, 5), 0.5, Vec3(1, 2, 3)); }

TEST(MacGrid, Counts) {
    const MacGrid grid = makeGrid();

    EXPECT_EQ(grid.cellCount(), 3 * 4 * 5);

    EXPECT_EQ(grid.faceCount(0), 4 * 4 * 5);
    EXPECT_EQ(grid.faceCount(1), 3 * 5 * 5);
    EXPECT_EQ(grid.faceCount(2), 3 * 4 * 6);
    EXPECT_EQ(grid.faceCount(), grid.faceCount(0) + grid.faceCount(1) + grid.faceCount(2));

    EXPECT_EQ(grid.nodeCount(), 4 * 5 * 6);

    EXPECT_EQ(grid.edgeCount(0), 3 * 5 * 6);
    EXPECT_EQ(grid.edgeCount(1), 4 * 4 * 6);
    EXPECT_EQ(grid.edgeCount(2), 4 * 5 * 5);
    EXPECT_EQ(grid.edgeCount(), grid.edgeCount(0) + grid.edgeCount(1) + grid.edgeCount(2));

    EXPECT_EQ(grid.faceOffset(0), 0);
    EXPECT_EQ(grid.faceOffset(1), grid.faceCount(0));
    EXPECT_EQ(grid.faceOffset(2), grid.faceOffset(1) + grid.faceCount(1));

    EXPECT_EQ(grid.edgeOffset(0), 0);
    EXPECT_EQ(grid.edgeOffset(1), grid.edgeCount(0));
    EXPECT_EQ(grid.edgeOffset(2), grid.edgeOffset(1) + grid.edgeCount(1));

    // Euler characteristic: nodes - edges + faces - cells = 1
    EXPECT_EQ(grid.nodeCount() - grid.edgeCount() + grid.faceCount() - grid.cellCount(), 1);
}

TEST(MacGrid, BijectionCellIndices) {
    const MacGrid grid = makeGrid();
    std::vector<int> hits(grid.cellCount(), 0);
    const Vec3i& res = grid.resolution();

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i)
                ++hits[grid.cellIndex(i, j, k)];

    for (int h : hits) EXPECT_EQ(h, 1);
}

TEST(MacGrid, BijectionFaceIndices) {
    const MacGrid grid = makeGrid();
    std::vector<int> hits(grid.faceCount(), 0);

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i res = grid.faceResolution(axis);
        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i)
                    ++hits[grid.faceIndex(axis, i, j, k)];
    }

    for (int h : hits) EXPECT_EQ(h, 1);
}

TEST(MacGrid, BijectionNodeIndices) {
    const MacGrid grid = makeGrid();
    std::vector<int> hits(grid.nodeCount(), 0);
    const Vec3i& res = grid.nodeResolution();

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i)
                ++hits[grid.nodeIndex(i, j, k)];

    for (int h : hits) EXPECT_EQ(h, 1);
}

TEST(MagGrid, BijectionEdgeIndices) {
    const MacGrid grid = makeGrid();
    std::vector<int> hits(grid.edgeCount(), 0);

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i res = grid.edgeResolution(axis);
        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i)
                    ++hits[grid.edgeIndex(axis, i, j, k)];
    }

    for (int h : hits) EXPECT_EQ(h, 1);
}

TEST(MacGrid, Positions) {
    const MacGrid grid = makeGrid();

    EXPECT_TRUE(grid.nodePosition(0, 0, 0).isApprox(Vec3(1, 2, 3)));
    EXPECT_TRUE(grid.nodePosition(3, 4, 5).isApprox(Vec3(2.5, 4, 5.5)));
    EXPECT_TRUE(grid.cellCenter(0, 0, 0).isApprox(Vec3(1.25, 2.25, 3.25)));
    EXPECT_TRUE(grid.facePosition(0, 1, 0, 0).isApprox(Vec3(1.5, 2.25, 3.25)));
    EXPECT_TRUE(grid.facePosition(1, 0, 1, 0).isApprox(Vec3(1.25, 2.5, 3.25)));
    EXPECT_TRUE(grid.facePosition(2, 0, 0, 1).isApprox(Vec3(1.25, 2.25, 3.5)));
    EXPECT_TRUE(grid.edgePosition(0, 0, 0, 0).isApprox(Vec3(1.25, 2, 3)));
    EXPECT_TRUE(grid.edgePosition(1, 0, 0, 0).isApprox(Vec3(1, 2.25, 3)));
    EXPECT_TRUE(grid.edgePosition(2, 0, 0, 0).isApprox(Vec3(1, 2, 3.25)));
}

}
}