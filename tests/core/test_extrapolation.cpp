#include <gtest/gtest.h>

#include <vector>

#include "core/grid/extrapolation.hpp"
#include "core/grid/mac_grid.hpp"

namespace sfs {
namespace {

struct LiquidSlab {
    MacGrid grid{Vec3i::Constant(6), 1.0};
    std::vector<bool> isLiquid = std::vector<bool>(grid.cellCount(), false);
    std::vector<bool> isSolid = std::vector<bool>(grid.cellCount(), false);

    LiquidSlab() {
        for (int k = 0; k < 6; ++k)
            for (int j = 0; j < 6; ++j)
                for (int i = 0; i < 3; ++i) isLiquid[grid.cellIndex(i, j, k)] = true;
    }
};

TEST(Extrapolation, ExtendsOneLayerPerPass) {
    const LiquidSlab s;

    VecX u = VecX::Constant(s.grid.faceCount(), 2.0);
    extrapolateVelocity(s.grid, s.isLiquid, s.isSolid, u, 1);

    EXPECT_EQ(u[s.grid.faceIndex(0, 3, 2, 2)], 2.0);
    EXPECT_EQ(u[s.grid.faceIndex(0, 4, 2, 2)], 2.0);
    EXPECT_EQ(u[s.grid.faceIndex(0, 5, 2, 2)], 0.0);
    EXPECT_EQ(u[s.grid.faceIndex(1, 3, 2, 2)], 2.0);
    EXPECT_EQ(u[s.grid.faceIndex(1, 4, 2, 2)], 0.0);

    VecX v = VecX::Constant(s.grid.faceCount(), 2.0);
    extrapolateVelocity(s.grid, s.isLiquid, s.isSolid, v, 2);

    EXPECT_EQ(v[s.grid.faceIndex(0, 5, 2, 2)], 2.0);
    EXPECT_EQ(v[s.grid.faceIndex(1, 4, 2, 2)], 2.0);
}

TEST(Extrapolation, KeepsKnownAndFixedFaces) {
    LiquidSlab s;
    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 6; ++j) s.isSolid[s.grid.cellIndex(5, j, k)] = true;

    const VecX original = VecX::LinSpaced(s.grid.faceCount(), 1.0, 2.0);
    VecX u = original;
    extrapolateVelocity(s.grid, s.isLiquid, s.isSolid, u, 3);

    for (int k = 0; k < 6; ++k)
        for (int j = 0; j < 6; ++j) {
            for (int i : {0, 1, 2, 3, 5, 6}) {
                const Index face = s.grid.faceIndex(0, i, j, k);
                EXPECT_EQ(u[face], original[face]);
            }
            const Index airFace = s.grid.faceIndex(0, 4, j, k);
            EXPECT_NE(u[airFace], original[airFace]);
        }
}

}
}
