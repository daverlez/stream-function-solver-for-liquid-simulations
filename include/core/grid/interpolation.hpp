#pragma once

#include <algorithm>
#include <cmath>

#include "core/common/types.hpp"
#include "core/grid/mac_grid.hpp"

namespace sfs {
inline Real trilinearInter(const Vec3& position, const VecX& values, const MacGrid& grid) {
    const Vec3i res{grid.resolution()};

    // world -> grid coordinates, where cell (i,j,k) has its center at (i,j,k)
    Vec3 g = (position - grid.origin()) / grid.cellSize() - Vec3::Constant(0.5);

    int i0[3], i1[3];
    Real f[3];
    for (int a = 0; a < 3; a++) {
        g(a) = std::clamp(g(a), Real{0}, static_cast<Real>(res(a) - 1));
        i0[a] = static_cast<int>(std::floor(g(a)));
        i1[a] = std::min(i0[a] + 1, res(a) - 1);
        f[a] = g(a) - i0[a];
    }

    auto v = [&](int i, int j, int k) { return values(grid.cellIndex(i, j, k)); };

    const Real c00 = (1 - f[0]) * v(i0[0], i0[1], i0[2]) + f[0] * v(i1[0], i0[1], i0[2]);
    const Real c10 = (1 - f[0]) * v(i0[0], i1[1], i0[2]) + f[0] * v(i1[0], i1[1], i0[2]);
    const Real c01 = (1 - f[0]) * v(i0[0], i0[1], i1[2]) + f[0] * v(i1[0], i0[1], i1[2]);
    const Real c11 = (1 - f[0]) * v(i0[0], i1[1], i1[2]) + f[0] * v(i1[0], i1[1], i1[2]);

    const Real c0 = (1 - f[1]) * c00 + f[1] * c10;
    const Real c1 = (1 - f[1]) * c01 + f[1] * c11;

    return (1 - f[2]) * c0 + f[2] * c1;
}
}