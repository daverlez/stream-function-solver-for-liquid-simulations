#include "core/surface/level_set.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <utility>

namespace sfs {
namespace {

Real solveEikonal(std::array<Real, 3> a, Real h) {
    std::sort(a.begin(), a.end());

    Real d = a[0] + h;
    if (d <= a[1]) return d;

    d = 0.5 * (a[0] + a[1] + std::sqrt(2 * h * h - (a[0] - a[1]) * (a[0] - a[1])));
    if (d <= a[2]) return d;

    const Real sum = a[0] + a[1] + a[2];
    const Real squares = a[0] * a[0] + a[1] * a[1] + a[2] * a[2] - h * h;
    return (sum + std::sqrt(std::max(Real{0}, sum * sum - 3 * squares))) / 3;
}

bool freezeInterface(const MacGrid& grid, const VecX& phi, Real far, VecX& distance,
                     std::vector<bool>& frozen) {
    const Vec3i& res = grid.resolution();
    const Real h = grid.cellSize();
    bool hasInterface = false;

    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                const Vec3i c(i, j, k);
                const Index cell = grid.cellIndex(c);
                const Real phiC = phi[cell];

                Real inverseSquares = 0;
                bool onInterface = false;
                bool touchesZero = false;
                for (int a = 0; a < 3; ++a) {
                    Real nearest = far;
                    for (int step : {-1, 1}) {
                        const Vec3i n = c + step * Vec3i::Unit(a);
                        if (n[a] < 0 || n[a] >= res[a]) continue;
                        const Real phiN = phi[grid.cellIndex(n)];
                        if ((phiC < 0) == (phiN < 0)) continue;
                        nearest = std::min(nearest, phiC / (phiC - phiN) * h);
                    }
                    if (nearest >= far) continue;
                    onInterface = true;
                    if (nearest <= 0)
                        touchesZero = true;
                    else
                        inverseSquares += 1 / (nearest * nearest);
                }

                if (!onInterface) continue;
                distance[cell] = touchesZero ? Real{0} : 1 / std::sqrt(inverseSquares);
                frozen[cell] = true;
                hasInterface = true;
            }
    return hasInterface;
}

void updateDistance(const MacGrid& grid, const Vec3i& c, VecX& distance) {
    const Vec3i& res = grid.resolution();
    std::array<Real, 3> nearest;
    for (int a = 0; a < 3; ++a) {
        nearest[a] = std::numeric_limits<Real>::max();
        for (int step : {-1, 1}) {
            const Vec3i n = c + step * Vec3i::Unit(a);
            if (n[a] < 0 || n[a] >= res[a]) continue;
            nearest[a] = std::min(nearest[a], distance[grid.cellIndex(n)]);
        }
    }
    const Index cell = grid.cellIndex(c);
    distance[cell] = std::min(distance[cell], solveEikonal(nearest, grid.cellSize()));
}

}

void extrapolateIntoSolids(const MacGrid& grid, const std::vector<bool>& isSolid, VecX& phi,
                           int passes) {
    const Vec3i& res = grid.resolution();
    std::vector<bool> known(isSolid.size());
    for (std::size_t cell = 0; cell < known.size(); ++cell) known[cell] = !isSolid[cell];

    for (int pass = 0; pass < passes; ++pass) {
        const VecX previous = phi;
        std::vector<bool> next = known;

        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i) {
                    const Vec3i c(i, j, k);
                    const Index cell = grid.cellIndex(c);
                    if (known[cell]) continue;

                    Real sum = 0;
                    int count = 0;
                    for (int a = 0; a < 3; ++a)
                        for (int step : {-1, 1}) {
                            const Vec3i n = c + step * Vec3i::Unit(a);
                            if (n[a] < 0 || n[a] >= res[a]) continue;
                            const Index neighbour = grid.cellIndex(n);
                            if (!known[neighbour]) continue;
                            sum += previous[neighbour];
                            ++count;
                        }

                    if (count > 0) {
                        phi[cell] = sum / count;
                        next[cell] = true;
                    }
                }

        known = std::move(next);
    }
}

void redistance(const MacGrid& grid, VecX& phi) {
    const Vec3i& res = grid.resolution();
    const Real h = grid.cellSize();
    const Real far = 2 * h * res.sum();

    VecX distance = VecX::Constant(phi.size(), far);
    std::vector<bool> frozen(phi.size(), false);
    if (!freezeInterface(grid, phi, far, distance, frozen)) return;

    for (int round = 0; round < 2; ++round)
        for (int sweep = 0; sweep < 8; ++sweep) {
            const bool flipI = sweep & 1;
            const bool flipJ = sweep & 2;
            const bool flipK = sweep & 4;
            for (int kk = 0; kk < res[2]; ++kk)
                for (int jj = 0; jj < res[1]; ++jj)
                    for (int ii = 0; ii < res[0]; ++ii) {
                        const Vec3i c(flipI ? res[0] - 1 - ii : ii, flipJ ? res[1] - 1 - jj : jj,
                                      flipK ? res[2] - 1 - kk : kk);
                        const Index cell = grid.cellIndex(c);
                        if (!frozen[cell]) updateDistance(grid, c, distance);
                    }
        }

    for (Index cell = 0; cell < phi.size(); ++cell)
        phi[cell] = phi[cell] < 0 ? -distance[cell] : distance[cell];
}

void redistanceNearZero(const MacGrid& grid, VecX& phi, int layers) {
    const Vec3i& res = grid.resolution();
    const Real far = (layers + 1) * grid.cellSize();

    VecX distance = VecX::Constant(phi.size(), far);
    std::vector<bool> frozen(phi.size(), false);
    if (!freezeInterface(grid, phi, far, distance, frozen)) return;

    std::vector<Vec3i> band;
    std::vector<bool> inBand = frozen;
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i)
                if (frozen[grid.cellIndex(i, j, k)]) band.emplace_back(i, j, k);

    std::size_t layerStart = 0;
    for (int layer = 0; layer < layers; ++layer) {
        const std::size_t layerEnd = band.size();
        for (std::size_t b = layerStart; b < layerEnd; ++b)
            for (int a = 0; a < 3; ++a)
                for (int step : {-1, 1}) {
                    const Vec3i n = band[b] + step * Vec3i::Unit(a);
                    if (n[a] < 0 || n[a] >= res[a]) continue;
                    const Index neighbour = grid.cellIndex(n);
                    if (inBand[neighbour]) continue;
                    inBand[neighbour] = true;
                    band.push_back(n);
                }
        layerStart = layerEnd;
    }

    for (int round = 0; round < 2; ++round)
        for (const Vec3i& c : band)
            if (!frozen[grid.cellIndex(c)]) updateDistance(grid, c, distance);

    for (Index cell = 0; cell < phi.size(); ++cell)
        phi[cell] = phi[cell] < 0 ? -distance[cell] : distance[cell];
}

}
