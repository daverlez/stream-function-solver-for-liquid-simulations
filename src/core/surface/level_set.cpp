#include "core/surface/level_set.hpp"

#include <utility>

namespace sfs {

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

}
