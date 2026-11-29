#include "core/grid/extrapolation.hpp"

#include <cstdint>
#include <utility>

namespace sfs {
namespace {

enum class FaceStatus : std::uint8_t { Unknown, Known, Fixed };

std::vector<FaceStatus> classifyFaces(const MacGrid& grid, const std::vector<bool>& isLiquid,
                                      const std::vector<bool>& isSolid) {
    const Vec3i& res = grid.resolution();
    std::vector<FaceStatus> status(grid.faceCount(), FaceStatus::Unknown);

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i faceRes = grid.faceResolution(axis);
        for (int k = 0; k < faceRes[2]; ++k)
            for (int j = 0; j < faceRes[1]; ++j)
                for (int i = 0; i < faceRes[0]; ++i) {
                    const Vec3i high(i, j, k);
                    const Vec3i low = high - Vec3i::Unit(axis);
                    const Index face = grid.faceIndex(axis, high);

                    if (low[axis] < 0 || high[axis] >= res[axis]) {
                        status[face] = FaceStatus::Fixed;
                        continue;
                    }

                    const Index lowCell = grid.cellIndex(low);
                    const Index highCell = grid.cellIndex(high);
                    if (isSolid[lowCell] && isSolid[highCell])
                        status[face] = FaceStatus::Unknown;
                    else if (isSolid[lowCell] || isSolid[highCell])
                        status[face] = FaceStatus::Fixed;
                    else if (isLiquid[lowCell] || isLiquid[highCell])
                        status[face] = FaceStatus::Known;
                }
    }

    return status;
}

// just like former extrapolateVelocity, but more flexible to handle different FaceStatus types
void extrapolateFromStatus(const MacGrid& grid, std::vector<FaceStatus> status, 
                            VecX& u, int layers) {
    
    for (int layer = 0; layer < layers; ++layer) {
        const VecX previous = u;
        std::vector<FaceStatus> next = status;

        for (int axis = 0; axis < 3; ++axis) {
            const Vec3i faceRes = grid.faceResolution(axis);
            for (int k = 0; k < faceRes[2]; ++k)
                for (int j = 0; j < faceRes[1]; ++j)
                    for (int i = 0; i < faceRes[0]; ++i) {
                        const Vec3i n(i, j, k);
                        const Index face = grid.faceIndex(axis, n);
                        if (status[face] != FaceStatus::Unknown) continue;

                        Real sum = 0;
                        int count = 0;
                        for (int a = 0; a < 3; ++a)
                            for (int step : {-1, 1}) {
                                const Vec3i m = n + step * Vec3i::Unit(a);
                                if (m[a] < 0 || m[a] >= faceRes[a]) continue;
                                const Index neighbour = grid.faceIndex(axis, m);
                                if (status[neighbour] != FaceStatus::Known) continue;
                                sum += previous[neighbour];
                                ++count;
                            }

                        if (count > 0) {
                            u[face] = sum / count;
                            next[face] = FaceStatus::Known;
                        }
                    }
        }

        status = std::move(next);
    }

    for (Index face = 0; face < u.size(); ++face)
        if (status[face] == FaceStatus::Unknown) u[face] = 0;
}

}

// exactly the same as before
void extrapolateVelocity(const MacGrid& grid, const std::vector<bool>& isLiquid,
                         const std::vector<bool>& isSolid, VecX& u, int layers) {
    extrapolateFromStatus(grid, classifyFaces(grid, isLiquid, isSolid), u, layers);
}

void extrapolateVelocityFaces(const MacGrid& grid, const std::vector<bool>& valid,
                         const std::vector<bool>& isSolid, VecX& u, int layers) {
    // build and set up status ("known" faces get particle weight)
    std::vector<FaceStatus> status = classifyFaces(grid, std::vector<bool>(grid.cellCount(), false), isSolid);
    for (Index face = 0; face < u.size(); ++face) {
        if (status[face] != FaceStatus::Fixed && valid[face]) {
            status[face] = FaceStatus::Known;
        }
    }
    extrapolateFromStatus(grid, status, u, layers);
}


}
