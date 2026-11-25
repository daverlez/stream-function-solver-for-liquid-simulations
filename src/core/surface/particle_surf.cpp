#include <core/fluid_state.hpp>
#include <core/grid/interpolation.hpp>
#include <core/surface/level_set.hpp>
#include <core/surface/particle_surf.hpp>
#include <tbb/parallel_for.h>

#include <vector>

namespace sfs {
void ParticleSurface::update(FluidState& state, Real /*dt*/) {
    // initializing liquidPhi as reset  
    const MacGrid& grid = state.grid;
    const Real h = grid.cellSize();
    const Vec3i res = grid.resolution();
    const Vec3 origin = grid.origin();
    const auto& oldPhi{state.liquidPhi};
    VecX newPhi(oldPhi.size());
    newPhi.setConstant(3 * h);
    // pick particle radius r:
    const Real r = m_r_scale * h;
    const int range = static_cast<int>(std::ceil(r/h) + 1);

    Particles& particles = state.particles;
    for (std::size_t n = 0; n < particles.size(); n++) {
        // find reference cell to particle position
        Vec3 posn = particles.positions[n];
        Vec3i cell = ((posn - origin)/h).array().floor().cast<int>();
        // in particle loop, for each grid update newphi relative to distance from center and set radius r
        for (int k = std::max(cell[2] - range, 0); k <= std::min(cell[2] + range, res[2] - 1); k++) 
            for (int j = std::max(cell[1] - range, 0); j <= std::min(cell[1] + range, res[1] - 1); j++) 
                for (int i = std::max(cell[0] - range, 0); i <= std::min(cell[0] + range, res[0] - 1); i++)  {
                    Vec3 cellCenter = grid.cellCenter(i, j, k);
                    Real d = (cellCenter - posn).norm() - r;
                    Index ind = grid.cellIndex(i,j,k);
                    newPhi[ind] = std::min(newPhi[ind], d);
                }
    }

    const VecX coveredPhi = newPhi;
    for (const Vec3& position : particles.positions) {
        Vec3i cell = ((position - origin) / h).array().floor().cast<int>();
        cell = cell.cwiseMax(Vec3i::Zero()).cwiseMin(res - Vec3i::Ones());
        const Index index = grid.cellIndex(cell);
        if (coveredPhi[index] < 0) continue;

        bool touchesLiquid = false;
        for (int axis = 0; axis < 3; ++axis)
            for (const int step : {-1, 1}) {
                Vec3i neighbour = cell;
                neighbour[axis] += step;
                if (neighbour[axis] < 0 || neighbour[axis] >= res[axis]) continue;
                touchesLiquid = touchesLiquid || coveredPhi[grid.cellIndex(neighbour)] < 0;
            }
        if (!touchesLiquid) newPhi[index] = std::min(newPhi[index], -m_loneParticleDepth * h);
    }

    // same ending as semi lagrangian method
    state.liquidPhi = std::move(newPhi);

    const std::vector<bool> isSolid = state.solidMask();
    extrapolateIntoSolids(grid, isSolid, state.liquidPhi, m_solidExtrapolationPasses);
    redistance(grid, state.liquidPhi);
}
}