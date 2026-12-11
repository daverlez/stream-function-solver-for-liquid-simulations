#include <vector>

#include <core/fluid_state.hpp>
#include <core/surface/level_set.hpp>
#include <core/surface/narrow_particle_surf.hpp>
#include <tbb/parallel_for.h>

#include "core/grid/interpolation.hpp"

namespace sfs {
void NarrowParticleSurface::update(FluidState& state, Real dt) {

    // initializing liquidPhi as reset  
    const MacGrid& grid = state.grid;
    const Real h = grid.cellSize();
    const Vec3i res = grid.resolution();
    const Vec3 origin = grid.origin();
    const auto& oldPhi{state.liquidPhi};
    VecX phiGrid(oldPhi.size());
    phiGrid.setConstant(3 * h);
    VecX newPhi(oldPhi.size());
    newPhi.setConstant(3 * h);
    // pick particle radius r:
    const Real r = m_r_scale * h;
    const int range = static_cast<int>(std::ceil(r/h) + 1);

    // new addition: combine with SL advection  
    tbb::parallel_for(0, res(2), [&](int k) {
        for (int j = 0; j < res(1); j++) {
            for (int i = 0; i < res(0); i++) {
                Vec3 position = grid.cellCenter(i, j, k);

                Vec3 v1 = state.velocityAt(position);
                Vec3 mid = position - 0.5 * m_prevDt * v1;
                Vec3 v2 = state.velocityAt(mid);
                Vec3 startingPos = position - m_prevDt * v2;

                phiGrid(grid.cellIndex(i, j, k)) = trilinearInter(startingPos, oldPhi, grid);
            }
        }
    });
    phiGrid.array() += h;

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
    state.liquidPhi = phiGrid.cwiseMin(newPhi);

    const std::vector<bool> isSolid = state.solidMask();
    const auto isLiquid = state.liquidMask(isSolid);
    extrapolateIntoSolids(grid, isSolid, state.liquidPhi, m_solidExtrapolationPasses);
    redistance(grid, state.liquidPhi);

    // enforce and maintain surface constraint 
    // first: delete those that don't satisfy it
    std::vector<Vec3> newPos;
    std::vector<Vec3> newVel; 
    for (std::size_t n = 0; n < particles.size(); n++) {
        Vec3 posn = particles.positions[n];
        Vec3 vel = particles.velocities[n];
        if (trilinearInter(posn, state.liquidPhi, grid) >= -(m_band_width + m_margin) * h) {
            // build new struct here 
            newPos.push_back(posn);
            newVel.push_back(vel);
        }
    }

    // next: count particles per cell 
    VecX cellCount(isSolid.size());
    cellCount.array() = 0;
    for (std::size_t n = 0; n < newPos.size(); n++) {
        Vec3i cell = ((newPos[n] - origin)/h).array().floor().cast<int>();
        cell = cell.cwiseMax(Vec3i::Zero()).cwiseMin(res - Vec3i::Ones());
        cellCount[grid.cellIndex(cell[0],cell[1],cell[2])]++;
    }

    // last: reseeding 
    std::mt19937 rng{42}; 
    auto dist = std::uniform_real_distribution<Real>(0, 1);
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                Index cell = grid.cellIndex(i,j,k);
                Real count = cellCount[cell];
                if ((!isLiquid[cell]) || (count >= 4)) {
                    continue;
                }
                for (int s = 0; s < 8; ++s) {
                    if (count >= 8) {
                        break;
                    }
                    int sx = s & 1;
                    int sy = (s >> 1) & 1;
                    int sz = (s >> 2) & 1;
                    Vec3 jitter(dist(rng), dist(rng), dist(rng));
                    Vec3 offset = (Vec3(sx, sy, sz) + jitter) * (h / 2);
                    // enforce surface constraint 
                    Vec3 posn = grid.nodePosition(i,j,k) + offset;
                    Real phiVal = trilinearInter(posn, state.liquidPhi, grid);
                    if (phiVal >= -NarrowParticleSurface::m_band_width * h && phiVal <= -r) {
                        newPos.push_back(posn);
                        newVel.push_back(state.velocityAt(posn));
                        count++;
                    }
                }
            } 

    particles.positions = std::move(newPos);
    particles.velocities = std::move(newVel);
    
    m_prevDt = dt; // deal with adaptive time steps 
}
}
