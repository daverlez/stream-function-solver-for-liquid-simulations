#include <core/common/types.hpp>
#include <core/transport/narrow_band_flip.hpp>
#include <core/surface/narrow_particle_surf.hpp>
#include <core/grid/extrapolation.hpp>
#include <core/grid/interpolation.hpp>
#include <cmath>
#include <tbb/parallel_for.h>

#include "core/fluid_state.hpp"

namespace sfs {

namespace {

Real solidPhiAt(const FluidState& state, const Vec3& position) {
    // helper needed for Flip afterprojection 
    const MacGrid& grid = state.grid;
    const Vec3i res = grid.resolution();
    const Real h = grid.cellSize();
    Vec3 g = (position - grid.origin())/h;
    g = g.cwiseMax(Vec3::Zero()).cwiseMin(res.cast<Real>()); // clamp g between 0 and res
    Vec3i i_low = g.array().floor().cast<int>();  
    i_low = i_low.cwiseMin(res - Vec3i::Ones()); // clamping i_low with 0, res-1
    Vec3 f = g - i_low.cast<Real>();
    Real phi = 0;
    for (int s = 0; s < 8; ++s) {
        int sx = s & 1;
        int sy = (s >> 1) & 1;
        int sz = (s >> 2) & 1;
        Real weight = (sx ? f[0] : 1-f[0]) * (sy ? f[1] : 1-f[1]) * (sz ? f[2] : 1-f[2]);
        phi += weight * state.solidPhi(grid.nodeIndex(i_low + Vec3i(sx, sy, sz)));
    }
    return phi;
}

void pushOutOfSolids(const FluidState& state, Vec3& position) {
    const Real h = state.grid.cellSize();
    const Real phi = solidPhiAt(state, position);
    if (phi >= 0) return;

    const Real d = 0.5 * h;
    Vec3 gradient;
    for (int axis = 0; axis < 3; ++axis) {
        Vec3 dx = Vec3::Zero();
        dx[axis] = d;
        gradient[axis] =
            (solidPhiAt(state, position + dx) - solidPhiAt(state, position - dx)) / (2 * d);
    }
    const Real length = gradient.norm();
    if (length > NarrowBandFlip::m_eps) position += (-phi + 0.1 * h) * gradient / length;
}

void separateParticles(const MacGrid& grid, std::vector<Vec3>& positions, Real minDistance) {
    const Vec3i& res = grid.resolution();
    const Real h = grid.cellSize();
    const auto cellOf = [&](const Vec3& position) {
        const Vec3i cell = ((position - grid.origin()) / h).array().floor().cast<int>();
        return Vec3i(cell.cwiseMax(Vec3i::Zero()).cwiseMin(res - Vec3i::Ones()));
    };
    const Index count = static_cast<Index>(positions.size());

    std::vector<Index> start(grid.cellCount() + 1, 0);
    for (const Vec3& position : positions) ++start[grid.cellIndex(cellOf(position)) + 1];
    for (Index cell = 0; cell < grid.cellCount(); ++cell) start[cell + 1] += start[cell];
    std::vector<Index> next(start.begin(), start.end() - 1);
    std::vector<Index> sorted(count);
    for (Index n = 0; n < count; ++n) sorted[next[grid.cellIndex(cellOf(positions[n]))]++] = n;

    for (Index n = 0; n < count; ++n) {
        const Vec3i cell = cellOf(positions[n]);
        for (int dk = -1; dk <= 1; ++dk)
            for (int dj = -1; dj <= 1; ++dj)
                for (int di = -1; di <= 1; ++di) {
                    const Vec3i neighbour = cell + Vec3i(di, dj, dk);
                    if ((neighbour.array() < 0).any() || (neighbour.array() >= res.array()).any())
                        continue;
                    const Index c = grid.cellIndex(neighbour);
                    for (Index s = start[c]; s < start[c + 1]; ++s) {
                        const Index m = sorted[s];
                        if (m <= n) continue;
                        const Vec3 offset = positions[n] - positions[m];
                        const Real distance = offset.norm();
                        if (distance >= minDistance || distance < NarrowBandFlip::m_eps) continue;
                        const Vec3 push = 0.5 * (minDistance - distance) / distance * offset;
                        positions[n] += push;
                        positions[m] -= push;
                    }
                }
    }
}

}

void NarrowBandFlip::initialize(FluidState& state) {
    // reset particles 
    Particles& particles = state.particles;
    particles.clear();
    // handle solids vs liquids 
    const auto solid = state.solidMask();
    const auto liquid = state.liquidMask(solid);
    // random seeds 
    std::mt19937 rng{42}; 
    auto dist = std::uniform_real_distribution<Real>(0, 1);
    // assign particles at random (standard choice of 8: done in 2x2x2 sub-grid)
    const MacGrid& grid = state.grid;
    const Real h = grid.cellSize();
    const Vec3i& res = grid.resolution();
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                if (!liquid[grid.cellIndex(i,j,k)]) {
                    continue;
                }
                for (int s = 0; s < 8; ++s) {
                    int sx = s & 1;
                    int sy = (s >> 1) & 1;
                    int sz = (s >> 2) & 1;
                    Vec3 jitter(dist(rng), dist(rng), dist(rng));
                    Vec3 offset = (Vec3(sx, sy, sz) + jitter) * (h / 2);
                    // enforce surface constraint 
                    Vec3 posn = grid.nodePosition(i,j,k) + offset;
                    if (trilinearInter(posn, state.liquidPhi, grid) >= -NarrowParticleSurface::m_band_width * h) {
                        particles.positions.push_back(posn);
                        particles.velocities.push_back(Vec3::Zero());
                    }
                }
            } 
}

void NarrowBandFlip::afterProjection(FluidState& state, Real dt) {
    // first, extrapolate uNew for consistency 
    Particles& particles = state.particles;
    int part_size = particles.size();
    const MacGrid& grid = state.grid;
    const Real h = grid.cellSize();
    const auto solid = state.solidMask();
    const auto liquid = state.liquidMask(solid);
    extrapolateVelocity(grid, liquid, solid, state.u, 3);
    // first part of PIC weighting 
    for (int n = 0; n < part_size; n++) {
        particles.velocities[n] = m_alpha * particles.velocities[n] + (1 - m_alpha) * state.velocityAt(particles.positions[n]);
    }
    // then calculate the change 
    VecX du = state.u - m_uOld; 
    VecX uNew = state.u;
    // so that you can use built-in methods to sample the change 
    state.u = du;
    // velocity updates (and second part of PIC weighting)
    for (int n = 0; n < part_size; n++) {
        particles.velocities[n] += m_alpha * state.velocityAt(particles.positions[n]);
    }
    state.u = uNew;
    // advection updates 
    for (int n = 0; n < part_size; n++) {
        Vec3 position = particles.positions[n];
        Vec3 mid = position + 0.5 * m_prevDt * state.velocityAt(position);
        position += dt * state.velocityAt(mid);
        pushOutOfSolids(state, position);
        particles.positions[n] = position;
    }

    separateParticles(grid, particles.positions, m_separation * h);
    for (Vec3& position : particles.positions) pushOutOfSolids(state, position);
    m_prevDt = dt;

}

void NarrowBandFlip::beforeProjection(FluidState& state, Real dt) {
    // setup 
    Particles& particles = state.particles;
    int part_size = particles.size();
    const MacGrid& grid = state.grid;
    const Real h = grid.cellSize();
    const Vec3 origin = grid.origin();
    const Vec3i& res = grid.resolution();
    std::vector<bool> valid (grid.faceCount(), false);

    // adding SL advection here 
    const auto& u{state.u};

    VecX newU = VecX::Zero(u.size());

    for (int axis = 0; axis < 3; axis++) {
        const Vec3i faceRes = grid.faceResolution(axis);
        tbb::parallel_for(0, faceRes(2), [&](int k) {
            for (int j = 0; j < faceRes(1); j++) {
                for (int i = 0; i < faceRes(0); i++) {
                    Vec3 position = grid.facePosition(axis, i, j, k);
                    Vec3 v1 = state.velocityAt(position);
                    Vec3 mid = position - 0.5 * m_prevDt * v1;
                    Vec3 v2 = state.velocityAt(mid);
                    Vec3 startingPos = position - m_prevDt * v2;

                    newU(grid.faceIndex(axis, i, j, k)) =
                        state.velocityComponentAt(axis, startingPos);
                }
            }
        });
    }

    const auto solid = state.solidMask();
    const auto liquid = state.liquidMask(solid);

    // setting up numerator and denominator for weighted average for component-wise velocity
    for (int axis = 0; axis < 3; axis++) {
        const Vec3i faceRes = grid.faceResolution(axis);
        VecX numer = VecX::Zero(grid.faceCount(axis));
        VecX denom = VecX::Zero(grid.faceCount(axis));
        for (int n = 0; n < part_size; n++) {
            Vec3 p = particles.positions[n];
            Real v = particles.velocities[n][axis];
            // setting up the interpolation (f is fraction of unit between grids)
            Vec3 g = (p - origin)/h - Vec3::Constant(0.5);
            g[axis] = (p[axis] - origin[axis]) / h;
            Vec3i i_low = g.array().floor().cast<int>();
            Vec3 f = g - i_low.cast<Real>();
            for (int s = 0; s < 8; ++s) {
                int sx = s & 1;
                int sy = (s >> 1) & 1;
                int sz = (s >> 2) & 1; 
                Vec3i corner = i_low + Vec3i(sx, sy, sz);
                if ((corner.array() < 0).any() || (corner.array() >= faceRes.array()).any()) {
                    continue;
                }
                Real weight = (sx ? f[0] : 1-f[0]) * (sy ? f[1] : 1-f[1]) * (sz ? f[2] : 1-f[2]);
                Index idx = grid.faceIndex(axis, corner) - grid.faceOffset(axis);
                numer[idx] += weight * v;
                denom[idx] += weight;
            }       
        }

        // executing numerator and denominator math for weighted average
        const Index offset = grid.faceOffset(axis);
        for (Index idx = 0; idx < numer.size(); idx++) {
            valid[offset + idx] = denom[idx] > m_eps;
            Real u_face = newU[offset + idx];
            if (valid[offset + idx]) {
                u_face = (numer[idx] + m_w_smooth * u_face) / (denom[idx] + m_w_smooth);
            } 
            state.u(offset + idx) = u_face;
        }

        // mark low or high faces on axis that are liquid as valid 
        for (int k = 0; k < res[2]; ++k)
            for (int j = 0; j < res[1]; ++j)
                for (int i = 0; i < res[0]; ++i) {
                    const Vec3i high(i, j, k);
                    const Vec3i low = high - Vec3i::Unit(axis);
                    const Index face = grid.faceIndex(axis, high);

                    if (low[axis] < 0 || high[axis] >= res[axis]) {
                        continue;
                    }

                    const Index lowCell = grid.cellIndex(low);
                    const Index highCell = grid.cellIndex(high);
                    if (liquid[lowCell] || liquid[highCell])
                        valid[face] = true;
                } 
    }
    // extrapolation at very end 
    extrapolateVelocityFaces(grid, valid, solid, state.u, 3);
    m_uOld = state.u;
    m_prevDt = dt;
}
}