#include <core/common/types.hpp>
#include <core/transport/flip.hpp>
#include <core/grid/extrapolation.hpp>
#include <random>
#include <cmath>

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

}

void Flip::initialize(FluidState& state) {
    // reset particles 
    Particles& particles = state.particles;
    particles.clear();
    // random seeds 
    std::mt19937 rng(42); 
    auto dist = std::uniform_real_distribution<Real>(0, 1);
    // handle solids vs liquids 
    const auto solid = state.solidMask();
    const auto liquid = state.liquidMask(solid);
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
                    particles.positions.push_back(grid.nodePosition(i,j,k) + offset);
                    particles.velocities.push_back(Vec3::Zero());
                }
            } 
}

void Flip::afterProjection(FluidState& state, Real dt) {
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
        Vec3 mid = position + 0.5 * dt * state.velocityAt(position);
        position += dt * state.velocityAt(mid);
        // check if you have hit a solid and act accordingly
        Real phi = solidPhiAt(state, position);
        if (phi < 0) {
            // if yes, take the gradient for pulling the particle back into the container
            const Real d = 0.5 * h;
            Vec3 grad;
            for (int a = 0; a < 3; a++) {
                Vec3 dx = Vec3::Zero();
                dx[a] = d;
                grad[a] = (solidPhiAt(state, position + dx) - solidPhiAt(state, position - dx)) / (2 * d);
            }
            Real len = grad.norm();
            if (len > m_eps) {
                Vec3 normal = grad / len;
                position += (-phi + 0.1 * h) * normal;
            }
        }
        particles.positions[n] = position;
        // TODO clamping needed here? 
    }

}

void Flip::beforeProjection(FluidState& state, Real /*dt*/) {
    // setup 
    Particles& particles = state.particles;
    int part_size = particles.size();
    const MacGrid& grid = state.grid;
    const Real h = grid.cellSize();
    const Vec3 origin = grid.origin();
    std::vector<bool> valid (grid.faceCount(), false);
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
            state.u(offset + idx) = valid[offset + idx] ? numer[idx] / denom[idx] : 0.;
        }
    }
    // extrapolation at very end 
    const auto solid = state.solidMask();
    const auto liquid = state.liquidMask(solid);
    // TODO DELETE?  
    extrapolateVelocityFaces(grid, valid, solid, state.u, 3);
    // extrapolateVelocity(grid, liquid, solid, state.u, 3);
    m_uOld = state.u;
}
}