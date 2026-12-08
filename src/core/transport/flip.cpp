#include <core/common/types.hpp>
#include <core/transport/flip.hpp>
#include <core/grid/extrapolation.hpp>
#include <random>
#include <cmath>

#include <Eigen/IterativeLinearSolvers>

#include "core/fluid_state.hpp"
#include "core/operators/operators.hpp"
#include "core/projection/mic_preconditioner.hpp"

namespace sfs {

namespace {

constexpr Real densityTolerance = 1e-4;
constexpr Index densityIterations = 200;
constexpr Real densityRegularization = 1e-9;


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
    if (length > Flip::m_eps) position += (-phi + 0.1 * h) * gradient / length;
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
                        if (distance >= minDistance || distance < Flip::m_eps) continue;
                        const Vec3 push = 0.5 * (minDistance - distance) / distance * offset;
                        positions[n] += push;
                        positions[m] -= push;
                    }
                }
    }
}

VecX particleDensity(const MacGrid& grid, const std::vector<Vec3>& positions, Real perCell,
                     const std::vector<bool>& solid) {
    const Vec3i& res = grid.resolution();
    const Real h = grid.cellSize();
    VecX count = VecX::Zero(grid.cellCount());
    for (const Vec3& position : positions) {
        const Vec3i cell = ((position - grid.origin()) / h).array().floor().cast<int>();
        count[grid.cellIndex(cell.cwiseMax(Vec3i::Zero()).cwiseMin(res - Vec3i::Ones()))] += 1;
    }

    VecX density = VecX::Zero(grid.cellCount());
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                const Index c = grid.cellIndex(i, j, k);
                if (solid[c] || count[c] == 0) continue;
                Real sum = count[c];
                int cells = 1;
                for (int axis = 0; axis < 3; ++axis)
                    for (const int step : {-1, 1}) {
                        Vec3i neighbour(i, j, k);
                        neighbour[axis] += step;
                        if (neighbour[axis] < 0 || neighbour[axis] >= res[axis]) continue;
                        const Index n = grid.cellIndex(neighbour);
                        if (solid[n]) continue;
                        sum += count[n];
                        ++cells;
                    }
                density[c] = sum / (cells * perCell);
            }
    return density;
}

}

void correctParticleDensity(FluidState& state, Real perCell, Real depth) {
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();
    const Real h = grid.cellSize();
    const std::vector<bool> solid = state.solidMask();
    const VecX density = particleDensity(grid, state.particles.positions, perCell, solid);

    std::vector<Index> unknown(grid.cellCount(), -1);
    Index unknowns = 0;
    for (Index cell = 0; cell < grid.cellCount(); ++cell)
        if (density[cell] > 0) unknown[cell] = unknowns++;
    if (unknowns == 0) return;

    std::vector<Eigen::Triplet<Real>> triplets;
    VecX source = VecX::Zero(unknowns);
    for (int k = 0; k < res[2]; ++k)
        for (int j = 0; j < res[1]; ++j)
            for (int i = 0; i < res[0]; ++i) {
                const Index cell = grid.cellIndex(i, j, k);
                if (unknown[cell] < 0) continue;
                Real diagonal = 0;
                bool surrounded = state.liquidPhi[cell] < -depth * h;
                for (int axis = 0; axis < 3; ++axis)
                    for (const int step : {-1, 1}) {
                        Vec3i neighbour(i, j, k);
                        neighbour[axis] += step;
                        if (neighbour[axis] < 0 || neighbour[axis] >= res[axis]) continue;
                        const Index n = grid.cellIndex(neighbour);
                        if (solid[n]) continue;
                        diagonal += 1;
                        if (unknown[n] >= 0)
                            triplets.emplace_back(unknown[cell], unknown[n], -1.0);
                        else
                            surrounded = false;
                    }
                triplets.emplace_back(unknown[cell], unknown[cell],
                                      diagonal + densityRegularization);
                if (surrounded) source[unknown[cell]] = 1 - density[cell];
            }

    SparseMatrix laplacian(unknowns, unknowns);
    laplacian.setFromTriplets(triplets.begin(), triplets.end());
    Eigen::ConjugateGradient<SparseMatrix, Eigen::Lower | Eigen::Upper, MicPreconditioner> solver;
    solver.setTolerance(densityTolerance);
    solver.setMaxIterations(densityIterations);
    solver.compute(laplacian);
    const VecX solution = solver.solve(source);

    VecX phi = VecX::Zero(grid.cellCount());
    for (Index cell = 0; cell < grid.cellCount(); ++cell)
        if (unknown[cell] >= 0) phi[cell] = solution[unknown[cell]];
    VecX displacement = h * h * (cellGradient(grid) * phi);
    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i faceRes = grid.faceResolution(axis);
        for (int k = 0; k < faceRes[2]; ++k)
            for (int j = 0; j < faceRes[1]; ++j)
                for (int i = 0; i < faceRes[0]; ++i) {
                    const Vec3i high(i, j, k);
                    const Vec3i low = high - Vec3i::Unit(axis);
                    if (low[axis] >= 0 && high[axis] < res[axis] && !solid[grid.cellIndex(low)] &&
                        !solid[grid.cellIndex(high)])
                        continue;
                    displacement[grid.faceIndex(axis, high)] = 0;
                }
    }

    const VecX velocity = state.u;
    state.u = displacement;
    for (Vec3& position : state.particles.positions) position += state.velocityAt(position);
    state.u = velocity;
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
        pushOutOfSolids(state, position);
        particles.positions[n] = position;
    }

    separateParticles(grid, particles.positions, m_separation * h);
    correctParticleDensity(state, m_particlesPerCell, m_densityDepth);
    for (Vec3& position : particles.positions) pushOutOfSolids(state, position);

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