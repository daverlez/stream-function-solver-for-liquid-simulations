#include <gtest/gtest.h>

#include <random>
#include <vector>

#include "core/fluid_state.hpp"
#include "core/grid/sampling.hpp"
#include "core/scenes/scene.hpp"
#include "core/transport/flip.hpp"

namespace sfs {
namespace {

FluidState makeFullBox(int resolution) {
    const Scene scene = makeDamBreakScene(resolution);
    FluidState state;
    state.allocate(scene.makeGrid());
    state.solidPhi = sampleAtNodes(state.grid, scene.solid);
    state.liquidPhi.setConstant(-1);
    return state;
}

void seed(FluidState& state, const Vec3i& cell, const Vec3i& perAxis, std::mt19937* jitter) {
    const Real h = state.grid.cellSize();
    std::uniform_real_distribution<Real> uniform(0, 1);
    const auto random = [&] { return jitter ? uniform(*jitter) : 0.5; };
    for (int k = 0; k < perAxis[2]; ++k)
        for (int j = 0; j < perAxis[1]; ++j)
            for (int i = 0; i < perAxis[0]; ++i) {
                const Vec3 offset = (Vec3(i, j, k) + Vec3(random(), random(), random()))
                                        .cwiseQuotient(perAxis.cast<Real>());
                state.particles.positions.push_back(
                    state.grid.nodePosition(cell[0], cell[1], cell[2]) + h * offset);
            }
}

bool inBlock(const Vec3i& cell, int low, int high) {
    return (cell.array() >= low).all() && (cell.array() < high).all();
}

FluidState makeBoxWithBlock(int resolution, const Vec3i& blockPerAxis, bool jittered) {
    FluidState state = makeFullBox(resolution);
    std::mt19937 rng(3);
    const std::vector<bool> solid = state.solidMask();
    for (int k = 0; k < resolution; ++k)
        for (int j = 0; j < resolution; ++j)
            for (int i = 0; i < resolution; ++i) {
                const Vec3i cell(i, j, k);
                if (solid[state.grid.cellIndex(cell)]) continue;
                seed(state, cell, inBlock(cell, 5, 7) ? blockPerAxis : Vec3i::Constant(2),
                     jittered ? &rng : nullptr);
            }
    return state;
}

int particlesInBlock(const FluidState& state) {
    int count = 0;
    for (const Vec3& p : state.particles.positions) {
        const Vec3i cell = (p / state.grid.cellSize()).array().floor().cast<int>();
        count += inBlock(cell, 5, 7);
    }
    return count;
}

TEST(Flip, EvenlySpreadParticlesDoNotMove) {
    FluidState state = makeBoxWithBlock(12, Vec3i::Constant(2), false);
    const std::vector<Vec3> before = state.particles.positions;
    correctParticleDensity(state, 8, 1.5);

    for (std::size_t n = 0; n < before.size(); ++n)
        EXPECT_LT((state.particles.positions[n] - before[n]).norm(), 1e-12);
}

TEST(Flip, CrowdedParticlesSpreadOut) {
    FluidState state = makeBoxWithBlock(12, Vec3i::Constant(3), true);
    const int before = particlesInBlock(state);
    correctParticleDensity(state, 8, 1.5);

    EXPECT_EQ(before, 8 * 27);
    EXPECT_NEAR(particlesInBlock(state), 8 * 8, 16);
}

TEST(Flip, SparseParticlesAreGatheredIn) {
    FluidState state = makeBoxWithBlock(12, Vec3i(2, 2, 1), true);
    const int before = particlesInBlock(state);
    correctParticleDensity(state, 8, 1.5);
    const int afterOne = particlesInBlock(state);
    for (int step = 0; step < 3; ++step) correctParticleDensity(state, 8, 1.5);

    EXPECT_EQ(before, 8 * 4);
    EXPECT_GT(afterOne, before + 8);
    EXPECT_NEAR(particlesInBlock(state), 8 * 8, 8);
}

TEST(Flip, ParticlesNearTheSurfaceAreLeftAlone) {
    FluidState state = makeBoxWithBlock(12, Vec3i(2, 2, 1), true);
    state.liquidPhi.setConstant(-0.5 * state.grid.cellSize());
    const std::vector<Vec3> before = state.particles.positions;
    correctParticleDensity(state, 8, 1.5);

    for (std::size_t n = 0; n < before.size(); ++n)
        EXPECT_LT((state.particles.positions[n] - before[n]).norm(), 1e-12);
}

TEST(Flip, CorrectionDoesNotPushParticlesIntoTheWalls) {
    FluidState state = makeFullBox(12);
    const std::vector<bool> solid = state.solidMask();
    for (int k = 0; k < 12; ++k)
        for (int j = 0; j < 12; ++j)
            for (int i = 0; i < 12; ++i) {
                const Vec3i cell(i, j, k);
                if (!solid[state.grid.cellIndex(cell)])
                    seed(state, cell, Vec3i::Constant(j == 1 ? 3 : 2), nullptr);
            }
    const Real h = state.grid.cellSize();
    correctParticleDensity(state, 8, 1.5);

    for (const Vec3& p : state.particles.positions) EXPECT_GT(p.y(), h);
}

TEST(Flip, StepGathersSparseParticles) {
    FluidState state = makeBoxWithBlock(12, Vec3i(2, 2, 1), true);
    state.particles.velocities.assign(state.particles.size(), Vec3::Zero());
    const int before = particlesInBlock(state);
    Flip flip;
    flip.beforeProjection(state, 0.01);
    flip.afterProjection(state, 0.01);

    EXPECT_GT(particlesInBlock(state), before + 8);
}

}
}
