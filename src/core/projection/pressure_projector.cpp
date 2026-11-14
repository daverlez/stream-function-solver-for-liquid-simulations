#include "core/projection/pressure_projector.hpp"

#include <algorithm>
#include <chrono>
#include <iostream>
#include <utility>
#include <vector>

#include <Eigen/IterativeLinearSolvers>
#include <Eigen/Sparse>
#include <core/fluid_state.hpp>

#include "core/grid/extrapolation.hpp"
#include "core/operators/operators.hpp"

#include "oneapi/tbb/parallel_for.h"

namespace sfs {
namespace {

Real surfaceFraction(Real liquidPhi, Real airPhi) {
    return std::clamp(liquidPhi / (liquidPhi - airPhi), Real{0.01}, Real{1});
}

Real secondsSince(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count();
}

}

ProjectionStats PressureProjector::project(FluidState& state, Real /*dt*/) {
    const auto& grid{state.grid};
    const auto assemblyStart{std::chrono::steady_clock::now()};

    const std::vector<bool> isSolid{state.solidMask()};
    const std::vector<bool> isLiquid{state.liquidMask(isSolid)};

    auto [A, dof] = m_buildLiquidMatrix(grid, isLiquid, isSolid, state.liquidPhi);

    if (A.rows() == 0) return {};

    const VecX rhs = m_computeRHS(state, isSolid, dof, A.rows());

    ProjectionStats stats;
    stats.unknowns = A.rows();
    stats.assemblySeconds = secondsSince(assemblyStart);

    const auto solveStart{std::chrono::steady_clock::now()};
    Eigen::ConjugateGradient<SparseMatrix, Eigen::Lower | Eigen::Upper,
                             Eigen::DiagonalPreconditioner<Real>> solver;
    solver.setTolerance(m_solverTolerance);
    solver.compute(A);

    VecX guess = VecX::Zero(A.rows());
    if (m_previousPressure.size() == grid.cellCount())
        for (Index cell = 0; cell < grid.cellCount(); ++cell)
            if (dof[cell] >= 0) guess[dof[cell]] = m_previousPressure[cell];

    const VecX pressure = solver.solveWithGuess(rhs, guess);
    stats.iterations = solver.iterations();
    stats.solveSeconds = secondsSince(solveStart);

    if (solver.info() != Eigen::Success)
        std::cout << "WARNING : pressure solve stopped after " << solver.iterations()
                  << " iterations without reaching the tolerance\n";

    const Real rhsNorm{rhs.norm()};
    stats.residual = rhsNorm > 0 ? (A * pressure - rhs).norm() / rhsNorm : Real{0};

    m_previousPressure = VecX::Zero(grid.cellCount());
    for (Index cell = 0; cell < grid.cellCount(); ++cell)
        if (dof[cell] >= 0) m_previousPressure[cell] = pressure[dof[cell]];

    m_updateVelocity(state, pressure, dof, isSolid);
    extrapolateVelocity(grid, isLiquid, isSolid, state.u, m_extrapolationLayers);

    return stats;
}

VecX PressureProjector::m_computeRHS(const FluidState& state, const std::vector<bool>& isSolid,
                                     const std::vector<Index>& dof, Index numLiquidCells) {
    const auto& grid{state.grid};
    const Vec3i res{grid.resolution()};
    const auto& u{state.u};
    const Real scale{1 / grid.cellSize()};

    VecX rhs = VecX::Zero(numLiquidCells);

    // Outside the grid counts as a wall
    auto solidAt = [&](const Vec3i& c) {
        for (int a = 0; a < 3; a++)
            if (c[a] < 0 || c[a] >= res[a]) return true;
        return static_cast<bool>(isSolid[grid.cellIndex(c)]);
    };

    for (int k{}; k < res(2); k++)
        for (int j{}; j < res(1); j++)
            for (int i{}; i < res(0); i++) {
                const Vec3i base{i, j, k};
                const Index r{dof[grid.cellIndex(base)]};
                if (r == -1) continue;

                for (int axis{}; axis < 3; axis++) {
                    Vec3i lo{base};
                    lo(axis) -= 1;
                    Vec3i hi{base};
                    hi(axis) += 1;

                    const Index faceLow{grid.faceIndex(axis, base)};
                    const Index faceHigh{grid.faceIndex(axis, hi)};

                    rhs[r] -= scale * (u(faceHigh) - u(faceLow));

                    if (solidAt(lo)) rhs[r] -= scale * u(faceLow);
                    if (solidAt(hi)) rhs[r] += scale * u(faceHigh);
                }
            }
    return rhs;
}

void PressureProjector::m_updateVelocity(FluidState& state, const VecX& pressure,
                                         const std::vector<Index>& dof,
                                         const std::vector<bool>& isSolid) {
    auto& u{state.u};
    const auto& grid{state.grid};
    const Vec3i res{grid.resolution()};

    const Real scale{1 / grid.cellSize()};

    // Air has p = 0 (Dirichlet)
    auto pressureAt = [&](Index cell) -> Real {
        return dof[cell] >= 0 ? pressure(dof[cell]) : Real{0};
    };

    for (int axis{}; axis < 3; axis++) {
        const Vec3i faceRes{grid.faceResolution(axis)};

        for (int k{}; k < faceRes(2); k++) {
            for (int j{}; j < faceRes(1); j++) {
                for (int i{}; i < faceRes(0); i++) {
                    const Index f{grid.faceIndex(axis, i, j, k)};

                    Vec3i high{i, j, k};
                    Vec3i low{high};
                    low(axis) -= 1;

                    const bool hasLow{low(axis) >= 0};
                    const bool hasHigh{high(axis) < res(axis)};

                    if (!hasLow || !hasHigh) {
                        u(f) = 0;
                        continue;
                    }

                    const Index cellLow{grid.cellIndex(low)};
                    const Index cellHigh{grid.cellIndex(high)};

                    if (isSolid[cellLow] || isSolid[cellHigh]) {
                        u(f) = 0;
                        continue;
                    }

                    const bool lowLiquid{dof[cellLow] >= 0};
                    const bool highLiquid{dof[cellHigh] >= 0};
                    const auto& phi{state.liquidPhi};

                    if (lowLiquid && highLiquid) {
                        u(f) -= scale * (pressureAt(cellHigh) - pressureAt(cellLow));
                    } else if (lowLiquid) {
                        const Real theta{surfaceFraction(phi(cellLow), phi(cellHigh))};
                        u(f) -= scale * (-pressureAt(cellLow) / theta);
                    } else if (highLiquid) {
                        const Real theta{surfaceFraction(phi(cellHigh), phi(cellLow))};
                        u(f) -= scale * (pressureAt(cellHigh) / theta);
                    } else {
                        u(f) = 0;
                    }
                }
            }
        }
    }
}

std::pair<SparseMatrix, std::vector<Index>> PressureProjector::m_buildLiquidMatrix(
    const MacGrid& grid, const std::vector<bool>& isLiquid, const std::vector<bool>& isSolid,
    const VecX& liquidPhi) {
    const Index cellCount{grid.cellCount()};
    const Vec3i res{grid.resolution()};
    const Real scale{1 / (grid.cellSize() * grid.cellSize())};

    std::vector<Index> dof(cellCount, -1);
    Index n{};
    for (Index c{}; c < cellCount; c++)
        if (isLiquid[c]) dof[c] = n++;

    std::vector<Eigen::Triplet<Real>> triplets;
    triplets.reserve(7 * n);

    for (int k{}; k < res(2); k++) {
        for (int j{}; j < res(1); j++)
            for (int i{}; i < res(0); i++) {
                const Vec3i base{i, j, k};
                const Index r{dof[grid.cellIndex(base)]};
                if (r == -1) continue;

                Real diag{};
                for (int axis{}; axis < 3; axis++) {
                    for (int s : {-1, 1}) {
                        Vec3i v{base};
                        v(axis) += s;

                        if (v(axis) < 0 || v(axis) >= res(axis)) continue;  // wall: Neumann

                        const Index nb{grid.cellIndex(v)};
                        if (isSolid[nb]) continue;  // solid: Neumann

                        if (isLiquid[nb]) {
                            diag += scale;
                            triplets.emplace_back(r, dof[nb], -scale);
                        } else {
                            const Index self{grid.cellIndex(base)};
                            diag += scale / surfaceFraction(liquidPhi(self), liquidPhi(nb));
                        }
                    }
                }
                triplets.emplace_back(r, r, diag);
            }
    }

    SparseMatrix A(n, n);
    A.setFromTriplets(triplets.begin(), triplets.end());
    return {std::move(A), std::move(dof)};
}

}