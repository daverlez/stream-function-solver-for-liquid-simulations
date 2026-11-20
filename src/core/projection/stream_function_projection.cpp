#include <chrono>
#include <iostream>

#include <Eigen/IterativeLinearSolvers>

#include "core/fluid_state.hpp"
#include "core/operators/operators.hpp"
#include "core/projection/stream_function_projector.hpp"

namespace sfs {

namespace {

constexpr Real minOpenFaceFraction = 0.01;

Real secondsSince(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count();
}

VecX regularizerWeights(const MacGrid& grid, const SparseMatrix& Z) {
    const VecX freeEdges = Z * VecX::Ones(Z.cols());
    VecX weights = VecX::Ones(grid.nodeCount());

    for (int axis = 0; axis < 3; axis++) {
        const Vec3i edgeRes = grid.edgeResolution(axis);
        for (int k = 0; k < edgeRes[2]; k++)
            for (int j = 0; j < edgeRes[1]; j++)
                for (int i = 0; i < edgeRes[0]; i++) {
                    const Vec3i node(i, j, k);
                    if (freeEdges[grid.edgeIndex(axis, node)] != 0) continue;
                    weights[grid.nodeIndex(node)] = 0;
                    weights[grid.nodeIndex(node + Vec3i::Unit(axis))] = 0;
                }
    }

    return weights;
}
}

std::vector<bool> closedFaceMask(const FluidState& state) {
    const MacGrid& grid = state.grid;
    const std::vector<bool> isSolid = state.solidMask();
    std::vector<bool> closedFaces(grid.faceCount());

    for (int axis = 0; axis < 3; axis++) {
        const Vec3i faceRes = grid.faceResolution(axis);
        for (int k = 0; k < faceRes[2]; k++)
            for (int j = 0; j < faceRes[1]; j++)
                for (int i = 0; i < faceRes[0]; i++) {
                    const Vec3i high(i, j, k);
                    const Vec3i low = high - Vec3i::Unit(axis);
                    const Index faceIdx = grid.faceIndex(axis, high);
                    closedFaces[faceIdx] =
                        low[axis] < 0 ||
                        high[axis] == faceRes[axis] - 1 ||
                        isSolid[grid.cellIndex(low)] ||
                        isSolid[grid.cellIndex(high)] ||
                        state.openFaceFractions[faceIdx] < minOpenFaceFraction;
                }
    }

    return closedFaces;
}

SparseMatrix streamFunctionBasis(const MacGrid& grid, const std::vector<bool>& closedFaces) {
    const auto isClosed = [&](int axis, const Vec3i& face) {
        const Vec3i faceRes = grid.faceResolution(axis);
        if ((face.array() < 0).any() || (face.array() >= faceRes.array()).any()) return false;
        return static_cast<bool>(closedFaces[grid.faceIndex(axis, face)]);
    };

    std::vector<Eigen::Triplet<Real>> triplets;
    Index unknowns = 0;

    for (int axis = 0; axis < 3; axis++) {
        const Vec3i edgeRes = grid.edgeResolution(axis);
        for (int k = 0; k < edgeRes[2]; k++)
            for (int j = 0; j < edgeRes[1]; j++)
                for (int i = 0; i < edgeRes[0]; i++) {
                    const Vec3i node(i, j, k);
                    bool fixed = false;
                    for (const int normal : {(axis + 1) % 3, (axis + 2) % 3}) {
                        const int across = 3 - axis - normal;
                        fixed =
                            fixed ||
                            isClosed(normal, node)  ||
                            isClosed(normal, node - Vec3i::Unit(across));
                    }
                    if (!fixed) triplets.emplace_back(grid.edgeIndex(axis, node), unknowns++, 1.0);
                }
    }

    SparseMatrix Z(grid.edgeCount(), unknowns);
    Z.setFromTriplets(triplets.begin(), triplets.end());
    return Z;
}

ProjectionStats StreamFunctionProjector::project(FluidState& state, Real /*dt*/) {
    const MacGrid& grid = state.grid;
    const auto assemblyStart = std::chrono::steady_clock::now();

    const std::vector<bool> closedFaces = closedFaceMask(state);
    const SparseMatrix Z = streamFunctionBasis(grid, closedFaces);
    if (Z.cols() == 0) return {};

    const SparseMatrix curlZ = curl(grid) * Z;
    const SparseMatrix divergenceZ = SparseMatrix(-nodeGradient(grid).transpose()) * Z;

    VecX faceWeights = VecX::Zero(grid.faceCount());
    for (Index face = 0; face < grid.faceCount(); face++)
        if (!closedFaces[face]) faceWeights[face] = 1 / state.openFaceFractions[face];
    const VecX nodeWeights = regularizerWeights(grid, Z);

    const SparseMatrix K =
        SparseMatrix(curlZ.transpose()) * (faceWeights.asDiagonal() * curlZ) +
        SparseMatrix(divergenceZ.transpose()) * (nodeWeights.asDiagonal() * divergenceZ);
    const VecX rhs = curlZ.transpose() * state.u;

    ProjectionStats stats;
    stats.unknowns = K.rows();
    stats.assemblySeconds = secondsSince(assemblyStart);

    const auto solveStart = std::chrono::steady_clock::now();
    Eigen::ConjugateGradient<SparseMatrix, Eigen::Lower | Eigen::Upper,
                               Eigen::DiagonalPreconditioner<Real>> solver;
    solver.setTolerance(m_solverTolerance);
    solver.compute(K);
    const VecX x = solver.solve(rhs);

    stats.iterations = solver.iterations();
    stats.solveSeconds = secondsSince(solveStart);

    if (solver.info() != Eigen::Success)
        std::cout << "WARNING : stream function solve stopped after " << stats.iterations
                  << " iterations without reaching the tolerance\n";

    const Real rhsNorm = rhs.norm();
    stats.residual = rhsNorm > 0 ? (K * x - rhs).norm() / rhsNorm : Real{0};

    const VecX flux = curlZ * x;
    for (Index face = 0; face < grid.faceCount(); ++face)
        state.u[face] = closedFaces[face] ? 0 : flux[face] / state.openFaceFractions[face];

    return stats;
}

}