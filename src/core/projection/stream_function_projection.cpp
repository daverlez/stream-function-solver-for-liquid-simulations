#include <algorithm>
#include <chrono>
#include <iostream>

#include <Eigen/IterativeLinearSolvers>

#include "core/fluid_state.hpp"
#include "core/grid/extrapolation.hpp"
#include "core/operators/operators.hpp"
#include "core/projection/mic_preconditioner.hpp"
#include "core/projection/stream_function_projector.hpp"

namespace sfs {

namespace {

constexpr Real minOpenFaceFraction = 0.01;
constexpr Real minSurfaceFraction = 0.01;
constexpr Real minLiquidFraction = 0.01;
constexpr Real bodyReachInCells = 0.75;

Real secondsSince(std::chrono::steady_clock::time_point start) {
    return std::chrono::duration<Real>(std::chrono::steady_clock::now() - start).count();
}

Real faceLiquidFraction(Real a, Real b) {
    if (a < 0 && b < 0) return 1;
    if (a >= 0 && b >= 0) return 0;
    return std::max(a < 0 ? a / (a - b) : b / (b - a), minSurfaceFraction);
}

Real cellLiquidFraction(Real phi, Real h) {
    return std::clamp(0.5 - phi / h, 0.0, 1.0);
}

Real atLeastMinimum(Real fraction) {
    return fraction < minLiquidFraction ? 0 : fraction;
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

Densities liquidDensities(const FluidState& state) {
    const MacGrid& grid = state.grid;
    const Vec3i& res = grid.resolution();
    const Real h = grid.cellSize();
    Densities densities{VecX::Zero(grid.faceCount()), VecX::Zero(grid.nodeCount())};

    for (int axis = 0; axis < 3; ++axis) {
        const Vec3i faceRes = grid.faceResolution(axis);
        for (int k = 0; k < faceRes[2]; ++k)
            for (int j = 0; j < faceRes[1]; ++j)
                for (int i = 0; i < faceRes[0]; ++i) {
                    const Vec3i high(i, j, k);
                    const Vec3i low = high - Vec3i::Unit(axis);
                    if (low[axis] < 0 || high[axis] == res[axis]) continue;
                    densities.faces[grid.faceIndex(axis, high)] =
                        faceLiquidFraction(state.liquidPhi[grid.cellIndex(low)],
                                           state.liquidPhi[grid.cellIndex(high)]);
                }
    }

    for (int k = 1; k < res[2]; ++k)
        for (int j = 1; j < res[1]; ++j)
            for (int i = 1; i < res[0]; ++i) {
                Real fraction = 0;
                for (int corner = 0; corner < 8; ++corner) {
                    const Vec3i cell(i - (corner & 1), j - ((corner >> 1) & 1), k - (corner >> 2));
                    fraction += cellLiquidFraction(state.liquidPhi[grid.cellIndex(cell)], h) / 8;
                }
                densities.nodes[grid.nodeIndex(i, j, k)] = atLeastMinimum(fraction);
            }

    return densities;
}

Eigen::Matrix<Real, 3, 6> rigidStreamFunction(const Vec3& relPosition) {
    const Real x = relPosition.x();
    const Real y = relPosition.y();
    const Real z = relPosition.z();

    Eigen::Matrix<Real, 3, 6> result;
    result << -0.5 * (y*y + z*z), 0.0, 0.0, 0.0, 0.0, -y,
              0.0, -0.5 * (z*z + x*x), 0.0, -z, 0.0, 0.0,
              0.0, 0.0, -0.5 * (x*x + y*y), 0.0, -x, 0.0;
    return result;
}

SolidMotion solidMotion(const FluidState& state, const std::vector<bool>& closedFaces) {
    const MacGrid& grid = state.grid;
    SolidMotion motion{
        VecX::Zero(grid.faceCount()), VecX::Zero(grid.edgeCount())};

    for (const RigidBody& body : state.rigidBodies) {
        Eigen::Matrix<Real, 6, 1> velocities;
        velocities << body.angularVelocity, body.velocity;

        const auto fixEdge = [&](int axis, const Vec3i& node) {
            const Vec3 position = grid.edgePosition(axis, node[0], node[1], node[2]);
            motion.psi[grid.edgeIndex(axis, node)] =
                rigidStreamFunction(position - body.centerOfMass).row(axis).dot(velocities);
        };

        for (int axis = 0; axis < 3; ++axis) {
            const int b = (axis + 1)%3;
            const int c = (axis + 2)%3;
            const Vec3i faceRes = grid.faceResolution(axis);

            for (int k = 0; k < faceRes[2]; ++k)
                for (int j = 0; j < faceRes[1]; ++j)
                    for (int i = 0; i < faceRes[0]; ++i) {
                        const Vec3 position = grid.facePosition(axis, i, j, k);
                        if (body.signedDistance(position) > bodyReachInCells * grid.cellSize())
                            continue;

                        const Vec3i node(i, j, k);
                        const Index faceIdx = grid.faceIndex(axis, node);
                        motion.faceVelocity[faceIdx] = body.velocityAt(position)[axis];
                        if (!closedFaces[faceIdx]) continue;

                        fixEdge(b, node);
                        fixEdge(b, node + Vec3i::Unit(c));
                        fixEdge(c, node);
                        fixEdge(c, node + Vec3i::Unit(b));
                    }
        }
    }

    return motion;
}

void StreamFunctionProjector::m_updateBasis(const MacGrid& grid,
                                           const std::vector<bool>& closedFaces) {
    m_closedFaces = closedFaces;
    m_Z = streamFunctionBasis(grid, closedFaces);
    m_curl = curl(grid);
    m_curlZ = m_curl * m_Z;
    m_divergenceZ = SparseMatrix(-nodeGradient(grid).transpose()) * m_Z;
    m_regularizerWeights = regularizerWeights(grid, m_Z);
}

ProjectionStats StreamFunctionProjector::project(FluidState& state, Real /*dt*/) {
    const MacGrid& grid = state.grid;
    const auto assemblyStart = std::chrono::steady_clock::now();

    const std::vector<bool> closedFaces = closedFaceMask(state);
    if (closedFaces != m_closedFaces) m_updateBasis(grid, closedFaces);
    if (m_Z.cols() == 0) return {};

    const Densities rho = liquidDensities(state);
    VecX faceWeights = VecX::Zero(grid.faceCount());
    for (Index face = 0; face < grid.faceCount(); face++)
        if (!closedFaces[face]) faceWeights[face] = rho.faces[face] / state.openFaceFractions[face];
    const VecX nodeWeights = rho.nodes.cwiseProduct(m_regularizerWeights);

    SparseMatrix weightedCurl = faceWeights.asDiagonal() * m_curlZ;
    SparseMatrix weightedDivergence = nodeWeights.asDiagonal() * m_divergenceZ;
    weightedCurl.prune(0.0);
    weightedDivergence.prune(0.0);
    SparseMatrix K = SparseMatrix(m_curlZ.transpose()) * weightedCurl +
                     SparseMatrix(m_divergenceZ.transpose()) * weightedDivergence;

    const SolidMotion solids = solidMotion(state, closedFaces);
    const VecX solidFlux = m_curl * solids.psi;
    const VecX coveredFlux = (1 - state.openFaceFractions.array()) * solids.faceVelocity.array();
    const VecX targetFlux = state.openFaceFractions.cwiseProduct(state.u) + coveredFlux - solidFlux;
    VecX rhs = m_curlZ.transpose() * faceWeights.cwiseProduct(targetFlux);

    if (state.psi.size() != grid.edgeCount()) state.psi = VecX::Zero(grid.edgeCount());
    VecX x = m_Z.transpose() * state.psi;

    const VecX diagonal = K.diagonal();
    std::vector<Eigen::Triplet<Real>> keepPrevious;
    for (Index unknown = 0; unknown < K.rows(); ++unknown) {
        if (diagonal[unknown] > 0) continue;
        keepPrevious.emplace_back(unknown, unknown, 1.0);
        rhs[unknown] = x[unknown];
    }
    SparseMatrix identityInAir(K.rows(), K.cols());
    identityInAir.setFromTriplets(keepPrevious.begin(), keepPrevious.end());
    K += identityInAir;

    ProjectionStats stats;
    stats.unknowns = K.rows() - static_cast<Index>(keepPrevious.size());
    stats.assemblySeconds = secondsSince(assemblyStart);

    const auto solveStart = std::chrono::steady_clock::now();
    const VecX residual = rhs - K * x;
    Eigen::ConjugateGradient<SparseMatrix, Eigen::Lower | Eigen::Upper, MicPreconditioner> solver;
    solver.setTolerance(m_solverTolerance);
    solver.setMaxIterations(m_maxIterations);
    solver.compute(K);
    x += solver.solve(residual);
    stats.iterations = solver.iterations();
    stats.solveSeconds = secondsSince(solveStart);

    if (solver.info() != Eigen::Success)
        std::cout << "WARNING : stream function solve stopped after " << stats.iterations
                  << " iterations without reaching the tolerance\n";

    const Real rhsNorm = rhs.norm();
    stats.residual = rhsNorm > 0 ? (K * x - rhs).norm() / rhsNorm : Real{0};

    const VecX liquidEdges = m_curlZ.transpose().cwiseAbs() * rho.faces.cwiseSign();
    for (Index unknown = 0; unknown < K.rows(); ++unknown)
        if (liquidEdges[unknown] == 0) x[unknown] = 0;
    state.psi = m_Z * x + solids.psi;
    const VecX flux = m_curl * state.psi;
    for (Index face = 0; face < grid.faceCount(); ++face)
        state.u[face] = closedFaces[face] ? solids.faceVelocity[face]
                                : (flux[face] - coveredFlux[face]) / state.openFaceFractions[face];

    const std::vector<bool> isSolid = state.solidMask();
    extrapolateVelocity(grid, state.liquidMask(isSolid), isSolid, state.u, m_extrapolationLayers);

    return stats;
}

}
