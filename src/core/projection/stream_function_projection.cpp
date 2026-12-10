#include <algorithm>
#include <chrono>
#include <iostream>
#include <cmath>
#include <iterator>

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

SparseMatrix freeVelocities(const std::vector<RigidBody>& bodies) {
    std::vector<Eigen::Triplet<Real>> triplets;
    Index column = 0;
    for (Index i = 0; i < std::ssize(bodies); ++i)
        if (!bodies[i].scripted)
            for (int j = 0; j < 6; ++j) triplets.emplace_back(6 * i + j, column++, 1.0);
    SparseMatrix results(6 * std::ssize(bodies), column);
    results.setFromTriplets(triplets.begin(), triplets.end());
    return results;
}

SparseMatrix bodyMass(const FluidState& state, const SparseMatrix& faceVelocity,
                        const std::vector<bool>& closedFaces) {
    VecX covered(state.grid.faceCount());
    for (Index face = 0; face < state.grid.faceCount(); ++face)
        covered[face] = closedFaces[face] ? 1 : 1 - state.openFaceFractions[face];

    VecX sqrtDensity(6 * std::ssize(state.rigidBodies));
    for (Index n = 0; n < std::ssize(state.rigidBodies); ++n)
        sqrtDensity.segment<6>(6 * n).setConstant(std::sqrt(state.rigidBodies[n].density));

    const SparseMatrix scaled = faceVelocity * sqrtDensity.asDiagonal();
    return SparseMatrix(scaled.transpose()) * (covered.asDiagonal() * scaled);
}

SparseMatrix withBodies(const SparseMatrix& K, const SparseMatrix& coupling,
                        const SparseMatrix& bodies) {
    const Index edges = K.rows();
    std::vector<Eigen::Triplet<Real>> triplets;
    triplets.reserve(K.nonZeros() + 2 * coupling.nonZeros() + bodies.nonZeros());

    for (Index column = 0; column < K.outerSize(); ++column)
        for (SparseMatrix::InnerIterator it(K, column); it; ++it)
            triplets.emplace_back(it.row(), it.col(), it.value());
    for (Index column = 0; column < coupling.outerSize(); ++column)
        for (SparseMatrix::InnerIterator it(coupling, column); it; ++it) {
            triplets.emplace_back(it.row(), edges + it.col(), it.value());
            triplets.emplace_back(edges + it.col(), it.row(), it.value());
        }
    for (Index column = 0; column < bodies.outerSize(); ++column)
        for (SparseMatrix::InnerIterator it(bodies, column); it; ++it)
            triplets.emplace_back(edges + it.row(), edges + it.col(), it.value());

    SparseMatrix result(edges + bodies.rows(), edges + bodies.cols());
    result.setFromTriplets(triplets.begin(), triplets.end());
    return result;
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

VecX bodyVelocities(const FluidState& state) {
    const Index bodies = std::ssize(state.rigidBodies);
    VecX velocities(6 * bodies);
    for (Index i = 0; i < bodies; ++i)
        velocities.segment<6>(6 * i) << state.rigidBodies[i].angularVelocity,
                                             state.rigidBodies[i].velocity;
    return velocities;
}

void setBodyVelocities(FluidState& state, const VecX& velocities) {
    for (Index n = 0; n < std::ssize(state.rigidBodies); ++n) {
        state.rigidBodies[n].angularVelocity = velocities.segment<3>(6 * n);
        state.rigidBodies[n].velocity = velocities.segment<3>(6 * n + 3);
    }
}

SolidMotion solidMotion(const FluidState& state, const std::vector<bool>& closedFaces) {
    const MacGrid& grid = state.grid;
    const std::vector<RigidBody>& bodies = state.rigidBodies;
    const Index count = std::ssize(bodies);
    SolidMotion motion {
        SparseMatrix(grid.faceCount(), 6 * count),
        SparseMatrix(grid.edgeCount(), 6 * count)
    };
    if (count == 0) return motion;

    std::vector<Eigen::Triplet<Real>> faceTriplets;
    std::vector<Eigen::Triplet<Real>> edgeTriplets;
    std::vector<bool> fixedEdges(grid.edgeCount(), false);

    const auto fixEdge = [&](Index n, int axis, const Vec3i& node) {
        const Index edge = grid.edgeIndex(axis, node);
        if (fixedEdges[edge]) return;
        fixedEdges[edge] = true;
        const Vec3 position = grid.edgePosition(axis, node[0], node[1], node[2]);
        const Eigen::Matrix<Real, 3, 6> matrix =
            rigidStreamFunction(position - bodies[n].centerOfMass);
        for (int column = 0; column < 6; ++column)
            edgeTriplets.emplace_back(edge, 6 * n + column, matrix(axis, column));
    };

    for (int axis = 0; axis < 3; ++axis) {
        const int b = (axis + 1)%3;
        const int c = (axis + 2)%3;
        const Vec3i faceRes = grid.faceResolution(axis);

        for (int k = 0; k < faceRes[2]; ++k)
            for (int j = 0; j < faceRes[1]; ++j)
                for (int i = 0; i < faceRes[0]; ++i) {
                    const Vec3 position = grid.facePosition(axis, i, j, k);
                    Index nearest = -1;
                    Real nearestDistance = bodyReachInCells * grid.cellSize();
                    for (Index n = 0; n < count; ++n)
                        if (const Real d = bodies[n].signedDistance(position);
                            d <= nearestDistance) {
                            nearest = n;
                            nearestDistance = d;
                        }
                    if (nearest < 0) continue;

                    const Vec3i node(i, j, k);
                    const Index faceIdx = grid.faceIndex(axis, node);
                    const Vec3 relPosition = position - bodies[nearest].centerOfMass;
                    faceTriplets.emplace_back(faceIdx, 6 * nearest + b, relPosition[c]);
                    faceTriplets.emplace_back(faceIdx, 6 * nearest + c, -relPosition[b]);
                    faceTriplets.emplace_back(faceIdx, 6 * nearest + 3 + axis, 1);
                    if (!closedFaces[faceIdx]) continue;

                    fixEdge(nearest, b, node);
                    fixEdge(nearest, b, node + Vec3i::Unit(c));
                    fixEdge(nearest, c, node);
                    fixEdge(nearest, c, node + Vec3i::Unit(b));
                }
    }

    motion.faceVelocity.setFromTriplets(faceTriplets.begin(), faceTriplets.end());
    motion.psi.setFromTriplets(edgeTriplets.begin(), edgeTriplets.end());
    return motion;
}

void StreamFunctionProjector::m_updateBasis(const MacGrid& grid,
                                           const std::vector<bool>& closedFaces) {
    m_closedFaces = closedFaces;
    m_Z = streamFunctionBasis(grid, closedFaces);

    if (m_curl.rows() != grid.faceCount())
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

    const VecX& open = state.openFaceFractions;
    const VecX covered = VecX::Ones(grid.faceCount()) - open;
    const SolidMotion solids = solidMotion(state, closedFaces);
    const SparseMatrix bodyFlux =
        m_curl * solids.psi - SparseMatrix(covered.asDiagonal() * solids.faceVelocity);
    VecX velocities = bodyVelocities(state);
    const VecX targetFlux = open.cwiseProduct(state.u) - bodyFlux * velocities;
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

    const Index edgeUnknowns = K.rows();
    const SparseMatrix free = freeVelocities(state.rigidBodies);
    const SparseMatrix freeFlux = bodyFlux * free;
    const SparseMatrix weightedFreeFlux = faceWeights.asDiagonal() * freeFlux;
    const SparseMatrix freeMass =
        SparseMatrix(free.transpose()) * bodyMass(state, solids.faceVelocity, closedFaces) * free;
    K = withBodies(K, SparseMatrix(m_curlZ.transpose()) * weightedFreeFlux,
                    SparseMatrix(freeFlux.transpose()) * weightedFreeFlux + freeMass);
    rhs.conservativeResize(K.rows());
    rhs.tail(free.cols()) = freeFlux.transpose() * faceWeights.cwiseProduct(targetFlux);
    x.conservativeResize(K.rows());
    x.tail(free.cols()).setZero();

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
    for (Index unknown = 0; unknown < edgeUnknowns; ++unknown)
        if (liquidEdges[unknown] == 0) x[unknown] = 0;
    velocities += free * x.tail(free.cols());
    setBodyVelocities(state, velocities);

    const VecX faceVelocity = solids.faceVelocity * velocities;
    state.psi = m_Z * x.head(edgeUnknowns) + solids.psi * velocities;
    const VecX flux = m_curl * state.psi;
    for (Index face = 0; face < grid.faceCount(); ++face)
        state.u[face] = closedFaces[face] ? faceVelocity[face]
            : (flux[face] - covered[face] * faceVelocity[face]) / open[face];

    const std::vector<bool> isSolid = state.solidMask();
    extrapolateVelocity(grid, state.liquidMask(isSolid), isSolid, state.u, m_extrapolationLayers);

    return stats;
}

}
