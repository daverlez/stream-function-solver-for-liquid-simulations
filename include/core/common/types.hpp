#pragma once

#include <Eigen/Core>
#include <Eigen/SparseCore>
#include <functional>

namespace sfs {

using Real = double;
using Index = Eigen::Index;

using Vec2 = Eigen::Matrix<Real, 2, 1>;
using Vec3 = Eigen::Matrix<Real, 3, 1>;
using VecX = Eigen::Matrix<Real, Eigen::Dynamic, 1>;

using Vec2i = Eigen::Vector2i;
using Vec3i = Eigen::Vector3i;

using SparseMatrix = Eigen::SparseMatrix<Real>;

using SignedDistance = std::function<Real(const Vec3&)>;
}
