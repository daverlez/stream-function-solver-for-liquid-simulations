#pragma once

#include <Eigen/Geometry>
#include <core/common/types.hpp>

namespace sfs {

struct RigidBody {
    SignedDistance shape;
    Real density = 1;       // Relative to the liquid
    bool scripted = false;  // If true, the solver keeps the body's velocities as given.
    // Real mass = 1;       //this field is not needed, it is computed as volume * density
    Real radius = 0;
    std::vector<Vec3> contactPoints;

    Eigen::Matrix<Real, 3, 3> inertia = Eigen::Matrix<Real, 3, 3>::Identity(); //same as mass above

    Vec3 centerOfMass = Vec3::Zero();
    Eigen::Matrix<Real, 3, 3> rotation = Eigen::Matrix<Real, 3, 3>::Identity();
    Vec3 velocity = Vec3::Zero();
    Vec3 angularVelocity = Vec3::Zero();

    [[nodiscard]] Real signedDistance(const Vec3& p) const {
        return shape(rotation.transpose() * (p - centerOfMass));
    }

    [[nodiscard]] Vec3 velocityAt(const Vec3& p) const {
        return angularVelocity.cross(p - centerOfMass) + velocity;
    }
};

}