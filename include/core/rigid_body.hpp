#pragma once

#include <Eigen/Geometry>
#include <vector>

#include <core/common/types.hpp>

namespace sfs {

struct RigidBody {
    SignedDistance shape;
    Real density = 1;       // Relative to the liquid
    bool scripted = false;  // If true, the solver keeps the body's velocities as given.
    Real radius = 0;
    std::vector<Vec3> contactPoints;

    Real mass = 1;
    Eigen::Matrix<Real, 3, 3> inertia = Eigen::Matrix<Real, 3, 3>::Identity();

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

/*
 * Sets the mass (density times volume, relative to the liquid) and the inertia about the center of
 * mass, in the body frame, by sampling the shape on samples^3 points within its radius. Only the
 * contacts use them: the projector takes a body's mass from the faces it covers. Bodies without a
 * radius keep their values.
 */
void computeMassProperties(RigidBody& body, int samples = 48);

}
