#include "core/simulation.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "core/grid/sampling.hpp"

namespace sfs {
namespace {

constexpr Real contactMarginCells = 1.5;
constexpr Real contactReachCells = 0.25;
constexpr Real contactFriction = 0.5;
constexpr int contactIterations = 4;

using Matrix3 = Eigen::Matrix<Real, 3, 3>;

struct Contact {
    Vec3 point;
    Vec3 normal;
    Real gap;
};

Vec3 wallNormal(const SignedDistance& solid, const Vec3& p, Real h) {
    Vec3 n;
    for (int a = 0; a < 3; ++a) {
        const Vec3 d = 0.5 * h * Vec3::Unit(a);
        n[a] = solid(p + d) - solid(p - d);
    }
    return n;
}

std::vector<Contact> findContacts(const RigidBody& body, const SignedDistance& solid, Real h) {
    const Real margin = contactMarginCells * h;
    std::vector<Contact> contacts;
    const auto add = [&](const Vec3& point, const Vec3& normal, Real gap) {
        if (gap < contactReachCells * h && normal.squaredNorm() > 0)
            contacts.push_back({point, normal.normalized(), gap});
    };

    if (body.contactPoints.empty()) {
        const Vec3 normal = wallNormal(solid, body.centerOfMass, h);
        if (normal.squaredNorm() > 0)
            add(body.centerOfMass - body.radius * normal.normalized(), normal,
                solid(body.centerOfMass) - body.radius - margin);
    }
    for (const Vec3& local : body.contactPoints) {
        const Vec3 point = body.rotation * local + body.centerOfMass;
        add(point, wallNormal(solid, point, h), solid(point) - margin);
    }
    return contacts;
}

Real inverseMassAlong(const RigidBody& body, const Matrix3& inverseInertia, const Vec3& r,
                      const Vec3& direction) {
    return 1 / body.mass + direction.dot((inverseInertia * r.cross(direction)).cross(r));
}

void applyImpulse(RigidBody& body, const Matrix3& inverseInertia, const Vec3& r,
                  const Vec3& impulse) {
    body.velocity += impulse / body.mass;
    body.angularVelocity += inverseInertia * r.cross(impulse);
}

void collide(RigidBody& body, const Matrix3& inverseInertia, const Contact& contact) {
    const Vec3 r = contact.point - body.centerOfMass;
    const Real approach = body.velocityAt(contact.point).dot(contact.normal);
    if (approach >= 0) return;

    const Real normalImpulse = -approach / inverseMassAlong(body, inverseInertia, r, contact.normal);
    applyImpulse(body, inverseInertia, r, normalImpulse * contact.normal);

    const Vec3 velocity = body.velocityAt(contact.point);
    const Vec3 slip = velocity - velocity.dot(contact.normal) * contact.normal;
    const Real slipSpeed = slip.norm();
    if (slipSpeed == 0) return;

    const Vec3 direction = slip / slipSpeed;
    const Real frictionImpulse =
        std::min(slipSpeed / inverseMassAlong(body, inverseInertia, r, direction),
                 contactFriction * normalImpulse);
    applyImpulse(body, inverseInertia, r, -frictionImpulse * direction);
}

}

Simulation::Simulation(SimulationSettings settings, Scene scene)
    : m_settings(settings), m_scene(std::move(scene)) {
    reset();
}

void Simulation::step() {
    stepBy(computeTimeSetp());
}

void Simulation::advanceTo(Real targetTime) {
    const Real epsilon = 1e-12 * std::max(Real{1}, std::abs(targetTime));
    while (targetTime - m_time > epsilon) {
        const Real remaining = targetTime - m_time;
        const Real dt = computeTimeSetp();
        if (dt >= remaining) {
            stepBy(remaining);
            m_time = targetTime;
        } else {
            stepBy(2 * dt > remaining ? remaining / 2 : dt);
        }
    }
}

void Simulation::stepBy(Real dt) {
    if (m_surface) m_surface->update(m_state, dt);
    if (m_transport) m_transport->beforeProjection(m_state, dt);
    applyBodyForces(dt);
    if (m_projector) m_lastProjection = m_projector->project(m_state, dt);

    if (!m_state.rigidBodies.empty()) {
        moveBodies(dt);
        m_state.updateSolids();
    }
    if (m_transport) m_transport->afterProjection(m_state, dt);

    m_lastDt = dt;
    m_time += dt;
    ++m_stepCount;
}

void Simulation::reset() {
    m_state.allocate(m_scene.makeGrid());
    m_state.liquidPhi = sampleAtCells(m_state.grid, m_scene.liquid);
    // m_state.solidPhi = sampleAtNodes(m_state.grid, m_scene.solid); // --> this two lines are now executed in updateSolids()
    // m_state.openFaceFractions = computeOpenFaceFractions(m_state.grid, m_state.solidPhi);

    m_state.staticSolidPhi = sampleAtNodes(m_state.grid, m_scene.solid);
    m_state.rigidBodies = m_scene.bodies;
    for (RigidBody& body : m_state.rigidBodies) computeMassProperties(body);
    m_state.updateSolids();

    m_transport = makeTransport(m_settings.transport);
    m_surface = makeSurface(m_settings.transport);
    m_projector = makeProjector(m_settings.projector);

    if (m_transport) m_transport->initialize(m_state);

    m_time = 0;
    m_stepCount = 0;
    m_lastDt = 0;
    m_lastProjection = {};

}

void Simulation::setScene(Scene scene) {
    m_scene = std::move(scene);
    reset();
}

Real Simulation::computeTimeSetp() const {
    const Real h = m_state.grid.cellSize();
    // Accounting for speed gained from gravity during the step, from Bridson's book.
    Real fastest = m_state.u.cwiseAbs().maxCoeff();
    for (const RigidBody& body : m_state.rigidBodies)
        fastest = std::max(fastest,
                           body.velocity.norm() + body.angularVelocity.norm() * body.radius);
    const Real maxSpeed = fastest + std::sqrt(5 * h * m_settings.gravity.norm());

    if (maxSpeed <= 0) return m_settings.maxDt;
    return std::min(m_settings.maxDt, m_settings.cflNumber * h / maxSpeed);
}

void Simulation::applyBodyForces(Real dt) {
    for (int axis = 0; axis < 3; ++axis)
        m_state.u.segment(m_state.grid.faceOffset(axis), m_state.grid.faceCount(axis)).array() +=
            dt * m_settings.gravity[axis];

    if (bodiesAreFree()) {
        for (RigidBody& body : m_state.rigidBodies) {
            if (!body.scripted)
                body.velocity += dt * m_settings.gravity;
        }
    }
}

void Simulation::moveBodies(Real dt) {
    if (!bodiesAreFree()) return;

    const Real h = m_state.grid.cellSize();
    for (RigidBody& body : m_state.rigidBodies) {
        body.centerOfMass += dt * body.velocity;
        if (const Real a = body.angularVelocity.norm(); a > 0) {
            body.rotation = Eigen::AngleAxis<Real>(dt * a, body.angularVelocity / a)
                                .toRotationMatrix() * body.rotation;
            const Eigen::Quaternion<Real> q(body.rotation);
            body.rotation = q.normalized().toRotationMatrix();
        }

        const std::vector<Contact> contacts = findContacts(body, m_scene.solid, h);
        if (contacts.empty()) continue;

        const Contact& deepest = *std::min_element(
            contacts.begin(), contacts.end(),
            [](const Contact& a, const Contact& b) { return a.gap < b.gap; });
        if (deepest.gap < 0) body.centerOfMass -= deepest.gap * deepest.normal;

        if (body.scripted) {
            const Real approach = body.velocity.dot(deepest.normal);
            if (deepest.gap < 0 && approach < 0) body.velocity -= approach * deepest.normal;
            continue;
        }

        const Matrix3 inverseInertia =
            body.rotation * body.inertia.inverse() * body.rotation.transpose();
        for (int iteration = 0; iteration < contactIterations; ++iteration)
            for (const Contact& contact : contacts) collide(body, inverseInertia, contact);
    }
}

}
