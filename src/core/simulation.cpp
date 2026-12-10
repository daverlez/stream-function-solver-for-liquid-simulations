#include "core/simulation.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

#include "core/diagnostics.hpp"
#include "core/grid/sampling.hpp"

namespace sfs {
namespace {

constexpr Real contactMarginCells = 1.5;
constexpr Real contactReachCells = 0.25;
constexpr Real contactFriction = 0.5;
constexpr int contactIterations = 4;

using Matrix3 = Eigen::Matrix<Real, 3, 3>;

struct Contact {
    Index body;
    Index other;  // Negative for the static solids.
    Vec3 point;
    Vec3 normal;  // Out of the other solid, towards the body.
    Real gap;
};

template <class Distance>
Vec3 gradient(const Distance& distance, const Vec3& p, Real h) {
    Vec3 n;
    for (int a = 0; a < 3; ++a) {
        const Vec3 d = 0.5 * h * Vec3::Unit(a);
        n[a] = distance(p + d) - distance(p - d);
    }
    return n;
}

template <class Distance>
void addContacts(std::vector<Contact>& contacts, const std::vector<RigidBody>& bodies, Index body,
                 Index other, const Distance& distance, Real h) {
    const RigidBody& tested = bodies[body];
    const Real margin = contactMarginCells * h;
    const auto add = [&](const Vec3& point, const Vec3& normal, Real gap) {
        if (gap < contactReachCells * h && normal.squaredNorm() > 0)
            contacts.push_back({body, other, point, normal.normalized(), gap});
    };

    if (tested.contactPoints.empty()) {
        const Vec3 normal = gradient(distance, tested.centerOfMass, h);
        if (normal.squaredNorm() > 0)
            add(tested.centerOfMass - tested.radius * normal.normalized(), normal,
                distance(tested.centerOfMass) - tested.radius - margin);
    }
    for (const Vec3& local : tested.contactPoints) {
        const Vec3 point = tested.rotation * local + tested.centerOfMass;
        add(point, gradient(distance, point, h), distance(point) - margin);
    }
}

bool mayTouch(const RigidBody& a, const RigidBody& b, Real h) {
    if (a.scripted && b.scripted) return false;
    const Real reach = a.radius + b.radius + (contactMarginCells + contactReachCells) * h;
    return (a.centerOfMass - b.centerOfMass).squaredNorm() < reach * reach;
}

const Contact& deepest(std::vector<Contact>::const_iterator first,
                       std::vector<Contact>::const_iterator last) {
    return *std::min_element(first, last,
                             [](const Contact& a, const Contact& b) { return a.gap < b.gap; });
}

Real inverseMass(const RigidBody& body) {
    return body.scripted ? 0 : 1 / body.mass;
}

void separate(std::vector<RigidBody>& bodies, const Contact& contact) {
    if (contact.gap >= 0) return;
    RigidBody& body = bodies[contact.body];
    const Real bodyShare = inverseMass(body);
    const Real otherShare = contact.other < 0 ? 0 : inverseMass(bodies[contact.other]);
    if (bodyShare + otherShare == 0) return;

    const Vec3 push = -contact.gap * contact.normal / (bodyShare + otherShare);
    body.centerOfMass += bodyShare * push;
    if (contact.other >= 0) bodies[contact.other].centerOfMass -= otherShare * push;
}

Real inverseMassAlong(const RigidBody& body, const Matrix3& inverseInertia, const Vec3& point,
                      const Vec3& direction) {
    if (body.scripted) return 0;
    const Vec3 r = point - body.centerOfMass;
    return 1 / body.mass + direction.dot((inverseInertia * r.cross(direction)).cross(r));
}

void applyImpulse(RigidBody& body, const Matrix3& inverseInertia, const Vec3& point,
                  const Vec3& impulse) {
    if (body.scripted) return;
    body.velocity += impulse / body.mass;
    body.angularVelocity += inverseInertia * (point - body.centerOfMass).cross(impulse);
}

void collide(std::vector<RigidBody>& bodies, const std::vector<Matrix3>& inverseInertia,
             const Contact& contact) {
    RigidBody& body = bodies[contact.body];
    RigidBody* other = contact.other < 0 ? nullptr : &bodies[contact.other];
    const auto relativeVelocity = [&]() -> Vec3 {
        const Vec3 velocity = body.velocityAt(contact.point);
        return other ? Vec3(velocity - other->velocityAt(contact.point)) : velocity;
    };
    const auto inverseMassAlongBoth = [&](const Vec3& direction) {
        const Real k =
            inverseMassAlong(body, inverseInertia[contact.body], contact.point, direction);
        return other ? k + inverseMassAlong(*other, inverseInertia[contact.other], contact.point,
                                            direction)
                     : k;
    };
    const auto push = [&](const Vec3& impulse) {
        applyImpulse(body, inverseInertia[contact.body], contact.point, impulse);
        if (other) applyImpulse(*other, inverseInertia[contact.other], contact.point, -impulse);
    };

    const Real approach = relativeVelocity().dot(contact.normal);
    if (approach >= 0) return;

    const Real normalImpulse = -approach / inverseMassAlongBoth(contact.normal);
    push(normalImpulse * contact.normal);

    const Vec3 velocity = relativeVelocity();
    const Vec3 slip = velocity - velocity.dot(contact.normal) * contact.normal;
    const Real slipSpeed = slip.norm();
    if (slipSpeed == 0) return;

    const Vec3 direction = slip / slipSpeed;
    const Real frictionImpulse = std::min(slipSpeed / inverseMassAlongBoth(direction),
                                          contactFriction * normalImpulse);
    push(-frictionImpulse * direction);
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
    m_divergenceAfterProjection = maxLiquidDivergence(m_state);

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
    m_divergenceAfterProjection = 0;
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
    std::vector<RigidBody>& bodies = m_state.rigidBodies;
    const Index count = std::ssize(bodies);
    for (RigidBody& body : bodies) {
        body.centerOfMass += dt * body.velocity;
        if (const Real a = body.angularVelocity.norm(); a > 0) {
            body.rotation = Eigen::AngleAxis<Real>(dt * a, body.angularVelocity / a)
                                .toRotationMatrix() * body.rotation;
            const Eigen::Quaternion<Real> q(body.rotation);
            body.rotation = q.normalized().toRotationMatrix();
        }
    }

    const auto distanceTo = [&bodies](Index n) {
        return [&bodies, n](const Vec3& p) { return bodies[n].signedDistance(p); };
    };
    std::vector<Contact> contacts;
    for (Index a = 0; a < count; ++a)
        for (Index b = a + 1; b < count; ++b) {
            if (!mayTouch(bodies[a], bodies[b], h)) continue;
            const std::size_t first = contacts.size();
            addContacts(contacts, bodies, a, b, distanceTo(b), h);
            addContacts(contacts, bodies, b, a, distanceTo(a), h);
            if (contacts.size() > first)
                separate(bodies, deepest(contacts.begin() + first, contacts.end()));
        }

    for (Index n = 0; n < count; ++n) {
        const std::size_t first = contacts.size();
        addContacts(contacts, bodies, n, -1, m_scene.solid, h);
        if (contacts.size() == first) continue;

        const Contact& wall = deepest(contacts.begin() + first, contacts.end());
        RigidBody& body = bodies[n];
        if (body.scripted) {
            const Real approach = body.velocity.dot(wall.normal);
            if (wall.gap < 0 && approach < 0) {
                body.centerOfMass -= wall.gap * wall.normal;
                body.velocity -= approach * wall.normal;
            }
            contacts.resize(first);
            continue;
        }
        separate(bodies, wall);
    }

    std::vector<Matrix3> inverseInertia;
    inverseInertia.reserve(count);
    for (const RigidBody& body : bodies)
        inverseInertia.push_back(body.rotation * body.inertia.inverse() *
                                 body.rotation.transpose());
    for (int iteration = 0; iteration < contactIterations; ++iteration)
        for (const Contact& contact : contacts) collide(bodies, inverseInertia, contact);
}

}
