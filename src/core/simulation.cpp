#include "core/simulation.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

#include "core/grid/sampling.hpp"

namespace sfs {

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
    const Real margin = 1.5 * h;

    const auto wallNormal = [&](const Vec3& p) {
        Vec3 n;
        for (int a = 0; a < 3; ++a) {
            const Vec3 d = 0.5 * h * Vec3::Unit(a);
            n[a] = m_scene.solid(p + d) - m_scene.solid(p - d);
        }
        return n;
    };

    for (RigidBody& body : m_state.rigidBodies) {
        body.centerOfMass += dt * body.velocity;
        if (const Real a = body.angularVelocity.norm(); a > 0) {
            body.rotation = Eigen::AngleAxis<Real>(dt * a, body.angularVelocity / a)
                                .toRotationMatrix() * body.rotation;

            //make rotation orthonormal
            const Eigen::Quaternion<Real> q(body.rotation);
            body.rotation = q.normalized().toRotationMatrix();
        }

        Real deepest = 0;
        Vec3 contact = body.centerOfMass;
        if (body.contactPoints.empty()) {
            deepest = std::min(Real{0}, m_scene.solid(body.centerOfMass) - body.radius - margin);
        } else {
            for (const Vec3& local : body.contactPoints) {
                const Vec3 p = body.rotation * local + body.centerOfMass;
                const Real gap = m_scene.solid(p) - margin;
                if (gap < deepest) {
                    deepest = gap;
                    contact = p;
                }
            }
        }
        if (deepest >= 0) continue;

        Vec3 n = wallNormal(contact);
        if (n.squaredNorm() == 0) continue;
        n.normalize();
        body.centerOfMass -= deepest * n;
        if (const Real vn = body.velocity.dot(n); vn < 0) body.velocity -= vn * n;
    }
}

}
