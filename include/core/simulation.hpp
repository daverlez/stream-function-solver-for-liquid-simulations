#pragma once

#include "core/fluid_state.hpp"
#include "core/stages.hpp"
#include "core/common/types.hpp"
#include "core/scenes/scene.hpp"

namespace sfs {

struct SimulationSettings {
    Real maxDt = 1.0 / 60.0;                  // A step must not jump over a frame time.
    Real cflNumber = 1.0;                     // Courant-Friedrichs-Lewy number: |u| * dt / h.
                                              // It tells how many cells something moves in one step.
                                              // Used to compute the dt that respects it.
    Vec3 gravity = Vec3(0, -9.81, 0);   // Convention: y-up (polyscope's default)
    TransportType transport = TransportType::SemiLagrangian;
    ProjectorType projector = ProjectorType::Pressure;
};

class Simulation {
public:
    explicit Simulation(SimulationSettings settings = {}, Scene scene = makeDamBreakScene());

    void step();
    void reset();
    void setScene(Scene scene);

    /*
     * Steps until the simulated time is exactly targetTime, e.g. the time of the next frame. Each
     * step respects the usual time step limit; near the target the last step is shortened, and a
     * remainder between one and two steps is split into two equal steps to avoid a tiny last one.
     * Does nothing if targetTime is not ahead of the current time.
     */
    void advanceTo(Real targetTime);

    [[nodiscard]] Real time() const { return m_time; }
    [[nodiscard]] Index stepCount() const { return m_stepCount; }
    [[nodiscard]] Real lastDt() const { return m_lastDt; }

    [[nodiscard]] const SimulationSettings& settings() const { return m_settings; }
    [[nodiscard]] SimulationSettings& settings() { return m_settings; }

    [[nodiscard]] const FluidState& state() const { return m_state; }
    [[nodiscard]] bool isFinite() const { return m_state.u.allFinite(); }
    [[nodiscard]] const Scene& scene() const { return m_scene; }

    [[nodiscard]] const ProjectionStats& lastProjectionStats() const { return m_lastProjection; }

    /*
     * The largest divergence in a liquid cell right after the last projection. With rigid bodies,
     * the state at the end of a step does not tell: the solids have moved on since the velocity
     * was projected, so the faces they now cover or uncover seem to leak.
     */
    [[nodiscard]] Real divergenceAfterProjection() const { return m_divergenceAfterProjection; }

private:
    SimulationSettings m_settings;
    Scene m_scene;
    FluidState m_state;

    std::unique_ptr<VelocityTransport> m_transport;
    std::unique_ptr<LiquidSurface> m_surface;
    std::unique_ptr<Projector> m_projector;

    Real m_time = 0;
    Index m_stepCount = 0;
    Real m_lastDt = 0;
    ProjectionStats m_lastProjection;
    Real m_divergenceAfterProjection = 0;

    [[nodiscard]] Real computeTimeSetp() const;
    void stepBy(Real dt);
    void applyBodyForces(Real dt);

    /*
     * Moves the bodies by their velocities, then handles their contacts with each other and with
     * the static solids. A point of a body (its contact points, or the point of its bounding
     * sphere nearest the other solid) touches another body or a wall within 1.5 cells of it, so
     * that the projector always finds liquid between two solids that move apart. The deepest
     * touching point pushes the bodies back to that distance, shared by their inverse masses, and
     * each touching point where they move toward each other gets an inelastic collision with
     * Coulomb friction, applied to the velocities and the spins through the masses and inertias,
     * a few times over all points so that bodies resting on several of them stay put. Scripted
     * bodies weigh as if infinitely heavy against free ones; against walls they only stop moving
     * into them, so one at rest may overlap the static solids.
     */
    void moveBodies(Real dt);

    [[nodiscard]] bool bodiesAreFree() const {
        return m_settings.projector == ProjectorType::StreamFunction;
    }
};

}
