#include "core/stages.hpp"
#include <core/transport/semi_lagrangian.hpp>
#include <core/transport/flip.hpp>
#include <core/projection/pressure_projector.hpp>
#include <core/projection/stream_function_projector.hpp>
#include <core/surface/semi_lagr_surf.hpp>
#include <core/surface/particle_surf.hpp>
namespace sfs {

std::unique_ptr<VelocityTransport> makeTransport(TransportType type) {
    switch (type) {
        case TransportType::SemiLagrangian:
            return std::make_unique<SemiLagrangian>();
        case TransportType::Flip:
            return std::make_unique<Flip>();
    }
    return nullptr;
}

std::unique_ptr<LiquidSurface> makeSurface(TransportType type) {
    switch (type) {
        case TransportType::SemiLagrangian:
            return std::make_unique<SemiLagrSurface>(); 
        case TransportType::Flip:
            return std::make_unique<ParticleSurface>(); 
    }
    return nullptr;
}

std::unique_ptr<Projector> makeProjector(ProjectorType type) {
    switch (type) {
        case ProjectorType::Pressure:
            return std::make_unique<PressureProjector>();
        case ProjectorType::StreamFunction:
            return std::make_unique<StreamFunctionProjector>();
    }
    return nullptr;
}

}