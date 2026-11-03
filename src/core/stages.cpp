#include "core/stages.hpp"
#include <core/transport/semi_lagrangian.hpp>
namespace sfs {

std::unique_ptr<VelocityTransport> makeTransport(TransportType type) {
    switch (type) {
        case TransportType::SemiLagrangian:
            return std::make_unique<SemiLagrangian>();
        case TransportType::Flip:
            return nullptr; // TODO
    }
    return nullptr;
}

std::unique_ptr<LiquidSurface> makeSurface(TransportType type) {
    switch (type) {
        case TransportType::SemiLagrangian:
            return nullptr; // TODO
        case TransportType::Flip:
            return nullptr; // TODO
    }
    return nullptr;
}

std::unique_ptr<Projector> makeProjector(ProjectorType type) {
    switch (type) {
        case ProjectorType::Pressure:
            return nullptr; // TODO
        case ProjectorType::StreamFunction:
            return nullptr; // TODO
    }
    return nullptr;
}

}