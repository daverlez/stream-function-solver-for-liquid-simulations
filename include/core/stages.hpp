#pragma once

#include <memory>

#include "core/projection/projector.hpp"
#include "core/surface/liquid_surface.hpp"
#include "core/transport/velocity_transport.hpp"

namespace sfs {

enum class TransportType { SemiLagrangian, Flip };
enum class ProjectorType { Pressure, StreamFunction };

/*
 * These functions turn the methods chosen in the settings into stage objects. A method without
 * an implementation yet returns nullptr.
 */

[[nodiscard]] std::unique_ptr<VelocityTransport> makeTransport(TransportType type);
[[nodiscard]] std::unique_ptr<LiquidSurface> makeSurface(TransportType type);
[[nodiscard]] std::unique_ptr<Projector> makeProjector(ProjectorType type);

}