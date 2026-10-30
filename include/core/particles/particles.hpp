#pragma once

#include <vector>

#include "core/common/types.hpp"

namespace sfs {

struct Particles {
    std::vector<Vec3> positions;
    std::vector<Vec3> velocities;

    [[nodiscard]] std::size_t size() const { return positions.size(); }

    void clear() {
        positions.clear();
        velocities.clear();
    }
};

}