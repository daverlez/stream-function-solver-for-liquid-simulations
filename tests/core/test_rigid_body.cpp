#include <gtest/gtest.h>

#include "core/rigid_body.hpp"
#include "core/scenes/scene.hpp"

namespace sfs {
namespace {

RigidBody makeQuarterTurnedBox() {
    RigidBody body;
    body.shape = [](const Vec3& p) {
        return boxSignedDistance(p, Vec3(-1, -1, -1), Vec3(3, 1, 1));
    };
    body.centerOfMass = Vec3(5, 0, 0);
    body.rotation << 0, -1, 0,
                     1, 0, 0,
                     0, 0, 1;
    return body;
}

TEST(RigidBody, ShapeMovesAndTurnsWithTheBody) {
    const RigidBody body = makeQuarterTurnedBox();

    EXPECT_NEAR(body.signedDistance(Vec3(5, 0, 0)), -1, 1e-12);
    EXPECT_NEAR(body.signedDistance(Vec3(5, 3.5, 0)), 0.5, 1e-12);
    EXPECT_NEAR(body.signedDistance(Vec3(5, -2, 0)), 1, 1e-12);
    EXPECT_NEAR(body.signedDistance(Vec3(7, 0, 0)), 1, 1e-12);
}

TEST(RigidBody, VelocityIsInWorldAxesWhateverTheRotation) {
    RigidBody body = makeQuarterTurnedBox();
    body.velocity = Vec3(0.5, 0, 3);
    body.angularVelocity = Vec3(0, 0, 2);

    EXPECT_LT((body.velocityAt(body.centerOfMass) - Vec3(0.5, 0, 3)).norm(), 1e-12);
    EXPECT_LT((body.velocityAt(Vec3(6, 0, 0)) - Vec3(0.5, 2, 3)).norm(), 1e-12);
    EXPECT_LT((body.velocityAt(Vec3(5, 1, 0)) - Vec3(-1.5, 0, 3)).norm(), 1e-12);
}

}
}
