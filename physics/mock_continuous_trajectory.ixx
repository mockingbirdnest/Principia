export module principia.physics.mock_continuous_trajectory;

import std;

import "gmock/gmock.h";

import principia.geometry.instant;
import principia.geometry.space;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;

namespace principia {
namespace physics {
namespace _continuous_trajectory {
namespace internal {

using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::physics::_degrees_of_freedom;

export {

template<typename Frame>
class MockContinuousTrajectory : public ContinuousTrajectory<Frame> {
 public:
  MockContinuousTrajectory() : ContinuousTrajectory<Frame>() {}

  MOCK_METHOD(Position<Frame>,
              EvaluatePosition,
              (Instant const& time),
              (const, override));
  MOCK_METHOD(DegreesOfFreedom<Frame>,
              EvaluateDegreesOfFreedom,
              (Instant const& time),
              (const, override));
};

}  // export
}  // namespace internal

export using internal::MockContinuousTrajectory;

}  // namespace _continuous_trajectory

export namespace _mock_continuous_trajectory = _continuous_trajectory;

}  // namespace physics
}  // namespace principia
