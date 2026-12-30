export module principia.physics.mock_continuous_trajectory;

import std;

import "gmock/gmock.h";

namespace principia {
namespace physics {
namespace _continuous_trajectory {
namespace internal {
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

namespace _mock_continuous_trajectory = _continuous_trajectory;

}  // namespace physics
}  // namespace principia
