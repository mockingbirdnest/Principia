export module principia.physics.mock_ephemeris;

import std;

import "gmock/gmock.h";
import "testing_utilities/matchers.hpp";  // 🧙 For EXPECT_OK.

import principia.geometry.instant;
import principia.integrators.integrators;
import principia.integrators.mock_integrators;
import principia.physics.body;
import principia.physics.continuous_trajectory;
import principia.physics.discrete_trajectory;
import principia.physics.ephemeris;

namespace principia {
namespace physics {
namespace _ephemeris {
namespace internal {

using namespace principia::geometry::_instant;
using namespace principia::integrators::_integrators;
using namespace principia::integrators::_mock_integrators;
using namespace principia::physics::_continuous_trajectory;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_massive_body;

export {

template<typename Frame>
class MockEphemeris : public Ephemeris<Frame> {
 public:
  using typename Ephemeris<Frame>::AdaptiveStepParameters;
  using typename Ephemeris<Frame>::FixedStepParameters;
  using typename Ephemeris<Frame>::IntrinsicAcceleration;
  using typename Ephemeris<Frame>::IntrinsicAccelerations;
  using typename Ephemeris<Frame>::NewtonianMotionEquation;

  MockEphemeris()
      : Ephemeris<Frame>(
            MockFixedStepSizeIntegrator<NewtonianMotionEquation>::Get()) {}

  MOCK_METHOD(std::vector<not_null<MassiveBody const*>> const&,
              bodies,
              (),
              (const, override));
  MOCK_METHOD(not_null<ContinuousTrajectory<Frame> const*>,
              trajectory,
              (not_null<MassiveBody const*> body),
              (const, override));
  MOCK_METHOD(bool, empty, (), (const, override));
  MOCK_METHOD(Instant, t_min, (), (const, override));
  MOCK_METHOD(Instant, t_max, (), (const, override));
  MOCK_METHOD(FixedStepSizeIntegrator<NewtonianMotionEquation> const&,
              planetary_integrator,
              (),
              (const, override));

  MOCK_METHOD(absl::Status,
              Prolong,
              (Instant const& t, std::int64_t max_ephemeris_steps),
              (override));
  MOCK_METHOD(
      not_null<std::unique_ptr<
          typename Integrator<NewtonianMotionEquation>::Instance>>,
      NewInstance,
      (std::vector<not_null<DiscreteTrajectory<Frame>*>> const& trajectories,
       IntrinsicAccelerations const& intrinsic_accelerations,
       FixedStepParameters const& parameters),
      (override));
  MOCK_METHOD(absl::Status,
              FlowWithAdaptiveStep,
              (not_null<DiscreteTrajectory<Frame>*> trajectory,
               IntrinsicAcceleration intrinsic_acceleration,
               Instant const& t,
               AdaptiveStepParameters const& parameters,
               std::int64_t max_ephemeris_steps),
              (override));
  MOCK_METHOD(
      absl::Status,
      FlowWithFixedStep,
      (Instant const& t,
       typename Integrator<NewtonianMotionEquation>::Instance& instance),
      (override));

  MOCK_METHOD((Vector<Acceleration, Frame>),
              ComputeGravitationalAccelerationOnMasslessBody,
              (Position<Frame> const& position, Instant const& t),
              (const, override));

  MOCK_METHOD((Vector<Acceleration, Frame>),
              ComputeGravitationalAccelerationOnMasslessBody,
              (not_null<DiscreteTrajectory<Frame>*> trajectory,
               Instant const& t),
              (const, override));

  MOCK_METHOD((Vector<Acceleration, Frame>),
              ComputeGravitationalAccelerationOnMassiveBody,
              (not_null<MassiveBody const*> body,
               Instant const& t),
              (const, override));

  MOCK_METHOD(int,
              serialization_index_for_body,
              (not_null<MassiveBody const*> body),
              (const, override));
  MOCK_METHOD(not_null<MassiveBody const*>,
              body_for_serialization_index,
              (int serialization_index),
              (const, override));

  MOCK_METHOD(void,
              WriteToMessage,
              (not_null<serialization::Ephemeris*> message),
              (const, override));

  MOCK_METHOD(Instant, t_min_locked, (), (const, override));
};

}  // export
}  // namespace internal

export using internal::MockEphemeris;

ACTION_P(AppendToDiscreteTrajectories, degrees_of_freedom) {
  for (auto const& trajectory : arg0) {
    EXPECT_OK(trajectory->Append(arg2, degrees_of_freedom));
  }
}

ACTION_P2(AppendToDiscreteTrajectories, time, degrees_of_freedom) {
  for (auto const& trajectory : arg0) {
    EXPECT_OK(trajectory->Append(time, degrees_of_freedom));
  }
}

ACTION_P(AppendToDiscreteTrajectory, degrees_of_freedom) {
  EXPECT_OK(arg0->Append(arg2, degrees_of_freedom));
}

ACTION_P2(AppendToDiscreteTrajectory, time, degrees_of_freedom) {
  EXPECT_OK(arg0->Append(time, degrees_of_freedom));
}

ACTION_P3(AppendToDiscreteTrajectory, trajectory, time, degrees_of_freedom) {
  // The extra level of indirection is useful for tests that get a pointer to a
  // trajectory and squirrel it away using `SaveArg<N>`.
  EXPECT_OK((*trajectory)->Append(time, degrees_of_freedom));
}

ACTION_P(AppendPointsToDiscreteTrajectory, trajectory) {
  for (auto const& [time, degrees_of_freedom] : *trajectory) {
    EXPECT_OK(arg0->Append(time, degrees_of_freedom));
  }
}

}  // namespace _ephemeris

namespace _mock_ephemeris = _ephemeris;

}  // namespace physics
}  // namespace principia
