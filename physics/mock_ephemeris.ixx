export module principia.physics.mock_ephemeris;

import std;

import "absl/status/status.h";
import "gmock/gmock.h";
import "testing_utilities/matchers.hpp";  // 🧙 For EXPECT_OK.

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.space;
import principia.integrators.integrators;
import principia.integrators.mock_integrators;
import principia.integrators.ordinary_differential_equations;
import principia.physics.body;
import principia.physics.continuous_trajectory;
import principia.physics.discrete_trajectory;
import principia.physics.ephemeris;
import principia.physics.massive_body;
import principia.quantities.named_quantities;

namespace principia {
namespace physics {
namespace _ephemeris {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::integrators::_integrators;
using namespace principia::integrators::_mock_integrators;
using namespace principia::integrators::_ordinary_differential_equations;
using namespace principia::physics::_continuous_trajectory;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_massive_body;
using namespace principia::quantities::_named_quantities;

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

}  // namespace _ephemeris

export namespace _mock_ephemeris = _ephemeris;

}  // namespace physics
}  // namespace principia
