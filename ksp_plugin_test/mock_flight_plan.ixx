export module principia.ksp_plugin_test.mock_flight_plan;

import "gmock/gmock.h";

import principia.ksp_plugin.flight_plan;  // 🧙 For FlightPlan.

namespace principia {
namespace ksp_plugin {
namespace _flight_plan {
namespace internal {
export {

class MockFlightPlan : public FlightPlan {
 public:
  MOCK_METHOD(Instant, initial_time, (), (const, override));
  MOCK_METHOD(Instant, desired_final_time, (), (const, override));

  MOCK_METHOD(int, number_of_manœuvres, (), (const, override));
  MOCK_METHOD(NavigationManœuvre const&,
              GetManœuvre,
              (int index),
              (const, override));

  MOCK_METHOD(absl::Status,
              Insert,
              (NavigationManœuvre::Burn const& burn, int index),
              (override));
  MOCK_METHOD(absl::Status, Remove, (int index), (override));
  MOCK_METHOD(absl::Status,
              Replace,
              (NavigationManœuvre::Burn const& burn, int index),
              (override));

  MOCK_METHOD(absl::Status,
              SetDesiredFinalTime,
              (Instant const& final_time),
              (override));

  MOCK_METHOD(Ephemeris<Barycentric>::AdaptiveStepParameters const&,
              adaptive_step_parameters,
              (),
              (const, override));
  MOCK_METHOD(Ephemeris<Barycentric>::GeneralizedAdaptiveStepParameters const&,
              generalized_adaptive_step_parameters,
              (),
              (const, override));
  MOCK_METHOD(absl::Status,
              SetAdaptiveStepParameters,
              (Ephemeris<Barycentric>::AdaptiveStepParameters const&
                   adaptive_step_parameters,
               Ephemeris<Barycentric>::GeneralizedAdaptiveStepParameters const&
                   generalized_adaptive_step_parameters),
              (override));

  MOCK_METHOD(int, number_of_segments, (), (const, override));

  MOCK_METHOD(DiscreteTrajectorySegmentIterator<Barycentric>,
              GetSegment,
              (int index),
              (const, override));
};

}  // export
}  // namespace internal

export using internal::MockFlightPlan;

}  // namespace _flight_plan

namespace _mock_flight_plan = _flight_plan;

}  // namespace ksp_plugin

namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
