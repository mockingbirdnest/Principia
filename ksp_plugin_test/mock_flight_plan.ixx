export module principia.ksp_plugin_test.mock_flight_plan;

import "absl/status/status.h";
import "base/macros.hpp";  // 🧙 For PRINCIPIA_COMPILER_MSVC.
import "gmock/gmock.h";

import principia.geometry.instant;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.flight_plan;  // 🧙 For FlightPlan.
import principia.physics.discrete_trajectory;
import principia.physics.ephemeris;

namespace principia {
namespace ksp_plugin {
namespace _flight_plan {
namespace internal {

using namespace principia::geometry::_instant;
using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_discrete_trajectory_segment_iterator;
using namespace principia::physics::_ephemeris;

export {

class
#if PRINCIPIA_COMPILER_MSVC && (_MSC_FULL_VER == 195'336'930)
      __declspec(empty_bases)
#endif
      MockFlightPlan : public FlightPlan {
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

export namespace _mock_flight_plan = _flight_plan;

}  // namespace ksp_plugin

export namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
