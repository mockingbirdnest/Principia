export module principia.ksp_plugin.mock_vessel;

import std;

import "base/macros.hpp";  // 🧙 For PRINCIPIA_COMPILER_MSVC.
import "gmock/gmock.h";
import "serialization/ksp_plugin.pb.h";

import principia.base.not_null;
import principia.geometry.instant;
import principia.ksp_plugin.celestial;
import principia.ksp_plugin.flight_plan;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.pile_up;
import principia.ksp_plugin.vessel;
import principia.physics.discrete_trajectory;
import principia.physics.ephemeris;
import principia.physics.massless_body;
import principia.quantities.quantities;

namespace principia {
namespace ksp_plugin {
namespace _mock_vessel {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::ksp_plugin::_celestial;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_flight_plan;
using namespace principia::ksp_plugin::_pile_up;
using namespace principia::ksp_plugin::_vessel;
using namespace principia::physics::_discrete_trajectory_segment_iterator;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_massless_body;
using namespace principia::quantities::_quantities;

export {

class
#if PRINCIPIA_COMPILER_MSVC && (_MSC_FULL_VER == 195'336'930 || \
                                _MSC_FULL_VER == 195'337'101)
      __declspec(empty_bases)
#endif
      MockVessel : public Vessel {
 public:
  MockVessel() = default;

  MOCK_METHOD(not_null<MasslessBody const*>, body, (), (const, override));

  MOCK_METHOD(not_null<Celestial const*>, parent, (), (const, override));
  MOCK_METHOD(void,
              set_parent,
              (not_null<Celestial const*> parent),
              (override));

  MOCK_METHOD(DiscreteTrajectorySegmentIterator<Barycentric>,
              psychohistory,
              (),
              (const, override));
  MOCK_METHOD(DiscreteTrajectorySegmentIterator<Barycentric>,
              prediction,
              (),
              (const, override));

  MOCK_METHOD(FlightPlan&, flight_plan, (), (const, override));
  MOCK_METHOD(bool, has_flight_plan, (), (const, override));

  MOCK_METHOD(void,
              CreateFlightPlan,
              (Instant const& final_time,
               Mass const& initial_mass,
               Ephemeris<Barycentric>::AdaptiveStepParameters const&
                   flight_plan_adaptive_step_parameters,
               Ephemeris<Barycentric>::GeneralizedAdaptiveStepParameters const&
                   flight_plan_generalized_adaptive_step_parameters),
              (override));

  MOCK_METHOD(void, DeleteFlightPlan, (), (override));

  MOCK_METHOD(void,
              WriteToMessage,
              (not_null<serialization::Vessel*> message,
               PileUp::SerializationIndexForPileUp const&
                   serialization_index_for_pile_up),
              (const, override));
};

}  // export
}  // namespace internal

export using internal::MockVessel;

}  // namespace _mock_vessel
}  // namespace ksp_plugin
}  // namespace principia
