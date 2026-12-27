export module principia.testing_utilities.discrete_trajectory_factories;

import std;

import "absl/log/check.h";
import "absl/status/status.h";
import "base/status_utilities.hpp";  // 🧙 For CHECK_OK.

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory;
import principia.physics.discrete_trajectory_segment;
import principia.physics.discrete_trajectory_segment_iterator;
import principia.physics.discrete_trajectory_types;
import principia.quantities.named_quantities;
import principia.quantities.numbers;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace testing_utilities {
namespace _discrete_trajectory_factories {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_discrete_trajectory_segment;
using namespace principia::physics::_discrete_trajectory_types;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

// A helper class to avoid having to declare friendship for all the individual
// functions in this file.
template<typename Frame>
class DiscreteTrajectoryFactoriesFriend {
 public:
  static absl::Status Append(Instant const& t,
                             DegreesOfFreedom<Frame> const& degrees_of_freedom,
                             DiscreteTrajectorySegment<Frame>& segment);
};

// A motionless trajectory at the given position.
template<typename Frame>
Timeline<Frame>
NewMotionlessTrajectoryTimeline(Position<Frame> const& position,
                                Time const& Δt,
                                Instant const& t1,
                                Instant const& t2);

// A linear trajectory with constant velocity, going through
// `degrees_of_freedom.position()` at t = t0.  The first point is at time `t1`,
// the last point at a time < `t2`.
template<typename Frame>
Timeline<Frame>
NewLinearTrajectoryTimeline(DegreesOfFreedom<Frame> const& degrees_of_freedom,
                            Time const& Δt,
                            Instant const& t0,
                            Instant const& t1,
                            Instant const& t2);
// Same as above, going through `degrees_of_freedom.position()` at t = t1.
template<typename Frame>
Timeline<Frame>
NewLinearTrajectoryTimeline(DegreesOfFreedom<Frame> const& degrees_of_freedom,
                            Time const& Δt,
                            Instant const& t1,
                            Instant const& t2);
// Same as above, going through the origin at t = t1.
template<typename Frame>
Timeline<Frame>
NewLinearTrajectoryTimeline(Velocity<Frame> const& v,
                            Time const& Δt,
                            Instant const& t1,
                            Instant const& t2);

// A trajectory with a uniform acceleration, having the specified
// `degrees_of_freedom` at t = 0.  The first point is at time `t1`, the last
// point at a time < `t2`.
template<typename Frame>
Timeline<Frame> NewAcceleratedTrajectoryTimeline(
    DegreesOfFreedom<Frame> const& degrees_of_freedom,
    Vector<Acceleration, Frame> const& acceleration,
    Time const& Δt,
    Instant const& t1,
    Instant const& t2);

// A circular trajectory in the plane XY, centred at the origin.  The first
// point is at time `t1`, the last point at a time < `t2`.
template<typename Frame>
Timeline<Frame>
NewCircularTrajectoryTimeline(AngularFrequency const& ω,
                              Length const& r,
                              Time const& Δt,
                              Instant const& t1,
                              Instant const& t2);
template<typename Frame>
Timeline<Frame>
NewCircularTrajectoryTimeline(Time const& period,
                              Length const& r,
                              Time const& Δt,
                              Instant const& t1,
                              Instant const& t2);

template<typename Frame>
void AppendTrajectoryTimeline(Timeline<Frame> const& from,
                              DiscreteTrajectorySegment<Frame>& to);

template<typename Frame>
void AppendTrajectoryTimeline(Timeline<Frame> const& from,
                              DiscreteTrajectory<Frame>& to);

template<typename Frame>
void AppendTrajectoryTimeline(
    Timeline<Frame> const& from,
    std::function<void(
        Instant const& time,
        DegreesOfFreedom<Frame> const& degrees_of_freedom)> const& append_to);

}  // export
}  // namespace internal

export using internal::AppendTrajectoryTimeline;
export using internal::NewAcceleratedTrajectoryTimeline;
export using internal::NewCircularTrajectoryTimeline;
export using internal::NewLinearTrajectoryTimeline;
export using internal::NewMotionlessTrajectoryTimeline;

}  // namespace _discrete_trajectory_factories
}  // namespace testing_utilities
}  // namespace principia

#include "testing_utilities/discrete_trajectory_factories_body.hpp"
