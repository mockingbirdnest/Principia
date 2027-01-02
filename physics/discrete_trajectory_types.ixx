export module principia.physics.discrete_trajectory:types;

import std;

import "absl/container/btree_set.h";
import "base/macros.hpp";  // 🧙 For forward declarations.

import principia.base.not_null;
import principia.geometry.instant;
import principia.geometry.space;
import principia.numerics.hermite3;
import principia.physics.degrees_of_freedom;
import principia.quantities.quantities;

// An internal header to avoid replicating data structures in multiple places.
// Doesn't export anything outside of its internal namespace.
namespace principia {
namespace physics {

FORWARD_DECLARE(export TEMPLATE(typename Frame) class,
                DiscreteTrajectorySegment,
                FROM(discrete_trajectory_segment),
                INTO(discrete_trajectory_types));

namespace _discrete_trajectory_types {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::numerics::_hermite3;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::quantities::_quantities;

export {

struct DownsamplingParameters {
  Length tolerance;

  friend bool operator==(DownsamplingParameters const&,
                         DownsamplingParameters const&) = default;

  template<typename Message>
  void WriteToMessage(not_null<Message*> message) const;
  template<typename Message>
  static DownsamplingParameters ReadFromMessage(Message const& message);
};

// The `error` is an upper bound on the interpolation error after `hermite3` has
// been appended to the timeline.
template<typename Frame>
struct Interpolation {
  Hermite3<Position<Frame>, Instant> hermite3;
  Length error;
};

template<typename Frame>
struct value_type {
  value_type(Instant const& time,
             DegreesOfFreedom<Frame> const& degrees_of_freedom);
  // Not for use by clients.
  value_type(Instant const& time,
             DegreesOfFreedom<Frame> const& degrees_of_freedom,
             std::unique_ptr<Interpolation<Frame>> interpolation);

  // The field ordering is chosen to minimize the size of `value_type`.  This
  // struct decomposes as `[time, degrees_of_freedom]` through structured
  // bindings (see `get` below).
  DegreesOfFreedom<Frame> degrees_of_freedom;
  Instant time;

  // The interpolation is not for use by clients and is hidden by the structured
  // bindings.  It is exclusively for use by `DiscreteTrajectorySegment`.  It is
  // appropriate for evalutions on the left-open, right-closed trajectory
  // interval that ends at `time`.  It is missing (set to `nullptr`) for the
  // first point of a segment.  A level of indirection is used to reduce the
  // size of `value_type` (which is stored in a B-tree).
  std::unique_ptr<Interpolation<Frame>> interpolation;

  template<std::size_t i, typename Self>
  constexpr auto&& get(this Self&& self);
};

struct Earlier {
  using is_transparent = void;

  Earlier() = default;

  template<typename Frame>
  bool operator()(value_type<Frame> const& left,
                  value_type<Frame> const& right) const;
  template<typename Frame>
  bool operator()(Instant const& left, value_type<Frame> const& right) const;
  template<typename Frame>
  bool operator()(value_type<Frame> const& left, Instant const& right) const;
};

template<typename Frame>
using Segments = std::list<DiscreteTrajectorySegment<Frame>>;

template<typename Frame>
using Timeline = absl::btree_set<value_type<Frame>, Earlier>;

}  // export
}  // namespace internal

export using internal::DownsamplingParameters;
export using internal::Interpolation;
export using internal::Segments;
export using internal::Timeline;

}  // namespace _discrete_trajectory_types
}  // namespace physics
}  // namespace principia

namespace std {

template<typename Frame>
struct tuple_size<
    principia::physics::_discrete_trajectory_types::internal::value_type<Frame>>
    : std::integral_constant<std::size_t, 2> {};

template<std::size_t i, typename Frame>
struct tuple_element<
    i,
    principia::physics::_discrete_trajectory_types::internal::value_type<Frame>>
    : tuple_element<i,
                    tuple<principia::geometry::_instant::Instant,
                          principia::physics::_degrees_of_freedom::
                              DegreesOfFreedom<Frame>>> {};

}  // namespace std

#include "physics/discrete_trajectory_types_body.hpp"
