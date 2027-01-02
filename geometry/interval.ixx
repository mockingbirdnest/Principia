export module principia.geometry.interval;

import std;

import "absl/log/check.h";
import "absl/log/log.h";

import principia.base.algebra;
import principia.base.multiprecision;
import principia.quantities.quantities;

namespace principia {
namespace geometry {
namespace _interval {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::quantities::_quantities;

export {

// Represents the interval [min, max]; T must be an ordered affine space.
template<typename T>
struct Interval {
  T min = T{} + Infinity<Difference<T>>;  // NOLINT(whitespace/braces)
  T max = T{} - Infinity<Difference<T>>;  // NOLINT(whitespace/braces)

  friend bool operator==(Interval const& left, Interval const& right) = default;
  friend bool operator!=(Interval const& left, Interval const& right) = default;

  // The Lebesgue measure of this interval.
  Difference<T> measure() const;

  // Returns true iff `measure` would return zero, but more efficiently.
  bool empty() const;

  // The midpoint of this interval; NaN if the interval is empty (min > max).
  T midpoint() const;

  // Extends this interval so that it contains x.
  void Include(T const& x);
};

// The intersection of `left` and `right`, which is also an interval.
template<typename T>
Interval<T> Intersection(Interval<T> const& left, Interval<T> const& right);

template<typename T>
std::ostream& operator<<(std::ostream& out, Interval<T> const& interval);

}  // export
}  // namespace internal

export using internal::Interval;
export using internal::Intersection;

}  // namespace _interval
}  // namespace geometry
}  // namespace principia

#include "geometry/interval_body.hpp"
