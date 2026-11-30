export module principia.geometry.rp2_point;

import std;

import principia.base.algebra;
import principia.numerics.double_precision;
import principia.numerics.fma;
import principia.quantities.quantities;

namespace principia {
namespace geometry {
namespace _rp2_point {
namespace internal {
export {

// An `RP2Point` is an element of ℝP², the real projective plane.  `Scalar`
// must be a 1-dimensional vector space over ℝ, typically represented by
// `Quantity` or `double`.
template<typename Scalar, typename Frame>
class RP2Point {
 public:
  // Constructs a point from a set of homogeneous coordinates.  This class
  // handles zeros properly and returns infinities of the correct sign.
  explicit RP2Point(Scalar const& x, Scalar const& y, double z);

  // Returns true if and only if the point is at infinity.
  bool is_at_infinity() const;

  // Returns the Euclidean (inhomogeneous) coordinates of the point.  May be
  // (simultaneously) infinities.  The sign of infinities and zeroes is in the
  // proper quadrant.
  Scalar x() const;
  Scalar y() const;

 private:
  Scalar x_;
  Scalar y_;
  double z_;

  template<typename S, typename F>
  friend bool operator==(RP2Point<S, F> const& left,
                         RP2Point<S, F> const& right);
  template<typename S, typename F>
  friend bool operator!=(RP2Point<S, F> const& left,
                         RP2Point<S, F> const& right);
  template<typename S, typename F>
  friend std::string DebugString(RP2Point<S, F> const& rp2_point);
};

// A line formed of RP2Points.
template<typename Scalar, typename Frame>
using RP2Line = std::vector<RP2Point<Scalar, Frame>>;

// A list of disjoint lines.
template<typename Scalar, typename Frame>
using RP2Lines = std::vector<RP2Line<Scalar, Frame>>;

// These operators are implemented using exact multiplication and define a
// proper equivalence.
template<typename Scalar, typename Frame>
bool operator==(RP2Point<Scalar, Frame> const& left,
                RP2Point<Scalar, Frame> const& right);
template<typename Scalar, typename Frame>
bool operator!=(RP2Point<Scalar, Frame> const& left,
                RP2Point<Scalar, Frame> const& right);

template<typename Scalar, typename Frame>
std::string DebugString(RP2Point<Scalar, Frame> const& rp2_point);

template<typename Scalar, typename Frame>
std::ostream& operator<<(std::ostream& os,
                         RP2Point<Scalar, Frame> const& rp2_point);

}  // export
}  // namespace internal

export using internal::RP2Line;
export using internal::RP2Lines;
export using internal::RP2Point;

}  // namespace _rp2_point
}  // namespace geometry
}  // namespace principia

#include "geometry/rp2_point_body.hpp"
