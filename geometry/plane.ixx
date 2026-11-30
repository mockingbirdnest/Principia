export module principia.geometry.plane;

import std;

import principia.geometry.grassmann;
import principia.geometry.r3_element;
import principia.quantities.concepts;

namespace principia {
namespace geometry {
namespace _plane {
namespace internal {

using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_r3_element;
using namespace principia::quantities::_concepts;

export {

// A subspace of codimension 1 which happens to be a subspace of dimension 2.
// No notion of orientation, neither "clockwise" nor "side of the the plane".
template<typename Frame>
class Plane {
 public:
  template<quantity Scalar>
  static Plane OrthogonalTo(Bivector<Scalar, Frame> const& binormal);

  template<quantity Scalar>
  static Plane OrthogonalTo(Vector<Scalar, Frame> const& normal);

  std::array<Bivector<double, Frame>, 2> UnitBinormals() const;
  std::array<Vector<double, Frame>, 2> UnitNormals() const;

 private:
  template<quantity Scalar>
  explicit Plane(R3Element<Scalar> const& r3_element);

  R3Element<double> unit_;

  template<quantity S, typename F>
  friend Vector<S, F> Projection(Bivector<S, F> const& bivector,
                                 Plane<F> const& plane);

  template<quantity S, typename F>
  friend Vector<S, F> Projection(Vector<S, F> const& vector,
                                 Plane<F> const& plane);
};

template<quantity Scalar, typename Frame>
Vector<Scalar, Frame> Projection(Bivector<Scalar, Frame> const& bivector,
                                 Plane<Frame> const& plane);

template<quantity Scalar, typename Frame>
Vector<Scalar, Frame> Projection(Vector<Scalar, Frame> const& vector,
                                 Plane<Frame> const& plane);

}  // export
}  // namespace internal

export using internal::Plane;
export using internal::Projection;

}  // namespace _plane
}  // namespace geometry
}  // namespace principia

#include "geometry/plane_body.hpp"
