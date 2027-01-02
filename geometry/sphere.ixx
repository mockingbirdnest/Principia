export module principia.geometry.sphere;

import principia.base.algebra;
import principia.geometry.space;
import principia.quantities.quantities;

namespace principia {
namespace geometry {
namespace _sphere {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::geometry::_space;
using namespace principia::quantities::_quantities;

export {

template<typename Frame>
class Sphere {
 public:
  Sphere(Position<Frame> const& centre,
         Length const& radius);

  Position<Frame> const& centre() const;
  Length const& radius() const;
  Square<Length> const& radius²() const;

 private:
  Position<Frame> const centre_;
  Length const radius_;
  Square<Length> const radius²_;
};

}  // export
}  // namespace internal

export using internal::Sphere;

}  // namespace _sphere
}  // namespace geometry
}  // namespace principia

#include "geometry/sphere_body.hpp"
