export module principia.geometry.l∞_norm;

import std;

import principia.base.algebra;
import principia.base.for_all_of;
import principia.geometry.direct_sum;
import principia.geometry.grassmann;
import principia.numerics.elementary_functions;
import principia.quantities.concepts;

namespace principia {
namespace geometry {
namespace _l∞_norm {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::geometry::_direct_sum;
using namespace principia::geometry::_grassmann;
using namespace principia::quantities::_concepts;

export {

template<quantity Scalar>
Scalar L∞Norm(Scalar const& v);

template<quantity Scalar, typename Frame>
Scalar L∞Norm(Vector<Scalar, Frame> const& v);

template<affine... Scalar>
auto L∞Norm(DirectSum<Scalar...> const& v);

template<typename Scalar>
auto L∞Norm(std::vector<Scalar> const& v);

}  // export
}  // namespace internal

export using internal::L∞Norm;

}  // namespace _l∞_norm
}  // namespace geometry
}  // namespace principia

#include "geometry/l∞_norm_body.hpp"
