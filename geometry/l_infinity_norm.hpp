#pragma once

#include <vector>

#include "base/algebra.hpp"
#include "geometry/direct_sum.hpp"
#include "geometry/grassmann.hpp"
#include "quantities/concepts.hpp"

namespace principia {
namespace geometry {
namespace _l_infinity_norm {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::geometry::_direct_sum;
using namespace principia::geometry::_grassmann;
using namespace principia::quantities::_concepts;

template<quantity Scalar>
Scalar LInfinityNorm(Scalar const& v);

template<quantity Scalar, typename Frame>
Scalar LInfinityNorm(Vector<Scalar, Frame> const& v);

template<affine... Scalar>
auto LInfinityNorm(DirectSum<Scalar...> const& v);

template<typename Scalar>
auto LInfinityNorm(std::vector<Scalar> const& v);

}  // namespace internal

using internal::LInfinityNorm;

}  // namespace _l_infinity_norm
}  // namespace geometry
}  // namespace principia

#include "geometry/l_infinity_norm_body.hpp"
