#pragma once

#include "geometry/l_infinity_norm.hpp"

#include <algorithm>
#include <vector>

#include "base/for_all_of.hpp"
#include "numerics/elementary_functions.hpp"

namespace principia {
namespace geometry {
namespace _l_infinity_norm {
namespace internal {

using namespace principia::base::_for_all_of;
using namespace principia::numerics::_elementary_functions;

template<quantity Scalar>
Scalar L∞Norm(Scalar const& v) {
  return Abs(v);
}

template<quantity Scalar, typename Frame>
Scalar L∞Norm(Vector<Scalar, Frame> const& v) {
  return std::max(
      {Abs(v.coordinates().x), Abs(v.coordinates().y), Abs(v.coordinates().z)});
}

template<affine... Scalar>
auto L∞Norm(DirectSum<Scalar...> const& v) {
  using T0 = std::tuple_element_t<0, DirectSum<Scalar...>>;
  auto norm = decltype(L∞Norm(std::declval<T0>()))();
  for_all_of(v).loop(
      [&norm](auto const& vᵢ) { norm = std::max(norm, L∞Norm(vᵢ)); });

  return norm;
}

template<typename Scalar>
auto L∞Norm(std::vector<Scalar> const& v) {
  auto norm = decltype(L∞Norm(std::declval<Scalar>()))();
  for (auto const& vᵢ : v) {
    norm = std::max(norm, L∞Norm(vᵢ));
  }
  return norm;
}

}  // namespace internal
}  // namespace _l_infinity_norm
}  // namespace geometry
}  // namespace principia
