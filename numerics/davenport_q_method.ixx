export module principia.numerics.davenport_q_method;

import std;

import "absl/log/check.h";

import principia.geometry.grassmann;
import principia.geometry.quaternion;
import principia.geometry.r3_element;
import principia.geometry.r3x3_matrix;
import principia.geometry.orthogonal_map;
import principia.numerics.fixed_arrays;
import principia.numerics.matrix_computations;
import principia.quantities.concepts;
import principia.quantities.quantities;

namespace principia {
namespace numerics {
namespace _davenport_q_method {
namespace internal {

using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_rotation;
using namespace principia::quantities::_concepts;

export {

template<typename FromFrame, typename ToFrame, quantity Weight>
Rotation<FromFrame, ToFrame> DavenportQMethod(
    std::vector<Vector<double, FromFrame>> const& a,
    std::vector<Vector<double, ToFrame>> const& b,
    std::vector<Weight> const& weights);

}  // export
}  // namespace internal

export using internal::DavenportQMethod;

}  // namespace _davenport_q_method
}  // namespace numerics
}  // namespace principia

#include "numerics/davenport_q_method_body.hpp"
