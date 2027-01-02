export module principia.numerics.next;

import std;

import principia.numerics.log_b;
import principia.numerics.scale_b;

namespace principia {
namespace numerics {
namespace _next {
namespace internal {
export {

// A constexpr implementation of the IEEE 754:2008 nextUp and nextDown
// functions.
template<std::floating_point SourceFormat>
constexpr SourceFormat NextUp(SourceFormat x);
template<std::floating_point SourceFormat>
constexpr SourceFormat NextDown(SourceFormat x);

}  // export
}  // namespace internal

export using internal::NextDown;
export using internal::NextUp;

}  // namespace _next
}  // namespace numerics
}  // namespace principia

#include "numerics/next_body.hpp"
