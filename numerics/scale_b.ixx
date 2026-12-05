export module principia.numerics.scale_b;

import std;

namespace principia {
namespace numerics {
namespace _scale_b {
namespace internal {
export {

// A constexpr implementation of the IEEE 754:2008 scaleB function.
template<std::floating_point SourceFormat, std::integral LogBFormat>
constexpr SourceFormat ScaleB(SourceFormat x, LogBFormat N);

}  // export
}  // namespace internal

export using internal::ScaleB;

}  // namespace _scale_b
}  // namespace numerics
}  // namespace principia

#include "numerics/scale_b_body.hpp"
