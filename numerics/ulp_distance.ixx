export module principia.numerics.ulp_distance;

import std;

namespace principia {
namespace numerics {
namespace _ulp_distance {
namespace internal {
export {

std::int64_t ULPDistance(double x, double y);

}  // export
}  // namespace internal

export using internal::ULPDistance;

}  // namespace _ulp_distance
}  // namespace numerics
}  // namespace principia

#include "numerics/ulp_distance_body.hpp"
