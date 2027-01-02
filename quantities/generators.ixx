export module principia.quantities.generators;

import std;

import principia.base.not_constructible;
import principia.quantities.dimensions;

namespace principia {
namespace quantities {
namespace _generators {
namespace internal {
export {

// These structs have a `Type` member that is a `Quantity` suitable for
// the result of the operation applied to argument(s) of the `Quantity` types
// given as template parameter(s).

// Only legal if `n` divides the dimensions of `Q`.
template<typename Q, int n>
struct NthRootGenerator;

template<typename Left, typename Right>
struct ProductGenerator;

template<typename Left, typename Right>
struct QuotientGenerator;

}  // export
}  // namespace internal

export using internal::NthRootGenerator;
export using internal::ProductGenerator;
export using internal::QuotientGenerator;

}  // namespace _generators
}  // namespace quantities
}  // namespace principia

#include "quantities/generators_body.hpp"
