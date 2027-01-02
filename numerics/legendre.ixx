export module principia.numerics.legendre;

import std;

import "base/macros.hpp";  // 🧙 For FORCE_INLINE.

import principia.geometry.direct_sum;
import principia.numerics.combinatorics;
import principia.numerics.elementary_functions;
import principia.numerics.polynomial_in_monomial_basis;

namespace principia {
namespace numerics {
namespace _legendre {
namespace internal {

using namespace principia::numerics::_polynomial_in_monomial_basis;

export {

template<int degree_>
constexpr PolynomialInMonomialBasis<double, double, degree_>
LegendrePolynomial();

}  // export
}  // namespace internal

export using internal::LegendrePolynomial;

}  // namespace _legendre
}  // namespace numerics
}  // namespace principia

#include "numerics/legendre_body.hpp"
