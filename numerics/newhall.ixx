export module principia.numerics.newhall;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "base/macros.hpp";  // 🧙 For FORCE_INLINE.

import principia.base.algebra;
import principia.base.for_all_of;
import principia.base.not_null;
import principia.base.tags;
import principia.geometry.barycentre_calculator;
import principia.geometry.direct_sum;
import principia.geometry.instant;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.numerics.newhall_matrices;
import principia.numerics.polynomial;
import principia.numerics.polynomial_in_monomial_basis;
import principia.numerics.polynomial_in_чебышёв_basis;
import principia.quantities.named_quantities;
import principia.quantities.quantities;

namespace principia {
namespace numerics {
namespace _newhall {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_null;
using namespace principia::geometry::_direct_sum;
using namespace principia::geometry::_instant;
using namespace principia::numerics::_polynomial;
using namespace principia::numerics::_polynomial_in_monomial_basis;
using namespace principia::numerics::_polynomial_in_чебышёв_basis;
using namespace principia::quantities::_named_quantities;

export {

template<typename Value>
using QV = DirectSum<Value, Variation<Value>>;

// Computes a Newhall approximation of the given `degree` in the Чебышёв basis.
// `qv` are the positions and velocities over a constant division of
// [t_min, t_max].  `error_estimate` gives an estimate of the error between the
// approximation the input data.  The client probably wants to compute some
// norm of that estimate.
template<typename Value, int degree>
PolynomialInЧебышёвBasis<Value, Instant, degree>
NewhallApproximationInЧебышёвBasis(std::vector<QV<Value>> const& qvs,
                                   Instant const& t_min,
                                   Instant const& t_max,
                                   Value& error_estimate);

// Same as above but the `degree` is not a constant expression.
template<typename Value>
not_null<std::unique_ptr<PolynomialInЧебышёвBasis<Value, Instant>>>
NewhallApproximationInЧебышёвBasis(int degree,
                                   std::vector<QV<Value>> const& qvs,
                                   Instant const& t_min,
                                   Instant const& t_max,
                                   Value& error_estimate);

// Computes a Newhall approximation of the given `degree` in the monomial basis.
// The parameters have the same meaning as in the preceding function.  The
// result is a polynomial of `Time` valid around `(t_min + t_max) / 2` with
// an argument in the range [(t_min - t_max) / 2, (t_max - t_min) / 2].
template<typename Value, int degree,
         template<typename, typename, int> typename Evaluator>
PolynomialInMonomialBasis<Value, Instant, degree, Evaluator>
NewhallApproximationInMonomialBasis(std::vector<QV<Value>> const& qvs,
                                    Instant const& t_min,
                                    Instant const& t_max,
                                    Difference<Value>& error_estimate);

// Same as above but the `degree` is not a constant expression and the
// polynomial is created using the given evaluator policy.
template<typename Value>
not_null<std::unique_ptr<Polynomial<Value, Instant>>>
NewhallApproximationInMonomialBasis(int degree,
                                    std::vector<QV<Value>> const& qvs,
                                    Instant const& t_min,
                                    Instant const& t_max,
                                    Policy const& policy,
                                    Difference<Value>& error_estimate);

}  // export
}  // namespace internal

export using internal::NewhallApproximationInЧебышёвBasis;
export using internal::NewhallApproximationInMonomialBasis;

}  // namespace _newhall
}  // namespace numerics
}  // namespace principia

#include "numerics/newhall_body.hpp"
