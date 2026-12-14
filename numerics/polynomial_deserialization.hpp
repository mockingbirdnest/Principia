#pragma once

#include <memory>

#include "base/algebra.hpp"
#include "base/not_null.hpp"
#include "numerics/polynomial.hpp"
#include "numerics/polynomial_in_monomial_basis.hpp"
#include "serialization/numerics.pb.h"

namespace principia {
namespace numerics {
namespace _polynomial_deserialization {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_null;
using namespace principia::numerics::_polynomial;
using namespace principia::numerics::_polynomial_in_monomial_basis;

template<affine Value, affine Argument>
  requires homogeneous_affine_module<Value, Difference<Argument>>
not_null<std::unique_ptr<Polynomial<Value, Argument>>>
ReadPolynomialFromMessage(serialization::Polynomial const& message);

// Compatibility deserialization, when the evaluator is not present in
// `message`.
template<affine Value, affine Argument,
         template<typename, typename, int> typename Evaluator>
  requires homogeneous_affine_module<Value, Difference<Argument>>
not_null<std::unique_ptr<Polynomial<Value, Argument>>>
ReadPolynomialFromMessage(serialization::Polynomial const& message);

template<
    typename Value, typename Argument, int degree,
    template<typename, typename, int> typename Evaluator = DefaultEvaluator>
PolynomialInMonomialBasis<Value, Argument, degree, Evaluator>
ReadPolynomialInMonomialBasisFromMessage(
    serialization::Polynomial const& message);

}  // namespace internal

using internal::ReadPolynomialFromMessage;
using internal::ReadPolynomialInMonomialBasisFromMessage;
namespace deserialization = _polynomial_deserialization;

}  // namespace _polynomial_deserialization
}  // namespace numerics
}  // namespace principia

#include "numerics/polynomial_deserialization_body.hpp"
