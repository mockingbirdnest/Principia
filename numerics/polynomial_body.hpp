#pragma once

#include "numerics/polynomial.hpp"

#include <memory>
#include <utility>

#include "numerics/polynomial_evaluators.hpp"

namespace principia {
namespace numerics {
namespace _polynomial {
namespace internal {

using namespace principia::numerics::_polynomial_evaluators;

template<affine Value_, affine Argument_>
  requires homogeneous_affine_module<Value_, Difference<Argument_>>
Value_ PRINCIPIA_VECTORCALL
Polynomial<Value_, Argument_>::operator()(Argument argument) const {
  return VirtualEvaluate(argument);
}

template<affine Value_, affine Argument_>
  requires homogeneous_affine_module<Value_, Difference<Argument_>>
Derivative<Value_, Argument_> PRINCIPIA_VECTORCALL
Polynomial<Value_, Argument_>::EvaluateDerivative(Argument argument) const {
  return VirtualEvaluateDerivative(argument);
}

template<affine Value_, affine Argument_>
  requires homogeneous_affine_module<Value_, Difference<Argument_>>
void PRINCIPIA_VECTORCALL Polynomial<Value_, Argument_>::EvaluateWithDerivative(
    Argument argument,
    Value& value,
    Derivative<Value, Argument>& derivative) const {
  VirtualEvaluateWithDerivative(argument, value, derivative);
}

}  // namespace internal
}  // namespace _polynomial
}  // namespace numerics
}  // namespace principia
