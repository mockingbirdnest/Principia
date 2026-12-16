#pragma once

#include <memory>
#include <type_traits>

#include "base/algebra.hpp"
#include "base/not_null.hpp"
#include "numerics/polynomial.hpp"
#include "numerics/polynomial_in_monomial_basis.hpp"
#include "numerics/polynomial_in_чебышёв_basis.hpp"
#include "serialization/numerics.pb.h"

namespace principia {
namespace numerics {
namespace _polynomial_deserialization {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_null;
using namespace principia::numerics::_polynomial;
using namespace principia::numerics::_polynomial_in_monomial_basis;
using namespace principia::numerics::_polynomial_in_чебышёв_basis;

// Convenience helper for the case where the caller has defined an alias.
template<typename P>
  requires std::
      derived_from<P, Polynomial<typename P::Value, typename P::Argument>>
struct PolynomialReader;

template<typename Value, typename Argument, int degree,
         template<typename, typename, int> typename Evaluator>
struct PolynomialReader<
    PolynomialInMonomialBasis<Value, Argument, degree, Evaluator>> {
  static PolynomialInMonomialBasis<Value, Argument, degree, Evaluator>
  ReadFromMessage(serialization::Polynomial const& message);
};

template<typename Value, typename Argument, int degree>
struct PolynomialReader<PolynomialInЧебышёвBasis<Value, Argument, degree>> {
  static PolynomialInЧебышёвBasis<Value, Argument, degree>
  ReadFromMessage(serialization::Polynomial const& message);
};


template<typename P>
  requires std::
      derived_from<P, Polynomial<typename P::Value, typename P::Argument>>
not_null<std::unique_ptr<P>> ReadPolynomialFromMessage(
    serialization::Polynomial const& message);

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

// Compatibility deserialization: this is the equivalent of the old
// ЧебышёвSeries.
template<affine Value, affine Argument>
  requires homogeneous_affine_space<Value, Difference<Argument>>
std::unique_ptr<PolynomialInЧебышёвBasis<Value, Argument>>
ReadPolynomialInЧебышёвBasisFromMessage(
    serialization::ЧебышёвSeries const& pre_канторович_message);

template<additive_group Value, affine Argument, int degree>
  requires homogeneous_vector_space<Value, Difference<Argument>>
PolynomialInЧебышёвBasis<Value, Argument, degree>
ReadPolynomialInЧебышёвBasisFromMessage(
    serialization::Polynomial const& message);

}  // namespace internal

using internal::PolynomialReader;
using internal::ReadPolynomialFromMessage;
using internal::ReadPolynomialInMonomialBasisFromMessage;
using internal::ReadPolynomialInЧебышёвBasisFromMessage;
namespace deserialization = _polynomial_deserialization;

}  // namespace _polynomial_deserialization
}  // namespace numerics
}  // namespace principia

#include "numerics/polynomial_deserialization_body.hpp"
