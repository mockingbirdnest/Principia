#pragma once

#include "numerics/polynomial_deserialization.hpp"

#include <memory>

#include "base/for_all_of.hpp"
#include "geometry/serialization.hpp"
#include "numerics/polynomial_evaluators.hpp"

namespace principia {
namespace numerics {
namespace _polynomial_deserialization {
namespace internal {

using namespace principia::base::_for_all_of;
using namespace principia::geometry::_serialization;
using namespace principia::numerics::_polynomial_evaluators;

template<affine Value, affine Argument>
  requires homogeneous_affine_module<Value, Difference<Argument>>
not_null<std::unique_ptr<Polynomial<Value, Argument>>>
ReadPolynomialFromMessage(serialization::Polynomial const& message) {
  CHECK(
      message.HasExtension(serialization::PolynomialInMonomialBasis::extension))
      << "Polynomial serialization is only supported for "
         "PolynomialInMonomialBasis";
  auto const& extension =
      message.GetExtension(serialization::PolynomialInMonomialBasis::extension);
  CHECK(extension.has_evaluator())
      << "No evaluator specified for pre-Καραθεοδωρή deserialization "
      << extension.DebugString();
  switch (extension.evaluator().kind()) {
    case serialization::PolynomialInMonomialBasis::Evaluator::ESTRIN:
      return ReadPolynomialFromMessage<Value, Argument, Estrin>(message);
    case serialization::PolynomialInMonomialBasis::Evaluator::HORNER:
      return ReadPolynomialFromMessage<Value, Argument, Horner>(message);
    case serialization::PolynomialInMonomialBasis::Evaluator::
        ESTRIN_WITHOUT_FMA:
      return ReadPolynomialFromMessage<Value, Argument, EstrinWithoutFMA>(
          message);
    case serialization::PolynomialInMonomialBasis::Evaluator::
        HORNER_WITHOUT_FMA:
      return ReadPolynomialFromMessage<Value, Argument, HornerWithoutFMA>(
          message);
    default:
      LOG(FATAL) << "Unexpected evaluator " << message.DebugString();
  }
}

#define PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(value)                  \
  case value:                                                          \
    return make_not_null_unique<                                       \
        PolynomialInMonomialBasis<Value, Argument, value, Evaluator>>( \
        ReadPolynomialInMonomialBasisFromMessage<Value,                \
                                                 Argument,             \
                                                 value,                \
                                                 Evaluator>(message))

template<affine Value, affine Argument,
         template<typename, typename, int> typename Evaluator>
  requires homogeneous_affine_module<Value, Difference<Argument>>
not_null<std::unique_ptr<Polynomial<Value, Argument>>>
ReadPolynomialFromMessage(serialization::Polynomial const& message) {
  // 24 is the largest exponent that we can serialize for Quantity.
  switch (message.degree()) {
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(1);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(2);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(3);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(4);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(5);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(6);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(7);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(8);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(9);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(10);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(11);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(12);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(13);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(14);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(15);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(16);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(17);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(18);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(19);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(20);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(21);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(22);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(23);
    PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE(24);
    default:
      LOG(FATAL) << "Unexpected degree " << message.degree();
  }
}

#undef PRINCIPIA_POLYNOMIAL_DEGREE_VALUE_CASE

template<typename Value, typename Argument, int degree,
         template<typename, typename, int> typename Evaluator>
PolynomialInMonomialBasis<Value, Argument, degree, Evaluator>
ReadPolynomialInMonomialBasisFromMessage(
    serialization::Polynomial const& message) {
  CHECK_EQ(degree, message.degree()) << message.DebugString();
  CHECK(message.HasExtension(
           serialization::PolynomialInMonomialBasis::extension))
      << message.DebugString();
  auto const& extension =
      message.GetExtension(
          serialization::PolynomialInMonomialBasis::extension);

  bool const is_pre_gröbner = extension.origin_case() ==
    serialization::PolynomialInMonomialBasis::ORIGIN_NOT_SET;
  bool const is_pre_καραθεοδωρή = !extension.has_evaluator();
  LOG_IF(WARNING, is_pre_καραθεοδωρή)
      << "Reading pre-"
      << (is_pre_gröbner ? "Gröbner" : "Καραθεοδωρή")
      << " PolynomialInMonomialBasis";

  if (!is_pre_καραθεοδωρή) {
    serialization::PolynomialInMonomialBasis::Evaluator evaluator_message;
    Evaluator<Value, Argument, degree>::WriteToMessage(&evaluator_message);
    CHECK(::google::protobuf::util::MessageDifferencer::Equals(
        extension.evaluator(), evaluator_message))
        << "Evaluator mismatch for post-Καραθεοδωρή deserialization"
        << extension.DebugString();
  }

  typename PolynomialInMonomialBasis<Value, Argument, degree, Evaluator>::
      Coefficients coefficients;
  for_all_of(coefficients).loop_indexed([&]<int k>(auto& coefficient) {
    coefficient = DoubleOrQuantityOrPointOrMultivectorSerializer<
        std::remove_reference_t<decltype(coefficient)>,
        serialization::PolynomialInMonomialBasis::Coefficient>::
        ReadFromMessage(extension.coefficient(k));
  });

  auto const origin = is_pre_gröbner
                          ? Argument{}
                          : DoubleOrQuantityOrPointOrMultivectorSerializer<
                                Argument,
                                serialization::PolynomialInMonomialBasis>::
                                ReadFromMessage(extension);
  return PolynomialInMonomialBasis<Value, Argument, degree, Evaluator>(
      coefficients, origin);
}

}  // namespace internal
}  // namespace _polynomial_deserialization
}  // namespace numerics
}  // namespace principia
