export module principia.numerics.polynomial;

import std;

import "absl/container/btree_set.h";
import "absl/log/check.h";
import "absl/log/log.h";
import "absl/strings/str_cat.h";
import "absl/strings/str_join.h";
import "base/macros.hpp";  // 🧙 For forward declarations.
import "serialization/numerics.pb.h";
import "google/protobuf/util/message_differencer.h";
import "serialization/numerics.pb.h";

import principia.base.algebra;
import principia.base.not_null;
import principia.numerics.polynomial_evaluators;

import principia.base.algebra;
import principia.base.concepts;
import principia.base.for_all_of;
import principia.base.not_constructible;
import principia.base.not_null;
import principia.base.tags;
import principia.base.traits;
import principia.geometry.direct_sum;
import principia.geometry.hilbert;
import principia.geometry.point;
import principia.geometry.serialization;
import principia.numerics.combinatorics;
import principia.numerics.elementary_functions;
import principia.numerics.polynomial_evaluators;
import principia.numerics.quadrature;
import principia.quantities.quantities;
import principia.quantities.tuples;

import principia.base.algebra;
import principia.base.not_constructible;
import principia.base.not_null;
import principia.base.tags;
import principia.base.traits;
import principia.geometry.barycentre_calculator;
import principia.geometry.grassmann;
import principia.geometry.r3_element;
import principia.geometry.serialization;
import principia.numerics.combinatorics;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.numerics.matrix_computations;
import principia.quantities.concepts;
import principia.quantities.si;

namespace principia {
namespace numerics {
namespace _polynomial {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_null;

export {

template<affine Value_, affine Argument_>
  requires homogeneous_affine_module<Value_, Difference<Argument_>>
class Polynomial {
 public:
  using Argument = Argument_;
  using Value = Value_;

  // This virtual destructor makes this class and its subclasses non-literal, so
  // constexpr-ness is a bit of a lie for polynomials.
  // TODO(phl): Consider providing an explicit deleter function that would allow
  // making the destructor protected and nonvirtual.
  virtual ~Polynomial() = default;

  friend constexpr bool operator==(Polynomial const& left,
                                   Polynomial const& right) = default;
  friend constexpr bool operator!=(Polynomial const& left,
                                   Polynomial const& right) = default;

  Value PRINCIPIA_VECTORCALL operator()(Argument argument) const;
  Derivative<Value, Argument> PRINCIPIA_VECTORCALL EvaluateDerivative(
      Argument argument) const;
  void PRINCIPIA_VECTORCALL EvaluateWithDerivative(
      Argument argument,
      Value& value,
      Derivative<Value, Argument>& derivative) const;

  // Only useful for benchmarking, analyzing performance or for downcasting.  Do
  // not use in other circumstances.
  virtual int degree() const = 0;

  // Only useful for logging.  Do not use in real code.
  virtual bool is_zero() const = 0;

  virtual void WriteToMessage(
      not_null<serialization::Polynomial*> message) const = 0;

  static not_null<std::unique_ptr<Polynomial>> ReadFromMessage(
      serialization::Polynomial const& message);
  // Compatibility deserialization, when the evaluator is not present in
  // `message`.
  template<template<typename, typename, int> typename Evaluator>
  static not_null<std::unique_ptr<Polynomial>> ReadFromMessage(
      serialization::Polynomial const& message);

 protected:
  virtual Value PRINCIPIA_VECTORCALL
  VirtualEvaluate(Argument argument) const = 0;
  virtual Derivative<Value, Argument> PRINCIPIA_VECTORCALL
  VirtualEvaluateDerivative(Argument argument) const = 0;
  virtual void PRINCIPIA_VECTORCALL VirtualEvaluateWithDerivative(
      Argument argument,
      Value& value,
      Derivative<Value, Argument>& derivative) const = 0;
};

}  // export
}  // namespace internal

export using internal::Polynomial;

}  // namespace _polynomial
}  // namespace numerics
}  // namespace principia

#include "numerics/polynomial_in_monomial_basis.hpp"
#include "numerics/polynomial_in_чебышёв_basis.hpp"

#include "numerics/polynomial_body.hpp"
