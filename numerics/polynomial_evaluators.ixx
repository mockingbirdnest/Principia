export module principia.numerics.polynomial_evaluators;

import std;

import "base/macros.hpp";  // 🧙 For FORCE_INLINE.
import "serialization/numerics.pb.h";

import principia.base.algebra;
import principia.base.bits;
import principia.base.not_null;
import principia.numerics.elementary_functions;
import principia.numerics.fma;
import principia.numerics.wide;
import principia.quantities.tuples;

namespace principia {
namespace numerics {

class PolynomialEvaluatorTest;

namespace _polynomial_evaluators {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_null;
using namespace principia::numerics::_fma;
using namespace principia::quantities::_tuples;

export {

// This definition is replicated from `PolynomialInMonomialBasis` to avoid
// circular dependencies.  Don't export it from here.
template<typename Value, typename Argument, int degree>
using Coefficients = Derivatives<Value, Argument, degree + 1>;

template<typename Value, typename Argument, int degree,
         FMAPolicy fma_policy, FMAPresence fma_presence>
class EstrinEvaluator {
  using Coefficients = internal::Coefficients<Value, Argument, degree>;

 public:
  FORCE_INLINE static Value
  Evaluate(Coefficients const& coefficients,
           Argument const& argument);
  FORCE_INLINE static Derivative<Value, Argument>
  EvaluateDerivative(Coefficients const& coefficients,
                     Argument const& argument);
  FORCE_INLINE static void
  EvaluateWithDerivative(Coefficients const& coefficients,
                         Argument const& argument,
                         Value& value,
                         Derivative<Value, Argument>& derivative);

  static void WriteToMessage(
      not_null<serialization::PolynomialInMonomialBasis::Evaluator*> message);

 private:
  EstrinEvaluator() = default;

  friend class PolynomialEvaluatorTest;
};

template<typename Value, typename Argument, int degree,
         FMAPolicy fma_policy, FMAPresence fma_presence>
class HornerEvaluator {
  using Coefficients = internal::Coefficients<Value, Argument, degree>;

 public:
  FORCE_INLINE static Value
  Evaluate(Coefficients const& coefficients,
           Argument const& argument);
  FORCE_INLINE static Derivative<Value, Argument>
  EvaluateDerivative(Coefficients const& coefficients,
                     Argument const& argument);
  FORCE_INLINE static void
  EvaluateWithDerivative(Coefficients const& coefficients,
                         Argument const& argument,
                         Value& value,
                         Derivative<Value, Argument>& derivative);

  static void WriteToMessage(
      not_null<serialization::PolynomialInMonomialBasis::Evaluator*> message);

 private:
  HornerEvaluator() = default;

  friend class PolynomialEvaluatorTest;
};

}  // export
}  // namespace internal

export template<typename Value, typename Argument, int degree>
using Estrin = internal::EstrinEvaluator<Value, Argument, degree,
                                         internal::FMAPolicy::Auto,
                                         internal::FMAPresence::Unknown>;
export template<typename Value, typename Argument, int degree>
using EstrinWithoutFMA =
    internal::EstrinEvaluator<Value, Argument, degree,
                              internal::FMAPolicy::Disallow,
                              internal::FMAPresence::Unknown>;
export template<typename Value, typename Argument, int degree>
using Horner = internal::HornerEvaluator<Value, Argument, degree,
                                         internal::FMAPolicy::Auto,
                                         internal::FMAPresence::Unknown>;
export template<typename Value, typename Argument, int degree>
using HornerWithoutFMA =
    internal::HornerEvaluator<Value, Argument, degree,
                              internal::FMAPolicy::Disallow,
                              internal::FMAPresence::Unknown>;

export using internal::EstrinEvaluator;
export using internal::HornerEvaluator;

}  // namespace _polynomial_evaluators
}  // namespace numerics
}  // namespace principia

#include "numerics/polynomial_evaluators_body.hpp"
