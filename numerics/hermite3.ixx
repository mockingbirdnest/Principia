export module principia.numerics.hermite3;

import std;

import "absl/log/check.h";
import "base/macros.hpp";  // 🧙 For FORCE_INLINE.

import principia.base.algebra;
import principia.base.array;
import principia.geometry.grassmann;
import principia.geometry.hilbert;
import principia.geometry.r3_element;
import principia.numerics.elementary_functions;
import principia.numerics.polynomial_in_monomial_basis;
import principia.numerics.root_finders;
import principia.quantities.concepts;

namespace principia {
namespace numerics {
namespace _hermite3 {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_array;
using namespace principia::geometry::_hilbert;
using namespace principia::numerics::_polynomial_in_monomial_basis;

export {

// A 3rd degree Hermite polynomial defined by its values and derivatives at the
// bounds of some interval.
template<affine Value_, affine Argument_>
class Hermite3 final {
  using NormType = NormType<Difference<Value_>>;

 public:
  using Argument = Argument_;
  using Value = Value_;
  using Derivative1 = Derivative<Value, Argument>;

  Hermite3(std::pair<Argument, Argument> const& arguments,
           std::pair<Value, Value> const& values,
           std::pair<Derivative1, Derivative1> const& derivatives);

  // NOTE(egg): this does not appear to use Casteljau's algorithm; perhaps it
  // should?
  Value operator()(Argument const& argument) const;
  Derivative1 EvaluateDerivative(Argument const& argument) const;
  void EvaluateWithDerivative(Argument const& argument,
                              Value& value,
                              Derivative1& derivative) const;

  // The result is sorted and the roots are within the `arguments` range given
  // at construction.
  BoundedArray<Argument, 2> FindExtrema() const;

  // If `h` is this object, returns an upper bound on
  // `max{t ∈ [lower_, upper_]}(‖h(t)‖₁)`.  The upper bound is because we
  // note that `‖h(t)‖₁ ≤ Σᵢ(‖hᵢ(t)‖∞)`, where `hᵢ` are the components of
  // `h` in our coordinate system.  The expression on the right is easier to
  // evaluate than the one on the left since each `hᵢ` is a cubic polynomial.
  NormType LInfinityL₁NormUpperBound() const;

  // If `h` is this object, and `h(lower_) = 0` and `h'(lower_) = 0`, returns
  // `max{t ∈ [lower_, upper_]}(‖h(t)‖₂)`.
  NormType LInfinityL₂Norm() const;

  // `samples` must be a container; `get_argument` and `get_value` on the
  // its elements must return `Argument` and `Value` respectively.  If `h` is
  // this polynomial, `tᵢ` an argument from `samples` and `xᵢ` the corresponding
  // value, this function returns `maxᵢ(‖h(tᵢ) - xᵢ‖₂)`.  The complexity is
  // linear in the size of `samples`.
  template<typename Samples>
  NormType LInfinityL₂Error(
      Samples const& samples,
      std::function<Argument const&(typename Samples::value_type const&)> const&
          get_argument,
      std::function<Value const&(typename Samples::value_type const&)> const&
          get_value) const;

  // Returns true if the `LInfinityL₂Error` is less than `tolerance`.  More
  // efficient than the above function in the case where it returns false.
  template<typename Samples>
  bool LInfinityL₂ErrorIsWithin(
      Samples const& samples,
      std::function<Argument const&(typename Samples::value_type const&)> const&
          get_argument,
      std::function<Value const&(typename Samples::value_type const&)> const&
          get_value,
      NormType const& tolerance) const;

 private:
  static constexpr std::int64_t degree = 3;

  Hermite3(Argument const& lower,
           Argument const& upper,
           PolynomialInMonomialBasis<Value, Argument, degree> p);

  static PolynomialInMonomialBasis<Value, Argument, 3> MakePolynomial(
      std::pair<Argument, Argument> const& arguments,
      std::pair<Value, Value> const& values,
      std::pair<Derivative1, Derivative1> const& derivatives);

  Argument lower_;
  Argument upper_;
  PolynomialInMonomialBasis<Value, Argument, degree> p_;

  template<affine V, affine A>
  friend class Hermite3;

  template<affine V, affine A>
  friend Hermite3<V, A> operator+(Hermite3<V, A> const& right);
  template<affine V, affine A>
  friend Hermite3<V, A> operator+(Hermite3<V, A> const& left,
                                  Hermite3<V, A> const& right);
  template<affine V, affine A>
  friend Hermite3<V, A> operator-(Hermite3<V, A> const& right);
  template<affine V, affine A>
  friend Hermite3<Difference<V>, A> operator-(Hermite3<V, A> const& left,
                                              Hermite3<V, A> const& right);
  template<affine V, affine A>
  friend std::ostream& operator<<(std::ostream& out,
                                  Hermite3<V, A> const& hermite3);
};

// Additive group.
// TODO(phl): Also add vector space and field structures, but only once the
// handling of non-vector spaces is cleaned up in PolynomialInMonomialBasis.

template<affine Value, affine Argument>
Hermite3<Value, Argument> operator+(Hermite3<Value, Argument> const& right);

template<affine Value, affine Argument>
Hermite3<Value, Argument> operator+(Hermite3<Value, Argument> const& left,
                                    Hermite3<Value, Argument> const& right);

template<affine Value, affine Argument>
Hermite3<Value, Argument> operator-(Hermite3<Value, Argument> const& right);

template<affine Value, affine Argument>
Hermite3<Difference<Value>, Argument> operator-(
    Hermite3<Value, Argument> const& left,
    Hermite3<Value, Argument> const& right);

template<affine Value, affine Argument>
std::ostream& operator<<(std::ostream& out,
                         Hermite3<Value, Argument> const& hermite3);

}  // export
}  // namespace internal

export using internal::Hermite3;

}  // namespace _hermite3
}  // namespace numerics
}  // namespace principia

#include "numerics/hermite3_body.hpp"
