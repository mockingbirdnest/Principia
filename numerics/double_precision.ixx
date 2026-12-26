export module principia.numerics.double_precision;

import std;

import "absl/log/check.h";
import "base/macros.hpp";  // 🧙 For FORCE_INLINE.
import "serialization/numerics.pb.h";

import principia.base.algebra;
import principia.base.not_constructible;
import principia.base.not_null;
import principia.base.tags;
import principia.geometry.grassmann;
import principia.geometry.interval;
import principia.geometry.point;
import principia.geometry.r3_element;
import principia.geometry.serialization;
import principia.numerics.elementary_functions;
import principia.numerics.fma;
import principia.numerics.m128d;
import principia.quantities.concepts;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace numerics {
namespace _double_precision {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_null;
using namespace principia::base::_tags;
using namespace principia::numerics::_fma;
using namespace principia::quantities::_quantities;

export {

// A simple container for accumulating a value using double precision.  The
// type of the value must be an affine space.  The notations follow [HLB08].
template<typename T>
struct DoublePrecision final {
  constexpr DoublePrecision();

  explicit constexpr DoublePrecision(uninitialized_t);
  explicit constexpr DoublePrecision(T const& value);

  // This is correct assuming that left and right have non-overlapping
  // mantissas.
  friend auto operator<=>(DoublePrecision const& left,
                          DoublePrecision const& right) = default;

  DoublePrecision<T>& operator+=(DoublePrecision<Difference<T>> const& right);
  DoublePrecision<T>& operator+=(Difference<T> const& right);
  DoublePrecision<T>& operator-=(DoublePrecision<Difference<T>> const& right);
  DoublePrecision<T>& operator-=(Difference<T> const& right);

  template<typename U>
  DoublePrecision<T>& operator*=(U const& right);
  template<typename U>
  DoublePrecision<T>& operator/=(U const& right);

  // Compensated summation.  This is less precise, but more efficient, than
  // `operator-=` or `operator+=`.  Unlike `QuickTwoSum`, these functions don't
  // DCHECK their argument, so the caller must ensure that `right` is small
  // enough.
  DoublePrecision<T>& Decrement(Difference<T> const& right);
  DoublePrecision<T>& Increment(Difference<T> const& right);

  void WriteToMessage(not_null<serialization::DoublePrecision*> message) const;
  static DoublePrecision ReadFromMessage(
      serialization::DoublePrecision const& message);

  T value;
  Difference<T> error;
};

// `scale` must be a signed power of two or zero.
template<typename T, typename U>
DoublePrecision<Product<T, U>> Scale(T const& scale,
                                     DoublePrecision<U> const& right);

// Trunc(2.9) = 2.0, Trunc(-2.9) = -2.0.
template<std::floating_point T>
DoublePrecision<T> Trunc(DoublePrecision<T> const& a);

// Frac(2.9) = 0.9, Frac(-2.9) = -0.9.
template<std::floating_point T>
DoublePrecision<T> Frac(DoublePrecision<T> const& a);

// [Mul+10] algorithm 4.6.  `xl` has `s` digits in its mantissa.
template<std::int64_t s, typename T>
constexpr void VeltkampSplitting(T const& x, T& xh, T& xl);

// Returns the exact product of its arguments.
template<FMAPresence fma_presence, typename T, typename U>
DoublePrecision<Product<T, U>> TwoProduct(T const& a, U const& b);

// Same as `TwoProduct`, but never uses FMA.
template<typename T, typename U>
constexpr DoublePrecision<Product<T, U>> VeltkampDekkerProduct(T const& a,
                                                               U const& b);

// Computes the exact sum of a and b.  The arguments must roughly be such that
// |a| >= |b|, although we use the more precise check from [DRT01].
template<typename T, typename U>
constexpr DoublePrecision<Sum<T, U>> QuickTwoSum(T const& a, U const& b);

// Computes the exact difference of a and b.  The arguments must roughly be such
// that |a| >= |b|, although we use the more precise check from [DRT01].
template<typename T, typename U>
constexpr DoublePrecision<Difference<T, U>> QuickTwoDifference(T const& a,
                                                               U const& b);

// Computes the exact sum of a and b.
template<typename T, typename U>
constexpr DoublePrecision<Sum<T, U>> TwoSum(T const& a, U const& b);

// `TwoDifference` may have any of the following signatures:
//   1. Point × Point → Vector;
//   2. Point × Vector → Point;
//   3. Vector × Vector → Vector;
// The first overload handles the first case, and the second handles the last
// two.
template<typename T,
         typename U,
         typename = Difference<T, Difference<T, U>>>
  requires(!std::is_same_v<U, Difference<U>>)
constexpr DoublePrecision<Difference<T, U>> TwoDifference(T const& a,
                                                          U const& b);

template<typename T, typename U, typename = Difference<Difference<T, U>, T>>
constexpr DoublePrecision<Difference<T, U>> TwoDifference(T const& a,
                                                          U const& b);

// `T` must be a vector.
template<typename T>
DoublePrecision<Difference<T>> operator+(DoublePrecision<T> const& left);

// `T` must be a vector.
template<typename T>
DoublePrecision<Difference<T>> operator-(DoublePrecision<T> const& left);

template<typename T, typename U>
DoublePrecision<Sum<T, U>> operator+(T const& left,
                                     DoublePrecision<U> const& right);

template<typename T, typename U>
DoublePrecision<Sum<T, U>> operator+(DoublePrecision<T> const& left,
                                     U const& right);

template<typename T, typename U>
DoublePrecision<Sum<T, U>> operator+(DoublePrecision<T> const& left,
                                     DoublePrecision<U> const& right);

template<typename T, typename U>
DoublePrecision<Difference<T, U>> operator-(T const& left,
                                            DoublePrecision<U> const& right);

template<typename T, typename U>
DoublePrecision<Difference<T, U>> operator-(DoublePrecision<T> const& left,
                                            U const& right);

template<typename T, typename U>
DoublePrecision<Difference<T, U>> operator-(DoublePrecision<T> const& left,
                                            DoublePrecision<U> const& right);

template<typename T, typename U>
DoublePrecision<Product<T, U>> operator*(T const& left,
                                         DoublePrecision<U> const& right);

template<typename T, typename U>
DoublePrecision<Product<T, U>> operator*(DoublePrecision<T> const& left,
                                         U const& right);

template<typename T, typename U>
DoublePrecision<Product<T, U>> operator*(DoublePrecision<T> const& left,
                                         DoublePrecision<U> const& right);

template<typename T, typename U>
DoublePrecision<Quotient<T, U>> operator/(T const& left,
                                          DoublePrecision<U> const& right);

template<typename T, typename U>
DoublePrecision<Quotient<T, U>> operator/(DoublePrecision<T> const& left,
                                          U const& right);

template<typename T, typename U>
DoublePrecision<Quotient<T, U>> operator/(DoublePrecision<T> const& left,
                                          DoublePrecision<U> const& right);

template<typename T>
bool IsFinite(DoublePrecision<T> const& double_precision);

template<typename T>
std::string DebugString(DoublePrecision<T> const& double_precision);

template<typename T>
std::ostream& operator<<(std::ostream& os,
                         DoublePrecision<T> const& double_precision);

}  // export
}  // namespace internal

export using internal::DoublePrecision;
export using internal::Frac;
export using internal::QuickTwoDifference;
export using internal::QuickTwoSum;
export using internal::Trunc;
export using internal::TwoDifference;
export using internal::TwoProduct;
export using internal::TwoSum;
export using internal::VeltkampDekkerProduct;
export using internal::VeltkampSplitting;

}  // namespace _double_precision
}  // namespace numerics
}  // namespace principia

#include "numerics/double_precision_body.hpp"
