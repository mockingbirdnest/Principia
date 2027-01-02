export module principia.quantities.quantities;

import std;

import <immintrin.h>;

import "absl/log/check.h";
import "base/macros.hpp";  // 🧙 For CONSTEXPR_NAN.
import "serialization/quantities.pb.h";

import principia.base.algebra;
import principia.base.multiprecision;
import principia.base.not_constructible;
import principia.base.not_null;
import principia.base.tags;
import principia.quantities.dimensions;
import principia.quantities.generators;

namespace principia {
namespace quantities {
namespace _quantities {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_multiprecision;
using namespace principia::base::_not_constructible;
using namespace principia::base::_not_null;
using namespace principia::base::_tags;
using namespace principia::quantities::_dimensions;
using namespace principia::quantities::_generators;

export {

template<typename D>
class Quantity;

// Base quantities
using Length            = Quantity<Dimensions<1, 0, 0, 0, 0, 0, 0, 0>>;
using Mass              = Quantity<Dimensions<0, 1, 0, 0, 0, 0, 0, 0>>;
using Time              = Quantity<Dimensions<0, 0, 1, 0, 0, 0, 0, 0>>;
using Current           = Quantity<Dimensions<0, 0, 0, 1, 0, 0, 0, 0>>;
using Temperature       = Quantity<Dimensions<0, 0, 0, 0, 1, 0, 0, 0>>;
using Amount            = Quantity<Dimensions<0, 0, 0, 0, 0, 1, 0, 0>>;
using LuminousIntensity = Quantity<Dimensions<0, 0, 0, 0, 0, 0, 1, 0>>;
// We strongly type angles.
using Angle             = Quantity<Dimensions<0, 0, 0, 0, 0, 0, 0, 1>>;

// `Product` and `Quotient` are not exported from this namespace.  Instead they
// are defined as the result types of `operator*` and `operator/`.
template<typename Left, typename Right>
using Product = typename ProductGenerator<Left, Right>::Type;
template<typename Left, typename Right>
using Quotient = typename QuotientGenerator<Left, Right>::Type;

template<typename D>
class Quantity final {
 public:
  using Dimensions = D;

  constexpr Quantity() = default;
  explicit constexpr Quantity(uninitialized_t);

  constexpr friend bool operator==(Quantity const& left,
                                   Quantity const& right) = default;
  // Do not default this operator as it causes VS 2026 to generate an
  // out-of-line call for comparisons.
  template<typename Dimension>
  constexpr friend auto operator<=>(Quantity<Dimension> const& left,
                                    Quantity<Dimension> const& right);

  constexpr Quantity operator+() const;
  constexpr Quantity operator-() const;
  constexpr Quantity operator+(Quantity const& right) const;
  constexpr Quantity operator-(Quantity const& right) const;

  constexpr Quantity operator*(double right) const;
  constexpr Quantity operator/(double right) const;

  Quantity& operator+=(Quantity const& right);
  Quantity& operator-=(Quantity const& right);
  Quantity& operator*=(double right);
  Quantity& operator/=(double right);

  void WriteToMessage(not_null<serialization::Quantity*> message) const;
  static Quantity ReadFromMessage(serialization::Quantity const& message);

 private:
  explicit constexpr Quantity(double magnitude);
  double magnitude_ = 0;

  template<typename LDimensions, typename RDimensions>
  friend constexpr Product<Quantity<LDimensions>,
                           Quantity<RDimensions>> operator*(
      Quantity<LDimensions> const& left,
      Quantity<RDimensions> const& right);
  template<typename LDimensions, typename RDimensions>
  friend constexpr Quotient<Quantity<LDimensions>,
                            Quantity<RDimensions>> operator/(
      Quantity<LDimensions> const& left,
      Quantity<RDimensions> const& right);
  template<typename RDimensions>
  friend constexpr Quantity<RDimensions> operator*(
      double left,
      Quantity<RDimensions> const& right);
  template<typename RDimensions>
  friend constexpr Quotient<double, Quantity<RDimensions>> operator/(
      double left,
      Quantity<RDimensions> const& right);

  template<typename Q>
  friend constexpr std::remove_reference_t<Q> SIUnit();

  template<typename Dimensions>
  friend __m128d ToM128D(Quantity<Dimensions> x);

  template<typename Dimensions>
  friend __m256d ToM256D(Quantity<Dimensions> x);

  template<typename Q>
  friend Q FromM128D(__m128d x);

  template<typename Q>
  friend Q FromM256D(__m256d x);
};

template<typename Dimension>
constexpr auto operator<=>(Quantity<Dimension> const& left,
                           Quantity<Dimension> const& right);
template<typename LDimensions, typename RDimensions>
constexpr Product<Quantity<LDimensions>, Quantity<RDimensions>>
operator*(Quantity<LDimensions> const&, Quantity<RDimensions> const&);
template<typename LDimensions, typename RDimensions>
constexpr Quotient<Quantity<LDimensions>, Quantity<RDimensions>>
operator/(Quantity<LDimensions> const&, Quantity<RDimensions> const&);
template<typename RDimensions>
constexpr Quantity<RDimensions>
operator*(double, Quantity<RDimensions> const&);
template<typename RDimensions>
constexpr Quotient<double, Quantity<RDimensions>>
operator/(double, Quantity<RDimensions> const&);

// Used for implementing `si::Unit`.  Don't call directly, don't export from
// this namespace.  Defined here to break circular dependencies.
template<typename Q>
constexpr std::remove_reference_t<Q> SIUnit() {
  return std::remove_reference_t<Q>(1);
};

inline __m128d ToM128D(double x);

template<typename Dimensions>
__m128d ToM128D(Quantity<Dimensions> x);

inline __m256d ToM256D(double x);

template<typename Dimensions>
__m256d ToM256D(Quantity<Dimensions> x);

template<typename Q>
Q FromM128D(__m128d x);

template<typename Q>
Q FromM256D(__m256d x);

// A positive infinity of `Q`.
template<typename Q>
constexpr Q Infinity = SIUnit<Q>() * std::numeric_limits<double>::infinity();
// A quiet NaN of `Q`.
template <typename Q>
CONSTEXPR_NAN Q NaN = SIUnit<Q>() * std::numeric_limits<double>::quiet_NaN();

bool IsFinite(double x);
template<typename Q>
constexpr bool IsFinite(Q const& x);


template<typename D>
std::string Format();

std::string DebugString(
    double number,
    int precision = std::numeric_limits<double>::max_digits10);
template<boost_cpp_number N>
std::string DebugString(
    N const& number,
    int precision = std::numeric_limits<double>::max_digits10);
template<typename D>
std::string DebugString(
    Quantity<D> const& quantity,
    int precision = std::numeric_limits<double>::max_digits10);

template<typename D>
std::ostream& operator<<(std::ostream& out, Quantity<D> const& quantity);

// Beware!  This tag should only be used in `symmetric_bilinear_form.hpp` and
// its body.
// NOTE(phl): With P2989R3, we could use the template itself as a tag.
struct QuantityTag;

}  // export
}  // namespace internal

export using internal::Amount;
export using internal::Angle;
export using internal::Current;
export using internal::DebugString;
export using internal::Format;
export using internal::FromM128D;
export using internal::FromM256D;
export using internal::Infinity;
export using internal::IsFinite;
export using internal::Length;
export using internal::LuminousIntensity;
export using internal::Mass;
export using internal::NaN;
export using internal::Quantity;
export using internal::QuantityTag;
export using internal::Temperature;
export using internal::Time;
export using internal::ToM128D;
export using internal::ToM256D;

}  // namespace _quantities
}  // namespace quantities

namespace base {
namespace _algebra {

template<typename D>
constexpr int dimension<quantities::_quantities::Quantity<D>, double> = 1;

}  // namespace _algebra
}  // namespace base
}  // namespace principia

#include "quantities/quantities_body.hpp"
