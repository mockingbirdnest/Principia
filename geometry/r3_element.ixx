export module principia.geometry.r3_element;

import std;

import <immintrin.h>;

import "absl/log/check.h";
import "absl/log/log.h";
import "base/macros.hpp";  // 🧙 For PRINCIPIA_USE_SSE3_INTRINSICS.
import "serialization/geometry.pb.h";

import principia.base.algebra;
import principia.base.not_null;
import principia.base.tags;
import principia.numerics.elementary_functions;
import principia.numerics.fma;
import principia.quantities.concepts;
import principia.quantities.quantities;
import principia.quantities.serialization;
import principia.quantities.si;

namespace principia {
namespace geometry {
namespace _r3_element {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_null;
using namespace principia::base::_tags;
using namespace principia::quantities::_concepts;
using namespace principia::quantities::_quantities;

export {

#if PRINCIPIA_USE_AVX()
constexpr std::int64_t R3ElementAlignment = 32;
#else
constexpr std::int64_t R3ElementAlignment = 16;
#endif

template<quantity Scalar>
struct SphericalCoordinates;

// An `R3Element<Scalar>` is an element of Scalar³. `Scalar` should be a vector
// space over ℝ, represented by `double`. `R3Element` is the underlying data
// type for more advanced strongly typed structures suchas `Multivector`.
template<quantity Scalar>
struct alignas(R3ElementAlignment) R3Element final {
 public:
  constexpr R3Element();
  constexpr explicit R3Element(uninitialized_t);
  R3Element(Scalar const& x, Scalar const& y, Scalar const& z);

#if PRINCIPIA_USE_AVX()
  explicit R3Element(__m256d xyzt);
#else
  R3Element(__m128d xy, __m128d zt);
#endif

  Scalar& operator[](int index);
  Scalar const& operator[](int index) const;

  R3Element& operator+=(R3Element const& right);
  R3Element& operator-=(R3Element const& right);
  R3Element& operator*=(double right);
  R3Element& operator/=(double right);

  Scalar Norm() const;
  Square<Scalar> Norm²() const;

  // Uses the x-y plane as the equator, the x-axis as the reference direction on
  // the equator, and the z-axis as the north pole.
  SphericalCoordinates<Scalar> ToSpherical() const;

  // Returns a vector coplanar to `*this` and `r3_element`, orthogonal to
  // `r3_element`, and on the same side of `r3_element` as `*this`.
  // Uses the modified Gram-Schmidt algorithm.  Fails if `r3_element` is zero.
  template<quantity S>
  R3Element OrthogonalizationAgainst(R3Element<S> const& r3_element) const;

  void WriteToMessage(not_null<serialization::R3Element*> message) const;
  static R3Element ReadFromMessage(serialization::R3Element const& message);

  union {
    struct {
      Scalar x;
      Scalar y;
      Scalar z;
    };
#if PRINCIPIA_USE_AVX()
    struct {
      __m256d xyzt;
    };
#else
    struct {
      __m128d xy;
      __m128d zt;
    };
#endif
  };
};

template<quantity Scalar>
struct SphericalCoordinates final {
  // Default, but prevents aggregate initialization of `SphericalCoordinates` to
  // obviate confusion over the order of `latitude` and `longitude`.
  SphericalCoordinates() = default;

  // Uses the x-y plane as the equator, the x-axis as the reference direction on
  // the equator, and the z-axis as the north pole.
  R3Element<Scalar> ToCartesian() const;

  void WriteToMessage(
      not_null<serialization::SphericalCoordinates*> message) const;
  static SphericalCoordinates ReadFromMessage(
      serialization::SphericalCoordinates const& message);

  Scalar radius;
  Angle latitude;
  Angle longitude;
};

template<quantity Scalar>
SphericalCoordinates<Scalar> RadiusLatitudeLongitude(Scalar const& radius,
                                                     Angle const& latitude,
                                                     Angle const& longitude);

template<quantity Scalar>
std::ostream& operator<<(
    std::ostream& out,
    SphericalCoordinates<Scalar> const& spherical_coordinates);

template<quantity Scalar>
R3Element<Scalar> operator+(R3Element<Scalar> const& right);
template<quantity Scalar>
R3Element<Scalar> operator-(R3Element<Scalar> const& right);

template<quantity Scalar>
R3Element<Scalar> operator+(R3Element<Scalar> const& left,
                            R3Element<Scalar> const& right);
template<quantity Scalar>
R3Element<Scalar> operator-(R3Element<Scalar> const& left,
                            R3Element<Scalar> const& right);

// Dimensionful multiplication `LScalar * R3Element<RScalar>` is the tensor
// product LScalar ⊗ Scalar³. Since LScalar ⊗ Scalar³ ≅ (LScalar ⊗ Scalar)³,
// the result is an R3Element<Product<LScalar, RScalar>>.
template<convertible_to_quantity LScalar, quantity RScalar>
R3Element<Product<LScalar, RScalar>> operator*(LScalar const& left,
                                               R3Element<RScalar> const& right);

template<quantity LScalar, convertible_to_quantity RScalar>
R3Element<Product<LScalar, RScalar>> operator*(R3Element<LScalar> const& left,
                                               RScalar const& right);

template<quantity LScalar, convertible_to_quantity RScalar>
R3Element<Quotient<LScalar, RScalar>> operator/(R3Element<LScalar> const& left,
                                                RScalar const& right);

// FMA for ±vector * scalar ± vector.
template<quantity LScalar, convertible_to_quantity RScalar>
R3Element<Product<LScalar, RScalar>> FusedMultiplyAdd(
    R3Element<LScalar> const& a,
    RScalar const& b,
    R3Element<Product<LScalar, RScalar>> const& c);
template<quantity LScalar, convertible_to_quantity RScalar>
R3Element<Product<LScalar, RScalar>> FusedMultiplySubtract(
    R3Element<LScalar> const& a,
    RScalar const& b,
    R3Element<Product<LScalar, RScalar>> const& c);
template<quantity LScalar, convertible_to_quantity RScalar>
R3Element<Product<LScalar, RScalar>> FusedNegatedMultiplyAdd(
    R3Element<LScalar> const& a,
    RScalar const& b,
    R3Element<Product<LScalar, RScalar>> const& c);
template<quantity LScalar, convertible_to_quantity RScalar>
R3Element<Product<LScalar, RScalar>> FusedNegatedMultiplySubtract(
    R3Element<LScalar> const& a,
    RScalar const& b,
    R3Element<Product<LScalar, RScalar>> const& c);

// FMA for ±scalar * vector ± vector.
template<convertible_to_quantity LScalar, quantity RScalar>
R3Element<Product<LScalar, RScalar>> FusedMultiplyAdd(
    LScalar const& a,
    R3Element<RScalar> const& b,
    R3Element<Product<LScalar, RScalar>> const& c);
template<convertible_to_quantity LScalar, quantity RScalar>
R3Element<Product<LScalar, RScalar>> FusedMultiplySubtract(
    LScalar const& a,
    R3Element<RScalar> const& b,
    R3Element<Product<LScalar, RScalar>> const& c);
template<convertible_to_quantity LScalar, quantity RScalar>
R3Element<Product<LScalar, RScalar>> FusedNegatedMultiplyAdd(
    LScalar const& a,
    R3Element<RScalar> const& b,
    R3Element<Product<LScalar, RScalar>> const& c);
template<convertible_to_quantity LScalar, quantity RScalar>
R3Element<Product<LScalar, RScalar>> FusedNegatedMultiplySubtract(
    LScalar const& a,
    R3Element<RScalar> const& b,
    R3Element<Product<LScalar, RScalar>> const& c);

template<quantity Scalar>
constexpr bool operator==(R3Element<Scalar> const& left,
                          R3Element<Scalar> const& right);
template<quantity Scalar>
constexpr bool operator!=(R3Element<Scalar> const& left,
                          R3Element<Scalar> const& right);

template<quantity Scalar>
R3Element<double> Normalize(R3Element<Scalar> const& r3_element);

template<quantity Scalar>
R3Element<double> NormalizeOrZero(R3Element<Scalar> const& r3_element);

template<quantity Scalar>
bool IsFinite(R3Element<Scalar> const& r3_element);

template<quantity Scalar>
std::string DebugString(R3Element<Scalar> const& r3_element);

template<quantity Scalar>
std::ostream& operator<<(std::ostream& out,
                         R3Element<Scalar> const& r3_element);

template<quantity LScalar, quantity RScalar>
R3Element<Product<LScalar, RScalar>> Cross(
    R3Element<LScalar> const& left,
    R3Element<RScalar> const& right);

template<quantity LScalar, quantity RScalar>
Product<LScalar, RScalar> Dot(R3Element<LScalar> const& left,
                              R3Element<RScalar> const& right);

// The result is in [0, π]; the function is commutative.
template<quantity LScalar, quantity RScalar>
Angle AngleBetween(R3Element<LScalar> const& left,
                   R3Element<RScalar> const& right);

// Returns the `i`th basis vector, whose `i`th coordinate is 1, and whose
// other coordinates are 0.  `i` must be in [0, 2].
R3Element<double> BasisVector(int i);

}  // export
}  // namespace internal

export using internal::AngleBetween;
export using internal::BasisVector;
export using internal::Cross;
export using internal::Dot;
export using internal::FusedNegatedMultiplyAdd;
export using internal::FusedNegatedMultiplySubtract;
export using internal::FusedMultiplyAdd;
export using internal::FusedMultiplySubtract;
export using internal::Normalize;
export using internal::NormalizeOrZero;
export using internal::R3Element;
export using internal::RadiusLatitudeLongitude;
export using internal::SphericalCoordinates;

}  // namespace _r3_element
}  // namespace geometry

namespace base {
namespace _algebra {

template<quantities::_concepts::quantity Scalar>
constexpr int dimension<geometry::_r3_element::R3Element<Scalar>, double> = 3;

}  // namespace _algebra
}  // namespace base
}  // namespace principia

#include "geometry/r3_element_body.hpp"
