export module principia.geometry.grassmann;

import std;

import "absl/log/check.h";
import "serialization/geometry.pb.h";

import principia.base.algebra;
import principia.base.concepts;
import principia.base.not_constructible;
import principia.base.not_null;
import principia.geometry.r3_element;
import principia.geometry.sign;
import principia.numerics.elementary_functions;
import principia.quantities.concepts;
import principia.quantities.quantities;

// We use ostream for logging purposes.
namespace principia {
namespace geometry {
namespace _grassmann {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_concepts;
using namespace principia::base::_not_null;
using namespace principia::geometry::_r3_element;
using namespace principia::quantities::_concepts;
using namespace principia::quantities::_quantities;

export {

// A wrapper around an integer representing the rank of a multivector.  Useful
// for passing the rank in a template parameter pack.
template<int rank_>
struct Rank {
  static constexpr int rank = rank_;
};

// A multivector of rank `rank` on a three-dimensional real inner product
// space bearing the dimensionality of `Scalar`, i.e., an element of
// ⋀ⁿ Scalar³. Do not use this type for `rank == 0` (scalars), use the `Scalar`
// type directly instead.
// `Frame` represents a reference frame together with an orthonormal basis.
template<quantity Scalar, typename Frame, int rank>
class Multivector;

template<quantity Scalar, typename Frame>
class Multivector<Scalar, Frame, 1> final {
 public:
  static constexpr int dimension = 3;

  constexpr Multivector() = default;
  explicit Multivector(R3Element<Scalar> const& coordinates);

  friend constexpr bool operator==(Multivector const& left,
                                   Multivector const& right) = default;
  friend constexpr bool operator!=(Multivector const& left,
                                   Multivector const& right) = default;

  Multivector& operator+=(Multivector const& right);
  Multivector& operator-=(Multivector const& right);
  Multivector& operator*=(double right);
  Multivector& operator/=(double right);

  R3Element<Scalar> const& coordinates() const;
  Scalar Norm() const;
  Square<Scalar> Norm²() const;

  template<quantity S>
  Multivector OrthogonalizationAgainst(
      Multivector<S, Frame, 1> const& multivector) const;

  void WriteToMessage(
      not_null<serialization::Multivector*> message) const;
  static Multivector ReadFromMessage(serialization::Multivector const& message)
    requires serializable<Frame>;

 private:
  R3Element<Scalar> coordinates_;

  template<quantity S, typename F, int r>
  friend class Multivector;
};

template<quantity Scalar, typename Frame>
class Multivector<Scalar, Frame, 2> final {
 public:
  static constexpr int dimension = 3;

  constexpr Multivector() = default;
  explicit Multivector(R3Element<Scalar> const& coordinates);

  friend constexpr bool operator==(Multivector const& left,
                                   Multivector const& right) = default;
  friend constexpr bool operator!=(Multivector const& left,
                                   Multivector const& right) = default;

  Multivector& operator+=(Multivector const& right);
  Multivector& operator-=(Multivector const& right);
  Multivector& operator*=(double right);
  Multivector& operator/=(double right);

  R3Element<Scalar> const& coordinates() const;
  Scalar Norm() const;
  Square<Scalar> Norm²() const;

  template<quantity S>
  Multivector OrthogonalizationAgainst(
      Multivector<S, Frame, 2> const& multivector) const;

  void WriteToMessage(not_null<serialization::Multivector*> message) const;
  static Multivector ReadFromMessage(serialization::Multivector const& message)
    requires serializable<Frame>;

 private:
  R3Element<Scalar> coordinates_;

  template<quantity S, typename F, int r>
  friend class Multivector;
};

template<quantity Scalar, typename Frame>
class Multivector<Scalar, Frame, 3> final {
 public:
  static constexpr int dimension = 1;

  constexpr Multivector() = default;
  explicit Multivector(Scalar const& coordinates);

  friend bool constexpr operator==(Multivector const& left,
                                   Multivector const& right) = default;
  friend bool constexpr operator!=(Multivector const& left,
                                   Multivector const& right) = default;

  Multivector& operator+=(Multivector const& right);
  Multivector& operator-=(Multivector const& right);
  Multivector& operator*=(double right);
  Multivector& operator/=(double right);

  Scalar const& coordinates() const;
  Scalar Norm() const;
  Square<Scalar> Norm²() const;

  void WriteToMessage(not_null<serialization::Multivector*> message) const;
  static Multivector ReadFromMessage(serialization::Multivector const& message)
    requires serializable<Frame>;

 private:
  Scalar coordinates_;
};

template<quantity Scalar, typename Frame>
using Vector = Multivector<Scalar, Frame, 1>;
template<quantity Scalar, typename Frame>
using Bivector = Multivector<Scalar, Frame, 2>;
template<quantity Scalar, typename Frame>
using Trivector = Multivector<Scalar, Frame, 3>;

template<quantity LScalar, quantity RScalar, typename Frame>
Product<LScalar, RScalar> InnerProduct(Vector<LScalar, Frame> const& left,
                                       Vector<RScalar, Frame> const& right);
template<quantity LScalar, quantity RScalar, typename Frame>
Product<LScalar, RScalar> InnerProduct(Bivector<LScalar, Frame> const& left,
                                       Bivector<RScalar, Frame> const& right);
template<quantity LScalar, quantity RScalar, typename Frame>
Product<LScalar, RScalar> InnerProduct(Trivector<LScalar, Frame> const& left,
                                       Trivector<RScalar, Frame> const& right);

template<quantity LScalar, quantity RScalar, typename Frame>
Bivector<Product<LScalar, RScalar>, Frame> Wedge(
    Vector<LScalar, Frame> const& left,
    Vector<RScalar, Frame> const& right);
template<quantity LScalar, quantity RScalar, typename Frame>
Trivector<Product<LScalar, RScalar>, Frame> Wedge(
    Bivector<LScalar, Frame> const& left,
    Vector<RScalar, Frame> const& right);
template<quantity LScalar, quantity RScalar, typename Frame>
Trivector<Product<LScalar, RScalar>, Frame> Wedge(
    Vector<LScalar, Frame> const& left,
    Bivector<RScalar, Frame> const& right);

// Lie bracket on 𝑉 ∧ 𝑉 ≅ 𝖘𝔬(𝑉).
template<quantity LScalar, quantity RScalar, typename Frame>
Bivector<Product<LScalar, RScalar>, Frame> Commutator(
    Bivector<LScalar, Frame> const& left,
    Bivector<RScalar, Frame> const& right);

// Returns multivector / ‖multivector‖.
template<quantity Scalar, typename Frame, int rank>
  requires (rank >= 1 && rank <= 3)
Multivector<double, Frame, rank> Normalize(
    Multivector<Scalar, Frame, rank> const& multivector);

// Same as above, but returns the zero multivector if its argument is zero.
template<quantity Scalar, typename Frame, int rank>
  requires (rank >= 1 && rank <= 3)
Multivector<double, Frame, rank> NormalizeOrZero(
    Multivector<Scalar, Frame, rank> const& multivector);

// Left action of 𝑉 ∧ 𝑉 ≅ 𝖘𝔬(𝑉) on 𝑉.
template<quantity LScalar, quantity RScalar, typename Frame>
Vector<Product<LScalar, RScalar>, Frame> operator*(
    Bivector<LScalar, Frame> const& left,
    Vector<RScalar, Frame> const& right);

// Right action of 𝑉 ∧ 𝑉 ≅ 𝖘𝔬(𝑉) on 𝑉* ≅ 𝑉.
template<quantity LScalar, quantity RScalar, typename Frame>
Vector<Product<LScalar, RScalar>, Frame> operator*(
    Vector<LScalar, Frame> const& left,
    Bivector<RScalar, Frame> const& right);

// The result is in [0, π]; the function is commutative.
template<quantity LScalar, quantity RScalar, typename Frame>
Angle AngleBetween(Vector<LScalar, Frame> const& v,
                   Vector<RScalar, Frame> const& w);

// The result is in [0, π]; the function is commutative.
template<quantity LScalar, quantity RScalar, typename Frame>
Angle AngleBetween(Bivector<LScalar, Frame> const& v,
                   Bivector<RScalar, Frame> const& w);

// The result is in [-π, π]; the function is anticommutative, the result is in
// [0, π] if `InnerProduct(Wedge(v, w), positive) >= 0`.
template<quantity LScalar, quantity RScalar, quantity PScalar, typename Frame>
Angle OrientedAngleBetween(Vector<LScalar, Frame> const& v,
                           Vector<RScalar, Frame> const& w,
                           Bivector<PScalar, Frame> const& positive);

// The result is in [-π, π]; the function is anticommutative, the result is in
// [0, π] if `InnerProduct(Commutator(v, w), positive) >= 0`.
template<quantity LScalar, quantity RScalar, quantity PScalar, typename Frame>
Angle OrientedAngleBetween(Bivector<LScalar, Frame> const& v,
                           Bivector<RScalar, Frame> const& w,
                           Bivector<PScalar, Frame> const& positive);

template<quantity LScalar, quantity RScalar, typename Frame>
Vector<Product<LScalar, RScalar>, Frame> operator*(
    Bivector<LScalar, Frame> const& left,
    Trivector<RScalar, Frame> const& right);
template<quantity LScalar, quantity RScalar, typename Frame>
Vector<Product<LScalar, RScalar>, Frame> operator*(
    Trivector<LScalar, Frame> const& left,
    Bivector<RScalar, Frame> const& right);
template<quantity LScalar, quantity RScalar, typename Frame>
Bivector<Product<LScalar, RScalar>, Frame> operator*(
    Vector<LScalar, Frame> const& left,
    Trivector<RScalar, Frame> const& right);
template<quantity LScalar, quantity RScalar, typename Frame>
Bivector<Product<LScalar, RScalar>, Frame> operator*(
    Trivector<LScalar, Frame> const& left,
    Vector<RScalar, Frame> const& right);

template<quantity Scalar, typename Frame, int rank>
Multivector<Scalar, Frame, rank> operator+(
    Multivector<Scalar, Frame, rank> const& right);
template<quantity Scalar, typename Frame, int rank>
Multivector<Scalar, Frame, rank> operator-(
    Multivector<Scalar, Frame, rank> const& right);

template<quantity Scalar, typename Frame, int rank>
Multivector<Scalar, Frame, rank> operator+(
    Multivector<Scalar, Frame, rank> const& left,
    Multivector<Scalar, Frame, rank> const& right);
template<quantity Scalar, typename Frame, int rank>
Multivector<Scalar, Frame, rank> operator-(
    Multivector<Scalar, Frame, rank> const& left,
    Multivector<Scalar, Frame, rank> const& right);

template<convertible_to_quantity LScalar, quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> operator*(
    LScalar const& left,
    Multivector<RScalar, Frame, rank> const& right);

template<quantity LScalar, convertible_to_quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> operator*(
    Multivector<LScalar, Frame, rank> const& left,
    RScalar const& right);

template<quantity LScalar, convertible_to_quantity RScalar,
         typename Frame, int rank>
Multivector<Quotient<LScalar, RScalar>, Frame, rank> operator/(
    Multivector<LScalar, Frame, rank> const& left,
    RScalar const& right);

template<quantity LScalar, convertible_to_quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> FusedMultiplyAdd(
    Multivector<LScalar, Frame, rank> const& a,
    RScalar const& b,
    Multivector<Product<LScalar, RScalar>, Frame, rank> const& c);
template<quantity LScalar, convertible_to_quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> FusedMultiplySubtract(
    Multivector<LScalar, Frame, rank> const& a,
    RScalar const& b,
    Multivector<Product<LScalar, RScalar>, Frame, rank> const& c);
template<quantity LScalar, convertible_to_quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> FusedNegatedMultiplyAdd(
    Multivector<LScalar, Frame, rank> const& a,
    RScalar const& b,
    Multivector<Product<LScalar, RScalar>, Frame, rank> const& c);
template<quantity LScalar, convertible_to_quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank>
FusedNegatedMultiplySubtract(
    Multivector<LScalar, Frame, rank> const& a,
    RScalar const& b,
    Multivector<Product<LScalar, RScalar>, Frame, rank> const& c);

template<convertible_to_quantity LScalar, quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> FusedMultiplyAdd(
    LScalar const& a,
    Multivector<RScalar, Frame, rank> const& b,
    Multivector<Product<LScalar, RScalar>, Frame, rank> const& c);
template<convertible_to_quantity LScalar, quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> FusedMultiplySubtract(
    LScalar const& a,
    Multivector<RScalar, Frame, rank> const& b,
    Multivector<Product<LScalar, RScalar>, Frame, rank> const& c);
template<convertible_to_quantity LScalar, quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> FusedNegatedMultiplyAdd(
    LScalar const& a,
    Multivector<RScalar, Frame, rank> const& b,
    Multivector<Product<LScalar, RScalar>, Frame, rank> const& c);
template<convertible_to_quantity LScalar, quantity RScalar,
         typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank>
FusedNegatedMultiplySubtract(
    LScalar const& a,
    Multivector<RScalar, Frame, rank> const& b,
    Multivector<Product<LScalar, RScalar>, Frame, rank> const& c);

template<quantity Scalar, typename Frame, int rank>
bool IsFinite(Multivector<Scalar, Frame, rank> const& multivector);

template<quantity Scalar, typename Frame, int rank>
std::string DebugString(Multivector<Scalar, Frame, rank> const& multivector);

template<quantity Scalar, typename Frame, int rank>
std::ostream& operator<<(std::ostream& out,
                         Multivector<Scalar, Frame, rank> const& multivector);

// Beware!  This tag should only be used in places that can operate on symmetric
// bilinear forms on multivectors of any rank, but not on fully general
// symmetric bilinear forms.  Other places should use the specific names
// declared in `symmetric_bilinear_form.hpp`, or the parameters of the
// unspecialized template.
// NOTE(phl): With P2989R3, we could use the template itself as a tag.
struct MultivectorTag;

}  // export
}  // namespace internal

export using internal::AngleBetween;
export using internal::Bivector;
export using internal::Commutator;
export using internal::FusedMultiplyAdd;
export using internal::FusedMultiplySubtract;
export using internal::FusedNegatedMultiplyAdd;
export using internal::FusedNegatedMultiplySubtract;
export using internal::InnerProduct;
export using internal::Multivector;
export using internal::MultivectorTag;
export using internal::Normalize;
export using internal::NormalizeOrZero;
export using internal::OrientedAngleBetween;
export using internal::Rank;
export using internal::Trivector;
export using internal::Vector;
export using internal::Wedge;

}  // namespace _grassmann
}  // namespace geometry

namespace base {
namespace _algebra {

template<quantities::_concepts::quantity Scalar, typename Frame, int rank>
constexpr int
    dimension<geometry::_grassmann::Multivector<Scalar, Frame, rank>, double> =
        geometry::_grassmann::Multivector<Scalar, Frame, rank>::dimension;

}  // namespace _algebra
}  // namespace base
}  // namespace principia

#include "geometry/grassmann_body.hpp"
