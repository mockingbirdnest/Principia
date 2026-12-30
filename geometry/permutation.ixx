export module principia.geometry.permutation;

import std;

import "serialization/geometry.pb.h";

import principia.base.concepts;
import principia.base.mappable;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.quaternion;
import principia.geometry.r3_element;
import principia.geometry.rotation;
import principia.geometry.sign;
import principia.numerics.elementary_functions;
import principia.quantities.concepts;

namespace principia {
namespace geometry {
namespace _permutation {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_mappable;
using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_linear_map;
using namespace principia::geometry::_quaternion;
using namespace principia::geometry::_r3_element;
using namespace principia::geometry::_sign;
using namespace principia::quantities::_concepts;

export {

// Declare shorter names for the protocol buffer enums.
static constexpr int EVEN = serialization::Permutation::EVEN;
static constexpr int ODD = serialization::Permutation::ODD;
static constexpr int X = serialization::Permutation::X;
static constexpr int Y = serialization::Permutation::Y;
static constexpr int Z = serialization::Permutation::Z;
static constexpr int INDEX = serialization::Permutation::INDEX;

static constexpr std::uint8_t COORDINATE_MASK = (1 << 2) - 1;
static constexpr std::uint8_t INDEX_MASK = (1 << 3) - 1;

static_assert((X & COORDINATE_MASK) == X);
static_assert((Y & COORDINATE_MASK) == Y);
static_assert((Z & COORDINATE_MASK) == Z);
static_assert(INDEX == 3 * 2);

// Danger, Will Robinson!  These enums are stored in the serialized
// representation.  Any change to the formulae below is likely to make it
// impossible to read existing files.
enum class EvenPermutation {
  XYZ = EVEN + (X << X * 2) + (Y << Y * 2) + (Z << Z * 2) + (0 << INDEX),
  YZX = EVEN + (Y << X * 2) + (Z << Y * 2) + (X << Z * 2) + (1 << INDEX),
  ZXY = EVEN + (Z << X * 2) + (X << Y * 2) + (Y << Z * 2) + (2 << INDEX),
};

enum class OddPermutation {
  XZY = ODD + (X << X * 2) + (Z << Y * 2) + (Y << Z * 2) + (3 << INDEX),
  ZYX = ODD + (Z << X * 2) + (Y << Y * 2) + (X << Z * 2) + (4 << INDEX),
  YXZ = ODD + (Y << X * 2) + (X << Y * 2) + (Z << Z * 2) + (5 << INDEX),
};

// A permutation of the coordinates. Obviously not coordinate-free, but
// practical.  There are no precision losses when composing or applying
// permutations.
template<typename FromFrame, typename ToFrame>
class Permutation : public LinearMap<Permutation<FromFrame, ToFrame>,
                                     FromFrame, ToFrame> {
 public:
  using CoordinatePermutation =
      std::conditional_t<FromFrame::handedness == ToFrame::handedness,
                         EvenPermutation,
                         OddPermutation>;

  explicit Permutation(CoordinatePermutation coordinate_permutation);

  Sign Determinant() const;

  // Only use for interchange.
  CoordinatePermutation coordinate_permutation() const;

  Permutation<ToFrame, FromFrame> Inverse() const;

  template<quantity Scalar>
  Vector<Scalar, ToFrame> operator()(
      Vector<Scalar, FromFrame> const& vector) const;

  template<quantity Scalar>
  Bivector<Scalar, ToFrame> operator()(
      Bivector<Scalar, FromFrame> const& bivector) const;

  template<quantity Scalar>
  Trivector<Scalar, ToFrame> operator()(
      Trivector<Scalar, FromFrame> const& trivector) const;

  template<typename T>
  typename Mappable<Permutation, T>::type operator()(T const& t) const;

  template<template<typename, typename> typename LinearMap>
  LinearMap<FromFrame, ToFrame> Forget() const;
  template<template<typename, typename, typename> typename ConformalMap>
  ConformalMap<double, FromFrame, ToFrame> Forget() const;

  static Permutation Identity()
    requires(FromFrame::handedness == ToFrame::handedness);

  void WriteToMessage(not_null<serialization::LinearMap*> message) const;
  static Permutation ReadFromMessage(serialization::LinearMap const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

  void WriteToMessage(not_null<serialization::Permutation*> message) const;
  static Permutation ReadFromMessage(serialization::Permutation const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

 public:
  // TODO(phl): This used to be private, but it's convenient for operating on
  // R3Elements representing the principal moments of inertia.  Revert when we
  // have proper transformations for the inertia tensor.
  template<quantity Scalar>
  R3Element<Scalar> operator()(R3Element<Scalar> const& r3_element) const;

 private:
  Quaternion MakeQuaternion() const;

  CoordinatePermutation coordinate_permutation_;

  template<typename From, typename Through, typename To>
  friend Permutation<From, To> operator*(
      Permutation<Through, To> const& left,
      Permutation<From, Through> const& right);

  template<typename From, typename To>
  friend std::ostream& operator<<(std::ostream& out,
                                  Permutation<From, To> const& permutation);
};

template<typename FromFrame, typename ThroughFrame, typename ToFrame>
Permutation<FromFrame, ToFrame> operator*(
    Permutation<ThroughFrame, ToFrame> const& left,
    Permutation<FromFrame, ThroughFrame> const& right);

template<typename FromFrame, typename ToFrame>
std::ostream& operator<<(std::ostream& out,
                         Permutation<FromFrame, ToFrame> const& permutation);

}  // export
}  // namespace internal

export using internal::EvenPermutation;
export using internal::OddPermutation;
export using internal::Permutation;

}  // namespace _permutation
}  // namespace geometry
}  // namespace principia

#include "geometry/permutation_body.hpp"
