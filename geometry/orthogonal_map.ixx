export module principia.geometry.orthogonal_map;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "serialization/geometry.pb.h";

import "base/macros.hpp";  // 🧙 For FORWARD_DECLARE.

import principia.base.algebra;
import principia.base.concepts;
import principia.base.mappable;
import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.quaternion;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.quantities.concepts;
import principia.quantities.serialization;

import principia.base.algebra;
import principia.base.concepts;
import principia.base.mappable;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.quaternion;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.quantities.concepts;

import principia.base.concepts;
import principia.base.mappable;
import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.quaternion;
import principia.geometry.sign;
import principia.quantities.concepts;

import principia.base.concepts;
import principia.base.mappable;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.quaternion;
import principia.geometry.r3_element;
import principia.geometry.r3x3_matrix;
import principia.geometry.sign;
import principia.numerics.elementary_functions;
import principia.quantities.concepts;
import principia.quantities.quantities;

import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.quaternion;
import principia.geometry.r3_element;
import principia.geometry.sign;
import principia.quantities.concepts;
import principia.quantities.quantities;

import std;

import "absl/log/log.h";
import "serialization/geometry.pb.h";

import principia.base.algebra;
import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.r3x3_matrix;
import principia.numerics.elementary_functions;
import principia.quantities.concepts;
import principia.quantities.quantities;


namespace principia {
namespace geometry {

FORWARD_DECLARE(TEMPLATE(quantities::_concepts::convertible_to_quantity Scalar,
                         typename FromFrame,
                         typename ToFrame) class,
                ConformalMap,
                FROM(conformal_map));
FORWARD_DECLARE(TEMPLATE(typename FromFrame, typename ToFrame) class,
                Identity,
                FROM(identity),
                INTO(orthogonal_map));
FORWARD_DECLARE(TEMPLATE(typename FromFrame, typename ToFrame) class,
                Permutation,
                FROM(permutation),
                INTO(orthogonal_map));
FORWARD_DECLARE(TEMPLATE(typename FromFrame, typename ToFrame) class,
                Rotation,
                FROM(rotation),
                INTO(orthogonal_map));
FORWARD_DECLARE(TEMPLATE(typename FromFrame, typename ToFrame) class,
                Signature,
                FROM(signature),
                INTO(orthogonal_map));
FORWARD_DECLARE(TEMPLATE(quantities::_concepts::quantity Scalar,
                         typename Tag,
                         typename... Parameters) class,
                SymmetricBilinearForm,
                FROM(symmetric_bilinear_form),
                INTO(orthogonal_map));

class ConformalMapTest;
class OrthogonalMapTest;

namespace _orthogonal_map {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_mappable;
using namespace principia::base::_not_null;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_linear_map;
using namespace principia::geometry::_quaternion;
using namespace principia::geometry::_sign;
using namespace principia::quantities::_concepts;

export {

// An orthogonal map between the inner product spaces `FromFrame` and
// `ToFrame`, as well as the induced maps on the exterior algebra.
// The orthogonal map is modeled as a rotoinversion.
template<typename FromFrame, typename ToFrame>
class OrthogonalMap : public LinearMap<OrthogonalMap<FromFrame, ToFrame>,
                                       FromFrame, ToFrame> {
 public:
  Sign Determinant() const;

  Rotation<FromFrame, ToFrame> AsRotation() const
    requires(FromFrame::handedness == ToFrame::handedness);

  OrthogonalMap<ToFrame, FromFrame> Inverse() const;

  template<quantity Scalar>
  Vector<Scalar, ToFrame> operator()(
      Vector<Scalar, FromFrame> const& vector) const;

  template<quantity Scalar>
  Bivector<Scalar, ToFrame> operator()(
      Bivector<Scalar, FromFrame> const& bivector) const;

  template<quantity Scalar>
  Trivector<Scalar, ToFrame> operator()(
      Trivector<Scalar, FromFrame> const& trivector) const;

  template<quantity Scalar, int rank>
  SymmetricBilinearForm<Scalar, MultivectorTag, ToFrame, Rank<rank>>
  operator()(SymmetricBilinearForm<
                 Scalar,
                 MultivectorTag, FromFrame, Rank<rank>> const& form) const;

  template<typename T>
  typename Mappable<OrthogonalMap, T>::type operator()(T const& t) const;

  template<template<typename, typename> typename ConformalMap>
  ConformalMap<FromFrame, ToFrame> Forget() const;
  template<template<typename, typename, typename> typename ConformalMap>
  ConformalMap<double, FromFrame, ToFrame> Forget() const;

  static OrthogonalMap Identity()
    requires(FromFrame::handedness == ToFrame::handedness);

  void WriteToMessage(not_null<serialization::LinearMap*> message) const;
  static OrthogonalMap ReadFromMessage(serialization::LinearMap const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

  void WriteToMessage(not_null<serialization::OrthogonalMap*> message) const;
  static OrthogonalMap ReadFromMessage(
      serialization::OrthogonalMap const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

 private:
  explicit OrthogonalMap(Quaternion const& quaternion);

  using IntermediateFrame = Frame<struct IntermediateFrameTag,
                                  ToFrame::motion,
                                  ToFrame::handedness>;

  static constexpr Signature<FromFrame, IntermediateFrame> MakeSignature();
  Rotation<IntermediateFrame, ToFrame> MakeRotation() const;

  Quaternion quaternion_;

  static constexpr Sign determinant_ =
      FromFrame::handedness == ToFrame::handedness ? Sign::Positive()
                                                   : Sign::Negative();

  template<typename From, typename To>
  friend class OrthogonalMap;
  template<convertible_to_quantity Scalar, typename From, typename To>
  friend class _conformal_map::ConformalMap;
  template<typename From, typename To>
  friend class _identity::Identity;
  template<typename From, typename To>
  friend class _permutation::Permutation;
  template<typename From, typename To>
  friend class _rotation::Rotation;
  template<typename From, typename To>
  friend class _signature::Signature;

  template<typename From, typename Through, typename To>
  friend OrthogonalMap<From, To> operator*(
      OrthogonalMap<Through, To> const& left,
      OrthogonalMap<From, Through> const& right);

  template<typename From, typename To>
  friend bool IsFinite(OrthogonalMap<From, To> const& orthogonal_map);

  template<typename From, typename To>
  friend std::ostream& operator<<(
      std::ostream& out,
      OrthogonalMap<From, To> const& orthogonal_map);

  friend class geometry::ConformalMapTest;
  friend class geometry::OrthogonalMapTest;
};

template<typename FromFrame, typename ThroughFrame, typename ToFrame>
OrthogonalMap<FromFrame, ToFrame> operator*(
    OrthogonalMap<ThroughFrame, ToFrame> const& left,
    OrthogonalMap<FromFrame, ThroughFrame> const& right);

template<typename FromFrame, typename ToFrame>
bool IsFinite(OrthogonalMap<FromFrame, ToFrame> const& orthogonal_map);

template<typename FromFrame, typename ToFrame>
std::ostream& operator<<(
    std::ostream& out,
    OrthogonalMap<FromFrame, ToFrame> const& orthogonal_map);

}  // export
}  // namespace internal

export using internal::OrthogonalMap;

}  // namespace _orthogonal_map
}  // namespace geometry
}  // namespace principia

#include "geometry/conformal_map.hpp"
#include "geometry/rotation.hpp"
#include "geometry/signature.hpp"
#include "geometry/symmetric_bilinear_form.hpp"

#include "geometry/orthogonal_map_body.hpp"
