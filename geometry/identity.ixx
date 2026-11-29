export module principia.geometry.identity;

import "absl/log/check.h";
import "base/macros.hpp";  // 🧙 For FORWARD_DECLARE.
import "serialization/geometry.pb.h";

import principia.base.concepts;
import principia.base.mappable;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.orthogonal_map;
import principia.geometry.r3_element;
import principia.geometry.sign;
import principia.quantities.concepts;

namespace principia {
namespace geometry {

FORWARD_DECLARE(TEMPLATE(quantities::_concepts::quantity Scalar,
                         typename Tag,
                         typename... Parameters) class,
                SymmetricBilinearForm,
                FROM(symmetric_bilinear_form),
                INTO(identity));

namespace _identity {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_mappable;
using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_linear_map;
using namespace principia::geometry::_r3_element;
using namespace principia::geometry::_sign;
using namespace principia::quantities::_concepts;

export {

// The identity map.
template<typename FromFrame, typename ToFrame>
class Identity : public LinearMap<Identity<FromFrame, ToFrame>,
                                  FromFrame, ToFrame> {
  static_assert(FromFrame::handedness == ToFrame::handedness,
                "Cannot identity frames with different handedness");

 public:
  Identity() = default;

  Sign Determinant() const;

  Identity<ToFrame, FromFrame> Inverse() const;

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
  typename Mappable<Identity, T>::type operator()(T const& t) const;

  template<template<typename, typename> typename LinearMap>
  LinearMap<FromFrame, ToFrame> Forget() const;
  template<template<typename, typename, typename> typename ConformalMap>
  ConformalMap<double, FromFrame, ToFrame> Forget() const;

  void WriteToMessage(not_null<serialization::LinearMap*> message) const;
  static Identity ReadFromMessage(serialization::LinearMap const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

  void WriteToMessage(not_null<serialization::Identity*> message) const;
  static Identity ReadFromMessage(serialization::Identity const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

 private:
  template<quantity Scalar>
  R3Element<Scalar> operator()(R3Element<Scalar> const& r3_element) const;
};

template<typename FromFrame, typename ThroughFrame, typename ToFrame>
Identity<FromFrame, ToFrame> operator*(
    Identity<ThroughFrame, ToFrame> const& left,
    Identity<FromFrame, ThroughFrame> const& right);

template<typename FromFrame, typename ToFrame>
std::ostream& operator<<(std::ostream& out,
                         Identity<FromFrame, ToFrame> const& identity);

}  // export
}  // namespace internal

export using internal::Identity;

}  // namespace _identity
}  // namespace geometry
}  // namespace principia

#include "geometry/identity_body.hpp"
