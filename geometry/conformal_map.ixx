export module principia.geometry.conformal_map;

import "absl/log/check.h";
import "base/macros.hpp";  // 🧙 For FORWARD_DECLARE.

import principia.base.algebra;
import principia.base.concepts;
import principia.base.mappable;
import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.quaternion;
import principia.geometry.orthogonal_map;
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

namespace principia {
namespace geometry {

FORWARD_DECLARE(TEMPLATE(quantities::_concepts::convertible_to_quantity Scalar,
                         typename FromFrame,
                         typename ToFrame) class,
                Homothecy,
                FROM(homothecy),
                INTO(conformal_map));
FORWARD_DECLARE(TEMPLATE(typename FromFrame, typename ToFrame) class,
                OrthogonalMap,
                FROM(orthogonal_map),
                INTO(conformal_map));

namespace _conformal_map {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_concepts;
using namespace principia::base::_mappable;
using namespace principia::base::_not_null;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_linear_map;
using namespace principia::geometry::_quaternion;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_signature;
using namespace principia::geometry::_space;
using namespace principia::quantities::_concepts;

export {

// This is really a *linear* conformal map, but we don't call it
// LinearConformalMap because that's a mouthful.
template<convertible_to_quantity Scalar, typename FromFrame, typename ToFrame>
class ConformalMap : public LinearMap<ConformalMap<Scalar, FromFrame, ToFrame>,
                                      FromFrame, ToFrame> {
 public:
  // The only way to construct conformal maps is as a product of conformal maps
  // obtained by forgetting other linear maps.

  Scalar scale() const;

  Cube<Scalar> Determinant() const;

  ConformalMap<Inverse<Scalar>, ToFrame, FromFrame> Inverse() const;

  static ConformalMap Identity()
    requires(std::is_floating_point_v<Scalar> || std::is_integral_v<Scalar>);

  template<quantity VScalar>
  Vector<Product<VScalar, Scalar>, ToFrame> operator()(
      Vector<VScalar, FromFrame> const& vector) const;

  AngularVelocity<ToFrame> operator()(
      AngularVelocity<FromFrame> const& angular_velocity) const;

  template<typename T>
  typename Mappable<ConformalMap, T>::type operator()(T const& t) const;

  // This is the orthogonal map that applies to multivectors that are once
  // contravariant, once covariant.
  OrthogonalMap<FromFrame, ToFrame> orthogonal_map¹₁() const;

  void WriteToMessage(not_null<serialization::LinearMap*> message) const;
  static ConformalMap ReadFromMessage(serialization::LinearMap const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

  void WriteToMessage(not_null<serialization::ConformalMap*> message) const;
  static ConformalMap ReadFromMessage(
      serialization::ConformalMap const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

 private:
  ConformalMap(Scalar const& scale,
               Quaternion const& quaternion);

  using RotatedAndSignedFrame = Frame<struct RotatedAndSignedFrameTag,
                                      ToFrame::motion,
                                      ToFrame::handedness>;
  using SignedFrame = Frame<struct SignedFrameTag,
                            ToFrame::motion,
                            ToFrame::handedness>;

  static constexpr Signature<FromFrame, SignedFrame> MakeSignature();
  Rotation<SignedFrame, RotatedAndSignedFrame> MakeRotation() const;
  Homothecy<Scalar, RotatedAndSignedFrame, ToFrame> MakeHomothecy() const;

  Scalar scale_;
  Quaternion quaternion_;

  template<convertible_to_quantity S, typename From, typename To>
  friend class ConformalMap;
  template<convertible_to_quantity S, typename From, typename To>
  friend class _homothecy::Homothecy;
  template<typename From, typename To>
  friend class _orthogonal_map::OrthogonalMap;

  template<convertible_to_quantity L, convertible_to_quantity R,
           typename From, typename Through, typename To>
  friend ConformalMap<Product<L, R>, From, To> operator*(
      ConformalMap<L, Through, To> const& left,
      ConformalMap<R, From, Through> const& right);

  template<convertible_to_quantity S, typename From, typename To>
  friend std::ostream& operator<<(
      std::ostream& out,
      ConformalMap<S, From, To> const& conformal_map);
};

template<convertible_to_quantity LScalar, convertible_to_quantity RScalar,
         typename FromFrame, typename ThroughFrame, typename ToFrame>
ConformalMap<Product<LScalar, RScalar>, FromFrame, ToFrame> operator*(
    ConformalMap<LScalar, ThroughFrame, ToFrame> const& left,
    ConformalMap<RScalar, FromFrame, ThroughFrame> const& right);

template<convertible_to_quantity Scalar, typename FromFrame, typename ToFrame>
std::ostream& operator<<(
    std::ostream& out,
    ConformalMap<Scalar, FromFrame, ToFrame> const& conformal_map);

}  // export
}  // namespace internal

export using internal::ConformalMap;

}  // namespace _conformal_map
}  // namespace geometry
}  // namespace principia

#include "geometry/homothecy.hpp"

#include "geometry/conformal_map_body.hpp"
