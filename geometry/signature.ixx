export module principia.geometry.signature;

import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.grassmann;
import principia.geometry.linear_map;
import principia.geometry.orthogonal_map;
import principia.geometry.quaternion;
import principia.geometry.r3_element;
import principia.geometry.rotation;
import principia.geometry.sign;
import principia.quantities.concepts;
import principia.quantities.quantities;

namespace principia {
namespace geometry {

FORWARD_DECLARE(TEMPLATE(quantities::_concepts::quantity Scalar,
                         typename Tag,
                         typename... Parameters) class,
                SymmetricBilinearForm,
                FROM(symmetric_bilinear_form),
                INTO(signature));

namespace _signature {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_linear_map;
using namespace principia::geometry::_sign;
using namespace principia::quantities::_concepts;
using namespace principia::quantities::_quantities;

export {

struct DeduceSignPreservingOrientation final {};
struct DeduceSignReversingOrientation final {};

// A coordinate change whose matrix is a signature matrix, i.e., a diagonal
// matrix with ±1 on the diagonal.  There are 8 possible signatures: the
// identity 𝟙, the central inversion -𝟙, the 180° rotations around all three
// axes, and the reflections across the planes orthogonal to all three axes.
template<typename FromFrame, typename ToFrame>
class Signature : public LinearMap<Signature<FromFrame, ToFrame>,
                                   FromFrame, ToFrame> {
 public:
  using DeduceSign =
      std::conditional_t<FromFrame::handedness == ToFrame::handedness,
                         DeduceSignPreservingOrientation,
                         DeduceSignReversingOrientation>;

  constexpr Signature(Sign x, Sign y, DeduceSign z);
  constexpr Signature(Sign x, DeduceSign y, Sign z);
  constexpr Signature(DeduceSign x, Sign y, Sign z);

  constexpr Sign Determinant() const;

  template<typename F = FromFrame,
           typename T = ToFrame>
    requires(F::handedness == T::handedness)
  static constexpr Signature Identity();

  template<typename F = FromFrame,
           typename T = ToFrame>
    requires(F::handedness != T::handedness)
  static constexpr Signature CentralInversion();

  constexpr Signature<ToFrame, FromFrame> Inverse() const;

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

  template<template<typename, typename> typename LinearMap>
  LinearMap<FromFrame, ToFrame> Forget() const;
  template<template<typename, typename, typename> typename ConformalMap>
  ConformalMap<double, FromFrame, ToFrame> Forget() const;

  void WriteToMessage(not_null<serialization::LinearMap*> message) const;
  static Signature ReadFromMessage(serialization::LinearMap const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

  void WriteToMessage(not_null<serialization::Signature*> message) const;
  static Signature ReadFromMessage(serialization::Signature const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;

 private:
  constexpr Signature(Sign x, Sign y, Sign z);

  Sign x_;
  Sign y_;
  Sign z_;

  static constexpr Sign determinant_ =
      FromFrame::handedness == ToFrame::handedness ? Sign::Positive()
                                                   : Sign::Negative();

  template<typename From, typename To>
  friend class Signature;

  template<typename From, typename Through, typename To>
  friend Signature<From, To> operator*(Signature<Through, To> const& left,
                                       Signature<From, Through> const& right);

  template<typename From, typename To>
  friend std::ostream& operator<<(std::ostream& out,
                                  Signature<From, To> const& signature);
};

template<typename FromFrame, typename ThroughFrame, typename ToFrame>
Signature<FromFrame, ToFrame> operator*(
    Signature<ThroughFrame, ToFrame> const& left,
    Signature<FromFrame, ThroughFrame> const& right);

template<typename FromFrame, typename ToFrame>
std::ostream& operator<<(std::ostream& out,
                         Signature<FromFrame, ToFrame> const& signature);

}  // export
}  // namespace internal

export using internal::DeduceSignPreservingOrientation;
export using internal::DeduceSignReversingOrientation;
export using internal::Signature;

}  // namespace _signature
}  // namespace geometry
}  // namespace principia

#include "geometry/signature_body.hpp"
