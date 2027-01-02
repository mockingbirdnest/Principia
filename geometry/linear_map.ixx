export module principia.geometry.linear_map;

import "serialization/geometry.pb.h";

import principia.base.concepts;
import principia.base.mappable;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.quantities.concepts;

namespace principia {
namespace geometry {
namespace _linear_map {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_mappable;
using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::quantities::_concepts;

export {

template<typename Map, typename FromFrame, typename ToFrame>
class LinearMap {
 public:
  virtual ~LinearMap() = default;

  friend bool operator==(LinearMap const& left,
                         LinearMap const& right) = default;
  friend bool operator!=(LinearMap const& left,
                         LinearMap const& right) = default;

  // The contract of linear maps.  All subclasses must implement these functions
  // lest they go into infinite loops or trigger weird compilation errors.  In
  // C++23, we'll want to use concepts.

  static Map Identity();

  // Our vectors are effectively contravariant.  Note that only orthogonal maps
  // operate on bivectors, trivectors, and symmetric bilinear forms because we
  // do not want to distinguish their possible co/contravariance.
  template<quantity Scalar>
  Vector<Scalar, ToFrame> operator()(
      Vector<Scalar, FromFrame> const& vector) const;

  template<typename T>
  typename Mappable<Map, T>::type operator()(T const& t) const;

  // Apologies for the commented-out code, but we cannot write the return type
  // of this function.
  //
  //   virtual LinearMap<..., ToFrame, FromFrame> Inverse() const = 0;

 protected:
  // Serialization of the frames.  These are just helper functions for
  // implementing the subclasses, they don't dispatch to the subclasses.

  static void WriteToMessage(not_null<serialization::LinearMap*> message);

  static void ReadFromMessage(serialization::LinearMap const& message)
    requires serializable<FromFrame> && serializable<ToFrame>;
};

}  // export
}  // namespace internal

export using internal::LinearMap;

}  // namespace _linear_map
}  // namespace geometry
}  // namespace principia

#include "geometry/linear_map_body.hpp"
