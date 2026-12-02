export module principia.physics.body;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "google/protobuf/descriptor.h";
import "serialization/geometry.pb.h";
import "serialization/physics.pb.h";
import "serialization/physics.pb.h";

import principia.base.not_constructible;
import principia.base.not_null;

import principia.base.not_null;
import principia.geometry.frame;
import principia.quantities.constants;
import principia.quantities.named_quantities;
import principia.quantities.quantities;

import principia.astronomy.epoch;
import principia.base.algebra;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.numerics.fixed_arrays;
import principia.numerics.legendre_normalization_factor;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

import principia.base.algebra;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.r3_element;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.quantities.named_quantities;
import principia.quantities.numbers;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace physics {
namespace _body {
namespace internal {

using namespace principia::base::_not_constructible;
using namespace principia::base::_not_null;

export {

class Body {
 public:
  virtual ~Body() = default;

  // Returns true iff this body is massless.
  virtual bool is_massless() const = 0;

  // Returns true iff this body is oblate (which implies massive).
  virtual bool is_oblate() const = 0;

  // Returns true iff this body is compatible with the given frame (either
  // because it is spherical or because its axis is expressed in the same
  // frame).
  template<typename Frame>
  bool is_compatible_with() const;

  virtual void WriteToMessage(not_null<serialization::Body*> message) const = 0;

  // Dispatches to one of the subclasses depending on the contents of the
  // message.
  static not_null<std::unique_ptr<Body>> ReadFromMessage(
      serialization::Body const& message);

 protected:
  Body() = default;

 private:
  // A helper struct which is here just so that we can specialize it on
  // `is_inertial`.  This is necessary because we cannot dynamic cast to
  // OblateBody<Frame> if `Frame` is not inertial.
  template<typename Frame, bool is_inertial>
  struct CompatibilityHelper : not_constructible {
     static bool is_compatible_with(not_null<Body const*> body);
  };
};

}  // export
}  // namespace internal

export using internal::Body;

}  // namespace _body
}  // namespace physics
}  // namespace principia

#include "physics/massive_body.hpp"
#include "physics/massless_body.hpp"
#include "physics/rotating_body.hpp"
#include "physics/oblate_body.hpp"
#include "physics/massive_body_body.hpp"
#include "physics/massless_body_body.hpp"
#include "physics/rotating_body_body.hpp"
#include "physics/oblate_body_body.hpp"

#include "physics/body_body.hpp"
