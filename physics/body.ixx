import std;

import "serialization/physics.pb.h";

import principia.base.not_constructible;
import principia.base.not_null;
import principia.physics.massive_body;
import principia.physics.massless_body;
import principia.physics.oblate_body;

#ifndef PRINCIPIA_PHYSICS_BODY_HPP_
#define PRINCIPIA_PHYSICS_BODY_HPP_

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

#include "physics/body_body.hpp"

#endif  // PRINCIPIA_PHYSICS_BODY_HPP_
