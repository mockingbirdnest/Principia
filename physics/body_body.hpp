#pragma once

#include "physics/body.hpp"

#include "base/macros.hpp"  // 🧙 for forward declation.
#include "physics/oblate_body.hpp"

namespace principia {
namespace physics {

FORWARD_DECLARE(class, OblateBody, FROM(oblate_body), INTO(body));

namespace _body {
namespace internal {

using namespace principia::physics::_oblate_body;

template<typename Frame>
bool Body::is_compatible_with() const {
  return CompatibilityHelper<Frame,
                             Frame::is_inertial>::is_compatible_with(this);
}

template<typename Frame>
struct Body::CompatibilityHelper<Frame, false> : not_constructible {
  static bool is_compatible_with(not_null<Body const*> body);
};

template<typename Frame>
struct Body::CompatibilityHelper<Frame, true> : not_constructible {
  static bool is_compatible_with(not_null<Body const*> body);
};

template<typename Frame>
bool Body::CompatibilityHelper<Frame, false>::is_compatible_with(
    not_null<Body const*> const body) {
  return !body->is_oblate();
}

template<typename Frame>
bool Body::CompatibilityHelper<Frame, true>::is_compatible_with(
    not_null<Body const*> const body) {
  return !body->is_oblate() ||
         dynamic_cast_not_null<OblateBody<Frame> const*>(body) != nullptr;
}

}  // namespace internal
}  // namespace _body
}  // namespace physics
}  // namespace principia
