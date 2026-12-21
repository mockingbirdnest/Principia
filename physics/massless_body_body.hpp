#pragma once

#include "physics/massless_body.hpp"

#include <memory>

namespace principia {
namespace physics {
namespace _massless_body {
namespace internal {

inline bool MasslessBody::is_massless() const {
  return true;
}

inline bool MasslessBody::is_oblate() const {
  return false;
}

inline void MasslessBody::WriteToMessage(
    not_null<serialization::Body*> const message) const {
  WriteToMessage(message->mutable_massless_body());
}

inline void MasslessBody::WriteToMessage(
    not_null<serialization::MasslessBody*> const message) const {}

}  // namespace internal
}  // namespace _massless_body
}  // namespace physics
}  // namespace principia
