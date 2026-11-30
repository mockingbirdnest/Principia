import std;

import "serialization/physics.pb.h";

import principia.base.not_null;

// The files containing the tree of child classes of `Body` must be included in
// the order of inheritance to avoid circular dependencies.
#ifndef PRINCIPIA_PHYSICS_BODY_HPP_
import "physics/body.hpp";
#endif  // PRINCIPIA_PHYSICS_BODY_HPP
#ifndef PRINCIPIA_PHYSICS_MASSLESS_BODY_HPP_
#define PRINCIPIA_PHYSICS_MASSLESS_BODY_HPP_

namespace principia {
namespace physics {
namespace _massless_body {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::physics::_body;

export {

class MasslessBody : public Body {
 public:
  MasslessBody() = default;

  // Returns true.
  bool is_massless() const override;

  // Returns false.
  bool is_oblate() const override;

  void WriteToMessage(not_null<serialization::Body*> message) const override;

  virtual void WriteToMessage(
      not_null<serialization::MasslessBody*> message) const;

  // `message.has_massless_body()` must be true.
  static not_null<std::unique_ptr<MasslessBody>> ReadFromMessage(
      serialization::Body const& message);

  static not_null<std::unique_ptr<MasslessBody>> ReadFromMessage(
      serialization::MasslessBody const& message);
};

}  // export
}  // namespace internal

export using internal::MasslessBody;

}  // namespace _massless_body
}  // namespace physics
}  // namespace principia

#include "physics/massless_body_body.hpp"

#endif  // PRINCIPIA_PHYSICS_MASSLESS_BODY_HPP_
