export module principia.physics.massless_body;

import std;

import "serialization/physics.pb.h";

import principia.base.not_null;
import principia.physics.body;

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
};

}  // export
}  // namespace internal

export using internal::MasslessBody;

}  // namespace _massless_body
}  // namespace physics
}  // namespace principia

#include "physics/massless_body_body.hpp"
