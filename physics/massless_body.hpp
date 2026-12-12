#pragma once

#include <memory>
#include <vector>

#include "base/not_null.hpp"
#include "physics/body.hpp"
#include "serialization/physics.pb.h"

namespace principia {
namespace physics {
namespace _massless_body {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::physics::_body;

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

}  // namespace internal

using internal::MasslessBody;

}  // namespace _massless_body
}  // namespace physics
}  // namespace principia

#include "physics/massless_body_body.hpp"
