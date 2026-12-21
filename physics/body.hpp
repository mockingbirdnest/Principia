#pragma once

#include "base/not_null.hpp"
#include "serialization/physics.pb.h"

namespace principia {
namespace physics {
namespace _body {
namespace internal {

using namespace principia::base::_not_null;

class Body {
 public:
  virtual ~Body() = default;

  // Returns true iff this body is massless.
  virtual bool is_massless() const = 0;

  // Returns true iff this body is oblate (which implies massive).
  virtual bool is_oblate() const = 0;

  virtual void WriteToMessage(not_null<serialization::Body*> message) const = 0;

 protected:
  Body() = default;
};

}  // namespace internal

using internal::Body;

}  // namespace _body
}  // namespace physics
}  // namespace principia
