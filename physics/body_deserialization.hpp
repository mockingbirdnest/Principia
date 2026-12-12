#pragma once

#include <memory>

#include "base/not_null.hpp"
#include "physics/body.hpp"
#include "physics/massive_body.hpp"
#include "physics/massless_body.hpp"
#include "physics/oblate_body.hpp"
#include "physics/rotating_body.hpp"
#include "serialization/physics.pb.h"

namespace principia {
namespace physics {
namespace _body_deserialization {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::physics::_body;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_massless_body;
using namespace principia::physics::_oblate_body;
using namespace principia::physics::_rotating_body;

// Dispatches to one of the other methods depending on the contents of the
// message.
not_null<std::unique_ptr<Body>> ReadBodyFromMessage(
    serialization::Body const& message);

// `message.has_massive_body()` must be true.
not_null<std::unique_ptr<MassiveBody>> ReadMassiveBodyFromMessage(
    serialization::Body const& message);

not_null<std::unique_ptr<MassiveBody>> ReadMassiveBodyFromMessage(
    serialization::MassiveBody const& message);

// `message.has_massless_body()` must be true.
not_null<std::unique_ptr<MasslessBody>> ReadMasslessBodyFromMessage(
    serialization::Body const& message);

not_null<std::unique_ptr<MasslessBody>> ReadMasslessBodyFromMessage(
    serialization::MasslessBody const& message);

template<typename Frame>
not_null<std::unique_ptr<OblateBody<Frame>>> ReadOblateBodyFromMessage(
    serialization::OblateBody const& message,
    MassiveBody::Parameters const& massive_body_parameters,
    typename RotatingBody<Frame>::Parameters const& rotating_body_parameters);

// Fails if the `RotatingBody` extension is absent from the message.
template<typename Frame>
not_null<std::unique_ptr<RotatingBody<Frame>>> ReadRotatingBodyFromMessage(
    serialization::RotatingBody const& message,
    MassiveBody::Parameters const& massive_body_parameters);

}  // namespace internal

using internal::ReadBodyFromMessage;
using internal::ReadMassiveBodyFromMessage;
using internal::ReadMasslessBodyFromMessage;
using internal::ReadOblateBodyFromMessage;
using internal::ReadRotatingBodyFromMessage;
namespace deserialization = _body_deserialization;

}  // namespace _body_deserialization
}  // namespace physics
}  // namespace principia

#include "physics/body_deserialization_body.hpp"
