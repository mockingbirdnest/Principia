export module principia.physics.body_deserialization;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "serialization/physics.pb.h";

import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.instant;
import principia.physics.body;
import principia.physics.massive_body;
import principia.physics.massless_body;
import principia.physics.oblate_body;
import principia.physics.rotating_body;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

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

export {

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

}  // export
}  // namespace internal

export using internal::ReadBodyFromMessage;
export using internal::ReadMassiveBodyFromMessage;
export using internal::ReadMasslessBodyFromMessage;
export using internal::ReadOblateBodyFromMessage;
export using internal::ReadRotatingBodyFromMessage;
export namespace deserialization = _body_deserialization;

}  // namespace _body_deserialization
}  // namespace physics
}  // namespace principia

#include "physics/body_deserialization_body.hpp"
