#pragma once

#include <memory>

#include "base/not_null.hpp"
#include "physics/barycentric_rotating_reference_frame.hpp"
#include "physics/body_centred_body_direction_reference_frame.hpp"
#include "physics/body_centred_non_rotating_reference_frame.hpp"
#include "physics/body_surface_reference_frame.hpp"
#include "physics/ephemeris.hpp"
#include "physics/reference_frame.hpp"
#include "physics/rigid_reference_frame.hpp"
#include "physics/rotating_pulsating_reference_frame.hpp"
#include "serialization/physics.pb.h"

namespace principia {
namespace physics {
namespace _reference_frame_deserialization {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::physics::_barycentric_rotating_reference_frame;
using namespace principia::physics::_body_centred_body_direction_reference_frame;  // NOLINT
using namespace principia::physics::_body_centred_non_rotating_reference_frame;
using namespace principia::physics::_body_surface_reference_frame;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_reference_frame;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::physics::_rotating_pulsating_reference_frame;

// Convenience helper for the case where the caller has defined an alias.
template<typename R>
  requires std::derived_from<
      R,
      ReferenceFrame<typename R::InertialFrame, typename R::ThisFrame>>
struct ReferenceFrameDeserializer;

template<typename InertialFrame, typename ThisFrame>
struct ReferenceFrameDeserializer<ReferenceFrame<InertialFrame, ThisFrame>> {
  static not_null<std::unique_ptr<ReferenceFrame<InertialFrame, ThisFrame>>>
  ReadFromMessage(serialization::ReferenceFrame const& message,
                  not_null<Ephemeris<InertialFrame> const*> ephemeris);
};

template<typename InertialFrame, typename ThisFrame>
struct ReferenceFrameDeserializer<
    RigidReferenceFrame<InertialFrame, ThisFrame>> {
  static not_null<
      std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>
  ReadFromMessage(serialization::ReferenceFrame const& message,
                  not_null<Ephemeris<InertialFrame> const*> ephemeris);
};

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    BarycentricRotatingReferenceFrame<InertialFrame, ThisFrame>>>
ReadBarycentricRotatingReferenceFrameFromMessage(
    serialization::BarycentricRotatingReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> ephemeris);

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    BodyCentredBodyDirectionReferenceFrame<InertialFrame, ThisFrame>>>
ReadBodyCentredBodyDirectionReferenceFrameFromMessage(
    serialization::BodyCentredBodyDirectionReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> ephemeris);

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    BodyCentredNonRotatingReferenceFrame<InertialFrame, ThisFrame>>>
ReadBodyCentredNonRotatingReferenceFrameFromMessage(
    serialization::BodyCentredNonRotatingReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> ephemeris);

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<BodySurfaceReferenceFrame<InertialFrame, ThisFrame>>>
ReadBodySurfaceReferenceFrameFromMessage(
    serialization::BodySurfaceReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> ephemeris);

// Dispatches to one of the other methods depending on the contents of the
// message.
template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<ReferenceFrame<InertialFrame, ThisFrame>>>
ReadReferenceFrameFromMessage(
    serialization::ReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> ephemeris);

// Dispatches to one of the other methods depending on the contents of the
// message.
template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>
ReadRigidReferenceFrameFromMessage(
    serialization::ReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> ephemeris);

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    RotatingPulsatingReferenceFrame<InertialFrame, ThisFrame>>>
ReadRotatingPulsatingReferenceFrameFromMessage(
    serialization::RotatingPulsatingReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> ephemeris);

}  // namespace internal

using internal::ReadBarycentricRotatingReferenceFrameFromMessage;
using internal::ReadBodyCentredBodyDirectionReferenceFrameFromMessage;
using internal::ReadBodyCentredNonRotatingReferenceFrameFromMessage;
using internal::ReadBodySurfaceReferenceFrameFromMessage;
using internal::ReadReferenceFrameFromMessage;
using internal::ReadRigidReferenceFrameFromMessage;
using internal::ReadRotatingPulsatingReferenceFrameFromMessage;
using internal::ReferenceFrameDeserializer;
namespace deserialization = _reference_frame_deserialization;

}  // namespace _reference_frame_deserialization
}  // namespace physics
}  // namespace principia

#include "physics/reference_frame_deserialization_body.hpp"
