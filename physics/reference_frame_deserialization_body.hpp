#pragma once

#include "physics/reference_frame_deserialization.hpp"

#include <memory>
#include <utility>
#include <vector>

#include "physics/massive_body.hpp"
#include "physics/rotating_body.hpp"

namespace principia {
namespace physics {
namespace _reference_frame_deserialization {
namespace internal {

using namespace principia::physics::_massive_body;
using namespace principia::physics::_rotating_body;

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<ReferenceFrame<InertialFrame, ThisFrame>>>
ReferenceFrameDeserializer<ReferenceFrame<InertialFrame, ThisFrame>>::
ReadFromMessage(serialization::ReferenceFrame const& message,
                not_null<Ephemeris<InertialFrame> const*> ephemeris) {
  return ReadReferenceFrameFromMessage<InertialFrame, ThisFrame>(message,
                                                                 ephemeris);
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>
ReferenceFrameDeserializer<RigidReferenceFrame<InertialFrame, ThisFrame>>::
    ReadFromMessage(serialization::ReferenceFrame const& message,
                    not_null<Ephemeris<InertialFrame> const*> ephemeris) {
  return ReadRigidReferenceFrameFromMessage<InertialFrame, ThisFrame>(
      message, ephemeris);
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    BarycentricRotatingReferenceFrame<InertialFrame, ThisFrame>>>
ReadBarycentricRotatingReferenceFrameFromMessage(
    serialization::BarycentricRotatingReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  std::vector<not_null<MassiveBody const*>> primaries;
  primaries.reserve(message.primary().size());
  for (int const primary : message.primary()) {
    primaries.push_back(ephemeris->body_for_serialization_index(primary));
  }
  std::vector<not_null<MassiveBody const*>> secondaries;
  secondaries.reserve(message.secondary().size());
  for (int const secondary : message.secondary()) {
    secondaries.push_back(ephemeris->body_for_serialization_index(secondary));
  }
  return std::make_unique<
      BarycentricRotatingReferenceFrame<InertialFrame, ThisFrame>>(
      ephemeris, std::move(primaries), std::move(secondaries));
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    BodyCentredBodyDirectionReferenceFrame<InertialFrame, ThisFrame>>>
ReadBodyCentredBodyDirectionReferenceFrameFromMessage(
    serialization::BodyCentredBodyDirectionReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  return std::make_unique<
      BodyCentredBodyDirectionReferenceFrame<InertialFrame, ThisFrame>>(
      ephemeris,
      ephemeris->body_for_serialization_index(message.primary()),
      ephemeris->body_for_serialization_index(message.secondary()));
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    BodyCentredNonRotatingReferenceFrame<InertialFrame, ThisFrame>>>
ReadBodyCentredNonRotatingReferenceFrameFromMessage(
    serialization::BodyCentredNonRotatingReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  return std::make_unique<
      BodyCentredNonRotatingReferenceFrame<InertialFrame, ThisFrame>>(
      ephemeris, ephemeris->body_for_serialization_index(message.centre()));
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<BodySurfaceReferenceFrame<InertialFrame, ThisFrame>>>
ReadBodySurfaceReferenceFrameFromMessage(
    serialization::BodySurfaceReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  return std::make_unique<BodySurfaceReferenceFrame<InertialFrame, ThisFrame>>(
      ephemeris,
      dynamic_cast_not_null<RotatingBody<InertialFrame> const*>(
          ephemeris->body_for_serialization_index(message.centre())));
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<ReferenceFrame<InertialFrame, ThisFrame>>>
ReadReferenceFrameFromMessage(
    serialization::ReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  if (message.HasExtension(
          serialization::RotatingPulsatingReferenceFrame::extension)) {
    return static_cast<
        not_null<std::unique_ptr<ReferenceFrame<InertialFrame, ThisFrame>>>>(
        ReadRotatingPulsatingReferenceFrameFromMessage<InertialFrame,
                                                       ThisFrame>(
            message.GetExtension(
                serialization::RotatingPulsatingReferenceFrame::extension),
            ephemeris));
  } else {
    return static_cast<
        not_null<std::unique_ptr<ReferenceFrame<InertialFrame, ThisFrame>>>>(
        ReadRigidReferenceFrameFromMessage<InertialFrame, ThisFrame>(
            message, ephemeris));
  }
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>
ReadRigidReferenceFrameFromMessage(
    serialization::ReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>> result;
  int extensions_found = 0;
  // NOTE(egg): the `static_cast`ing below is needed on MSVC, because the silly
  // compiler doesn't see the
  // `operator std::unique_ptr<RigidReferenceFrame>() &&`.
  if (message.HasExtension(
          serialization::BarycentricRotatingReferenceFrame::extension)) {
    ++extensions_found;
    result = static_cast<not_null<
        std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>>(
        ReadBarycentricRotatingReferenceFrameFromMessage<InertialFrame,
                                                         ThisFrame>(
            message.GetExtension(
                serialization::BarycentricRotatingReferenceFrame::extension),
            ephemeris));
  }
  if (message.HasExtension(
          serialization::BodyCentredBodyDirectionReferenceFrame::extension)) {
    ++extensions_found;
    result = static_cast<not_null<
        std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>>(
        ReadBodyCentredBodyDirectionReferenceFrameFromMessage<InertialFrame,
                                                              ThisFrame>(
            message.GetExtension(
                serialization::BodyCentredBodyDirectionReferenceFrame::
                    extension),
            ephemeris));
  }
  if (message.HasExtension(
          serialization::BodyCentredNonRotatingReferenceFrame::extension)) {
    ++extensions_found;
    result = static_cast<not_null<
        std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>>(
        ReadBodyCentredNonRotatingReferenceFrameFromMessage<InertialFrame,
                                                            ThisFrame>(
            message.GetExtension(
                serialization::BodyCentredNonRotatingReferenceFrame::
                    extension),
            ephemeris));
  }
  if (message.HasExtension(
          serialization::BodySurfaceReferenceFrame::extension)) {
    ++extensions_found;
    result = static_cast<not_null<
        std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>>(
        ReadBodySurfaceReferenceFrameFromMessage<InertialFrame, ThisFrame>(
            message.GetExtension(
                serialization::BodySurfaceReferenceFrame::extension),
            ephemeris));
  }
  CHECK_EQ(extensions_found, 1) << message.DebugString();
  return std::move(result);
}

template<typename InertialFrame, typename ThisFrame>
not_null<
    std::unique_ptr<RotatingPulsatingReferenceFrame<InertialFrame, ThisFrame>>>
ReadRotatingPulsatingReferenceFrameFromMessage(
    serialization::RotatingPulsatingReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  std::vector<not_null<MassiveBody const*>> primaries;
  primaries.reserve(message.primary().size());
  for (int const primary : message.primary()) {
    primaries.push_back(ephemeris->body_for_serialization_index(primary));
  }
  std::vector<not_null<MassiveBody const*>> secondaries;
  secondaries.reserve(message.secondary().size());
  for (int const secondary : message.secondary()) {
    secondaries.push_back(ephemeris->body_for_serialization_index(secondary));
  }
  return std::make_unique<
      RotatingPulsatingReferenceFrame<InertialFrame, ThisFrame>>(
      ephemeris, std::move(primaries), std::move(secondaries));
}

}  // namespace internal
}  // namespace _reference_frame_deserialization
}  // namespace physics
}  // namespace principia
