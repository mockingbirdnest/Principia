#pragma once

#include "physics/reference_frame_deserialization.hpp"

#include <utility>
#include <vector>

#include "physics/massive_body.hpp"

namespace principia {
namespace physics {
namespace _reference_frame_deserialization {
namespace internal {

using namespace principia::physics::_massive_body;

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    BarycentricRotatingReferenceFrame<InertialFrame, ThisFrame>>>
ReadBarycentricRotatingReferenceFrameromMessage(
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
  return std::make_unique<BarycentricRotatingReferenceFrame>(
      ephemeris, std::move(primaries), std::move(secondaries));
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<
    BodyCentredBodyDirectionReferenceFrame<InertialFrame, ThisFrame>>>
ReadBodyCentredBodyDirectionReferenceFrameFromMessage(
    serialization::BodyCentredBodyDirectionReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  return std::make_unique<BodyCentredBodyDirectionReferenceFrame>(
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
  return std::make_unique<BodyCentredNonRotatingReferenceFrame>(
      ephemeris, ephemeris->body_for_serialization_index(message.centre()));
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<BodySurfaceReferenceFrame<InertialFrame, ThisFrame>>>
ReadBodySurfaceReferenceFrameFromMessage(
    serialization::BodySurfaceReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  return std::make_unique<BodySurfaceReferenceFrame<InertialFrame, ThisFrame>(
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
    return static_cast<not_null<std::unique_ptr<ReferenceFrame>>>(
        RotatingPulsatingReferenceFrame<InertialFrame, ThisFrame>::
            ReadFromMessage(ephemeris,
                            message.GetExtension(
                                serialization::RotatingPulsatingReferenceFrame::
                                    extension)));
  } else {
    return static_cast<not_null<std::unique_ptr<ReferenceFrame>>>(
        RigidReferenceFrame<InertialFrame, ThisFrame>::ReadFromMessage(
            message, ephemeris));
  }
}

template<typename InertialFrame, typename ThisFrame>
not_null<std::unique_ptr<RigidReferenceFrame<InertialFrame, ThisFrame>>>
ReadRigidReferenceFrameFromMessage(
    serialization::ReferenceFrame const& message,
    not_null<Ephemeris<InertialFrame> const*> const ephemeris) {
  std::unique_ptr<RigidReferenceFrame> result;
  int extensions_found = 0;
  // NOTE(egg): the `static_cast`ing below is needed on MSVC, because the silly
  // compiler doesn't see the
  // `operator std::unique_ptr<RigidReferenceFrame>() &&`.
  if (message.HasExtension(
          serialization::BarycentricRotatingReferenceFrame::extension)) {
    ++extensions_found;
    result = static_cast<not_null<std::unique_ptr<RigidReferenceFrame>>>(
        BarycentricRotatingReferenceFrame<InertialFrame, ThisFrame>::
            ReadFromMessage(
                ephemeris,
                message.GetExtension(
                    serialization::BarycentricRotatingReferenceFrame::
                        extension)));
  }
  if (message.HasExtension(
          serialization::BodyCentredBodyDirectionReferenceFrame::extension)) {
    ++extensions_found;
    result = static_cast<not_null<std::unique_ptr<RigidReferenceFrame>>>(
        BodyCentredBodyDirectionReferenceFrame<InertialFrame, ThisFrame>::
            ReadFromMessage(
                ephemeris,
                message.GetExtension(
                    serialization::BodyCentredBodyDirectionReferenceFrame::
                        extension)));
  }
  if (message.HasExtension(
          serialization::BodyCentredNonRotatingReferenceFrame::extension)) {
    ++extensions_found;
    result = static_cast<not_null<std::unique_ptr<RigidReferenceFrame>>>(
        BodyCentredNonRotatingReferenceFrame<InertialFrame, ThisFrame>::
            ReadFromMessage(
                ephemeris,
                message.GetExtension(
                    serialization::BodyCentredNonRotatingReferenceFrame::
                        extension)));
  }
  if (message.HasExtension(
          serialization::BodySurfaceReferenceFrame::extension)) {
    ++extensions_found;
    result = static_cast<not_null<std::unique_ptr<RigidReferenceFrame>>>(
        BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::ReadFromMessage(
            ephemeris,
            message.GetExtension(
                serialization::BodySurfaceReferenceFrame::extension)));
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
  return std::make_unique<RotatingPulsatingReferenceFrame>(
      ephemeris, std::move(primaries), std::move(secondaries));
}

}  // namespace internal
}  // namespace _reference_frame_deserialization
}  // namespace physics
}  // namespace principia
