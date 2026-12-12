#pragma once

#include "physics/body_deserialization.hpp"

#include <memory>
#include <utility>

#include "absl/log/log.h"
#include "geometry/frame.hpp"
#include "geometry/instant.hpp"
#include "quantities/named_quantities.hpp"
#include "quantities/quantities.hpp"
#include "quantities/si.hpp"

namespace principia {
namespace physics {
namespace _body {
namespace deserialization {
namespace internal {

using namespace principia::geometry::_frame;
using namespace principia::geometry::_instant;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

inline not_null<std::unique_ptr<Body>> ReadBodyFromMessage(
    serialization::Body const& message) {
  if (message.has_massless_body()) {
    return ReadMasslessBodyFromMessage(message.massless_body());
  } else if (message.has_massive_body()) {
    return ReadMassiveBodyFromMessage(message.massive_body());
  } else {
    LOG(FATAL) << "Body is neither massive nor massless";
    std::abort();
  }
}

inline not_null<std::unique_ptr<MassiveBody>> ReadMassiveBodyFromMessage(
    serialization::Body const& message) {
  CHECK(message.has_massive_body());
  return ReadMassiveBodyFromMessage(message.massive_body());
}

// This macro is a bit ugly, but trust me, it's better than the alternatives.
#define PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(value)                          \
  case serialization::Frame::value:                                            \
    CHECK(rotating_body_extension != nullptr);                                 \
    return ReadRotatingBodyFromMessage<                                        \
        Frame<Tag, Inertial, Handedness::Right, serialization::Frame::value>>( \
        *rotating_body_extension, parameters)

inline not_null<std::unique_ptr<MassiveBody>> ReadMassiveBodyFromMessage(
    serialization::MassiveBody const& message) {
  MassiveBody::Parameters const parameters(
      message.name(),
      GravitationalParameter::ReadFromMessage(
          message.gravitational_parameter()));

  // First see if we have an extension that has a frame and if so read the
  // frame.
  const google::protobuf::EnumValueDescriptor* enum_value_descriptor = nullptr;
  bool is_inertial = false;
  serialization::RotatingBody const* rotating_body_extension = nullptr;
  if (message.HasExtension(serialization::RotatingBody::extension)) {
    rotating_body_extension =
        &message.GetExtension(serialization::RotatingBody::extension);
    ReadFrameFromMessage(rotating_body_extension->frame(),
                         enum_value_descriptor,
                         is_inertial);
    CHECK(is_inertial);
  }

  if (rotating_body_extension != nullptr) {
    const google::protobuf::EnumDescriptor* enum_descriptor =
        enum_value_descriptor->type();
    {
      using Tag = serialization::Frame::PhysicsTag;
      if (enum_descriptor == google::protobuf::GetEnumDescriptor<Tag>()) {
        switch (static_cast<Tag>(enum_value_descriptor->number())) {
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(FRENET);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(PERMUTED_FRENET);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(PRINCIPAL_AXES);
        }
      }
    }
    {
      using Tag = serialization::Frame::PluginTag;
      if (enum_descriptor == google::protobuf::GetEnumDescriptor<Tag>()) {
        switch (static_cast<Tag>(enum_value_descriptor->number())) {
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(ALICE_SUN);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(ALICE_WORLD);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(APPARENT);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(APPARENT_WORLD);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(BARYCENTRIC);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(BODY_WORLD);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(CAMERA);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(CAMERA_COMPENSATED_REFERENCE);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(CAMERA_REFERENCE);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(CELESTIAL_SPHERE);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(ECCENTRIC_PART);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(MAIN_BODY_CENTRED);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(NAVBALL);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(NAVIGATION);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(NON_ROTATING_PILE_UP);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(PILE_UP_PRINCIPAL_AXES);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(RIGID_PART);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(WORLD);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(WORLD_SUN);
        }
      }
    }
    {
      using Tag = serialization::Frame::SolarSystemTag;
      if (enum_descriptor == google::protobuf::GetEnumDescriptor<Tag>()) {
        switch (static_cast<Tag>(enum_value_descriptor->number())) {
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(GCRS);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(ICRS);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(ITRS);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(SKY);
        }
      }
    }
    {
      using Tag = serialization::Frame::TestTag;
      if (enum_descriptor == google::protobuf::GetEnumDescriptor<Tag>()) {
        switch (static_cast<Tag>(enum_value_descriptor->number())) {
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(TEST);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(TEST1);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(TEST2);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(TEST3);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(FROM);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(THROUGH);
          PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE(TO);
        }
      }
    }
    LOG(FATAL) << enum_descriptor->name();
    std::abort();
  } else {
    return std::make_unique<MassiveBody>(parameters);
  }
}

#undef PRINCIPIA_ROTATING_BODY_TAG_VALUE_CASE

inline not_null<std::unique_ptr<MasslessBody>> ReadMasslessBodyFromMessage(
    serialization::Body const& message) {
  CHECK(message.has_massless_body());
  return ReadMasslessBodyFromMessage(message.massless_body());
}

inline not_null<std::unique_ptr<MasslessBody>> ReadMasslessBodyFromMessage(
    serialization::MasslessBody const& /*message*/) {
  return std::make_unique<MasslessBody>();
}

template<typename Frame>
not_null<std::unique_ptr<OblateBody<Frame>>> ReadOblateBodyFromMessage(
      serialization::OblateBody const& message,
      MassiveBody::Parameters const& massive_body_parameters,
      typename RotatingBody<Frame>::Parameters const&
          rotating_body_parameters) {
  std::unique_ptr<typename OblateBody<Frame>::Parameters> parameters;
  switch (message.oblateness_case()) {
    case serialization::OblateBody::OblatenessCase::kPreDiophantosJ2: {
      // In the legacy case we didn't record the reference radius, so we use a
      // dummy value to achieve the right effect.
      CHECK(!message.has_reference_radius()) << message.DebugString();
      Length const reference_radius = si::Unit<Length>;
      parameters = std::make_unique<typename OblateBody<Frame>::Parameters>(
          Degree2SphericalHarmonicCoefficient::ReadFromMessage(
              message.pre_diophantos_j2()) /
              (massive_body_parameters.gravitational_parameter() *
               reference_radius * reference_radius),
          reference_radius);
      break;
    }
    case serialization::OblateBody::OblatenessCase::kGeopotential:
      CHECK(message.has_reference_radius()) << message.DebugString();
      parameters = std::make_unique<typename OblateBody<Frame>::Parameters>(
          OblateBody<Frame>::Parameters::ReadFromMessage(
              message.geopotential(),
              Length::ReadFromMessage(message.reference_radius())));
      break;
    case serialization::OblateBody::OblatenessCase::OBLATENESS_NOT_SET:
      LOG(FATAL) << message.DebugString();
      std::abort();
  }
  return std::make_unique<OblateBody<Frame>>(massive_body_parameters,
                                             rotating_body_parameters,
                                             *parameters);
}

template<typename Frame>
not_null<std::unique_ptr<RotatingBody<Frame>>> ReadRotatingBodyFromMessage(
    serialization::RotatingBody const& message,
    MassiveBody::Parameters const& massive_body_parameters) {
  bool const is_pre_del_ferro = !message.has_min_radius() &&
                                !message.has_max_radius();
  bool const is_pre_legendre = !message.has_atmosphere_depth() &&
                               !message.has_has_ocean();
  LOG_IF(WARNING, is_pre_legendre)
      << "Reading pre-" << (is_pre_del_ferro ? "del Ferro" : "Legendre")
      << " RotatingBody";
  std::optional<typename RotatingBody<Frame>::Parameters> parameters;
  if (is_pre_del_ferro) {
    Length const mean_radius = Length::ReadFromMessage(message.mean_radius());
    Length const min_radius = mean_radius;
    Length const max_radius = mean_radius;
    // By assuming no atmosphere we may miss a reentry.  The C# code has a
    // compatibility path to recheck.
    Length const atmosphere_depth;
    // By assuming that the celestial has an ocean here we report a collision as
    // soon as the orbit goes below the mean radius.  This may be pessimistic,
    // but that seems preferable since the user is playing with fire anyway.
    bool const has_ocean = true;
    parameters.emplace(
        min_radius,
        mean_radius,
        max_radius,
        atmosphere_depth,
        has_ocean,
        Angle::ReadFromMessage(message.reference_angle()),
        Instant::ReadFromMessage(message.reference_instant()),
        AngularFrequency::ReadFromMessage(message.angular_frequency()),
        Angle::ReadFromMessage(message.right_ascension_of_pole()),
        Angle::ReadFromMessage(message.declination_of_pole()));
  } else if (is_pre_legendre) {
    // By assuming no atmosphere we may miss a reentry.  The C# code has a
    // compatibility path to recheck.
    Length const atmosphere_depth;
    // By assuming that the celestial has an ocean here we report a collision as
    // soon as the orbit goes below the mean radius.  This may be pessimistic,
    // but that seems preferable since the user is playing with fire anyway.
    bool const has_ocean = true;
    parameters.emplace(
        Length::ReadFromMessage(message.min_radius()),
        Length::ReadFromMessage(message.mean_radius()),
        Length::ReadFromMessage(message.max_radius()),
        atmosphere_depth,
        has_ocean,
        Angle::ReadFromMessage(message.reference_angle()),
        Instant::ReadFromMessage(message.reference_instant()),
        AngularFrequency::ReadFromMessage(message.angular_frequency()),
        Angle::ReadFromMessage(message.right_ascension_of_pole()),
        Angle::ReadFromMessage(message.declination_of_pole()));
  } else {
    parameters.emplace(
        Length::ReadFromMessage(message.min_radius()),
        Length::ReadFromMessage(message.mean_radius()),
        Length::ReadFromMessage(message.max_radius()),
        Length::ReadFromMessage(message.atmosphere_depth()),
        message.has_has_ocean() && message.has_ocean(),
        Angle::ReadFromMessage(message.reference_angle()),
        Instant::ReadFromMessage(message.reference_instant()),
        AngularFrequency::ReadFromMessage(message.angular_frequency()),
        Angle::ReadFromMessage(message.right_ascension_of_pole()),
        Angle::ReadFromMessage(message.declination_of_pole()));
  }

  if (message.HasExtension(serialization::OblateBody::extension)) {
    serialization::OblateBody const& extension =
        message.GetExtension(serialization::OblateBody::extension);
    return ReadOblateBodyFromMessage<Frame>(extension,
                                            massive_body_parameters,
                                            *parameters);
  } else {
    return std::make_unique<RotatingBody<Frame>>(massive_body_parameters,
                                                 *parameters);
  }
}

}  // namespace internal
}  // namespace deserialization
}  // namespace _body
}  // namespace physics
}  // namespace principia
