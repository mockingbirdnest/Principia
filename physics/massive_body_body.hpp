#pragma once

#include "physics/massive_body.hpp"

#include <memory>
#include <string>
#include <utility>

#include "absl/log/check.h"
#include "absl/log/log.h"
#include "geometry/frame.hpp"
#include "google/protobuf/descriptor.h"
#include "physics/rotating_body.hpp"
#include "quantities/constants.hpp"
#include "serialization/geometry.pb.h"

namespace principia {
namespace physics {
namespace _massive_body {
namespace internal {

using namespace principia::geometry::_frame;
using namespace principia::physics::_rotating_body;
using namespace principia::quantities::_constants;

inline MassiveBody::Parameters::Parameters(
    GravitationalParameter const& gravitational_parameter)
    : Parameters(/*name=*/"", gravitational_parameter) {}

inline MassiveBody::Parameters::Parameters(
    std::string name,
    GravitationalParameter const& gravitational_parameter)
    : name_(std::move(name)),
      gravitational_parameter_(gravitational_parameter),
      mass_(gravitational_parameter / GravitationalConstant) {
  CHECK_NE(gravitational_parameter, GravitationalParameter())
      << "Massive body cannot have zero gravitational parameter";
}

inline MassiveBody::Parameters::Parameters(Mass const& mass)
    : Parameters(/*name=*/"", mass) {}

inline MassiveBody::Parameters::Parameters(std::string name,
                                           Mass const& mass)
    : name_(std::move(name)),
      gravitational_parameter_(mass * GravitationalConstant),
      mass_(mass) {
  CHECK_NE(mass, Mass()) << "Massive body cannot have zero mass";
}

inline GravitationalParameter const&
MassiveBody::Parameters::gravitational_parameter() const {
  return gravitational_parameter_;
}

inline MassiveBody::MassiveBody(Parameters parameters)
    : parameters_(std::move(parameters)) {}

inline std::string const& MassiveBody::name() const {
  return parameters_.name_;
}

inline GravitationalParameter const&
MassiveBody::gravitational_parameter() const {
  return parameters_.gravitational_parameter_;
}

inline Mass const& MassiveBody::mass() const {
  return parameters_.mass_;
}

inline Length MassiveBody::min_radius() const {
  return Length();
}

inline Length MassiveBody::mean_radius() const {
  return Length();
}

inline Length MassiveBody::max_radius() const {
  return Length();
}

inline bool MassiveBody::is_massless() const {
  return false;
}

inline bool MassiveBody::is_oblate() const {
  return false;
}

inline void MassiveBody::WriteToMessage(
    not_null<serialization::Body*> const message) const {
  WriteToMessage(message->mutable_massive_body());
}

inline void MassiveBody::WriteToMessage(
    not_null<serialization::MassiveBody*> const message) const {
  message->set_name(parameters_.name_);
  parameters_.gravitational_parameter_.WriteToMessage(
      message->mutable_gravitational_parameter());
}

}  // namespace internal
}  // namespace _massive_body
}  // namespace physics
}  // namespace principia
