export module principia.physics.solar_system;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "google/protobuf/io/zero_copy_stream_impl.h";
import "google/protobuf/text_format.h";
import "serialization/astronomy.pb.h";
import "serialization/geometry.pb.h";
import "serialization/physics.pb.h";

import principia.astronomy.epoch;
import principia.astronomy.time_scales;
import principia.base.fingerprint2011;
import principia.base.map_util;
import principia.base.not_null;
import principia.base.serialization;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.r3_element;
import principia.geometry.space;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.hierarchical_system;
import principia.physics.kepler_orbit;
import principia.physics.massive_body;
import principia.physics.oblate_body;
import principia.physics.rotating_body;
import principia.quantities.named_quantities;
import principia.quantities.parser;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace physics {
namespace _solar_system {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::physics::_continuous_trajectory;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_hierarchical_system;
using namespace principia::physics::_kepler_orbit;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_oblate_body;
using namespace principia::physics::_rotating_body;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

serialization::GravityModel ParseGravityModel(
    std::filesystem::path const& gravity_model_filename);
serialization::InitialState ParseInitialState(
    std::filesystem::path const& initial_state_filename);

template<typename Frame>
class SolarSystem final {
 public:
  // Constructs a solar system from the given files, which must contain text
  // format for SolarSystemFile protocol buffers.
  SolarSystem(std::filesystem::path const& gravity_model_filename,
              std::filesystem::path const& initial_state_filename,
              bool ignore_frame = false);

  // Construct a solar system from the given messages.
  SolarSystem(serialization::GravityModel gravity_model,
              serialization::InitialState initial_state,
              bool ignore_frame = false);

  SolarSystem(SolarSystem const& other) = delete;
  SolarSystem& operator=(const SolarSystem& other) = delete;

  SolarSystem(SolarSystem&& other) = default;
  SolarSystem& operator=(SolarSystem&& other) = default;

  // Constructs an ephemeris for this object using the specified parameters.
  // The bodies and initial state are built from the data passed at
  // construction.
  not_null<std::unique_ptr<Ephemeris<Frame>>> MakeEphemeris(
      typename Ephemeris<Frame>::AccuracyParameters const& accuracy_parameters,
      typename Ephemeris<Frame>::FixedStepParameters const&
          fixed_step_parameters) const;

  std::vector<not_null<std::unique_ptr<MassiveBody const>>>
  MakeAllMassiveBodies() const;

  // The time origin for the initial state.
  Instant const& epoch() const;
  std::string const& epoch_literal() const;

  // The names of the bodies, sorted alphabetically.
  std::vector<std::string> const& names() const;

  // The index of the body named `name` in the vector `names()` and in the
  // bodies of the ephemeris.
  int index(std::string const& name) const;

  // The initial state of the body named `name`.
  DegreesOfFreedom<Frame> degrees_of_freedom(std::string const& name) const;

  // The gravitational parameter of the body named `name`.
  GravitationalParameter gravitational_parameter(std::string const& name) const;

  // The mean radius of the body named `name`.
  Length mean_radius(std::string const& name) const;

  // The `MassiveBody` for the body named `name`, extracted from the given
  // `ephemeris`.
  not_null<MassiveBody const*> massive_body(Ephemeris<Frame> const& ephemeris,
                                            std::string const& name) const;

  // Same as above, but checks that the body is a rotating body.
  not_null<RotatingBody<Frame> const*> rotating_body(
      Ephemeris<Frame> const& ephemeris,
      std::string const& name) const;

  // The `ContinuousTrajectory` for the body named `name`, extracted from the
  // given `ephemeris`.
  ContinuousTrajectory<Frame> const& trajectory(
      Ephemeris<Frame> const& ephemeris,
      std::string const& name) const;

  // The configuration protocol buffers for the body named `name`.
  serialization::GravityModel::Body const& gravity_model_message(
      std::string const& name) const;
  bool has_cartesian_initial_state_message(std::string const& name) const;
  serialization::InitialState::Cartesian::Body const&
  cartesian_initial_state_message(std::string const& name) const;
  bool has_keplerian_initial_state_message(std::string const& name) const;
  serialization::InitialState::Keplerian::Body const&
  keplerian_initial_state_message(std::string const& name) const;

  // The fingerprint is independent from the order of bodies, geopotential
  // parameters, and other repeated quantities.
  std::uint64_t Fingerprint() const;

  // Factory functions for converting configuration protocol buffers into
  // structured objects.
  static DegreesOfFreedom<Frame> MakeDegreesOfFreedom(
      serialization::InitialState::Cartesian::Body const& body);
  static KeplerianElements<Frame> MakeKeplerianElements(
      serialization::InitialState::Keplerian::Body::Elements const& elements);
  static not_null<std::unique_ptr<MassiveBody>> MakeMassiveBody(
      serialization::GravityModel::Body const& body);
  static not_null<std::unique_ptr<RotatingBody<Frame>>> MakeRotatingBody(
      serialization::GravityModel::Body const& body);
  static not_null<std::unique_ptr<OblateBody<Frame>>> MakeOblateBody(
      serialization::GravityModel::Body const& body);

  // Constructs a hierarchical system for a solar system defined by keplerian
  // elements.
  not_null<std::unique_ptr<HierarchicalSystem<Frame>>> MakeHierarchicalSystem()
      const;

  // Utilities for patching the internal protocol buffers after initialization.
  void LimitOblatenessToDegree(std::string const& name, int max_degree);
  void LimitOblatenessToZonal(std::string const& name);
  void RemoveMassiveBody(std::string const& name);
  void ReplaceElements(std::string const& name,
                       KeplerianElements<Frame> const& elements);

 private:
  // Fails if the given `body` doesn't have a consistent set of fields.
  static void Check(serialization::GravityModel::Body const& body);

  // Factory functions for the parameter classes of the bodies.
  static not_null<std::unique_ptr<MassiveBody::Parameters>>
  MakeMassiveBodyParameters(serialization::GravityModel::Body const& body);
  static not_null<std::unique_ptr<typename RotatingBody<Frame>::Parameters>>
  MakeRotatingBodyParameters(serialization::GravityModel::Body const& body);
  static not_null<std::unique_ptr<typename OblateBody<Frame>::Parameters>>
  MakeOblateBodyParameters(serialization::GravityModel::Body const& body);

  std::vector<DegreesOfFreedom<Frame>> MakeAllDegreesOfFreedom() const;

  // If a frame is specified in a message it must match the frame of this
  // instance.  Otherwise the frame of the instance is used.  This is convenient
  // for tests.
  template<typename Message>
  static void CheckFrame(Message const& message);

  // Note that the maps below hold pointers into these protocol buffers.
  serialization::GravityModel gravity_model_;
  serialization::InitialState initial_state_;

  Instant epoch_;
  std::vector<std::string> names_;
  std::map<std::string,
           serialization::GravityModel::Body*> gravity_model_map_;
  std::map<std::string,
           serialization::InitialState::Cartesian::Body const*>
      cartesian_initial_state_map_;
  std::map<std::string,
           serialization::InitialState::Keplerian::Body*>
      keplerian_initial_state_map_;
};

}  // export
}  // namespace internal

export using internal::ParseGravityModel;
export using internal::ParseInitialState;
export using internal::SolarSystem;

}  // namespace _solar_system
}  // namespace physics
}  // namespace principia

#include "physics/solar_system_body.hpp"
