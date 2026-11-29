import std;

import "absl/hash/hash.h";

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.r3x3_matrix;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.numerics.elementary_functions;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.massive_body;
import principia.physics.rigid_motion;
import principia.physics.trajectory;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

// The files containing the tree of child classes of `RigidReferenceFrame` must
// be included in the order of inheritance to avoid circular dependencies.  This
// class will end up being reincluded as part of the implementation of its
// parent.
#ifndef PRINCIPIA_PHYSICS_RIGID_REFERENCE_FRAME_HPP_
import "physics/rigid_reference_frame.hpp";
#else
#ifndef PRINCIPIA_PHYSICS_BODY_CENTRED_BODY_DIRECTION_REFERENCE_FRAME_HPP_
#define PRINCIPIA_PHYSICS_BODY_CENTRED_BODY_DIRECTION_REFERENCE_FRAME_HPP_

namespace principia {
namespace physics {
namespace _body_centred_body_direction_reference_frame {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space;
using namespace principia::physics::_continuous_trajectory;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_rigid_motion;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::physics::_trajectory;
using namespace principia::quantities::_named_quantities;

export {

// The origin of the frame is the centre of mass of the primary body.  The X
// axis points to the secondary.  The Y axis is in the direction of the velocity
// of the secondary with respect to the primary.  The Z axis is in the direction
// of the angular velocity of the system.  The basis has the same orientation as
// `InertialFrame`.
template<typename InertialFrame, typename ThisFrame>
class BodyCentredBodyDirectionReferenceFrame
    : public RigidReferenceFrame<InertialFrame, ThisFrame> {
  static_assert(ThisFrame::may_rotate);

 public:
  BodyCentredBodyDirectionReferenceFrame(
      not_null<Ephemeris<InertialFrame> const*> ephemeris,
      not_null<MassiveBody const*> primary,
      not_null<MassiveBody const*> secondary);

  BodyCentredBodyDirectionReferenceFrame(
      not_null<Ephemeris<InertialFrame> const*> ephemeris,
      std::function<Trajectory<InertialFrame> const&()> primary_trajectory,
      not_null<MassiveBody const*> secondary);

  not_null<MassiveBody const*> primary() const;
  not_null<MassiveBody const*> secondary() const;

  Instant t_min() const override;
  Instant t_max() const override;

  RigidMotion<InertialFrame, ThisFrame> ToThisFrameAtTime(
      Instant const& t) const override;

  void HashValue(absl::HashState state) const override;

  void WriteToMessage(
      not_null<serialization::ReferenceFrame*> message) const override;

  static not_null<std::unique_ptr<BodyCentredBodyDirectionReferenceFrame>>
      ReadFromMessage(
          not_null<Ephemeris<InertialFrame> const*> ephemeris,
          serialization::BodyCentredBodyDirectionReferenceFrame const& message);

 private:
  using Base = RigidReferenceFrame<InertialFrame, ThisFrame>;

  template<typename SF, typename SB, int o = 0>
  using Trihedron = typename Base::template Trihedron<SF, SB, o>;

  Vector<Acceleration, InertialFrame> GravitationalAcceleration(
      Instant const& t,
      Position<InertialFrame> const& q) const override;
  SpecificEnergy GravitationalPotential(
      Instant const& t,
      Position<InertialFrame> const& q) const override;
  AcceleratedRigidMotion<InertialFrame, ThisFrame> MotionOfThisFrame(
      Instant const& t) const override;

  // Implementation helper that avoids evaluating the degrees of freedom and the
  // accelerations multiple times.
  static RigidMotion<InertialFrame, ThisFrame> ToThisFrame(
      DegreesOfFreedom<InertialFrame> const& primary_degrees_of_freedom,
      DegreesOfFreedom<InertialFrame> const& secondary_degrees_of_freedom,
      Vector<Acceleration, InertialFrame> const& primary_acceleration,
      Vector<Acceleration, InertialFrame> const& secondary_acceleration);

  not_null<Ephemeris<InertialFrame> const*> const ephemeris_;
  MassiveBody const* const primary_;
  not_null<MassiveBody const*> const secondary_;
  std::function<Vector<Acceleration, InertialFrame>(
      Position<InertialFrame> const& position,
      Instant const& t)> compute_gravitational_acceleration_on_primary_;
  std::function<Vector<Jerk, InertialFrame>(
      DegreesOfFreedom<InertialFrame> const& degrees_of_freedom,
      Instant const& t)> compute_gravitational_jerk_on_primary_;
  std::function<Trajectory<InertialFrame> const&()> const primary_trajectory_;
  not_null<ContinuousTrajectory<InertialFrame> const*> const
      secondary_trajectory_;

  template<typename IF, typename TF>
  friend bool operator==(
      BodyCentredBodyDirectionReferenceFrame<IF, TF> const& left,
      BodyCentredBodyDirectionReferenceFrame<IF, TF> const& right);
};

template<typename InertialFrame, typename ThisFrame>
bool operator==(BodyCentredBodyDirectionReferenceFrame<InertialFrame,
                                                       ThisFrame> const& left,
                BodyCentredBodyDirectionReferenceFrame<InertialFrame,
                                                       ThisFrame> const& right);

}  // export
}  // namespace internal

export using internal::BodyCentredBodyDirectionReferenceFrame;

}  // namespace _body_centred_body_direction_reference_frame
}  // namespace physics
}  // namespace principia

#include "physics/body_centred_body_direction_reference_frame_body.hpp"

#endif  // PRINCIPIA_PHYSICS_BODY_CENTRED_BODY_DIRECTION_REFERENCE_FRAME_HPP_
#endif  // PRINCIPIA_PHYSICS_RIGID_REFERENCE_FRAME_HPP_
