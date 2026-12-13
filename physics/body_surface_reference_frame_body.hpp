#pragma once

#include "physics/body_surface_reference_frame.hpp"

#include <memory>
#include <utility>

#include "geometry/orthogonal_map.hpp"
#include "geometry/rotation.hpp"
#include "geometry/space_transformations.hpp"
#include "physics/degrees_of_freedom.hpp"

namespace principia {
namespace physics {
namespace _body_surface_reference_frame {
namespace internal {

using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space_transformations;
using namespace principia::physics::_degrees_of_freedom;

template<typename InertialFrame, typename ThisFrame>
BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::
BodySurfaceReferenceFrame(
    not_null<Ephemeris<InertialFrame> const*> ephemeris,
    not_null<RotatingBody<InertialFrame> const*> centre)
    : ephemeris_(std::move(ephemeris)),
      centre_(std::move(centre)),
      centre_trajectory_(ephemeris_->trajectory(centre_)) {}

template<typename InertialFrame, typename ThisFrame>
not_null<RotatingBody<InertialFrame> const*>
BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::centre() const {
  return centre_;
}

template<typename InertialFrame, typename ThisFrame>
Instant BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::t_min()
    const {
  return centre_trajectory_->t_min();
}

template<typename InertialFrame, typename ThisFrame>
Instant BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::t_max()
    const {
  return centre_trajectory_->t_max();
}

template<typename InertialFrame, typename ThisFrame>
RigidMotion<InertialFrame, ThisFrame>
BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::ToThisFrameAtTime(
    Instant const& t) const {
  DegreesOfFreedom<InertialFrame> const centre_degrees_of_freedom =
      centre_trajectory_->EvaluateDegreesOfFreedom(t);

  Rotation<InertialFrame, ThisFrame> const rotation =
      centre_->template ToSurfaceFrame<ThisFrame>(t);
  AngularVelocity<InertialFrame> const angular_velocity =
      centre_->angular_velocity();
  RigidTransformation<InertialFrame, ThisFrame> const
      rigid_transformation(centre_degrees_of_freedom.position(),
                           ThisFrame::origin,
                           rotation.template Forget<OrthogonalMap>());
  return RigidMotion<InertialFrame, ThisFrame>(
             rigid_transformation,
             angular_velocity,
             centre_degrees_of_freedom.velocity());
}

template<typename InertialFrame, typename ThisFrame>
void BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::HashValue(
    absl::HashState state) const {
  absl::HashState::combine(
      std::move(state),
      serialization::BodySurfaceReferenceFrame::extension.number(),
      centre_);
}

template<typename InertialFrame, typename ThisFrame>
void BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::
WriteToMessage(not_null<serialization::ReferenceFrame*> const message) const {
  message->MutableExtension(
      serialization::BodySurfaceReferenceFrame::extension)->set_centre(
          ephemeris_->serialization_index_for_body(centre_));
}

template<typename InertialFrame, typename ThisFrame>
Vector<Acceleration, InertialFrame>
BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::
GravitationalAcceleration(Instant const& t,
                          Position<InertialFrame> const& q) const {
  return ephemeris_->ComputeGravitationalAccelerationOnMasslessBody(q, t);
}

template<typename InertialFrame, typename ThisFrame>
SpecificEnergy BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::
GravitationalPotential(Instant const& t,
                       Position<InertialFrame> const& q) const {
  return ephemeris_->ComputeGravitationalPotential(q, t);
}

template<typename InertialFrame, typename ThisFrame>
AcceleratedRigidMotion<InertialFrame, ThisFrame>
BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::MotionOfThisFrame(
    Instant const& t) const {
  Vector<Acceleration, InertialFrame> const centre_acceleration =
      ephemeris_->ComputeGravitationalAccelerationOnMassiveBody(centre_, t);

  auto const to_this_frame = ToThisFrameAtTime(t);

  Variation<AngularVelocity<InertialFrame>> const
      angular_acceleration_of_to_frame;
  Vector<Acceleration, InertialFrame> const& acceleration_of_to_frame_origin =
      centre_acceleration;
  return AcceleratedRigidMotion<InertialFrame, ThisFrame>(
             to_this_frame,
             angular_acceleration_of_to_frame,
             acceleration_of_to_frame_origin);
}

template<typename InertialFrame, typename ThisFrame>
bool BodySurfaceReferenceFrame<InertialFrame, ThisFrame>::Equals(
    ReferenceFrame<InertialFrame, ThisFrame> const& right) const {
  auto const* body_surface =
      dynamic_cast_not_null<BodySurfaceReferenceFrame const*>(&right);
  if (body_surface == nullptr) {
    // Different types of reference frames.
    return false;
  }
  CHECK_EQ(ephemeris_, body_surface->ephemeris_);
  return centre_ == body_surface->centre_;
}

template<typename InertialFrame, typename ThisFrame>
bool operator==(
    BodySurfaceReferenceFrame<InertialFrame, ThisFrame> const& left,
    BodySurfaceReferenceFrame<InertialFrame, ThisFrame> const& right) {
  return left.Equals(right);
}

}  // namespace internal
}  // namespace _body_surface_reference_frame
}  // namespace physics
}  // namespace principia
