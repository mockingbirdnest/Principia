export module principia.physics.reference_frame;

import std;

import "absl/hash/hash.h";
import "absl/log/log.h";
import "serialization/geometry.pb.h";
import "serialization/physics.pb.h";

import "absl/container/btree_set.h";
import "absl/hash/hash.h";

import "absl/hash/hash.h";

import "absl/hash/hash.h";

import "absl/hash/hash.h";

import "serialization/geometry.pb.h";
import "serialization/physics.pb.h";

import "absl/container/btree_set.h";
import "absl/hash/hash.h";

import "absl/log/check.h";

import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.r3x3_matrix;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.similar_motion;
import principia.quantities.named_quantities;
import principia.quantities.si;

import principia.base.algebra;
import principia.base.not_null;
import principia.geometry.barycentre_calculator;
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
import principia.physics.body;
import principia.physics.rigid_motion;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.quantities.tuples;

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
import principia.physics.rigid_motion;
import principia.physics.trajectory;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.identity;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.rigid_motion;
import principia.quantities.named_quantities;

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.rigid_motion;
import principia.quantities.named_quantities;

import principia.base.algebra;
import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.r3x3_matrix;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.rigid_motion;
import principia.physics.similar_motion;
import principia.quantities.concepts;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.similar_motion;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.quantities.tuples;

import principia.geometry.orthogonal_map;
import principia.physics.body;

namespace principia {
namespace physics {
namespace _reference_frame {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_similar_motion;
using namespace principia::quantities::_named_quantities;

export {

// The Frenet frame of a free fall trajectory in `Frame`.
// TODO(egg): this should actually depend on its template parameter somehow.
template<typename Frame>
using Frenet = geometry::_frame::Frame<serialization::Frame::PhysicsTag,
                                       Arbitrary,
                                       Handedness::Right,
                                       serialization::Frame::FRENET>;

// A permutation of the Frenet frame used to express a vector in spherical
// coordinates.  The polar axis is the z axis of `PermutedFrenet` and the
// reference direction on the equator is its x axis.  Through the identity
// permutation, these axes map to the binormal and tangent axes of `Frenet`,
// respectively.  Therefore, if 𝒫 is the (even) permutation from
// `PermutedFrenet` to `Frenet`, then 𝒫⁻¹(B) is the polar axis of the spherical
// coordinates and 𝒫⁻¹(T) is the reference direction on the equator.
template<typename Frame>
using PermutedFrenet =
    geometry::_frame::Frame<serialization::Frame::PhysicsTag,
                            Arbitrary,
                            Handedness::Right,
                            serialization::Frame::PERMUTED_FRENET>;

// The definition of a reference frame `ThisFrame` in arbitrary motion with
// respect to the inertial reference frame `InertialFrame`.
template<typename InertialFrame, typename ThisFrame>
class ReferenceFrame {
  static_assert(InertialFrame::is_inertial, "InertialFrame must be inertial");

 public:
  virtual ~ReferenceFrame() = default;

  // The operations that take an `Instant` are valid in the range
  // [t_min, t_max].
  virtual Instant t_min() const = 0;
  virtual Instant t_max() const = 0;

  // At least one of `ToThisFrameAtTimeSimilarly` and
  // `FromThisFrameAtTimeSimilarly` must be overriden in derived classes; the
  // default implementation inverts the other one.
  virtual SimilarMotion<InertialFrame, ThisFrame> ToThisFrameAtTimeSimilarly(
      Instant const& t) const;
  virtual SimilarMotion<ThisFrame, InertialFrame> FromThisFrameAtTimeSimilarly(
      Instant const& t) const;

  // The acceleration due to the non-inertial motion of `ThisFrame` and gravity.
  // A particle in free fall follows a trajectory whose second derivative
  // is `GeometricAcceleration`.
  virtual Vector<Acceleration, ThisFrame> GeometricAcceleration(
      Instant const& t,
      DegreesOfFreedom<ThisFrame> const& degrees_of_freedom) const = 0;

  // The acceleration of a particle at rest in `ThisFrame` at the given
  // `position` owing to non-inertial motion of `ThisFrame` and gravity,
  // excluding components with a rotation.
  // Let r be the radial vector (from the origin of `ThisFrame`) corresponding
  // to `position`.
  // Let r ↦ r″ be the vector field of free fall accelerations from rest in
  // `ThisFrame` at t. This function returns
  //   a = r″ - (rot r″) r / 2.
  // In a rotating reference frame, this may equivalently be expressed using
  // the second derivative of position with respect to the parametrization on
  // the angle θ rather than time, which eliminates the Euler acceleration:
  //   a = θ′² d²r/dθ², starting from a rest defined as dr/dθ = 0.
  // Either way, the vector field a derives from a potential.
  virtual Vector<Acceleration, ThisFrame>
  RotationFreeGeometricAccelerationAtRest(
      Instant const& t,
      Position<ThisFrame> const& position) const = 0;

  // Computes the (scalar) potential from which the acceleration given by
  // `RotationFreeGeometricAccelerationAtRest` derives.
  virtual SpecificEnergy GeometricPotential(
      Instant const& t,
      Position<ThisFrame> const& position) const = 0;

  // The definition of the Frenet frame of a free fall trajectory in `ThisFrame`
  // with the given `degrees_of_freedom` at instant `t`.
  virtual Rotation<Frenet<ThisFrame>, ThisFrame> FrenetFrame(
      Instant const& t,
      DegreesOfFreedom<ThisFrame> const& degrees_of_freedom) const;

  virtual void HashValue(absl::HashState state) const = 0;

  template<typename H>
  friend H AbslHashValue(H h, ReferenceFrame const& frame) {
    (&frame)->HashValue(absl::HashState::Create(&h));
    return std::move(h);
  }

  virtual void WriteToMessage(
      not_null<serialization::ReferenceFrame*> message) const = 0;

  // Dispatches to one of the subclasses depending on the contents of the
  // message.
  static not_null<std::unique_ptr<ReferenceFrame>>
      ReadFromMessage(serialization::ReferenceFrame const& message,
                      not_null<Ephemeris<InertialFrame> const*> ephemeris);
};

template<typename InertialFrame, typename ThisFrame>
bool operator==(ReferenceFrame<InertialFrame, ThisFrame> const& left,
                ReferenceFrame<InertialFrame, ThisFrame> const& right);

}  // export
}  // namespace internal

export using internal::Frenet;
export using internal::PermutedFrenet;
export using internal::ReferenceFrame;

}  // namespace _reference_frame
}  // namespace physics
}  // namespace principia

// Must come first.
#include "physics/rigid_reference_frame.hpp"

#include "physics/barycentric_rotating_reference_frame.hpp"
#include "physics/body_centred_body_direction_reference_frame.hpp"
#include "physics/body_centred_non_rotating_reference_frame.hpp"
#include "physics/body_surface_reference_frame.hpp"
#include "physics/rotating_pulsating_reference_frame.hpp"

#include "physics/rigid_reference_frame_body.hpp"
#include "physics/barycentric_rotating_reference_frame_body.hpp"
#include "physics/body_centred_body_direction_reference_frame_body.hpp"
#include "physics/body_centred_non_rotating_reference_frame_body.hpp"
#include "physics/body_surface_reference_frame_body.hpp"
#include "physics/rotating_pulsating_reference_frame_body.hpp"

#include "physics/reference_frame_body.hpp"
