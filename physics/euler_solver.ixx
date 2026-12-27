export module principia.physics.euler_solver;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "serialization/physics.pb.h";

import principia.base.algebra;
import principia.base.not_null;
import principia.geometry.diagonalization;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.quaternion;
import principia.geometry.r3_element;
import principia.geometry.r3x3_matrix;
import principia.geometry.rotation;
import principia.geometry.sign;
import principia.geometry.signature;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.numerics.elementary_functions;
import principia.numerics.elliptic_functions;
import principia.numerics.elliptic_integrals;
import principia.physics.degrees_of_freedom;
import principia.physics.rigid_motion;
import principia.physics.tensors;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace physics {
namespace _euler_solver {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_r3_element;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_signature;
using namespace principia::geometry::_space;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_rigid_motion;
using namespace principia::physics::_tensors;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

// A solver for Euler's rotation equations.  It follows [CFSZ07] and [CFSZ08].
// See documentation/Celledoni.pdf for corrections and adaptations.
template<typename InertialFrame, typename PrincipalAxesFrame>
class EulerSolver {
  static_assert(!InertialFrame::may_rotate);

 public:
  using AttitudeRotation = Rotation<PrincipalAxesFrame, InertialFrame>;

  // Constructs a solver for a body with the given moments_of_inertia in its
  // principal axes frame.  The tensor must be diagonal with the moments in
  // increasing order.  At initial_time the angular momentum is
  // `initial_angular_momentum` and the attitude `initial_attitude`.
  EulerSolver(
      InertiaTensor<PrincipalAxesFrame> const& inertia_tensor,
      Bivector<AngularMomentum, InertialFrame> const& initial_angular_momentum,
      AttitudeRotation const& initial_attitude,
      Instant const& initial_time);

  R3Element<MomentOfInertia> const& moments_of_inertia() const;

  // Computes the angular momentum at the given time in the principal axes.
  // This is mostly useful as input to the following two functions.
  Bivector<AngularMomentum, PrincipalAxesFrame> AngularMomentumAt(
      Instant const& time) const;

  AngularVelocity<PrincipalAxesFrame> AngularVelocityFor(
      Bivector<AngularMomentum, PrincipalAxesFrame> const& angular_momentum)
      const;

  // Computes the attitude at the given time, using the angular momentum
  // computed by the previous function.
  AttitudeRotation AttitudeAt(
      Bivector<AngularMomentum, PrincipalAxesFrame> const& angular_momentum,
      Instant const& time) const;

  // Equivalent to this->AttitudeAt(this->AngularMomentumAt(time), time), where
  // the angular momentum is not needed.
  AttitudeRotation AttitudeAt(Instant const& time) const;

  // The motion of the body at the given time.  The centre of gravity of the
  // body moves according to `linear_motion`.
  RigidMotion<PrincipalAxesFrame, InertialFrame> MotionAt(
      Instant const& time,
      DegreesOfFreedom<InertialFrame> const& linear_motion) const;

  void WriteToMessage(not_null<serialization::EulerSolver*> message) const;
  static EulerSolver ReadFromMessage(serialization::EulerSolver const& message);

 private:
  using ℬₜ = Frame<struct ℬₜTag,
                  InertialFrame::motion,
                  InertialFrame::handedness>;
  using ℬʹ = Frame<struct ℬʹTag,
                   InertialFrame::motion,
                   InertialFrame::handedness>;

  // A frame which is rotated from `PrincipalAxesFrame` such that the
  // coordinates of `m along which we project is positive.  Used for all
  // internal computations.
  using PreferredPrincipalAxesFrame =
      Frame<struct PreferredPrincipalAxesFrameTag,
            PrincipalAxesFrame::motion,
            PrincipalAxesFrame::handedness>;

  using PreferredAngularMomentumBivector =
      Bivector<AngularMomentum, PreferredPrincipalAxesFrame>;

  // The formula to use, following [CFSZ07], Section 2.2.  They don't have a
  // formula for the spherical case.
  enum class Formula {
    i,
    ii,
    iii,
    Sphere,
  };

  // For case (iii) we use project either on e₁ (as we do in case (i)) or on
  // e₃ (as we do in case (ii)) depending on which of the x and z coordinates of
  // m is larger (in absolute value).
  enum class Region {
    e₁,
    e₃,
    Motionless,
  };

  Rotation<PreferredPrincipalAxesFrame, ℬₜ> Compute𝒫ₜ(
      PreferredAngularMomentumBivector const& angular_momentum) const;

  // Construction parameters.
  R3Element<MomentOfInertia> const moments_of_inertia_;
  Bivector<AngularMomentum, InertialFrame> const
      serialized_initial_angular_momentum_;
  AttitudeRotation const initial_attitude_;
  Instant const initial_time_;
  AngularMomentum const G_;
  PreferredAngularMomentumBivector initial_angular_momentum_;
  Rotation<ℬʹ, InertialFrame> ℛ_;

  // A signature that describes which axes are flipped to adjust the signs of
  // the coordinates of m.  It incorporates σ, σʹ and σʺ from [CFSZ07].
  Signature<PrincipalAxesFrame, PreferredPrincipalAxesFrame> 𝒮_;

  // Importantly, the formula and the region to use are constants of motion.
  Formula formula_;
  Region region_;

  // Only the parameters needed for the selected formula are non-NaN after
  // construction.

  AngularFrequency λ_ = NaN<AngularFrequency>;

  AngularMomentum B₂₃_ = NaN<AngularMomentum>;
  AngularMomentum B₁₃_ = NaN<AngularMomentum>;
  AngularMomentum B₃₁_ = NaN<AngularMomentum>;
  AngularMomentum B₂₁_ = NaN<AngularMomentum>;

  double n_ = NaN<double>;
  double mc_ = NaN<double>;
  Angle ν_ = NaN<Angle>;
  Angle ψ_offset_ = NaN<Angle>;
  double ψ_arctan_multiplier_ = NaN<double>;
  MomentOfInertia ψ_cn_multiplier_ = NaN<MomentOfInertia>;
  MomentOfInertia ψ_sn_multiplier_ = NaN<MomentOfInertia>;
  AngularMomentum ψ_cosh_multiplier_ = NaN<AngularMomentum>;
  AngularMomentum ψ_sinh_multiplier_ = NaN<AngularMomentum>;
  double ψ_elliptic_pi_multiplier_ = NaN<double>;
  AngularFrequency ψ_t_multiplier_ = NaN<AngularFrequency>;
};

}  // export
}  // namespace internal

export using internal::EulerSolver;

}  // namespace _euler_solver
}  // namespace physics
}  // namespace principia

#include "physics/euler_solver_body.hpp"
