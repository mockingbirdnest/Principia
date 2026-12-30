export module principia.physics.mechanical_system;

import std;

import principia.geometry.barycentre_calculator;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.geometry.symmetric_bilinear_form;
import principia.physics.degrees_of_freedom;
import principia.physics.rigid_motion;
import principia.physics.tensors;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace physics {
namespace _mechanical_system {
namespace internal {

using namespace principia::geometry::_barycentre_calculator;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_symmetric_bilinear_form;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_rigid_motion;
using namespace principia::physics::_tensors;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

// Computes the instantaneous overall properties of a mechanical system.
// Effectively an extension of
// `BarycentreCalculator<DegreesOfFreedom<InertialFrame>, Mass>` that also
// handles rotational motion.
// `InertialFrame` is an inertial frame in which the motion of the member bodies
// is given; `SystemFrame` is a non-rotating frame with the same axes as
// `InertialFrame` and whose origin is the centre of mass of the system.
template<typename InertialFrame, typename SystemFrame>
class MechanicalSystem {
 public:
  static_assert(!InertialFrame::may_rotate);
  static_assert(!SystemFrame::may_rotate);

  MechanicalSystem() = default;

  template<typename BodyFrame>
  void AddRigidBody(RigidMotion<BodyFrame, InertialFrame> const& motion,
                    Mass const& mass,
                    InertiaTensor<BodyFrame> const& tensors);

  // The motion of a non-rotating frame whose origin is the centre of mass of
  // the system, and whose axes are those of `InertialFrame`.
  RigidMotion<SystemFrame, InertialFrame> LinearMotion() const;
  // The total mass.
  Mass const& mass() const;
  // The centre of mass.
  DegreesOfFreedom<InertialFrame> centre_of_mass() const;
  // The total angular momentum of the system, with respect to the origin of
  // `SystemFrame`, i.e., the centre of mass of the system.
  Bivector<AngularMomentum, SystemFrame> AngularMomentum() const;
  // The moments of inertia of the system, with respect to the origin of
  // `SystemFrame`, i.e., the centre of mass of the system.
  InertiaTensor<SystemFrame> InertiaTensor() const;

 private:
  BarycentreCalculator<DegreesOfFreedom<InertialFrame>, Mass> centre_of_mass_;
  std::vector<std::pair<DegreesOfFreedom<InertialFrame>, Mass>>
      body_linear_motions_;
  // The sum of the intrinsic angular momenta of the bodies, i.e., of the
  // angular momenta with respect to their individual centres of mass.  This is
  // not the total angular momentum, to which the linear motions of the bodies
  // with respect to the centre of mass of the system also contribute.
  Bivector<quantities::_named_quantities::AngularMomentum, InertialFrame>
      sum_of_intrinsic_angular_momenta_;
  // The sum of the inertia tensors of the bodies with respect to their
  // individual centres of mass.  This is not the inertia tensor of the system
  // unless all bodies are at the same location, as their point masses also
  // contribute to the overall inertia.
  //
  // Note: It is more natural to manipulate the inertia tensor as a
  // `SymmetricBilinearForm<MomentOfInertia, Frame, Vector>` than a
  // `SymmetricBilinearForm<MomentOfInertia, Frame, Bivector>`.
  // The former has coordinates
  //   ⎛ ∑x²   ∑xy   ∑xy ⎞
  //   ⎜ ∑yx   ∑y²   ∑yz ⎟
  //   ⎝ ∑zx   ∑zy   ∑z² ⎠
  // whereas the latter (obtained from the former by `Anticommutator()`) has the
  // coordinates
  //   ⎛ ∑(y² + z²)   -∑xy      -∑xy    ⎞
  //   ⎜    -∑yx   ∑(x² + z²)   -∑yz    ⎟
  //   ⎝    -∑zx      -∑zy   ∑(x² + y²) ⎠
  // It is however common practice in physics to use the bilinear form on
  // bivectors, and to call its eigenvalues the principal moments of inertia.
  // This class thus exposes the form on bivectors in its API, and uses
  // `AnticommutatorInverse()` and `Anticommutator()` to convert between it and
  // the form on vectors used internally.
  VectorSymmetricBilinearForm<MomentOfInertia, InertialFrame>
      sum_of_inertia_tensors_;
};

}  // export
}  // namespace internal

export using internal::MechanicalSystem;

}  // namespace _mechanical_system
}  // namespace physics
}  // namespace principia

#include "physics/mechanical_system_body.hpp"
