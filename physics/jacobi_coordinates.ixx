export module principia.physics.jacobi_coordinates;

import std;

import principia.base.not_null;
import principia.geometry.barycentre_calculator;
import principia.geometry.frame;
import principia.geometry.identity;
import principia.geometry.instant;
import principia.physics.degrees_of_freedom;
import principia.physics.kepler_orbit;
import principia.physics.massive_body;
import principia.quantities.named_quantities;

namespace principia {
namespace physics {
namespace _jacobi_coordinates {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_barycentre_calculator;
using namespace principia::geometry::_identity;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_kepler_orbit;
using namespace principia::physics::_massive_body;
using namespace principia::quantities::_named_quantities;

export {

// An utility for converting a linearly ordered system of massive bodies given
// in Jacobi coordinates to barycentric coordinates.
template<typename Frame>
class JacobiCoordinates final {
 public:
  explicit JacobiCoordinates(MassiveBody const& primary);

  // Adds `body` with the given `DegreesOfFreedom` with respect to the
  // barycentre of the existing bodies.
  void Add(MassiveBody const& body,
           RelativeDegreesOfFreedom<Frame> const& dof_relative_to_system);

  // Adds `body` with the `RelativeDegreesOfFreedom` of a `KeplerOrbit` with the
  // given `KeplerianElements` around the barycentre of the existing bodies.
  // `osculating_elements_relative_to_system` must be a valid argument to the
  // constructor of `KeplerOrbit`.
  void Add(
      MassiveBody const& body,
      KeplerianElements<Frame> const& osculating_elements_relative_to_system);

  // A body with the total mass of the existing bodies.
  MassiveBody System() const;

  // Returns the degrees of freedom of the bodies with respect to their
  // barycentre, in the order in which they were added (starting with the
  // primary).
  std::vector<RelativeDegreesOfFreedom<Frame>> BarycentricDegreesOfFreedom()
      const;

 private:
  // A reference frame parallel to `Frame`, in which the primary is motionless
  // at the origin.
  using PrimocentricFrame =
      geometry::_frame::Frame<struct PrimocentricFrameTag>;
  static Identity<PrimocentricFrame, Frame> const id_pf_;
  static Identity<Frame, PrimocentricFrame> const id_fp_;

  // The degrees of freedom of the bodies with respect to the primary,
  // in the order in which they were added.
  std::vector<DegreesOfFreedom<PrimocentricFrame>> primocentric_dof_;

  // The barycentre of the system, weighted by its total gravitational
  // parameter.
  BarycentreCalculator<DegreesOfFreedom<PrimocentricFrame>,
                       GravitationalParameter> system_barycentre_;
};

}  // export
}  // namespace internal

export using internal::JacobiCoordinates;

}  // namespace _jacobi_coordinates
}  // namespace physics
}  // namespace principia

#include "physics/jacobi_coordinates_body.hpp"
