export module principia.physics.kepler_orbit;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "base/optional_serialization.hpp";  // 🧙 For optional serialization.
import "serialization/physics.pb.h";

import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.rotation;
import principia.geometry.sign;
import principia.geometry.space;
import principia.numerics.angle_reduction;
import principia.numerics.elementary_functions;
import principia.numerics.root_finders;
import principia.physics.body;
import principia.physics.degrees_of_freedom;
import principia.physics.massive_body;
import principia.quantities.named_quantities;
import principia.quantities.numbers;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace physics {
namespace _kepler_orbit {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::physics::_body;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_massive_body;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

template<typename Frame>
struct KeplerianElements final {
  // I. These elements determine the shape and size of the conic.  Two are
  // needed, from two different numbered categories below.
  // 1. eccentricity.
  std::optional<double> eccentricity;
  // The following two elements are NaN for elliptic orbits.
  std::optional<Angle> asymptotic_true_anomaly;
  std::optional<Angle> turning_angle;
  // 2. semimajor axis.
  std::optional<Length> semimajor_axis;
  std::optional<SpecificEnergy> specific_energy;
  std::optional<SpecificEnergy> characteristic_energy;
  // The following two elements are NaN for hyperbolic orbits.
  std::optional<AngularFrequency> mean_motion;
  std::optional<Time> period;
  // The following two elements are NaN for elliptic orbits.
  std::optional<AngularFrequency> hyperbolic_mean_motion;
  std::optional<Speed> hyperbolic_excess_velocity;
  // 3. semiminor axis.  The `semiminor_axis` is NaN for hyperbolic orbits, the
  // `impact_parameter` is NaN for elliptic orbits.
  std::optional<Length> semiminor_axis;
  std::optional<Length> impact_parameter;
  // 4. semilatus rectum.
  std::optional<Length> semilatus_rectum;
  std::optional<SpecificAngularMomentum>
      specific_angular_momentum;
  // 5. periapsis distance.
  std::optional<Length> periapsis_distance;
  // 6. apoapsis distance.
  std::optional<Length> apoapsis_distance;

  // II. These elements determine the orientation of the conic.  Three are
  // needed.
  Angle inclination;
  Angle longitude_of_ascending_node;
  std::optional<Angle> argument_of_periapsis;
  std::optional<Angle> longitude_of_periapsis;

  // III. These elements determine a point on the conic.  One is needed.
  std::optional<Angle> true_anomaly;
#if NOT_YET_IMPLEMENTED
  std::optional<Angle> true_longitude;
  std::optional<Time> time_since_periapsis;
#endif
  // The mean anomaly and mean longitude are NaN for hyperbolic orbits.
  std::optional<Angle> mean_anomaly;
#if NOT_YET_IMPLEMENTED
  std::optional<Angle> mean_longitude;
#endif
  // The hyperbolic mean anomaly is NaN for elliptic orbits.
  std::optional<Angle> hyperbolic_mean_anomaly;

  void WriteToMessage(
      not_null<serialization::KeplerianElements*> message) const;
};

template<typename Frame>
std::string DebugString(KeplerianElements<Frame> const& elements);

template<typename Frame>
std::ostream& operator<<(std::ostream& out,
                         KeplerianElements<Frame> const& elements);

template<typename Frame>
class KeplerOrbit final {
  static_assert(!Frame::may_rotate);

 public:
  // Exactly one of the `optional`s must be filled in the given
  // `KeplerianElements`.
  KeplerOrbit(MassiveBody const& primary,
              Body const& secondary,
              KeplerianElements<Frame> const& elements_at_epoch,
              Instant const& epoch);
  KeplerOrbit(MassiveBody const& primary,
              Body const& secondary,
              RelativeDegreesOfFreedom<Frame> const& state_vectors,
              Instant const& epoch);

  // The `DegreesOfFreedom` of the secondary minus those of the primary.
  RelativeDegreesOfFreedom<Frame> StateVectors(Instant const& t) const;

  // All `optional`s are filled in the result.
  KeplerianElements<Frame> const& elements_at_epoch() const;

 private:
  // `elements` must be minimally specified.  Fills all `optional`s in
  // `elements`.
  static void CompleteElements(KeplerianElements<Frame>& elements,
                               GravitationalParameter const& μ);
  // For each category in section I of `elements`, either one, none, or all of
  // the `optional`s must be filled.  If one is filled, fills the others in that
  // category.
  static void CompleteConicParametersByCategory(
      KeplerianElements<Frame>& elements,
      GravitationalParameter const& μ);
  // Section I of `elements` must be minimally specified.  Fills it.
  static void CompleteConicParameters(KeplerianElements<Frame>& elements,
                                      GravitationalParameter const& μ);
  // Section II of `elements` must be minimally specified.  Fills it.
  static void CompleteOrientationParameters(KeplerianElements<Frame>& elements);
  // Sections I and II of `elements` must be filled; section III must be
  // minimally specified.  Fills section III.
  static void CompleteAnomalies(KeplerianElements<Frame>& elements);

  GravitationalParameter const gravitational_parameter_;
  KeplerianElements<Frame> elements_at_epoch_;
  Instant const epoch_;
};

}  // export
}  // namespace internal

export using internal::KeplerianElements;
export using internal::KeplerOrbit;

}  // namespace _kepler_orbit
}  // namespace physics
}  // namespace principia

#include "physics/kepler_orbit_body.hpp"
