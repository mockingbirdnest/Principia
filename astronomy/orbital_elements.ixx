export module principia.astronomy.orbital_elements;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/status/statusor.h";
import "absl/strings/str_cat.h";
import "base/status_utilities.hpp";  // 🧙 For RETURN_IF_ERROR.
import "base/stoppable_thread.hpp";  // 🧙 For RETURN_IF_STOPPED.

import principia.base.algebra;
import principia.geometry.instant;
import principia.geometry.interval;
import principia.graphics.colours;
import principia.graphics.graph;
import principia.integrators.embedded_explicit_runge_kutta_integrator;
import principia.integrators.integrators;
import principia.integrators.methods;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.angle_reduction;
import principia.numerics.elementary_functions;
import principia.numerics.quadrature;
import principia.physics.body;
import principia.physics.degrees_of_freedom;
import principia.physics.kepler_orbit;
import principia.physics.massive_body;
import principia.physics.rigid_reference_frame;
import principia.physics.trajectory;
import principia.quantities.named_quantities;
import principia.quantities.numbers;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace astronomy {
namespace _orbital_elements {
namespace internal {

using namespace principia::geometry::_instant;
using namespace principia::geometry::_interval;
using namespace principia::graphics::_graph;
using namespace principia::physics::_body;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::physics::_trajectory;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

class OrbitalElements {
 public:
  OrbitalElements(OrbitalElements const&) = delete;
  OrbitalElements(OrbitalElements&&) = default;

  OrbitalElements& operator=(OrbitalElements const&) = delete;
  OrbitalElements& operator=(OrbitalElements&&) = default;

  template<typename Inertial, typename PrimaryCentred>
  static absl::StatusOr<OrbitalElements> ForTrajectory(
      Trajectory<Inertial> const& secondary_trajectory,
      RigidReferenceFrame<Inertial, PrimaryCentred> const& primary_centred,
      MassiveBody const& primary,
      Body const& secondary,
      bool fill_osculating_equinoctial_elements = false);

  template<typename PrimaryCentred>
  static absl::StatusOr<OrbitalElements> ForTrajectory(
      Trajectory<PrimaryCentred> const& trajectory,
      MassiveBody const& primary,
      Body const& secondary,
      bool fill_osculating_equinoctial_elements = false);

  // The classical Keplerian elements (a, e, i, Ω, ω, M),
  // together with an epoch.
  // TODO(egg): consider just using KeplerianElements now that we have the
  // apsides as well.
  struct ClassicalElements {
    Instant time;
    Length semimajor_axis;
    double eccentricity;
    Angle inclination;
    Angle longitude_of_ascending_node;
    Angle argument_of_periapsis;
    Angle mean_anomaly;

    Length periapsis_distance;
    Length apoapsis_distance;
  };

  // Mean element time series.  These elements are free of short-period
  // variations, i.e., variations whose period is the orbital period.
  std::vector<ClassicalElements> const& mean_elements() const;

  // Returns a graph of the given `element` over `mean_elements()`.
  // `element` must not be `&ClassicalElements::time` nor
  // `&ClassicalElements::mean_anomaly`.
  template<typename T>
  Graph<Instant, T> PlotTimeSeries(T ClassicalElements::* element,
                                   std::int64_t width,
                                   std::int64_t height,
                                   RGBA32 background,
                                   RGB24 line_colour) const;

  // Returns a graph of the locus of the eccentricity vector (e cos ω, e sin ω)
  // over the `mean_elements()`.  If `e_cos_ω_measure` is provided, the abscissa
  // range is an interval of measure `e_cos_ω_measure` centred at the midpoint
  // of the locus of the eccentricity vector; otherwise the plot range is the
  // smallest that fits the entire locus of the eccentricity vector.
  Graph<double, double> PlotEccentricityVector(
      std::int64_t width,
      std::int64_t height,
      RGBA32 background,
      RGB24 axis_colour,
      RGB24 line_colour,
      std::optional<double> e_cos_ω_measure = std::nullopt) const;

  // The period of the (osculating) mean longitude λ = Ω + ω + M.
  // Note that since our mean elements are filtered by integration over this
  // period, it does not make much sense to recompute it based on our mean
  // elements.
  Time sidereal_period() const;
  // The period of the (mean) mean argument of latitude u = ω + M.
  Time nodal_period() const;
  // The period of the (mean) mean anomaly M.
  Time anomalistic_period() const;

  // The rate of precession of Ω.
  AngularFrequency nodal_precession() const;

  // NOTE(egg): The argument of periapsis ω typically precesses as well.
  // However, long-period variations tend to be comparatively large, so that a
  // precession rate computed over a few orbits would be highly inaccurate.
  // More importantly, whereas the actual value of Ω′ is relevant to, e.g.,
  // orbit recurrence computation or sun-synchronicity, one typically cares
  // about ω′ only when requiring that ω′ be 0 (in a frozen orbit), in which
  // case the more relevant requirement is that ω stays close to some reference
  // value.

  // Of the mean classical elements (a, e, i, Ω, ω, M), under the influence of
  // gravitational forces,
  // — M always exhibits a fast secular variation (anomalistic mean motion);
  // — Ω often exhibits a secular variation (nodal precession); there are
  //   however rare cases where it is kept constant (so-called inertial orbits
  //   that achieve Ω′ = 0 by being polar, e.g., CoRoT or Gravity Probe B); in
  //   that case, the frozen value may occasionally be relevant: for CoRoT, it
  //   determines the region of the sky that may be observed.
  // — ω exhibits a secular variation, except for frozen orbits or orbits at the
  //   critical inclination; For frozen orbits (type II frozen orbits in the
  //   terminology of [Wal18]), its constant value must be either 90° or 270°;
  //   for orbits at the critical inclination (type I frozen orbits), ω is
  //   arbitrary; in highly eccentric cases, it is often chosen to be 270° so
  //   that the apogee is at high latitudes (Молния, みちびき, etc.).
  // — a, e, i exhibit no secular variation.
  // However, the elements that exhibit no secular variation still have
  // long-period variations; instead of trying to characterize these complex
  // effects, we provide the interval of values taken by these elements over the
  // trajectory being analysed.

  Interval<Length> mean_semimajor_axis_interval() const;
  Interval<double> mean_eccentricity_interval() const;
  Interval<Angle> mean_inclination_interval() const;
  Interval<Angle> mean_longitude_of_ascending_node_interval() const;
  Interval<Angle> mean_argument_of_periapsis_interval() const;

  Interval<Length> mean_periapsis_distance_interval() const;
  Interval<Length> mean_apoapsis_distance_interval() const;

  // The equinoctial elements, and in particular the osculating equinoctial
  // elements, are not directly interesting; anything that could be derived from
  // them should be directly computed by this class instead.  They are however
  // useful for experimentation in Mathematica, to see whether the
  // transformation from osculating to mean elements is well-behaved, whether
  // the mean elements are stable, and what useful quantities can be derived
  // from the mean elements.

  // The equinoctial elements, together with an epoch.  See [BC72].
  struct EquinoctialElements {
    Instant t;  // The epoch of the elements.
    Length a;   // The semimajor axis.
    double h;   // e sin ϖ = e sin (Ω + ω).
    double k;   // e cos ϖ = e cos (Ω + ω).
    Angle λ;    // The mean longitude ϖ + M = Ω + ω + M.
    double p;   // tg i/2 sin Ω.
    double q;   // tg i/2 cos Ω.
    // pʹ and qʹ use the cotangent of the half-inclination instead of its
    // tangent; they are better suited to retrograde orbits.
    double pʹ;  // cotg i/2 sin Ω.
    double qʹ;  // cotg i/2 cos Ω.
  };

  std::vector<EquinoctialElements> const& osculating_equinoctial_elements()
      const;
  std::vector<EquinoctialElements> const& mean_equinoctial_elements() const;

 private:
  OrbitalElements() = default;

  // For `t` between `t_min` and `t_max`,
  // `relative_degrees_of_freedom_at_time(t)` should return
  // `DegreesOfFreedom<Frame>`.
  template<typename Frame, typename RelativeDegreesOfFreedomComputation>
  static absl::StatusOr<OrbitalElements> ForRelativeDegreesOfFreedom(
      RelativeDegreesOfFreedomComputation const&
          relative_degrees_of_freedom_at_time,
      Instant const& t_min,
      Instant const& t_max,
      MassiveBody const& primary,
      Body const& secondary,
      bool fill_osculating_equinoctial_elements);

  // The functor EquinoctialElementsComputation must have the profile
  // `EquinoctialElements(Instant const&)`.
  template<typename EquinoctialElementsComputation>
  static absl::StatusOr<Time> SiderealPeriod(
      EquinoctialElementsComputation const& equinoctial_elements,
      Instant const& t_min,
      Instant const& t_max);

  // `osculating` must contain at least 2 elements.
  // The resulting elements are averaged over one period, centred on
  // their `EquinoctialElements::t`.
  template<typename EquinoctialElementsComputation>
  static absl::StatusOr<std::vector<EquinoctialElements>>
  MeanEquinoctialElements(
      EquinoctialElementsComputation const& equinoctial_elements,
      Instant const& t_min,
      Instant const& t_max,
      Time const& period);

  static absl::StatusOr<std::vector<ClassicalElements>> ToClassicalElements(
      std::vector<EquinoctialElements> const& equinoctial_elements);

  // `mean_classical_elements_` must have been computed; sets
  // `anomalistic_period_`, `nodal_period_`, and `nodal_precession_`
  // accordingly. Note that this does not compute `sidereal_period_` (our mean
  // element computation is based on it, so it gets computed earlier).
  absl::Status ComputePeriodsAndPrecession();

  // The `mean_classical_elements_` must have been computed; sets
  // `mean_*_interval_` accordingly.
  absl::Status ComputeIntervals();

  std::vector<EquinoctialElements> osculating_equinoctial_elements_;
  Time sidereal_period_;
  std::vector<EquinoctialElements> mean_equinoctial_elements_;
  std::vector<ClassicalElements> mean_classical_elements_;
  Time anomalistic_period_;
  Time nodal_period_;
  AngularFrequency nodal_precession_;

  Interval<Length> mean_semimajor_axis_interval_;
  Interval<Length> mean_periapsis_distance_interval_;
  Interval<Length> mean_apoapsis_distance_interval_;
  Interval<double> mean_eccentricity_interval_;
  Interval<Angle> mean_inclination_interval_;
  Interval<Angle> mean_longitude_of_ascending_node_interval_;
  Interval<Angle> mean_argument_of_periapsis_interval_;
};

}  // export
}  // namespace internal

export using internal::OrbitalElements;

}  // namespace _orbital_elements
}  // namespace astronomy
}  // namespace principia

#include "astronomy/orbital_elements_body.hpp"
