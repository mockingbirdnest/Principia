export module principia.ksp_plugin.planetarium;

import std;

import "absl/log/log.h";

import principia.base.algebra;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.perspective;
import principia.geometry.r3_element;
import principia.geometry.rp2_point;
import principia.geometry.sign;
import principia.geometry.space;
import principia.geometry.sphere;
import principia.ksp_plugin.frames;
import principia.numerics.elementary_functions;
import principia.numerics.hermite3;
import principia.numerics.quadrature;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory_view;
import principia.physics.ephemeris;
import principia.physics.similar_motion;
import principia.physics.trajectory_view;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace ksp_plugin {
namespace _planetarium {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_perspective;
using namespace principia::geometry::_r3_element;
using namespace principia::geometry::_rp2_point;
using namespace principia::geometry::_space;
using namespace principia::geometry::_sphere;
using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory_view;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_trajectory_view;
using namespace principia::quantities::_quantities;

export {

// Corresponds to a UnityEngine.Vector3 representing a position in KSP’s
// ScaledSpace.
extern "C" struct ScaledSpacePoint {
  static inline ScaledSpacePoint FromCoordinates(
      R3Element<double> const& coordinates);

  float x;
  float y;
  float z;
};

static_assert(std::is_pod<ScaledSpacePoint>::value,
              "NavigationFrameParameters is used for interfacing");

// A planetarium is an ephemeris together with a perspective.  In this setting
// it is possible to draw trajectories in the projective plane.
class Planetarium {
 public:
  class Parameters final {
   public:
    // `sphere_radius_multiplier` defines the "dark area" around a celestial
    // where we don't draw trajectories.  `angular_resolution` defines the limit
    // beyond which spheres don't participate in hiding.  `field_of_view`
    // is the half-angle of a cone outside of which not plotting takes place.
    explicit Parameters(double sphere_radius_multiplier,
                        Angle const& angular_resolution,
                        Angle const& field_of_view);

   private:
    double const sphere_radius_multiplier_;
    Angle const angular_resolution_;
    double const sin²_angular_resolution_;
    double const tan_angular_resolution_;
    double const tan_field_of_view_;
    friend class Planetarium;
  };

  using PlottingToScaledSpaceConversion =
      std::function<ScaledSpacePoint(Instant const&,
                                     Position<Navigation> const&)>;

  // TODO(phl): All this Navigation is weird.  Should it be named Plotting?
  // In particular Navigation vs. NavigationFrame is a mess.
  Planetarium(Parameters const& parameters,
              Perspective<Navigation, Camera> perspective,
              not_null<Ephemeris<Barycentric> const*> ephemeris,
              not_null<PlottingFrame const*> plotting_frame,
              PlottingToScaledSpaceConversion plotting_to_scaled_space);

  // A no-op method that just returns all the points in the trajectory view.
  RP2Lines<Length, Camera> PlotMethod0(
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      Instant const& now,
      bool reverse) const;

  // A method that coalesces segments until they are larger than the angular
  // resolution.
  RP2Lines<Length, Camera> PlotMethod1(
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      Instant const& now,
      bool reverse) const;

  // A method that plots the cubic Hermite spline interpolating the trajectory,
  // using an adaptive step size to keep the error between the straight segments
  // and the actual spline below and close to the angular resolution.
  RP2Lines<Length, Camera> PlotMethod2(
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      Instant const& now,
      bool reverse) const;

  // The same method, operating on the `Trajectory` interface.
  RP2Lines<Length, Camera> PlotMethod2(
      TrajectoryView<Barycentric> const& trajectory,
      Instant const& now,
      bool reverse,
      Length* minimal_distance = nullptr) const;

  // A method similar to PlotMethod2, but which produces a three-dimensional
  // trajectory in scaled space instead of projecting and hiding.  It uses the
  // apparent angle of the sagitta as the metric to analyse curvature.
  void PlotMethod3(
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      bool reverse,
      std::function<void(ScaledSpacePoint const&)> const& add_point,
      int max_points) const;

  // The same method, operating on the `Trajectory` interface for any frame that
  // can be converted to `Navigation`.
  template<typename Frame>
  void PlotMethod3(
      TrajectoryView<Frame> const& trajectory,
      bool reverse,
      std::function<void(ScaledSpacePoint const&)> const& add_point,
      int max_points,
      Length* minimal_distance = nullptr) const;

  // A method similar to PlotMethod3, but which uses the RMS of the apparent
  // distance between the trajectory and line segments.
  void PlotMethod4(
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      bool reverse,
      std::function<void(ScaledSpacePoint const&)> const& add_point,
      int max_points) const;

  // The same method, operating on the `Trajectory` interface for any frame that
  // can be converted to `Navigation`.
  template<typename Frame>
  void PlotMethod4(
      TrajectoryView<Frame> const& trajectory,
      bool reverse,
      std::function<void(ScaledSpacePoint const&)> const& add_point,
      int max_points,
      Length* minimal_distance = nullptr) const;

 private:
  // Computes the coordinates of the spheres that represent the `ephemeris_`
  // bodies.  These coordinates are in the `plotting_frame_` at time `now`.
  std::vector<Sphere<Navigation>> ComputePlottableSpheres(
      Instant const& now) const;

  // Computes the segments of the trajectory view that are not hidden by the
  // `plottable_spheres`.
  Segments<Navigation> ComputePlottableSegments(
      const std::vector<Sphere<Navigation>>& plottable_spheres,
      DiscreteTrajectoryView<Barycentric> const& trajectory) const;

  // Computes the proper motion (in the astronomical sense) of the given point
  // and velocity seen from a frame centered at the origin of `Camera`.  This
  // is a uniform rotation on a great circle.
  AngularVelocity<Navigation> ProperMotion(
      DegreesOfFreedom<Navigation> const& degrees_of_freedom) const;

  Parameters const parameters_;
  Perspective<Navigation, Camera> const perspective_;
  not_null<Ephemeris<Barycentric> const*> const ephemeris_;
  not_null<PlottingFrame const*> const plotting_frame_;
  PlottingToScaledSpaceConversion plotting_to_scaled_space_;
};

inline ScaledSpacePoint ScaledSpacePoint::FromCoordinates(
    R3Element<double> const& coordinates) {
  return ScaledSpacePoint{.x = static_cast<float>(coordinates.x),
                          .y = static_cast<float>(coordinates.y),
                          .z = static_cast<float>(coordinates.z)};
}

}  // export
}  // namespace internal

export using internal::Planetarium;
export using internal::ScaledSpacePoint;

}  // namespace _planetarium
}  // namespace ksp_plugin
}  // namespace principia

#include "ksp_plugin/planetarium_body.hpp"
