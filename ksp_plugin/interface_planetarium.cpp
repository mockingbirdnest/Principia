module principia.ksp_plugin.interface_planetarium;

import std;

import "absl/log/check.h";
import "absl/log/die_if_null.h";
import "absl/log/log.h";

import principia.geometry.affine_map;
import principia.geometry.grassmann;
import principia.geometry.orthogonal_map;
import principia.geometry.perspective;
import principia.geometry.orthogonal_map;
import principia.geometry.space_transformations;
import principia.journal.method;
import principia.journal.profiles;  // 🧙 For generated profiles.
import principia.ksp_plugin.frames;
import principia.ksp_plugin.interface;
import principia.ksp_plugin.planetarium;
import principia.ksp_plugin.renderer;
import principia.physics.discrete_trajectory;
import principia.physics.discrete_trajectory_view;
import principia.physics.trajectory_view;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace interface {

using namespace principia::geometry::_affine_map;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_perspective;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space_transformations;
using namespace principia::journal::_method;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_planetarium;
using namespace principia::ksp_plugin::_renderer;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_discrete_trajectory_view;
using namespace principia::physics::_trajectory_view;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

Planetarium* __cdecl principia__PlanetariumCreate(
    Plugin const* const plugin,
    XYZ const sun_world_position,
    XYZ const xyz_opengl_camera_x_in_world,
    XYZ const xyz_opengl_camera_y_in_world,
    XYZ const xyz_opengl_camera_z_in_world,
    XYZ const xyz_camera_position_in_world,
    double const focal,
    double const field_of_view,
    double const inverse_scale_factor,
    double const angular_resolution,
    XYZ const scaled_space_origin) {
  journal::Method<journal::PlanetariumCreate> m({plugin,
                                                 sun_world_position,
                                                 xyz_opengl_camera_x_in_world,
                                                 xyz_opengl_camera_y_in_world,
                                                 xyz_opengl_camera_z_in_world,
                                                 xyz_camera_position_in_world,
                                                 focal,
                                                 field_of_view,
                                                 inverse_scale_factor,
                                                 angular_resolution,
                                                 scaled_space_origin});
  Renderer const& renderer = ABSL_DIE_IF_NULL(plugin)->renderer();

  Multivector<double, World, 1> const opengl_camera_x_in_world(
      FromXYZ(xyz_opengl_camera_x_in_world));
  Multivector<double, World, 1> const opengl_camera_y_in_world(
      FromXYZ(xyz_opengl_camera_y_in_world));
  Multivector<double, World, 2> const opengl_camera_z_in_world(
      FromXYZ(xyz_opengl_camera_z_in_world));
  // Note the minus sign for z below because our convention with respect to the
  // orientation of z is opposite that of OpenGL.
  Rotation<Camera, World> const camera_to_world_rotation(
      opengl_camera_x_in_world,
      opengl_camera_y_in_world,
      -opengl_camera_z_in_world);
  Position<World> const camera_position_in_world =
      FromXYZ<Position<World>>(xyz_camera_position_in_world);

  RigidTransformation<Camera, World> const camera_to_world_affine_map(
      Camera::origin,
      camera_position_in_world,
      camera_to_world_rotation.Forget<OrthogonalMap>());
  Similarity<World, Navigation> const
      world_to_plotting_affine_map =
          renderer.WorldToPlotting(plugin->CurrentTime(),
                                   FromXYZ<Position<World>>(sun_world_position),
                                   plugin->PlanetariumRotation());

  Planetarium::Parameters const parameters(
      /*sphere_radius_multiplier=*/1.0,
      angular_resolution * Radian,
      field_of_view * Radian);
  Perspective<Navigation, Camera> const perspective(
      world_to_plotting_affine_map *
          camera_to_world_affine_map.Forget<Similarity>(),
      focal * Metre);

  auto const plotting_to_scaled_space =
      [plotting_to_world = world_to_plotting_affine_map.Inverse(),
       scaled_space_origin = FromXYZ<Position<World>>(scaled_space_origin),
       inverse_scale_factor = inverse_scale_factor * (1 / Metre)](
          Instant const&,
          Position<Navigation> const& plotted_point) {
        return ScaledSpacePoint::FromCoordinates(
            ((plotting_to_world(plotted_point) - scaled_space_origin) *
             inverse_scale_factor).coordinates());
      };
  return m.Return(
      plugin->NewPlanetarium(
          parameters,
          perspective,
          plotting_to_scaled_space).release());
}

void __cdecl principia__PlanetariumDelete(
    Planetarium const** const planetarium) {
  journal::Method<journal::PlanetariumDelete> m({planetarium}, {planetarium});
  CHECK(planetarium != nullptr);
  TakeOwnership(planetarium);
  return m.Return();
}

// Fills the array of size `vertices_size` at `vertices` with vertices for the
// rendering of the segment with the given index in the flight plan of the
// vessel with the given GUID.
void __cdecl principia__PlanetariumPlotFlightPlanSegment(
    Planetarium const* const planetarium,
    Plugin const* const plugin,
    char const* const vessel_guid,
    int const index,
    double const* const t_max,
    ScaledSpacePoint* const vertices,
    int const vertices_size,
    int* const vertex_count) {
  journal::Method<journal::PlanetariumPlotFlightPlanSegment> m(
      {planetarium, plugin, vessel_guid, index, t_max, vertices, vertices_size},
      {vertex_count});
  CHECK(plugin != nullptr);
  CHECK(planetarium != nullptr);
  *vertex_count = 0;

  auto const plotting_frame = plugin->renderer().GetPlottingFrame();
  Vessel const& vessel = *plugin->GetVessel(vessel_guid);
  auto const payload = vessel.GetPayload(plotting_frame);
  CHECK(vessel.has_flight_plan()) << vessel_guid;
  FlightPlan const& flight_plan = vessel.flight_plan();
  auto const segment = flight_plan.GetSegment(index);
  // TODO(egg): this is ugly; we should centralize rendering.
  // If this is a burn and we cannot render the beginning of the burn, we
  // render none of it, otherwise we try to render the Frenet trihedron at the
  // start and we fail.
  if (index % 2 == 0 ||
      segment->empty() ||
      segment->front().time >= plotting_frame->t_min()) {
    DiscreteTrajectoryView segment_view(&flight_plan.GetAllSegments(), segment);
    segment_view.Restrict(payload.plottable_time_interval);
    if (t_max != nullptr) {
      segment_view.Restrict(InfinitePast, FromGameTime(*plugin, *t_max));
    }
    planetarium->PlotMethod4(
        segment_view,
        /*reverse=*/false,
        [vertices, vertex_count](ScaledSpacePoint const& vertex) {
          vertices[(*vertex_count)++] = vertex;
        },
        vertices_size);
  }
  return m.Return();
}

// Fills the array of size `vertices_size` at `vertices` with vertices for the
// rendered prediction of the vessel with the given GUID.
void __cdecl principia__PlanetariumPlotPrediction(
    Planetarium const* const planetarium,
    Plugin const* const plugin,
    char const* const vessel_guid,
    double const* const t_max,
    ScaledSpacePoint* const vertices,
    int const vertices_size,
    int* const vertex_count) {
  journal::Method<journal::PlanetariumPlotPrediction> m(
      {planetarium, plugin, vessel_guid, t_max, vertices, vertices_size},
      {vertex_count});
  CHECK(plugin != nullptr);
  CHECK(planetarium != nullptr);
  *vertex_count = 0;

  auto const plotting_frame = plugin->renderer().GetPlottingFrame();
  Vessel const& vessel = *plugin->GetVessel(vessel_guid);
  auto const payload = vessel.GetPayload(plotting_frame);
  DiscreteTrajectoryView prediction_view(&vessel.trajectory(),
                                         vessel.prediction());
  prediction_view.Restrict(payload.plottable_time_interval);
  if (t_max != nullptr) {
    prediction_view.Restrict(InfinitePast, FromGameTime(*plugin, *t_max));
  }
  planetarium->PlotMethod4(
      prediction_view,
      /*reverse=*/false,
      [vertices, vertex_count](ScaledSpacePoint const& vertex) {
        vertices[(*vertex_count)++] = vertex;
      },
      vertices_size);
  return m.Return();
}

// Fills the array of size `vertices_size` at `vertices` with vertices for the
// rendered past trajectory of the vessel with the given GUID; the
// trajectory goes back `max_history_length` seconds before the present time (or
// to the earliest time available if the relevant `t_min` is more recent).
void __cdecl principia__PlanetariumPlotPsychohistory(
    Planetarium const* const planetarium,
    Plugin const* const plugin,
    char const* const vessel_guid,
    double const max_history_length,
    double const* const t_max,
    ScaledSpacePoint* const vertices,
    int const vertices_size,
    int* const vertex_count) {
  journal::Method<journal::PlanetariumPlotPsychohistory> m(
      {planetarium,
       plugin,
       vessel_guid,
       max_history_length,
       t_max,
       vertices,
       vertices_size},
      {vertex_count});
  CHECK(plugin != nullptr);
  CHECK(planetarium != nullptr);
  *vertex_count = 0;

  // Do not plot the psychohistory when there is a target vessel as it is
  // misleading.
  if (plugin->renderer().HasTargetVessel()) {
    return m.Return();
  } else {
    auto const plotting_frame = plugin->renderer().GetPlottingFrame();
    auto& vessel = *plugin->GetVessel(vessel_guid);
    auto const payload = vessel.GetPayload(plotting_frame);
    auto const& trajectory = vessel.trajectory();
    auto const& psychohistory = vessel.psychohistory();

    Instant const desired_first_time =
        plugin->CurrentTime() - max_history_length * Second;

    // Since we would want to plot starting from `desired_first_time`, ask the
    // reanimator to reconstruct the past.  That may take a while, during which
    // time the history will be shorter than desired.
    vessel.RequestReanimation(desired_first_time);

    DiscreteTrajectoryView psychohistory_view(
        &trajectory,
        trajectory.lower_bound(desired_first_time),
        psychohistory->end());
    psychohistory_view.Restrict(payload.plottable_time_interval);
    if (t_max != nullptr) {
      psychohistory_view.Restrict(InfinitePast, FromGameTime(*plugin, *t_max));
    }
    planetarium->PlotMethod4(
        psychohistory_view,
        /*reverse=*/true,
        [vertices, vertex_count](ScaledSpacePoint const& vertex) {
          vertices[(*vertex_count)++] = vertex;
        },
        vertices_size);
    return m.Return();
  }
}

// Fills the array of size `vertices_size` at `vertices` with vertices for the
// rendered past trajectory of the celestial with the given `CityHash`; the
// trajectory goes back `max_history_length` seconds before the present time (or
// to the earliest time available if the relevant `t_min` is more recent).
void __cdecl principia__PlanetariumPlotCelestialPastTrajectory(
    Planetarium const* const planetarium,
    Plugin const* const plugin,
    std::uint64_t const celestial_city,
    char const* const vessel_guid,
    double const max_history_length,
    ScaledSpacePoint* const vertices,
    int const vertices_size,
    double* const minimal_distance_from_camera,
    int* const vertex_count) {
  journal::Method<journal::PlanetariumPlotCelestialPastTrajectory> m(
      {planetarium,
       plugin,
       celestial_city,
       vessel_guid,
       max_history_length,
       vertices,
       vertices_size},
      {minimal_distance_from_camera, vertex_count});
  CHECK(plugin != nullptr);
  CHECK(planetarium != nullptr);
  *vertex_count = 0;

  // Do not plot the past when there is a target vessel as it is misleading.
  if (plugin->renderer().HasTargetVessel()) {
    *minimal_distance_from_camera = std::numeric_limits<double>::infinity();
    return m.Return();
  } else {
    auto const& celestial_trajectory =
        plugin->GetCelestial(celestial_city).trajectory();
    Instant const desired_first_time =
        plugin->CurrentTime() - max_history_length * Second;

    // Since we would want to plot starting from `desired_first_time`, ask the
    // reanimator to reconstruct the past.  That may take a while, during which
    // time the history will be shorter than desired.
    plugin->RequestReanimation(desired_first_time);

    // The active vessel is used to limit the time range that we display.
    TrajectoryView celestial_view(&celestial_trajectory);
    celestial_view.Restrict(desired_first_time, plugin->CurrentTime());
    if (vessel_guid != nullptr) {
      auto const plotting_frame = plugin->renderer().GetPlottingFrame();
      auto const& vessel = *plugin->GetVessel(vessel_guid);
      auto const payload = vessel.GetPayload(plotting_frame);
      celestial_view.Restrict(payload.plottable_time_interval);
    }

    Length minimal_distance;
    planetarium->PlotMethod4(
        celestial_view,
        /*reverse=*/true,
        [vertices, vertex_count](ScaledSpacePoint const& vertex) {
          vertices[(*vertex_count)++] = vertex;
        },
        vertices_size,
        &minimal_distance);
    *minimal_distance_from_camera = minimal_distance / Metre;
    return m.Return();
  }
}

// Fills the array of size `vertices_size` at `vertices` with vertices for the
// rendered future trajectory of the celestial with the given `CityHash`; the
// trajectory goes as far as the furthest of the final time of the prediction or
// that of the flight plan.
void __cdecl principia__PlanetariumPlotCelestialFutureTrajectory(
    Planetarium const* const planetarium,
    Plugin const* const plugin,
    std::uint64_t const celestial_city,
    char const* const vessel_guid,
    ScaledSpacePoint* const vertices,
    int const vertices_size,
    double* const minimal_distance_from_camera,
    int* const vertex_count) {
  journal::Method<journal::PlanetariumPlotCelestialFutureTrajectory> m(
      {planetarium,
       plugin,
       celestial_city,
       vessel_guid,
       vertices,
       vertices_size},
      {minimal_distance_from_camera, vertex_count});
  CHECK(plugin != nullptr);
  CHECK(planetarium != nullptr);
  *vertex_count = 0;

  // Do not plot the past when there is a target vessel as it is misleading.
  // TODO(egg): This is the future, not the past!
  if (plugin->renderer().HasTargetVessel()) {
    *minimal_distance_from_camera = std::numeric_limits<double>::infinity();
    return m.Return();
  } else {
    auto const plotting_frame = plugin->renderer().GetPlottingFrame();
    auto const& vessel = *plugin->GetVessel(vessel_guid);
    auto const payload = vessel.GetPayload(plotting_frame);
    Instant const prediction_final_time = vessel.prediction()->t_max();
    Instant const final_time =
        vessel.has_flight_plan()
            ? std::max(GetFlightPlan(*plugin, vessel_guid).actual_final_time(),
                       prediction_final_time)
            : prediction_final_time;

    auto const& celestial_trajectory =
        plugin->GetCelestial(celestial_city).trajectory();
    // No need to request reanimation here because the current time of the
    // plugin is necessarily covered.
    TrajectoryView celestial_view(&celestial_trajectory);
    celestial_view.Restrict(/*t_min=*/plugin->CurrentTime(),
                            /*t_max=*/final_time);
    celestial_view.Restrict(payload.plottable_time_interval);

    Length minimal_distance;
    planetarium->PlotMethod4(
        celestial_view,
        /*reverse=*/false,
        [vertices, vertex_count](ScaledSpacePoint const& vertex) {
          vertices[(*vertex_count)++] = vertex;
        },
        vertices_size,
        &minimal_distance);
    *minimal_distance_from_camera = minimal_distance / Metre;
    return m.Return();
  }
}

// Fills the array of size `vertices_size` at `vertices` with vertices for the
// rendered prediction of the vessel with the given GUID.
void __cdecl principia__PlanetariumPlotEquipotential(
    Planetarium const* const planetarium,
    Plugin const* const plugin,
    int const index,
    ScaledSpacePoint* const vertices,
    int const vertices_size,
    int* const vertex_count) {
  journal::Method<journal::PlanetariumPlotEquipotential> m(
      {planetarium, plugin, index, vertices, vertices_size},
      {vertex_count});
  CHECK(plugin != nullptr);
  CHECK(planetarium != nullptr);
  *vertex_count = 0;

  auto const& equipotentials =
      *ABSL_DIE_IF_NULL(plugin->geometric_potential_plotter().equipotentials());
  CHECK_GE(index, 0);
  CHECK_LT(index, equipotentials.lines.size());

  planetarium->PlotMethod4(
      DiscreteTrajectoryView(&equipotentials.lines[index]),
      /*reverse=*/false,
      [vertices, vertex_count](ScaledSpacePoint const& vertex) {
        vertices[(*vertex_count)++] = vertex;
      },
      vertices_size);
  return m.Return();
}

}  // namespace interface
}  // namespace principia
