module principia.ksp_plugin.interface_flight_plan;

import std;

import "absl/log/check.h";
import "absl/log/log.h";

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.orthogonal_map;
import principia.geometry.permutation;
import principia.geometry.r3_element;
import principia.journal.method;
import principia.journal.profiles;  // 🧙 For generated profiles.
import principia.ksp_plugin.flight_plan;
import principia.ksp_plugin.flight_plan_optimization_driver;
import principia.ksp_plugin.flight_plan_optimizer;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.interface;
import principia.ksp_plugin.iterators;
import principia.ksp_plugin.renderer;
import principia.ksp_plugin.vessel;
import principia.physics.apsides;
import principia.physics.barycentric_rotating_reference_frame;
import principia.physics.body_centred_body_direction_reference_frame;
import principia.physics.body_centred_non_rotating_reference_frame;
import principia.physics.body_surface_reference_frame;
import principia.physics.discrete_trajectory;
import principia.physics.discrete_trajectory_view;
import principia.physics.rigid_reference_frame;
import principia.quantities.constants;
import principia.quantities.si;

namespace principia {
namespace interface {

using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_permutation;
using namespace principia::geometry::_r3_element;
using namespace principia::journal::_method;
using namespace principia::ksp_plugin::_flight_plan;
using namespace principia::ksp_plugin::_flight_plan_optimization_driver;
using namespace principia::ksp_plugin::_flight_plan_optimizer;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_iterators;
using namespace principia::ksp_plugin::_renderer;
using namespace principia::ksp_plugin::_vessel;
using namespace principia::physics::_apsides;
using namespace principia::physics::_barycentric_rotating_reference_frame;
using namespace principia::physics::_body_centred_body_direction_reference_frame;  // NOLINT
using namespace principia::physics::_body_centred_non_rotating_reference_frame;
using namespace principia::physics::_body_surface_reference_frame;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_discrete_trajectory_view;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::quantities::_constants;
using namespace principia::quantities::_si;

namespace {

NavigationManœuvre::Burn FromInterfaceBurn(Plugin const& plugin,
                                           Burn const& burn) {
  std::optional<NavigationManœuvre::Intensity> navigation_manœuvre_intensity;
  auto const& intensity = burn.intensity;
  switch (intensity.coordinate_system) {
    case CoordinateSystem::CARTESIAN_TNB: {
      navigation_manœuvre_intensity = NavigationManœuvre::Intensity(
          FromXYZ<R3Element<Speed>>(intensity.xyz));
      break;
    }
    case CoordinateSystem::SPHERICAL_TNB:
    case CoordinateSystem::SPHERICAL_NBT:
    case CoordinateSystem::SPHERICAL_BTN: {
      EvenPermutation coordinate_permutation;
      switch (intensity.coordinate_system) {
        case CoordinateSystem::SPHERICAL_TNB:
          coordinate_permutation = EvenPermutation::XYZ;
          break;
        case CoordinateSystem::SPHERICAL_BTN:
          coordinate_permutation = EvenPermutation::YZX;
          break;
        case CoordinateSystem::SPHERICAL_NBT:
          coordinate_permutation = EvenPermutation::ZXY;
          break;
      }
      auto const& spherical_coordinates = intensity.spherical_coordinates;
      navigation_manœuvre_intensity = NavigationManœuvre::Intensity(
          Permutation<PermutedFrenet<Navigation>, Frenet<Navigation>>(
              coordinate_permutation),
          RadiusLatitudeLongitude<Speed>(
              spherical_coordinates.radius * (Metre / Second),
              spherical_coordinates.latitude_in_degrees * Degree,
              spherical_coordinates.longitude_in_degrees * Degree));
      break;
    }
  }
  NavigationManœuvre::Timing timing;
  timing.initial_time = FromGameTime(plugin, burn.initial_time);
  return {.intensity = *navigation_manœuvre_intensity,
          .timing = timing,
          .actuator = static_cast<serialization::Actuator>(burn.actuator),
          .thrust = burn.thrust_in_kilonewtons * Kilo(Newton),
          .specific_impulse =
              burn.specific_impulse_in_seconds_g0 * Second * StandardGravity,
          .frame = NewNavigationFrame(plugin, burn.frame),
          .is_inertially_fixed = burn.is_inertially_fixed};
}

Burn GetBurn(Plugin const& plugin,
             NavigationManœuvre const& manœuvre) {
  // When building the parameters, make sure that the "optional" fields get a
  // deterministic default.
  NavigationFrameParameters parameters;
  parameters.centre_city = no_city;
  parameters.primary_city = no_city;
  parameters.secondary_city = no_city;

  int number_of_subclasses = 0;

  {
    auto const* barycentric_rotating_reference_frame = dynamic_cast<
        BarycentricRotatingReferenceFrame<Barycentric, Navigation> const*>(
            &*manœuvre.frame());
    if (barycentric_rotating_reference_frame != nullptr) {
      ++number_of_subclasses;
      parameters.extension = serialization::BarycentricRotatingReferenceFrame::
          kExtensionFieldNumber;
      // A barycentric rotating reference frame can have multiple secondaries
      // since ابن الهيثم and multiple primaries since 伊藤, but it has not been
      // possible to set a manœuvre frame to barycentric since Haar, so this
      // cannot happen in this compatibility path.
      CHECK_EQ(barycentric_rotating_reference_frame->primaries().size(), 1);
      parameters.primary_city = plugin.CelestialCityHashOfBody(
          *barycentric_rotating_reference_frame->primaries().front());
      CHECK_EQ(barycentric_rotating_reference_frame->secondaries().size(), 1);
      parameters.secondary_city = plugin.CelestialCityHashOfBody(
          *barycentric_rotating_reference_frame->secondaries().front());
    }
  }

  {
    auto const* body_centred_body_direction_reference_frame = dynamic_cast<
        BodyCentredBodyDirectionReferenceFrame<Barycentric, Navigation> const*>(
            &*manœuvre.frame());
    if (body_centred_body_direction_reference_frame != nullptr) {
      ++number_of_subclasses;
      parameters.extension = serialization::
          BodyCentredBodyDirectionReferenceFrame::kExtensionFieldNumber;
      parameters.primary_city = plugin.CelestialCityHashOfBody(
          *body_centred_body_direction_reference_frame->primary());
      parameters.secondary_city = plugin.CelestialCityHashOfBody(
          *body_centred_body_direction_reference_frame->secondary());
    }
  }

  {
    auto const* body_centred_non_rotating_reference_frame = dynamic_cast<
        BodyCentredNonRotatingReferenceFrame<Barycentric, Navigation> const*>(
            &*manœuvre.frame());
    if (body_centred_non_rotating_reference_frame != nullptr) {
      ++number_of_subclasses;
      parameters.extension = serialization::
          BodyCentredNonRotatingReferenceFrame::kExtensionFieldNumber;
      parameters.centre_city = plugin.CelestialCityHashOfBody(
          *body_centred_non_rotating_reference_frame->centre());
    }
  }

  {
    auto const* body_surface_reference_frame = dynamic_cast<
        BodySurfaceReferenceFrame<Barycentric, Navigation> const*>(
            &*manœuvre.frame());
    if (body_surface_reference_frame != nullptr) {
      ++number_of_subclasses;
      parameters.extension =
          serialization::BodySurfaceReferenceFrame::kExtensionFieldNumber;
      parameters.centre_city = plugin.CelestialCityHashOfBody(
          *body_surface_reference_frame->centre());
    }
  }

  CHECK_EQ(number_of_subclasses, 1) << "Could not construct frame parameters";

  return {.actuator = static_cast<interface::Actuator>(manœuvre.actuator()),
          .thrust_in_kilonewtons = manœuvre.thrust() / Kilo(Newton),
          .specific_impulse_in_seconds_g0 =
              manœuvre.specific_impulse() / (Second * StandardGravity),
          .frame = parameters,
          .initial_time = ToGameTime(plugin, manœuvre.initial_time()),
          .intensity = ToIntensity(manœuvre.intensity()),
          .is_inertially_fixed = manœuvre.is_inertially_fixed()};
}

NavigationManoeuvre* ToNewInterfaceNavigationManoeuvre(
    Plugin const& plugin,
    NavigationManœuvre const& manœuvre) {
  return new NavigationManoeuvre{
      .burn = GetBurn(plugin, manœuvre),
      .initial_mass_in_tonnes = manœuvre.initial_mass() / Tonne,
      .final_mass_in_tonnes = manœuvre.final_mass() / Tonne,
      .mass_flow = manœuvre.mass_flow() / (Kilogram / Second),
      .duration = manœuvre.duration() / Second,
      .final_time = ToGameTime(plugin, manœuvre.final_time()),
      .time_of_half_delta_v = ToGameTime(plugin, manœuvre.time_of_half_Δv()),
      .time_to_half_delta_v = manœuvre.time_to_half_Δv() / Second};
}

}  // namespace

int __cdecl principia__FlightPlanCount(Plugin const* const plugin,
                                       char const* const vessel_guid) {
  journal::Method<journal::FlightPlanCount> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(plugin->GetVessel(vessel_guid)->flight_plan_count());
}

void __cdecl principia__FlightPlanCreate(Plugin const* const plugin,
                                         char const* const vessel_guid,
                                         double const final_time,
                                         double const mass_in_tonnes) {
  journal::Method<journal::FlightPlanCreate> m({plugin,
                                                vessel_guid,
                                                final_time,
                                                mass_in_tonnes});
  CHECK(plugin != nullptr);
  plugin->CreateFlightPlan(vessel_guid,
                           FromGameTime(*plugin, final_time),
                           mass_in_tonnes * Tonne);
  return m.Return();
}

void __cdecl principia__FlightPlanDelete(Plugin const* const plugin,
                                         char const* const vessel_guid) {
  journal::Method<journal::FlightPlanDelete> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  plugin->GetVessel(vessel_guid)->DeleteFlightPlan();
  return m.Return();
}

void __cdecl principia__FlightPlanDuplicate(Plugin const* const plugin,
                                            char const* const vessel_guid) {
  journal::Method<journal::FlightPlanDuplicate> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  plugin->GetVessel(vessel_guid)->DuplicateFlightPlan();
  return m.Return();
}

bool __cdecl principia__FlightPlanExists(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanExists> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(plugin->GetVessel(vessel_guid)->has_flight_plan());
}

double __cdecl principia__FlightPlanGetActualFinalTime(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanGetActualFinalTime> m(
      {plugin, vessel_guid});
  return m.Return(
      ToGameTime(*plugin,
                 GetFlightPlan(*plugin, vessel_guid).actual_final_time()));
}

FlightPlanAdaptiveStepParameters __cdecl
principia__FlightPlanGetAdaptiveStepParameters(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanGetAdaptiveStepParameters> m(
      {plugin, vessel_guid});
  CHECK(plugin != nullptr);
  auto const& flight_plan = GetFlightPlan(*plugin, vessel_guid);
  return m.Return(ToFlightPlanAdaptiveStepParameters(
                      flight_plan.adaptive_step_parameters(),
                      flight_plan.generalized_adaptive_step_parameters()));
}

Status* __cdecl principia__FlightPlanGetAnomalousStatus(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanGetAnomalousStatus> m(
      {plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(
      ToNewStatus(GetFlightPlan(*plugin, vessel_guid).anomalous_status()));
}

OrbitAnalysis* __cdecl principia__FlightPlanGetCoastAnalysis(
    Plugin const* const plugin,
    char const* const vessel_guid,
    int const* const revolutions_per_cycle,
    int const* const days_per_cycle,
    int const ground_track_revolution,
    int const index,
    OrbitAnalysisPlotOptions const* const plot_options) {
  journal::Method<journal::FlightPlanGetCoastAnalysis> m(
      {plugin,
       vessel_guid,
       revolutions_per_cycle,
       days_per_cycle,
       ground_track_revolution,
       index});
  CHECK(plugin != nullptr);
  auto& flight_plan = GetFlightPlan(*plugin, vessel_guid);
  auto const analysis =
      NewOrbitAnalysis(flight_plan.analysis(index),
                       *plugin,
                       /*revolutions_per_cycle=*/revolutions_per_cycle,
                       /*days_per_cycle=*/days_per_cycle,
                       /*ground_track_revolution=*/ground_track_revolution,
                       plot_options);
  analysis->progress_of_next_analysis = flight_plan.progress_of_analysis(index);
  return m.Return(analysis);
}

double __cdecl principia__FlightPlanGetDesiredFinalTime(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanGetDesiredFinalTime> m(
      {plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(
      ToGameTime(*plugin,
                 GetFlightPlan(*plugin, vessel_guid).desired_final_time()));
}

XYZ __cdecl principia__FlightPlanGetGuidance(Plugin const* const plugin,
                                             char const* const vessel_guid,
                                             int const index) {
  journal::Method<journal::FlightPlanGetGuidance> m(
      {plugin, vessel_guid, index});
  CHECK(plugin != nullptr);
  auto const& manœuvre = GetFlightPlan(*plugin, vessel_guid).GetManœuvre(index);
  Vector<double, World> result;
  if (manœuvre.is_inertially_fixed()) {
    result = plugin->renderer().BarycentricToWorld(
                 plugin->PlanetariumRotation())(manœuvre.InertialDirection());
  } else {
    result = (plugin->CurrentTime() < manœuvre.initial_time()
                  ? plugin->renderer().BarycentricToWorld(
                        plugin->PlanetariumRotation()) *
                        manœuvre.FrenetFrame()
                  : plugin->renderer().FrenetToWorld(
                        *plugin->GetVessel(vessel_guid),
                        *manœuvre.frame(),
                        plugin->PlanetariumRotation()))(manœuvre.direction());
  }
  return m.Return(ToXYZ(result));
}

double __cdecl principia__FlightPlanGetInitialTime(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanGetInitialTime> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(
      ToGameTime(*plugin,
                 GetFlightPlan(*plugin, vessel_guid).initial_time()));
}

NavigationManoeuvre* __cdecl principia__FlightPlanGetManoeuvre(
    Plugin const* const plugin,
    char const* const vessel_guid,
    int const index) {
  journal::Method<journal::FlightPlanGetManoeuvre> m({plugin,
                                                      vessel_guid,
                                                      index});
  CHECK(plugin != nullptr);
  return m.Return(ToNewInterfaceNavigationManoeuvre(
                      *plugin,
                      GetFlightPlan(*plugin, vessel_guid).GetManœuvre(index)));
}

NavigationManoeuvreFrenetTrihedron __cdecl
principia__FlightPlanGetManoeuvreFrenetTrihedron(Plugin const* const plugin,
                                                 char const* const vessel_guid,
                                                 int const index) {
  journal::Method<journal::FlightPlanGetManoeuvreFrenetTrihedron> m(
      {plugin, vessel_guid, index});
  CHECK(plugin != nullptr);

  NavigationManœuvre const& manœuvre =
      GetFlightPlan(*plugin, vessel_guid).GetManœuvre(index);
  OrthogonalMap<Frenet<Navigation>, World> const frenet_to_plotted_world =
      plugin->renderer().FrenetToWorld(plugin->CurrentTime(),
                                       manœuvre,
                                       plugin->PlanetariumRotation());
  NavigationManoeuvreFrenetTrihedron result;
  result.tangent = ToXYZ(
      frenet_to_plotted_world(Vector<double, Frenet<Navigation>>({1, 0, 0})));
  result.normal = ToXYZ(
      frenet_to_plotted_world(Vector<double, Frenet<Navigation>>({0, 1, 0})));
  result.binormal = ToXYZ(
      frenet_to_plotted_world(Vector<double, Frenet<Navigation>>({0, 0, 1})));

  return m.Return(result);
}

XYZ __cdecl principia__FlightPlanGetManoeuvreInitialPlottedVelocity(
    Plugin const* const plugin,
    char const* const vessel_guid,
    int const index) {
  journal::Method<journal::FlightPlanGetManoeuvreInitialPlottedVelocity> m(
      {plugin, vessel_guid, index});
  CHECK(plugin != nullptr);

  // Note that we cannot use the velocity producted by
  // `FlightPlanRenderedManoeuvre` here because it is fictitious, see the
  // "Lasciate ogne speranza" comment.
  auto const& [t, dof] =
      GetFlightPlan(*plugin, vessel_guid).GetSegment(2 * index)->back();
  Velocity<Navigation> const v =
      plugin->renderer().BarycentricToPlotting(t)(dof).velocity();
  return m.Return(ToXYZ(plugin->renderer().PlottingToWorld(
      plugin->CurrentTime(), plugin->PlanetariumRotation())(v)));
}

Status* __cdecl principia__FlightPlanInsert(Plugin const* const plugin,
                                            char const* const vessel_guid,
                                            Burn const& burn,
                                            int const index) {
  journal::Method<journal::FlightPlanInsert> m(
      {plugin, vessel_guid, burn, index});
  CHECK(plugin != nullptr);
  auto const status = GetFlightPlan(*plugin, vessel_guid)
                          .Insert(FromInterfaceBurn(*plugin, burn), index);
  plugin->ExtendPredictionForFlightPlan(vessel_guid);
  return m.Return(ToNewStatus(status));
}

int __cdecl principia__FlightPlanNumberOfAnomalousManoeuvres(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanNumberOfAnomalousManoeuvres> m(
      {plugin,
       vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(GetFlightPlan(*plugin, vessel_guid).
                      number_of_anomalous_manœuvres());
}

int __cdecl principia__FlightPlanNumberOfManoeuvres(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanNumberOfManoeuvres> m({plugin,
                                                            vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(GetFlightPlan(*plugin, vessel_guid).number_of_manœuvres());
}

int __cdecl principia__FlightPlanNumberOfSegments(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanNumberOfSegments> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(GetFlightPlan(*plugin, vessel_guid).number_of_segments());
}

int __cdecl principia__FlightPlanOptimizationDriverInProgress(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanOptimizationDriverInProgress> m(
      {plugin, vessel_guid});
  CHECK(plugin != nullptr);
  auto& vessel = *plugin->GetVessel(vessel_guid);
  auto const maybe_parameters = vessel.FlightPlanOptimizationDriverInProgress();
  if (maybe_parameters.has_value()) {
    return m.Return(maybe_parameters->index);
  } else {
    return m.Return(-1);
  }
}

void __cdecl principia__FlightPlanOptimizationDriverMake(
    Plugin const* const plugin,
    char const* const vessel_guid,
    double const distance,
    double const* const inclination_in_degrees,
    std::uint64_t const celestial_city,
    NavigationFrameParameters const& navigation_frame_parameters) {
  journal::Method<journal::FlightPlanOptimizationDriverMake> m(
      {plugin,
       vessel_guid,
       distance,
       inclination_in_degrees,
       celestial_city,
       navigation_frame_parameters});
  CHECK(plugin != nullptr);
  auto& vessel = *plugin->GetVessel(vessel_guid);
  const auto& celestial = plugin->GetCelestial(celestial_city);

  std::vector<FlightPlanOptimizer::MetricFactory> factories = {
      FlightPlanOptimizer::ForCelestialDistance(
          /*celestial=*/&celestial,
          /*target_distance=*/distance * Metre),
      FlightPlanOptimizer::ForΔv()};
  std::vector<double> weights = {1, 1e3};
  if (inclination_in_degrees != nullptr) {
    factories.push_back(FlightPlanOptimizer::ForInclination(
        &celestial,
        [plugin, navigation_frame_parameters]() {
          return NewNavigationFrame(*plugin, navigation_frame_parameters);
        },
        *inclination_in_degrees * Degree));
    weights.push_back(1e6);
  }

  vessel.MakeFlightPlanOptimizationDriver(
      FlightPlanOptimizer::LinearCombination(factories, weights));

  return m.Return();
}

void __cdecl principia__FlightPlanOptimizationDriverStart(
    Plugin const* const plugin,
    char const* const vessel_guid,
    int const manœuvre_index) {
  journal::Method<journal::FlightPlanOptimizationDriverStart> m(
      {plugin,
       vessel_guid,
       manœuvre_index});
  CHECK(plugin != nullptr);
  auto& vessel = *plugin->GetVessel(vessel_guid);

  vessel.StartFlightPlanOptimizationDriver(
      {.index = manœuvre_index,
       .Δv_tolerance = 1 * Micro(Metre) / Second});

  return m.Return();
}

Status* __cdecl principia__FlightPlanRebase(Plugin const* const plugin,
                                         char const* const vessel_guid,
                                         double const mass_in_tonnes) {
  journal::Method<journal::FlightPlanRebase> m(
      {plugin, vessel_guid, mass_in_tonnes});
  CHECK(plugin != nullptr);
  auto const status =
      plugin->GetVessel(vessel_guid)->RebaseFlightPlan(mass_in_tonnes * Tonne);
  plugin->ExtendPredictionForFlightPlan(vessel_guid);
  return m.Return(ToNewStatus(status));
}

Status* __cdecl principia__FlightPlanRemove(Plugin const* const plugin,
                                            char const* const vessel_guid,
                                            int const index) {
  journal::Method<journal::FlightPlanRemove> m({plugin, vessel_guid, index});
  CHECK(plugin != nullptr);
  auto const status = GetFlightPlan(*plugin, vessel_guid).Remove(index);
  plugin->ExtendPredictionForFlightPlan(vessel_guid);
  return m.Return(ToNewStatus(status));
}

void __cdecl principia__FlightPlanRenderedApsides(
    Plugin const* const plugin,
    char const* const vessel_guid,
    double const* const t_max,
    std::uint64_t const celestial_city,
    XYZ const sun_world_position,
    int const max_points,
    Iterator** const apoapsides,
    Iterator** const periapsides) {
  journal::Method<journal::FlightPlanRenderedApsides> m(
      {plugin,
       vessel_guid,
       t_max,
       celestial_city,
       sun_world_position,
       max_points},
      {apoapsides, periapsides});
  CHECK(plugin != nullptr);
  auto const plotting_frame = plugin->renderer().GetPlottingFrame();
  auto const& vessel = *plugin->GetVessel(vessel_guid);
  auto const payload = vessel.GetPayload(plotting_frame);
  auto const& flight_plan =
      GetFlightPlan(*plugin, vessel_guid).GetAllSegments();

  DistinguishedPoints<World> rendered_apoapsides;
  DistinguishedPoints<World> rendered_periapsides;
  for (auto const& segment : flight_plan.segments()) {
    DiscreteTrajectoryView segment_view(&flight_plan, segment);
    segment_view.Restrict(payload.plottable_time_interval);
    if (t_max != nullptr) {
      segment_view.Restrict(InfinitePast, FromGameTime(*plugin, *t_max));
    }

    DistinguishedPoints<World> segment_rendered_apoapsides;
    DistinguishedPoints<World> segment_rendered_periapsides;
    plugin->ComputeAndRenderApsides(
        celestial_city,
        segment_view,
        FromXYZ<Position<World>>(sun_world_position),
        max_points,
        segment_rendered_apoapsides,
        segment_rendered_periapsides);
    rendered_apoapsides.merge(std::move(segment_rendered_apoapsides));
    rendered_periapsides.merge(std::move(segment_rendered_periapsides));
  }
  *apoapsides = new TypedIterator<DistinguishedPoints<World>>(
      std::move(rendered_apoapsides),
      plugin);
  *periapsides = new TypedIterator<DistinguishedPoints<World>>(
      std::move(rendered_periapsides),
      plugin);
  return m.Return();
}

void __cdecl principia__FlightPlanRenderedClosestApproaches(
    Plugin const* const plugin,
    char const* const vessel_guid,
    XYZ const sun_world_position,
    int const max_points,
    Iterator** const closest_approaches) {
  journal::Method<journal::FlightPlanRenderedClosestApproaches> m(
      {plugin, vessel_guid, sun_world_position, max_points},
      {closest_approaches});
  CHECK(plugin != nullptr);
  auto const plotting_frame = plugin->renderer().GetPlottingFrame();
  auto const& vessel = *plugin->GetVessel(vessel_guid);
  auto const payload = vessel.GetPayload(plotting_frame);
  auto const& flight_plan =
      GetFlightPlan(*plugin, vessel_guid).GetAllSegments();

  DistinguishedPoints<World> rendered_closest_approaches;
  for (auto const& segment : flight_plan.segments()) {
    DiscreteTrajectoryView segment_view(&flight_plan, segment);
    segment_view.Restrict(payload.plottable_time_interval);

    DistinguishedPoints<World> segment_rendered_closest_approaches;
    plugin->ComputeAndRenderClosestApproaches(
        segment_view,
        FromXYZ<Position<World>>(sun_world_position),
        max_points,
        segment_rendered_closest_approaches);
    rendered_closest_approaches.merge(
        std::move(segment_rendered_closest_approaches));
  }
  *closest_approaches = new TypedIterator<DistinguishedPoints<World>>(
      std::move(rendered_closest_approaches),
      plugin);
  return m.Return();
}

// Returns the degrees of freedom at the start of the manœuvre, rendered in
// `World`.  The return iterator contains at most one point.  It is empty when
// the beginning of the burn cannot be rendered.
Iterator* __cdecl principia__FlightPlanRenderedManoeuvreInitialDegreesOfFreedom(
    Plugin const* const plugin,
    char const* const vessel_guid,
    XYZ const sun_world_position,
    int const index) {
  journal::Method<journal::FlightPlanRenderedManoeuvreInitialDegreesOfFreedom>
      m({plugin,
         vessel_guid,
         sun_world_position,
         index});
  CHECK(plugin != nullptr);
  CHECK_EQ(1, index % 2) << index;

  auto const plotting_frame = plugin->renderer().GetPlottingFrame();
  auto const& vessel = *plugin->GetVessel(vessel_guid);
  auto const payload = vessel.GetPayload(plotting_frame);

  // This might force a (partial) recomputation of the flight plan to avoid a
  // deadline, and a change of the anomalous status that will be noticed by the
  // flight planner.
  auto const segment =
      GetFlightPlan(*plugin, vessel_guid).GetSegmentAvoidingDeadlines(index);

  DistinguishedPoints<World> rendered_manœuvre;
  if (!segment->empty()) {
    Instant const initial_time = segment->front().time;

    // The initial time may be outside the time range of the plotting frame if
    // there is a target vessel with a sufficiently short prediction.  Don't
    // render a Frenet trihedron in this case.
    if (plotting_frame->t_min() <= initial_time &&
        payload.plottable_time_interval.min <= initial_time &&
        initial_time <= plotting_frame->t_max() &&
        initial_time <= payload.plottable_time_interval.max) {
      DistinguishedPoints<Barycentric> manœuvre;
      manœuvre.emplace(initial_time,
                       segment->front().degrees_of_freedom);
      rendered_manœuvre = plugin->renderer().RenderDistinguishedPointsInWorld(
          plugin->CurrentTime(),
          manœuvre,
          FromXYZ<Position<World>>(sun_world_position),
          plugin->PlanetariumRotation());
    }
  }
  // The iterator has 0 or 1 point.
  // TODO(phl): Should we have an Optional class for this?
  return m.Return(new TypedIterator<DistinguishedPoints<World>>(
      std::move(rendered_manœuvre), plugin));
}

void __cdecl principia__FlightPlanRenderedNodes(Plugin const* const plugin,
                                                char const* const vessel_guid,
                                                double const* const t_max,
                                                XYZ const sun_world_position,
                                                int const max_points,
                                                Iterator** const ascending,
                                                Iterator** const descending) {
  journal::Method<journal::FlightPlanRenderedNodes> m(
      {plugin, vessel_guid, t_max, sun_world_position, max_points},
      {ascending, descending});
  CHECK(plugin != nullptr);
  auto const plotting_frame = plugin->renderer().GetPlottingFrame();
  auto const& vessel = *plugin->GetVessel(vessel_guid);
  auto const payload = vessel.GetPayload(plotting_frame);
  auto const& flight_plan =
      GetFlightPlan(*plugin, vessel_guid).GetAllSegments();

  std::vector<Renderer::Node> rendered_ascending;
  std::vector<Renderer::Node> rendered_descending;
  for (auto const& segment : flight_plan.segments()) {
    std::vector<Renderer::Node> segment_rendered_ascending;
    std::vector<Renderer::Node> segment_rendered_descending;
    DiscreteTrajectoryView segment_view(&flight_plan, segment);
    segment_view.Restrict(payload.plottable_time_interval);
    if (t_max != nullptr) {
      segment_view.Restrict(InfinitePast, FromGameTime(*plugin, *t_max));
    }
    plugin->ComputeAndRenderNodes(segment_view,
                                  FromXYZ<Position<World>>(sun_world_position),
                                  max_points,
                                  segment_rendered_ascending,
                                  segment_rendered_descending);
    std::move(segment_rendered_ascending.begin(),
              segment_rendered_ascending.end(),
              std::back_inserter(rendered_ascending));
    std::move(segment_rendered_descending.begin(),
              segment_rendered_descending.end(),
              std::back_inserter(rendered_descending));
  }
  *ascending = new TypedIterator<std::vector<Renderer::Node>>(
      std::move(rendered_ascending),
      plugin);
  *descending = new TypedIterator<std::vector<Renderer::Node>>(
      std::move(rendered_descending),
      plugin);
  return m.Return();
}

Status* __cdecl principia__FlightPlanReplace(Plugin const* const plugin,
                                             char const* const vessel_guid,
                                             Burn const& burn,
                                             int const index) {
  journal::Method<journal::FlightPlanReplace> m({plugin,
                                                 vessel_guid,
                                                 burn,
                                                 index});
  CHECK(plugin != nullptr);
  auto const status = GetFlightPlan(*plugin, vessel_guid)
                          .Replace(FromInterfaceBurn(*plugin, burn), index);
  plugin->ExtendPredictionForFlightPlan(vessel_guid);
  return m.Return(ToNewStatus(status));
}

void __cdecl principia__FlightPlanSelect(Plugin const* const plugin,
                                         char const* const vessel_guid,
                                         int const index) {
  journal::Method<journal::FlightPlanSelect> m({plugin, vessel_guid, index});
  CHECK(plugin != nullptr);
  plugin->GetVessel(vessel_guid)->SelectFlightPlan(index);
  return m.Return();
}

int __cdecl principia__FlightPlanSelected(Plugin const* const plugin,
                                          char const* const vessel_guid) {
  journal::Method<journal::FlightPlanSelected> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(plugin->GetVessel(vessel_guid)->selected_flight_plan_index());
}

Status* __cdecl principia__FlightPlanSetAdaptiveStepParameters(
    Plugin const* const plugin,
    char const* const vessel_guid,
    FlightPlanAdaptiveStepParameters const
        flight_plan_adaptive_step_parameters) {
  journal::Method<journal::FlightPlanSetAdaptiveStepParameters> m(
      {plugin, vessel_guid, flight_plan_adaptive_step_parameters});
  CHECK(plugin != nullptr);
  auto const parameters = FromFlightPlanAdaptiveStepParameters(
      flight_plan_adaptive_step_parameters);
  auto const status =
      GetFlightPlan(*plugin, vessel_guid)
          .SetAdaptiveStepParameters(parameters.first, parameters.second);
  plugin->ExtendPredictionForFlightPlan(vessel_guid);
  return m.Return(ToNewStatus(status));
}

Status* __cdecl principia__FlightPlanSetDesiredFinalTime(
    Plugin const* const plugin,
    char const* const vessel_guid,
    double const final_time) {
  journal::Method<journal::FlightPlanSetDesiredFinalTime> m({plugin,
                                                             vessel_guid,
                                                             final_time});
  CHECK(plugin != nullptr);
  auto const status =
      GetFlightPlan(*plugin, vessel_guid)
          .SetDesiredFinalTime(FromGameTime(*plugin, final_time));
  plugin->ExtendPredictionForFlightPlan(vessel_guid);
  return m.Return(ToNewStatus(status));
}

bool __cdecl principia__FlightPlanUpdateFromOptimization(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FlightPlanUpdateFromOptimization> m(
      {plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(
      plugin->GetVessel(vessel_guid)->UpdateFlightPlanFromOptimization());
}

}  // namespace interface
}  // namespace principia
