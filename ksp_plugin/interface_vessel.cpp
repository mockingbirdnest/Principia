module principia.ksp_plugin.interface_vessel;

import std;

import "absl/log/check.h";
import "absl/log/log.h";

import principia.journal.method;
import principia.journal.profiles;  // 🧙 For generated profiles.
import principia.ksp_plugin.interface;
import principia.quantities.si;

namespace principia {
namespace interface {

using namespace principia::journal::_method;
using namespace principia::quantities::_si;

XYZ __cdecl principia__VesselBinormal(Plugin const* const plugin,
                                      char const* const vessel_guid) {
  journal::Method<journal::VesselBinormal> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(ToXYZ(plugin->VesselBinormal(vessel_guid)));
}

void __cdecl principia__VesselClearPlottingFramePayload(
    Plugin* const plugin,
    char const* const vessel_guid,
    PlottingFrameParameters const& parameters) {
  journal::Method<journal::VesselClearPlottingFramePayload> m(
      {plugin, vessel_guid, parameters});
  CHECK(plugin != nullptr);
  Vessel& vessel = *plugin->GetVessel(vessel_guid);
  auto const navigation_frame = NewPlottingFrame(*plugin, parameters);
  vessel.ClearPayload(navigation_frame.get());
  return m.Return();
}

// Calls `plugin->VesselFromParent` with the arguments given.
// `plugin` must not be null.  No transfer of ownership.
QP __cdecl principia__VesselFromParent(Plugin const* const plugin,
                                       std::uint64_t const parent_city,
                                       char const* const vessel_guid) {
  journal::Method<journal::VesselFromParent> m(
      {plugin, parent_city, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(ToQP(plugin->VesselFromParent(parent_city, vessel_guid)));
}

OrbitAnalysis* __cdecl principia__VesselGetAnalysis(
    Plugin* const plugin,
    char const* const vessel_guid,
    int const* const revolutions_per_cycle,
    int const* const days_per_cycle,
    int const ground_track_revolution,
    OrbitAnalysisPlotOptions const* const plot_options) {
  journal::Method<journal::VesselGetAnalysis> m({plugin,
                                                 vessel_guid,
                                                 revolutions_per_cycle,
                                                 days_per_cycle,
                                                 ground_track_revolution});
  CHECK(plugin != nullptr);
  Vessel& vessel = *plugin->GetVessel(vessel_guid);
  vessel.RefreshOrbitAnalysis();
  not_null<OrbitAnalysis*> const analysis =
      NewOrbitAnalysis(vessel.orbit_analysis(),
                       *plugin,
                       revolutions_per_cycle,
                       days_per_cycle,
                       ground_track_revolution,
                       plot_options);
  analysis->progress_of_next_analysis = vessel.progress_of_orbit_analysis();
  return m.Return(analysis);
}

PlottingFramePayload __cdecl principia__VesselGetPlottingFramePayload(
    Plugin* const plugin,
    char const* const vessel_guid,
    PlottingFrameParameters const& parameters) {
  journal::Method<journal::VesselGetPlottingFramePayload> m(
      {plugin, vessel_guid, parameters});
  CHECK(plugin != nullptr);
  Vessel& vessel = *plugin->GetVessel(vessel_guid);
  auto const navigation_frame = NewPlottingFrame(*plugin, parameters);
  auto const payload = vessel.GetPayload(navigation_frame.get());
  return m.Return(ToPlottingFramePayload(*plugin, payload));
}

AdaptiveStepParameters __cdecl
principia__VesselGetPredictionAdaptiveStepParameters(
    Plugin const* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::VesselGetPredictionAdaptiveStepParameters> m(
      {plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(ToAdaptiveStepParameters(
      plugin->GetVessel(vessel_guid)->prediction_adaptive_step_parameters()));
}

XYZ __cdecl principia__VesselNormal(Plugin const* const plugin,
                                    char const* const vessel_guid) {
  journal::Method<journal::VesselNormal> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(ToXYZ(plugin->VesselNormal(vessel_guid)));
}

void __cdecl principia__VesselRequestAnalysis(Plugin* const plugin,
                                              char const* const vessel_guid,
                                              double const mission_duration) {
  journal::Method<journal::VesselRequestAnalysis> m(
      {plugin, vessel_guid, mission_duration});
  CHECK(plugin != nullptr);
  Vessel& vessel = *plugin->GetVessel(vessel_guid);
  plugin->ClearOrbitAnalysersOfVesselsOtherThan(vessel);
  vessel.RequestOrbitAnalysis(mission_duration * Second);
  return m.Return();
}

void __cdecl principia__VesselSetPlottingFramePayload(
    Plugin* const plugin,
    char const* const vessel_guid,
    PlottingFrameParameters const& parameters,
    PlottingFramePayload const payload) {
  journal::Method<journal::VesselSetPlottingFramePayload> m(
      {plugin, vessel_guid, parameters, payload});
  CHECK(plugin != nullptr);
  Vessel& vessel = *plugin->GetVessel(vessel_guid);
  auto navigation_frame = NewPlottingFrame(*plugin, parameters);
  vessel.SetPayload(std::move(navigation_frame),
                    FromPlottingFramePayload(*plugin, payload));
  return m.Return();
}

void __cdecl principia__VesselSetPredictionAdaptiveStepParameters(
    Plugin const* const plugin,
    char const* const vessel_guid,
    AdaptiveStepParameters const adaptive_step_parameters) {
  journal::Method<journal::VesselSetPredictionAdaptiveStepParameters> m(
      {plugin, vessel_guid, adaptive_step_parameters});
  CHECK(plugin != nullptr);
  plugin->SetPredictionAdaptiveStepParameters(
      vessel_guid, FromAdaptiveStepParameters(adaptive_step_parameters));
  return m.Return();
}

XYZ __cdecl principia__VesselTangent(Plugin const* const plugin,
                                     char const* const vessel_guid) {
  journal::Method<journal::VesselTangent> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(ToXYZ(plugin->VesselTangent(vessel_guid)));
}

XYZ __cdecl principia__VesselVelocity(Plugin const* const plugin,
                                      char const* const vessel_guid) {
  journal::Method<journal::VesselVelocity> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  return m.Return(ToXYZ(plugin->VesselVelocity(vessel_guid)));
}

}  // namespace interface
}  // namespace principia
