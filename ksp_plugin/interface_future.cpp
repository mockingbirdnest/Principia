import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "ksp_plugin/interface.hpp";

import principia.journal.method;
import principia.journal.profiles;  // 🧙 For generated profiles.
import principia.ksp_plugin.identification;
import principia.ksp_plugin.iterators;
import principia.ksp_plugin.vessel;

namespace principia {
namespace interface {

using namespace principia::journal::_method;
using namespace principia::ksp_plugin::_identification;
using namespace principia::ksp_plugin::_iterators;
using namespace principia::ksp_plugin::_vessel_containers;

PileUpFuture* __cdecl principia__FutureCatchUpVessel(
    Plugin* const plugin,
    char const* const vessel_guid) {
  journal::Method<journal::FutureCatchUpVessel> m({plugin, vessel_guid});
  CHECK(plugin != nullptr);
  CHECK(vessel_guid != nullptr);
  auto future = plugin->CatchUpVessel(vessel_guid);
  return m.Return(future.release());
}

void __cdecl principia__FutureWaitForVesselToCatchUp(
    Plugin* const plugin,
    PileUpFuture** const future,
    Iterator** const collided_vessels) {
  journal::Method<journal::FutureWaitForVesselToCatchUp> m(
      {plugin, future}, {future, collided_vessels});
  CHECK(plugin != nullptr);
  CHECK(future != nullptr);
  auto const owned_future = TakeOwnership(future);
  VesselSet collided_vessel_set;
  plugin->WaitForVesselToCatchUp(*owned_future, collided_vessel_set);
  *collided_vessels =
      new TypedIterator<VesselSet>(std::move(collided_vessel_set), plugin);
  return m.Return();
}

}  // namespace interface
}  // namespace principia
