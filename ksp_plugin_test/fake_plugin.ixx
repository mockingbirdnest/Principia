export module principia.ksp_plugin_test.fake_plugin;

import std;

import principia.astronomy.frames;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.identification;
import principia.ksp_plugin.plugin;
import principia.ksp_plugin.vessel;
import principia.physics.kepler_orbit;
import principia.physics.solar_system;

namespace principia {
namespace ksp_plugin_test {
namespace _fake_plugin {
namespace internal {

using namespace principia::astronomy::_frames;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_identification;
using namespace principia::ksp_plugin::_plugin;
using namespace principia::ksp_plugin::_vessel;
using namespace principia::physics::_kepler_orbit;
using namespace principia::physics::_solar_system;

export {

class FakePlugin : public Plugin {
 public:
  // Creates a test plugin with the bodies of the given `solar_system`.  The
  // system must be the Sol system.
  explicit FakePlugin(SolarSystem<ICRS> const& solar_system);

  // Adds an unloaded vessel with a single part with the given osculating
  // elements around the Earth at `CurrentTime()`.
  Vessel& AddVesselInEarthOrbit(GUID const& vessel_id,
                                std::string const& vessel_name,
                                PartId part_id,
                                std::string const& part_name,
                                KeplerianElements<Barycentric> const& elements);
};

}  // export
}  // namespace internal

export using internal::FakePlugin;

}  // namespace _fake_plugin
}  // namespace ksp_plugin_test
}  // namespace principia
