export module principia.ksp_plugin_test.mock_plugin;

import std;

import "gmock/gmock.h";

import principia.ksp_plugin.plugin;  // 🧙 For Plugin.

namespace principia {
namespace ksp_plugin {
namespace _plugin {
namespace internal {
export {

class MockPlugin : public Plugin {
 public:
  MockPlugin() : Plugin("JD2451545", "JD2451545", Angle()) {}
  MockPlugin(MockPlugin const&) = delete;
  MockPlugin(MockPlugin&&) = delete;

  MOCK_METHOD(
      void,
      InsertCelestialAbsoluteCartesian,
      (CityHash celestial_city,
       std::optional<CityHash> const& parent_city,
       serialization::GravityModel::Body const& gravity_model,
       serialization::InitialState::Cartesian::Body const& initial_state),
      (override));

  MOCK_METHOD(void, EndInitialization, (), (override));

  MOCK_METHOD(bool,
              HasEncounteredApocalypse,
              (std::string * details),
              (const, override));

  MOCK_METHOD(void,
              UpdateCelestialHierarchy,
              (CityHash celestial_city, CityHash parent_city),
              (const, override));

  MOCK_METHOD(CityHash,
              CelestialCityHashOfBody,
              (MassiveBody const& body),
              (const, override));

  MOCK_METHOD(void,
              InsertOrKeepVessel,
              (GUID const& vessel_guid,
               std::string const& vessel_name,
               CityHash parent_city,
               bool loaded,
               bool& inserted),
              (override));

  MOCK_METHOD(void,
              InsertUnloadedPart,
              (PartId part_id,
               std::string const& name,
               GUID const& vessel_guid,
               RelativeDegreesOfFreedom<AliceSun> const& from_parent),
              (override));

  MOCK_METHOD(void,
              AdvanceTime,
              (Instant const& t, Angle const& planetarium_rotation),
              (override));

  MOCK_METHOD(RelativeDegreesOfFreedom<AliceSun>,
              VesselFromParent,
              (CityHash parent_city, GUID const& vessel_guid),
              (const, override));

  MOCK_METHOD(RelativeDegreesOfFreedom<AliceSun>,
              CelestialFromParent,
              (CityHash celestial_city),
              (const, override));

  MOCK_METHOD(void,
              CreateFlightPlan,
              (GUID const& vessel_guid,
               Instant const& final_time,
               Mass const& initial_mass),
              (const, override));

  MOCK_METHOD(void,
              ExtendPredictionForFlightPlan,
              (GUID const& vessel_guid),
              (const, override));

  MOCK_METHOD(void,
              SetPredictionAdaptiveStepParameters,
              (GUID const& vessel_guid,
               Ephemeris<Barycentric>::AdaptiveStepParameters const&
                   prediction_adaptive_step_parameters),
              (const, override));

  MOCK_METHOD(bool, HasVessel, (GUID const& vessel_guid), (const, override));
  MOCK_METHOD(not_null<Vessel*>,
              GetVessel,
              (GUID const& vessel_guid),
              (const, override));

  MOCK_METHOD(not_null<std::unique_ptr<Planetarium>>,
              NewPlanetarium,
              (Planetarium::Parameters const& parameters,
               (Perspective<Navigation, Camera> const& perspective),
               Planetarium::PlottingToScaledSpaceConversion
                   plotting_to_scaled_space),
              (const, override));
  MOCK_METHOD(not_null<std::unique_ptr<NavigationFrame>>,
              NewBodyCentredNonRotatingNavigationFrame,
              (CityHash reference_body_city),
              (const, override));
  MOCK_METHOD(not_null<std::unique_ptr<NavigationFrame>>,
              NewBarycentricRotatingNavigationFrame,
              (CityHash primary_city, CityHash secondary_city),
              (const, override));

  MOCK_METHOD((std::unique_ptr<FrameField<World, Navball>>),
              NavballFrameField,
              (Position<World> const& sun_world_position),
              (const, override));

  MOCK_METHOD((Vector<double, World>),
              VesselTangent,
              (GUID const& vessel_guid),
              (const, override));

  MOCK_METHOD((Vector<double, World>),
              VesselNormal,
              (GUID const& vessel_guid),
              (const, override));

  MOCK_METHOD((Vector<double, World>),
              VesselBinormal,
              (GUID const& vessel_guid),
              (const, override));

  MOCK_METHOD(Velocity<World>,
              VesselVelocity,
              (GUID const& vessel_guid),
              (const, override));

  MOCK_METHOD(Instant, CurrentTime, (), (const, override));

  MOCK_METHOD((Rotation<Barycentric, AliceSun> const&),
              PlanetariumRotation,
              (),
              (const, override));

  MOCK_METHOD(Renderer&, renderer, (), (override));
  MOCK_METHOD(Renderer const&, renderer, (), (const, override));

  MOCK_METHOD(void,
              WriteToMessage,
              (not_null<serialization::Plugin*> message),
              (const, override));
};

}  // export
}  // namespace internal

export using internal::MockPlugin;

}  // namespace _plugin

namespace _mock_plugin = _plugin;

}  // namespace ksp_plugin

namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
