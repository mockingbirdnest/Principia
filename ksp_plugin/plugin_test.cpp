// Test for link:../ksp_plugin/plugin.ixx

import std;

import "absl/hash/internal/city.h";
import "absl/log/check.h";
import "absl/log/log.h";
import "gmock/gmock.h";
import "google/protobuf/text_format.h";
import "gtest/gtest.h";
import "testing_utilities/matchers.hpp";

import principia.astronomy.frames;
import principia.astronomy.time_scales;
import principia.base.not_null;
import principia.base.serialization;
import principia.geometry.grassmann;
import principia.geometry.identity;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.permutation;
import principia.geometry.rotation;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.integrators.symmetric_linear_multistep_integrator;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.identification;
import principia.ksp_plugin.integrators;
import principia.ksp_plugin.plugin;
import principia.ksp_plugin.vessel;
import principia.numerics.elementary_functions;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.kepler_orbit;
import principia.physics.massive_body;
import principia.physics.mock_ephemeris;
import principia.physics.rigid_motion;
import principia.physics.rigid_reference_frame;
import principia.physics.solar_system;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.almost_equals;
import principia.testing_utilities.componentwise;
import principia.testing_utilities.numerics_matchers;
import principia.testing_utilities.serialization;
import principia.testing_utilities.solar_system_factory;
import principia.testing_utilities.vanishes_before;

namespace principia {
namespace ksp_plugin {

using ::testing::AnyNumber;
using ::testing::Eq;
using ::testing::Return;
using ::testing::_;
using namespace principia::astronomy::_frames;
using namespace principia::astronomy::_time_scales;
using namespace principia::base::_not_null;
using namespace principia::base::_serialization;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_identity;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_permutation;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space;
using namespace principia::geometry::_space_transformations;
using namespace principia::integrators::_symmetric_linear_multistep_integrator;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_identification;
using namespace principia::ksp_plugin::_integrators;
using namespace principia::ksp_plugin::_plugin;
using namespace principia::ksp_plugin::_vessel_containers;
using namespace principia::numerics::_elementary_functions;
using namespace principia::physics::_continuous_trajectory;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_kepler_orbit;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_mock_ephemeris;
using namespace principia::physics::_rigid_motion;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::physics::_solar_system;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_almost_equals;
using namespace principia::testing_utilities::_componentwise;
using namespace principia::testing_utilities::_matchers;
using namespace principia::testing_utilities::_numerics_matchers;
using namespace principia::testing_utilities::_serialization;
using namespace principia::testing_utilities::_solar_system_factory;
using namespace principia::testing_utilities::_vanishes_before;

namespace {

int const not_a_body = 1729;

MATCHER_P(HasNonvanishingIntrinsicAccelerationAt, t, "") {
  if (arg->has_intrinsic_acceleration()) {
    if (arg->evaluate_intrinsic_acceleration(t) ==
            Vector<Acceleration, Barycentric>()) {
      *result_listener << "has vanishing intrinsic acceleration at";
      return false;
    } else {
      *result_listener << "has nonvanishing intrinsic acceleration at";
      return true;
    }
  }
  *result_listener << "has no intrinsic acceleration";
  return false;
}

}  // namespace

class TestablePlugin : public Plugin {
 public:
  TestablePlugin(std::string const& game_epoch,
                 std::string const& solar_system_epoch,
                 Angle const& planetarium_rotation)
      : Plugin(game_epoch, solar_system_epoch, planetarium_rotation),
        // The `mock_ephemeris_` has to be created early so that we can write
        // expectations before `EndInitialization` has been called.
        owned_mock_ephemeris_(
            std::make_unique<MockEphemeris<Barycentric>>()),
        mock_ephemeris_(owned_mock_ephemeris_.get()) {}

  Time const& Δt() const {
    return history_fixed_step_parameters_.step();
  }

  MockEphemeris<Barycentric>& mock_ephemeris() const {
    return *mock_ephemeris_;
  }

  Rotation<AliceSun, Barycentric> InversePlanetariumRotation() {
    return PlanetariumRotation().Inverse();
  }

  not_null<ContinuousTrajectory<Barycentric> const*> trajectory(
      CityHash const city) const {
    return trajectories_.at(city);
  }

  // We override this part of initialization in order to create a
  // `MockEphemeris` rather than an `Ephemeris`.
  void EndInitialization() override {
    Plugin::EndInitialization();
    // Extend the continuous trajectories of the ephemeris.
    EXPECT_OK(ephemeris_->Prolong(current_time_ + 10 * Hour));
    for (auto const& body : ephemeris_->bodies()) {
      ContinuousTrajectory<Barycentric>* const trajectory =
          const_cast<ContinuousTrajectory<Barycentric>*>(
              &*ephemeris_->trajectory(body));
      trajectories_.emplace(name_to_city_[body->name()], trajectory);

      // Make sure that the `trajectory` member does the right thing.  Note that
      // the implicit conversion doesn't work too well in the matcher.
      ON_CALL(*mock_ephemeris_, trajectory(body))
          .WillByDefault(Return(trajectory));
    }

    // Replace the ephemeris with our mock, but keep the real thing as it owns
    // the bodies.  We squirelled away a pointer in `mock_ephemeris_`.
    owned_real_ephemeris_ = std::move(ephemeris_);
    ephemeris_ = std::move(owned_mock_ephemeris_);
  }

 private:
  std::map<CityHash, not_null<ContinuousTrajectory<Barycentric> const*>>
      trajectories_;
  std::unique_ptr<MockEphemeris<Barycentric>> owned_mock_ephemeris_;
  std::unique_ptr<Ephemeris<Barycentric>> owned_real_ephemeris_;
  MockEphemeris<Barycentric>* mock_ephemeris_;
};

class PluginTestWithoutPlugin : public testing::Test {
 protected:
  PluginTestWithoutPlugin()
      : solar_system_(SolarSystemFactory::AtСпутник1Launch(
            SolarSystemFactory::Accuracy::MajorBodiesOnly)),
        initial_time_("JD2451545.0625"),
        planetarium_rotation_(1 * Radian) {
    satellite_initial_displacement_ =
        Displacement<AliceSun>({3111.0 * Kilo(Metre),
                                4400.0 * Kilo(Metre),
                                3810.0 * Kilo(Metre)});
    auto const tangent =
        satellite_initial_displacement_ * Bivector<double, AliceSun>({1, 2, 3});
    Vector<double, AliceSun> const unit_tangent = Normalize(tangent);
    EXPECT_THAT(
        InnerProduct(unit_tangent,
                     satellite_initial_displacement_ /
                         satellite_initial_displacement_.Norm()),
        Eq(0));
    // This yields a circular orbit.
    satellite_initial_velocity_ =
        Sqrt(solar_system_->gravitational_parameter(
                 SolarSystemFactory::name(SolarSystemFactory::Earth)) /
                 satellite_initial_displacement_.Norm()) * unit_tangent;
  }

  static CityHash GetCityHash(int const index) {
      std::string const name = SolarSystemFactory::name(index);
    return absl::hash_internal::CityHash64(name.c_str(), name.size());
  }

  static std::optional<CityHash> GetCityHashOrNullopt(
      std::optional<int> const& index) {
    if (index.has_value()) {
      return GetCityHash(index.value());
    } else {
      return std::nullopt;
    }
  }

  static void PrintSerializedPlugin(const Plugin& plugin) {
    serialization::Plugin message;
    plugin.WriteToMessage(&message);
    auto const serialized = SerializeAsBytes(message);
    WriteToBinaryFile(
        SOLUTION_DIR / "ksp_plugin" / "simple_plugin.proto.bin",
        serialized.get());
    WriteToHexadecimalFile(
        SOLUTION_DIR / "ksp_plugin" / "simple_plugin.proto.hex",
        serialized.get());
  }

  static RigidMotion<ICRS, Barycentric> const id_icrs_barycentric_;
  not_null<std::unique_ptr<SolarSystem<ICRS>>> solar_system_;
  std::string const initial_time_;
  Angle planetarium_rotation_;

  // These initial conditions will yield a low circular orbit around Earth.
  Displacement<AliceSun> satellite_initial_displacement_;
  Velocity<AliceSun> satellite_initial_velocity_;
};

class PluginTest : public PluginTestWithoutPlugin {
 protected:
  PluginTest()
      : plugin_(make_not_null_unique<TestablePlugin>(initial_time_,
                                                     initial_time_,
                                                     planetarium_rotation_)) {}

  void InsertAllSolarSystemBodies() {
    for (int index = SolarSystemFactory::Sun;
         index <= SolarSystemFactory::LastMajorBody;
         ++index) {
      std::optional<int> parent_index;
      if (index != SolarSystemFactory::Sun) {
        parent_index = SolarSystemFactory::parent(index);
      }
      std::string const name = SolarSystemFactory::name(index);
      plugin_->InsertCelestialAbsoluteCartesian(
          GetCityHash(index),
          GetCityHashOrNullopt(parent_index),
          solar_system_->gravity_model_message(name),
          solar_system_->cartesian_initial_state_message(name));
    }
  }

  not_null<std::unique_ptr<TestablePlugin>> plugin_;
};

RigidMotion<ICRS, Barycentric> const
    PluginTestWithoutPlugin::id_icrs_barycentric_(
        RigidTransformation<ICRS, Barycentric>(
            ICRS::origin,
            Barycentric::origin,
            OrthogonalMap<ICRS, Barycentric>::Identity()),
        ICRS::nonrotating,
        ICRS::unmoving);

using PluginDeathTestWithoutPlugin = PluginTestWithoutPlugin;
using PluginDeathTest = PluginTest;

TEST_F(PluginDeathTestWithoutPlugin, SerializationError) {
  EXPECT_DEATH({
    auto plugin =
        make_not_null_unique<Plugin>(
            initial_time_,
            initial_time_,
            planetarium_rotation_);
    serialization::Plugin message;
    plugin->WriteToMessage(&message);
  }, "!initializing");
}

TEST_F(PluginTestWithoutPlugin, Serialization) {
  GUID const satellite = "satellite";
  PartId const part_id = 666;

  // We need an actual `Plugin` here rather than a `TestablePlugin`, since
  // that's what `ReadFromMessage` returns.
  auto plugin = std::make_unique<Plugin>(
                    initial_time_,
                    initial_time_,
                    planetarium_rotation_);
  serialization::InitialState::Keplerian::Body keplerian_sun;
  keplerian_sun.set_name(SolarSystemFactory::name(SolarSystemFactory::Sun));
  plugin->InsertCelestialJacobiKeplerian(
      GetCityHash(SolarSystemFactory::Sun),
      /*parent_index=*/std::nullopt,
      solar_system_->gravity_model_message(
          SolarSystemFactory::name(SolarSystemFactory::Sun)),
      keplerian_sun);
  for (int index = SolarSystemFactory::Sun + 1;
       index <= SolarSystemFactory::LastMajorBody;
       ++index) {
    std::string const name = SolarSystemFactory::name(index);
    int const parent_index = SolarSystemFactory::parent(index);
    std::string const parent_name = SolarSystemFactory::name(parent_index);
    RelativeDegreesOfFreedom<Barycentric> const state_vectors =
        Identity<ICRS, Barycentric>()(
            solar_system_->degrees_of_freedom(name) -
            solar_system_->degrees_of_freedom(parent_name));
    Instant const t;
    auto const body = make_not_null_unique<MassiveBody>(
        solar_system_->gravitational_parameter(name));
    KeplerianElements<Barycentric> keplerian_elements =
        KeplerOrbit<Barycentric>(
            /*primary=*/MassiveBody(
                solar_system_->gravitational_parameter(parent_name)),
            /*secondary=*/*body,
            state_vectors,
            /*epoch=*/t)
            .elements_at_epoch();
    serialization::InitialState::Keplerian::Body keplerian_body;
    keplerian_body.set_name(name);
    keplerian_body.set_parent(parent_name);
    serialization::InitialState::Keplerian::Body::Elements* elements =
        keplerian_body.mutable_elements();
    elements->set_eccentricity(*keplerian_elements.eccentricity);
    elements->set_mean_motion(DebugString(*keplerian_elements.mean_motion));
    elements->set_inclination(DebugString(keplerian_elements.inclination));
    elements->set_longitude_of_ascending_node(
        DebugString(keplerian_elements.longitude_of_ascending_node));
    elements->set_argument_of_periapsis(
        DebugString(*keplerian_elements.argument_of_periapsis));
    elements->set_mean_anomaly(DebugString(*keplerian_elements.mean_anomaly));
    plugin->InsertCelestialJacobiKeplerian(
        GetCityHash(index),
        GetCityHashOrNullopt(parent_index),
        solar_system_->gravity_model_message(name),
        keplerian_body);
  }
  plugin->EndInitialization();
  bool inserted;
  plugin->InsertOrKeepVessel(satellite,
                             "v" + satellite,
                             GetCityHash(SolarSystemFactory::Earth),
                             /*loaded=*/false,
                             inserted);
  plugin->InsertUnloadedPart(
      part_id,
      "part",
      satellite,
      RelativeDegreesOfFreedom<AliceSun>(satellite_initial_displacement_,
                                         satellite_initial_velocity_));
  plugin->PrepareToReportCollisions();
  plugin->FreeVesselsAndPartsAndCollectPileUps(20 * Milli(Second));

  Time const shift = 1 * Second;
  Instant const time = ParseTT(initial_time_) + shift;
  plugin->AdvanceTime(time, Angle());
  VesselSet collided_vessels;
  plugin->CatchUpLaggingVessels(collided_vessels);

#if 0
  // Uncomment this block to print out a serialized "simple" plugin for
  // interface_test.cpp.
  PrintSerializedPlugin(*plugin);
#endif

  // The time of the `step`th history step of the plugin.  `history_time(0)` is
  // `initial_time_`.
  auto const history_time = [](Instant const time, int const step) {
    return time + step * DefaultHistoryParameters().step();
  };

  // Add a handful of points to the history and then forget some of them.  This
  // is the most convenient way to check that forgetting works as expected.
  plugin->InsertOrKeepVessel(satellite,
                             "v" + satellite,
                             GetCityHash(SolarSystemFactory::Earth),
                             /*loaded=*/false,
                             inserted);
  plugin->AdvanceTime(history_time(time, 3), Angle());
  plugin->CatchUpLaggingVessels(collided_vessels);
  plugin->InsertOrKeepVessel(satellite,
                             "v" + satellite,
                             GetCityHash(SolarSystemFactory::Earth),
                             /*loaded=*/false,
                             inserted);
  plugin->AdvanceTime(history_time(time, 6), Angle());
  plugin->CatchUpLaggingVessels(collided_vessels);
  plugin->UpdatePrediction({satellite});

  plugin->CreateFlightPlan(satellite, history_time(time, 7), 4 * Kilogram);
  plugin->renderer().SetPlottingFrame(
      plugin->NewBodyCentredNonRotatingNavigationFrame(
          GetCityHash(SolarSystemFactory::Venus)));

  serialization::Plugin message;
  plugin->WriteToMessage(&message);

  EXPECT_EQ(SolarSystemFactory::LastMajorBody - SolarSystemFactory::Sun + 1,
            message.celestial_size());

  for (auto const& parenthood : message.celestial()) {
    if (parenthood.city() == GetCityHash(SolarSystemFactory::Sun)) {
      EXPECT_FALSE(parenthood.has_parent_city());
    } else {
      EXPECT_TRUE(parenthood.has_parent_city());
    }
    if (parenthood.city() == GetCityHash(SolarSystemFactory::Mercury)) {
      EXPECT_EQ(GetCityHash(SolarSystemFactory::Sun), parenthood.parent_city());
    }
    if (parenthood.city() == GetCityHash(SolarSystemFactory::Moon)) {
      EXPECT_EQ(GetCityHash(SolarSystemFactory::Earth),
                parenthood.parent_city());
    }
    if (parenthood.city() == GetCityHash(SolarSystemFactory::Venus)) {
      EXPECT_EQ(
          parenthood.ephemeris_index(),
          message.renderer()
              .plotting_frame()
              .GetExtension(serialization::
                                BodyCentredNonRotatingReferenceFrame::extension)
              .centre());
    }
  }

  EXPECT_EQ(
      ParseTT(initial_time_),
      Instant::ReadFromMessage(message.ephemeris().trajectory(0).first_time()));

  EXPECT_EQ(1, message.vessel_size());
  EXPECT_EQ(GetCityHash(SolarSystemFactory::Earth),
            message.vessel(0).parent_city());
  EXPECT_FALSE(message.vessel(0).vessel().flight_plans().empty());
  EXPECT_TRUE(message.vessel(0).vessel().has_history());
  auto const& vessel_0_history = message.vessel(0).vessel().history();
  EXPECT_EQ(3, vessel_0_history.segment_size());
  EXPECT_EQ(2, vessel_0_history.segment(0).zfp().timeline_size());
  EXPECT_EQ(2, vessel_0_history.segment(0).exact_size());
  EXPECT_EQ(
      5400,
      vessel_0_history.segment(0).exact(0).instant().scalar().magnitude());
  EXPECT_EQ(2, vessel_0_history.segment(1).zfp().timeline_size());
  EXPECT_EQ(2, vessel_0_history.segment(1).exact_size());
  EXPECT_EQ(
      5460,
      vessel_0_history.segment(1).exact(0).instant().scalar().magnitude());
  EXPECT_EQ(
      5461,
      vessel_0_history.segment(1).exact(1).instant().scalar().magnitude());
  EXPECT_EQ(1, vessel_0_history.segment(2).zfp().timeline_size());
  EXPECT_EQ(1, vessel_0_history.segment(2).exact_size());
  EXPECT_EQ(
      5461,
      vessel_0_history.segment(2).exact(0).instant().scalar().magnitude());
  EXPECT_EQ(0, message.vessel(0).vessel().checkpoint_size());
  EXPECT_TRUE(message.has_renderer());
  EXPECT_TRUE(message.renderer().has_plotting_frame());
  EXPECT_TRUE(message.renderer().plotting_frame().HasExtension(
      serialization::BodyCentredNonRotatingReferenceFrame::extension));

  plugin = nullptr;
  plugin = Plugin::ReadFromMessage(message);
  serialization::Plugin second_message;
  plugin->WriteToMessage(&second_message);

  // The zfp serialization is not idempotent because we exactly preserve the
  // bounds of each segment.  Ignore it for the purposes of comparing the
  // messages.
  message.mutable_vessel(0)->mutable_vessel()
      ->mutable_history()->mutable_segment(0)->clear_zfp();
  second_message.mutable_vessel(0)->mutable_vessel()
      ->mutable_history()->mutable_segment(0)->clear_zfp();
  EXPECT_THAT(message, EqualsProto(second_message));
}

TEST_F(PluginTest, Initialization) {
  InsertAllSolarSystemBodies();
  plugin_->EndInitialization();
  EXPECT_CALL(plugin_->mock_ephemeris(), Prolong(_, _)).Times(AnyNumber());
  for (int index = SolarSystemFactory::Sun + 1;
       index <= SolarSystemFactory::LastMajorBody;
       ++index) {
    CityHash const city = GetCityHash(index);
    auto const to_icrs =
        id_icrs_barycentric_.orthogonal_map().Inverse() *
        plugin_->InversePlanetariumRotation().Forget<OrthogonalMap>();
    int const parent_index = SolarSystemFactory::parent(index);
    RelativeDegreesOfFreedom<ICRS> const from_parent =
        solar_system_->degrees_of_freedom(SolarSystemFactory::name(index)) -
        solar_system_->degrees_of_freedom(
            SolarSystemFactory::name(parent_index));
    EXPECT_THAT(from_parent,
                Componentwise(
                    AlmostEquals(to_icrs(plugin_->CelestialFromParent(city)
                                             .displacement()),
                                 0, 458752),
                    AlmostEquals(
                        to_icrs(plugin_->CelestialFromParent(city).velocity()),
                        441, 9400740)))
        << SolarSystemFactory::name(index);
  }
}

TEST_F(PluginTest, HierarchicalInitialization) {
  // We construct a system as follows, inserting the bodies in the order
  // S0, P1, P2, M3.
  // |<1 m>|     |<1 m>|
  // 2     1     1     2
  //   |<   7/3 m   >|
  // S0    P2    M3    P1
  // The geometry of the system must be such that the orbital periods are large
  // compared to our integration step.  We used to have metres where we now have
  // kilometres and the Newhall approximation was horribly ill-conditioned.
  serialization::GravityModel::Body gravity_model;
  serialization::InitialState::Keplerian::Body initial_state;

  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name                    : "S0"
         gravitational_parameter : "2 m^3/s^2"
         reference_instant       : "JD2451545.0"
         mean_radius             : "1 m"
         axis_right_ascension    : "0 deg"
         axis_declination        : "90 deg"
         reference_angle         : "0 deg"
         angular_frequency       : "1 rad/s")",
      &gravity_model));
  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name : "S0")",
      &initial_state));
  plugin_->InsertCelestialJacobiKeplerian(
      0,
      /*parent_city=*/std::nullopt,
      gravity_model,
      initial_state);

  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name                    : "P1"
         gravitational_parameter : "2 m^3/s^2"
         reference_instant       : "JD2451545.0"
         mean_radius             : "1 m"
         axis_right_ascension    : "0 deg"
         axis_declination        : "90 deg"
         reference_angle         : "0 deg"
         angular_frequency       : "1 rad/s")",
      &gravity_model));
  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name : "P1"
         elements {
           eccentricity                : 0
           semimajor_axis              : "2.33333333333333333333333333333333 km"
           inclination                 : "0 rad"
           longitude_of_ascending_node : "0 rad"
           argument_of_periapsis       : "0 rad"
           mean_anomaly                : "0 rad"
         })",
      &initial_state));
  plugin_->InsertCelestialJacobiKeplerian(
      /*celestial_city=*/1,
      /*parent_city=*/0,
      gravity_model,
      initial_state);

  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name                    : "P2"
         gravitational_parameter : "1 m^3/s^2"
         reference_instant       : "JD2451545.0"
         mean_radius             : "1 m"
         axis_right_ascension    : "0 deg"
         axis_declination        : "90 deg"
         reference_angle         : "0 deg"
         angular_frequency       : "1 rad/s")",
      &gravity_model));
  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name : "P2"
         elements {
           eccentricity                : 0
           semimajor_axis              : "1 km"
           inclination                 : "0 rad"
           longitude_of_ascending_node : "0 rad"
           argument_of_periapsis       : "0 rad"
           mean_anomaly                : "0 rad"
         })",
      &initial_state));
  plugin_->InsertCelestialJacobiKeplerian(
      /*celestial_city=*/2,
      /*parent_city=*/0,
      gravity_model,
      initial_state);

  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name                    : "M3"
         gravitational_parameter : "1 m^3/s^2"
         reference_instant       : "JD2451545.0"
         mean_radius             : "1 m"
         axis_right_ascension    : "0 deg"
         axis_declination        : "90 deg"
         reference_angle         : "0 deg"
         angular_frequency       : "1 rad/s")",
      &gravity_model));
  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name : "M3"
         elements {
           eccentricity                : 0
           semimajor_axis              : "1 km"
           inclination                 : "0 rad"
           longitude_of_ascending_node : "0 rad"
           argument_of_periapsis       : "0 rad"
           mean_anomaly                : "3.1415926535897932384626433832795 rad"
         })",
      &initial_state));
  plugin_->InsertCelestialJacobiKeplerian(
      /*celestial_city=*/3,
      /*parent_city=*/1,
      gravity_model,
      initial_state);

  plugin_->EndInitialization();
  EXPECT_CALL(plugin_->mock_ephemeris(), Prolong(_, _)).Times(AnyNumber());
  EXPECT_THAT(plugin_->CelestialFromParent(1).displacement().Norm(),
              AlmostEquals(3 * Kilo(Metre), 1, 7));
  EXPECT_THAT(plugin_->CelestialFromParent(2).displacement().Norm(),
              AlmostEquals(1 * Kilo(Metre), 10, 17));
  EXPECT_THAT(plugin_->CelestialFromParent(3).displacement().Norm(),
              AlmostEquals(1 * Kilo(Metre), 1, 20));
}

TEST_F(PluginDeathTest, InsertCelestialError) {
  EXPECT_DEATH({
      plugin_->InsertCelestialAbsoluteCartesian(
          42,
          /*parent_city=*/std::nullopt,
          solar_system_->gravity_model_message(
              SolarSystemFactory::name(SolarSystemFactory::Sun)),
          solar_system_->cartesian_initial_state_message(
              SolarSystemFactory::name(SolarSystemFactory::Earth)));
  }, "gravity_model.name.. == initial_state.name..");
}

TEST_F(PluginDeathTest, UpdateCelestialHierarchyError) {
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->UpdateCelestialHierarchy(GetCityHash(SolarSystemFactory::Sun),
                                      GetCityHash(SolarSystemFactory::Pluto));
  }, "Check failed: !initializing");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    plugin_->UpdateCelestialHierarchy(not_a_body,
                                      GetCityHash(SolarSystemFactory::Pluto));
  }, "Map key not found");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    plugin_->UpdateCelestialHierarchy(GetCityHash(SolarSystemFactory::Sun),
                                      not_a_body);
  }, "Map key not found");
}

TEST_F(PluginDeathTest, InsertOrKeepVesselError) {
  GUID const guid = "Syrio Forel";
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    bool inserted;
    plugin_->InsertOrKeepVessel(guid,
                                "v" + guid,
                                GetCityHash(SolarSystemFactory::Sun),
                                /*loaded=*/false,
                                inserted);
  }, "Check failed: !initializing");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    bool inserted;
    plugin_->InsertOrKeepVessel(guid,
                                "v" + guid,
                                not_a_body,
                                /*loaded=*/false,
                                inserted);
  }, "Map key not found");
}

TEST_F(PluginDeathTest, InsertUnloadedPartError) {
  GUID const guid = "Test Satellite";
  PartId const part_id = 666;
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    bool inserted;
    plugin_->InsertOrKeepVessel(guid,
                                "v" + guid,
                                GetCityHash(SolarSystemFactory::Sun),
                                /*loaded=*/false,
                                inserted);
    plugin_->InsertUnloadedPart(
        part_id,
        "part",
        guid,
        RelativeDegreesOfFreedom<AliceSun>(satellite_initial_displacement_,
                                           satellite_initial_velocity_));
  }, "Check failed: !initializing");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    plugin_->InsertUnloadedPart(
        part_id,
        "part",
        guid,
        RelativeDegreesOfFreedom<AliceSun>(satellite_initial_displacement_,
                                           satellite_initial_velocity_));
  }, "Map key not found");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    bool inserted;
    plugin_->InsertOrKeepVessel(guid,
                                "v" + guid,
                                GetCityHash(SolarSystemFactory::Sun),
                                /*loaded=*/false,
                                inserted);
    Instant const initial_time = ParseTT(initial_time_);
    EXPECT_CALL(plugin_->mock_ephemeris(), Prolong(initial_time, _));
    plugin_->InsertUnloadedPart(
        part_id,
        "part",
        guid,
        RelativeDegreesOfFreedom<AliceSun>(satellite_initial_displacement_,
                                           satellite_initial_velocity_));
    plugin_->InsertUnloadedPart(
        part_id,
        "part",
        guid,
        RelativeDegreesOfFreedom<AliceSun>(satellite_initial_displacement_,
                                           satellite_initial_velocity_));
  }, "inserted");
}

TEST_F(PluginDeathTest, AdvanceTimeError) {
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->AdvanceTime(Instant(), Angle());
  }, "Check failed: !initializing");
}

TEST_F(PluginDeathTest, VesselFromParentError) {
  GUID const guid = "Test Satellite";
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->VesselFromParent(GetCityHash(SolarSystemFactory::Sun), guid);
  }, "Check failed: !initializing");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    plugin_->VesselFromParent(GetCityHash(SolarSystemFactory::Sun), guid);
  }, "Map key not found");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    bool inserted;
    plugin_->InsertOrKeepVessel(guid,
                                "v" + guid,
                                GetCityHash(SolarSystemFactory::Sun),
                                /*loaded=*/false,
                                inserted);
    plugin_->PrepareToReportCollisions();
    plugin_->FreeVesselsAndPartsAndCollectPileUps(20 * Milli(Second));
    plugin_->VesselFromParent(GetCityHash(SolarSystemFactory::Sun), guid);
  }, R"regex(!parts_\.empty\(\))regex");
}

TEST_F(PluginDeathTest, CelestialFromParentError) {
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->CelestialFromParent(GetCityHash(SolarSystemFactory::Earth));
  }, "Check failed: !initializing");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    plugin_->CelestialFromParent(not_a_body);
  }, "Map key not found");
  EXPECT_DEATH({
    InsertAllSolarSystemBodies();
    plugin_->EndInitialization();
    plugin_->CelestialFromParent(GetCityHash(SolarSystemFactory::Sun));
  }, "is the sun");
}

TEST_F(PluginTest, VesselInsertionAtInitialization) {
  GUID const guid = "Test Satellite";
  PartId const part_id = 666;
  InsertAllSolarSystemBodies();
  plugin_->EndInitialization();
  bool inserted;
  plugin_->InsertOrKeepVessel(guid,
                              "v" + guid,
                              GetCityHash(SolarSystemFactory::Earth),
                              /*loaded=*/false,
                              inserted);
  EXPECT_TRUE(inserted);
  Instant const initial_time = ParseTT(initial_time_);
  EXPECT_CALL(plugin_->mock_ephemeris(), Prolong(initial_time, _))
      .Times(AnyNumber());
  plugin_->InsertUnloadedPart(
      part_id,
      "part",
      guid,
      RelativeDegreesOfFreedom<AliceSun>(satellite_initial_displacement_,
                                         satellite_initial_velocity_));
  plugin_->PrepareToReportCollisions();
  plugin_->FreeVesselsAndPartsAndCollectPileUps(20 * Milli(Second));
  EXPECT_THAT(
      plugin_->VesselFromParent(GetCityHash(SolarSystemFactory::Earth), guid),
      Componentwise(AlmostEquals(satellite_initial_displacement_, 3437, 3438),
                    AlmostEquals(satellite_initial_velocity_, 11, 17)));
}

TEST_F(PluginTest, UpdateCelestialHierarchy) {
  InsertAllSolarSystemBodies();
  plugin_->EndInitialization();
  EXPECT_CALL(plugin_->mock_ephemeris(), Prolong(_, _)).Times(AnyNumber());
  for (int index = SolarSystemFactory::Sun + 1;
       index <= SolarSystemFactory::LastMajorBody;
       ++index) {
    plugin_->UpdateCelestialHierarchy(GetCityHash(index),
                                      GetCityHash(SolarSystemFactory::Sun));
  }
  for (int index = SolarSystemFactory::Sun + 1;
       index <= SolarSystemFactory::LastMajorBody;
       ++index) {
    auto const to_icrs =
        id_icrs_barycentric_.orthogonal_map().Inverse() *
        plugin_->InversePlanetariumRotation().Forget<OrthogonalMap>();
    RelativeDegreesOfFreedom<ICRS> const initial_from_parent =
        solar_system_->degrees_of_freedom(SolarSystemFactory::name(index)) -
        solar_system_->degrees_of_freedom(
            SolarSystemFactory::name(SolarSystemFactory::Sun));
    CityHash const city = GetCityHash(index);
    RelativeDegreesOfFreedom<ICRS> const computed_from_parent(
        to_icrs(plugin_->CelestialFromParent(city).displacement()),
        to_icrs(plugin_->CelestialFromParent(city).velocity()));
    EXPECT_THAT(
        (initial_from_parent.displacement() -
         computed_from_parent.displacement()).Norm(),
        VanishesBefore(initial_from_parent.displacement().Norm(), 0, 30))
        << SolarSystemFactory::name(index);
    EXPECT_THAT(
        (initial_from_parent.velocity() -
         computed_from_parent.velocity()).Norm(),
        VanishesBefore(initial_from_parent.velocity().Norm(), 277, 3170841))
        << SolarSystemFactory::name(index);
  }
}

TEST_F(PluginTestWithoutPlugin, Navball) {
  // Create a plugin with planetarium rotation 0.
  Plugin plugin(initial_time_,
                initial_time_,
                0 * Radian);
  // Our Sun doesn't have an axial tilt for simplicity.
  serialization::GravityModel::Body gravity_model;
  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name                    : "Sun"
         gravitational_parameter : "1 m^3/s^2"
         reference_instant       : "JD2451545.0"
         mean_radius             : "1 m"
         axis_right_ascension    : "0 deg"
         axis_declination        : "90 deg"
         reference_angle         : "0 deg"
         angular_frequency       : "1 rad/s")",
      &gravity_model));
  plugin.InsertCelestialAbsoluteCartesian(
      GetCityHash(SolarSystemFactory::Sun),
      /*parent_city=*/std::nullopt,
      gravity_model,
      solar_system_->cartesian_initial_state_message(
          SolarSystemFactory::name(SolarSystemFactory::Sun)));
  plugin.EndInitialization();
  not_null<std::unique_ptr<NavigationFrame>> navigation_frame =
      plugin.NewBodyCentredNonRotatingNavigationFrame(
          GetCityHash(SolarSystemFactory::Sun));
  not_null<const PlottingFrame*> const navigation_frame_copy =
      navigation_frame.get();
  plugin.renderer().SetPlottingFrame(std::move(navigation_frame));
  EXPECT_EQ(navigation_frame_copy, plugin.renderer().GetPlottingFrame());
  Vector<double, Navball> const x_navball({1, 0, 0});
  Vector<double, Navball> const y_navball({0, 1, 0});
  Vector<double, Navball> const z_navball({0, 0, 1});
  Vector<double, World> const x_world({0, 0, -1});
  Vector<double, World> const y_world({0, 1, 0});
  Vector<double, World> const z_world({1, 0, 0});
  auto const navball = plugin.NavballFrameField(World::origin);
  EXPECT_THAT(navball->FromThisFrame(World::origin)(x_navball),
              AbsoluteErrorFrom(x_world, VanishesBefore(1, 1, 3)));
  EXPECT_THAT(navball->FromThisFrame(World::origin)(y_navball),
              AbsoluteErrorFrom(y_world, VanishesBefore(1, 0)));
  EXPECT_THAT(navball->FromThisFrame(World::origin)(z_navball),
              AbsoluteErrorFrom(z_world, VanishesBefore(1, 1, 3)));
}

TEST_F(PluginTestWithoutPlugin, NavballTargetVessel) {
  GUID const guid = "Target Vessel";
  PartId const part_id = 666;

  Plugin plugin(initial_time_,
                initial_time_,
                0 * Radian);

  serialization::GravityModel::Body gravity_model;
  CHECK(google::protobuf::TextFormat::ParseFromString(
      R"(name                    : "Sun"
         gravitational_parameter : "1 m^3/s^2"
         reference_instant       : "JD2451545.0"
         mean_radius             : "1 m"
         axis_right_ascension    : "0 deg"
         axis_declination        : "90 deg"
         reference_angle         : "0 deg"
         angular_frequency       : "1 rad/s")",
      &gravity_model));
  plugin.InsertCelestialAbsoluteCartesian(
      GetCityHash(SolarSystemFactory::Sun),
      /*parent_city=*/std::nullopt,
      gravity_model,
      solar_system_->cartesian_initial_state_message(
          SolarSystemFactory::name(SolarSystemFactory::Sun)));
  plugin.EndInitialization();

  bool inserted;
  plugin.InsertOrKeepVessel(guid,
                            "v" + guid,
                            GetCityHash(SolarSystemFactory::Sun),
                            /*loaded=*/false,
                            inserted);
  plugin.InsertUnloadedPart(
      part_id,
      "part",
      guid,
      RelativeDegreesOfFreedom<AliceSun>(satellite_initial_displacement_,
                                         satellite_initial_velocity_));
  plugin.PrepareToReportCollisions();
  plugin.FreeVesselsAndPartsAndCollectPileUps(20 * Milli(Second));

  plugin.SetTargetVessel(guid, GetCityHash(SolarSystemFactory::Sun));
  plugin.AdvanceTime(plugin.CurrentTime() + 12 * Hour, 0 * Radian);
  auto future = plugin.CatchUpVessel(guid);
  VesselSet collided_vessels;
  plugin.WaitForVesselToCatchUp(*future, collided_vessels);
  plugin.NavballFrameField(World::origin)->FromThisFrame(World::origin);
}

TEST_F(PluginTestWithoutPlugin, Frenet) {
  // Create a plugin with planetarium rotation 0.
  Plugin plugin(initial_time_,
                initial_time_,
                0 * Radian);
  plugin.InsertCelestialAbsoluteCartesian(
      GetCityHash(SolarSystemFactory::Earth),
      /*parent_city=*/std::nullopt,
      solar_system_->gravity_model_message(
          SolarSystemFactory::name(SolarSystemFactory::Earth)),
      solar_system_->cartesian_initial_state_message(
          SolarSystemFactory::name(SolarSystemFactory::Earth)));
  plugin.EndInitialization();
  Permutation<AliceSun, World> const alice_sun_to_world =
      Permutation<AliceSun, World>(OddPermutation::XZY);
  GUID const satellite = "satellite";
  PartId const part_id = 42;
  bool inserted;
  plugin.InsertOrKeepVessel(satellite,
                            "v" + satellite,
                            GetCityHash(SolarSystemFactory::Earth),
                            /*loaded=*/false,
                            inserted);
  plugin.InsertUnloadedPart(
      part_id,
      "part",
      satellite,
      RelativeDegreesOfFreedom<AliceSun>(satellite_initial_displacement_,
                                         satellite_initial_velocity_));
  plugin.PrepareToReportCollisions();
  plugin.FreeVesselsAndPartsAndCollectPileUps(20 * Milli(Second));
  Vector<double, World> const t =
      alice_sun_to_world(Normalize(satellite_initial_velocity_));
  Vector<double, World> const n =
      alice_sun_to_world(Normalize(-satellite_initial_displacement_));
  // World is left-handed, but the Frenet trihedron is right-handed.
  Vector<double, World> const b(-Cross(t.coordinates(), n.coordinates()));
  not_null<std::unique_ptr<NavigationFrame>> const geocentric =
      plugin.NewBodyCentredNonRotatingNavigationFrame(
          GetCityHash(SolarSystemFactory::Earth));
  EXPECT_THAT(plugin.VesselTangent(satellite), AlmostEquals(t, 5, 61));
  EXPECT_THAT(plugin.VesselNormal(satellite), AlmostEquals(n, 3, 25));
  EXPECT_THAT(plugin.VesselBinormal(satellite), AlmostEquals(b, 0, 15));
  EXPECT_THAT(
      plugin.VesselVelocity(satellite),
      AlmostEquals(alice_sun_to_world(satellite_initial_velocity_), 7, 83));
}

}  // namespace ksp_plugin
}  // namespace principia
