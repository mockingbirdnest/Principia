import std;

import "absl/log/check.h";
import "absl/log/globals.h";
import "absl/log/log.h";
import "absl/log/scoped_mock_log.h";
import "absl/strings/str_cat.h";
import "absl/strings/str_replace.h";
import "absl/time/clock.h";
import "absl/time/time.h";
import "base/macros.hpp";  // 🧙 For OS_LINUX.
import "gmock/gmock.h";
import "gtest/gtest.h";
import "ksp_plugin/interface.hpp";  // 🧙 For interface functions.
import "serialization/physics.pb.h";

import principia.astronomy.date_time;
import principia.astronomy.mercury_orbiter;
import principia.astronomy.time_scales;
import principia.base.not_null;
import principia.base.serialization;
import principia.geometry.instant;
import principia.geometry.space;
import principia.ksp_plugin.celestial;
import principia.ksp_plugin.flight_plan;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.identification;
import principia.ksp_plugin.plugin;
import principia.ksp_plugin.vessel;
import principia.ksp_plugin_test.plugin_io;
import principia.physics.apsides;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory;
import principia.physics.discrete_trajectory_view;
import principia.quantities.named_quantities;
import principia.quantities.numbers;  // 🧙 For π.
import principia.quantities.si;
import principia.testing_utilities.approximate_quantity;
import principia.testing_utilities.is_near;
import principia.testing_utilities.serialization;

namespace principia {
namespace interface {

using ::testing::AllOf;
using ::testing::AtLeast;
using ::testing::ElementsAre;
using ::testing::Eq;
using ::testing::Gt;
using ::testing::HasSubstr;
using ::testing::Lt;
using ::testing::Not;
using ::testing::Pair;
using ::testing::ResultOf;
using ::testing::SizeIs;
using ::testing::_;
using namespace principia::astronomy::_date_time;
using namespace principia::astronomy::_mercury_orbiter;
using namespace principia::astronomy::_time_scales;
using namespace principia::base::_not_null;
using namespace principia::base::_serialization;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::ksp_plugin::_celestial;
using namespace principia::ksp_plugin::_flight_plan;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_identification;
using namespace principia::ksp_plugin::_plugin;
using namespace principia::ksp_plugin::_vessel;
using namespace principia::ksp_plugin_test::_plugin_io;
using namespace principia::physics::_apsides;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_discrete_trajectory_view;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_approximate_quantity;
using namespace principia::testing_utilities::_is_near;
using namespace principia::testing_utilities::_serialization;

using namespace std::chrono_literals;

constexpr std::string_view preferred_compressor = "gipfeli";
constexpr std::string_view preferred_encoder = "base64";

class PluginCompatibilityTest : public testing::Test {
 protected:
  static not_null<std::unique_ptr<Plugin const>> WriteAndReadBack(
      not_null<std::unique_ptr<Plugin const>> plugin,
      std::int64_t& bytes_written,
      std::int64_t& bytes_read) {
    // There may be solidi in the path due to parameterized tests, so we remove
    // them.
    std::string const sanitized_name = absl::StrCat(
        absl::StrReplaceAll(
            testing::UnitTest::GetInstance()->current_test_info()->name(),
            {{"/", "__"}}),
        "_serialized_plugin.proto.b64");
    // Write the plugin to a new file with the preferred format.
    WritePluginToFile(TEMP_DIR / sanitized_name,
                      preferred_compressor,
                      preferred_encoder,
                      std::move(plugin),
                      bytes_written);

    // Read the plugin from the new file to make sure that it's fine.
    return ReadPluginFromFile(TEMP_DIR / sanitized_name,
                              preferred_compressor,
                              preferred_encoder,
                              bytes_read);
  }

  static void CheckSaveCompatibility(std::filesystem::path const& filename,
                                     std::string_view const compressor,
                                     std::string_view const encoder) {
    std::int64_t bytes_written;
    std::int64_t bytes_read;

    // Read a plugin from the given file.
    auto plugin = ReadPluginFromFile(filename, compressor, encoder);

    WriteAndReadBack(std::move(plugin), bytes_written, bytes_read);
  }

  static void AnalyzeVessels(
      Plugin const& plugin,
      std::vector<GUID> const& guids,
      absl::flat_hash_map<GUID, std::vector<Instant>>& start_of_segments,
      absl::flat_hash_map<GUID, std::vector<DegreesOfFreedom<Barycentric>>>&
          degrees_of_freedom) {
    for (auto const& guid : guids) {
      CHECK(plugin.HasVessel(guid));
      auto const vessel = plugin.GetVessel(guid);
      // Make sure that the trajectory is complete.
      vessel->AwaitReanimation(InfinitePast, /*quiet=*/true);
      auto const& trajectory = vessel->trajectory();
      bool is_collapsible = false;
      for (auto const& segment : trajectory.segments()) {
        if (!is_collapsible) {
          start_of_segments[guid].push_back(segment.front().time);
        }
        is_collapsible = !is_collapsible;
      }
      for (Instant t = trajectory.front().time;
           t <= trajectory.back().time;
           t += 10 * Second) {
        degrees_of_freedom[guid].push_back(
            trajectory.EvaluateDegreesOfFreedom(t));
      }
    }
  }

  absl::ScopedStderrThreshold scoped_stderr_threshold_{
      absl::LogSeverityAtLeast::kInfo};
};

TEST_F(PluginCompatibilityTest, PreCartan) {
  // This space for rent.
}

TEST_F(PluginCompatibilityTest, PreCohen) {
  absl::ScopedMockLog log;
  // Regression test for #3039.
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning,
                  _,
                  HasSubstr("pre-Cohen ContinuousTrajectory")))
      .Times(AtLeast(1));
  // The save is even older.
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Cauchy")));
  // But not *that* old.
  EXPECT_CALL(log, Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Cartan")))
      .Times(0);
  log.StartCapturingLogs();

  CheckSaveCompatibility(
      SOLUTION_DIR / "ksp_plugin_test" / "saves" / "3039.proto.hex",
      /*compressor=*/"",
      /*encoder=*/"hexadecimal");
}

#if !_DEBUG

TEST_F(PluginCompatibilityTest, Reach) {
  absl::ScopedMockLog log;
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Galileo")))
      .Times(AtLeast(1));
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Frobenius")))
      .Times(0);
  log.StartCapturingLogs();

  not_null<std::unique_ptr<Plugin const>> plugin = ReadPluginFromFile(
      SOLUTION_DIR / "ksp_plugin_test" / "saves" / "3072.proto.b64",
      /*compressor=*/"gipfeli",
      /*encoder=*/"base64");
  std::int64_t bytes_written;
  std::int64_t bytes_read;
  plugin = WriteAndReadBack(std::move(plugin), bytes_written, bytes_read);
  auto const test = plugin->GetVessel("f2d77873-4776-4809-9dfb-de9e7a0620a6");
  EXPECT_THAT(test->name(), Eq("TEST"));
  EXPECT_THAT(TTSecond(test->trajectory().front().time),
              Eq("1970-08-14T08:03:18"_DateTime));
  EXPECT_THAT(TTSecond(test->psychohistory()->back().time),
              Eq("1970-08-14T08:47:05"_DateTime));
  EXPECT_FALSE(test->has_flight_plan());

  auto const ifnity = plugin->GetVessel("29142a79-7acd-47a9-a34d-f9f2a8e1b4ed");
  EXPECT_THAT(ifnity->name(), Eq("IFNITY-5.2"));
  EXPECT_THAT(TTSecond(ifnity->trajectory().front().time),
              Eq("1970-08-14T08:03:46"_DateTime));
  EXPECT_THAT(TTSecond(ifnity->psychohistory()->back().time),
              Eq("1970-08-14T08:47:05"_DateTime));
  ASSERT_TRUE(ifnity->has_flight_plan());
  ifnity->ReadFlightPlanFromMessage();
  FlightPlan const& flight_plan = ifnity->flight_plan();
  EXPECT_THAT(flight_plan.desired_final_time(),
              ResultOf(&TTSecond, Eq("1980-03-14T09:37:01"_DateTime)));
  EXPECT_THAT(flight_plan.actual_final_time(),
              ResultOf(&TTSecond, Eq("1980-03-14T09:37:01"_DateTime)));
  EXPECT_THAT(
      flight_plan.adaptive_step_parameters().length_integration_tolerance(),
      Eq(1 * Metre));
  EXPECT_THAT(flight_plan.adaptive_step_parameters().max_steps(), Eq(16'000));
  EXPECT_THAT(flight_plan.number_of_manœuvres(), Eq(16));
  std::vector<std::pair<DateTime, Speed>> manœuvre_ignition_tt_seconds_and_Δvs;
  manœuvre_ignition_tt_seconds_and_Δvs.reserve(
      flight_plan.number_of_manœuvres());
  for (int i = 0; i < flight_plan.number_of_manœuvres(); ++i) {
    manœuvre_ignition_tt_seconds_and_Δvs.emplace_back(
        TTSecond(flight_plan.GetManœuvre(i).initial_time()),
        flight_plan.GetManœuvre(i).Δv().Norm());
  }
  // The flight plan only covers the inner solar system (this is probably
  // because of #3035).
  // The manœuvres differ from those in https://youtu.be/7BDxZV7UD9I?t=439.
  EXPECT_THAT(manœuvre_ignition_tt_seconds_and_Δvs,
              ElementsAre(Pair("1970-08-14T09:34:49"_DateTime,
                               3.80488671073918022e+03 * (Metre / Second)),
                          Pair("1970-08-15T13:59:24"_DateTime,
                               3.04867185471741759e-04 * (Metre / Second)),
                          Pair("1970-12-22T07:48:21"_DateTime,
                               1.58521291818444873e-03 * (Metre / Second)),
                          Pair("1971-01-08T17:36:55"_DateTime,
                               1.40000000034068623e-03 * (Metre / Second)),
                          Pair("1971-07-02T17:16:00"_DateTime,
                               1.00000000431022681e-04 * (Metre / Second)),
                          Pair("1971-09-06T03:27:33"_DateTime,
                               1.78421858738381537e-03 * (Metre / Second)),
                          Pair("1972-02-13T22:47:26"_DateTime,
                               7.72606625794511597e-04 * (Metre / Second)),
                          Pair("1972-03-25T16:30:19"_DateTime,
                               5.32846131747503372e-03 * (Metre / Second)),
                          Pair("1972-12-24T04:09:32"_DateTime,
                               3.45000000046532824e-03 * (Metre / Second)),
                          Pair("1973-06-04T01:59:07"_DateTime,
                               9.10695453328359134e-03 * (Metre / Second)),
                          Pair("1973-07-09T06:07:17"_DateTime,
                               4.49510921430966881e-01 * (Metre / Second)),
                          Pair("1973-09-10T03:59:44"_DateTime,
                               1.00000000431022681e-04 * (Metre / Second)),
                          Pair("1974-11-20T17:34:27"_DateTime,
                               5.10549409572428781e-01 * (Metre / Second)),
                          Pair("1975-10-07T01:29:45"_DateTime,
                               2.86686518692948443e-02 * (Metre / Second)),
                          Pair("1975-12-29T21:27:13"_DateTime,
                               1.00404183285598275e-03 * (Metre / Second)),
                          Pair("1977-07-28T22:47:53"_DateTime,
                               1.39666705839172456e-01 * (Metre / Second))));

  // Compute the flybys.
  std::map<Instant, std::string> flyby_map;
  for (auto const& celestial : plugin->GetAllCelestials()) {
    auto const& celestial_trajectory = celestial->trajectory();
    auto const& flight_plan_trajectory = flight_plan.GetAllSegments();
    DistinguishedPoints<Barycentric> apoapsides;
    DistinguishedPoints<Barycentric> periapsides;

    // The begin time avoid spurious periapsides right after the launch.
    ComputeApsides(celestial_trajectory,
                   DiscreteTrajectoryView(&flight_plan_trajectory,
                                          "1970-08-15T00:00:00"_TT,
                                          flight_plan_trajectory.t_max()),
                   /*max_points=*/100,
                   apoapsides,
                   periapsides);
    auto const radius = celestial->body()->mean_radius();
    for (auto const& [time, _] : periapsides) {
      if ((celestial_trajectory.EvaluatePosition(time) -
           flight_plan_trajectory.EvaluatePosition(time))
              .Norm() < 50 * radius) {
        flyby_map[time] = celestial->body()->name();
      }
    }
  }
  std::vector<std::pair<Instant, std::string>> const flybys(flyby_map.begin(),
                                                            flyby_map.end());

#if PRINCIPIA_COMPILER_MSVC
  EXPECT_THAT(
      flybys,
      ElementsAre(
          Pair(ResultOf(&TTSecond, "1970-12-23T07:16:42"_DateTime), "Venus"),
          Pair(ResultOf(&TTSecond, "1971-08-29T23:33:54"_DateTime), "Mars"),
          Pair(ResultOf(&TTSecond, "1972-03-26T11:23:30"_DateTime), "Earth"),
          Pair(ResultOf(&TTSecond, "1972-03-27T01:02:40"_DateTime), "Moon"),
          Pair(ResultOf(&TTSecond, "1972-11-02T21:15:50"_DateTime), "Venus"),
          Pair(ResultOf(&TTSecond, "1973-06-15T13:17:25"_DateTime), "Venus"),
          Pair(ResultOf(&TTSecond, "1974-07-25T22:45:52"_DateTime), "Mercury"),
          Pair(ResultOf(&TTSecond, "1974-09-05T08:27:45"_DateTime), "Venus"),
          Pair(ResultOf(&TTSecond, "1975-04-18T00:42:26"_DateTime), "Venus"),
          Pair(ResultOf(&TTSecond, "1976-04-26T17:36:24"_DateTime), "Venus"),
          Pair(  // The video has             21:57.
              ResultOf(&TTSecond, "1978-08-07T21:58:49"_DateTime),
              "Earth"),
          Pair(  // The video has             07:52.
              ResultOf(&TTSecond, "1980-02-17T22:18:43"_DateTime),
              "Jupiter")));
#elif OS_MACOSX
  EXPECT_THAT(
      flybys,
      ElementsAre(
          Pair(ResultOf(&TTSecond, "1970-12-23T07:16:42"_DateTime), "Venus"),
          Pair(ResultOf(&TTSecond, "1971-08-29T23:34:21"_DateTime), "Mars")));
#elif OS_LINUX
  EXPECT_THAT(
      flybys,
      ElementsAre(
          Pair(ResultOf(&TTSecond, "1970-12-23T07:16:42"_DateTime), "Venus"),
          Pair(ResultOf(&TTSecond, "1971-08-29T23:34:20"_DateTime), "Mars")));
#endif
}
#endif

TEST_F(PluginCompatibilityTest, DISABLED_Butcher) {
  absl::ScopedMockLog log;
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Hamilton")))
      .Times(AtLeast(1));
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Gröbner")))
      .Times(0);
  log.StartCapturingLogs();

  not_null<std::unique_ptr<Plugin const>> plugin = ReadPluginFromFile(
      R"(P:\Public Mockingbird\Principia\Saves\1119\1119.proto.b64)",
      /*compressor=*/"gipfeli",
      /*encoder=*/"base64");
  std::int64_t bytes_written;
  std::int64_t bytes_read;
  plugin = WriteAndReadBack(std::move(plugin), bytes_written, bytes_read);
  auto const& orbiter =
      *plugin->GetVessel("e180ca12-492f-45bf-a194-4c5255aec8a0");
  EXPECT_THAT(orbiter.name(), Eq("Mercury Orbiter 1"));
  auto const begin = orbiter.trajectory().begin();
  EXPECT_THAT(begin->time,
              Eq("1966-05-10T00:14:03"_TT + 0.0879862308502197 * Second));
  EXPECT_THAT(begin->degrees_of_freedom,
              Eq(DegreesOfFreedom<Barycentric>(
                  Barycentric::origin + Displacement<Barycentric>(
                                            {-9.83735958466250000e+10 * Metre,
                                             -1.05659916408781250e+11 * Metre,
                                             -4.58171358797500000e+10 * Metre}),
                  Velocity<Barycentric>(
                      {+2.18567382812500000e+04 * (Metre / Second),
                       -1.76616533203125000e+04 * (Metre / Second),
                       -7.76112133789062500e+03 * (Metre / Second)}))));

  Celestial const* mercury = nullptr;
  for (auto const& celestial : plugin->GetAllCelestials()) {
    if (celestial->body()->name() == "Mercury") {
      mercury = celestial;
      break;
    }
  }

  plugin->RequestReanimation(begin->time);

  while (mercury->trajectory().t_min() > begin->time) {
    absl::SleepFor(absl::Milliseconds(1));
  }

  // The history goes back far enough that we are still on our way to Mercury at
  // the beginning.
  EXPECT_THAT((begin->degrees_of_freedom.position() -
               mercury->trajectory().EvaluatePosition(begin->time)).Norm(),
              IsNear(176'400'999_(1) * Kilo(Metre)));
  EXPECT_THAT(begin->time,
              Eq("1966-05-10T00:14:03"_TT + 0.0879862308502197 * Second));
  EXPECT_THAT(begin->degrees_of_freedom,
              Eq(DegreesOfFreedom<Barycentric>(
                  Barycentric::origin + Displacement<Barycentric>(
                                            {-9.83735958466250000e+10 * Metre,
                                             -1.05659916408781250e+11 * Metre,
                                             -4.58171358797500000e+10 * Metre}),
                  Velocity<Barycentric>(
                      {+2.18567382812500000e+04 * (Metre / Second),
                       -1.76616533203125000e+04 * (Metre / Second),
                       -7.76112133789062500e+03 * (Metre / Second)}))));

  // We arrive in late August.  Check the state in the beginning of September.
  auto const it = orbiter.trajectory().lower_bound("1966-09-01T00:00:00"_TT);
  EXPECT_THAT(it->time, Eq(MercuryOrbiterInitialTime));
  EXPECT_THAT(it->degrees_of_freedom,
              Eq(MercuryOrbiterInitialDegreesOfFreedom<Barycentric>));
  EXPECT_THAT((it->degrees_of_freedom.position() -
               mercury->trajectory().EvaluatePosition(it->time)).Norm(),
              IsNear(19'163_(1) * Kilo(Metre)));
}

TEST_F(PluginCompatibilityTest, DISABLED_Lpg) {
  absl::ScopedMockLog log;
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Hamilton")))
      .Times(AtLeast(1));
  // We use this save to check compatibility with pre-Hamilton
  // DiscreteTrajectory, but it is much older.
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Fatou")))
      .Times(AtLeast(1));
  log.StartCapturingLogs();

  not_null<std::unique_ptr<Plugin const>> plugin = ReadPluginFromFile(
      R"(P:\Public Mockingbird\Principia\Saves\3136\3136.proto.b64)",
      /*compressor=*/"gipfeli",
      /*encoder=*/"base64");
  std::int64_t bytes_written;
  std::int64_t bytes_read;
  plugin = WriteAndReadBack(std::move(plugin), bytes_written, bytes_read);

  // The vessel with the longest history.
  auto const& vessel =
      *plugin->GetVessel("77ddea45-47ee-48c0-aee9-d55cdb35ffcd");
  auto const& trajectory = vessel.trajectory();
  auto history = trajectory.segments().begin();
  auto psychohistory = vessel.psychohistory();
  EXPECT_THAT(trajectory, SizeIs(435'929));
  EXPECT_THAT(*history, SizeIs(435'927));
  EXPECT_THAT(*psychohistory, SizeIs(3));

  // Evaluate a point in each of the two segments.
  EXPECT_THAT(trajectory.EvaluateDegreesOfFreedom("1957-10-04T19:28:34"_TT),
              Eq(DegreesOfFreedom<Barycentric>(
                  Barycentric::origin + Displacement<Barycentric>(
                                            {+1.47513683827317657e+11 * Metre,
                                             +2.88696086355042419e+10 * Metre,
                                             +1.24740082262952404e+10 * Metre}),
                  Velocity<Barycentric>(
                      {-6.28845231836519179e+03 * (Metre / Second),
                       +2.34046542233168329e+04 * (Metre / Second),
                       +4.64410011408655919e+03 * (Metre / Second)}))));
  EXPECT_THAT(psychohistory->EvaluateDegreesOfFreedom("1958-10-07T09:38:30"_TT),
              Eq(DegreesOfFreedom<Barycentric>(
                  Barycentric::origin + Displacement<Barycentric>(
                                            {+1.45814173315801941e+11 * Metre,
                                             +3.45409490426372147e+10 * Metre,
                                             +1.49445864962450924e+10 * Metre}),
                  Velocity<Barycentric>(
                      {-8.70708379504568074e+03 * (Metre / Second),
                       +2.61488327506437054e+04 * (Metre / Second),
                       +1.90319283138508908e+04 * (Metre / Second)}))));

  // Serialize the history and psychohistory to a temporary file.
  {
    serialization::DiscreteTrajectory message;
    vessel.trajectory().WriteToMessage(
        &message, /*tracked=*/{history, psychohistory}, /*exact=*/{});
    auto const serialized_message = SerializeAsBytes(message);
    WriteToBinaryFile(TEMP_DIR / "trajectory_3136.proto.bin",
                      serialized_message.get());
  }

  // Deserialize the temporary file to make sure that it's valid.
  {
    auto const serialized_message =
        ReadFromBinaryFile(TEMP_DIR / "trajectory_3136.proto.bin");
    auto const message =
        ParseFromBytes<serialization::DiscreteTrajectory>(serialized_message);
    auto const trajectory = DiscreteTrajectory<Barycentric>::ReadFromMessage(
        message, /*tracked=*/{&history, &psychohistory});
    EXPECT_THAT(trajectory, SizeIs(435'929));
    EXPECT_THAT(*history, SizeIs(435'927));
    EXPECT_THAT(*psychohistory, SizeIs(3));
  }
}

TEST_F(PluginCompatibilityTest, DISABLED_Egg) {
  absl::ScopedMockLog log;
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Hamilton")))
      .Times(AtLeast(1));
  log.StartCapturingLogs();

  not_null<std::unique_ptr<Plugin const>> plugin = ReadPluginFromFile(
      R"(P:\Public Mockingbird\Principia\Saves\3136\3136b.proto.b64)",
      /*compressor=*/"gipfeli",
      /*encoder=*/"base64");

  auto& mutable_plugin = const_cast<Plugin&>(*plugin);

  // This would fail if segment iterators were invalidated during part
  // deserialization.
  mutable_plugin.AdvanceTime(
      mutable_plugin.GameEpoch() + 133218.91123694609 * Second,
      295.52698460805016 * Degree);
  mutable_plugin.CatchUpVessel("1e07aaa2-d1f8-4f6d-8b32-495b46109d98");

  // Make sure that we can upgrade, save, and reload.
  std::int64_t bytes_written;
  std::int64_t bytes_read;
  WriteAndReadBack(std::move(plugin), bytes_written, bytes_read);
}

TEST_F(PluginCompatibilityTest, PreHardy) {
  absl::ScopedMockLog log;
  // Regression test for #3244.
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning,
                  _,
                  HasSubstr("pre-Лефшец DiscreteTrajectorySegment")))
      .Times(AtLeast(1));
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning, _, HasSubstr("pre-Hamilton")))
      .Times(0);
  log.StartCapturingLogs();

  CheckSaveCompatibility(
      SOLUTION_DIR / "ksp_plugin_test" / "saves" / "3244.proto.b64",
      /*compressor=*/"gipfeli",
      /*encoder=*/"base64");
}

#if !_DEBUG
TEST_F(PluginCompatibilityTest, 3273) {
  not_null<std::unique_ptr<Plugin const>> const plugin = ReadPluginFromFile(
      SOLUTION_DIR / "ksp_plugin_test" / "saves" / "3273.proto.b64",
      /*compressor=*/"gipfeli",
      /*encoder=*/"base64");
  auto const& vessel =
      plugin->GetVessel("ae3aa35c-f33c-486e-a59c-aee43954dc30");
  vessel->ReadFlightPlanFromMessage();
  EXPECT_THAT(vessel->flight_plan().number_of_manœuvres(), Eq(2));
  while (vessel->flight_plan().analysis(2) == nullptr) {
    LOG(ERROR) << static_cast<int>(
                      vessel->flight_plan().progress_of_analysis(2) * 100)
               << "%";
    std::this_thread::sleep_for(1s);
  }
  EXPECT_THAT(vessel->flight_plan().analysis(2)->recurrence(),
              Eq(std::nullopt));
}

TEST_F(PluginCompatibilityTest, DISABLED_4490) {
  std::filesystem::path const path =
      R"(P:\Public Mockingbird\Principia\Saves\4490\4490a.proto.b64)";
  std::vector<GUID> const guids = {"12f4d71a-bfeb-4725-8f93-34e575422b47",
                                   "35a40848-d91d-4b5d-8f76-6c7625e941ac",
                                   "404ed131-15f7-4d06-9452-6dfba0ccaf04",
                                   "48d772d7-1873-403d-87da-af02d5a6b485",
                                   "4a94bcff-56e7-440a-8d85-a71ee7a1757f",
                                   "5703104d-3401-48f9-b4cf-090dd75f7d55",
                                   "67253c53-36a9-46c6-89a9-cfb683bdcda8",
                                   "721fe779-1491-40e7-83e0-6760dd92b963",
                                   "802b8755-05f1-467e-87da-da2551eb5c9b",
                                   "e83cf1ad-ea98-4eb8-85f7-1a2302d5450a",
                                   "eed936ef-1f7a-4062-92a6-8c109ec2bc1a",
                                   "f742f404-cea5-4f01-ae87-127fafe963fe",
                                   "fb5b9add-6ae8-4583-94bc-4a6633f95ce9"};
  std::int64_t bytes_processed;

  // The plugin that we would have gotten without the conversions done in
  // Leibniz.
  absl::flat_hash_map<GUID, std::vector<Instant>> unconverted_start_of_segments;
  absl::flat_hash_map<GUID, std::vector<DegreesOfFreedom<Barycentric>>>
      unconverted_degrees_of_freedom;
  {
    LOG(INFO) << "*** Reading plugin without conversion";
    Vessel::disallow_leibniz_conversion_for_testing_ = true;
    not_null<std::unique_ptr<Plugin const>> plugin = ReadPluginFromFile(
        path,
        /*compressor=*/"gipfeli",
        /*encoder=*/"base64",
        bytes_processed);
    Vessel::disallow_leibniz_conversion_for_testing_ = false;

    AnalyzeVessels(*plugin,
                   guids,
                   unconverted_start_of_segments,
                   unconverted_degrees_of_freedom);
  }

  absl::ScopedMockLog log;
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning,
                  _,
                  HasSubstr("pre-Leibniz DiscreteTrajectory")))
      .Times(AtLeast(1));
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning,
                  _,
                  HasSubstr("pre-Leibniz Part")))
      .Times(AtLeast(1));
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning,
                  _,
                  HasSubstr("Rewriting pre-Leibniz Vessel::Checkpoint")))
      .Times(AtLeast(1));
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning,
                  _,
                  HasSubstr("Re-downsampling trajectory of post-Лефшец, "
                            "pre-Leibniz vessel")))
      .Times(AtLeast(1));
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning,
                  _,
                  HasSubstr("pre-Hamilton DiscreteTrajectory")))
      .Times(0);
  EXPECT_CALL(log,
              Log(absl::LogSeverity::kWarning,
                  _,
                  HasSubstr("pre-Hamilton Part")))
      .Times(0);
  log.StartCapturingLogs();

  LOG(INFO) << "*** Reading plugin with conversion";
  not_null<std::unique_ptr<Plugin const>> plugin = ReadPluginFromFile(
      path,
      /*compressor=*/"gipfeli",
      /*encoder=*/"base64",
      bytes_processed);
  EXPECT_EQ(bytes_processed, 114'345'631);

  absl::flat_hash_map<GUID, std::vector<Instant>> converted_start_of_segments;
  absl::flat_hash_map<GUID, std::vector<DegreesOfFreedom<Barycentric>>>
      converted_degrees_of_freedom;
  AnalyzeVessels(*plugin,
                 guids,
                 converted_start_of_segments,
                 converted_degrees_of_freedom);

  LOG(INFO) << "*** Checking conversion consistency";
  for (auto const& guid : guids) {
    // The start of a non-collapsible segment in the converted trajectory must
    // have been the start of a non-collapsible segment in the unconverted
    // trajectory.  (The reverse is not true, that's the point of the
    // conversion.)
    EXPECT_TRUE(std::includes(unconverted_start_of_segments[guid].begin(),
                              unconverted_start_of_segments[guid].end(),
                              converted_start_of_segments[guid].begin(),
                              converted_start_of_segments[guid].end()));

    // The trajectories must be close to each other.
    EXPECT_EQ(unconverted_degrees_of_freedom[guid].size(),
              converted_degrees_of_freedom[guid].size());
    for (std::int64_t i = 0;
         i < converted_degrees_of_freedom[guid].size();
         ++i) {
      EXPECT_THAT((converted_degrees_of_freedom[guid][i].position() -
                   unconverted_degrees_of_freedom[guid][i].position())
                      .Norm(),
                  Lt(179 * Metre));
    }
  }

  LOG(INFO) << "*** Writing and reading back after conversion";
  std::int64_t bytes_written;
  std::int64_t bytes_read;
  WriteAndReadBack(std::move(plugin), bytes_written, bytes_read);
  // Various asynchronous activities may happen in the plugin between the time
  // it is read and the time it is written, so the size of the new save is not
  // deterministic.
  EXPECT_THAT(bytes_written, AllOf(Gt(7'971'900), Lt(7'972'300)));
  EXPECT_EQ(bytes_read, bytes_written);
}
#endif

// Use for debugging saves given by users.
TEST_F(PluginCompatibilityTest, DISABLED_SECULAR_Debug) {
  not_null<std::unique_ptr<Plugin const>> const plugin = ReadPluginFromFile(
      R"(P:\Public Mockingbird\Principia\Saves\3203\wip.proto.b64)",
      /*compressor=*/"gipfeli",
      /*encoder=*/"base64");
}

}  // namespace interface
}  // namespace principia
