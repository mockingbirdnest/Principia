import std;

import "absl/log/check.h";
import "absl/log/globals.h";
import "absl/log/log.h";
import "gmock/gmock.h";
import "gtest/gtest.h";
import "testing_utilities/matchers.hpp";  // 🧙 For EXPECT_OK.

import principia.astronomy.frames;
import principia.astronomy.time_scales;
import principia.base.not_null;
import principia.geometry.instant;
import principia.integrators.methods;
import principia.integrators.symmetric_linear_multistep_integrator;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.kepler_orbit;
import principia.physics.massive_body;
import principia.physics.solar_system;
import principia.quantities.si;
import principia.testing_utilities.approximate_quantity;
import principia.testing_utilities.is_near;
import principia.testing_utilities.numerics;
import principia.testing_utilities.numerics_matchers;

namespace principia {
namespace astronomy {

using namespace principia::astronomy::_frames;
using namespace principia::astronomy::_time_scales;
using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::integrators::_methods;
using namespace principia::integrators::_symmetric_linear_multistep_integrator;
using namespace principia::physics::_continuous_trajectory;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_kepler_orbit;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_solar_system;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_approximate_quantity;
using namespace principia::testing_utilities::_is_near;
using namespace principia::testing_utilities::_numerics;
using namespace principia::testing_utilities::_numerics_matchers;

class MercuryPerihelionTest : public testing::Test {
 protected:
  static void SetUpTestCase() {
    absl::SetStderrThreshold(absl::LogSeverityAtLeast::kInfo);
    solar_system_1950_ = std::make_unique<SolarSystem<ICRS>>(
        SOLUTION_DIR / "astronomy" / "sol_gravity_model.proto.txt",
        SOLUTION_DIR / "astronomy" /
            "sol_initial_state_jd_2433282_500000000.proto.txt");
    ephemeris_ = solar_system_1950_->MakeEphemeris(
        /*accuracy_parameters=*/{/*fitting_tolerance=*/5 * Milli(Metre),
                                 /*geopotential_tolerance=*/0x1p-24},
        Ephemeris<ICRS>::FixedStepParameters(
            SymmetricLinearMultistepIntegrator<
                QuinlanTremaine1990Order12,
                Ephemeris<ICRS>::NewtonianMotionEquation>(),
            /*step=*/10 * Minute));
  }

  MercuryPerihelionTest()
      : sun_(solar_system_1950_->massive_body(*ephemeris_, "Sun")),
        mercury_(solar_system_1950_->massive_body(*ephemeris_, "Mercury")),
        t_1950_("1950-01-01T00:00:00"_TT),
        t_1960_("1960-01-01T00:00:00"_TT),
        t_2050_("2050-01-01T00:00:00"_TT) {
    keplerian_elements_1950_.eccentricity = 2.056187274905493e-01;
    keplerian_elements_1950_.semimajor_axis =
        5.790897350196702e+07 * Kilo(Metre);
    keplerian_elements_1950_.mean_motion =
        4.736523381721572e-05 * Degree / Second;
    keplerian_elements_1950_.inclination = 2.854970888858858e+01 * Degree;
    keplerian_elements_1950_.longitude_of_ascending_node =
        1.100421919049157e+01 * Degree;
    keplerian_elements_1950_.argument_of_periapsis =
        6.747518782664667e+01 * Degree;
    keplerian_elements_1950_.mean_anomaly = 3.185292722214373e+02 * Degree;

    keplerian_elements_1960_.eccentricity = 2.056305163902087e-01;
    keplerian_elements_1960_.semimajor_axis =
        5.790908221204869e+07 * Kilo(Metre);
    keplerian_elements_1960_.mean_motion =
        4.736510044238512e-05 * Degree / Second;
    keplerian_elements_1960_.inclination = 2.855025264340049e+01 * Degree;
    keplerian_elements_1960_.longitude_of_ascending_node =
        1.100120089390144e+01 * Degree;
    keplerian_elements_1960_.argument_of_periapsis =
        6.748880915164143e+01 * Degree;
    keplerian_elements_1960_.mean_anomaly = 1.437427180144607e+02 * Degree;

    keplerian_elements_2050_.eccentricity = 2.056443534543679e-01;
    keplerian_elements_2050_.semimajor_axis =
        5.790909484661692e+07 * Kilo(Metre);
    keplerian_elements_2050_.mean_motion =
        4.736508494125626e-05 * Degree / Second;
    keplerian_elements_2050_.inclination = 2.855459021021251e+01 * Degree;
    keplerian_elements_2050_.longitude_of_ascending_node =
        1.097153493770216e+01 * Degree;
    keplerian_elements_2050_.argument_of_periapsis =
        6.765993779473686e+01 * Degree;
    keplerian_elements_2050_.mean_anomaly = 3.105229688140852e+01 * Degree;
  }

  static std::unique_ptr<SolarSystem<ICRS>> solar_system_1950_;
  static std::unique_ptr<Ephemeris<ICRS>> ephemeris_;

  not_null<MassiveBody const*> sun_;
  not_null<MassiveBody const*> mercury_;
  Instant t_1950_;
  Instant t_1960_;
  Instant t_2050_;
  KeplerianElements<ICRS> keplerian_elements_1950_;
  KeplerianElements<ICRS> keplerian_elements_1960_;
  KeplerianElements<ICRS> keplerian_elements_2050_;
};

std::unique_ptr<SolarSystem<ICRS>> MercuryPerihelionTest::solar_system_1950_;
std::unique_ptr<Ephemeris<ICRS>> MercuryPerihelionTest::ephemeris_;

TEST_F(MercuryPerihelionTest, Year1950) {
  EXPECT_OK(ephemeris_->Prolong(t_1950_));

  auto const& sun_trajectory =
      solar_system_1950_->  trajectory(*ephemeris_, "Sun");
  auto const& mercury_trajectory =
      solar_system_1950_->trajectory(*ephemeris_, "Mercury");

  RelativeDegreesOfFreedom<ICRS> const relative_degrees_of_freedom =
      mercury_trajectory.EvaluateDegreesOfFreedom(t_1950_) -
      sun_trajectory.EvaluateDegreesOfFreedom(t_1950_);
  KeplerOrbit<ICRS> const orbit(
      *sun_, *mercury_, relative_degrees_of_freedom, t_1950_);
  KeplerianElements<ICRS> const keplerian_elements = orbit.elements_at_epoch();

  EXPECT_THAT(*keplerian_elements.eccentricity,
              RelativeErrorFrom(*keplerian_elements_1950_.eccentricity,
                                IsNear(3.6e-13_(1))));
  EXPECT_THAT(*keplerian_elements.semimajor_axis,
              RelativeErrorFrom(*keplerian_elements_1950_.semimajor_axis,
                                IsNear(7.7e-14_(1))));
  EXPECT_THAT(*keplerian_elements.mean_motion,
              RelativeErrorFrom(*keplerian_elements_1950_.mean_motion,
                                IsNear(1.2e-13_(1))));
  EXPECT_THAT(keplerian_elements.inclination,
              RelativeErrorFrom(keplerian_elements_1950_.inclination,
                                IsNear(1.7e-14_(1))));
  EXPECT_THAT(keplerian_elements.longitude_of_ascending_node,
              RelativeErrorFrom(keplerian_elements_1950_.
                                    longitude_of_ascending_node,
                                IsNear(1.2e-14_(1))));
  EXPECT_THAT(*keplerian_elements_1950_.argument_of_periapsis,
              RelativeErrorFrom(*keplerian_elements.argument_of_periapsis,
                                IsNear(6.6e-14_(1))));
  EXPECT_THAT(*keplerian_elements.mean_anomaly,
              RelativeErrorFrom(*keplerian_elements_1950_.mean_anomaly,
                                IsNear(3.0e-14_(1))));
}

#if !defined(_DEBUG)
TEST_F(MercuryPerihelionTest, Year1960) {
  EXPECT_OK(ephemeris_->Prolong(t_1960_));

  auto const& sun_trajectory =
      solar_system_1950_->trajectory(*ephemeris_, "Sun");
  auto const& mercury_trajectory =
      solar_system_1950_->trajectory(*ephemeris_, "Mercury");

  RelativeDegreesOfFreedom<ICRS> const relative_degrees_of_freedom =
      mercury_trajectory.EvaluateDegreesOfFreedom(t_1960_) -
      sun_trajectory.EvaluateDegreesOfFreedom(t_1960_);
  KeplerOrbit<ICRS> const orbit(
      *sun_, *mercury_, relative_degrees_of_freedom, t_1960_);
  KeplerianElements<ICRS> const keplerian_elements = orbit.elements_at_epoch();

  EXPECT_THAT(*keplerian_elements.eccentricity,
              RelativeErrorFrom(*keplerian_elements_1960_.eccentricity,
                                IsNear(5.3e-7_(1))));
  EXPECT_THAT(*keplerian_elements.semimajor_axis,
              RelativeErrorFrom(*keplerian_elements_1960_.semimajor_axis,
                                IsNear(1.1e-7_(1))));
  EXPECT_THAT(*keplerian_elements.mean_motion,
              RelativeErrorFrom(*keplerian_elements_1960_.mean_motion,
                                IsNear(1.6e-7_(1))));
  EXPECT_THAT(keplerian_elements.inclination,
              RelativeErrorFrom(keplerian_elements_1960_.inclination,
                                IsNear(9.3e-10_(1))));
  EXPECT_THAT(
      keplerian_elements.longitude_of_ascending_node,
      RelativeErrorFrom(keplerian_elements_1960_.longitude_of_ascending_node,
                        IsNear(7.5e-9_(1))));
  EXPECT_THAT(*keplerian_elements_1960_.argument_of_periapsis -
                  *keplerian_elements.argument_of_periapsis,
              IsNear(4.206_(1) * ArcSecond));
  EXPECT_THAT(*keplerian_elements.mean_anomaly -
                  *keplerian_elements_1960_.mean_anomaly,
              IsNear(17.03_(1) * ArcSecond));
}

TEST_F(MercuryPerihelionTest, DISABLED_Year2050) {
  EXPECT_OK(ephemeris_->Prolong(t_2050_));

  auto const& sun_trajectory =
      solar_system_1950_->trajectory(*ephemeris_, "Sun");
  auto const& mercury_trajectory =
      solar_system_1950_->trajectory(*ephemeris_, "Mercury");

  RelativeDegreesOfFreedom<ICRS> const relative_degrees_of_freedom =
      mercury_trajectory.EvaluateDegreesOfFreedom(t_2050_) -
      sun_trajectory.EvaluateDegreesOfFreedom(t_2050_);
  KeplerOrbit<ICRS> const orbit(
      *sun_, *mercury_, relative_degrees_of_freedom, t_2050_);
  KeplerianElements<ICRS> const keplerian_elements = orbit.elements_at_epoch();

  EXPECT_THAT(*keplerian_elements.eccentricity,
              RelativeErrorFrom(*keplerian_elements_2050_.eccentricity,
                                IsNear(9.8e-8_(1))));
  EXPECT_THAT(*keplerian_elements.semimajor_axis,
              RelativeErrorFrom(*keplerian_elements_2050_.semimajor_axis,
                                IsNear(1.8e-8_(1))));
  EXPECT_THAT(*keplerian_elements.mean_motion,
              RelativeErrorFrom(*keplerian_elements_2050_.mean_motion,
                                IsNear(2.7e-8_(1))));
  EXPECT_THAT(keplerian_elements.inclination,
              RelativeErrorFrom(keplerian_elements_2050_.inclination,
                                IsNear(4.0e-9_(1))));
  EXPECT_THAT(
      keplerian_elements.longitude_of_ascending_node,
      RelativeErrorFrom(keplerian_elements_2050_.longitude_of_ascending_node,
                        IsNear(1.5e-7_(1))));
  // The actual number is 42.98" on average, but there are other periodic
  // effects so your mileage will vary.  See [NW86].
  EXPECT_THAT(*keplerian_elements_2050_.argument_of_periapsis -
                  *keplerian_elements.argument_of_periapsis,
              IsNear(42.87_(1) * ArcSecond));
  EXPECT_THAT(*keplerian_elements.mean_anomaly -
                  *keplerian_elements_2050_.mean_anomaly,
              IsNear(171.2_(1) * ArcSecond));
}

#endif

}  // namespace astronomy
}  // namespace principia
