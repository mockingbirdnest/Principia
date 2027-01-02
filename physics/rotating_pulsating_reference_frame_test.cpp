// Test for link:../physics/rotating_pulsating_reference_frame.ixx

import std;

import "absl/hash/hash_testing.h";
import "absl/status/status.h";
import "gmock/gmock.h";
import "gtest/gtest.h";
import "testing_utilities/matchers.hpp";  // 🧙 For EXPECT_OK.

import principia.astronomy.epoch;
import principia.astronomy.frames;
import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.instant;
import principia.geometry.space;
import principia.integrators.explicit_runge_kutta_integrator;
import principia.integrators.methods;
import principia.integrators.ordinary_differential_equations;
import principia.integrators.symmetric_linear_multistep_integrator;
import principia.physics.discrete_trajectory;
import principia.physics.ephemeris;
import principia.physics.kepler_orbit;
import principia.physics.massive_body;
import principia.physics.massless_body;
import principia.physics.reference_frame_key;
import principia.physics.rotating_pulsating_reference_frame;
import principia.physics.solar_system;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.approximate_quantity;
import principia.testing_utilities.componentwise;
import principia.testing_utilities.is_near;
import principia.testing_utilities.numerics_matchers;
import principia.testing_utilities.solar_system_factory;

namespace principia {
namespace physics {

using ::testing::Eq;
using namespace principia::astronomy::_epoch;
using namespace principia::astronomy::_frames;
using namespace principia::base::_not_null;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::integrators::_explicit_runge_kutta_integrator;
using namespace principia::integrators::_methods;
using namespace principia::integrators::_ordinary_differential_equations;
using namespace principia::integrators::_symmetric_linear_multistep_integrator;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_kepler_orbit;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_massless_body;
using namespace principia::physics::_reference_frame_key;
using namespace principia::physics::_rotating_pulsating_reference_frame;
using namespace principia::physics::_solar_system;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_approximate_quantity;
using namespace principia::testing_utilities::_componentwise;
using namespace principia::testing_utilities::_is_near;
using namespace principia::testing_utilities::_numerics_matchers;
using namespace principia::testing_utilities::_solar_system_factory;

class RotatingPulsatingReferenceFrameTest : public ::testing::Test {
 protected:
  using EarthMoon = Frame<struct EarthMoonTag, Arbitrary>;

  RotatingPulsatingReferenceFrameTest()
      : solar_system_(make_not_null_unique<SolarSystem<ICRS>>(
            SOLUTION_DIR / "astronomy" / "sol_gravity_model.proto.txt",
            SOLUTION_DIR / "astronomy" /
                "sol_initial_state_jd_2451545_000000000.proto.txt")),
        ephemeris_(solar_system_->MakeEphemeris(
            /*accuracy_parameters=*/{/*fitting_tolerance=*/1 * Milli(Metre),
                                     /*geopotential_tolerance=*/0x1p-24},
            {SymmetricLinearMultistepIntegrator<
                 QuinlanTremaine1990Order12,
                 Ephemeris<ICRS>::NewtonianMotionEquation>(),
             /*step=*/10 * Minute})),
        earth_(solar_system_->massive_body(
            *ephemeris_,
            SolarSystemFactory::name(SolarSystemFactory::Earth))),
        moon_(solar_system_->massive_body(
            *ephemeris_,
            SolarSystemFactory::name(SolarSystemFactory::Moon))),
        earth_moon_(ephemeris_.get(), earth_, moon_) {}

  not_null<std::unique_ptr<SolarSystem<ICRS>>> const solar_system_;
  not_null<std::unique_ptr<Ephemeris<ICRS>>> const ephemeris_;
  not_null<MassiveBody const*> const earth_;
  not_null<MassiveBody const*> const moon_;
  RotatingPulsatingReferenceFrame<ICRS, EarthMoon> const earth_moon_;
};

#if !defined(_DEBUG)

// Check that GeometricAcceleration is consistent with
// From/ToThisFrameAtTimeSimilarly.
TEST_F(RotatingPulsatingReferenceFrameTest, GeometricAcceleration) {
  Instant const t_final = J2000 + 1 * Day;
  EXPECT_OK(ephemeris_->Prolong(t_final));

  // Create trajectories in the inertial and rotating-pulsating frame, starting
  // from the same state.
  DiscreteTrajectory<ICRS> icrs_trajectory;
  DiscreteTrajectory<EarthMoon> earth_moon_trajectory;
  EXPECT_OK(icrs_trajectory.Append(
      J2000,
      ephemeris_->trajectory(earth_)->EvaluateDegreesOfFreedom(J2000) +
          KeplerOrbit<ICRS>(
              *earth_,
              MasslessBody{},
              KeplerianElements<ICRS>{.eccentricity = 0.3,
                                      .period = 1 * Day,
                                      .inclination = 0 * Degree,
                                      .longitude_of_ascending_node = 0 * Degree,
                                      .argument_of_periapsis = 0 * Degree,
                                      .mean_anomaly = 0 * Degree},
              J2000)
              .StateVectors(J2000)));
  EXPECT_OK(earth_moon_trajectory.Append(
      icrs_trajectory.front().time,
      earth_moon_.ToThisFrameAtTimeSimilarly(icrs_trajectory.front().time)(
          icrs_trajectory.front().degrees_of_freedom)));

  auto const icrs_instance = ephemeris_->NewInstance(
      {&icrs_trajectory},
      Ephemeris<ICRS>::NoIntrinsicAccelerations,
      Ephemeris<ICRS>::FixedStepParameters(
          SymmetricLinearMultistepIntegrator<
              Quinlan1999Order8A,
              Ephemeris<ICRS>::NewtonianMotionEquation>(),
          /*step=*/1.0 * Second));
  // Flow the inertial trajectory.
  EXPECT_OK(ephemeris_->FlowWithFixedStep(t_final, *icrs_instance));

  // Flow the rotating-pulsating trajectory, using the geometric acceleration.
  using ODE =
      ExplicitFirstOrderOrdinaryDifferentialEquation<Instant,
                                                     Position<EarthMoon>,
                                                     Velocity<EarthMoon>>;
  InitialValueProblem<ODE> const problem{
      .equation{.compute_derivative =
                    [this](Instant const& t,
                           ODE::DependentVariables const& y,
                           ODE::DependentVariableDerivatives& yʹ) {
                      auto const& [q, v] = y;
                      auto& [qʹ, vʹ] = yʹ;
                      qʹ = v;
                      vʹ = earth_moon_.GeometricAcceleration(t, {q, v});
                      return absl::OkStatus();
                    }},
      .initial_state{
          earth_moon_trajectory.front().time,
          {earth_moon_trajectory.front().degrees_of_freedom.position(),
           earth_moon_trajectory.front().degrees_of_freedom.velocity()}}};
  auto const earth_moon_instance =
      ExplicitRungeKuttaIntegrator<Kutta1901Vσ1, ODE>()
          .NewInstance(
              problem,
              /*append_state=*/
              [&earth_moon_trajectory](ODE::State const& state) {
                auto const& [q, v] = state.y;
                EXPECT_OK(earth_moon_trajectory.Append(state.s.value,
                                                       {q.value, v.value}));
              },
              /*step=*/1.0 * Second);
  EXPECT_OK(earth_moon_instance->Solve(t_final));

  EXPECT_THAT(icrs_trajectory.back().time, Eq(t_final));
  EXPECT_THAT(earth_moon_trajectory.back().time, Eq(t_final));
  EXPECT_THAT(
      earth_moon_.FromThisFrameAtTimeSimilarly(t_final)(
          earth_moon_trajectory.back().degrees_of_freedom),
      Componentwise(AbsoluteErrorFrom(
                        icrs_trajectory.back().degrees_of_freedom.position(),
                        IsNear(167.2_(1) * Milli(Metre))),
                    AbsoluteErrorFrom(
                        icrs_trajectory.back().degrees_of_freedom.velocity(),
                        IsNear(18.34_(1) * Micro(Metre) / Second))));
}

#endif

TEST_F(RotatingPulsatingReferenceFrameTest, Key) {
  auto earth_moon =
      std::make_unique<RotatingPulsatingReferenceFrame<ICRS, EarthMoon>>(
          ephemeris_.get(), earth_, moon_);
  auto moon_earth =
      std::make_unique<RotatingPulsatingReferenceFrame<ICRS, EarthMoon>>(
          ephemeris_.get(), moon_, earth_);
  EXPECT_EQ(earth_moon, earth_moon);
  EXPECT_NE(moon_earth, earth_moon);

  ReferenceFrameKey<ICRS, EarthMoon> const earth_moon_key(
      std::move(earth_moon));
  ReferenceFrameKey<ICRS, EarthMoon> const moon_earth_key(
      std::move(moon_earth));
  EXPECT_TRUE(absl::VerifyTypeImplementsAbslHashCorrectly(
      {earth_moon_key, earth_moon_key, moon_earth_key}));
}

}  // namespace physics
}  // namespace principia
