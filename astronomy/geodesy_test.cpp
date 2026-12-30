import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/status/status.h";
import "gmock/gmock.h";
import "gtest/gtest.h";
import "testing_utilities/matchers.hpp";  // 🧙 For EXPECT_OK.

import principia.astronomy.frames;
import principia.astronomy.standard_product_3;
import principia.base.bundle;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.integrators.embedded_explicit_runge_kutta_nyström_integrator;
import principia.integrators.methods;
import principia.integrators.symmetric_linear_multistep_integrator;
import principia.physics.body_surface_reference_frame;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory;
import principia.physics.ephemeris;
import principia.physics.kepler_orbit;
import principia.physics.massless_body;
import principia.physics.oblate_body;
import principia.physics.solar_system;
import principia.quantities.si;
import principia.testing_utilities.approximate_quantity;
import principia.testing_utilities.is_near;
import principia.testing_utilities.numerics_matchers;

namespace principia {
namespace astronomy {

using ::testing::AnyOf;
using ::testing::Eq;
using namespace principia::astronomy::_frames;
using namespace principia::astronomy::_standard_product_3;
using namespace principia::base::_bundle;
using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::integrators::_embedded_explicit_runge_kutta_nyström_integrator;  // NOLINT
using namespace principia::integrators::_methods;
using namespace principia::integrators::_symmetric_linear_multistep_integrator;
using namespace principia::physics::_body_surface_reference_frame;
using namespace principia::physics::_continuous_trajectory;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_kepler_orbit;
using namespace principia::physics::_massless_body;
using namespace principia::physics::_oblate_body;
using namespace principia::physics::_solar_system;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_approximate_quantity;
using namespace principia::testing_utilities::_is_near;
using namespace principia::testing_utilities::_numerics_matchers;

class GeodesyTest : public ::testing::Test {
 protected:
  GeodesyTest()
      : solar_system_2010_(
            SOLUTION_DIR / "astronomy" / "sol_gravity_model.proto.txt",
            SOLUTION_DIR / "astronomy" /
                "sol_initial_state_jd_2455200_500000000.proto.txt"),
        ephemeris_(solar_system_2010_.MakeEphemeris(
            /*accuracy_parameters=*/{/*fitting_tolerance=*/5 * Milli(Metre),
                                     /*geopotential_tolerance=*/0x1p-24},
            Ephemeris<ICRS>::FixedStepParameters(
                SymmetricLinearMultistepIntegrator<
                    QuinlanTremaine1990Order12,
                    Ephemeris<ICRS>::NewtonianMotionEquation>(),
                /*step=*/10 * Minute))),
        earth_(dynamic_cast_not_null<OblateBody<ICRS> const*>(
            solar_system_2010_.massive_body(*ephemeris_, "Earth"))),
        earth_trajectory_(*ephemeris_->trajectory(earth_)),
        itrs_(ephemeris_.get(), earth_) {}

  SolarSystem<ICRS> const solar_system_2010_;
  not_null<std::unique_ptr<Ephemeris<ICRS>>> const ephemeris_;
  not_null<OblateBody<ICRS> const*> const earth_;
  ContinuousTrajectory<ICRS> const& earth_trajectory_;
  // NOTE(egg): using the WGCCRE 2009 elements instead of the proper ERA as
  // defined by the IERS induces the following errors between 2000 and 2020:
  // - a systematic error of 2.8 arcminutes;
  // - a systematic drift of 2.6 milliarcseconds per year;
  // - short-period errors at the milliarcsecond level;
  BodySurfaceReferenceFrame<ICRS, ITRS> itrs_;
};

#if !defined(_DEBUG)

TEST_F(GeodesyTest, DISABLED_LAGEOS2) {
  MasslessBody const lageos2;

  StandardProduct3 const initial_ilrsa(SOLUTION_DIR / "astronomy" /
                                           "standard_product_3" /
                                           "ilrsa.orb.lageos2.160319.v35.sp3",
                                       StandardProduct3::Dialect::ILRSA);
  StandardProduct3 const initial_ilrsb(SOLUTION_DIR / "astronomy" /
                                           "standard_product_3" /
                                           "ilrsb.orb.lageos2.160319.v35.sp3",
                                       StandardProduct3::Dialect::ILRSB);
  StandardProduct3 const final_ilrsa(SOLUTION_DIR / "astronomy" /
                                         "standard_product_3" /
                                         "ilrsa.orb.lageos2.180804.v70.sp3",
                                     StandardProduct3::Dialect::ILRSA);

  StandardProduct3::SatelliteIdentifier const lageos2_id{
      StandardProduct3::SatelliteGroup::General, 52};

  CHECK_EQ(initial_ilrsa.orbit(lageos2_id).front()->front().time,
           initial_ilrsb.orbit(lageos2_id).front()->front().time);

  Instant const initial_time =
      initial_ilrsa.orbit(lageos2_id).front()->front().time;
  DegreesOfFreedom<ITRS> const initial_dof_ilrsa =
      initial_ilrsa.orbit(lageos2_id).front()->front().degrees_of_freedom;

  DegreesOfFreedom<ITRS> const initial_dof_ilrsb =
      initial_ilrsb.orbit(lageos2_id).front()->front().degrees_of_freedom;

  Instant const final_time =
      final_ilrsa.orbit(lageos2_id).front()->front().time;
  DegreesOfFreedom<ITRS> const expected_final_dof =
      final_ilrsa.orbit(lageos2_id).front()->front().degrees_of_freedom;

  EXPECT_OK(ephemeris_->Prolong(final_time));

  DiscreteTrajectory<ICRS> primary_lageos2_trajectory;
  EXPECT_OK(primary_lageos2_trajectory.Append(
      initial_time,
      itrs_.FromThisFrameAtTime(initial_time)(initial_dof_ilrsa)));
  DiscreteTrajectory<ICRS> secondary_lageos2_trajectory;
  EXPECT_OK(secondary_lageos2_trajectory.Append(
      initial_time,
      itrs_.FromThisFrameAtTime(initial_time)(initial_dof_ilrsb)));
  auto flow_lageos2 =
      [this, final_time](
          DiscreteTrajectory<ICRS>& lageos2_trajectory) -> absl::Status {
        return ephemeris_->FlowWithAdaptiveStep(
            &lageos2_trajectory,
            Ephemeris<ICRS>::NoIntrinsicAcceleration,
            final_time,
            Ephemeris<ICRS>::AdaptiveStepParameters(
                EmbeddedExplicitRungeKuttaNyströmIntegrator<
                    DormandالمكاوىPrince1986RKN434FM,
                    Ephemeris<ICRS>::NewtonianMotionEquation>(),
                std::numeric_limits<std::int64_t>::max(),
                /*length_integration_tolerance=*/1 * Milli(Metre),
                /*speed_integration_tolerance=*/1 * Milli(Metre) / Second));
  };
  Bundle bundle;
  bundle.Add([&flow_lageos2, &primary_lageos2_trajectory]() {
    return flow_lageos2(primary_lageos2_trajectory);
  });
  bundle.Add([&flow_lageos2, &secondary_lageos2_trajectory]() {
    return flow_lageos2(secondary_lageos2_trajectory);
  });
  EXPECT_OK(bundle.Join());
  EXPECT_THAT(primary_lageos2_trajectory.back().time, Eq(final_time));
  EXPECT_THAT(secondary_lageos2_trajectory.back().time, Eq(final_time));

  auto const primary_actual_final_dof = itrs_.ToThisFrameAtTime(final_time)(
      primary_lageos2_trajectory.back().degrees_of_freedom);
  auto const secondary_actual_final_dof = itrs_.ToThisFrameAtTime(final_time)(
      secondary_lageos2_trajectory.back().degrees_of_freedom);

  // Absolute error in position.
  EXPECT_THAT(primary_actual_final_dof.position(),
              AbsoluteErrorFrom(expected_final_dof.position(),
                                IsNear(191_(1) * Kilo(Metre))));
  // Angular error at the geocentre.
  EXPECT_THAT(AngleBetween(primary_actual_final_dof.position() - ITRS::origin,
                           expected_final_dof.position() - ITRS::origin),
              IsNear(53_(1) * ArcMinute));
  // Radial error at the geocentre.
  EXPECT_THAT(
      (primary_actual_final_dof.position() - ITRS::origin).Norm(),
      AbsoluteErrorFrom((expected_final_dof.position() - ITRS::origin).Norm(),
                        IsNear(0.89_(1) * Kilo(Metre))));

  // Errors in orbital elements.
  KeplerianElements<ICRS> const expected_elements =
      KeplerOrbit<ICRS>(
          *earth_,
          lageos2,
          itrs_.FromThisFrameAtTime(final_time)(expected_final_dof) -
              earth_trajectory_.EvaluateDegreesOfFreedom(final_time),
          final_time).elements_at_epoch();
  KeplerianElements<ICRS> const actual_elements =
      KeplerOrbit<ICRS>(
          *earth_,
          lageos2,
          itrs_.FromThisFrameAtTime(final_time)(primary_actual_final_dof) -
              earth_trajectory_.EvaluateDegreesOfFreedom(final_time),
          final_time).elements_at_epoch();

  EXPECT_THAT(*actual_elements.periapsis_distance,
              AbsoluteErrorFrom(*expected_elements.periapsis_distance,
                                IsNear(42_(1) * Metre)));
  EXPECT_THAT(*actual_elements.apoapsis_distance,
              AbsoluteErrorFrom(*expected_elements.apoapsis_distance,
                                IsNear(9.5_(1) * Metre)));
  EXPECT_THAT(actual_elements.longitude_of_ascending_node,
              AbsoluteErrorFrom(expected_elements.longitude_of_ascending_node,
                                IsNear(17_(1) * ArcSecond)));
  EXPECT_THAT(actual_elements.inclination,
              AbsoluteErrorFrom(expected_elements.inclination,
                                IsNear(1.1_(1) * ArcSecond)));
  EXPECT_THAT(*actual_elements.argument_of_periapsis,
              AbsoluteErrorFrom(*expected_elements.argument_of_periapsis,
                                IsNear(217_(1) * ArcSecond)));
  EXPECT_THAT(*actual_elements.mean_anomaly,
              AbsoluteErrorFrom(*expected_elements.mean_anomaly,
                                IsNear(58_(1) * ArcMinute)));

  // Error arising from uncertainty in the initial state, estimated as the
  // difference between the primary and secondary ILRS products.
  // Absolute error in position.
  EXPECT_THAT(secondary_actual_final_dof.position(),
              AbsoluteErrorFrom(primary_actual_final_dof.position(),
                                AnyOf(IsNear(283_(1) * Metre))));  // Windows.
  // Angular error at the geocentre.
  EXPECT_THAT(AngleBetween(secondary_actual_final_dof.position() - ITRS::origin,
                           primary_actual_final_dof.position() - ITRS::origin),
              AnyOf(IsNear(4.7_(1) * ArcSecond)));  // Windows.
  // Radial error at the geocentre.
  EXPECT_THAT((secondary_actual_final_dof.position() - ITRS::origin).Norm(),
              AbsoluteErrorFrom(
                  (primary_actual_final_dof.position() - ITRS::origin).Norm(),
                  AnyOf(IsNear(115_(1) * Centi(Metre)))));  // Windows.
}

#endif

}  // namespace astronomy
}  // namespace principia
