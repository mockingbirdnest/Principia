// Test for link:../physics/barycentric_rotating_reference_frame.ixx

import std;

import "absl/hash/hash_testing.h";
import "gmock/gmock.h";
import "gtest/gtest.h";
import "serialization/geometry.pb.h";
import "serialization/physics.pb.h";
import "testing_utilities/matchers.hpp";  // 🧙 For EXPECT_OK.

import principia.astronomy.frames;
import principia.geometry.barycentre_calculator;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.space;
import principia.integrators.methods;
import principia.integrators.symplectic_runge_kutta_nyström_integrator;
import principia.numerics.elementary_functions;
import principia.physics.barycentric_rotating_reference_frame;
import principia.physics.degrees_of_freedom;
import principia.physics.ephemeris;
import principia.physics.massive_body;
import principia.physics.reference_frame_deserialization;
import principia.physics.reference_frame_key;
import principia.physics.rigid_reference_frame;
import principia.physics.solar_system;
import principia.quantities.named_quantities;
import principia.quantities.numbers;  // 🧙 For π.
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.almost_equals;
import principia.testing_utilities.numerics_matchers;

namespace principia {
namespace physics {

using ::testing::IsNull;
using ::testing::Lt;
using ::testing::Not;
using namespace principia::astronomy::_frames;
using namespace principia::geometry::_barycentre_calculator;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::integrators::_methods;
using namespace principia::integrators::_symplectic_runge_kutta_nyström_integrator;  // NOLINT
using namespace principia::numerics::_elementary_functions;
using namespace principia::physics::_barycentric_rotating_reference_frame;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_reference_frame_deserialization;
using namespace principia::physics::_reference_frame_key;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::physics::_solar_system;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_almost_equals;
using namespace principia::testing_utilities::_numerics_matchers;

namespace {

char constexpr big[] = "Big";
char constexpr small[] = "Small";

}  // namespace

class BarycentricRotatingReferenceFrameTest : public ::testing::Test {
 protected:
  // The rotating frame centred on the barycentre of the two bodies.
  using BigSmallFrame = Frame<serialization::Frame::TestTag,
                              Arbitrary,
                              Handedness::Right,
                              serialization::Frame::TEST>;

  BarycentricRotatingReferenceFrameTest()
      : period_(10 * π * Sqrt(5.0 / 7.0) * Second),
        solar_system_(SOLUTION_DIR / "astronomy" /
                          "test_gravity_model_two_bodies.proto.txt",
                      SOLUTION_DIR / "astronomy" /
                          "test_initial_state_two_bodies_circular.proto.txt"),
        t0_(solar_system_.epoch()),
        ephemeris_(solar_system_.MakeEphemeris(
            /*accuracy_parameters=*/{/*fitting_tolerance=*/1 * Milli(Metre),
                                     /*geopotential_tolerance=*/0x1p-24},
            Ephemeris<ICRS>::FixedStepParameters(
                SymplecticRungeKuttaNyströmIntegrator<
                    McLachlanAtela1992Order4Optimal,
                    Ephemeris<ICRS>::NewtonianMotionEquation>(),
                /*step=*/10 * Milli(Second)))),
        big_(solar_system_.massive_body(*ephemeris_, big)),
        big_initial_state_(solar_system_.degrees_of_freedom(big)),
        big_gravitational_parameter_(
            solar_system_.gravitational_parameter(big)),
        small_(solar_system_.massive_body(*ephemeris_, small)),
        small_initial_state_(solar_system_.degrees_of_freedom(small)),
        small_gravitational_parameter_(
            solar_system_.gravitational_parameter(small)),
        centre_of_mass_initial_state_(Barycentre(
            {big_initial_state_, small_initial_state_},
            {big_gravitational_parameter_, small_gravitational_parameter_})) {
    EXPECT_OK(ephemeris_->Prolong(t0_ + 2 * period_));
    big_small_frame_ = std::make_unique<
        BarycentricRotatingReferenceFrame<ICRS, BigSmallFrame>>(
        ephemeris_.get(), big_, small_);
  }

  Time const period_;
  SolarSystem<ICRS> solar_system_;
  Instant const t0_;
  std::unique_ptr<Ephemeris<ICRS>> const ephemeris_;
  MassiveBody const* const big_;
  DegreesOfFreedom<ICRS> const big_initial_state_;
  GravitationalParameter const big_gravitational_parameter_;
  MassiveBody const* const small_;
  DegreesOfFreedom<ICRS> const small_initial_state_;
  GravitationalParameter const small_gravitational_parameter_;
  DegreesOfFreedom<ICRS> const centre_of_mass_initial_state_;

  std::unique_ptr<BarycentricRotatingReferenceFrame<ICRS, BigSmallFrame>>
      big_small_frame_;
};


TEST_F(BarycentricRotatingReferenceFrameTest, ToBigSmallFrameAtTime) {
  int const steps = 100;

  for (Instant t = t0_; t < t0_ + 1 * period_; t += period_ / steps) {
    auto const to_big_small_frame_at_t = big_small_frame_->ToThisFrameAtTime(t);

    // Check that the centre of mass is at the origin and doesn't move.
    DegreesOfFreedom<BigSmallFrame> const centre_of_mass_in_big_small_at_t =
        to_big_small_frame_at_t(centre_of_mass_initial_state_);
    EXPECT_THAT(centre_of_mass_in_big_small_at_t.position(),
                AbsoluteErrorFrom(BigSmallFrame::origin,
                                  Lt(1.0e-11 * Metre)));
    EXPECT_THAT(centre_of_mass_in_big_small_at_t.velocity(),
                AbsoluteErrorFrom(BigSmallFrame::unmoving,
                                  Lt(1.1e-11 * Metre / Second)));

    // Check that the bodies don't move and are at the right locations.
    DegreesOfFreedom<ICRS> const big_in_inertial_frame_at_t =
        solar_system_.trajectory(*ephemeris_, big).EvaluateDegreesOfFreedom(t);
    DegreesOfFreedom<ICRS> const small_in_inertial_frame_at_t =
        solar_system_.trajectory(*ephemeris_, small)
            .EvaluateDegreesOfFreedom(t);

    DegreesOfFreedom<BigSmallFrame> const big_in_big_small_at_t =
        to_big_small_frame_at_t(big_in_inertial_frame_at_t);
    DegreesOfFreedom<BigSmallFrame> const small_in_big_small_at_t =
        to_big_small_frame_at_t(small_in_inertial_frame_at_t);
    EXPECT_THAT(big_in_big_small_at_t.position(),
                AbsoluteErrorFrom(Displacement<BigSmallFrame>({
                                  -10.0 / 7.0 * Kilo(Metre),
                                  0 * Kilo(Metre),
                                  0 * Kilo(Metre)}) + BigSmallFrame::origin,
                                  Lt(1.0e-6 * Metre)));
    EXPECT_THAT(big_in_big_small_at_t.velocity(),
                AbsoluteErrorFrom(BigSmallFrame::unmoving,
                                  Lt(1.0e-4 * Metre / Second)));
    EXPECT_THAT(small_in_big_small_at_t.position(),
                AbsoluteErrorFrom(Displacement<BigSmallFrame>({
                                  25.0 / 7.0 * Kilo(Metre),
                                  0 * Kilo(Metre),
                                  0 * Kilo(Metre)}) + BigSmallFrame::origin,
                                  Lt(1.0e-5 * Metre)));
    EXPECT_THAT(small_in_big_small_at_t.velocity(),
                AbsoluteErrorFrom(BigSmallFrame::unmoving,
                                  Lt(1.0e-4 * Metre / Second)));
  }
}

TEST_F(BarycentricRotatingReferenceFrameTest, Inverse) {
  int const steps = 100;
  for (Instant t = t0_; t < t0_ + 1 * period_; t += period_ / steps) {
    auto const from_big_small_frame_at_t =
        big_small_frame_->FromThisFrameAtTime(t);
    auto const to_big_small_frame_at_t = big_small_frame_->ToThisFrameAtTime(t);
    auto const small_initial_state_transformed_and_back =
        from_big_small_frame_at_t(to_big_small_frame_at_t(
            small_initial_state_));
    EXPECT_THAT(small_initial_state_transformed_and_back.position(),
                AbsoluteErrorFrom(small_initial_state_.position(),
                                  Lt(1.0e-11 * Metre)));
    EXPECT_THAT(small_initial_state_transformed_and_back.velocity(),
                AbsoluteErrorFrom(small_initial_state_.velocity(),
                                  Lt(1.0e-11 * Metre / Second)));
  }
}

TEST_F(BarycentricRotatingReferenceFrameTest, GeometricAcceleration) {
  Instant const t = t0_ + period_;
  DegreesOfFreedom<BigSmallFrame> const point_dof =
      {Displacement<BigSmallFrame>({10 * Metre, 20 * Metre, 30 * Metre}) +
           BigSmallFrame::origin,
       Velocity<BigSmallFrame>({3 * Metre / Second,
                                2 * Metre / Second,
                                1 * Metre / Second})};
  // We trust the functions to compute the values correctly, but this test
  // ensures that we don't get NaNs.
  EXPECT_THAT(big_small_frame_->GeometricAcceleration(t, point_dof),
              AlmostEquals(Vector<Acceleration, BigSmallFrame>({
                  -2.25461792868978819e3 * Metre / Pow<2>(Second),
                  -3.47432622325080658e1 * Metre / Pow<2>(Second),
                  -5.16651053897896801e1 * Metre / Pow<2>(Second)}), 0));
}

TEST_F(BarycentricRotatingReferenceFrameTest, Serialization) {
  serialization::ReferenceFrame message;
  big_small_frame_->WriteToMessage(&message);

  EXPECT_TRUE(message.HasExtension(
      serialization::BarycentricRotatingReferenceFrame::extension));
  auto const& extension = message.GetExtension(
      serialization::BarycentricRotatingReferenceFrame::extension);
  EXPECT_EQ(1, extension.primary().size());
  EXPECT_EQ(1, extension.secondary().size());
  EXPECT_EQ(0, extension.primary()[0]);
  EXPECT_EQ(1, extension.secondary()[0]);

  auto const read_big_small_frame =
      deserialization::ReadRigidReferenceFrameFromMessage<ICRS, BigSmallFrame>(
          message, ephemeris_.get());
  EXPECT_THAT(read_big_small_frame, Not(IsNull()));

  Instant const t = t0_ + period_;
  DegreesOfFreedom<BigSmallFrame> const point_dof =
      {Displacement<BigSmallFrame>({10 * Metre, 20 * Metre, 30 * Metre}) +
           BigSmallFrame::origin,
       Velocity<BigSmallFrame>({3 * Metre / Second,
                                2 * Metre / Second,
                                1 * Metre / Second})};
  EXPECT_EQ(big_small_frame_->GeometricAcceleration(t, point_dof),
            read_big_small_frame->GeometricAcceleration(t, point_dof));
}

TEST_F(BarycentricRotatingReferenceFrameTest, Key) {
  auto small_big_frame =
      std::make_unique<BarycentricRotatingReferenceFrame<ICRS, BigSmallFrame>>(
          ephemeris_.get(), small_, big_);
  EXPECT_EQ(*big_small_frame_, *big_small_frame_);
  EXPECT_NE(*small_big_frame, *big_small_frame_);

  ReferenceFrameKey<ICRS, BigSmallFrame> const big_small_frame_key(
      std::move(big_small_frame_));
  ReferenceFrameKey<ICRS, BigSmallFrame> const small_big_frame_key(
      std::move(small_big_frame));
  EXPECT_TRUE(absl::VerifyTypeImplementsAbslHashCorrectly(
      {big_small_frame_key, big_small_frame_key, small_big_frame_key}));
}

}  // namespace physics
}  // namespace principia
