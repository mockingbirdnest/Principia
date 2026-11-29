// Test for link:physics/body_surface_frame_field.ixx

import std;

import "gmock/gmock.h";
import "gtest/gtest.h";

import principia.astronomy.epoch;
import principia.astronomy.frames;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.physics.body_surface_frame_field;
import principia.physics.massive_body;
import principia.physics.mock_continuous_trajectory;
import principia.physics.mock_ephemeris;
import principia.physics.rotating_body;
import principia.quantities.numbers;  // 🧙 For π.
import principia.quantities.si;
import principia.testing_utilities.almost_equals;
import principia.testing_utilities.vanishes_before;

namespace principia {
namespace physics {

using ::testing::Return;
using ::testing::_;
using namespace principia::astronomy::_epoch;
using namespace principia::astronomy::_frames;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space;
using namespace principia::numerics::_elementary_functions;
using namespace principia::physics::_body_surface_frame_field;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_mock_continuous_trajectory;
using namespace principia::physics::_mock_ephemeris;
using namespace principia::physics::_rotating_body;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_almost_equals;
using namespace principia::testing_utilities::_vanishes_before;

class BodySurfaceFrameFieldTest : public ::testing::Test {
 protected:
  using TestFrame = Frame<struct TestFrameTag>;

  BodySurfaceFrameFieldTest()
      : body_(MassiveBody::Parameters(1 * Kilogram),
              RotatingBody<ICRS>::Parameters(
                  /*mean_radius=*/1 * Metre,
                  /*reference_angle=*/0 * Radian,
                  /*reference_instant=*/J2000,
                  /*angular_frequency=*/10 * Radian / Second,
                  /*right_ascension_of_pole=*/π / 4 * Radian,
                  /*declination_of_pole=*/π / 4 * Radian)) {
    // The polar axis is {1/2, 1/2, 1/Sqrt[2]}.
    EXPECT_CALL(ephemeris_, trajectory(_)).WillOnce(Return(&trajectory_));
    EXPECT_CALL(trajectory_, EvaluatePosition(J2000))
        .WillOnce(Return(ICRS::origin));
    field_ = std::make_unique<BodySurfaceFrameField<ICRS, TestFrame>>(
        ephemeris_, J2000, &body_);
  }

  MockEphemeris<ICRS> const ephemeris_;
  RotatingBody<ICRS> const body_;
  MockContinuousTrajectory<ICRS> trajectory_;
  std::unique_ptr<BodySurfaceFrameField<ICRS, TestFrame>> field_;
};

TEST_F(BodySurfaceFrameFieldTest, FromThisFrame) {
  Displacement<ICRS> const displacement({2 * Metre, 3 * Metre, 4 * Metre});
  Rotation<TestFrame, ICRS> const rotation =
      field_->FromThisFrame(ICRS::origin + displacement);
  {
    auto const actual = rotation(Vector<double, TestFrame>({1, 0, 0}));
    auto const expected =
        Vector<double, ICRS>({Sqrt((4531 + 1624 * Sqrt(2)) / 8149),
                              -2 * Sqrt((419 - 116 * Sqrt(2)) / 8149),
                              -Sqrt(((2 * (971 - 580 * Sqrt(2))) / 8149))});
    EXPECT_THAT(actual, AlmostEquals(expected, 9, 43));
    EXPECT_THAT(InnerProduct(actual, displacement),
                VanishesBefore(displacement.Norm(), 2, 11));
  }
  {
    auto const actual = rotation(Vector<double, TestFrame>({0, 1, 0}));
    auto const expected =
        Vector<double, ICRS>({-Sqrt((86 - 56 * Sqrt(2)) / 281),
                              -2 * Sqrt(2 * (17 + 2 * Sqrt(2)) / 281),
                              Sqrt((59 + 40 * Sqrt(2)) / 281)});
    EXPECT_THAT(actual, AlmostEquals(expected, 10, 74));
    EXPECT_THAT(InnerProduct(actual, displacement),
                VanishesBefore(displacement.Norm(), 0, 17));
    EXPECT_THAT(InnerProduct(actual, body_.polar_axis()),
                VanishesBefore(1, 0, 25));
  }
  {
    auto const actual = rotation(Vector<double, TestFrame>({0, 0, 1}));
    auto const expected =
        Vector<double, ICRS>({-2 / Sqrt(29), -3 / Sqrt(29), -4 / Sqrt(29)});
    EXPECT_THAT(actual, AlmostEquals(expected, 7, 76));
  }
}

}  // namespace physics
}  // namespace principia
