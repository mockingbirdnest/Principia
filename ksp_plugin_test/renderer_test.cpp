// Test for link:ksp_plugin/renderer.ixx

import std;

import "gmock/gmock.h";
import "gtest/gtest.h";

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.renderer;
import principia.ksp_plugin_test.mock_celestial;
import principia.ksp_plugin_test.mock_vessel;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory;
import principia.physics.discrete_trajectory_view;
import principia.physics.mock_continuous_trajectory;
import principia.physics.mock_ephemeris;
import principia.physics.mock_rigid_reference_frame;
import principia.physics.rigid_motion;
import principia.quantities.si;
import principia.testing_utilities.almost_equals;
import principia.testing_utilities.componentwise;
import principia.testing_utilities.discrete_trajectory_factories;

namespace principia {
namespace ksp_plugin {

using ::testing::Ref;
using ::testing::Return;
using ::testing::_;
using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space;
using namespace principia::geometry::_space_transformations;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_renderer;
using namespace principia::ksp_plugin_test::_mock_celestial;
using namespace principia::ksp_plugin_test::_mock_vessel;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_discrete_trajectory_view;
using namespace principia::physics::_mock_continuous_trajectory;
using namespace principia::physics::_mock_ephemeris;
using namespace principia::physics::_mock_rigid_reference_frame;
using namespace principia::physics::_rigid_motion;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_almost_equals;
using namespace principia::testing_utilities::_componentwise;
using namespace principia::testing_utilities::_discrete_trajectory_factories;

class RendererTest : public ::testing::Test {
 protected:
  RendererTest()
      : renderer_(&celestial_,
                  std::make_unique<
                      MockRigidReferenceFrame<Barycentric, Navigation>>()),
        reference_frame_(renderer_.GetPlottingFrame()) {}

  Instant const t0_;
  MockCelestial const celestial_;
  Renderer renderer_;
  not_null<MockRigidReferenceFrame<Barycentric, Navigation> const*> const
      reference_frame_;
};

TEST_F(RendererTest, TargetVessel) {
  MockEphemeris<Barycentric> ephemeris;
  MockContinuousTrajectory<Barycentric> celestial_trajectory;
  EXPECT_CALL(ephemeris, trajectory(_))
      .WillRepeatedly(Return(&celestial_trajectory));

  MockVessel vessel;
  DiscreteTrajectory<Barycentric> vessel_trajectory;
  AppendTrajectoryTimeline(
      NewLinearTrajectoryTimeline(/*v=*/Barycentric::unmoving,
                                  /*Δt=*/1 * Second,
                                  /*t1=*/t0_,
                                  /*t2=*/t0_ + 1 * Second),
      /*to=*/vessel_trajectory);

  EXPECT_CALL(vessel, prediction())
      .WillRepeatedly(Return(vessel_trajectory.segments().begin()));

  renderer_.SetTargetVessel(&vessel, &celestial_, &ephemeris);
  EXPECT_TRUE(renderer_.HasTargetVessel());
  EXPECT_THAT(renderer_.GetTargetVessel(), Ref(vessel));
  MockVessel other_vessel;
  renderer_.ClearTargetVesselIf(&other_vessel);
  EXPECT_THAT(renderer_.GetTargetVessel(), Ref(vessel));
  renderer_.ClearTargetVesselIf(&vessel);
  EXPECT_FALSE(renderer_.HasTargetVessel());
  renderer_.SetTargetVessel(&vessel, &celestial_, &ephemeris);
  renderer_.ClearTargetVessel();
  EXPECT_FALSE(renderer_.HasTargetVessel());
}

TEST_F(RendererTest, RenderBarycentricTrajectoryInPlottingWithoutTargetVessel) {
  auto const vx = 6 * Metre / Second;
  auto const vy = 5 * Metre / Second;
  auto const vz = 4 * Metre / Second;
  Velocity<Barycentric> const v({vx, vy, vz});
  DiscreteTrajectory<Barycentric> trajectory_to_render;
  AppendTrajectoryTimeline(
      NewLinearTrajectoryTimeline(v,
                                  /*Δt=*/1 * Second,
                                  /*t1=*/t0_,
                                  /*t2=*/t0_ + 10 * Second),
      /*to=*/trajectory_to_render);

  RigidMotion<Barycentric, Navigation> const rigid_motion(
      RigidTransformation<Barycentric, Navigation>::Identity(),
      Barycentric::nonrotating,
      Barycentric::unmoving);
  for (Instant t = t0_; t < t0_ + 10 * Second; t += 1 * Second) {
    EXPECT_CALL(*reference_frame_, ToThisFrameAtTime(t))
        .WillOnce(Return(rigid_motion));
  }
  EXPECT_CALL(*reference_frame_, t_min()).WillRepeatedly(Return(t0_));
  EXPECT_CALL(*reference_frame_, t_max())
      .WillRepeatedly(Return(t0_ + 9 * Second));

  auto const rendered_trajectory =
      renderer_.RenderBarycentricTrajectoryInPlotting(
          DiscreteTrajectoryView(&trajectory_to_render));

  EXPECT_EQ(10, rendered_trajectory.size());
  int index = 0;
  for (auto const& [time, degrees_of_freedom] : rendered_trajectory) {
    EXPECT_EQ(t0_ + index * Second, time);
    EXPECT_THAT(degrees_of_freedom,
                Componentwise(
                    AlmostEquals(Navigation::origin + Displacement<Navigation>(
                                                          {vx * (time - t0_),
                                                           vy * (time - t0_),
                                                           vz * (time - t0_)}),
                                 0),
                    AlmostEquals(Velocity<Navigation>({vx, vy, vz}), 0)));
    ++index;
  }
}

TEST_F(RendererTest, RenderBarycentricTrajectoryInPlottingWithTargetVessel) {
  MockEphemeris<Barycentric> ephemeris;
  MockContinuousTrajectory<Barycentric> celestial_trajectory;
  EXPECT_CALL(ephemeris, trajectory(_))
      .WillRepeatedly(Return(&celestial_trajectory));
  EXPECT_CALL(ephemeris, t_min()).WillRepeatedly(Return(t0_));
  EXPECT_CALL(ephemeris, t_max()).WillRepeatedly(Return(t0_ + 10 * Second));

  DiscreteTrajectory<Barycentric> trajectory_to_render;
  AppendTrajectoryTimeline(
      NewLinearTrajectoryTimeline(
          /*v=*/Velocity<Barycentric>(
              {6 * Metre / Second, 5 * Metre / Second, 4 * Metre / Second}),
          /*Δt=*/1 * Second,
          /*t1=*/t0_,
          /*t2=*/t0_ + 10 * Second),
      /*to=*/trajectory_to_render);

  // The prediction is shorter than the `trajectory_to_render`.
  MockVessel vessel;
  DiscreteTrajectory<Barycentric> vessel_trajectory;
  AppendTrajectoryTimeline(
      NewLinearTrajectoryTimeline(
          DegreesOfFreedom<Barycentric>(
              Barycentric::origin,
              Velocity<Barycentric>({1 * Metre / Second,
                                     2 * Metre / Second,
                                     3 * Metre / Second})),
          /*Δt=*/1 * Second,
          /*t0=*/t0_,
          /*t1=*/t0_ + 3 * Second,
          /*t2=*/t0_ + 8 * Second),
      /*to=*/vessel_trajectory);
  EXPECT_CALL(vessel, prediction())
      .WillRepeatedly(Return(vessel_trajectory.segments().begin()));

  for (Instant t = t0_ + 3 * Second; t < t0_ + 8 * Second; t += 1 * Second) {
    EXPECT_CALL(celestial_trajectory, EvaluateDegreesOfFreedom(t))
        .WillOnce(Return(DegreesOfFreedom<Barycentric>(
            Barycentric::origin + Displacement<Barycentric>(
                                      {300 * Metre, 200 * Metre, 100 * Metre}),
            Barycentric::unmoving)));
  }

  renderer_.SetTargetVessel(&vessel, &celestial_, &ephemeris);
  auto const rendered_trajectory =
      renderer_.RenderBarycentricTrajectoryInPlotting(
          DiscreteTrajectoryView(&trajectory_to_render));

  EXPECT_EQ(5, rendered_trajectory.size());
  int index = 3;
  for (auto const& [time, degrees_of_freedom] : rendered_trajectory) {
    EXPECT_EQ(t0_ + index * Second, time);
    // The degrees of freedom are computed using a real dynamic frame, not a
    // mock.  No point in re-doing the computation here, we just check that the
    // numbers are reasonable.
    EXPECT_LT((degrees_of_freedom.position() - Navigation::origin).Norm(),
              42 * Metre);
    EXPECT_LT(degrees_of_freedom.velocity().Norm(), 6 * Metre / Second);
    ++index;
  }
}

TEST_F(RendererTest, Serialization) {
  serialization::Renderer message;
  EXPECT_CALL(*reference_frame_, WriteToMessage(_));
  renderer_.WriteToMessage(&message);
  EXPECT_TRUE(message.has_plotting_frame());
}

}  // namespace ksp_plugin
}  // namespace principia
