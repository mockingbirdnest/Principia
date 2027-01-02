// Test for link:../physics/mechanical_system.ixx

import "gmock/gmock.h";
import "gtest/gtest.h";

import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.identity;
import principia.geometry.orthogonal_map;
import principia.geometry.r3x3_matrix;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.geometry.symmetric_bilinear_form;
import principia.numerics.elementary_functions;
import principia.physics.degrees_of_freedom;
import principia.physics.mechanical_system;
import principia.physics.rigid_motion;
import principia.physics.tensors;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.componentwise;

namespace principia {
namespace physics {

using ::testing::Eq;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_identity;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_r3x3_matrix;
using namespace principia::geometry::_space;
using namespace principia::geometry::_space_transformations;
using namespace principia::geometry::_symmetric_bilinear_form;
using namespace principia::numerics::_elementary_functions;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_mechanical_system;
using namespace principia::physics::_rigid_motion;
using namespace principia::physics::_tensors;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_componentwise;

class MechanicalSystemTest : public testing::Test{
 protected:
  using InertialFrame = Frame<struct InertialTag, Inertial>;
  using SystemFrame = Frame<struct SystemTag, NonRotating>;

  MechanicalSystem<InertialFrame, SystemFrame> system_;
};

TEST_F(MechanicalSystemTest, RigidTwoPointMasses) {
  // A rigid system of two point masses.
  constexpr Mass m1 = 1 * Kilogram;
  constexpr Mass m2 = 7 * Kilogram;
  constexpr Length r = 5 * Metre;
  constexpr Speed v = 3 * Metre / Second;

  using M1 = Frame<struct M1Tag>;
  RigidMotion<M1, InertialFrame> const m1_motion(
      RigidTransformation<M1, InertialFrame>(
          M1::origin,
          InertialFrame::origin,
          OrthogonalMap<M1, InertialFrame>::Identity()),
      InertialFrame::nonrotating,
      InertialFrame::unmoving);
  system_.AddRigidBody(m1_motion, m1, InertiaTensor<M1>{});

  using M2 = Frame<struct M2Tag>;
  RigidMotion<M2, InertialFrame> const m2_motion(
      RigidTransformation<M2, InertialFrame>(
          M2::origin,
          InertialFrame::origin +
              Displacement<InertialFrame>({r, 0 * Metre, 0 * Metre}),
          OrthogonalMap<M2, InertialFrame>::Identity()),
      InertialFrame::nonrotating,
      Velocity<InertialFrame>({0 * Metre / Second, v, 0 * Metre / Second}));
  system_.AddRigidBody(m2_motion, m2, InertiaTensor<M2>{});

  constexpr Mass μ = m1 * m2 / (m1 + m2);

  EXPECT_THAT(system_.mass(), Eq(m1 + m2));
  // TODO(egg): this would be useful in general.
  DegreesOfFreedom<InertialFrame> const unmoving_origin = {
      InertialFrame::origin, InertialFrame::unmoving};

  EXPECT_THAT(
      system_.LinearMotion()({SystemFrame::origin, SystemFrame::unmoving}) -
          unmoving_origin,
      Componentwise(
          Componentwise(7.0 * r / 8.0, 0 * Metre, 0 * Metre),
          Componentwise(
              0 * Metre / Second, 7.0 * v / 8.0, 0 * Metre / Second)));
  EXPECT_THAT(
      system_.AngularMomentum(),
      Componentwise(AngularMomentum{}, AngularMomentum{}, r * μ * v * Radian));
  EXPECT_THAT(system_.InertiaTensor().coordinates(),
              Eq(R3x3Matrix<MomentOfInertia>::DiagonalMatrix(
                  {{}, μ * Pow<2>(r), μ * Pow<2>(r)})));

  Mass const m = system_.mass();
  Vector<Momentum, InertialFrame> const p =
      m * system_.LinearMotion()({SystemFrame::origin, SystemFrame::unmoving})
              .velocity();
  Bivector<AngularMomentum, SystemFrame> const L = system_.AngularMomentum();
  Bivector<double, SystemFrame> const axis = Normalize(L);
  InertiaTensor<SystemFrame> const I = system_.InertiaTensor();
  // Compute the kinetic energy of the system in `InertialFrame` as the energy
  // of its linear motion plus that of its rotational motion, and compare that
  // with sum of the kinetic energies of the point masses.  Note that m1 is
  // stationary in `InertialFrame`.
  EXPECT_THAT(p.Norm²() / (2 * m) + (L / Radian).Norm²() / (2 * I(axis, axis)),
              Eq(0.5 * m2 * Pow<2>(v)));
}

TEST_F(MechanicalSystemTest, RigidTwoCubes) {
  // A rigid system of two lead cubes with three-metre-long sides, joined in a
  // cuboid 3 m × 3 m × 6 m.
  constexpr Mass cube_mass = 10 * Tonne;
  constexpr Length cube_side = 3 * Metre;
  using Cube = Frame<struct CubeTag>;
  InertiaTensor<Cube> const cube_inertia(
      R3x3Matrix<MomentOfInertia>::DiagonalMatrix(
          {cube_mass * Pow<2>(cube_side) / 6,
           cube_mass * Pow<2>(cube_side) / 6,
           cube_mass * Pow<2>(cube_side) / 6}));
  AngularVelocity<InertialFrame> const ω(
      {0 * Radian / Second, 0 * Radian / Second, 1 * Radian / Second});

  system_.AddRigidBody(RigidMotion<Cube, InertialFrame>(
                           RigidTransformation<Cube, InertialFrame>(
                               Cube::origin,
                               InertialFrame::origin +
                                   Displacement<InertialFrame>(
                                       {-cube_side / 2, 0 * Metre, 0 * Metre}),
                               OrthogonalMap<Cube, InertialFrame>::Identity()),
                           ω,
                           Velocity<InertialFrame>({0 * Metre / Second,
                                                    -cube_side / 2 / Second,
                                                    0 * Metre / Second})),
                       cube_mass,
                       cube_inertia);
  system_.AddRigidBody(RigidMotion<Cube, InertialFrame>(
                           RigidTransformation<Cube, InertialFrame>(
                               Cube::origin,
                               InertialFrame::origin +
                                   Displacement<InertialFrame>(
                                       {cube_side / 2, 0 * Metre, 0 * Metre}),
                               OrthogonalMap<Cube, InertialFrame>::Identity()),
                           ω,
                           Velocity<InertialFrame>({0 * Metre / Second,
                                                    cube_side / 2 / Second,
                                                    0 * Metre / Second})),
                       cube_mass,
                       cube_inertia);

  EXPECT_THAT(system_.mass(), Eq(2 * cube_mass));
  EXPECT_THAT(
      system_.InertiaTensor().coordinates(),
      Eq(R3x3Matrix<MomentOfInertia>::DiagonalMatrix(
          {2 * cube_mass * (2 * Pow<2>(cube_side)) / 12,
           2 * cube_mass * (Pow<2>(2 * cube_side) + Pow<2>(cube_side)) / 12,
           2 * cube_mass * (Pow<2>(2 * cube_side) + Pow<2>(cube_side)) / 12})));
  EXPECT_THAT(
      system_.AngularMomentum(),
      Eq(system_.InertiaTensor() * Identity<InertialFrame, SystemFrame>()(ω)));
}

TEST_F(MechanicalSystemTest, NonRigidTwoCubes) {
  // A system of two counter-rotating lead cubes.
  constexpr Mass cube_mass = 10 * Tonne;
  constexpr Length cube_side = 3 * Metre;
  using Cube = Frame<struct CubeTag>;
  InertiaTensor<Cube> const cube_inertia(
      R3x3Matrix<MomentOfInertia>::DiagonalMatrix(
          {cube_mass * Pow<2>(cube_side) / 6,
           cube_mass * Pow<2>(cube_side) / 6,
           cube_mass * Pow<2>(cube_side) / 6}));
  AngularVelocity<InertialFrame> const ω(
      {1 * Radian / Second, 0 * Radian / Second, 0 * Radian / Second});

  system_.AddRigidBody(RigidMotion<Cube, InertialFrame>(
                           RigidTransformation<Cube, InertialFrame>(
                               Cube::origin,
                               InertialFrame::origin +
                                   Displacement<InertialFrame>(
                                       {-cube_side / 2, 0 * Metre, 0 * Metre}),
                               OrthogonalMap<Cube, InertialFrame>::Identity()),
                           ω,
                           InertialFrame::unmoving),
                       cube_mass,
                       cube_inertia);
  system_.AddRigidBody(RigidMotion<Cube, InertialFrame>(
                           RigidTransformation<Cube, InertialFrame>(
                               Cube::origin,
                               InertialFrame::origin +
                                   Displacement<InertialFrame>(
                                       {cube_side / 2, 0 * Metre, 0 * Metre}),
                               OrthogonalMap<Cube, InertialFrame>::Identity()),
                           -ω,
                           InertialFrame::unmoving),
                       cube_mass,
                       cube_inertia);

  EXPECT_THAT(system_.mass(), Eq(2 * cube_mass));
  EXPECT_THAT(
      system_.InertiaTensor().coordinates(),
      Eq(R3x3Matrix<MomentOfInertia>::DiagonalMatrix(
          {2 * cube_mass * (2 * Pow<2>(cube_side)) / 12,
           2 * cube_mass * (Pow<2>(2 * cube_side) + Pow<2>(cube_side)) / 12,
           2 * cube_mass * (Pow<2>(2 * cube_side) + Pow<2>(cube_side)) / 12})));
  EXPECT_THAT(system_.AngularMomentum(),
              Eq(Bivector<AngularMomentum, SystemFrame>{}));
}

}  // namespace physics
}  // namespace principia
