// Test for link:../numerics/hermite3.ixx

import std;

import "gmock/gmock.h";
import "gtest/gtest.h";

import principia.geometry.frame;
import principia.geometry.instant;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.numerics.hermite3;
import principia.quantities.named_quantities;
import principia.quantities.numbers;  // 🧙 For π.
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.almost_equals;
import principia.testing_utilities.approximate_quantity;
import principia.testing_utilities.is_near;

namespace principia {
namespace numerics {

using ::testing::ElementsAre;
using ::testing::Eq;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::numerics::_elementary_functions;
using namespace principia::numerics::_hermite3;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_almost_equals;
using namespace principia::testing_utilities::_approximate_quantity;
using namespace principia::testing_utilities::_is_near;

class Hermite3Test : public ::testing::Test {
 protected:
  using World = Frame<struct WorldTag, Inertial>;

  Instant const t0_;
};

TEST_F(Hermite3Test, Precomputed) {
  Hermite3<Length, Instant> const h({t0_ + 1 * Second, t0_ + 2 * Second},
                                    {33 * Metre, 40 * Metre},
                                    {-5 * Metre / Second, 6 * Metre / Second});

  EXPECT_EQ(33 * Metre, h(t0_ + 1 * Second));
  EXPECT_EQ(33.109375 * Metre, h(t0_ + 1.25 * Second));
  EXPECT_EQ(35.125 * Metre, h(t0_ + 1.5 * Second));
  EXPECT_EQ(37.828125 * Metre, h(t0_ + 1.75 * Second));
  EXPECT_EQ(40 * Metre, h(t0_ + 2 * Second));

  EXPECT_EQ(-5 * Metre / Second, h.EvaluateDerivative(t0_ + 1 * Second));
  EXPECT_EQ(5.0625 * Metre / Second, h.EvaluateDerivative(t0_ + 1.25 * Second));
  EXPECT_EQ(10.25 * Metre / Second, h.EvaluateDerivative(t0_ + 1.5 * Second));
  EXPECT_EQ(10.5625 * Metre / Second,
            h.EvaluateDerivative(t0_ + 1.75 * Second));
  EXPECT_EQ(6 * Metre / Second, h.EvaluateDerivative(t0_ + 2 * Second));

  EXPECT_THAT(h.FindExtrema(),
              ElementsAre(t0_ + ((64.0 - Sqrt(430.0)) / 39.0) * Second));
}

TEST_F(Hermite3Test, Quadratic) {
  Hermite3<Length, Instant> const near_quadratic(
      {t0_ + 1 * Second, t0_ + 2 * Second},
      {0x1p-53 * Metre, 0 * Metre},
      {-1 * Metre / Second, 1 * Metre / Second});
  // These are the correctly-rounded extrema.
  EXPECT_THAT(
      near_quadratic.FindExtrema(),
      ElementsAre(t0_ + 1.5 * Second));
  Hermite3<Length, Instant> const quadratic(
      {t0_ + 1 * Second, t0_ + 2 * Second},
      {0 * Metre, 0 * Metre},
      {-1 * Metre / Second, 1 * Metre / Second});
  EXPECT_THAT(quadratic.FindExtrema(),
              ElementsAre(t0_ + 1.5 * Second));
}

TEST_F(Hermite3Test, Typed) {
  // Just here to check that the types work in the presence of affine spaces.
  Hermite3<Position<World>, Instant> const h(
      {t0_ + 1 * Second, t0_ + 2 * Second},
      {World::origin, World::origin},
      {World::unmoving, World::unmoving});

  EXPECT_EQ(World::origin, h(t0_ + 1.3 * Second));
  EXPECT_EQ(Velocity<World>(), h.EvaluateDerivative(t0_ + 1.7 * Second));
}

// A test that shows a poorly-conditioned case where the computed position at
// the end of the interpolation interval is different from the expected one.
// In particular, the computed position is negative at both ends.
TEST_F(Hermite3Test, Conditioning) {
  Hermite3<Length, Instant> const h(
      {t0_ + 19418861.806896236 * Second, t0_ + 19418869.842261545 * Second},
      {-2.1383610158805017e-12 * Metre, 0 * Metre},
      {2.3308208035605881e-12 * Metre / Second,
       -1.6875631840376598e-12 * Metre / Second});

  EXPECT_EQ(-2.1383610158805017e-12 * Metre,
            h(t0_ + 19418861.806896236 * Second));
  EXPECT_GT(0 * Metre, h(t0_ + 19418869.842261545 * Second));
  EXPECT_EQ(2.3308208035605881e-12 * Metre / Second,
            h.EvaluateDerivative(t0_ + 19418861.806896236 * Second));
}

TEST_F(Hermite3Test, LInfinityL₂NormMass) {
  const auto h = Hermite3<Mass, Instant>(
      /*arguments=*/{t0_, t0_ + 3 * Second},
      /*values=*/
      {0 * Kilogram, -5 * Kilogram},
      /*derivatives=*/
      {0 * Kilogram / Second, -1 * Kilogram / Second});
  // The expected value was computed with Mathematica.
  EXPECT_THAT(h.LInfinityL₂Norm(), AlmostEquals(5.0 * Kilogram, 0));
}

TEST_F(Hermite3Test, LInfinityL₂NormDisplacement) {
  const auto h = Hermite3<Displacement<World>, Instant>(
      /*arguments=*/{t0_, t0_ + 3 * Second},
      /*values=*/
      {Displacement<World>({0 * Metre, 0 * Metre, 0 * Metre}),
       Displacement<World>({4 * Metre, -5 * Metre, 6 * Metre})},
      /*derivatives=*/
      {Velocity<World>(
           {0 * Metre / Second, 0 * Metre / Second, 0 * Metre / Second}),
       Velocity<World>(
           {-10 * Metre / Second, 11 * Metre / Second, 12 * Metre / Second})});
  // The expected value was computed with Mathematica.
  EXPECT_THAT(h.LInfinityL₂Norm(),
              AlmostEquals((32.0 * Sqrt((89585829490348391.0 +
                                         94266519982393.0 * Sqrt(74917.0)) /
                                        3869.0)) /
                               14969161.0 * Metre,
                           2));
}

TEST_F(Hermite3Test, LInfinityL₁NormUpperBoundMass) {
  const auto h = Hermite3<Mass, Instant>(
      /*arguments=*/{t0_, t0_ + 3 * Second},
      /*values=*/
      {3 * Kilogram, -5 * Kilogram},
      /*derivatives=*/
      {2 * Kilogram / Second, -1 * Kilogram / Second});
  // The expected value was computed with Mathematica.
  EXPECT_THAT(h.LInfinityL₁NormUpperBound(),
              AlmostEquals((-325.0 + 166.0 * Sqrt(83.0)) / 361 * Kilogram,
                           1));
}

TEST_F(Hermite3Test, LInfinityL₁NormUpperBoundDisplacement) {
  const auto h = Hermite3<Displacement<World>, Instant>(
      /*arguments=*/{t0_, t0_ + 3 * Second},
      /*values=*/
      {Displacement<World>({1 * Metre, 2 * Metre, -3 * Metre}),
       Displacement<World>({4 * Metre, -5 * Metre, 6 * Metre})},
      /*derivatives=*/
      {Velocity<World>(
           {7 * Metre / Second, -8 * Metre / Second, -9 * Metre / Second}),
       Velocity<World>(
           {-10 * Metre / Second, 11 * Metre / Second, 12 * Metre / Second})});
  // The expected value was computed with Mathematica.
  EXPECT_THAT(h.LInfinityL₁NormUpperBound(),
              AlmostEquals((4.0 * (209533.0 + 42300.0 * Sqrt(47.0) +
                                   28037.0 * Sqrt(106.0))) /
                               119025.0 * Metre,
                           1));
}

TEST_F(Hermite3Test, OneDimensionalLInfinityL₂Error) {
  std::vector<std::pair<double, double>> samples;
  for (double i = 2; i < 10; i += 1) {
    samples.push_back({1 / i, Pow<4>(1 / i)});
  }
  const auto not_a_quartic =
      Hermite3<double, double>(/*arguments=*/{0, 1},
                               /*values=*/{0, 1},
                               /*derivatives=*/{0, 4});
  // `not_a_quartic` has a root at 1/2, where the error is maximal.
  EXPECT_THAT(not_a_quartic.LInfinityL₂Error(
      samples,
      /*get_argument=*/[](auto&& pair) -> auto&& { return pair.first; },
      /*get_value=*/[](auto&& pair) -> auto&& { return pair.second; }),
      Eq(1 / 16.0));

  EXPECT_TRUE(not_a_quartic.LInfinityL₂ErrorIsWithin(
      samples,
      /*get_argument=*/[](auto&& pair) -> auto&& { return pair.first; },
      /*get_value=*/[](auto&& pair) -> auto&& { return pair.second; },
      /*tolerance=*/0.1));
  EXPECT_FALSE(not_a_quartic.LInfinityL₂ErrorIsWithin(
      samples,
      /*get_argument=*/[](auto&& pair) -> auto&& { return pair.first; },
      /*get_value=*/[](auto&& pair) -> auto&& { return pair.second; },
      /*tolerance=*/0.05));
}

TEST_F(Hermite3Test, ThreeDimensionalLInfinityL₂Error) {
  std::vector<std::pair<Instant, Position<World>>> samples;
  Instant const tmax = t0_ + π / 2 * Second;
  AngularFrequency const ω = 1 * Radian / Second;
  for (Instant t = t0_; t <= tmax; t += 1 / 32.0 * Second) {
    samples.push_back(
        {t, World::origin + Displacement<World>({Cos(ω * (t - t0_)) * Metre,
                                                 Sin(ω * (t - t0_)) * Metre,
                                                 0 * Metre})});
  }
  const auto not_a_circle = Hermite3<Position<World>, Instant>(
      /*arguments=*/{t0_, tmax},
      /*values=*/
      {World::origin + Displacement<World>({1 * Metre, 0 * Metre, 0 * Metre}),
       World::origin + Displacement<World>({0 * Metre, 1 * Metre, 0 * Metre})},
      /*derivatives=*/
      {Velocity<World>(
           {0 * Metre / Second, 1 * Metre / Second, 0 * Metre / Second}),
       Velocity<World>(
           {-1 * Metre / Second, 0 * Metre / Second, 0 * Metre / Second})});
  EXPECT_THAT(
      not_a_circle.LInfinityL₂Error(
          samples,
          /*get_argument=*/[](auto&& pair) -> auto&& { return pair.first; },
          /*get_value=*/[](auto&& pair) -> auto&& { return pair.second; }),
      IsNear(1.5_(1) * Centi(Metre)));

  EXPECT_TRUE(not_a_circle.LInfinityL₂ErrorIsWithin(
      samples,
      /*get_argument=*/[](auto&& pair) -> auto&& { return pair.first; },
      /*get_value=*/[](auto&& pair) -> auto&& { return pair.second; },
      /*tolerance=*/2 * Centi(Metre)));
  EXPECT_FALSE(not_a_circle.LInfinityL₂ErrorIsWithin(
      samples,
      /*get_argument=*/[](auto&& pair) -> auto&& { return pair.first; },
      /*get_value=*/[](auto&& pair) -> auto&& { return pair.second; },
      /*tolerance=*/1 * Centi(Metre)));
}

}  // namespace numerics
}  // namespace principia
