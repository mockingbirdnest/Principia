// Test for link:../numerics/polynomial_in_monomial_basis.ixx

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/log/scoped_mock_log.h";
import "gmock/gmock.h";
import "gtest/gtest.h";
import "serialization/geometry.pb.h";
import "serialization/numerics.pb.h";
import "testing_utilities/check_well_formedness.hpp";  // 🧙 For PRINCIPIA_CHECK_ILL_FORMED.
import "testing_utilities/matchers.hpp";

import principia.base.algebra;
import principia.base.for_all_of;
import principia.base.multiprecision;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.space;
import principia.numerics.polynomial;
import principia.numerics.polynomial_deserialization;
import principia.numerics.polynomial_evaluators;
import principia.numerics.polynomial_in_monomial_basis;
import principia.quantities.constants;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.algebra;
import principia.testing_utilities.almost_equals;

#define PRINCIPIA_USE_IACA 0
#if PRINCIPIA_USE_IACA
import "intel/iacaMarks.h";
#endif

namespace principia {
namespace numerics {

using ::testing::Eq;
using ::testing::_;
using namespace principia::base::_algebra;
using namespace principia::base::_for_all_of;
using namespace principia::base::_multiprecision;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::numerics::_polynomial;
using namespace principia::numerics::_polynomial_deserialization;
using namespace principia::numerics::_polynomial_evaluators;
using namespace principia::numerics::_polynomial_in_monomial_basis;
using namespace principia::quantities::_constants;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_algebra;
using namespace principia::testing_utilities::_almost_equals;
using namespace principia::testing_utilities::_matchers;

class PolynomialInMonomialBasisTest : public ::testing::Test {
 public:
  using World = Frame<serialization::Frame::TestTag,
                      Inertial,
                      Handedness::Right,
                      serialization::Frame::TEST>;

  using P2V = PolynomialInMonomialBasis<Displacement<World>, Time, 2>;
  using P2A = PolynomialInMonomialBasis<Displacement<World>, Instant, 2>;
  using P2P = PolynomialInMonomialBasis<Position<World>, Instant, 2>;
  using P17 = PolynomialInMonomialBasis<Displacement<World>, Time, 17>;

 protected:
  PolynomialInMonomialBasisTest()
      : coefficients_({
            Displacement<World>({0 * Metre,
                                 0 * Metre,
                                 1 * Metre}),
            Velocity<World>({0 * Metre / Second,
                             1 * Metre / Second,
                             0 * Metre / Second}),
            Vector<Acceleration, World>({1 * Metre / Second / Second,
                                         0 * Metre / Second / Second,
                                         0 * Metre / Second / Second})}) {}

  P2V::Coefficients const coefficients_;
};

#if PRINCIPIA_USE_IACA
// A convenient skeleton for analysing code with IACA.
TEST_F(PolynomialInMonomialBasisTest, DISABLED_IACA) {
  constexpr int degree = 17;
  using E = EstrinEvaluator<Displacement<World>, Time, degree>;
  using P = PolynomialInMonomialBasis<Displacement<World>,
                                      Time,
                                      degree,
                                      EstrinEvaluator>;
  P::Coefficients const coefficients;

  auto iaca = [](P::Coefficients const& c, Time const& t) {
    IACA_VC64_START;
    auto const result = E::Evaluate(c, t);
    IACA_VC64_END;
    return result;
  };
  CHECK_EQ(iaca(coefficients, 2 * Second), iaca(coefficients, 2 * Second));
}
#endif

TEST_F(PolynomialInMonomialBasisTest, ℤⳆnℤOfX) {
  using P = PolynomialInMonomialBasis<IntegerModulo<2>,
                                      IntegerModulo<2>,
                                      /*degree=*/2,
                                      EstrinWithoutFMA>;
  P const p({1, 0, 1});
  EXPECT_THAT(p(0), Eq(IntegerModulo<2>(1)));
  EXPECT_THAT(p(1), Eq(IntegerModulo<2>(0)));
  using Q = PolynomialInMonomialBasis<IntegerModulo<2>,
                                      IntegerModulo<2>,
                                      /*degree=*/2,
                                      HornerWithoutFMA>;
  Q const q({0, 1, 1});
  EXPECT_THAT(q(0), Eq(IntegerModulo<2>(0)));
  EXPECT_THAT(q(1), Eq(IntegerModulo<2>(0)));
  using R = PolynomialInMonomialBasis<IntegerModulo<4>,
                                      IntegerModulo<4>,
                                      /*degree=*/2,
                                      EstrinWithoutFMA>;
  R const r({1, 2, 3});
  EXPECT_THAT(r(1), Eq(IntegerModulo<4>(2)));
}

// Check that coefficients can be accessed and have the right type.
TEST_F(PolynomialInMonomialBasisTest, Coefficients) {
  Displacement<World> const d = get<0>(coefficients_);
  Velocity<World> const v = get<1>(coefficients_);
  EXPECT_EQ(1 * Metre, d.coordinates().z);
  EXPECT_EQ(1 * Metre / Second, v.coordinates().y);
}

// Check that a polynomial can be constructed and evaluated.
TEST_F(PolynomialInMonomialBasisTest, Evaluate2V) {
  P2V const p(coefficients_);
  EXPECT_EQ(2, p.degree());
  Displacement<World> const d = p(0.5 * Second);
  Velocity<World> const v = p.EvaluateDerivative(0.5 * Second);
  EXPECT_THAT(d, AlmostEquals(Displacement<World>({0.25 * Metre,
                                                   0.5 * Metre,
                                                   1 * Metre}), 0));
  EXPECT_THAT(v, AlmostEquals(Velocity<World>({1 * Metre / Second,
                                               1 * Metre / Second,
                                               0 * Metre / Second}), 0));
  Displacement<World> d2;
  Velocity<World> v2;
  p.EvaluateWithDerivative(0.5 * Second, d2, v2);
  EXPECT_THAT(d2, AlmostEquals(d, 0));
  EXPECT_THAT(v2, AlmostEquals(v, 0));
}

// Check that a polynomial can be for an affine argument.
TEST_F(PolynomialInMonomialBasisTest, Evaluate2A) {
  Instant const t0 = Instant() + 0.3 * Second;
  P2A const p(coefficients_, t0);
  EXPECT_EQ(2, p.degree());
  Displacement<World> const d = p(t0 + 0.5 * Second);
  Velocity<World> const v = p.EvaluateDerivative(t0 + 0.5 * Second);
  EXPECT_THAT(d, AlmostEquals(Displacement<World>({0.25 * Metre,
                                                   0.5 * Metre,
                                                   1 * Metre}), 0));
  EXPECT_THAT(v, AlmostEquals(Velocity<World>({1 * Metre / Second,
                                               1 * Metre / Second,
                                               0 * Metre / Second}), 0));
  Displacement<World> d2;
  Velocity<World> v2;
  p.EvaluateWithDerivative(t0 + 0.5 * Second, d2, v2);
  EXPECT_THAT(d2, AlmostEquals(d, 0));
  EXPECT_THAT(v2, AlmostEquals(v, 0));

  // This compiles.
  p.Primitive();
}

// Check that a polynomial can return an affine value.
TEST_F(PolynomialInMonomialBasisTest, Evaluate2P) {
  Instant const t0 = Instant() + 0.3 * Second;
  P2P const p({World::origin + get<0>(coefficients_),
               get<1>(coefficients_),
               get<2>(coefficients_)},
              t0);
  EXPECT_EQ(2, p.degree());
  Position<World> const d = p(t0 + 0.5 * Second);
  Velocity<World> const v = p.EvaluateDerivative(t0 + 0.5 * Second);
  EXPECT_THAT(d, AlmostEquals(World::origin + Displacement<World>({0.25 * Metre,
                                                                   0.5 * Metre,
                                                                   1 * Metre}),
                              0));
  EXPECT_THAT(v, AlmostEquals(Velocity<World>({1 * Metre / Second,
                                               1 * Metre / Second,
                                               0 * Metre / Second}), 0));
  Position<World> d2;
  Velocity<World> v2;
  p.EvaluateWithDerivative(t0 + 0.5 * Second, d2, v2);
  EXPECT_THAT(d2, AlmostEquals(d, 0));
  EXPECT_THAT(v2, AlmostEquals(v, 0));
}

// Check that addition and subtraction are available for affine-valued
// polynomials.
TEST_F(PolynomialInMonomialBasisTest, Addition2P) {
  Instant const t0 = Instant() + 0.3 * Second;
  P2P const p1({World::origin + get<0>(coefficients_),
               get<1>(coefficients_),
               get<2>(coefficients_)},
              t0);
  P2P const p2 = p1;
  P2A const p3 = p2 - p1;
  P2P const p4 = p1 + p3;
  P2P const p5 = p3 + p1;
}

PRINCIPIA_CHECK_WELL_FORMED(
    p.Primitive(),
    with_variable<PolynomialInMonomialBasisTest::P2A> p);
PRINCIPIA_CHECK_ILL_FORMED(p.Primitive(),
                           with_variable<PolynomialInMonomialBasisTest::P2P> p);

// Check that a polynomial of high order may be declared.
TEST_F(PolynomialInMonomialBasisTest, Evaluate17) {
  P17::Coefficients const coefficients;
  P17 const p(coefficients);
  EXPECT_EQ(17, p.degree());
  Displacement<World> const d = p(0.5 * Second);
  EXPECT_THAT(d, AlmostEquals(Displacement<World>({0 * Metre,
                                                   0 * Metre,
                                                   0 * Metre}), 0));
}

// Check that a conversion to increase the degree works.
TEST_F(PolynomialInMonomialBasisTest, Conversion) {
  P2V const p2v(coefficients_);
  P17 const p17 = P17(p2v);
  Displacement<World> const d = p17(0.5 * Second);
  Velocity<World> const v = p17.EvaluateDerivative(0.5 * Second);
  EXPECT_THAT(d, AlmostEquals(Displacement<World>({0.25 * Metre,
                                                   0.5 * Metre,
                                                   1 * Metre}), 0));
  EXPECT_THAT(v, AlmostEquals(Velocity<World>({1 * Metre / Second,
                                               1 * Metre / Second,
                                               0 * Metre / Second}), 0));
  Displacement<World> d2;
  Velocity<World> v2;
  p17.EvaluateWithDerivative(0.5 * Second, d2, v2);
  EXPECT_THAT(d2, AlmostEquals(d, 0));
  EXPECT_THAT(v2, AlmostEquals(v, 0));
}

TEST_F(PolynomialInMonomialBasisTest, VectorSpace) {
  static_assert(real_vector_space<P2V>);
  static_assert(vector_space<PolynomialInMonomialBasis<IntegerModulo<2>,
                                                       IntegerModulo<2>,
                                                       /*degree=*/2,
                                                       EstrinWithoutFMA>,
                             IntegerModulo<2>>);
  static_assert(module<PolynomialInMonomialBasis<IntegerModulo<4>,
                                                 IntegerModulo<4>,
                                                 /*degree=*/2,
                                                 EstrinWithoutFMA>,
                       IntegerModulo<4>>);
  P2V const p2v(coefficients_);
  {
    auto const p = p2v + p2v;
    auto const actual = p(0 * Second);
    auto const expected =
        Displacement<World>({0 * Metre, 0 * Metre, 2 * Metre});
    EXPECT_THAT(actual, AlmostEquals(expected, 0));
  }
  {
    auto const p = p2v - p2v;
    auto const actual = p(0 * Second);
    auto const expected =
        Displacement<World>({0 * Metre, 0 * Metre, 0 * Metre});
    EXPECT_THAT(actual, AlmostEquals(expected, 0));
  }
  {
    auto const p = 3.0 * Joule * p2v;
    auto const actual = p(0 * Second);
    auto const expected = Vector<Product<Energy, Length>, World>(
                  {0 * Joule * Metre, 0 * Joule * Metre, 3 * Joule * Metre});
    EXPECT_THAT(actual, AlmostEquals(expected, 0));
  }
  {
    auto const p = p2v * (3.0 * Joule);
    auto const actual = p(0 * Second);
    auto const expected = Vector<Product<Length, Energy>, World>(
                  {0 * Joule * Metre, 0 * Joule * Metre, 3 * Joule * Metre});
    EXPECT_THAT(actual, AlmostEquals(expected, 0));
  }
  {
    auto const p = p2v / (4.0 * Joule);
    auto const actual = p(0 * Second);
    auto const expected = Vector<Quotient<Length, Energy>, World>(
                  {0 * Metre / Joule, 0 * Metre / Joule, 0.25 * Metre / Joule});
    EXPECT_THAT(actual, AlmostEquals(expected, 0));
  }
}

TEST_F(PolynomialInMonomialBasisTest, Ring) {
  // Since multiplication changes the degree, the degree-specific type is not
  // actually a ring.
  static_assert(!ring<PolynomialInMonomialBasis<double, double, 3>>);
  static_assert(!ring<PolynomialInMonomialBasis<IntegerModulo<4>,
                                                IntegerModulo<4>,
                                                3,
                                                EstrinWithoutFMA>>);
  // It is a homogeneous ring (the ring of polynomials is a graded ring).
  static_assert(homogeneous_ring<PolynomialInMonomialBasis<Current, Time, 3>>);
  static_assert(homogeneous_ring<PolynomialInMonomialBasis<double, double, 3>>);
  static_assert(homogeneous_ring<PolynomialInMonomialBasis<IntegerModulo<4>,
                                                           IntegerModulo<4>,
                                                           3,
                                                           EstrinWithoutFMA>>);
  // See, e.g., [AM69, p. 32] (exercise 6): for an A-module M, M[x] is an A[x]
  // module.
  static_assert(homogeneous_module<
                PolynomialInMonomialBasis<Displacement<World>, double, 2>,
                PolynomialInMonomialBasis<double, double, 3>>);
  using P2 = PolynomialInMonomialBasis<Temperature, Time, 2>;
  using P3 = PolynomialInMonomialBasis<Current, Time, 3>;
  P2 const p2({1 * Kelvin, 3 * Kelvin / Second, -8 * Kelvin / Second / Second});
  P3 const p3({2 * Ampere,
               -4 * Ampere / Second,
               3 * Ampere / Second / Second,
               1 * Ampere / Second / Second / Second});
  auto const p = p2 * p3;
  {
    auto const actual = p(0 * Second);
    EXPECT_THAT(actual, AlmostEquals(2 * Ampere * Kelvin, 0));
  }
  {
    auto const actual = p(1 * Second);
    EXPECT_THAT(actual, AlmostEquals(-8 * Ampere * Kelvin, 0));
  }
  {
    auto const actual = p(-1 * Second);
    EXPECT_THAT(actual, AlmostEquals(-80 * Ampere * Kelvin, 0));
  }
  {
    auto const actual = p(2 * Second);
    EXPECT_THAT(actual, AlmostEquals(-350 * Ampere * Kelvin, 0));
  }
  {
    auto const actual = p(-2 * Second);
    EXPECT_THAT(actual, AlmostEquals(-518 * Ampere * Kelvin, 0));
  }
}

TEST_F(PolynomialInMonomialBasisTest, Affine) {
  using P1A = PolynomialInMonomialBasis<Instant, Time, 1>;
  using P1V = PolynomialInMonomialBasis<Time, Time, 1>;

  P1A const p1a({Instant() + 1 * Second, 1});
  P1V const p1v({2 * Second, 1});
  {
    P1A const p = p1v + Instant();
    EXPECT_THAT(p(3 * Second), AlmostEquals(Instant() + 5 * Second, 0));
  }
  {
    P1A const p =  Instant() + p1v;
    EXPECT_THAT(p(3 * Second), AlmostEquals(Instant() + 5 * Second, 0));
  }
  {
    P1V const p = p1a - Instant();
    EXPECT_THAT(p(3 * Second), AlmostEquals(4 * Second, 0));
  }
  {
    P1V const p = Instant() - p1a;
    EXPECT_THAT(p(3 * Second), AlmostEquals(-4 * Second, 0));
  }
}

TEST_F(PolynomialInMonomialBasisTest, Monoid) {
  using P1A = PolynomialInMonomialBasis<Current, Temperature, 1>;
  using P2A = PolynomialInMonomialBasis<Temperature, Instant, 2>;
  using P2V = PolynomialInMonomialBasis<Temperature, Time, 2>;
  using P3 = PolynomialInMonomialBasis<Current, Temperature, 3>;
  Instant const t0;
  P1A const p1a({2 * Ampere,
                 -4 * Ampere / Kelvin}, 3 * Kelvin);
  P2A const p2a({1 * Kelvin,
                 3 * Kelvin / Second,
                 -8 * Kelvin / Second / Second}, t0 + 4 * Second);
  P2V const p2v({1 * Kelvin,
                 3 * Kelvin / Second,
                 -8 * Kelvin / Second / Second});
  P3 const p3({2 * Ampere,
               -4 * Ampere / Kelvin,
               3 * Ampere / Kelvin / Kelvin,
               1 * Ampere / Kelvin / Kelvin / Kelvin});
  auto const pa = Compose(p3, p2a);
  auto const pv = Compose(p3, p2v);
  {
    auto const actual_a = pa(t0 + 0 * Second);
    auto const actual_v = pv(0 * Second);
    EXPECT_THAT(actual_a, AlmostEquals(-2'627'098 * Ampere, 0));
    EXPECT_THAT(actual_v, AlmostEquals(2 * Ampere, 0));
  }
  {
    auto const actual_a = pa(t0 + 1 * Second);
    auto const actual_v = pv(1 * Second);
    EXPECT_THAT(actual_a, AlmostEquals(-492'478 * Ampere, 0));
    EXPECT_THAT(actual_v, AlmostEquals(2 * Ampere, 0));
  }
  {
    auto const actual_a = pa(t0 - 1 * Second);
    auto const actual_v = pv(-1 * Second);
    EXPECT_THAT(actual_a, AlmostEquals(-9'662'098 * Ampere, 0));
    EXPECT_THAT(actual_v, AlmostEquals(-658 * Ampere, 0));
  }
  {
    auto const actual_a = pa(t0 + 2 * Second);
    auto const actual_v = pv(2 * Second);
    EXPECT_THAT(actual_a, AlmostEquals(-46'396 * Ampere, 0));
    EXPECT_THAT(actual_v, AlmostEquals(-13648 * Ampere, 0));
  }
  {
    auto const actual_a = pa(t0 - 2 * Second);
    auto const actual_v = pv(-2 * Second);
    EXPECT_THAT(actual_a, AlmostEquals(-28'092'328 * Ampere, 0));
    EXPECT_THAT(actual_v, AlmostEquals(-46396 * Ampere, 0));
  }
  {
    auto const actual = Compose(p1a, p2a)(t0 + 1 * Second);
    EXPECT_THAT(actual, AlmostEquals(334 * Ampere, 0));
  }
}

TEST_F(PolynomialInMonomialBasisTest, AffineAcrossDegrees) {
  using P1 = PolynomialInMonomialBasis<Time, Temperature, 1>;
  using P3 = PolynomialInMonomialBasis<Time, Temperature, 3>;
  using P1A = PolynomialInMonomialBasis<Instant, Temperature, 1>;
  using P3A = PolynomialInMonomialBasis<Instant, Temperature, 3>;
  P1 const p1({2 * Second, -4 * Second / Kelvin});
  P3 const p3({2 * Second,
               -4 * Second / Kelvin,
               3 * Second / Kelvin / Kelvin,
               1 * Second / Kelvin / Kelvin / Kelvin});
  Instant const t0;
  P1A const p1a = p1 + t0;
  P3A const p3a = p3 + t0;
  std::tuple left_operands{p1a, p1a, p1, p1, p3a, p3a, p3, p3};
  std::tuple right_operands{p3a, p3, p3a, p3, p1a, p1, p1a, p1};
  for_all_of(left_operands, right_operands)
      .loop([](auto l, auto r) {
        using L = decltype(l)::Value;
        using R = decltype(r)::Value;
        if constexpr (!(std::same_as<L, Instant> &&
                        std::same_as<R, Instant>)) {
          auto const l_plus_r = l + r;
          EXPECT_THAT(l_plus_r(1 * Kelvin),
                      AlmostEquals(l(1 * Kelvin) + r(1 * Kelvin), 0));
        }
        if constexpr (!(std::same_as<L, Time> &&
                        std::same_as<R, Instant>)) {
          auto const l_minus_r = l - r;
          EXPECT_THAT(l_minus_r(1 * Kelvin),
                      AlmostEquals(l(1 * Kelvin) - r(1 * Kelvin), 0));
        }
      });
}

TEST_F(PolynomialInMonomialBasisTest, PointwiseInnerProduct) {
  P2V::Coefficients const coefficients({
      Displacement<World>({0 * Metre,
                           2 * Metre,
                           3 * Metre}),
      Velocity<World>({-1 * Metre / Second,
                       1 * Metre / Second,
                       0 * Metre / Second}),
      Vector<Acceleration, World>({1 * Metre / Second / Second,
                                   1 * Metre / Second / Second,
                                   -2 * Metre / Second / Second})});
  P2V const p2va(coefficients_);
  P2V const p2vb(coefficients);

  auto const p = PointwiseInnerProduct(p2va, p2vb);
  {
    auto const actual = p(0 * Second);
    EXPECT_THAT(actual, AlmostEquals(3 * Metre * Metre, 0));
  }
  {
    auto const actual = p(1 * Second);
    EXPECT_THAT(actual, AlmostEquals(5 * Metre * Metre, 0));
  }
  {
    auto const actual = p(-1 * Second);
    EXPECT_THAT(actual, AlmostEquals(1 * Metre * Metre, 0));
  }
  {
    auto const actual = p(2 * Second);
    EXPECT_THAT(actual, AlmostEquals(19 * Metre * Metre, 0));
  }
  {
    auto const actual = p(-2 * Second);
    EXPECT_THAT(actual, AlmostEquals(11 * Metre * Metre, 0));
  }
}

TEST_F(PolynomialInMonomialBasisTest, AtOrigin) {
  Instant const t0 = Instant() + 3 * Second;
  P2A const p(coefficients_, t0);
  P2A const q = p.AtOrigin(Instant() - 2 * Second);
  for (Instant t = Instant() - 10 * Second;
       t < Instant() + 10 * Second;
       t += 0.3 * Second) {
    EXPECT_THAT(q(t), AlmostEquals(p(t), 0, 942));
  }
}

TEST_F(PolynomialInMonomialBasisTest, Derivative) {
  using P2 = PolynomialInMonomialBasis<Temperature, Time, 2>;
  using P3 = PolynomialInMonomialBasis<Current, Time, 3>;
  P2 const p2({1 * Kelvin, 3 * Kelvin / Second, -8 * Kelvin / Second / Second});
  P3 const p3({2 * Ampere,
               -4 * Ampere / Second,
               3 * Ampere / Second / Second,
               1 * Ampere / Second / Second / Second});

  EXPECT_EQ(3 * Kelvin / Second,
            p2.Derivative<1>()(0 * Second));
  EXPECT_EQ(-16 * Kelvin / Second / Second,
            p2.Derivative<2>()(0 * Second));

  EXPECT_EQ(-4 * Ampere / Second,
            p3.Derivative<1>()(0 * Second));
  EXPECT_EQ(6 * Ampere / Second / Second,
            p3.Derivative<2>()(0 * Second));
  EXPECT_EQ(6 * Ampere / Second / Second / Second,
            p3.Derivative<3>()(0 * Second));
}

TEST_F(PolynomialInMonomialBasisTest, PrimitiveIntegrate) {
  using P2 = PolynomialInMonomialBasis<Temperature, Time, 2>;
  P2 const p2({1 * Kelvin, 3 * Kelvin / Second, -8 * Kelvin / Second / Second});

  EXPECT_THAT(p2.Primitive()(0 * Second),
              AlmostEquals(0 * Kelvin * Second, 0));
  EXPECT_THAT(p2.Primitive()(1 * Second),
              AlmostEquals(-1.0 / 6.0 * Kelvin * Second, 5));
  EXPECT_THAT(p2.Primitive()(-1 * Second),
              AlmostEquals(19.0 / 6.0 * Kelvin * Second, 1));
  EXPECT_THAT(p2.Primitive()(2 * Second),
              AlmostEquals(-40.0 / 3.0 * Kelvin * Second, 1));

  EXPECT_THAT(p2.Integrate(-1 * Second, 2 * Second),
              AlmostEquals(-99.0 / 6.0 * Kelvin * Second, 3));
}

TEST_F(PolynomialInMonomialBasisTest, EvaluateConstant) {
  PolynomialInMonomialBasis<Entropy, Time, 0, Horner> const horner_boltzmann(
      {BoltzmannConstant});
  PolynomialInMonomialBasis<Entropy, Time, 0, Estrin> const estrin_boltzmann(
      {BoltzmannConstant});
  EXPECT_THAT(horner_boltzmann(1729 * Second), Eq(BoltzmannConstant));
  EXPECT_THAT(estrin_boltzmann(1729 * Second), Eq(BoltzmannConstant));
  EXPECT_THAT(horner_boltzmann.EvaluateDerivative(1729 * Second),
              Eq(0 * Watt / Kelvin));
  EXPECT_THAT(estrin_boltzmann.EvaluateDerivative(1729 * Second),
              Eq(0 * Watt / Kelvin));
}

TEST_F(PolynomialInMonomialBasisTest, EvaluateLinear) {
  PolynomialInMonomialBasis<Length, Time, 1, Horner> const
      horner_light({0 * Metre, SpeedOfLight});
  PolynomialInMonomialBasis<Length, Time, 1, Estrin> const
      estrin_light({0 * Metre, SpeedOfLight});
  constexpr Length light_second = Second * SpeedOfLight;
  EXPECT_THAT(horner_light(1729 * Second), Eq(1729 * light_second));
  EXPECT_THAT(estrin_light(1729 * Second), Eq(1729 * light_second));
  EXPECT_THAT(horner_light.EvaluateDerivative(1729 * Second), Eq(SpeedOfLight));
  EXPECT_THAT(estrin_light.EvaluateDerivative(1729 * Second), Eq(SpeedOfLight));
}

// Check that polynomials may be used with Boost multiprecision types.
TEST_F(PolynomialInMonomialBasisTest, Boost) {
  using P2i = PolynomialInMonomialBasis<cpp_int, cpp_int, 2, EstrinWithoutFMA>;
  P2i const p2i({1, 3, -8});
  EXPECT_EQ(p2i(3), -62);

  using P2r = PolynomialInMonomialBasis<cpp_rational,
                                        cpp_rational,
                                        2,
                                        EstrinWithoutFMA>;
  P2r const p2r({1, 3, -8});
  EXPECT_EQ(p2r(cpp_rational(1, 3)), cpp_rational(10, 9));
}

// Check that polynomials may be serialized.
TEST_F(PolynomialInMonomialBasisTest, Serialization) {
  {
    P2V const p2v(coefficients_);
    serialization::Polynomial message;
    p2v.WriteToMessage(&message);
    EXPECT_EQ(2, message.degree());
    EXPECT_TRUE(message.HasExtension(
        serialization::PolynomialInMonomialBasis::extension));
    auto const& extension = message.GetExtension(
        serialization::PolynomialInMonomialBasis::extension);
    EXPECT_EQ(3, extension.coefficient_size());
    for (auto const& coefficient : extension.coefficient()) {
      EXPECT_TRUE(coefficient.has_multivector());
    }
    EXPECT_TRUE(extension.has_quantity());

    auto const polynomial_read =
        deserialization::ReadPolynomialFromMessage<Displacement<World>, Time>(
            message);
    EXPECT_EQ(2, polynomial_read->degree());
    EXPECT_THAT(
        (*polynomial_read)(0.5 * Second),
        AlmostEquals(
            Displacement<World>({0.25 * Metre, 0.5 * Metre, 1 * Metre}), 0));
    serialization::Polynomial message2;
    polynomial_read->WriteToMessage(&message2);
    EXPECT_THAT(message2, EqualsProto(message));
  }
  {
    P2A const p2a(coefficients_, Instant());
    serialization::Polynomial message;
    p2a.WriteToMessage(&message);
    EXPECT_EQ(2, message.degree());
    EXPECT_TRUE(message.HasExtension(
        serialization::PolynomialInMonomialBasis::extension));
    auto const& extension = message.GetExtension(
        serialization::PolynomialInMonomialBasis::extension);
    EXPECT_EQ(3, extension.coefficient_size());
    for (auto const& coefficient : extension.coefficient()) {
      EXPECT_TRUE(coefficient.has_multivector());
    }
    EXPECT_TRUE(extension.has_point());
    EXPECT_TRUE(extension.point().has_scalar());

    // Simulate a pre-Καραθεοδωρή compatibility read.
    serialization::Polynomial compatibility_message = message;
    compatibility_message
        .MutableExtension(serialization::PolynomialInMonomialBasis::extension)
        ->clear_evaluator();
    auto const polynomial_read = deserialization::
        ReadPolynomialFromMessage<Displacement<World>, Instant, Horner>(
            compatibility_message);
    EXPECT_EQ(2, polynomial_read->degree());
    *polynomial_read = dynamic_cast<
        PolynomialInMonomialBasis<Displacement<World>, Instant, 2, Horner>&>(
        *polynomial_read);
    EXPECT_THAT(
        (*polynomial_read)(Instant() + 0.5 * Second),
        AlmostEquals(
            Displacement<World>({0.25 * Metre, 0.5 * Metre, 1 * Metre}), 0));
    serialization::Polynomial message2;
    polynomial_read->WriteToMessage(&message2);
    EXPECT_THAT(message2, EqualsProto(message));
  }
  {
    P17::Coefficients const coefficients;
    P17 const p17(coefficients);
    serialization::Polynomial message;
    p17.WriteToMessage(&message);
    EXPECT_EQ(17, message.degree());
    EXPECT_TRUE(message.HasExtension(
        serialization::PolynomialInMonomialBasis::extension));
    auto const& extension = message.GetExtension(
        serialization::PolynomialInMonomialBasis::extension);
    EXPECT_EQ(18, extension.coefficient_size());
    for (auto const& coefficient : extension.coefficient()) {
      EXPECT_TRUE(coefficient.has_multivector());
    }
    EXPECT_TRUE(extension.has_quantity());
    EXPECT_TRUE(extension.has_evaluator());
    EXPECT_EQ(serialization::PolynomialInMonomialBasis::Evaluator::ESTRIN,
              extension.evaluator().kind());

    auto const polynomial_read =
        deserialization::ReadPolynomialFromMessage<Displacement<World>, Time>(
            message);
    EXPECT_EQ(17, polynomial_read->degree());
    *polynomial_read = dynamic_cast<
        PolynomialInMonomialBasis<Displacement<World>, Time, 17, Estrin>&>(
        *polynomial_read);
    EXPECT_THAT((*polynomial_read)(0.5 * Second),
                AlmostEquals(
                    Displacement<World>({0 * Metre, 0 * Metre, 0 * Metre}), 0));
    serialization::Polynomial message2;
    polynomial_read->WriteToMessage(&message2);
    EXPECT_THAT(message2, EqualsProto(message));
  }
}

TEST_F(PolynomialInMonomialBasisTest, Output) {
  P2V const p2v(coefficients_);
  P2A const p2a(coefficients_, Instant());
  P17::Coefficients const coefficients;
  P17 const p17(coefficients);
  {
    absl::ScopedMockLog log;
    EXPECT_CALL(
        log,
        Log(absl::LogSeverity::kError,
            _,
            "{+0.00000000000000000e+00 m, +0.00000000000000000e+00 m, "
            "+1.00000000000000000e+00 m}"
            " + {+0.00000000000000000e+00 m s^-1,"
            " +1.00000000000000000e+00 m s^-1, +0.00000000000000000e+00 "
            "m s^-1}"
            " * (T - +0.00000000000000000e+00 s)"
            " + {+1.00000000000000000e+00 m s^-2,"
            " +0.00000000000000000e+00 m s^-2, +0.00000000000000000e+00 "
            "m s^-2}"
            " * (T - +0.00000000000000000e+00 s)^2"));
    log.StartCapturingLogs();
    LOG(ERROR) << p2v;
  }
  {
    absl::ScopedMockLog log;
    EXPECT_CALL(
        log,
        Log(absl::LogSeverity::kError,
            _,
            "{+0.00000000000000000e+00 m, +0.00000000000000000e+00 m, "
            "+1.00000000000000000e+00 m}"
            " + {+0.00000000000000000e+00 m s^-1,"
            " +1.00000000000000000e+00 m s^-1, +0.00000000000000000e+00 m s^-1}"
            " * (T - J2000+0.00000000000000000e+00 s (TT))"
            " + {+1.00000000000000000e+00 m s^-2,"
            " +0.00000000000000000e+00 m s^-2, +0.00000000000000000e+00 m s^-2}"
            " * (T - J2000+0.00000000000000000e+00 s (TT))^2"));
    log.StartCapturingLogs();
    LOG(ERROR) << p2a;
  }
  {
    absl::ScopedMockLog log;
    EXPECT_CALL(log,
                Log(absl::LogSeverity::kError,
                    _,
                    "{+0.00000000000000000e+00 m, "
                    "+0.00000000000000000e+00 m, "
                    "+0.00000000000000000e+00 m}"));
    log.StartCapturingLogs();
    LOG(ERROR) << p17;
  }
}

}  // namespace numerics
}  // namespace principia

#undef PRINCIPIA_USE_IACA
