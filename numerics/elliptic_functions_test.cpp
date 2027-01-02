// Test for link:../numerics/elliptic_functions.ixx

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "gmock/gmock.h";
import "gtest/gtest.h";

import principia.numerics.elliptic_functions;
import principia.numerics.elliptic_integrals;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.almost_equals;
import principia.testing_utilities.approximate_quantity;
import principia.testing_utilities.is_near;
import principia.testing_utilities.numerics;
import principia.testing_utilities.numerics_matchers;
import principia.testing_utilities.serialization;

namespace principia {
namespace numerics {

using ::testing::Le;
using ::testing::Lt;
using namespace principia::numerics::_elliptic_functions;
using namespace principia::numerics::_elliptic_integrals;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_almost_equals;
using namespace principia::testing_utilities::_approximate_quantity;
using namespace principia::testing_utilities::_is_near;
using namespace principia::testing_utilities::_numerics;
using namespace principia::testing_utilities::_numerics_matchers;
using namespace principia::testing_utilities::_serialization;

class EllipticFunctionsTest : public ::testing::Test {};

// The test values found in Fukushima's xgscd.txt file.
TEST_F(EllipticFunctionsTest, Xgscd) {
  auto const xgscd_expected =
      ReadFromTabulatedData(SOLUTION_DIR / "numerics" / "xgscd.proto.txt");
  double Δmc;
  double mc;
  double m;
  double s;
  double c;
  double d;
  Angle u;
  Angle du;
  int const jend = 10;
  int const iend = 8;
  Δmc = 1.0 / static_cast<double>(jend);
  std::printf("%10s%10s%25s%25s%25s\n", "m", "u", "s", "c", "d");
  int expected_index = 0;
  for (int j = 1; j <= jend; ++j) {
    mc = static_cast<double>(j) * Δmc;
    m = 1.0 - mc;
    du = EllipticK(mc) / static_cast<double>(iend);
    for (int i = 0; i <= iend * 8; ++i) {
      u = du * static_cast<double>(i);
      JacobiSNCNDN(u, mc, s, c, d);
      std::printf(
          "%10.5f%10.5f%25.15e%25.15e%25.15e\n", m, u / Radian, s, c, d);

      auto const& expected_entry = xgscd_expected.entry(expected_index);
      auto const expected_argument_m = expected_entry.argument(0);
      auto const expected_argument_u = expected_entry.argument(1) * Radian;
      auto const expected_value_s = expected_entry.value(0);
      auto const expected_value_c = expected_entry.value(1);
      auto const expected_value_d = expected_entry.value(2);
      EXPECT_THAT(m, AlmostEquals(expected_argument_m, 0, 2));
      EXPECT_THAT(RelativeError(expected_argument_u, u), Lt(3e-5));
      EXPECT_THAT(s, AlmostEquals(expected_value_s, 0, 2));
      EXPECT_THAT(c, AlmostEquals(expected_value_c, 0, 3));
      EXPECT_THAT(d, AlmostEquals(expected_value_d, 0, 1));
      ++expected_index;
    }
    std::printf("\n");
  }
}

TEST_F(EllipticFunctionsTest, Mathematica) {
  auto const elliptic_functions_expected = ReadFromTabulatedData(
      SOLUTION_DIR / "numerics" / "elliptic_functions.proto.txt");

  for (auto const& entry : elliptic_functions_expected.entry()) {
    Angle const argument_u = entry.argument(0) * Radian;
    double const argument_m = entry.argument(1);
    double const expected_value_s = entry.value(0);
    double const expected_value_c = entry.value(1);
    double const expected_value_d = entry.value(2);
    Angle const expected_value_a = entry.value(3) * Radian;

    double actual_value_s;
    double actual_value_c;
    double actual_value_d;
    JacobiSNCNDN(argument_u,
                 1.0 - argument_m,
                 actual_value_s,
                 actual_value_c,
                 actual_value_d);

    Angle const actual_value_a = JacobiAmplitude(argument_u, 1.0 - argument_m);

    // TODO(phl): The errors are uncomfortably large here.  Figure out what's
    // happening.
    EXPECT_THAT(actual_value_s, AlmostEquals(expected_value_s, 0, 12507))
        << argument_u << " " << argument_m;
    EXPECT_THAT(actual_value_c, AlmostEquals(expected_value_c, 0, 7648))
        << argument_u << " " << argument_m;
    EXPECT_THAT(actual_value_d, AlmostEquals(expected_value_d, 0, 85))
        << argument_u << " " << argument_m;

    EXPECT_THAT(actual_value_a, AlmostEquals(expected_value_a, 0, 22074))
        << argument_u << " " << argument_m;
  }
}

TEST_F(EllipticFunctionsTest, LargeArgumentReduction) {
  Angle const u = -20171088911.704613 * Radian;
  double const mc = 0.99998808836160413;

  double actual_value_s;
  double actual_value_c;
  double actual_value_d;
  JacobiSNCNDN(u, mc, actual_value_s, actual_value_c, actual_value_d);

  EXPECT_THAT(actual_value_s,
              RelativeErrorFrom(0.9981213878030822832, IsNear(3.7e-7_(1))));
  EXPECT_THAT(actual_value_c,
              RelativeErrorFrom(-0.0612674074043371423, IsNear(9.8e-5_(1))));
  EXPECT_THAT(actual_value_d,
              RelativeErrorFrom(0.9999940665195289649, IsNear(4.4e-12_(1))));
}

#if !defined(_DEBUG)
TEST_F(EllipticFunctionsTest, Monotonicity) {
  for (double const mc : {0.01, 0.1, 0.5}) {
    Angle const k = EllipticK(mc);
    for (int i = -5; i <= 5; ++i) {
      Angle const u = i * k;
      Angle const am = JacobiAmplitude(u, mc);
      LOG(ERROR) << "Testing around " << u << " and mc = " << mc
                 << " starting with am = " << am << " (i = " << i << ")";
      Angle u₊ = u;
      Angle u₋ = u;
      Angle previous_am₊ = am;
      Angle previous_am₋ = am;
      for (int j = 0; j < 10'000; ++j) {
        u₊ = std::nextafter(u₊ / Radian,
                            std::numeric_limits<double>::infinity()) * Radian;
        u₋ = std::nextafter(u₋ / Radian,
                            -std::numeric_limits<double>::infinity()) * Radian;
        Angle const am₊ = JacobiAmplitude(u₊, mc);
        Angle const am₋ = JacobiAmplitude(u₋, mc);
        ASSERT_THAT(previous_am₊, Le(am₊)) << u₊ << " " << mc << " " << j;
        ASSERT_THAT(am₋, Le(previous_am₋)) << u₋ << " " << mc << " " << j;
        previous_am₋ = am₋;
        previous_am₊ = am₊;
      }
    }
  }
}
#endif

}  // namespace numerics
}  // namespace principia
