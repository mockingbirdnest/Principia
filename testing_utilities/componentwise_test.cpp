// Test for link:../testing_utilities/componentwise.ixx

import std;

import "gmock/gmock.h";
import "gtest/gtest.h";

import principia.geometry.direct_sum;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.r3_element;
import principia.geometry.rp2_point;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.almost_equals;
import principia.testing_utilities.approximate_quantity;
import principia.testing_utilities.componentwise;
import principia.testing_utilities.is_near;
import principia.testing_utilities.numerics_matchers;
import principia.testing_utilities.vanishes_before;

namespace principia {
namespace testing_utilities {

using ::testing::AllOf;
using ::testing::Eq;
using ::testing::Gt;
using ::testing::Lt;
using ::testing::Matcher;
using ::testing::Not;
using ::testing::_;
using namespace principia::geometry::_direct_sum;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_r3_element;
using namespace principia::geometry::_rp2_point;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_almost_equals;
using namespace principia::testing_utilities::_approximate_quantity;
using namespace principia::testing_utilities::_componentwise;
using namespace principia::testing_utilities::_is_near;
using namespace principia::testing_utilities::_numerics_matchers;
using namespace principia::testing_utilities::_vanishes_before;

using World = Frame<struct WorldTag>;

class ComponentwiseTest : public testing::Test {};

TEST_F(ComponentwiseTest, R3Element) {
  R3Element<double> const r(1.0 + 1.0e-12, 1.0e-10, 3.5);
  EXPECT_THAT(r, Componentwise(AlmostEquals(1.0, 4504),
                               VanishesBefore(1.0, 450360),
                               Eq(3.5)));
  EXPECT_THAT(r, Componentwise(AlmostEquals(1.0, 4504),
                               VanishesBefore(1.0, 450360),
                               Not(Eq(2.5))));
  EXPECT_THAT(r, Not(Componentwise(AlmostEquals(1.0, 4),
                                   VanishesBefore(1.0, 4),
                                   Eq(2.5))));
}

TEST_F(ComponentwiseTest, Grassmann) {
  Vector<Length, World> const v({(1.0 + 1.0e-12) * Metre,
                                  1.0e-10 * Metre,
                                  3.5 * Metre});
  EXPECT_THAT(v, Componentwise(AlmostEquals(1.0 * Metre, 4504),
                               VanishesBefore(1.0 * Metre, 450360),
                               Eq(3.5 * Metre)));
  EXPECT_THAT(v, Not(Componentwise(AlmostEquals(1.0 * Metre, 4),
                                   VanishesBefore(1.0 * Metre, 4),
                                   Eq(2.5 * Metre))));
  Bivector<Length, World> const b({(1.0 + 1.0e-12) * Metre,
                                    1.0e-10 * Metre,
                                    3.5 * Metre});
  EXPECT_THAT(b, Componentwise(AlmostEquals(1.0 * Metre, 4504),
                               VanishesBefore(1.0 * Metre, 450360),
                               Eq(3.5 * Metre)));
  EXPECT_THAT(b, Not(Componentwise(AlmostEquals(1.0 * Metre, 4),
                                   VanishesBefore(1.0 * Metre, 4),
                                   Eq(2.5 * Metre))));
  EXPECT_THAT(b,
              Componentwise(AbsoluteErrorFrom(1.0 * Metre, Lt(0.001 * Metre)),
                            VanishesBefore(1.0 * Metre, 450360),
                            RelativeErrorFrom(2.5 * Metre, Lt(0.5))));
}

TEST_F(ComponentwiseTest, Describe) {
  using RP2 = RP2Point<double, World>;
  using R3 = R3Element<double>;
  {
    std::ostringstream out;
    Matcher<R3>(Componentwise(AlmostEquals(1.0, 2),
                              VanishesBefore(1.0, 4),
                              Eq(3.5))).DescribeTo(&out);
    EXPECT_EQ("x is within 2 to 2 ULPs of 1 and "
              "y vanishes before 1 to within 4 to 4 ULPs and "
              "z is equal to 3.5",
              out.str());
  }
  {
    std::ostringstream out;
    Matcher<R3>(Componentwise(AlmostEquals(1.0, 2),
                              VanishesBefore(1.0, 4),
                              Eq(3.5))).DescribeNegationTo(&out);
    EXPECT_EQ("x is not within 2 to 2 ULPs of 1 or "
              "y does not vanish before 1 to within 4 to 4 ULP or "
              "z isn't equal to 3.5",
              out.str());
  }
  {
    std::ostringstream out;
    Matcher<RP2>(Componentwise(AlmostEquals(1.0, 2),
                               VanishesBefore(1.0, 4))).DescribeTo(&out);
    EXPECT_EQ("x is within 2 to 2 ULPs of 1 and "
              "y vanishes before 1 to within 4 to 4 ULPs",
              out.str());
  }
  {
    std::ostringstream out;
    Matcher<RP2>(Componentwise(AlmostEquals(1.0, 2),
                               VanishesBefore(1.0, 4)))
        .DescribeNegationTo(&out);
    EXPECT_EQ("x is not within 2 to 2 ULPs of 1 or "
              "y does not vanish before 1 to within 4 to 4 ULP",
              out.str());
  }
}

TEST_F(ComponentwiseTest, Variadic) {
  using VV = DirectSum<Vector<Length, World>, Vector<Speed, World>>;
  VV const vv(Vector<Length, World>({1 * Metre,
                                     2 * Metre,
                                     3 * Metre}),
              Vector<Speed, World>({4 * Metre / Second,
                                    5 * Metre / Second,
                                    6 * Metre / Second}));
  EXPECT_THAT(
      vv,
      Componentwise(Componentwise(IsNear(1.0_(1) * Metre),
                                  IsNear(2.0_(1) * Metre),
                                  AllOf(Gt(2 * Metre), Lt(4 * Metre))),
                    Componentwise(IsNear(4.0_(1) * Metre / Second),
                                  IsNear(5.0_(1) * Metre / Second),
                                  AllOf(Gt(5 * Metre / Second),
                                        Lt(7 * Metre / Second)))));
}

TEST_F(ComponentwiseTest, Values) {
  using VV = DirectSum<Vector<Length, World>, Vector<Speed, World>>;
  VV const vv(Vector<Length, World>({1 * Metre,
                                     2 * Metre,
                                     3 * Metre}),
              Vector<Speed, World>({4 * Metre / Second,
                                    5 * Metre / Second,
                                    6 * Metre / Second}));
  EXPECT_THAT(
      vv,
      Componentwise(Componentwise(1 * Metre,
                                  2 * Metre,
                                  3 * Metre),
                    Componentwise(4 * Metre / Second,
                                  5 * Metre / Second,
                                  6 * Metre / Second)));
}

TEST_F(ComponentwiseTest, Underscore) {
  using V = Vector<Length, World>;
  V const v = Vector<Length, World>({1e-50 * Metre,
                                     2e-50 * Metre,
                                     3 * Metre});
  EXPECT_THAT(v,
              Componentwise(VanishesBefore(1 * Metre, 0),
                            VanishesBefore(1 * Metre, 0),
                            _));
}

}  // namespace testing_utilities
}  // namespace principia
