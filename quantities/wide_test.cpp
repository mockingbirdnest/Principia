import "gmock/gmock.h";
import "gtest/gtest.h";
import "testing_utilities/matchers.hpp";

import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace quantities {

using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_matchers;

TEST(WideTest, Conversions) {
  __m128d const m1 = ToM128D(2 * Metre);
  EXPECT_THAT(m1, SSEHighHalfIs(2));
  EXPECT_THAT(m1, SSELowHalfIs(2));

  __m128d const m2 = ToM128D(3.14);
  EXPECT_THAT(m2, SSEHighHalfIs(3.14));
  EXPECT_THAT(m2, SSELowHalfIs(3.14));
}

}  // namespace quantities
}  // namespace principia
