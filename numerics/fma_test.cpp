// Test for link:../numerics/fma.ixx

import "gmock/gmock.h";
import "gtest/gtest.h";

import principia.base.cpuid;
import principia.numerics.fma;
import principia.testing_utilities.almost_equals;

namespace principia {
namespace numerics {

using namespace principia::base::_cpuid;
using namespace principia::numerics::_fma;
using namespace principia::testing_utilities::_almost_equals;

class FMATest : public testing::Test {
 protected:
  void SetUp() override {
    // Note that we test even if `UseHardwareFMA` is false, i.e., even in debug.
    if (!CanEmitFMAInstructions || !cpuid_feature_flags::FMA.IsSet()) {
      GTEST_SKIP() << "Cannot test FMA on a machine without FMA";
    }
  }
};

TEST_F(FMATest, FMA) {
  EXPECT_THAT(FusedMultiplyAdd(0.2, 5.1, 1.2),
              AlmostEquals(0.2 * 5.1 + 1.2, 0));
  EXPECT_THAT(FusedMultiplySubtract(0.2, 5.1, 1.2),
              AlmostEquals(0.2 * 5.1 - 1.2, 1));
  EXPECT_THAT(FusedNegatedMultiplyAdd(0.2, 5.1, 1.2),
              AlmostEquals(-0.2 * 5.1 + 1.2, 1));
  EXPECT_THAT(FusedNegatedMultiplySubtract(0.2, 5.1, 1.2),
              AlmostEquals(-0.2 * 5.1 - 1.2, 0));
}

}  // namespace numerics
}  // namespace principia
