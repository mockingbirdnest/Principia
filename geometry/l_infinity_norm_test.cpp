#include "geometry/l_infinity_norm.hpp"

#include <vector>

#include "geometry/direct_sum.hpp"
#include "geometry/frame.hpp"
#include "geometry/space.hpp"
#include "gtest/gtest.h"
#include "quantities/si.hpp"

namespace principia {
namespace geometry {

using namespace principia::geometry::_direct_sum;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_l_infinity_norm;
using namespace principia::geometry::_space;
using namespace principia::quantities::_si;

using World = Frame<serialization::Frame::TestTag,
                    Inertial,
                    Handedness::Right,
                    serialization::Frame::TEST>;

namespace {

TEST(LInfinityNormTest, Double) {
  EXPECT_EQ(LInfinityNorm(4.2), 4.2);
  EXPECT_EQ(LInfinityNorm(-9.0), 9.0);
}

TEST(LInfinityNorm, Quantity) {
  EXPECT_EQ(LInfinityNorm(4.2 * Metre), 4.2 * Metre);
  EXPECT_EQ(LInfinityNorm(-3 * Second), 3 * Second);
}

TEST(LInfinityNormTest, Vector) {
  EXPECT_EQ(
      LInfinityNorm(Displacement<World>({1 * Metre, 0 * Metre, 0 * Metre})),
      1 * Metre);

  EXPECT_EQ(LInfinityNorm(Velocity<World>(
                {1 * Metre / Second, 2 * Metre / Second, -3 * Metre / Second})),
            3 * Metre / Second);
}

TEST(LInfinityNormTest, DirectSum) {
  EXPECT_EQ(LInfinityNorm(DirectSum<double>(-4)), 4);
  EXPECT_EQ(LInfinityNorm(DirectSum<Displacement<World>>(
                Displacement<World>({1 * Metre, 0 * Metre, 0 * Metre}))),
            1 * Metre);

  EXPECT_EQ(LInfinityNorm(DirectSum<double, double>(-2, 8)), 8);
}

TEST(LInfinityNormTest, StdVector) {
  EXPECT_EQ(LInfinityNorm(std::vector<double>{1, 2, -3}), 3);
  EXPECT_EQ(LInfinityNorm(std::vector<Displacement<World>>{
                Displacement<World>({1 * Metre, 0 * Metre, 0 * Metre}),
                Displacement<World>({0 * Metre, 0 * Metre, -2 * Metre})}),
            2 * Metre);
}

}  // namespace
}  // namespace geometry
}  // namespace principia
