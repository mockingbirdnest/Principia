// Test for link:../geometry/l∞_norm.ixx

import std;

import "gtest/gtest.h";
import "serialization/geometry.pb.h";

import principia.geometry.direct_sum;
import principia.geometry.frame;
import principia.geometry.l∞_norm;
import principia.geometry.space;
import principia.quantities.si;

namespace principia {
namespace geometry {

using namespace principia::geometry::_direct_sum;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_l∞_norm;
using namespace principia::geometry::_space;
using namespace principia::quantities::_si;

using World = Frame<serialization::Frame::TestTag,
                    Inertial,
                    Handedness::Right,
                    serialization::Frame::TEST>;

namespace {

TEST(L∞NormTest, Double) {
  EXPECT_EQ(L∞Norm(4.2), 4.2);
  EXPECT_EQ(L∞Norm(-9.0), 9.0);
}

TEST(L∞Norm, Quantity) {
  EXPECT_EQ(L∞Norm(4.2 * Metre), 4.2 * Metre);
  EXPECT_EQ(L∞Norm(-3 * Second), 3 * Second);
}

TEST(L∞NormTest, Vector) {
  EXPECT_EQ(L∞Norm(Displacement<World>({1 * Metre, 0 * Metre, 0 * Metre})),
            1 * Metre);

  EXPECT_EQ(L∞Norm(Velocity<World>(
                {1 * Metre / Second, 2 * Metre / Second, -3 * Metre / Second})),
            3 * Metre / Second);
}

TEST(L∞NormTest, DirectSum) {
  EXPECT_EQ(L∞Norm(DirectSum<double>(-4)), 4);
  EXPECT_EQ(L∞Norm(DirectSum<Displacement<World>>(
                Displacement<World>({1 * Metre, 0 * Metre, 0 * Metre}))),
            1 * Metre);

  EXPECT_EQ(L∞Norm(DirectSum<double, double>(-2, 8)), 8);
}

TEST(L∞NormTest, StdVector) {
  EXPECT_EQ(L∞Norm(std::vector<double>{1, 2, -3}), 3);
  EXPECT_EQ(L∞Norm(std::vector<Displacement<World>>{
                Displacement<World>({1 * Metre, 0 * Metre, 0 * Metre}),
                Displacement<World>({0 * Metre, 0 * Metre, -2 * Metre})}),
            2 * Metre);
}

}  // namespace
}  // namespace geometry
}  // namespace principia
