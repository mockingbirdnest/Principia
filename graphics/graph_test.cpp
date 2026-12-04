// Test for link:graphics/graph.ixx

import std;

import "gmock/gmock.h";
import "gtest/gtest.h";
import "testing_utilities/golden_graphs.hpp";  // 🧙 for EXPECT_GOLDEN_GRAPH.

import principia.geometry.interval;
import principia.graphics.colours;
import principia.graphics.graph;
import principia.numerics.elementary_functions;
import principia.quantities.numbers;  // 🧙 For π.
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace graphics {
namespace _graph {

using namespace principia::geometry::_interval;
using namespace principia::graphics::_colours;
using namespace principia::numerics::_elementary_functions;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

class GraphTest : public ::testing::Test {};

TEST_F(GraphTest, Frame) {
  Graph<Angle, double> graph(std::round(100 * φ),
                             100,
                             {-2 * π * Radian, 2 * π * Radian},
                             {-1.0, 1.0},
                             /*background=*/Opaque(xkcd::red));
  graph.PlotHorizontalLine(-1.0, xkcd::blue);
  graph.PlotHorizontalLine(1.0, xkcd::blue);
  graph.PlotVerticalLine(-2 * π * Radian, xkcd::blue);
  graph.PlotVerticalLine(2 * π * Radian, xkcd::blue);
  EXPECT_GOLDEN_GRAPH(graph, "frame");
}

TEST_F(GraphTest, Sinusoid) {
  Graph<Angle, double> graph(std::round(100 * φ),
                             100,
                             {-2 * π * Radian, 2 * π * Radian},
                             {-1.0, 1.0},
                             /*background=*/Opaque(xkcd::black));
  graph.PlotHorizontalLine(0, xkcd::white);
  graph.PlotVerticalLine(0 * Radian, xkcd::white);
  graph.PlotVerticalLine(π / 2 * Radian, xkcd::white, {{0, 1}});
  graph.PlotVerticalLine(π * Radian, xkcd::white, {{-1, 0}});
  graph.Plot(Sin, {-2 * π * Radian, 2 * π * Radian}, xkcd::red);
  graph.Plot(Cos, {-π * Radian, π * Radian}, xkcd::blue);
  graph.ListPointPlot(
      std::views::iota(-24, 12) | std::views::transform([](double const x) {
        return std::pair{(x / 6) * Radian, Sin((x / 6 + 2) * Radian)};
      }),
      xkcd::green);
  graph.ListPointPlot(
      std::views::iota(-24, 12) | std::views::transform([](double const x) {
        return std::pair{(x / 6) * Radian, -Sin((x / 6 + 2) * Radian)};
      }),
      xkcd::green,
      {.joined = true});
  EXPECT_GOLDEN_GRAPH(graph, "sinusoids");
}

}  // namespace _graph
}  // namespace graphics
}  // namespace principia
