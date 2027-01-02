export module principia.graphics.graph;

import std;

import "absl/log/check.h";

import principia.base.algebra;
import principia.geometry.interval;
import principia.graphics.colours;
import principia.numerics.elementary_functions;

namespace principia {
namespace graphics {
namespace _graph {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::geometry::_interval;
using namespace principia::graphics::_colours;

export {

template<typename Point, typename Abscissa, typename Ordinate>
concept graph_point = requires(Point const& p) {
  {
    [&p] {
      auto const [x, _] = p;
      return x;
    }()
  } -> std::convertible_to<Abscissa>;
  {
    [&p] {
      auto const [_, y] = p;
      return y;
    }()
  } -> std::convertible_to<Ordinate>;
};

struct Label {
  enum class TextPlacement {
    Above,
    Below,
    Left,
    Right,
  };
  std::int64_t x;
  std::int64_t y;
  std::string text;
  RGB24 colour;
  TextPlacement placement;
};

struct ListPointPlotOptions {
  bool joined = false;
  double thickness_in_pixels = joined ? 1.0 : 2.0;
};

struct PlotOptions {
  double thickness_in_pixels = 1;
};

template<affine Abscissa, affine Ordinate>
class Graph {
 public:
  struct Options {
    struct AntiAliasing {
      std::int64_t supersampling = 4;
    };
    AntiAliasing anti_aliasing;
  };

  // A pixel centred at coordinates that lie in the product of closed intervals
  // `x_range` × `y_range` lies entirely within the image.  In particular, the
  // border of `x_range` × `y_range` can be plotted using the pixels on the edge
  // of the image.  This means that the image overhangs `x_range` × `y_range` by
  // half a pixel in all directions.
  // abscissa: x_range.min              ...              x_range.max
  //          |_____↓_____|___________| ... |___________|_____↓_____|
  // pixel:         0           1             width - 2   width - 1
  // With supersampling, the same pixels are retained; this means that
  // the outlying ⌊`supersampling` / 2⌋ samples for the edge pixels lie outside
  // `x_range` × `y_range`:
  // abscissa:                      x_range.min
  //                             |___________↓___________|
  // pixel:                                  0
  //                             |       |       |       |
  // sample, supersampling = 3:      0       1       2
  //                             |     |     |     |     |
  // sample, supersampling = 4:     0     1     2     3
  Graph(std::int64_t width,
        std::int64_t height,
        Interval<Abscissa> const& x_range,
        Interval<Ordinate> const& y_range,
        RGBA32 background,
        Options options = {});

  template<std::ranges::range Points>
    requires graph_point<std::ranges::range_value_t<Points>, Abscissa, Ordinate>
  void ListPointPlot(Points const& points,
                     RGB24 colour,
                     ListPointPlotOptions options = {});

  void Plot(std::function<Ordinate(Abscissa)> const& f,
            Interval<Abscissa> const& range,
            RGB24 colour,
            PlotOptions options = {});
  // The axis-aligned lines default to a thickness of 1.75, not 1, so as not to
  // turn from a crisp one-pixel line when they line up with a pixel to a
  // two-pixel blurry mess when they lie exactly between two pixels (which
  // happens often for axes in graphs whose size is even).
  void PlotVerticalLine(
      Abscissa x,
      RGB24 colour,
      std::optional<Interval<Ordinate>> y_range = std::nullopt,
      PlotOptions options = {.thickness_in_pixels = 1.75});
  void PlotHorizontalLine(Ordinate y,
                          RGB24 colour,
                          PlotOptions options = {.thickness_in_pixels = 1.75});

  // The string is passed by value and moved into this object.
  template<graph_point<Abscissa, Ordinate> Point>
  void AddLabel(Point const& point,
                std::string text,
                RGB24 colour,
                Label::TextPlacement placement);

  void AntiAlias();

  std::vector<RGBA32> const& pixels() const;
  // The labels are in the order in which `AddLabel` was called.
  std::vector<Label> const& labels() const;
  std::int64_t width() const;
  std::int64_t height() const;

 private:
  std::int64_t abscissa_to_sample(Abscissa x) const;
  Interval<Abscissa> sample_to_abscissa_range(std::int64_t i) const;
  Abscissa sample_to_abscissa(std::int64_t i) const;
  // This function is decreasing: `y_range_.max` maps to 0.
  std::int64_t ordinate_to_sample(Ordinate y) const;
  Ordinate sample_to_ordinate(std::int64_t i) const;

  // Draws a rectangle with the given dimensions centred at (x, y).
  void DrawRectangle(Abscissa x,
                     Ordinate y,
                     Difference<Abscissa> width,
                     Difference<Ordinate> height,
                     RGB24 colour);
  // Draws a disk with a radius of `r` samples centred at (x, y).
  void DrawDisk(Abscissa x, Ordinate y, double r, RGB24 colour);

  void SetSample(std::int64_t column, std::int64_t row, RGBA32 pixel);

  void InvalidateAntiAliasing();

  Interval<Abscissa> const x_range_;
  Interval<Ordinate> const y_range_;

  std::int64_t const width_;
  std::int64_t const height_;
  Difference<Abscissa> const pixel_width_ =
      x_range_.measure() / (width_ - 1);
  Difference<Ordinate> const pixel_height_ =
      y_range_.measure() / (height_ - 1);

  Options::AntiAliasing const anti_aliasing_;
  std::int64_t const samples_width_ = anti_aliasing_.supersampling * width_;
  std::int64_t const samples_height_ = anti_aliasing_.supersampling * height_;
  Difference<Abscissa> const sample_width_ =
      x_range_.measure() / (samples_width_ - anti_aliasing_.supersampling);
  Difference<Ordinate> const sample_height_ =
      y_range_.measure() / (samples_height_ - anti_aliasing_.supersampling);
  Inverse<Difference<Abscissa>> const inverse_sample_width_ = 1 / sample_width_;
  Inverse<Difference<Ordinate>> const inverse_sample_height_ =
      1 / sample_height_;
  std::vector<RGBA32> samples_;

  // In the absence of anti-aliasing, `pixels_` is always nullopt, and
  // `pixels()` returns `samples_`.
  std::optional<std::vector<RGBA32>> pixels_;
  std::vector<Label> labels_;
};

}  // export
}  // namespace internal

export using internal::Graph;
export using internal::Label;
export using internal::RGBA32;
export using internal::RGB24;

}  // namespace _graph
}  // namespace graphics
}  // namespace principia

#include "graphics/graph_body.hpp"
