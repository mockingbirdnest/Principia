export module principia.graphics.graph;

import std;

import principia.base.algebra;
import principia.geometry.interval;
import principia.graphics.colours;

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
};

template<affine Abscissa, affine Ordinate>
class Graph {
 public:
  // A pixel centred at coordinates that lie in the product of closed intervals
  // `x_range` × `y_range` lies entirely within the image.  In particular, the
  // border of `x_range` × `y_range` can be plotted using the pixels on the edge
  // of the image.  This means that the image overhangs `x_range` × `y_range` by
  // half a pixel in all directions.
  // abscissa: x_range.min              ...              x_range.max
  //          |_____↓_____|___________| ... |___________|_____↓_____|
  // pixel:         0           1             width - 2   width - 1
  Graph(std::int64_t width,
        std::int64_t height,
        Interval<Abscissa> const& x_range,
        Interval<Ordinate> const& y_range,
        RGBA32 background);

  template<std::ranges::range Points>
    requires graph_point<std::ranges::range_value_t<Points>, Abscissa, Ordinate>
  void ListPointPlot(Points const& points,
                     RGB24 colour,
                     ListPointPlotOptions options = {});

  void Plot(std::function<Ordinate(Abscissa)> const& f,
            Interval<Abscissa> const& range,
            RGB24 colour);
  void PlotVerticalLine(
      Abscissa x,
      RGB24 colour,
      std::optional<Interval<Ordinate>> y_range = std::nullopt);
  void PlotHorizontalLine(Ordinate y, RGB24 colour);

  // The string is passed by value and moved into this object.
  template<graph_point<Abscissa, Ordinate> Point>
  void AddLabel(Point const& point,
                std::string text,
                RGB24 colour,
                Label::TextPlacement placement);

  std::vector<RGBA32> const& pixels() const;
  // The labels are in the order in which `AddLabel` was called.
  std::vector<Label> const& labels() const;
  std::int64_t width() const;
  std::int64_t height() const;

 private:
  std::int64_t abscissa_to_pixel(Abscissa x) const;
  Interval<Abscissa> pixel_to_abscissa(std::int64_t i) const;
  // This function is decreasing: `y_range_.max` maps to 0.
  std::int64_t ordinate_to_pixel(Ordinate y) const;

  void SetPixel(std::int64_t column, std::int64_t row, RGBA32 pixel);


  Interval<Abscissa> const x_range_;
  Interval<Ordinate> const y_range_;

  std::int64_t const width_;
  std::int64_t const height_;
  Difference<Abscissa> const pixel_width_ = x_range_.measure() / (width_ - 1);
  Difference<Ordinate> const pixel_height_ = y_range_.measure() / (height_ - 1);
  Inverse<Difference<Abscissa>> const inverse_pixel_width_ = 1 / pixel_width_;
  Inverse<Difference<Ordinate>> const inverse_pixel_height_ = 1 / pixel_height_;
  std::vector<RGBA32> pixels_;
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
