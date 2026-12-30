export module principia.astronomy.лидов;

import std;

import "absl/log/log.h";

import principia.astronomy.orbital_elements;
import principia.geometry.interval;
import principia.graphics.colours;
import principia.graphics.graph;
import principia.numerics.elementary_functions;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace astronomy {
namespace _лидов {
namespace internal {

using namespace principia::astronomy::_orbital_elements;
using namespace principia::geometry::_interval;
using namespace principia::graphics::_colours;
using namespace principia::graphics::_graph;
using namespace principia::numerics::_elementary_functions;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

export {

enum class ЛидовGrid {
  None,
  MaxEccentricityMinInclination,
  MinEccentricityMaxInclination,
};

Graph<double, double> ЛидовGraph(OrbitalElements const& elements,
                                 std::int64_t width,
                                 std::int64_t height,
                                 RGBA32 background,
                                 RGB24 region_boundary_colour,
                                 RGB24 inclination_colour,
                                 RGB24 eccentricity_colour,
                                 RGB24 лидов_parameter_colour,
                                 ЛидовGrid grid);

}  // export
}  // namespace internal

export using internal::ЛидовGraph;
export using internal::ЛидовGrid;

}  // namespace _лидов
}  // namespace astronomy
}  // namespace principia
