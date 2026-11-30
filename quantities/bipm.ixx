export module principia.quantities.bipm;

import principia.numerics.elementary_functions;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace quantities {
namespace _bipm {
namespace internal {

using namespace principia::numerics::_elementary_functions;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

export {

// This namespace contains the other non-SI units listed in the BIPM's
// SI brochure 8, section 4.1, table 8,
// http://www.bipm.org/en/si/si_brochure/chapter4/table8.html.

constexpr Pressure Bar                 = 1e5 * Pascal;
constexpr Pressure MillimetreOfMercury = 133.322 * Pascal;
constexpr Length   Ångström            = 1e-10 * Metre;
constexpr Length   NauticalMile        = 1852 * Metre;
constexpr Speed    Knot                = 1 * NauticalMile / Hour;
constexpr Area     Barn                = 1e-28 * Pow<2>(Metre);

}  // export
}  // namespace internal

export using internal::Ångström;
export using internal::Bar;
export using internal::Barn;
export using internal::Knot;
export using internal::MillimetreOfMercury;
export using internal::NauticalMile;

}  // namespace _bipm
}  // namespace quantities
}  // namespace principia
