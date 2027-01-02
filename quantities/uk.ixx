export module principia.quantities.uk;

import principia.numerics.elementary_functions;
import principia.quantities.constants;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace quantities {

// This namespace contains the imperial units as defined by the international
// yard and pound agreement, as well as the units of the English Engineering
// system.
namespace _uk {
namespace internal {

using namespace principia::numerics::_elementary_functions;
using namespace principia::quantities::_constants;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

export {

constexpr Mass Pound  = 0.45359237 * Kilogram;
constexpr Mass Ounce  = Pound / 16;
constexpr Mass Drachm = Pound / 256;
constexpr Mass Grain  = Pound / 7000;

constexpr Mass Stone = 14 * Pound;
// Imperial quarter, hundredweight and pound, yielding the 'long ton'.
constexpr Mass Quarter       = 2 * Stone;
constexpr Mass Hundredweight = 4 * Quarter;
constexpr Mass Ton           = 20 * Hundredweight;

constexpr Length Yard = 0.9144 * Metre;
constexpr Length Foot = Yard / 3;
constexpr Length Inch = Foot / 12;
constexpr Length Thou = Inch / 1000;

constexpr Length Chain   = 22 * Yard;
constexpr Length Furlong = 10 * Chain;
constexpr Length Mile    = 8 * Furlong;
constexpr Length League  = 3 * Mile;

constexpr Length Link = Chain / 100;
constexpr Length Rod  = Chain / 4;

namespace admiralty {
constexpr Length NauticalMile = 6080 * Foot;
constexpr Length Cable        = NauticalMile / 10;
constexpr Length Fathom       = Cable / 100;
}  // namespace admiralty

constexpr Area Perch = Pow<2>(Rod);
constexpr Area Rood  = Furlong * Rod;
constexpr Area Acre  = Furlong * Chain;

constexpr Volume FluidOunce = 28.4130625 * Milli(Litre);
constexpr Volume Gill       = 5 * FluidOunce;
constexpr Volume Pint       = 4 * Gill;
constexpr Volume Quart      = 2 * Pint;
constexpr Volume Gallon     = 4 * Quart;

constexpr Force    PoundForce         = Pound * StandardGravity;
constexpr Power    HorsePower         = 550 * PoundForce * Foot / Second;
constexpr Pressure PoundPerSquareInch = PoundForce / Pow<2>(Inch);

}  // export
}  // namespace internal

export using internal::Acre;
export using internal::Chain;
export using internal::Drachm;
export using internal::FluidOunce;
export using internal::Foot;
export using internal::Furlong;
export using internal::Gallon;
export using internal::Gill;
export using internal::Grain;
export using internal::HorsePower;
export using internal::Hundredweight;
export using internal::Inch;
export using internal::League;
export using internal::Link;
export using internal::Mile;
export using internal::Ounce;
export using internal::Perch;
export using internal::Pint;
export using internal::Pound;
export using internal::PoundForce;
export using internal::PoundPerSquareInch;
export using internal::Quart;
export using internal::Quarter;
export using internal::Rod;
export using internal::Rood;
export using internal::Stone;
export using internal::Thou;
export using internal::Ton;
export using internal::Yard;
export namespace admiralty = internal::admiralty;

}  // namespace _uk
}  // namespace quantities
}  // namespace principia
