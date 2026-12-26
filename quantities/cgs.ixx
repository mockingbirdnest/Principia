export module principia.quantities.cgs;

import principia.numerics.elementary_functions;
import principia.quantities.named_quantities;
import principia.quantities.numbers;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace quantities {

// This namespace contains the non-SI units associated with the CGS and the CGS-
// Gaussian system of units listed in the BIPM's SI brochure 8, section 4.1,
// table 9, http://www.bipm.org/en/si/si_brochure/chapter4/table9.html.
namespace _cgs {
namespace internal {

using namespace principia::numerics::_elementary_functions;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

export {

constexpr Length Centimetre = Centi(Metre);

constexpr Energy       Erg  = 1e-7 * Joule;
constexpr Force        Dyne = 1e-5 * Newton;
constexpr Acceleration Gal  = Centimetre / Pow<2>(Second);

constexpr Pressure Barye = 1 * Dyne / Pow<2>(Centimetre);

constexpr DynamicViscosity   Poise  = Barye * Second;
constexpr KinematicViscosity Stokes = Pow<2>(Centimetre) / Second;

constexpr Luminance   Stilb = Candela / Pow<2>(Centimetre);
constexpr Illuminance Phot  = Stilb * Steradian;

constexpr MagneticFluxDensity Gauss   = 1e-4 * Tesla;
constexpr MagneticFlux        Maxwell = Gauss * Pow<2>(Centimetre);
constexpr MagneticField       Œrsted  =
    1e3 / (4 * π * Steradian) * Ampere / Metre;

constexpr SpectroscopicWavenumber Kayser = 1 / Centimetre;

}  // export
}  // namespace internal

export using internal::Barye;
export using internal::Centimetre;
export using internal::Dyne;
export using internal::Erg;
export using internal::Gal;
export using internal::Gauss;
export using internal::Gram;
export using internal::Kayser;
export using internal::Maxwell;
export using internal::Œrsted;
export using internal::Phot;
export using internal::Poise;
export using internal::Second;
export using internal::Stilb;
export using internal::Stokes;

}  // namespace _cgs
}  // namespace quantities
}  // namespace principia
