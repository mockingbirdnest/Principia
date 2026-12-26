export module principia.quantities.named_quantities;

import principia.base.algebra;
import principia.base.not_constructible;
import principia.quantities.generators;
import principia.quantities.quantities;

namespace principia {
namespace quantities {
namespace _named_quantities {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_constructible;
using namespace principia::quantities::_quantities;

export {

template<typename Q, int n>
using NthRoot = typename _generators::NthRootGenerator<Q, n>::Type;
template<typename Q>
using SquareRoot = NthRoot<Q, 2>;
template<typename Q>
using CubeRoot = NthRoot<Q, 3>;

// `Variation<T>` is the type of the time derivative of a `T`-valued function.
template<typename T, int order = 1>
using Variation = Derivative<T, Time, order>;

// The solid angle is really the square of the angle: for instance, the surface
// element on the sphere is cos(θ) dθ dφ, and the cylinder with radius r and
// height 2r, whose surface is equal to that of the sphere, has a surface of
// 2r × 2πr: the steradian is the square of the radian.
using SolidAngle   = Square<Angle>;

// General mechanics
using Area         = Square<Length>;
using Volume       = Cube<Length>;
using Speed        = Variation<Length>;
using Acceleration = Variation<Speed>;
using Jerk         = Variation<Acceleration>;
using Snap         = Variation<Jerk>;
using Momentum     = Product<Mass, Speed>;
using Force        = Variation<Momentum>;
using Stiffness    = Quotient<Force, Length>;
using ArealSpeed   = Quotient<Area, Time>;

using Energy = Product<Force, Length>;
using Power  = Variation<Energy>;
using Action = Product<Energy, Time>;

// There is some ambiguity regarding the choice of units for torque.  We choose
// to make the moment of inertia free from angles, which introduces a
// multiplicative angle in the torque.
// Calls to Wedge in mechanics will often require the result to be multiplied by
// Radian, and the application of a bivector will often require the result to be
// divided by Radian.  An inner product of bivectors will occasionally have
// to be divided by Radian².
// It's because of the latter rule that torque sometimes has an inverse angle.
using MomentOfInertia     = Product<Square<Length>, Mass>;
using AngularFrequency    = Variation<Angle>;
using AngularAcceleration = Variation<AngularFrequency>;
using AngularMomentum     = Product<MomentOfInertia, AngularFrequency>;
using Torque              = Variation<AngularMomentum>;

using GravitationalParameter = Quotient<Exponentiation<Length, 3>,
                                        Exponentiation<Time, 2>>;
using Degree2SphericalHarmonicCoefficient = Product<GravitationalParameter,
                                                    Exponentiation<Length, 2>>;
using Degree3SphericalHarmonicCoefficient = Product<GravitationalParameter,
                                                    Exponentiation<Length, 3>>;

// Astrodynamics
using SpecificImpulse         = Quotient<Momentum, Mass>;
using SpecificEnergy          = Quotient<Energy, Mass>;
using SpecificAngularMomentum = Quotient<AngularMomentum, Mass>;

// Thermodynamics
using Pressure       = Quotient<Force, Area>;
using Entropy        = Quotient<Energy, Temperature>;
using Density        = Quotient<Mass, Volume>;
using SpecificVolume = Quotient<Volume, Mass>;
using MolarVolume    = Quotient<Volume, Amount>;

// Fluid dynamics
using DynamicViscosity   = Product<Pressure, Time>;
using KinematicViscosity = Quotient<Area, Time>;

// Chemistry
using Concentration     = Quotient<Amount, Volume>;
using MolarMass         = Quotient<Mass, Amount>;
using CatalyticActivity = Quotient<Amount, Time>;

// Optics
using Wavenumber = Quotient<Angle, Length>;

// Spectroscopy
using Frequency               = Inverse<Time>;
using SpectroscopicWavenumber = Inverse<Length>;

// Electromagnetism
using Charge              = Product<Current, Time>;
using Voltage             = Quotient<Energy, Charge>;
using Capacitance         = Quotient<Charge, Voltage>;
using Resistance          = Quotient<Voltage, Current>;
using Conductance         = Quotient<Current, Voltage>;
using MagneticFlux        = Quotient<Energy, Current>;
using MagneticFluxDensity = Quotient<MagneticFlux, Area>;
using Inductance          = Quotient<MagneticFlux, Current>;
using ElectricField       = Quotient<Force, Charge>;

// The angular element for permittivity comes from the integral form of Gauss's
// law: the surface integral includes a solid angle of one Steradian, the volume
// integral has no angle whatsoever, the permittivity compensates.
using Permeability = Product<Quotient<Inductance, Length>, SolidAngle>;
using Permittivity = Quotient<Quotient<Capacitance, Length>, SolidAngle>;

using ElectricDisplacementField = Product<ElectricField, Permittivity>;
using MagneticField             = Quotient<MagneticFluxDensity, Permeability>;

// Radiometry
using RadiantIntensity = Quotient<Power, SolidAngle>;
using Radiance         = Quotient<RadiantIntensity, Area>;
using RadiantFlux      = Power;
using RadiantEnergy    = Product<RadiantFlux, Time>;
using Irradiance       = Quotient<RadiantFlux, Area>;
using RadiantExposure  = Product<Irradiance, Time>;

// Photometry
using Luminance        = Quotient<LuminousIntensity, Area>;
using LuminousFlux     = Product<LuminousIntensity, SolidAngle>;
using LuminousEnergy   = Product<LuminousFlux, Time>;
using Illuminance      = Quotient<LuminousFlux, Area>;
using LuminousExposure = Product<Illuminance, Time>;
using LuminousEfficacy = Quotient<LuminousFlux, RadiantFlux>;

}  // export
}  // namespace internal

export using internal::Acceleration;
export using internal::Action;
export using internal::AngularAcceleration;
export using internal::AngularFrequency;
export using internal::AngularMomentum;
export using internal::Area;
export using internal::ArealSpeed;
export using internal::Capacitance;
export using internal::CatalyticActivity;
export using internal::Charge;
export using internal::Concentration;
export using internal::Conductance;
export using internal::CubeRoot;
export using internal::Degree2SphericalHarmonicCoefficient;
export using internal::Degree3SphericalHarmonicCoefficient;
export using internal::Density;
export using internal::DynamicViscosity;
export using internal::ElectricDisplacementField;
export using internal::ElectricField;
export using internal::Energy;
export using internal::Entropy;
export using internal::Force;
export using internal::Frequency;
export using internal::GravitationalParameter;
export using internal::Illuminance;
export using internal::Inductance;
export using internal::Irradiance;
export using internal::Jerk;
export using internal::KinematicViscosity;
export using internal::Luminance;
export using internal::LuminousEfficacy;
export using internal::LuminousEnergy;
export using internal::LuminousExposure;
export using internal::LuminousFlux;
export using internal::MagneticField;
export using internal::MagneticFlux;
export using internal::MagneticFluxDensity;
export using internal::MolarMass;
export using internal::MolarVolume;
export using internal::MomentOfInertia;
export using internal::Momentum;
export using internal::NthRoot;
export using internal::Permeability;
export using internal::Permittivity;
export using internal::Power;
export using internal::Pressure;
export using internal::Radiance;
export using internal::RadiantEnergy;
export using internal::RadiantExposure;
export using internal::RadiantFlux;
export using internal::RadiantIntensity;
export using internal::Resistance;
export using internal::Snap;
export using internal::SolidAngle;
export using internal::SpecificAngularMomentum;
export using internal::SpecificEnergy;
export using internal::SpecificImpulse;
export using internal::SpecificVolume;
export using internal::SpectroscopicWavenumber;
export using internal::Speed;
export using internal::SquareRoot;
export using internal::Stiffness;
export using internal::Torque;
export using internal::Variation;
export using internal::Voltage;
export using internal::Volume;
export using internal::Wavenumber;

}  // namespace _named_quantities
}  // namespace quantities
}  // namespace principia
