export module principia.astronomy.stabilize_ksp;

import principia.physics.kepler_orbit;
import principia.physics.solar_system;
import principia.quantities.numbers;
import principia.quantities.si;

namespace principia {
namespace astronomy {
namespace _stabilize_ksp {
namespace internal {

using namespace principia::physics::_solar_system;

export {

// Patches the given `solar_system`, which is expected to be the stock KSP, to
// make the Jool system stable.
template<typename Frame>
void StabilizeKSP(SolarSystem<Frame>& solar_system);

}  // export
}  // namespace internal

export using internal::StabilizeKSP;

}  // namespace _stabilize_ksp
}  // namespace astronomy
}  // namespace principia

#include "astronomy/stabilize_ksp_body.hpp"
