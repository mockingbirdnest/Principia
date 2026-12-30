export module principia.astronomy.mercury_orbiter;

import principia.astronomy.time_scales;
import principia.geometry.instant;
import principia.geometry.space;
import principia.physics.degrees_of_freedom;
import principia.quantities.si;

namespace principia {
namespace astronomy {
namespace _mercury_orbiter {
namespace internal {

using namespace principia::astronomy::_time_scales;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::quantities::_si;

export {

// State of the spacecraft Mercury Orbiter 1 at the start of September, from a
// save by Butcher given in issue #1119.  This is used both from a plugin
// compatibility test which reads that save, and from an astronomical test which
// looks for the Лидов–古在 mechanism in the orbit.

constexpr Instant MercuryOrbiterInitialTime =
    "1966-09-01T00:16:55"_TT + 0.2571494579315186 * Second;

template<typename Barycentric>
DegreesOfFreedom<Barycentric> const
    MercuryOrbiterInitialDegreesOfFreedom = {
        Barycentric::origin +
            Displacement<Barycentric>({-2.40627773705000000e+10 * Metre,
                                       +3.52445087251250000e+10 * Metre,
                                       +2.13640458684375000e+10 * Metre}),
        Velocity<Barycentric>({-5.19594188203811646e+04 * (Metre / Second),
                               -2.23741500134468079e+04 * (Metre / Second),
                               -7.15344990825653076e+03 * (Metre / Second)})};

}  // export
}  // namespace internal

export using internal::MercuryOrbiterInitialDegreesOfFreedom;
export using internal::MercuryOrbiterInitialTime;

}  // namespace _mercury_orbiter
}  // namespace astronomy
}  // namespace principia
