export module principia.testing_utilities.solar_system_factory;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "base/macros.hpp";  // 🧙 For FUNCTION_SIGNATURE.
import "serialization/geometry.pb.h";

import principia.astronomy.frames;
import principia.base.map_util;
import principia.base.not_constructible;
import principia.base.not_null;
import principia.physics.ephemeris;
import principia.physics.solar_system;
import principia.quantities.quantities;

namespace principia {
namespace testing_utilities {
namespace _solar_system_factory {
namespace internal {

using namespace principia::astronomy::_frames;
using namespace principia::base::_not_constructible;
using namespace principia::base::_not_null;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_solar_system;
using namespace principia::quantities::_quantities;

export {

// A helper class for constructing physics::SolarSystem objects for testing.
// TODO(egg): should this be a namespace instead?  It contains only static
// things, and there's no reason for it to be a type, it's not used in fancy
// template things.
class SolarSystemFactory : not_constructible {
 public:
  // The bodies are in decreasing order of mass.
  enum Index : int {
    Sun = 0,
    Jupiter = 1,
    Saturn = 2,
    Neptune = 3,
    Uranus = 4,
    Earth = 5,
    Venus = 6,
    Mars = 7,
    Mercury = 8,
    Ganymede = 9,
    Titan = 10,
    Callisto = 11,
    Io = 12,
    Moon = 13,
    Europa = 14,
    Triton = 15,
    Eris = 16,
    Pluto = 17,
    LastMajorBody = 17,
    Titania = 18,
    Oberon = 19,
    Rhea = 20,
    Iapetus = 21,
    Charon = 22,
    Ariel = 23,
    Umbriel = 24,
    Dione = 25,
    Ceres = 26,
    Tethys = 27,
    Vesta = 28,
    Enceladus = 29,
    Miranda = 30,
    Mimas = 31,
    Phobos = 32,
    Deimos = 33,
    LastBody = 33,
  };

  // Specifies the accuracy of the modeling.
  enum class Accuracy {
    // All the bodies with a mass greater than or equal to that of Pluto,
    // modelled as point masses.
    MajorBodiesOnly,
    // Same as above, with some smaller satellites of the main planets.
    MinorAndMajorBodies,
    // Same as above, with damped oblateness.
    AllBodiesAndDampedOblateness,
    // Same as above, without damping.
    AllBodiesAndFullOblateness,
  };

  template<typename Frame>
  static void AdjustAccuracy(Accuracy accuracy,
                             SolarSystem<Frame>& solar_system);

  template<typename Frame>
  static typename Ephemeris<Frame>::AccuracyParameters MakeAccuracyParameters(
      Length const& fitting_tolerance,
      Accuracy accuracy);

  // A solar system at the time of the launch of Простейший Спутник-1.
  static not_null<std::unique_ptr<SolarSystem<ICRS>>>
  AtСпутник1Launch(Accuracy accuracy);

  // A solar system at the time of the launch of Простейший Спутник-2.
  static not_null<std::unique_ptr<SolarSystem<ICRS>>>
  AtСпутник2Launch(Accuracy accuracy);

  // Returns the index of the parent of the body with the given `index`.
  // Because enums are broken in C++ we use ints.  Sigh.
  static int parent(int index);
  // The name of the body with the given `index`.
  static std::string name(int index);
};

}  // export
}  // namespace internal

export using internal::SolarSystemFactory;

}  // namespace _solar_system_factory
}  // namespace testing_utilities
}  // namespace principia

#include "testing_utilities/solar_system_factory_body.hpp"
