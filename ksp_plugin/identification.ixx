export module principia.ksp_plugin.identification;

import std;

import <cstdint>;  // 🧙 For UINT64_C.

namespace principia {
namespace ksp_plugin {
namespace _identification {
namespace internal {

export {

// The hash of the name of a `CelestialBody`, obtained by `b.name` in C#. We use
// this as a key in a map.
using CityHash = std::uint64_t;
constexpr CityHash no_city = UINT64_C(0xFFFF'FFFF'FFFF'FFFF);

// The GUID of a vessel, obtained by `v.id.ToString()` in C#. We use this as a
// key in a map.
using GUID = std::string;

// Corresponds to KSP's `Part.flightID`, *not* to `Part.uid`.  C#'s `uint`
// corresponds to `uint32_t`.
using PartId = std::uint32_t;

}  // export
}  // namespace internal

export using internal::no_city;
export using internal::CityHash;
export using internal::GUID;
export using internal::PartId;

}  // namespace _identification
}  // namespace ksp_plugin
}  // namespace principia
