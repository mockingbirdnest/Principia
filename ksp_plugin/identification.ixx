export module principia.ksp_plugin.identification;

import std;

import "absl/container/btree_map.h";
import "base/macros.hpp";  // 🧙 For forward declarations.

import principia.base.not_null;

namespace principia {
namespace ksp_plugin {

FORWARD_DECLARE(class, Part, FROM(part), INTO(identification));
FORWARD_DECLARE(class, Vessel, FROM(vessel), INTO(identification));

namespace _identification {
namespace internal {

using namespace principia::base::_not_null;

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

// Comparator by PartId.  Useful for ensuring a consistent ordering in sets of
// pointers to Parts.
struct PartByPartIdComparator {
  bool operator()(not_null<Part*> left, not_null<Part*> right) const;
  bool operator()(not_null<Part const*> left,
                  not_null<Part const*> right) const;
};

// Comparator by GUID.  Useful for ensuring a consistent ordering in sets of
// pointers to Vessels.
struct VesselByGUIDComparator {
  bool operator()(not_null<Vessel*> left, not_null<Vessel*> right) const;
  bool operator()(not_null<Vessel const*> left,
                  not_null<Vessel const*> right) const;
};

template<typename T>
using PartTo = absl::btree_map<not_null<Part*>,
                               T,
                               PartByPartIdComparator>;
using VesselSet = std::set<not_null<Vessel*>,
                           VesselByGUIDComparator>;
using VesselConstSet = std::set<not_null<Vessel const*>,
                                VesselByGUIDComparator>;

}  // export
}  // namespace internal

export using internal::no_city;
export using internal::CityHash;
export using internal::GUID;
export using internal::PartByPartIdComparator;
export using internal::PartId;
export using internal::PartTo;
export using internal::VesselByGUIDComparator;
export using internal::VesselConstSet;
export using internal::VesselSet;

}  // namespace _identification
}  // namespace ksp_plugin
}  // namespace principia
