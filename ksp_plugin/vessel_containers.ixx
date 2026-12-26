export module principia.ksp_plugin.vessel:vessel_containers;

import std;

import "base/macros.hpp";  // 🧙 For forward declarations.

import principia.base.not_null;

namespace principia {
namespace ksp_plugin {

FORWARD_DECLARE(export class, Vessel, FROM(vessel), INTO(vessel_containers));

namespace _vessel_containers {
namespace internal {

using namespace principia::base::_not_null;

export {

// Comparator by GUID.  Useful for ensuring a consistent ordering in sets of
// pointers to Vessels.
struct VesselByGUIDComparator {
  bool operator()(not_null<Vessel*> left, not_null<Vessel*> right) const;
  bool operator()(not_null<Vessel const*> left,
                  not_null<Vessel const*> right) const;
};

using VesselSet = std::set<not_null<Vessel*>,
                           VesselByGUIDComparator>;
using VesselConstSet = std::set<not_null<Vessel const*>,
                                VesselByGUIDComparator>;

}  // export
}  // namespace internal

export using internal::VesselByGUIDComparator;
export using internal::VesselConstSet;
export using internal::VesselSet;

}  // namespace _vessel_containers
}  // namespace ksp_plugin
}  // namespace principia
