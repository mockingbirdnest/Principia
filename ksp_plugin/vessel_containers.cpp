module principia.ksp_plugin.vessel;

import :vessel;

namespace principia {
namespace ksp_plugin {
namespace _vessel_containers {
namespace internal {

using namespace principia::ksp_plugin::_vessel;

bool VesselByGUIDComparator::operator()(not_null<Vessel*> const left,
                                        not_null<Vessel*> const right) const {
  return left->guid() < right->guid();
}

bool VesselByGUIDComparator::operator()(
    not_null<Vessel const*> const left,
    not_null<Vessel const*> const right) const {
  return left->guid() < right->guid();
}

}  // namespace internal
}  // namespace _vessel_containers
}  // namespace ksp_plugin
}  // namespace principia
