module principia.ksp_plugin.identification;

import principia.ksp_plugin.pile_up;
import principia.ksp_plugin.vessel;

namespace principia {
namespace ksp_plugin {
namespace _identification {
namespace internal {

using namespace principia::ksp_plugin::_part;
using namespace principia::ksp_plugin::_vessel;

bool PartByPartIdComparator::operator()(not_null<Part*> const left,
                                        not_null<Part*> const right) const {
  return left->part_id() < right->part_id();
}

bool PartByPartIdComparator::operator()(
    not_null<Part const*> const left,
    not_null<Part const*> const right) const {
  return left->part_id() < right->part_id();
}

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
}  // namespace _identification
}  // namespace ksp_plugin
}  // namespace principia
