module principia.ksp_plugin.pile_up:part_containers.cpp;

import :part;
import :part_containers;

namespace principia {
namespace ksp_plugin {
namespace _part_containers {
namespace internal {

using namespace principia::ksp_plugin::_part;

bool PartByPartIdComparator::operator()(not_null<Part*> const left,
                                        not_null<Part*> const right) const {
  return left->part_id() < right->part_id();
}

bool PartByPartIdComparator::operator()(
    not_null<Part const*> const left,
    not_null<Part const*> const right) const {
  return left->part_id() < right->part_id();
}

}  // namespace internal
}  // namespace _part_containers
}  // namespace ksp_plugin
}  // namespace principia
