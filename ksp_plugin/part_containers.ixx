export module principia.ksp_plugin.pile_up:part_containers;

import std;

import "absl/container/btree_map.h";
import "base/macros.hpp";  // 🧙 For forward declarations.

import principia.base.not_null;

namespace principia {
namespace ksp_plugin {

FORWARD_DECLARE(export class, Part, FROM(part), INTO(part_containers));

namespace _part_containers {
namespace internal {

using namespace principia::base::_not_null;

export {

// Comparator by PartId.  Useful for ensuring a consistent ordering in sets of
// pointers to Parts.
struct PartByPartIdComparator {
  bool operator()(not_null<Part*> left, not_null<Part*> right) const;
  bool operator()(not_null<Part const*> left,
                  not_null<Part const*> right) const;
};

template<typename T>
using PartTo = absl::btree_map<not_null<Part*>,
                               T,
                               PartByPartIdComparator>;

}  // export
}  // namespace internal

export using internal::PartByPartIdComparator;
export using internal::PartTo;

}  // namespace _part_containers
}  // namespace ksp_plugin
}  // namespace principia
