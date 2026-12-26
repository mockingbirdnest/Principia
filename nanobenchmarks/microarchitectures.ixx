export module principia.nanobenchmarks.microarchitectures;

import std;

import "absl/container/btree_map.h";
import "absl/log/check.h";
import "absl/log/log.h";
import "base/macros.hpp";  // 🧙 For PRINCIPIA_COMPILER_CLANG.
import "nanobenchmarks/nanobenchmark.hpp";  // 🧙 For NANOBENCHMARK_*.

import principia.base.cpuid;
import principia.geometry.instant;
import principia.geometry.space;
import principia.nanobenchmarks.dependencies;
import principia.physics.degrees_of_freedom;
import principia.quantities.si;

namespace principia {
namespace nanobenchmarks {
namespace _microarchitectures {
namespace internal {

using namespace principia::nanobenchmarks::_nanobenchmark;

export {

template<typename Value, typename Argument>
using NanobenchmarkAndCycles =
    std::pair<NanobenchmarkBase<Value, Argument> const*, int>;

// The returned vector is sorted by nanobenchmark name.
template<typename Value, typename Argument>
std::vector<NanobenchmarkAndCycles<Value, Argument>> const&
ReferenceCycleCounts();

}  // export
}  // namespace internal

export using internal::ReferenceCycleCounts;

}  // namespace _microarchitectures
}  // namespace nanobenchmarks
}  // namespace principia

#include "nanobenchmarks/microarchitectures_body.hpp"
