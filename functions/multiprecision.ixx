export module principia.functions.multiprecision;

import principia.base.multiprecision;

namespace principia {
namespace functions {
namespace _multiprecision {
namespace internal {

using namespace principia::base::_multiprecision;

export {

cpp_bin_float_50 Sin(cpp_rational const& α);
cpp_bin_float_50 Cos(cpp_rational const& α);

}  // export
}  // namespace internal

export using internal::Cos;
export using internal::Sin;

}  // namespace _multiprecision
}  // namespace functions
}  // namespace principia
