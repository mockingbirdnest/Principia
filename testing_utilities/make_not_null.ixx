export module principia.testing_utilities.make_not_null;

import "base/macros.hpp";  // 🧙 For ARCH_CPU....

import principia.base.not_null;

namespace principia {
namespace testing_utilities {
namespace _make_not_null {
namespace internal {

using namespace principia::base::_not_null;

export {

// Returns a bogus not-null value of the right type.  Dereferencing it is UB.
template<typename T>
not_null<T> make_not_null();

}  // export
}  // namespace internal

export using internal::make_not_null;

}  // namespace _make_not_null
}  // namespace testing_utilities
}  // namespace principia

#include "testing_utilities/make_not_null_body.hpp"
