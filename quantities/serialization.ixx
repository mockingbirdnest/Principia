export module principia.quantities.serialization;

import "absl/log/check.h";

import principia.base.not_constructible;
import principia.base.not_null;
import principia.quantities.quantities;

namespace principia {
namespace quantities {
namespace _serialization {
namespace internal {

using namespace principia::base::_not_constructible;

export {

// A helper class that serializes a `Quantity` or a `double` to a protobuf
// structure like:
//
// message Message {
//   oneof message {
//     double double = 1;
//     Quantity quantity = 2;
//   }
// }
template<typename T, typename Message>
struct DoubleOrQuantitySerializer : not_constructible {};

}  // export
}  // namespace internal

export using internal::DoubleOrQuantitySerializer;

}  // namespace _serialization
}  // namespace quantities
}  // namespace principia

#include "quantities/serialization_body.hpp"
