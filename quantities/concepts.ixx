export module principia.quantities.concepts;

import std;

import principia.base.traits;
import principia.quantities.quantities;

namespace principia {
namespace quantities {
namespace _concepts {
namespace internal {

using namespace principia::base::_traits;
using namespace principia::quantities::_quantities;

export {

template<typename T>
concept quantity = instance<T, Quantity> || std::same_as<T, double>;

// std::integral || std::floating_point rather than
// std::convertible_to<double, T> because
// the latter introduces ambiguities on Sign * Vector.
template<typename T>
concept convertible_to_quantity =
    quantity<std::remove_cvref_t<T>> ||
    std::integral<std::remove_cvref_t<T>> ||
    std::floating_point<std::remove_cvref_t<T>>;

}  // export
}  // namespace internal

export using internal::convertible_to_quantity;
export using internal::quantity;

}  // namespace _concepts
}  // namespace quantities
}  // namespace principia
