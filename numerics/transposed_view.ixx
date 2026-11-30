export module principia.numerics.transposed_view;

import std;

import principia.numerics.concepts;

namespace principia {
namespace numerics {
namespace _transposed_view {
namespace internal {

using namespace principia::numerics::_concepts;

export {

template<typename T>
struct TransposedView {
  static_assert(!std::is_rvalue_reference_v<T>);

  T const& transpose;

  constexpr int rows() const requires two_dimensional<T>;
  constexpr int columns() const requires two_dimensional<T>;
  constexpr int size() const requires one_dimensional<T>;

  constexpr typename T::Scalar& operator[](int index)
    requires one_dimensional<T>;
  constexpr typename T::Scalar const& operator[](int index) const
    requires one_dimensional<T>;

  constexpr typename T::Scalar& operator()(int row, int column)
    requires two_dimensional<T>;
  constexpr typename T::Scalar const& operator()(int row, int column) const
    requires two_dimensional<T>;
};

template<class T>
TransposedView(T&) -> TransposedView<T>;
template<class T>
TransposedView(T const&) -> TransposedView<T>;
template<class T>
TransposedView(T&&) -> TransposedView<T&&>;

}  // export
}  // namespace internal

export using internal::TransposedView;

}  // namespace _transposed_view
}  // namespace numerics
}  // namespace principia

#include "numerics/transposed_view_body.hpp"
