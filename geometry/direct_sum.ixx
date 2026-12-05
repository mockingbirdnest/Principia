export module principia.geometry.direct_sum;

import std;

import "absl/strings/str_join.h";

import principia.base.algebra;
import principia.base.for_all_of;
import principia.base.not_constructible;
import principia.base.tags;
import principia.base.traits;
import principia.geometry.hilbert;
import principia.numerics.elementary_functions;

namespace principia {
namespace geometry {
namespace _direct_sum {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_constructible;
using namespace principia::base::_tags;
using namespace principia::base::_traits;
using namespace principia::geometry::_hilbert;

export {

// The direct sum of a pack of affine types.
//
// Has as much structure as the least powerful of its components (a `DirectSum`
// of affine R-modules is an affine R-module, a `DirectSum` of additive groups
// is an additive group, etc.).
template<affine... T>
class DirectSum {
 public:
  constexpr DirectSum() = default;
  constexpr explicit DirectSum(uninitialized_t)
    requires(uninitialized_constructible<T> || ...);
  constexpr explicit DirectSum(uninitialized_t)
    requires(!uninitialized_constructible<T> && ...);

  // Constructor from elements.  These are similar to constructors (2) and (3)
  // from https://en.cppreference.com/w/cpp/utility/tuple/tuple.html,
  // respectively.
  constexpr DirectSum(T const&... args)  // NOLINT(runtime/explicit)
    requires(sizeof...(T) >= 1);
  template<typename... Args>
    requires(sizeof...(T) >= 1 && (std::constructible_from<T, Args> && ...))
  constexpr DirectSum(Args&&... args);  // NOLINT(runtime/explicit)

  // Visible by ADL, can be redefined in specializations.  Cannot deduce this
  // because it's not a member function.
  template<std::size_t i>
  friend constexpr auto const& get(DirectSum const& direct_sum) {
    return std::get<i>(direct_sum.tuple_);
  }

  template<std::size_t i>
  friend constexpr auto& get(DirectSum& direct_sum) {
    return std::get<i>(direct_sum.tuple_);
  }

  constexpr auto Norm() const
    requires(hilbert<T> && ...);
  constexpr auto Norm²() const
    requires(hilbert<T> && ...);

  bool operator==(DirectSum const&) const = default;

  DirectSum& operator+=(DirectSum<Difference<T>...> const& right);
  DirectSum& operator-=(DirectSum<Difference<T>...> const& right);

  template<ring Scalar>
  DirectSum& operator*=(Scalar const& right)
    requires(module<T, Scalar> && ...);
  template<field Scalar>
  DirectSum& operator/=(Scalar const& right)
    requires(vector_space<T, Scalar> && ...);

 private:
  std::tuple<T...> tuple_;
};

template<additive_group... T>
constexpr DirectSum<T...> operator+(DirectSum<T...> const& right);

template<additive_group... T>
constexpr DirectSum<T...> operator-(DirectSum<T...> const& right);

template<affine... T>
constexpr DirectSum<T...> operator+(DirectSum<T...> const& left,
                                    DirectSum<Difference<T>...> const& right);
template<affine... T>
constexpr DirectSum<T...> operator+(DirectSum<Difference<T>...> const& left,
                                    DirectSum<T...> const& right)
  requires(!additive_group<T> || ...);

template<affine... T>
constexpr DirectSum<Difference<T>...> operator-(DirectSum<T...> const& left,
                                                DirectSum<T...> const& right);
template<affine... T>
constexpr DirectSum<T...> operator-(DirectSum<T...> const& left,
                                    DirectSum<Difference<T>...> const& right)
  requires(!additive_group<T> || ...);

// We would want to write <homogeneous_ring L, homogeneous_module<L>... R>
// below, but when trying to determine whether DirectSum is a homogeneous_ring
// (which it should not be), we need to try (and fail) overload resolution on a
// product of DirectSum.  That in turn requires figuring out whether DirectSum
// would work as L here, and in particular, whether it is a homogeneous_ring.
// By forbidding instances of DirectSum directly we break the cyclic dependency.
template<typename L, typename... R>
  requires(!is_instance_of_v<DirectSum, L>) &&
          ((homogeneous_module<R, L> && ...) ||
           (homogeneous_module<L, R> && ...))
constexpr auto operator*(L const& left, DirectSum<R...> const& right);

template<typename... L, typename R>
  requires(!is_instance_of_v<DirectSum, R>) &&
          ((homogeneous_module<L, R> && ...) ||
           (homogeneous_module<R, L> && ...))
constexpr auto operator*(DirectSum<L...> const& left, R const& right);

// The requirement should really be that the `L`s be
// `homogenous_vector_space<K>` for some `K` and that `R` be convertible to `K`
// (possibly a subring); but we cannot deduce `K`, so we require only a module.
// Requiring that `R` be `K` does not work, as it forbids division by integers
// for real vector spaces `L`.
template<homogeneous_ring R, homogeneous_module<R>... L>
constexpr auto operator/(DirectSum<L...> const& left, R const& right);

template<affine... T>
  requires(hilbert<T> && ...)
constexpr auto InnerProduct(DirectSum<T...> const& left,
                            DirectSum<T...> const& right);

template<affine... T>
bool IsFinite(DirectSum<T...> const& direct_sum);

template<affine... T>
std::string DebugString(DirectSum<T...> const& direct_sum);

template<affine... T>
std::ostream& operator<<(std::ostream& out, DirectSum<T...> const& direct_sum);

}  // export
}  // namespace internal

export using internal::DirectSum;

}  // namespace _direct_sum
}  // namespace geometry
}  // namespace principia

// Specializations of tuple traits to enable structured bindings.
namespace std {

template<typename... T>
struct std::tuple_size<principia::geometry::_direct_sum::DirectSum<T...>>
    : public std::integral_constant<std::size_t,
                                    std::tuple_size_v<std::tuple<T...>>> {};

template<std::size_t I, typename... T>
struct std::tuple_element<I,
                          principia::geometry::_direct_sum::DirectSum<T...>> {
  using type = std::tuple_element_t<I, std::tuple<T...>>;
};

}  // namespace std

#include "geometry/direct_sum_body.hpp"
