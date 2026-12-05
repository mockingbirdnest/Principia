export module principia.testing_utilities.algebra;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "base/macros.hpp";  // 🧙 For CONSTEXPR_CHECK.
import "gtest/gtest.h";
import "gmock/gmock.h";

import principia.testing_utilities.almost_equals;

namespace principia {
namespace testing_utilities {
namespace _algebra {
namespace internal {
export {

template<int n>
  requires(n > 0 && 256 % n == 0)
struct IntegerModulo {
  constexpr IntegerModulo() : value(0) {}
  template<std::integral T>
  constexpr IntegerModulo(T a) : value(a) {}  // NOLINT(runtime/explicit)
  std::uint8_t value;

  constexpr IntegerModulo& operator+=(IntegerModulo b);
  constexpr IntegerModulo& operator-=(IntegerModulo b);
  template<std::integral T>
  constexpr IntegerModulo& operator*=(T b);
  constexpr IntegerModulo& operator*=(IntegerModulo b);
  constexpr IntegerModulo& operator/=(IntegerModulo b)
    requires(n == 2);
};

template<int n>
constexpr bool operator==(IntegerModulo<n> a, IntegerModulo<n> b);
template<int n>
constexpr bool operator!=(IntegerModulo<n> a, IntegerModulo<n> b);

template<int n>
constexpr IntegerModulo<n> operator+(IntegerModulo<n> a);
template<int n>
constexpr IntegerModulo<n> operator-(IntegerModulo<n> a);
template<int n>
constexpr IntegerModulo<n> operator+(IntegerModulo<n> a, IntegerModulo<n> b);
template<int n>
constexpr IntegerModulo<n> operator-(IntegerModulo<n> a, IntegerModulo<n> b);

template<int n, std::integral T>
constexpr IntegerModulo<n> operator*(T a, IntegerModulo<n> b);
template<int n, std::integral T>
constexpr IntegerModulo<n> operator*(IntegerModulo<n> a, T b);

template<int n>
constexpr IntegerModulo<n> operator*(IntegerModulo<n> a, IntegerModulo<n> b);

template<std::integral T>
constexpr IntegerModulo<2> operator/(T a, IntegerModulo<2> b);
constexpr IntegerModulo<2> operator/(IntegerModulo<2> a, IntegerModulo<2> b);

template<int n>
std::ostream& operator<<(std::ostream& out, IntegerModulo<n> a);

template<typename T>
void TestEquality(T const& low, T const& high);

template<typename T>
void TestOrder(T const& low, T const& high);

template<typename T>
void TestAdditiveGroup(T const& zero, T const& a, T const& b, T const& c,
                       std::int64_t min_ulps = 0,
                       std::int64_t max_ulps = 0);

template<typename T, typename Operation, typename Inverse>
void TestGroup(T const& identity, T const& a, T const& b, T const& c,
               Operation operation, Inverse inverse,
               std::int64_t min_ulps = 0,
               std::int64_t max_ulps = 0);

template<typename T>
void TestAbelianMultiplicativeGroup(
    T const& one, T const& a, T const& b, T const& c,
    std::int64_t min_ulps = 0,
    std::int64_t max_ulps = 0);

template<typename T>
void TestNonAbelianMultiplicativeGroup(
    T const& one, T const& a, T const& b, T const& c,
    std::int64_t min_ulps = 0,
    std::int64_t max_ulps = 0);

template<typename Map, typename Scalar, typename U, typename V>
void TestBilinearMap(Map const& map, U const& u1, U const& u2, V const& v1,
                     V const& v2, Scalar const& λ,
                     std::int64_t min_ulps = 0,
                     std::int64_t max_ulps = 0);

template<typename Map, typename Scalar, typename U>
void TestSymmetricBilinearMap(Map const& map, U const& u1, U const& u2,
                              U const& v1, U const& v2, Scalar const& λ,
                              std::int64_t min_ulps = 0,
                              std::int64_t max_ulps = 0);

template<typename Map, typename Scalar, typename U>
void TestSymmetricPositiveDefiniteBilinearMap(
    Map const& map, U const& u1, U const& u2,
    U const& v1, U const& v2, Scalar const& λ,
    std::int64_t min_ulps = 0,
    std::int64_t max_ulps = 0);

template<typename Map, typename Scalar, typename U>
void TestAlternatingBilinearMap(Map const& map, U const& u1, U const& u2,
                                U const& v1, U const& v2, Scalar const& λ,
                                std::int64_t min_ulps = 0,
                                std::int64_t max_ulps = 0);

template<typename Map, typename Scalar, typename U>
void TestLieBracket(Map const& map, U const& u1, U const& u2,
                    U const& v1, U const& v2, Scalar const& λ,
                    std::int64_t min_ulps = 0,
                    std::int64_t max_ulps = 0);

template<typename Vector, typename Scalar>
void TestVectorSpace(Vector const& nullVector, Vector const& u, Vector const& v,
                     Vector const& w, Scalar const& zero, Scalar const& unit,
                     Scalar const& α, Scalar const& β,
                     std::int64_t min_ulps = 0,
                     std::int64_t max_ulps = 0);

template<typename Vector, typename Scalar, typename Map>
void TestInnerProductSpace(Map const& map, Vector const& nullVector,
                           Vector const& u, Vector const& v, Vector const& w,
                           Vector const& a, Scalar const& zero,
                           Scalar const& unit, Scalar const& α,
                           Scalar const& β,
                           std::int64_t min_ulps = 0,
                           std::int64_t max_ulps = 0);

template<typename T>
void TestField(T const& zero, T const& one,
               T const& a, T const& b, T const& c, T const& x, T const& y,
               std::int64_t min_ulps = 0,
               std::int64_t max_ulps = 0);

template<typename T>
void TestSkewField(T const& zero, T const& one,
                   T const& a, T const& b, T const& c, T const& x, T const& y,
                   std::int64_t min_ulps = 0,
                   std::int64_t max_ulps = 0);

}  // export
}  // namespace internal

export using internal::IntegerModulo;
export using internal::TestAbelianMultiplicativeGroup;
export using internal::TestAdditiveGroup;
export using internal::TestAlternatingBilinearMap;
export using internal::TestBilinearMap;
export using internal::TestEquality;
export using internal::TestField;
export using internal::TestGroup;
export using internal::TestInnerProductSpace;
export using internal::TestLieBracket;
export using internal::TestNonAbelianMultiplicativeGroup;
export using internal::TestOrder;
export using internal::TestSkewField;
export using internal::TestSymmetricBilinearMap;
export using internal::TestSymmetricPositiveDefiniteBilinearMap;
export using internal::TestVectorSpace;

}  // namespace _algebra
}  // namespace testing_utilities
}  // namespace principia

#include "testing_utilities/algebra_body.hpp"
