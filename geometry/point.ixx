export module principia.geometry.point;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "serialization/geometry.pb.h";

import principia.base.algebra;
import principia.base.concepts;
import principia.base.not_constructible;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.numerics.elementary_functions;
import principia.numerics.fma;
import principia.quantities.concepts;
import principia.quantities.quantities;

namespace principia {
namespace geometry {
namespace _point {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_concepts;
using namespace principia::base::_not_null;
using namespace principia::numerics::_fma;
using namespace principia::quantities::_concepts;

export {

// Point<Vector> is an affine space on the vector space Vector.
template<typename Vector>
class Point final {
  // This cannot be a constraint, as it would lead to recursive instantation of
  // Position, which is used in Frame.
  static_assert(additive_group<Vector>);

 public:
  constexpr Point();

  constexpr Point(Point const& other) = default;
  constexpr Point(Point&& other) = default;
  Point& operator=(Point const& other) = default;
  Point& operator=(Point&& other) = default;

  constexpr friend bool operator==(Point const& left,
                                   Point const& right) = default;
  constexpr friend bool operator!=(Point const& left,
                                   Point const& right) = default;
  // Do not default this operator as it causes VS 2026 to generate an
  // out-of-line call for comparisons.
  template<typename V>
  constexpr friend auto operator<=>(Point<V> const& left, Point<V> const& right)
    requires convertible_to_quantity<V>;

  constexpr Vector operator-(Point const& from) const;

  constexpr Point operator+(Vector const& translation) const;
  constexpr Point operator-(Vector const& translation) const;

  Point& operator+=(Vector const& translation);
  Point& operator-=(Vector const& translation);

  void WriteToMessage(not_null<serialization::Point*> message) const;
  static Point ReadFromMessage(serialization::Point const& message)
    requires serializable<Vector>;

 private:
  // This constructor allows for C++11 functional constexpr operators, and
  // possibly move-magic.
  // TODO(egg): We may want to reconsider this after we truly have C++14.
  constexpr explicit Point(Vector const& coordinates);

  Vector coordinates_;

  template<typename V>
  friend constexpr Point<V> operator+(V const& translation,
                                      Point<V> const& point);
  template<typename L, typename R>
  friend Point<Product<L, R>> FusedMultiplyAdd(L const& a, R const& b,
                                               Point<Product<L, R>> const& c);
  template<typename L, typename R>
  friend Point<Product<L, R>> FusedNegatedMultiplyAdd(
      L const& a, R const& b, Point<Product<L, R>> const& c);

  template<convertible_to_quantity V>
  friend constexpr Point<V> NextUp(Point<V> x);
  template<convertible_to_quantity V>
  friend constexpr Point<V> NextDown(Point<V> x);

  template<typename V>
  friend bool IsFinite(Point<V> const& point);
  template<typename V>
  friend std::string DebugString(Point<V> const& point);
};

template<typename Vector>
constexpr auto operator<=>(Point<Vector> const& left,
                           Point<Vector> const& right)
  requires convertible_to_quantity<Vector>;

template<typename Vector>
constexpr Point<Vector> operator+(Vector const& translation,
                                  Point<Vector> const& point);

template<typename L, typename R>
Point<Product<L, R>> FusedMultiplyAdd(L const& a,
                                      R const& b,
                                      Point<Product<L, R>> const& c);
template<typename L, typename R>
Point<Product<L, R>> FusedNegatedMultiplyAdd(L const& a,
                                             R const& b,
                                             Point<Product<L, R>> const& c);

template<convertible_to_quantity Vector>
constexpr Point<Vector> NextUp(Point<Vector> x);
template<convertible_to_quantity Vector>
constexpr Point<Vector> NextDown(Point<Vector> x);

template<typename Vector>
bool IsFinite(Point<Vector> const& point);

template<typename Vector>
std::string DebugString(Point<Vector> const& point);

template<typename Vector>
std::ostream& operator<<(std::ostream& out, Point<Vector> const& point);

}  // export
}  // namespace internal

export using internal::Point;

}  // namespace _point
}  // namespace geometry
}  // namespace principia

#include "geometry/point_body.hpp"
