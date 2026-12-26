export module principia.geometry.sign;

import std;

import "absl/log/check.h";
import "base/macros.hpp";  // 🧙 For CONSTEXPR_CHECK.
import "serialization/geometry.pb.h";

import principia.base.not_null;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace geometry {
namespace _sign {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::quantities::_quantities;

export {

// An element of the multiplicative group ({+1, -1}, *). Useful for instance to
// represent the determinant of an orthogonal map.
class Sign final {
 public:
  explicit Sign(double x);

  template<typename Dimensions>
  explicit Sign(Quantity<Dimensions> const& x);

  // The deleted constructor forbids construction from an integer via
  // integer-to-double conversion.  Integers have no signed 0, so this could
  // lead to confusing behaviour.
  template<typename T>
  explicit Sign(T x) = delete;

  constexpr friend bool operator==(Sign left, Sign right) = default;
  constexpr friend bool operator!=(Sign left, Sign right) = default;

  static constexpr Sign Positive();
  static constexpr Sign Negative();

  template<std::integral T>
  static constexpr Sign OfNonZero(T x);

  constexpr bool is_positive() const;
  constexpr bool is_negative() const;

  constexpr Sign operator+() const;
  constexpr Sign operator-() const;

  // Returns ±1.
  constexpr operator int() const;

  void WriteToMessage(not_null<serialization::Sign*> message) const;
  static Sign ReadFromMessage(serialization::Sign const& message);

 private:
  constexpr explicit Sign(bool negative);

  bool negative_;

  friend constexpr Sign operator*(Sign left, Sign right);
  template<typename T>
  friend constexpr T operator*(Sign left, T const& right);
};

constexpr Sign operator*(Sign left, Sign right);

// This operator is applicable to any type that has a unary minus operator.
template<typename T>
constexpr T operator*(Sign left, T const& right);

std::string DebugString(Sign sign);

std::ostream& operator<<(std::ostream& out, Sign sign);

}  // export
}  // namespace internal

export using internal::Sign;

}  // namespace _sign
}  // namespace geometry
}  // namespace principia

#include "geometry/sign_body.hpp"
