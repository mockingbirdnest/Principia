export module principia.testing_utilities.is_near;

import std;

import "absl/log/check.h";
import "gmock/gmock.h";

import principia.numerics.elementary_functions;
import principia.quantities.quantities;
import principia.testing_utilities.approximate_quantity;

namespace principia {
namespace testing_utilities {
namespace _is_near {
namespace internal {

using namespace principia::quantities::_quantities;
using namespace principia::testing_utilities::_approximate_quantity;

export {

template<typename T>
class IsNearMatcher;

// Checks that actual is in the range defined by expected.
template<typename T>
testing::PolymorphicMatcher<IsNearMatcher<T>> IsNear(
    ApproximateQuantity<T> const& expected);

template<typename T>
class IsNearMatcher final {
 public:
  explicit IsNearMatcher(ApproximateQuantity<T> expected);

  template<typename Dimensions>
  bool MatchAndExplain(Quantity<Dimensions> const& actual,
                       testing::MatchResultListener* listener) const;
  bool MatchAndExplain(double actual,
                       testing::MatchResultListener* listener) const;

  void DescribeTo(std::ostream* out) const;
  void DescribeNegationTo(std::ostream* out) const;

 private:
  ApproximateQuantity<T> const expected_;
};

}  // export
}  // namespace internal

export using internal::IsNear;

}  // namespace _is_near
}  // namespace testing_utilities
}  // namespace principia

#include "testing_utilities/is_near_body.hpp"
