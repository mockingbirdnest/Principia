export module principia.testing_utilities.numerics_matchers;

import std;

import "gmock/gmock.h";

import principia.base.algebra;
import principia.testing_utilities.numerics;

namespace principia {
namespace testing_utilities {
namespace _numerics_matchers {
namespace internal {

using ::testing::Matcher;
using namespace principia::base::_algebra;

export {

template<typename Value>
Matcher<Value> DifferenceFrom(
    Value const& expected,
    Matcher<Difference<Value>> const& error_matcher);

template<typename Value, typename ErrorMatcher>
Matcher<Value> AbsoluteErrorFrom(Value const& expected,
                                 ErrorMatcher const& error_matcher);

template<typename Value>
Matcher<Value> RelativeErrorFrom(Value const& expected,
                                 Matcher<double> const& error_matcher);

}  // export
}  // namespace internal

export using internal::AbsoluteErrorFrom;
export using internal::DifferenceFrom;
export using internal::RelativeErrorFrom;

}  // namespace _numerics_matchers
}  // namespace testing_utilities
}  // namespace principia

#include "testing_utilities/numerics_matchers_body.hpp"
