export module principia.numerics.combinatorics;

import std;

namespace principia {
namespace numerics {
namespace _combinatorics {
namespace internal {
export {

// n choose k.
constexpr std::int64_t Binomial(std::int64_t n, std::int64_t k);

constexpr std::int64_t DoubleFactorial(std::int64_t n);

constexpr std::int64_t Factorial(std::int64_t n);

constexpr std::int64_t FallingFactorial(std::int64_t n, std::int64_t k);

constexpr std::int64_t KroneckerDelta(std::int64_t i, std::int64_t j);

}  // export
}  // namespace internal

export using internal::Binomial;
export using internal::DoubleFactorial;
export using internal::Factorial;
export using internal::FallingFactorial;
export using internal::KroneckerDelta;

}  // namespace _combinatorics
}  // namespace numerics
}  // namespace principia

#include "numerics/combinatorics_body.hpp"
