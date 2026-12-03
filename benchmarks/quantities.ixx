export module principia.benchmarks.quantities;

import std;

import principia.numerics.elementary_functions;
import principia.quantities.named_quantities;
import principia.quantities.numbers;
import principia.quantities.si;

namespace principia {
namespace benchmarks {
namespace _quantities {
namespace internal {

using namespace principia::quantities::_named_quantities;

export {

inline void DimensionfulDiscreteCosineTransform(std::vector<Momentum>& result);

inline void DoubleDiscreteCosineTransform(std::vector<double>& result);

}  // export
}  // namespace internal

export using internal::DimensionfulDiscreteCosineTransform;
export using internal::DoubleDiscreteCosineTransform;

}  // namespace _quantities
}  // namespace benchmarks
}  // namespace principia

#include "benchmarks/quantities_body.hpp"
