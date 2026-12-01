export module principia.numerics.чебышёв_lobatto;

import std;

import "absl/log/check.h";
import "absl/log/log.h";

import principia.numerics.fma;
import principia.numerics.sin_cos;
import principia.quantities.numbers;
import principia.quantities.si;

namespace principia {
namespace numerics {
namespace _чебышёв_lobatto {
namespace internal {
export {

// Returns the Чебышёв-Lobatto point Cos(πk/N).  Should only be called with odd
// k (values for even k should be obtained for N/2).
template<int N>
double ЧебышёвLobattoPoint(std::int64_t k);

}  // export
}  // namespace internal

export using internal::ЧебышёвLobattoPoint;

}  // namespace _чебышёв_lobatto
}  // namespace numerics
}  // namespace principia

#include "numerics/чебышёв_lobatto_body.hpp"
