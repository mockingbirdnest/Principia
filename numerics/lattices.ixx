export module principia.numerics.lattices;

import std;

import "absl/log/check.h";

import principia.base.algebra;
import principia.base.multiprecision;
import principia.base.tags;
import principia.numerics.concepts;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.numerics.matrix_computations;
import principia.numerics.matrix_views;
import principia.numerics.transposed_view;
import principia.numerics.unbounded_arrays;
import principia.quantities.concepts;

namespace principia {
namespace numerics {
namespace _lattices {
namespace internal {

using namespace principia::numerics::_concepts;

export {

// In this function, the base of the lattice is in *columns*.  This differs from
// usual conventions, and is due to the fact that our QR factorization returns
// orthogonal *columns*.
template<typename Matrix>
  requires two_dimensional<Matrix>
Matrix LenstraLenstraLovász(Matrix const& L);

// Same convention as above, but using a more efficient algorithm.
template<typename Matrix>
  requires two_dimensional<Matrix>
Matrix NguyễnStehlé(Matrix const& L);

}  // export
}  // namespace internal

export using internal::LenstraLenstraLovász;
export using internal::NguyễnStehlé;

}  // namespace _lattices
}  // namespace numerics
}  // namespace principia

#include "numerics/lattices_body.hpp"
