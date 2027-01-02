export module principia.geometry.diagonalization;

import std;

import "absl/log/log.h";

import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.r3x3_matrix;
import principia.geometry.rotation;
import principia.geometry.symmetric_bilinear_form;
import principia.numerics.elementary_functions;
import principia.quantities.concepts;
import principia.quantities.quantities;

namespace principia {
namespace geometry {
namespace _diagonalization {
namespace internal {

using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_symmetric_bilinear_form;
using namespace principia::quantities::_concepts;
using namespace principia::quantities::_quantities;

export {

// The eigensystem for a form is described by (1) the form in its eigenbasis,
// which gives the eigenvalues; and (2) a rotation from the current basis to the
// eigenbasis, which gives the eigenvectors.  The eigenvalues are in increasing
// order.
template<typename Eigenframe, quantity Scalar, typename Frame, int rank>
struct Eigensystem {
  SymmetricBilinearForm<Scalar, MultivectorTag, Eigenframe, Rank<rank>> form;
  Rotation<Eigenframe, Frame> rotation;
};

// Computes a form equivalent to the current one but diagonalized with
// increasing eigenvalues.
template<typename Eigenframe, quantity Scalar, typename Frame, int rank>
Eigensystem<Eigenframe, Scalar, Frame, rank> Diagonalize(
    SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>> const&
        form);

// Returns true if the form is the result of a diagonalization: its matrix is
// diagonal and the diagonal elements are increasing.
template<quantity Scalar, typename Frame, int rank>
bool IsDiagonalized(
    SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>> const&
        form);

// Returns a normalized multivector in the direction of the principal axis of
// the form, i.e., the eigenvector with the largest eigenvalue.  If this
// operation is executed many times, it is more efficient to call `Diagonalize`
// and use the resulting `Eigensystem`.
template<quantity Scalar, typename Frame, int rank>
Multivector<double, Frame, rank> PrincipalAxis(
    SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>> const&
        form);

// Always returns 1.
template<quantity Scalar>
double PrincipalAxis(SymmetricBilinearForm<Scalar, QuantityTag> const& form);

}  // export
}  // namespace internal

export using internal::Diagonalize;
export using internal::IsDiagonalized;
export using internal::PrincipalAxis;

}  // namespace _diagonalization
}  // namespace geometry
}  // namespace principia

#include "geometry/diagonalization_body.hpp"
