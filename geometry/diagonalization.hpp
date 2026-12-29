#pragma once

#include "geometry/grassmann.hpp"
#include "geometry/rotation.hpp"
#include "geometry/symmetric_bilinear_form.hpp"

namespace principia {
namespace geometry {
namespace _diagonalization {
namespace internal {

using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_symmetric_bilinear_form;

// The eigensystem for a form is described by (1) the form in its eigenbasis,
// which gives the eigenvalues; and (2) a rotation from the current basis to the
// eigenbasis, which gives the eigenvectors.  The eigenvalues are in increasing
// order.
template<typename Eigenframe>
struct Eigensystem {
  SymmetricBilinearForm<Scalar, MultivectorTag, Eigenframe, Rank<rank>> form;
  Rotation<Eigenframe, Frame> rotation;
};

// Computes a form equivalent to the current one but diagonalized with
// increasing eigenvalues.
template<typename Eigenframe>
Eigensystem<Eigenframe> Diagonalize();

// Returns true if the form is the result of a diagonalization: its matrix is
// diagonal and the diagonal elements are increasing.
bool IsDiagonalized();

// Returns a normalized multivector in the direction of the principal axis of
// the form, i.e., the eigenvector with the largest eigenvalue.  If this
// operation is executed many times, it is more efficient to call `Diagonalize`
// and use the resulting `Eigensystem`.
Multivector<double, Frame, rank> PrincipalAxis();

}  // namespace internal
}  // namespace _diagonalization
}  // namespace geometry
}  // namespace principia
