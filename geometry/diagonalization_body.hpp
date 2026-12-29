#pragma once

#include "geometry/diagonalization.hpp"

#include <limits>
#include <utility>

#include "geometry/frame.hpp"
#include "geometry/r3x3_matrix.hpp"
#include "numerics/elementary_functions.hpp"

namespace principia {
namespace geometry {
namespace _diagonalization {
namespace internal {

using namespace principia::geometry::_frame;
using namespace principia::geometry::_r3x3_matrix;
using namespace principia::numerics::_elementary_functions;

struct CosSin {
  double cos;
  double sin;
};

// This is J(p, q, θ) in [GV13] section 8.5.1.  This matrix is also called a
// Givens rotation.
inline R3x3Matrix<double> JacobiRotation(int const p,
                                         int const q,
                                         CosSin const& θ) {
  auto const& [c, s] = θ;
  R3x3Matrix<double> J = R3x3Matrix<double>::Identity();
  J(p, p) = c;
  J(q, q) = c;
  J(p, q) = s;
  J(q, p) = -s;
  return J;
};

// See [GV13] section 8.5.2, algorithm 8.5.1.
template<quantity Scalar>
CosSin SymmetricSchurDecomposition2By2(R3x3Matrix<Scalar> const& A,
                                       int const p,
                                       int const q) {
  static Scalar const zero{};
  CosSin θ;
  auto& [c, s] = θ;
  if (A(p, q) != zero) {
    double const τ = (A(q, q) - A(p, p)) / (2 * A(p, q));
    double t;
    if (τ >= 0) {
      t = 1 / (τ + Sqrt(1 + τ * τ));
    } else {
      t = 1 / (τ - Sqrt(1 + τ * τ));
    }
    c = 1 / Sqrt(1 + t * t);
    s = t * c;
  } else {
    θ = {.cos = 1, .sin = 0};
  }
  return θ;
};


template<typename Eigenframe, quantity Scalar, typename Frame, int rank>
Eigensystem<Eigenframe, Scalar, Frame, rank>
Diagonalize(
    SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>> const&
        form) {
  // As a safety measure we limit the number of iterations.  We prefer to exit
  // when the matrix is nearly diagonal, though.
  static constexpr int max_iterations = 16;
  static constexpr double ε = std::numeric_limits<double>::epsilon() / 128;

  // [GV13], Algorithm 8.5.2.
  R3x3Matrix<Scalar> A = form.coordinates();
  Scalar const A_frobenius_norm = A.FrobeniusNorm();
  auto V = R3x3Matrix<double>::Identity();
  for (int k = 0; k < max_iterations; ++k) {
    Scalar max_Apq{};
    int max_p;
    int max_q;

    // Find the largest off-diagonal element and exit if it's small.
    for (int p = 0; p < 3; ++p) {
      for (int q = p + 1; q < 3; ++q) {
        Scalar const abs_Apq = Abs(A(p, q));
        if (abs_Apq >= max_Apq) {
          max_Apq = abs_Apq;
          max_p = p;
          max_q = q;
        }
      }
    }
    if (max_Apq <= ε * A_frobenius_norm) {
      break;
    }

    auto θ = SymmetricSchurDecomposition2By2(A, max_p, max_q);
    auto const J = JacobiRotation(max_p, max_q, θ);
    A = J.Transpose() * A * J;
    V = V * J;
    if (k == max_iterations - 1) {
      LOG(WARNING) << "Difficult diagonalization: " << form.coordinates()
                   << ", stopping with: " << A;
    }
  }

  // Now we must sort the eigenvalues by increasing value and reorder the
  // eigenvectors accordingly.  In doing so, we must track the parity of the
  // basis.
  bool odd = false;
  auto const ᵗV = V.Transpose();
  std::array<Bivector<double, Frame>, 3> v = {
      Bivector<double, Frame>(ᵗV.row_x()),
      Bivector<double, Frame>(ᵗV.row_y()),
      Bivector<double, Frame>(ᵗV.row_z())};

  auto const swap_if_needed = [&](int const i, int const j) {
    if (A(i, i) > A(j, j)) {
      odd = !odd;
      std::swap(A(i, i), A(j, j));
      std::swap(v[i], v[j]);
    }
  };

  // Unrolling a bubble sort.
  swap_if_needed(0, 1);
  swap_if_needed(1, 2);
  swap_if_needed(0, 1);

  if (odd) {
    // This choice is arbitrary but it seems to maintain pretty good
    // compatibility with the old algorithm.
    v[1] *= -1;
  }

  return {SymmetricBilinearForm<Scalar, MultivectorTag, Eigenframe, Rank<rank>>(
              R3x3Matrix<Scalar>::DiagonalMatrix({A(0, 0), A(1, 1), A(2, 2)})),
          Rotation<Eigenframe, Frame>(v[0], v[1], v[2])};
}

template<quantity Scalar, typename Frame, int rank>
bool IsDiagonalized(
    SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>> const&
        form) {
  auto const& matrix = form.coordinates();
  return matrix.IsDiagonalMatrix() &&
         matrix(0, 0) <= matrix(1, 1) &&
         matrix(1, 1) <= matrix(2, 2);
}

template<quantity Scalar, typename Frame, int rank>
Multivector<double, Frame, rank>
PrincipalAxis(
    SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>> const&
        form) {
  using Eigenframe = geometry::_frame::Frame<struct EigenframeTag>;
  auto const eigensystem = Diagonalize<Eigenframe>(form);
  // The last eigenvalue is the largest one.
  return eigensystem.rotation(Multivector<double, Eigenframe, rank>({0, 0, 1}));
}

template<quantity Scalar>
double PrincipalAxis(SymmetricBilinearForm<Scalar, QuantityTag> const& form) {
  return 1.0;
}

}  // namespace internal
}  // namespace _diagonalization
}  // namespace geometry
}  // namespace principia
