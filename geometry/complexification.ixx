export module principia.geometry.complexification;

import std;

import principia.base.algebra;
import principia.geometry.hilbert;
import principia.numerics.elementary_functions;

namespace principia {
namespace geometry {
namespace _complexification {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::geometry::_hilbert;

export {

template<typename Vector>
class Complexification {
 public:
  Complexification() = default;
  template<typename V>
    requires(std::is_convertible_v<V, Vector>)
  Complexification(V const& real_part);  // NOLINT(runtime/explicit)
  Complexification(Vector const& real_part, Vector const& imaginary_part);

  friend bool operator==(Complexification const& left,
                         Complexification const& right) = default;
  friend bool operator!=(Complexification const& left,
                         Complexification const& right) = default;

  template<typename R>
  Complexification& operator+=(R const& right);
  template<typename R>
  Complexification& operator-=(R const& right);
  template<typename R>
  Complexification& operator*=(R const& right);
  template<typename R>
  Complexification& operator/=(R const& right);

  Vector const& real_part() const;
  Vector const& imaginary_part() const;

  Complexification Conjugate() const;

  Norm²Type<Vector> Norm²() const;
  NormType<Vector> Norm() const;

 private:
  Vector real_part_{};
  Vector imaginary_part_{};
};

template<typename Vector>
Complexification<Vector> operator+(Complexification<Vector> const& right);
template<typename Vector>
Complexification<Vector> operator-(Complexification<Vector> const& right);

template<typename L, typename Vector>
Complexification<Sum<L, Vector>> operator+(
    L const& left,
    Complexification<Vector> const& right);
template<typename Vector, typename R>
Complexification<Sum<Vector, R>> operator+(
    Complexification<Vector> const& left,
    R const& right);
template<typename Vector>
Complexification<Vector> operator+(
    Complexification<Vector> const& left,
    Complexification<Vector> const& right);
template<typename L, typename Vector>
Complexification<Difference<L, Vector>> operator-(
    L const& left,
    Complexification<Vector> const& right);
template<typename Vector, typename R>
Complexification<Difference<Vector, R>> operator-(
    Complexification<Vector> const& left,
    R const& right);
template<typename Vector>
Complexification<Vector> operator-(
    Complexification<Vector> const& left,
    Complexification<Vector> const& right);

template<typename L, typename RVector>
Complexification<Product<L, RVector>> operator*(
    L const& left,
    Complexification<RVector> const& right);
template<typename LVector, typename R>
Complexification<Product<LVector, R>> operator*(
    Complexification<LVector> const& left,
    R const& right);
// TODO(egg): Numerical analysis.
template<typename LVector, typename RVector>
Complexification<Product<LVector, RVector>> operator*(
    Complexification<LVector> const& left,
    Complexification<RVector> const& right);

// TODO(egg): Numerical analysis.
template<typename L, typename RVector>
Complexification<Quotient<L, RVector>> operator/(
    L const& left,
    Complexification<RVector> const& right);
template<typename LVector, typename R>
Complexification<Quotient<LVector, R>> operator/(
    Complexification<LVector> const& left,
    R const& right);
// TODO(egg): Numerical analysis.
template<typename LVector, typename RVector>
Complexification<Quotient<LVector, RVector>> operator/(
    Complexification<LVector> const& left,
    Complexification<RVector> const& right);

// The Hermitian inner product.
template<typename LVector, typename RVector>
Complexification<InnerProductType<LVector, RVector>> InnerProduct(
    Complexification<LVector> const& left,
    Complexification<RVector> const& right);

template<typename Vector>
std::ostream& operator<<(std::ostream& out, Complexification<Vector> const& z);

}  // export
}  // namespace internal

export using internal::Complexification;

}  // namespace _complexification
}  // namespace geometry
}  // namespace principia

#include "geometry/complexification_body.hpp"
