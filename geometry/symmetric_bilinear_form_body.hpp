#pragma once

#include "geometry/symmetric_bilinear_form.hpp"

#include <algorithm>
#include <limits>
#include <string>
#include <utility>

#include "numerics/elementary_functions.hpp"

namespace principia {
namespace geometry {
namespace _symmetric_bilinear_form {
namespace internal {

using namespace principia::numerics::_elementary_functions;

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
SymmetricBilinearForm(
    R3x3Matrix<Scalar> const& matrix)
    : matrix_(matrix) {
  DCHECK_EQ(matrix_(0, 1), matrix_(1, 0));
  DCHECK_EQ(matrix_(0, 2), matrix_(2, 0));
  DCHECK_EQ(matrix_(1, 2), matrix_(2, 1));
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
SymmetricBilinearForm(
    R3x3Matrix<Scalar>&& matrix)
    : matrix_(std::move(matrix)) {
  DCHECK_EQ(matrix_(0, 1), matrix_(1, 0));
  DCHECK_EQ(matrix_(0, 2), matrix_(2, 0));
  DCHECK_EQ(matrix_(1, 2), matrix_(2, 1));
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<double, MultivectorTag, Frame, Rank<rank>> const&
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
InnerProductForm() {
  static SymmetricBilinearForm<double, MultivectorTag, Frame, Rank<rank>> const
      form(R3x3Matrix<double>::Identity());
  return form;
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>&
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
operator+=(SymmetricBilinearForm const& right) {
  return *this = *this + right;
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>&
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
operator-=(SymmetricBilinearForm const& right) {
  return *this = *this - right;
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>&
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
operator*=(double const right) {
  return *this = *this * right;
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>&
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
operator/=(double const right) {
  return *this = *this / right;
}

template<quantity Scalar, typename Frame, int rank>
R3x3Matrix<Scalar> const&
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
coordinates() const {
  return matrix_;
}

template<quantity Scalar, typename Frame, int rank>
template<quantity LScalar, quantity RScalar>
Product<Scalar, Product<LScalar, RScalar>>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
operator()(Multivector<LScalar, Frame, rank> const& left,
           Multivector<RScalar, Frame, rank> const& right) const {
  return InnerProduct(left, (*this)(_, right));
}

template<quantity Scalar, typename Frame, int rank>
template<quantity LScalar>
Multivector<Product<Scalar, LScalar>, Frame, rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::operator()(
    Multivector<LScalar, Frame, rank> const& left,
    MathematicalParameterPlaceholder) const {
  return Multivector<Product<Scalar, LScalar>, Frame, rank>(
      matrix_ * left.coordinates());
}

template<quantity Scalar, typename Frame, int rank>
template<quantity RScalar>
Multivector<Product<Scalar, RScalar>, Frame, rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::operator()(
    MathematicalParameterPlaceholder,
    Multivector<RScalar, Frame, rank> const& right) const {
  return Multivector<Product<Scalar, RScalar>, Frame, rank>(
      matrix_ * right.coordinates());
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<2>>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
Anticommutator() const requires(rank == 1) {
  return SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<2>>(
      matrix_.Trace() * R3x3Matrix<double>::Identity() - matrix_);
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<1>>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
AnticommutatorInverse() const requires(rank == 2) {
  return SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<1>>(
      -matrix_ + matrix_.Trace() * R3x3Matrix<double>::Identity() / 2);
}


template<quantity Scalar, typename Frame, int rank>
void SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
WriteToMessage(not_null<serialization::SymmetricBilinearForm*> message) const {
  Frame::WriteToMessage(message->mutable_frame());
  matrix_.WriteToMessage(message->mutable_matrix());
}

template<quantity Scalar, typename Frame, int rank>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>
SymmetricBilinearForm<Scalar, MultivectorTag, Frame, Rank<rank>>::
ReadFromMessage(serialization::SymmetricBilinearForm const& message)
  requires serializable<Frame>{
  Frame::ReadFromMessage(message.frame());
  return SymmetricBilinearForm(
      R3x3Matrix<Scalar>::ReadFromMessage(message.matrix()));
}

template<quantity Scalar>
SymmetricBilinearForm<Scalar, QuantityTag>::SymmetricBilinearForm(
    Scalar const& coordinates) : coordinates_(coordinates) {}

template<quantity Scalar>
SymmetricBilinearForm<double, QuantityTag> const&
SymmetricBilinearForm<Scalar, QuantityTag>::InnerProductForm() {
  static SymmetricBilinearForm<double, QuantityTag> const form(1);
  return form;
}

template<quantity Scalar>
SymmetricBilinearForm<Scalar, QuantityTag>&
SymmetricBilinearForm<Scalar, QuantityTag>::operator+=(
    SymmetricBilinearForm const& right) {
  return *this = *this + right;
}

template<quantity Scalar>
SymmetricBilinearForm<Scalar, QuantityTag>&
SymmetricBilinearForm<Scalar, QuantityTag>::operator-=(
    SymmetricBilinearForm const& right) {
  return *this = *this - right;
}

template<quantity Scalar>
SymmetricBilinearForm<Scalar, QuantityTag>&
SymmetricBilinearForm<Scalar, QuantityTag>::operator*=(
    double const right) {
  return *this = *this * right;
}

template<quantity Scalar>
SymmetricBilinearForm<Scalar, QuantityTag>&
SymmetricBilinearForm<Scalar, QuantityTag>::operator/=(
    double const right) {
  return *this = *this / right;
}

template<quantity Scalar>
Scalar const&
SymmetricBilinearForm<Scalar, QuantityTag>::coordinates() const {
  return coordinates_;
}

template<quantity Scalar>
template<quantity LScalar, quantity RScalar>
Product<Scalar, Product<LScalar, RScalar>>
SymmetricBilinearForm<Scalar, QuantityTag>::operator()(
    LScalar const& left,
    RScalar const& right) const {
  return coordinates_ * left * right;
}

template<quantity Scalar>
template<quantity LScalar>
Product<Scalar, LScalar> SymmetricBilinearForm<Scalar, QuantityTag>::operator()(
    LScalar const& left,
    MathematicalParameterPlaceholder) const {
  return coordinates_ * left;
}

template<quantity Scalar>
template<quantity RScalar>
Product<Scalar, RScalar> SymmetricBilinearForm<Scalar, QuantityTag>::operator()(
    MathematicalParameterPlaceholder,
    RScalar const& right) const {
  return coordinates_ * right;
}


template<quantity Scalar, typename Tag, typename... Parameters>
SymmetricBilinearForm<Scalar, Tag, Parameters...> operator+(
    SymmetricBilinearForm<Scalar, Tag, Parameters...> const& right) {
  return SymmetricBilinearForm<Scalar, Tag, Parameters...>(
      right.coordinates());
}

template<quantity Scalar, typename Tag, typename... Parameters>
SymmetricBilinearForm<Scalar, Tag, Parameters...> operator-(
    SymmetricBilinearForm<Scalar, Tag, Parameters...> const& right) {
  return SymmetricBilinearForm<Scalar, Tag, Parameters...>(
      -right.coordinates());
}

template<quantity Scalar, typename Tag, typename... Parameters>
SymmetricBilinearForm<Scalar, Tag, Parameters...> operator+(
    SymmetricBilinearForm<Scalar, Tag, Parameters...> const& left,
    SymmetricBilinearForm<Scalar, Tag, Parameters...> const& right) {
  return SymmetricBilinearForm<Scalar, Tag, Parameters...>(
      left.coordinates() + right.coordinates());
}

template<quantity Scalar, typename Tag, typename... Parameters>
SymmetricBilinearForm<Scalar, Tag, Parameters...> operator-(
    SymmetricBilinearForm<Scalar, Tag, Parameters...> const& left,
    SymmetricBilinearForm<Scalar, Tag, Parameters...> const& right) {
  return SymmetricBilinearForm<Scalar, Tag, Parameters...>(
      left.coordinates() - right.coordinates());
}

template<convertible_to_quantity LScalar,
         quantity RScalar,
         typename Tag, typename... Parameters>
SymmetricBilinearForm<Product<LScalar, RScalar>, Tag, Parameters...>
operator*(LScalar const left,
          SymmetricBilinearForm<RScalar, Tag, Parameters...> const& right) {
  return SymmetricBilinearForm<Product<LScalar, RScalar>,
                               Tag,
                               Parameters...>(left * right.coordinates());
}

template<quantity LScalar,
         convertible_to_quantity RScalar,
         typename Tag, typename... Parameters>
SymmetricBilinearForm<Product<LScalar, RScalar>, Tag, Parameters...>
operator*(SymmetricBilinearForm<LScalar, Tag, Parameters...> const& left,
          RScalar const right) {
  return SymmetricBilinearForm<Product<LScalar, RScalar>,
                               Tag,
                               Parameters...>(left.coordinates() * right);
}

template<quantity LScalar,
         convertible_to_quantity RScalar,
         typename Tag, typename... Parameters>
SymmetricBilinearForm<Quotient<LScalar, RScalar>, Tag, Parameters...>
operator/(SymmetricBilinearForm<LScalar, Tag, Parameters...> const& left,
          RScalar const right) {
  return SymmetricBilinearForm<Quotient<LScalar, RScalar>,
                               Tag,
                               Parameters...>(left.coordinates() / right);
}

template<quantity LScalar, quantity RScalar, typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> operator*(
    SymmetricBilinearForm<
        LScalar, MultivectorTag, Frame, Rank<rank>> const& left,
    Multivector<RScalar, Frame, rank> const& right) {
  return Multivector<Product<LScalar, RScalar>, Frame, rank>(
      left.coordinates() * right.coordinates());
}

template<quantity LScalar, quantity RScalar, typename Frame, int rank>
Multivector<Product<LScalar, RScalar>, Frame, rank> operator*(
    Multivector<LScalar, Frame, rank> const& left,
    SymmetricBilinearForm<
        RScalar, MultivectorTag, Frame, Rank<rank>> const& right) {
  return Multivector<Product<LScalar, RScalar>, Frame, rank>(
      left.coordinates() * right.coordinates());
}

template<quantity LScalar, quantity RScalar, typename Frame, int rank>
Multivector<Quotient<LScalar, RScalar>, Frame, rank> operator/(
    Multivector<LScalar, Frame, rank> const& left,
    SymmetricBilinearForm<
        RScalar, MultivectorTag, Frame, Rank<rank>> const& right) {
  return Multivector<Quotient<LScalar, RScalar>, Frame, rank>(
      right.coordinates().Solve(left.coordinates()));
}

template<quantity LScalar, quantity RScalar, typename Frame>
SymmetricBilinearForm<Product<LScalar, RScalar>,
                      MultivectorTag, Frame, Rank<1>>
SymmetricProduct(Vector<LScalar, Frame> const& left,
                 Vector<RScalar, Frame> const& right) {
  auto const& left_coordinates = left.coordinates();
  auto const& right_coordinates = right.coordinates();
  return SymmetricBilinearForm<Product<LScalar, RScalar>,
                               MultivectorTag, Frame, Rank<1>>(
      0.5 * (KroneckerProduct(left_coordinates, right_coordinates) +
             KroneckerProduct(right_coordinates, left_coordinates)));
}

template<quantity LScalar, quantity RScalar>
SymmetricBilinearForm<Product<LScalar, RScalar>, QuantityTag>
SymmetricProduct(LScalar const& left, RScalar const& right) {
  return SymmetricBilinearForm<Product<LScalar, RScalar>, QuantityTag>(
      left * right);
}

template<quantity Scalar, typename Frame>
SymmetricBilinearForm<Square<Scalar>, MultivectorTag, Frame, Rank<1>>
SymmetricSquare(Vector<Scalar, Frame> const& vector) {
  auto const& coordinates = vector.coordinates();
  return SymmetricBilinearForm<Square<Scalar>,
                               MultivectorTag, Frame, Rank<1>>(
      KroneckerProduct(coordinates, coordinates));
}

template<quantity Scalar>
SymmetricBilinearForm<Square<Scalar>, QuantityTag>
SymmetricSquare(Scalar const& quantity) {
  return SymmetricBilinearForm<Square<Scalar>, QuantityTag>(Pow<2>(quantity));
}

template<quantity LScalar, quantity RScalar, typename Frame>
Bivector<Product<LScalar, RScalar>, Frame> Anticommutator(
    SymmetricBilinearForm<
        LScalar, MultivectorTag, Frame, Rank<1>> const& form,
    Bivector<RScalar, Frame> const& bivector) {
  auto const& form_coordinates = form.coordinates();
  auto const& bivector_coordinates = bivector.coordinates();
  return Bivector<Product<LScalar, RScalar>, Frame>(
      form_coordinates.Trace() * bivector_coordinates -
      form_coordinates * bivector_coordinates);
}

template<quantity Scalar, typename Tag, typename... Parameters>
std::string DebugString(
    SymmetricBilinearForm<Scalar, Tag, Parameters...> const& form) {
  return DebugString(form.coordinates());
}

template<quantity Scalar, typename Tag, typename... Parameters>
std::ostream& operator<<(
    std::ostream& out,
    SymmetricBilinearForm<Scalar, Tag, Parameters...> const& form) {
  out << form.coordinates();
  return out;
}

}  // namespace internal
}  // namespace _symmetric_bilinear_form
}  // namespace geometry
}  // namespace principia
