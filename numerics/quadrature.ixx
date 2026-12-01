export module principia.numerics.quadrature;

import std;

import "absl/log/check.h";
import "absl/log/log.h";

import principia.base.algebra;
import principia.base.bits;
import principia.geometry.hilbert;
import principia.numerics.fast_fourier_transform;
import principia.numerics.gauss_legendre_weights;
import principia.numerics.legendre_roots;
import principia.numerics.чебышёв_lobatto;
import principia.quantities.named_quantities;
import principia.quantities.numbers;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace numerics {
namespace _quadrature {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

template<int points, typename Argument, typename Function>
Primitive<std::invoke_result_t<Function, Argument>, Argument> GaussLegendre(
    Function const& f,
    Argument const& lower_bound,
    Argument const& upper_bound);

// Computes a Clenshaw-Curtis quadrature on 2ᵖ + 1 points for successive p until
// the tolerance is satisfied.  The client controls the accuracy of the result
// using `max_relative_error` (returns when the relative error on the result is
// estimated to be less that the specified value) and `max_points` (returns when
// the number of points would exceed the specified value).
template<int initial_points = 3, typename Argument, typename Function>
Primitive<std::invoke_result_t<Function, Argument>, Argument>
AutomaticClenshawCurtis(
    Function const& f,
    Argument const& lower_bound,
    Argument const& upper_bound,
    std::optional<double> max_relative_error,
    std::optional<int> max_points);

// `points` must be of the form 2ᵖ + 1 for some p ∈ ℕ.  Returns the
// Clenshaw-Curtis quadrature of f with the given number of points.
template<int points, typename Argument, typename Function>
Primitive<std::invoke_result_t<Function, Argument>, Argument> ClenshawCurtis(
    Function const& f,
    Argument const& lower_bound,
    Argument const& upper_bound);

// Computes a heuristic for the maximum number of points for an oscillating
// function.
std::optional<int> MaxPointsHeuristicsForAutomaticClenshawCurtis(
    AngularFrequency const& max_ω,
    Time const& Δt,
    int min_points_overall,
    int points_per_period);

template<typename Argument, typename Function>
Primitive<std::invoke_result_t<Function, Argument>, Argument> Midpoint(
    Function const& f,
    Argument const& lower_bound,
    Argument const& upper_bound,
    int intervals);

}  // export
}  // namespace internal

export using internal::AutomaticClenshawCurtis;
export using internal::GaussLegendre;
export using internal::MaxPointsHeuristicsForAutomaticClenshawCurtis;
export using internal::Midpoint;

}  // namespace _quadrature
}  // namespace numerics
}  // namespace principia

#include "numerics/quadrature_body.hpp"
