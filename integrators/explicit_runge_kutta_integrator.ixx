import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/status/status.h";
import "serialization/integrators.pb.h";

import principia.base.for_all_of;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.sign;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.quantities.quantities;

// The files containing the tree of of child classes of `Integrator` must be
// included in the order of inheritance to avoid circular dependencies.  This
// class will end up being reincluded as part of the implementation of its
// parent.
#ifndef PRINCIPIA_INTEGRATORS_INTEGRATORS_HPP_
import "integrators/integrators.hpp";
#else
#ifndef PRINCIPIA_INTEGRATORS_EXPLICIT_RUNGE_KUTTA_INTEGRATOR_HPP_
#define PRINCIPIA_INTEGRATORS_EXPLICIT_RUNGE_KUTTA_INTEGRATOR_HPP_

namespace principia {
namespace integrators {
namespace _explicit_runge_kutta_integrator {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::base::_traits;
using namespace principia::integrators::_integrators;
using namespace principia::integrators::_ordinary_differential_equations;
using namespace principia::numerics::_fixed_arrays;

export {

// This class solves ordinary differential equations of the form q′ = f(q, t)
// using a Runge-Kutta method.  We follow the standard conventions for the
// coefficients, i.e.,
//   c for the nodes;
//   a for the Runge-Kutta matrix;
//   b̂ for the weights of the high-order method;
//   b for the weights of the low-order method;
// See [DP86] for an example.

// In the implementation, we follow [DP807] in calling the results of the
// right-hand-side evaluations fᵢ (this quantity is not named in [DP86]).
// The order of the template parameters follow the notation of [DP86], whose
// RKq(p)s[F]X has higher order q, lower order p, comprises s stages, and has
// the first-same-as-last property.

template<typename Method, typename ODE_>
class ExplicitRungeKuttaIntegrator
    : public FixedStepSizeIntegrator<ODE_> {
 public:
  using ODE = ODE_;
  static_assert(
      is_instance_of_v<ExplicitFirstOrderOrdinaryDifferentialEquation, ODE>);
  using typename Integrator<ODE>::AppendState;

  static constexpr auto order = Method::order;
  static constexpr auto first_same_as_last = Method::first_same_as_last;

  ExplicitRungeKuttaIntegrator();

  ExplicitRungeKuttaIntegrator(
      ExplicitRungeKuttaIntegrator const&) = delete;
  ExplicitRungeKuttaIntegrator(
      ExplicitRungeKuttaIntegrator&&) = delete;
  ExplicitRungeKuttaIntegrator& operator=(
      ExplicitRungeKuttaIntegrator const&) = delete;
  ExplicitRungeKuttaIntegrator& operator=(
      ExplicitRungeKuttaIntegrator&&) = delete;

  class Instance : public FixedStepSizeIntegrator<ODE>::Instance {
   public:
    absl::Status Solve(
        typename ODE::IndependentVariable const& s_final) override;
    ExplicitRungeKuttaIntegrator const& integrator()
        const override;
    not_null<std::unique_ptr<typename Integrator<ODE>::Instance>> Clone()
        const override;

   private:
    Instance(InitialValueProblem<ODE> const& problem,
             AppendState const& append_state,
             typename ODE::IndependentVariableDifference const& step,
             ExplicitRungeKuttaIntegrator const& integrator);

    ExplicitRungeKuttaIntegrator const& integrator_;
    friend class ExplicitRungeKuttaIntegrator;
  };

  not_null<std::unique_ptr<typename Integrator<ODE>::Instance>> NewInstance(
      InitialValueProblem<ODE> const& problem,
      AppendState const& append_state,
      typename ODE::IndependentVariableDifference const& step) const override;

  void WriteToMessage(
      not_null<serialization::FixedStepSizeIntegrator*> message)
      const override;

 private:
  static constexpr auto stages_ = Method::stages;
  static constexpr auto c_ = Method::c;
  static constexpr auto a_ = Method::a;
  static constexpr auto b_ = Method::b;
};

}  // export
}  // namespace internal

template<typename Method, typename ODE>
internal::ExplicitRungeKuttaIntegrator<Method, ODE> const&
ExplicitRungeKuttaIntegrator();

}  // namespace _explicit_runge_kutta_integrator
}  // namespace integrators
}  // namespace principia

#include "integrators/explicit_runge_kutta_integrator_body.hpp"

#endif  // PRINCIPIA_INTEGRATORS_EXPLICIT_RUNGE_KUTTA_INTEGRATOR_HPP_
#endif  // PRINCIPIA_INTEGRATORS_INTEGRATORS_HPP_
