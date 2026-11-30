import std;

import "absl/status/status.h";

import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.instant;
import principia.geometry.serialization;
import principia.integrators.cohen_hubbard_oesterwinter;
import principia.integrators.ordinary_differential_equations;
import principia.integrators.starter;  // 🧙 For _starter.
import principia.integrators.symplectic_runge_kutta_nyström_integrator;  // NOLINT
import principia.numerics.double_precision;
import principia.numerics.fixed_arrays;
import principia.quantities.quantities;

// The files containing the tree of of child classes of `Integrator` must be
// included in the order of inheritance to avoid circular dependencies.  This
// class will end up being reincluded as part of the implementation of its
//  parent.
#ifndef PRINCIPIA_INTEGRATORS_INTEGRATORS_HPP_
import "integrators/integrators.hpp";
#else
#ifndef PRINCIPIA_INTEGRATORS_SYMMETRIC_LINEAR_MULTISTEP_INTEGRATOR_HPP_
#define PRINCIPIA_INTEGRATORS_SYMMETRIC_LINEAR_MULTISTEP_INTEGRATOR_HPP_

namespace principia {
namespace integrators {
namespace _symmetric_linear_multistep_integrator {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_not_null;
using namespace principia::base::_traits;
using namespace principia::geometry::_instant;
using namespace principia::integrators::_cohen_hubbard_oesterwinter;
using namespace principia::integrators::_integrators;
using namespace principia::integrators::_ordinary_differential_equations;
using namespace principia::numerics::_double_precision;
using namespace principia::numerics::_fixed_arrays;
using namespace principia::quantities::_quantities;

export {

// This implementation follows [QT90].
template<typename Method, typename ODE_>
class SymmetricLinearMultistepIntegrator
    : public FixedStepSizeIntegrator<ODE_> {
 public:
  using ODE = ODE_;
  static_assert(is_instance_of_v<SpecialSecondOrderDifferentialEquation, ODE>);
  using AppendState = typename Integrator<ODE>::AppendState;

  static constexpr int order = Method::order;

  class Instance : public FixedStepSizeIntegrator<ODE>::Instance {
   public:
    absl::Status Solve(Instant const& t_final) override;
    SymmetricLinearMultistepIntegrator const& integrator() const override;
    not_null<std::unique_ptr<typename Integrator<ODE>::Instance>> Clone()
        const override;

    void WriteToMessage(
        not_null<serialization::IntegratorInstance*> message) const override;
    static not_null<std::unique_ptr<Instance>> ReadFromMessage(
        serialization::SymmetricLinearMultistepIntegratorInstance const&
            extension,
        InitialValueProblem<ODE> const& problem,
        AppendState const& append_state,
        Time const& step,
        SymmetricLinearMultistepIntegrator const& integrator)
      requires serializable<typename ODE_::DependentVariable>;

   private:
    // The data for a previous step of the integration.  The `Displacement`s
    // here are really `Position`s, but we do complex computations on them and
    // it would be very inconvenient to cast these computations as barycentres.
    struct Step final {
      std::vector<DoublePrecision<typename ODE::DependentVariableDifference>>
          displacements;
      typename ODE::DependentVariableDerivatives2 accelerations;
      DoublePrecision<Instant> time;

      void WriteToMessage(
          not_null<serialization::SymmetricLinearMultistepIntegratorInstance::
                       Step*> message) const;
      static Step ReadFromMessage(
          serialization::SymmetricLinearMultistepIntegratorInstance::Step const&
              message)
        requires serializable<typename ODE_::DependentVariable>;
    };

    class Starter : public _starter::Starter<ODE, Step, /*steps=*/order> {
     protected:
      using _starter::Starter<ODE, Step, order>::Starter;

      void FillStepFromState(ODE const& equation,
                             typename ODE::State const& state,
                             Step& step) const override;
      typename ODE::IndependentVariable independent_variable() const override;
    };

    Instance(InitialValueProblem<ODE> const& problem,
             AppendState const& append_state,
             Time const& step,
             SymmetricLinearMultistepIntegrator const& integrator);

    // Performs the velocity computation using the Cohen-Hubbard-Oesterwinter
    // method based on the accelerations computed by the main integrator.
    void ComputeVelocityUsingCohenHubbardOesterwinter();

    Starter starter_;
    SymmetricLinearMultistepIntegrator const& integrator_;
    friend class SymmetricLinearMultistepIntegrator;
  };

  explicit SymmetricLinearMultistepIntegrator(
      FixedStepSizeIntegrator<ODE> const& startup_integrator);

  not_null<std::unique_ptr<typename Integrator<ODE>::Instance>> NewInstance(
      InitialValueProblem<ODE> const& problem,
      AppendState const& append_state,
      Time const& step) const override;

  void WriteToMessage(
      not_null<serialization::FixedStepSizeIntegrator*> message) const override;

 private:
  static constexpr auto half_order_ = Method::Half(order);
  static constexpr auto α_ = Method::α;
  static constexpr auto β_numerator_ = Method::β_numerator;
  static constexpr auto β_denominator_ = Method::β_denominator;

  FixedStepSizeIntegrator<ODE> const& startup_integrator_;
  CohenHubbardOesterwinter<order> const& cohen_hubbard_oesterwinter_;
};

}  // export
}  // namespace internal

template<typename Method, typename Position>
internal::SymmetricLinearMultistepIntegrator<Method, Position> const&
SymmetricLinearMultistepIntegrator();

}  // namespace _symmetric_linear_multistep_integrator
}  // namespace integrators
}  // namespace principia

#include "symmetric_linear_multistep_integrator_body.hpp"

#endif  // PRINCIPIA_INTEGRATORS_SYMMETRIC_LINEAR_MULTISTEP_INTEGRATOR_HPP_
#endif  // PRINCIPIA_INTEGRATORS_INTEGRATORS_HPP_
