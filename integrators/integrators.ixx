export module principia.integrators.integrators;

import std;

import "absl/status/status.h";
import "serialization/integrators.pb.h";

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/status/status.h";
import "base/stoppable_thread.hpp";  // 🧙 For RETURN_IF_STOPPED.
import "serialization/integrators.pb.h";

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/status/status.h";
import "serialization/integrators.pb.h";

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/status/status.h";
import "serialization/integrators.pb.h";

import "absl/status/status.h";

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/status/status.h";
import "serialization/integrators.pb.h";

import "absl/status/status.h";

import "absl/status/status.h";

import "absl/status/status.h";

import "absl/status/status.h";
import "serialization/integrators.pb.h";
import "base/status_utilities.hpp";  // 🧙 For RETURN_IF_ERROR.

import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.instant;
import principia.integrators.methods;
import principia.numerics.double_precision;
import principia.quantities.quantities;
import principia.quantities.serialization;

import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.instant;
import principia.geometry.sign;
import principia.integrators.methods;  // 🧙 For _methods.
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.quantities.quantities;

import principia.base.concepts;
import principia.base.for_all_of;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.sign;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.quantities.quantities;

import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.instant;
import principia.geometry.sign;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.quantities.quantities;

import principia.base.for_all_of;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.serialization;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.fixed_arrays;

import principia.base.for_all_of;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.sign;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.quantities.quantities;

import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.instant;
import principia.geometry.serialization;
import principia.integrators.cohen_hubbard_oesterwinter;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.fixed_arrays;
import principia.quantities.quantities;

import principia.base.mod;
import principia.base.not_null;
import principia.base.traits;
import principia.geometry.instant;
import principia.integrators.ordinary_differential_equations;
import principia.quantities.quantities;

import principia.base.not_null;
import principia.base.traits;
import principia.geometry.instant;
import principia.geometry.sign;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.numerics.ulp_distance;
import principia.quantities.quantities;

import principia.base.algebra;
import principia.base.for_all_of;
import principia.base.not_null;
import principia.base.tags;
import principia.geometry.direct_sum;
import principia.geometry.instant;
import principia.geometry.sign;
import principia.integrators.methods;
import principia.integrators.ordinary_differential_equations;
import principia.numerics.double_precision;
import principia.numerics.elementary_functions;
import principia.numerics.fixed_arrays;
import principia.numerics.matrix_views;
import principia.numerics.unbounded_arrays;
import principia.quantities.quantities;
import principia.quantities.si;

import principia.base.not_null;
import principia.quantities.numbers;  // 🧙 For π.

namespace principia {
namespace integrators {
namespace _integrators {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::integrators::_ordinary_differential_equations;
using namespace principia::numerics::_double_precision;
using namespace principia::quantities::_quantities;

export {

// A base class for integrators.
template<typename ODE_>
class Integrator {
 public:
  using ODE = ODE_;
  using IndependentVariable = typename ODE::IndependentVariable;
  using AppendState =
      std::function<void(typename ODE::State const& state)>;

  // An object for holding the integrator state during the integration of a
  // problem.
  class Instance {
   public:
    Instance(InitialValueProblem<ODE> const& problem,
             AppendState const& append_state);
    virtual ~Instance() = default;

    // The subclass must document the time (or independent variable) passed to
    // the last call to `append_state`.
    virtual absl::Status Solve(IndependentVariable const& s_final) = 0;

    // The equation integrated by this instance.
    ODE const& equation() const;

    // The `AppendState` function.
    AppendState const& append_state() const;

    // The last instant integrated by this instance.
    DoublePrecision<Instant> const& time() const;

    // The last state integrated by this instance.
    typename ODE::State const& state() const;
    typename ODE::State& state();

    // Performs a copy of this object.
    virtual not_null<std::unique_ptr<Instance>> Clone() const = 0;

    // `ReadFromMessage` is specific to each subclass because of the functions.
    virtual void WriteToMessage(
        not_null<serialization::IntegratorInstance*> message) const;

   protected:
    // For testing.
    Instance();

    // We make the data members protected because they need to be easily
    // accessible by subclasses.
    ODE const equation_;
    typename ODE::State current_state_;
    AppendState const append_state_;
  };

  virtual ~Integrator() = default;
};

// An integrator using a fixed step size.
template<typename ODE_>
class FixedStepSizeIntegrator : public Integrator<ODE_> {
 public:
  using ODE = ODE_;
  using typename Integrator<ODE>::AppendState;

  // The last call to `append_state` has a `state.time.value` equal to the
  // unique `Instant` of the form `t_final + n * step` in
  // ]t_final - step, t_final].  `append_state` will be called with
  // `state.time.values`s at intervals differing from `step` by at most one ULP.
  class Instance : public Integrator<ODE>::Instance {
   public:
    // The time step used by this instance.
    Time const& step() const;

    // The integrator corresponding to this instance.
    virtual FixedStepSizeIntegrator const& integrator() const = 0;

    void WriteToMessage(
        not_null<serialization::IntegratorInstance*> message) const override;
    static not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>
    ReadFromMessage(serialization::IntegratorInstance const& message,
                    ODE const& equation,
                    AppendState const& append_state)
      requires serializable<typename ODE_::State>;

   protected:
    Instance(InitialValueProblem<ODE> const& problem,
             AppendState const& append_state,
             Time const& step);

    Time const step_;
  };

  // The factory function for `Instance`, above.  It ensures that the instance
  // has a back-pointer to its integrator.
  virtual not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>
  NewInstance(InitialValueProblem<ODE> const& problem,
              AppendState const& append_state,
              Time const& step) const = 0;

  virtual void WriteToMessage(
      not_null<serialization::FixedStepSizeIntegrator*> message) const = 0;
  static FixedStepSizeIntegrator const& ReadFromMessage(
      serialization::FixedStepSizeIntegrator const& message);

 protected:
  FixedStepSizeIntegrator() = default;
};

template<typename Equation>
FixedStepSizeIntegrator<Equation> const&
ParseFixedStepSizeIntegrator(std::string const& integrator_kind);

// An integrator using an adaptive step size.
template<typename ODE_>
class AdaptiveStepSizeIntegrator : public Integrator<ODE_> {
 public:
  using ODE = ODE_;
  using IndependentVariableDifference =
      typename ODE::IndependentVariableDifference;
  using typename Integrator<ODE>::AppendState;

  // This functor is called at each step, with the `current_step_size` used by
  // the integrator and the estimated `error` on that step.  It returns the
  // ratio of a tolerance to some norm of the error.  The step is recomputed
  // with a smaller step size if the result is less than 1, and accepted
  // otherwise.
  // In both cases, the new step size is chosen so as to try and make the
  // result of the next call to this functor close to `safety_factor`.
  using ToleranceToErrorRatio = std::function<double(
      IndependentVariableDifference const& current_step_size,
      typename ODE::State const& state,
      typename ODE::State::Error const& error)>;

  struct Parameters final {
    Parameters(IndependentVariableDifference const& first_step,
               double safety_factor,
               std::int64_t max_steps,
               bool last_step_is_exact);

    // `max_steps` is infinite and the last step is exact.
    Parameters(IndependentVariableDifference const& first_step,
               double safety_factor);

    void WriteToMessage(
        not_null<serialization::AdaptiveStepSizeIntegratorInstance::
                     Parameters*> message) const;
    static Parameters ReadFromMessage(
        serialization::AdaptiveStepSizeIntegratorInstance::Parameters const&
            message);

    // The first step tried by the integrator. It must have the same sign as
    // `problem.t_final - initial_state.time.value`.
    IndependentVariableDifference const first_step;
    // This number must be in ]0, 1[.  Higher values increase the chance of step
    // rejection, lower values yield smaller steps.
    double const safety_factor;
    // Integration will stop after `*max_steps` even if it has not reached
    // `t_final`.
    std::int64_t const max_steps;
    // If true, the he last call to `append_state` has
    // `state.time.value == t_final` (unless `max_steps` is reached).  Otherwise
    // it may have `state.time.value < t_final`.
    bool const last_step_is_exact;
  };

  // The last call to `append_state` will have `state.time.value == t_final`.
  class Instance : public Integrator<ODE>::Instance {
   public:
    // The integrator corresponding to this instance.
    virtual AdaptiveStepSizeIntegrator const& integrator() const = 0;

    void WriteToMessage(
        not_null<serialization::IntegratorInstance*> message) const override;
    static not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>
    ReadFromMessage(serialization::IntegratorInstance const& message,
                    ODE const& equation,
                    AppendState const& append_state,
                    ToleranceToErrorRatio const& tolerance_to_error_ratio)
      requires serializable<typename ODE_::State>;

   protected:
    Instance(InitialValueProblem<ODE> const& problem,
             AppendState const& append_state,
             ToleranceToErrorRatio tolerance_to_error_ratio,
             Parameters const& parameters,
             IndependentVariableDifference const& step,
             bool first_use);

    ToleranceToErrorRatio const tolerance_to_error_ratio_;
    Parameters const parameters_;
    IndependentVariableDifference step_;
    bool first_use_;
  };

  // The factory function for `Instance`, above.  It ensures that the instance
  // has a back-pointer to its integrator.
  virtual not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>
  NewInstance(InitialValueProblem<ODE> const& problem,
              typename Integrator<ODE>::AppendState const& append_state,
              ToleranceToErrorRatio const& tolerance_to_error_ratio,
              Parameters const& parameters) const = 0;

  virtual void WriteToMessage(
      not_null<serialization::AdaptiveStepSizeIntegrator*> message) const = 0;
  static AdaptiveStepSizeIntegrator const& ReadFromMessage(
      serialization::AdaptiveStepSizeIntegrator const& message);

 protected:
  AdaptiveStepSizeIntegrator() = default;
};

template<typename Equation>
AdaptiveStepSizeIntegrator<Equation> const& ParseAdaptiveStepSizeIntegrator(
    std::string const& integrator_kind);

}  // export
}  // namespace internal

export using internal::AdaptiveStepSizeIntegrator;
export using internal::FixedStepSizeIntegrator;
export using internal::Integrator;
export using internal::ParseAdaptiveStepSizeIntegrator;
export using internal::ParseFixedStepSizeIntegrator;

}  // namespace _integrators
}  // namespace integrators
}  // namespace principia

// Must come first.
#include "integrators/starter.hpp"

#include "integrators/embedded_explicit_generalized_runge_kutta_nyström_integrator.hpp"
#include "integrators/embedded_explicit_runge_kutta_integrator.hpp"
#include "integrators/embedded_explicit_runge_kutta_nyström_integrator.hpp"
#include "integrators/explicit_linear_multistep_integrator.hpp"
#include "integrators/explicit_runge_kutta_integrator.hpp"
#include "integrators/symmetric_linear_multistep_integrator.hpp"
#include "integrators/symplectic_partitioned_runge_kutta_integrator.hpp"
#include "integrators/symplectic_runge_kutta_nyström_integrator.hpp"
#include "integrators/чебышёв_picard_integrator.hpp"

#include "integrators/embedded_explicit_generalized_runge_kutta_nyström_integrator_body.hpp"
#include "integrators/embedded_explicit_runge_kutta_integrator_body.hpp"
#include "integrators/embedded_explicit_runge_kutta_nyström_integrator_body.hpp"
#include "integrators/explicit_linear_multistep_integrator_body.hpp"
#include "integrators/explicit_runge_kutta_integrator_body.hpp"
#include "integrators/symmetric_linear_multistep_integrator_body.hpp"
#include "integrators/symplectic_partitioned_runge_kutta_integrator_body.hpp"
#include "integrators/symplectic_runge_kutta_nyström_integrator_body.hpp"
#include "integrators/чебышёв_picard_integrator_body.hpp"

#include "integrators/integrators_body.hpp"
