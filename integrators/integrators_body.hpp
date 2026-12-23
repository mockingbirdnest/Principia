#pragma once

#include "integrators/integrators.hpp"

#include <limits>
#include <utility>
#include <memory>

#include "base/traits.hpp"
#include "quantities/serialization.hpp"

namespace principia {
namespace integrators {
namespace _integrators {
namespace internal {

using namespace principia::base::_traits;
using namespace principia::quantities::_serialization;

template<typename ODE_>
Integrator<ODE_>::Instance::Instance(
    InitialValueProblem<ODE> const& problem,
    AppendState const& append_state)
    : equation_(problem.equation),
      current_state_(problem.initial_state),
      append_state_(std::move(append_state)) {}

template<typename ODE_>
ODE_ const& Integrator<ODE_>::Instance::equation() const {
  return equation_;
}

template<typename ODE_>
typename Integrator<ODE_>::AppendState const&
Integrator<ODE_>::Instance::append_state() const {
  return append_state_;
}

template<typename ODE_>
DoublePrecision<Instant> const&
Integrator<ODE_>::Instance::time() const {
  return current_state_.time;
}

template<typename ODE_>
typename ODE_::State const& Integrator<ODE_>::Instance::state() const {
  return current_state_;
}

template<typename ODE_>
typename ODE_::State& Integrator<ODE_>::Instance::state() {
  return current_state_;
}

template<typename ODE_>
void Integrator<ODE_>::Instance::WriteToMessage(
    not_null<serialization::IntegratorInstance*> message) const {
  current_state_.WriteToMessage(message->mutable_current_state());
}

template<typename ODE_>
Integrator<ODE_>::Instance::Instance() : equation_() {}

template<typename ODE_>
Time const& FixedStepSizeIntegrator<ODE_>::Instance::step() const {
  return step_;
}

template<typename ODE_>
not_null<std::unique_ptr<typename Integrator<ODE_>::Instance>>
FixedStepSizeIntegrator<ODE_>::NewInstance(
    InitialValueProblem<ODE> const& problem,
    AppendState const& append_state,
    Time const& step,
    IterationParams const& /*iteration_params*/) const {
  return NewInstance(problem, append_state, step);
}

template<typename ODE_>
void FixedStepSizeIntegrator<ODE_>::Instance::WriteToMessage(
    not_null<serialization::IntegratorInstance*> message) const {
  Integrator<ODE>::Instance::WriteToMessage(message);
  auto* const extension = message->MutableExtension(
      serialization::FixedStepSizeIntegratorInstance::extension);
  step_.WriteToMessage(extension->mutable_step());
  integrator().WriteToMessage(extension->mutable_integrator());
}

template<typename ODE_>
FixedStepSizeIntegrator<ODE_>::Instance::Instance(
    InitialValueProblem<ODE> const& problem,
    AppendState const& append_state,
    Time const& step)
    : Integrator<ODE>::Instance(problem, std::move(append_state)),
      step_(step) {
  CHECK_NE(Time(), step_);
}

template<typename ODE_>
AdaptiveStepSizeIntegrator<ODE_>::Parameters::Parameters(
    IndependentVariableDifference const& first_step,
    double const safety_factor,
    std::int64_t const max_steps,
    bool const last_step_is_exact)
    : first_step(first_step),
      safety_factor(safety_factor),
      max_steps(max_steps),
      last_step_is_exact(last_step_is_exact) {}

template<typename ODE_>
AdaptiveStepSizeIntegrator<ODE_>::Parameters::Parameters(
    IndependentVariableDifference const& first_step,
    double const safety_factor)
    : Parameters(first_step,
                 safety_factor,
                 /*max_steps=*/std::numeric_limits<std::int64_t>::max(),
                 /*last_step_is_exact=*/true) {}

template<typename ODE_>
void AdaptiveStepSizeIntegrator<ODE_>::Parameters::WriteToMessage(
    not_null<serialization::AdaptiveStepSizeIntegratorInstance::
                 Parameters*> const message) const {
  using Serializer = DoubleOrQuantitySerializer<
      IndependentVariableDifference,
      serialization::AdaptiveStepSizeIntegratorInstance::Step>;
  Serializer::WriteToMessage(first_step, message->mutable_first_step());
  message->set_safety_factor(safety_factor);
  message->set_max_steps(max_steps);
  message->set_last_step_is_exact(last_step_is_exact);
}

template<typename ODE_>
typename AdaptiveStepSizeIntegrator<ODE_>::Parameters
AdaptiveStepSizeIntegrator<ODE_>::Parameters::ReadFromMessage(
    serialization::AdaptiveStepSizeIntegratorInstance::Parameters const&
        message) {
  using Serializer = DoubleOrQuantitySerializer<
      IndependentVariableDifference,
      serialization::AdaptiveStepSizeIntegratorInstance::Step>;
  bool const is_pre_cartan = !message.has_last_step_is_exact();
  bool const is_pre_hesse = !message.has_first_step();
  LOG_IF(WARNING, is_pre_hesse)
      << "Reading pre-" << (is_pre_cartan ? "Cartan" : "Hesse")
      << " AdaptiveStepSizeIntegrator";
  IndependentVariableDifference const first_step =
      is_pre_hesse ? Time::ReadFromMessage(message.first_time_step())
                   : Serializer::ReadFromMessage(message.first_step());
  Parameters result(first_step,
                    message.safety_factor(),
                    message.max_steps(),
                    is_pre_cartan ? true : message.last_step_is_exact());
  return result;
}

template<typename ODE_>
void AdaptiveStepSizeIntegrator<ODE_>::Instance::WriteToMessage(
    not_null<serialization::IntegratorInstance*> message) const {
  using Serializer = DoubleOrQuantitySerializer<
      IndependentVariableDifference,
      serialization::AdaptiveStepSizeIntegratorInstance::Step>;
  Integrator<ODE>::Instance::WriteToMessage(message);
  auto* const extension = message->MutableExtension(
      serialization::AdaptiveStepSizeIntegratorInstance::extension);
  parameters_.WriteToMessage(extension->mutable_parameters());
  Serializer::WriteToMessage(step_, extension->mutable_step());
  extension->set_first_use(first_use_);
  integrator().WriteToMessage(extension->mutable_integrator());
}

template<typename ODE_>
AdaptiveStepSizeIntegrator<ODE_>::Instance::Instance(
    InitialValueProblem<ODE> const& problem,
    AppendState const& append_state,
    ToleranceToErrorRatio tolerance_to_error_ratio,
    Parameters const& parameters,
    IndependentVariableDifference const& step,
    bool const first_use)
    : Integrator<ODE>::Instance(problem, append_state),
      tolerance_to_error_ratio_(std::move(tolerance_to_error_ratio)),
      parameters_(parameters),
      step_(step),
      first_use_(first_use) {
  CHECK_NE(IndependentVariableDifference{}, step_);
  CHECK_GT(parameters.safety_factor, 0);
  CHECK_LT(parameters.safety_factor, 1);
}

}  // namespace internal
}  // namespace _integrators
}  // namespace integrators
}  // namespace principia
