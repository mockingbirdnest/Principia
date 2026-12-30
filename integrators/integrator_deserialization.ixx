export module principia.integrators.integrator_deserialization;

import std;

import "absl/log/log.h";
import "absl/log/check.h";
import "serialization/integrators.pb.h";

import principia.base.concepts;
import principia.base.not_null;
import principia.base.traits;
import principia.integrators.embedded_explicit_generalized_runge_kutta_nyström_integrator;
import principia.integrators.embedded_explicit_runge_kutta_integrator;  // NOLINT
import principia.integrators.embedded_explicit_runge_kutta_nyström_integrator;
import principia.integrators.explicit_linear_multistep_integrator;  // NOLINT
import principia.integrators.integrators;
import principia.integrators.methods;
import principia.integrators.ordinary_differential_equations;
import principia.integrators.symmetric_linear_multistep_integrator;
import principia.integrators.symplectic_runge_kutta_nyström_integrator;
import principia.integrators.чебышёв_picard_integrator;  // NOLINT
import principia.quantities.quantities;
import principia.quantities.serialization;

namespace principia {
namespace integrators {
namespace _integrator_deserialization {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_not_null;
using namespace principia::integrators::_integrators;

export {

template<typename Equation>
AdaptiveStepSizeIntegrator<Equation> const&
ParseAdaptiveStepSizeIntegrator(std::string const& integrator_kind);

template<typename Equation>
FixedStepSizeIntegrator<Equation> const&
ParseFixedStepSizeIntegrator(std::string const& integrator_kind);

template<typename ODE>
AdaptiveStepSizeIntegrator<ODE> const&
ReadAdaptiveStepSizeIntegratorFromMessage(
    serialization::AdaptiveStepSizeIntegrator const& message);

template<typename ODE>
not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>
ReadAdaptiveStepSizeIntegratorInstanceFromMessage(
    serialization::IntegratorInstance const& message,
    ODE const& equation,
    typename AdaptiveStepSizeIntegrator<ODE>::AppendState const& append_state,
    typename AdaptiveStepSizeIntegrator<ODE>::ToleranceToErrorRatio const&
        tolerance_to_error_ratio)
  requires serializable<typename ODE::State>;

template<typename ODE>
FixedStepSizeIntegrator<ODE> const& ReadFixedStepSizeIntegratorFromMessage(
    serialization::FixedStepSizeIntegrator const& message);

template<typename ODE>
not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>
ReadFixedStepSizeIntegratorInstanceFromMessage(
    serialization::IntegratorInstance const& message,
    ODE const& equation,
    typename FixedStepSizeIntegrator<ODE>::AppendState const& append_state)
  requires serializable<typename ODE::State>;

}  // export
}  // namespace internal

export using internal::ParseAdaptiveStepSizeIntegrator;
export using internal::ParseFixedStepSizeIntegrator;
export using internal::ReadAdaptiveStepSizeIntegratorFromMessage;
export using internal::ReadAdaptiveStepSizeIntegratorInstanceFromMessage;
export using internal::ReadFixedStepSizeIntegratorFromMessage;
export using internal::ReadFixedStepSizeIntegratorInstanceFromMessage;
export namespace deserialization = _integrator_deserialization;

}  // namespace _integrator_deserialization
}  // namespace integrators
}  // namespace principia

#include "integrators/integrator_deserialization_body.hpp"
