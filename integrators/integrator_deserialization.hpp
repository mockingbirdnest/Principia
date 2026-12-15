#pragma once

#include <memory>
#include <string>

#include "base/concepts.hpp"
#include "base/not_null.hpp"
#include "integrators/integrators.hpp"
#include "serialization/integrators.pb.h"

namespace principia {
namespace integrators {
namespace _integrator_deserialization {
namespace internal {

using namespace principia::base::_concepts;
using namespace principia::base::_not_null;
using namespace principia::integrators::_integrators;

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

}  // namespace internal

using internal::ParseAdaptiveStepSizeIntegrator;
using internal::ParseFixedStepSizeIntegrator;
using internal::ReadAdaptiveStepSizeIntegratorFromMessage;
using internal::ReadAdaptiveStepSizeIntegratorInstanceFromMessage;
using internal::ReadFixedStepSizeIntegratorFromMessage;
using internal::ReadFixedStepSizeIntegratorInstanceFromMessage;
namespace deserialization = _integrator_deserialization;

}  // namespace _integrator_deserialization
}  // namespace integrators
}  // namespace principia

#include "integrators/integrator_deserialization_body.hpp"
