export module principia.integrators.mock_integrators;

import std;

import "gmock/gmock.h";

import principia.base.not_null;
import principia.geometry.instant;
import principia.integrators.integrators;
import principia.integrators.ordinary_differential_equations;
import principia.quantities.quantities;

namespace principia {
namespace integrators {
namespace _integrators {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::integrators::_integrators;
using namespace principia::integrators::_ordinary_differential_equations;
using namespace principia::quantities::_quantities;

export {

template<typename DifferentialEquation>
class MockFixedStepSizeIntegrator
    : public FixedStepSizeIntegrator<DifferentialEquation> {
 public:
  using ODE = DifferentialEquation;
  using typename Integrator<ODE>::AppendState;

  class MockInstance : public Integrator<ODE>::Instance {
   public:
    MockInstance() : Integrator<ODE>::Instance() {}

    MOCK_METHOD(absl::Status, Solve, (Instant const& t_final), (override));
    MOCK_METHOD(not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>,
                Clone,
                (),
                (const, override));
    MOCK_METHOD(FixedStepSizeIntegrator<ODE> const&,
                integrator,
                (),
                (const, override));
  };

  MOCK_METHOD(not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>,
              NewInstance,
              (InitialValueProblem<ODE> const& problem,
               typename Integrator<ODE>::AppendState const& append_state,
               Time const& step),
              (const, override));
  MOCK_METHOD(void,
              WriteToMessage,
              (not_null<serialization::FixedStepSizeIntegrator*> message),
              (const, override));

  static MockFixedStepSizeIntegrator const& Get() {
    static MockFixedStepSizeIntegrator const integrator;
    return integrator;
  }

 private:
  MockFixedStepSizeIntegrator() : FixedStepSizeIntegrator<ODE>() {}
};

}  // export
}  // namespace internal

export using internal::MockFixedStepSizeIntegrator;

}  // namespace _integrators

export namespace _mock_integrators = _integrators;

}  // namespace integrators
}  // namespace principia
