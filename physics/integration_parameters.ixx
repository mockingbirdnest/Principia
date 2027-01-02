export module principia.physics.integration_parameters;

import std;

import "absl/log/check.h";
import "serialization/physics.pb.h";

import principia.base.not_null;
import principia.integrators.integrator_deserialization;
import principia.integrators.integrators;
import principia.quantities.named_quantities;
import principia.quantities.quantities;

namespace principia {
namespace physics {
namespace _integration_parameters {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::integrators::_integrators;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

template<typename ODE>
class AdaptiveStepParameters final {
 public:
  // The `length_integration_tolerance` is used to compute the
  // `tolerance_to_error_ratio` for step size control.  The number of steps is
  // limited to `max_steps`.
  template<typename E = ODE>
    requires(E::order == 1)
  AdaptiveStepParameters(AdaptiveStepSizeIntegrator<E> const& integrator,
                         std::int64_t max_steps,
                         Length const& length_integration_tolerance);

  // The `length_` and `speed_integration_tolerance`s are used to compute the
  // `tolerance_to_error_ratio` for step size control.  The number of steps is
  // limited to `max_steps`.
  template<typename E = ODE>
    requires(E::order == 2)
  AdaptiveStepParameters(AdaptiveStepSizeIntegrator<E> const& integrator,
                         std::int64_t max_steps,
                         Length const& length_integration_tolerance,
                         Speed const& speed_integration_tolerance);

  AdaptiveStepSizeIntegrator<ODE> const& integrator() const;
  std::int64_t max_steps() const;
  Length length_integration_tolerance() const;
  template<typename E = ODE>
    requires(E::order == 2)
  Speed speed_integration_tolerance() const;

  void set_max_steps(std::int64_t max_steps);
  void set_length_integration_tolerance(
      Length const& length_integration_tolerance);
  template<typename E = ODE>
    requires(E::order == 2)
  void set_speed_integration_tolerance(
      Speed const& speed_integration_tolerance);

  void WriteToMessage(
      not_null<serialization::AdaptiveStepParameters*> message) const;
  static AdaptiveStepParameters ReadFromMessage(
      serialization::AdaptiveStepParameters const& message);

 private:
  // This will refer to a static object returned by a factory.
  not_null<AdaptiveStepSizeIntegrator<ODE> const*> integrator_;
  std::int64_t max_steps_;
  Length length_integration_tolerance_;
  std::optional<Speed> speed_integration_tolerance_;
};

template<typename ODE>
class FixedStepParameters final {
 public:
  FixedStepParameters(FixedStepSizeIntegrator<ODE> const& integrator,
                      Time const& step);

  FixedStepSizeIntegrator<ODE> const& integrator() const;
  Time const& step() const;

  void WriteToMessage(
      not_null<serialization::FixedStepParameters*> message) const;
  static FixedStepParameters ReadFromMessage(
      serialization::FixedStepParameters const& message);

 private:
  // This will refer to a static object returned by a factory.
  not_null<FixedStepSizeIntegrator<ODE> const*> integrator_;
  Time step_;
};

}  // export
}  // namespace internal

export using internal::AdaptiveStepParameters;
export using internal::FixedStepParameters;

}  // namespace _integration_parameters
}  // namespace physics
}  // namespace principia

#include "physics/integration_parameters_body.hpp"
