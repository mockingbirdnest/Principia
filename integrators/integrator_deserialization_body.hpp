#pragma once

#include "integrators/integrator_deserialization.hpp"

#include <memory>
#include <string>

#include "base/traits.hpp"
#include "integrators/embedded_explicit_generalized_runge_kutta_nyström_integrator.hpp"
#include "integrators/embedded_explicit_runge_kutta_integrator.hpp"  // 🧙 For the integrator subclass.  // NOLINT
#include "integrators/embedded_explicit_runge_kutta_nyström_integrator.hpp"
#include "integrators/explicit_linear_multistep_integrator.hpp"  // 🧙 For the integrator subclass.  // NOLINT
#include "integrators/methods.hpp"
#include "integrators/ordinary_differential_equations.hpp"
#include "integrators/symmetric_linear_multistep_integrator.hpp"
#include "integrators/symplectic_runge_kutta_nyström_integrator.hpp"
#include "integrators/чебышёв_picard_integrator.hpp"  // 🧙 For the integrator subclass.  // NOLINT
#include "quantities/quantities.hpp"
#include "quantities/serialization.hpp"

namespace principia {
namespace integrators {
namespace _integrator_deserialization {
namespace internal {

using namespace principia::base::_traits;
using namespace principia::integrators::_embedded_explicit_generalized_runge_kutta_nyström_integrator;  // NOLINT
using namespace principia::integrators::_embedded_explicit_runge_kutta_nyström_integrator;  // NOLINT
using namespace principia::integrators::_methods;
using namespace principia::integrators::_ordinary_differential_equations;
using namespace principia::integrators::_symmetric_linear_multistep_integrator;
using namespace principia::integrators::_symplectic_runge_kutta_nyström_integrator;  // NOLINT
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_serialization;

template<typename Integrator>
not_null<std::unique_ptr<typename Integrator::Instance>>
ReadEegrknInstanceFromMessage(
    serialization::AdaptiveStepSizeIntegratorInstance const& message,
    InitialValueProblem<typename Integrator::ODE> const& problem,
    typename Integrator::AppendState const& append_state,
    typename Integrator::ToleranceToErrorRatio const& tolerance_to_error_ratio,
    typename Integrator::Parameters const& parameters,
    Time const& time_step,
    bool const first_use,
    Integrator const& integrator);

template<typename Integrator>
not_null<std::unique_ptr<typename Integrator::Instance>>
ReadEerknInstanceFromMessage(
    serialization::AdaptiveStepSizeIntegratorInstance const& message,
    InitialValueProblem<typename Integrator::ODE> const& problem,
    typename Integrator::AppendState const& append_state,
    typename Integrator::ToleranceToErrorRatio const& tolerance_to_error_ratio,
    typename Integrator::Parameters const& parameters,
    Time const& time_step,
    bool const first_use,
    Integrator const& integrator);

template<typename Integrator>
not_null<std::unique_ptr<typename Integrator::Instance>>
ReadSlmsInstanceFromMessage(
    serialization::FixedStepSizeIntegratorInstance const& message,
    InitialValueProblem<typename Integrator::ODE> const& problem,
    typename Integrator::AppendState const& append_state,
    Time const& step,
    Integrator const& integrator);

template<typename Result,
         typename ODE,
         typename Method,
         bool first_same_as_last,
         typename... Args>
Result ReadSprkFromMessage(
    serialization::FixedStepSizeIntegratorInstance const& message,
    Args const&... args);

template<typename Integrator>
not_null<std::unique_ptr<typename Integrator::Instance>>
ReadSrknInstanceFromMessage(
    serialization::FixedStepSizeIntegratorInstance const& message,
    InitialValueProblem<typename Integrator::ODE> const& problem,
    typename Integrator::AppendState const& append_state,
    Time const& step,
    Integrator const& integrator);

// We do not deserialize an SPRK per se, but only when it is converted to an
// SRKN.  The reason is that an SPRK is for a different kind of equation than
// an SRKN, so the two would return different types.  We avoid replicating code
// at the expense of some template complexity.
template<typename Integrator, typename Result>
struct SprkAsSrknConstructor;

template<typename Integrator, typename ODE>
struct SprkAsSrknConstructor<Integrator, FixedStepSizeIntegrator<ODE> const&> {
  static FixedStepSizeIntegrator<ODE> const& Make(
      serialization::FixedStepSizeIntegratorInstance const& /*message*/,
      Integrator const& integrator) {
    return integrator;
  }
};

template<typename Integrator, typename Instance>
struct SprkAsSrknConstructor<Integrator, not_null<std::unique_ptr<Instance>>> {
  static not_null<std::unique_ptr<Instance>> Make(
      serialization::FixedStepSizeIntegratorInstance const& message,
      InitialValueProblem<typename Integrator::ODE> const& problem,
      typename Integrator::AppendState const& append_state,
      Time const& step,
      Integrator const& integrator) {
    return ReadSrknInstanceFromMessage(
        message, problem, append_state, step, integrator);
  }
};

template<typename Integrator>
not_null<std::unique_ptr<typename Integrator::Instance>>
ReadEegrknInstanceFromMessage(
    serialization::AdaptiveStepSizeIntegratorInstance const& message,
    InitialValueProblem<typename Integrator::ODE> const& problem,
    typename Integrator::AppendState const& append_state,
    typename Integrator::ToleranceToErrorRatio const& tolerance_to_error_ratio,
    typename Integrator::Parameters const& parameters,
    Time const& time_step,
    bool const first_use,
    Integrator const& integrator) {
  CHECK(message.HasExtension(
      serialization::
          EmbeddedExplicitGeneralizedRungeKuttaNystromIntegratorInstance::
              extension))
      << message.DebugString();
  auto const& extension = message.GetExtension(
      serialization::
          EmbeddedExplicitGeneralizedRungeKuttaNystromIntegratorInstance::
              extension);
  return Integrator::Instance::ReadFromMessage(extension,
                                               problem,
                                               append_state,
                                               tolerance_to_error_ratio,
                                               parameters,
                                               time_step,
                                               first_use,
                                               integrator);
}

template<typename Integrator>
not_null<std::unique_ptr<typename Integrator::Instance>>
ReadEerknInstanceFromMessage(
    serialization::AdaptiveStepSizeIntegratorInstance const& message,
    InitialValueProblem<typename Integrator::ODE> const& problem,
    typename Integrator::AppendState const& append_state,
    typename Integrator::ToleranceToErrorRatio const& tolerance_to_error_ratio,
    typename Integrator::Parameters const& parameters,
    Time const& time_step,
    bool const first_use,
    Integrator const& integrator) {
  CHECK(message.HasExtension(
      serialization::EmbeddedExplicitRungeKuttaNystromIntegratorInstance::
          extension))
      << message.DebugString();
  auto const& extension = message.GetExtension(
      serialization::EmbeddedExplicitRungeKuttaNystromIntegratorInstance::
          extension);
  return Integrator::Instance::ReadFromMessage(extension,
                                               problem,
                                               append_state,
                                               tolerance_to_error_ratio,
                                               parameters,
                                               time_step,
                                               first_use,
                                               integrator);
}

template<typename Integrator>
not_null<std::unique_ptr<typename Integrator::Instance>>
ReadSlmsInstanceFromMessage(
    serialization::FixedStepSizeIntegratorInstance const& message,
    InitialValueProblem<typename Integrator::ODE> const& problem,
    typename Integrator::AppendState const& append_state,
    Time const& step,
    Integrator const& integrator) {
  CHECK(message.HasExtension(
      serialization::SymmetricLinearMultistepIntegratorInstance::extension))
      << message.DebugString();
  auto const& extension = message.GetExtension(
      serialization::SymmetricLinearMultistepIntegratorInstance::extension);
  return Integrator::Instance::ReadFromMessage(extension,
                                               problem,
                                               append_state,
                                               step,
                                               integrator);
}

template<typename Result,
         typename ODE,
         typename Method,
         bool first_same_as_last,
         typename... Args>
Result ReadSprkFromMessage(
    serialization::FixedStepSizeIntegratorInstance const& message,
    Args const&... args) {
  CHECK(message.integrator().has_composition_method());
  if constexpr (first_same_as_last) {
    switch (message.integrator().composition_method()) {
      case serialization::FixedStepSizeIntegrator::ABA: {
        auto const& integrator = SymplecticRungeKuttaNyströmIntegrator<
            Method,
            serialization::FixedStepSizeIntegrator::ABA,
            ODE>();
        using Integrator =
            std::remove_reference_t<std::remove_const_t<decltype(integrator)>>;
        return SprkAsSrknConstructor<Integrator, Result>::Make(
            message, args..., integrator);
      }
      case serialization::FixedStepSizeIntegrator::BAB: {
        auto const& integrator = SymplecticRungeKuttaNyströmIntegrator<
            Method,
            serialization::FixedStepSizeIntegrator::BAB,
            ODE>();
        using Integrator =
            std::remove_reference_t<std::remove_const_t<decltype(integrator)>>;
        return SprkAsSrknConstructor<Integrator, Result>::Make(
            message, args..., integrator);
      }
      case serialization::FixedStepSizeIntegrator::BA:
      default:
        LOG(FATAL) << message.DebugString();
        std::abort();
    }
  } else {
    CHECK_EQ(serialization::FixedStepSizeIntegrator::BA,
             message.integrator().composition_method());
    auto const& integrator = SymplecticRungeKuttaNyströmIntegrator<
        Method,
        serialization::FixedStepSizeIntegrator::BA,
        ODE>();
    using Integrator =
        std::remove_reference_t<std::remove_const_t<decltype(integrator)>>;
    return SprkAsSrknConstructor<Integrator, Result>::Make(
        message, args..., integrator);
  }
}

template<typename Integrator>
not_null<std::unique_ptr<typename Integrator::Instance>>
ReadSrknInstanceFromMessage(
    serialization::FixedStepSizeIntegratorInstance const& message,
    InitialValueProblem<typename Integrator::ODE> const& problem,
    typename Integrator::AppendState const& append_state,
    Time const& step,
    Integrator const& integrator) {
  CHECK(message.HasExtension(
      serialization::SymplecticRungeKuttaNystromIntegratorInstance::extension))
      << message.DebugString();
  auto const& extension = message.GetExtension(
      serialization::SymplecticRungeKuttaNystromIntegratorInstance::extension);
  return Integrator::Instance::ReadFromMessage(extension,
                                               problem,
                                               append_state,
                                               step,
                                               integrator);
}

// A case branch in a switch on the serialized integrator `kind`.  It determines
// the `method` type from the `kind` defined in scope `message` and calls
// `action` on it.  `action` must be a 1-argument macro.
#define PRINCIPIA_INTEGRATOR_CASE(message, kind, method, action) \
  case serialization::message::kind: {                           \
    action(method);                                              \
    break;                                                       \
  }

// All the case branches in a switch on the serialized adaptive-step size
// integrator kind.  Depending on the nature of the integrator, each case branch
// calls one of the given actions, which must be 1-argument macros.
// It has not escaped our notice that the acronym is a fair characterization of
// these macros.
#define PRINCIPIA_ASS_INTEGRATOR_CASES(                              \
    eegrkn_action, eerkn_action, eerk_action)                        \
  PRINCIPIA_INTEGRATOR_CASE(AdaptiveStepSizeIntegrator,              \
                            DORMAND_ELMIKKAWY_PRINCE_1986_RKN_434FM, \
                            DormandالمكاوىPrince1986RKN434FM,        \
                            eerkn_action)                            \
  PRINCIPIA_INTEGRATOR_CASE(AdaptiveStepSizeIntegrator,              \
                            DORMAND_PRINCE_1986_RK_547FC,            \
                            DormandPrince1986RK547FC,                \
                            eerk_action)                             \
  PRINCIPIA_INTEGRATOR_CASE(AdaptiveStepSizeIntegrator,              \
                            FINE_1987_RKNG_34,                       \
                            Fine1987RKNG34,                          \
                            eegrkn_action)                           \
  PRINCIPIA_INTEGRATOR_CASE(AdaptiveStepSizeIntegrator,              \
                            FINE_1987_RKNG_45,                       \
                            Fine1987RKNG45,                          \
                            eegrkn_action)

// All the case branches in a switch on the serialized fixed-step size
// integrator kind.  Depending on the nature of the integrator, each case branch
// calls one of the given actions, which must be 1-argument macros.
#define PRINCIPIA_FSS_INTEGRATOR_CASES(                                       \
    elms_action, erk_action, slms_action, sprk_action, srkn_action)           \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            ADAMS_BASHFORTH_ORDER_2,                          \
                            AdamsBashforthOrder2,                             \
                            elms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            ADAMS_BASHFORTH_ORDER_3,                          \
                            AdamsBashforthOrder3,                             \
                            elms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            ADAMS_BASHFORTH_ORDER_4,                          \
                            AdamsBashforthOrder4,                             \
                            elms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            ADAMS_BASHFORTH_ORDER_5,                          \
                            AdamsBashforthOrder5,                             \
                            elms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            ADAMS_BASHFORTH_ORDER_6,                          \
                            AdamsBashforthOrder6,                             \
                            elms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            BLANES_MOAN_2002_S6,                              \
                            BlanesMoan2002S6,                                 \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            BLANES_MOAN_2002_S10,                             \
                            BlanesMoan2002S10,                                \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            BLANES_MOAN_2002_SRKN_6B,                         \
                            BlanesMoan2002SRKN6B,                             \
                            srkn_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            BLANES_MOAN_2002_SRKN_11B,                        \
                            BlanesMoan2002SRKN11B,                            \
                            srkn_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            BLANES_MOAN_2002_SRKN_14A,                        \
                            BlanesMoan2002SRKN14A,                            \
                            srkn_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            CANDY_ROZMUS_1991_FOREST_RUTH_1990,               \
                            CandyRozmus1991ForestRuth1990,                    \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            KUTTA_1901_V_SIGMA1,                              \
                            Kutta1901Vσ1,                                     \
                            erk_action)                                       \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_S2,                                \
                            McLachlan1995S2,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_S4,                                \
                            McLachlan1995S4,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_S5,                                \
                            McLachlan1995S5,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_SB3A_4,                            \
                            McLachlan1995SB3A4,                               \
                            srkn_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_SB3A_5,                            \
                            McLachlan1995SB3A5,                               \
                            srkn_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_SS5,                               \
                            McLachlan1995SS5,                                 \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_SS9,                               \
                            McLachlan1995SS9,                                 \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_SS15,                              \
                            McLachlan1995SS15,                                \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_1995_SS17,                              \
                            McLachlan1995SS17,                                \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_ATELA_1992_ORDER_2_OPTIMAL,             \
                            McLachlanAtela1992Order2Optimal,                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_ATELA_1992_ORDER_3_OPTIMAL,             \
                            McLachlanAtela1992Order3Optimal,                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_ATELA_1992_ORDER_4_OPTIMAL,             \
                            McLachlanAtela1992Order4Optimal,                  \
                            srkn_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            MCLACHLAN_ATELA_1992_ORDER_5_OPTIMAL,             \
                            McLachlanAtela1992Order5Optimal,                  \
                            srkn_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            NEWTON_DELAMBRE_STORMER_VERLET_LEAPFROG,          \
                            NewtonDelambreStørmerVerletLeapfrog,              \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            OKUNBOR_SKEEL_1994_ORDER_6_METHOD_13,             \
                            OkunborSkeel1994Order6Method13,                   \
                            srkn_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            QUINLAN_1999_ORDER_8A,                            \
                            Quinlan1999Order8A,                               \
                            slms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            QUINLAN_1999_ORDER_8B,                            \
                            Quinlan1999Order8B,                               \
                            slms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            QUINLAN_TREMAINE_1990_ORDER_8,                    \
                            QuinlanTremaine1990Order8,                        \
                            slms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            QUINLAN_TREMAINE_1990_ORDER_10,                   \
                            QuinlanTremaine1990Order10,                       \
                            slms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            QUINLAN_TREMAINE_1990_ORDER_12,                   \
                            QuinlanTremaine1990Order12,                       \
                            slms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            QUINLAN_TREMAINE_1990_ORDER_14,                   \
                            QuinlanTremaine1990Order14,                       \
                            slms_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            RUTH_1983,                                        \
                            Ruth1983,                                         \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            SUZUKI_1990,                                      \
                            鈴木1990,                                         \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            YOSHIDA_1990_ORDER_6A,                            \
                            吉田1990Order6A,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            YOSHIDA_1990_ORDER_6B,                            \
                            吉田1990Order6B,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            YOSHIDA_1990_ORDER_6C,                            \
                            吉田1990Order6C,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            YOSHIDA_1990_ORDER_8A,                            \
                            吉田1990Order8A,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            YOSHIDA_1990_ORDER_8B,                            \
                            吉田1990Order8B,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            YOSHIDA_1990_ORDER_8C,                            \
                            吉田1990Order8C,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            YOSHIDA_1990_ORDER_8D,                            \
                            吉田1990Order8D,                                  \
                            sprk_action)                                      \
  PRINCIPIA_INTEGRATOR_CASE(FixedStepSizeIntegrator,                          \
                            YOSHIDA_1990_ORDER_8E,                            \
                            吉田1990Order8E,                                  \
                            sprk_action)                                      \

template<typename Equation>
AdaptiveStepSizeIntegrator<Equation> const& ParseAdaptiveStepSizeIntegrator(
    std::string const& integrator_kind) {
  serialization::AdaptiveStepSizeIntegrator::Kind kind;
  CHECK(serialization::AdaptiveStepSizeIntegrator::Kind_Parse(integrator_kind,
                                                              &kind))
      << "'" << integrator_kind
      << "' is not a valid AdaptiveStepSizeIntegrator.Kind";
  serialization::AdaptiveStepSizeIntegrator message;
  message.set_kind(kind);
  return ReadAdaptiveStepSizeIntegratorFromMessage<Equation>(message);
}

template<typename Equation>
FixedStepSizeIntegrator<Equation> const&
ParseFixedStepSizeIntegrator(std::string const& integrator_kind) {
  serialization::FixedStepSizeIntegrator::Kind kind;
  CHECK(serialization::FixedStepSizeIntegrator::Kind_Parse(integrator_kind,
                                                           &kind))
      << "'" << integrator_kind
      << "' is not a valid FixedStepSizeIntegrator.Kind";
  serialization::FixedStepSizeIntegrator message;
  message.set_kind(kind);
  return ReadFixedStepSizeIntegratorFromMessage<Equation>(message);
}

#define PRINCIPIA_READ_ASS_INTEGRATOR_EEGRKN(method)                 \
  if constexpr (is_instance_of_v<                                    \
                    ExplicitSecondOrderOrdinaryDifferentialEquation, \
                    ODE>) {                                          \
    return EmbeddedExplicitGeneralizedRungeKuttaNyströmIntegrator<   \
        methods::method,                                             \
        ODE>();                                                      \
  } else {                                                           \
    std::abort();                                                    \
  }

#define PRINCIPIA_READ_ASS_INTEGRATOR_EERKN(method)                      \
  if constexpr (is_instance_of_v<SpecialSecondOrderDifferentialEquation, \
                                 ODE>) {                                 \
    return EmbeddedExplicitRungeKuttaNyströmIntegrator<methods::method,  \
                                                       ODE>();           \
  } else {                                                               \
    std::abort();                                                        \
  }

#define PRINCIPIA_READ_ASS_INTEGRATOR_EERK(method) LOG(FATAL) << "NYI"

template<typename ODE>
AdaptiveStepSizeIntegrator<ODE> const&
ReadAdaptiveStepSizeIntegratorFromMessage(
    serialization::AdaptiveStepSizeIntegrator const& message) {
  switch (message.kind()) {
    PRINCIPIA_ASS_INTEGRATOR_CASES(PRINCIPIA_READ_ASS_INTEGRATOR_EEGRKN,
                                   PRINCIPIA_READ_ASS_INTEGRATOR_EERKN,
                                   PRINCIPIA_READ_ASS_INTEGRATOR_EERK)
    default:
      LOG(FATAL) << message.kind();
      std::abort();
  }
  LOG(FATAL) << message.kind();
  std::abort();
}

#undef PRINCIPIA_READ_ASS_INTEGRATOR_EEGRKN
#undef PRINCIPIA_READ_ASS_INTEGRATOR_EERKN
#undef PRINCIPIA_READ_ASS_INTEGRATOR_EERK

#define PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EEGRKN(method)        \
  if constexpr (is_instance_of_v<                                    \
                    ExplicitSecondOrderOrdinaryDifferentialEquation, \
                    ODE>) {                                          \
    auto const& integrator =                                         \
        EmbeddedExplicitGeneralizedRungeKuttaNyströmIntegrator<      \
            methods::method,                                         \
            ODE>();                                                  \
    return ReadEegrknInstanceFromMessage(extension,                  \
                                         problem,                    \
                                         append_state,               \
                                         tolerance_to_error_ratio,   \
                                         parameters,                 \
                                         step,                       \
                                         first_use,                  \
                                         integrator);                \
  } else {                                                           \
    std::abort();                                                    \
  }

#define PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EERKN(method)                 \
  if constexpr (is_instance_of_v<SpecialSecondOrderDifferentialEquation,     \
                                 ODE>) {                                     \
    auto const& integrator =                                                 \
        EmbeddedExplicitRungeKuttaNyströmIntegrator<methods::method, ODE>(); \
    return ReadEerknInstanceFromMessage(extension,                           \
                                        problem,                             \
                                        append_state,                        \
                                        tolerance_to_error_ratio,            \
                                        parameters,                          \
                                        step,                                \
                                        first_use,                           \
                                        integrator);                         \
  } else {                                                                   \
    std::abort();                                                            \
  }

#define PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EERK(method) LOG(FATAL) << "NYI"

template<typename ODE>
not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>
ReadAdaptiveStepSizeIntegratorInstanceFromMessage(
    serialization::IntegratorInstance const& message,
    ODE const& equation,
    typename AdaptiveStepSizeIntegrator<ODE>::AppendState const& append_state,
    typename AdaptiveStepSizeIntegrator<ODE>::ToleranceToErrorRatio const&
        tolerance_to_error_ratio)
  requires serializable<typename ODE::State> {
  using Serializer = DoubleOrQuantitySerializer<
      typename ODE::IndependentVariableDifference,
      serialization::AdaptiveStepSizeIntegratorInstance::Step>;
  InitialValueProblem<ODE> problem;
  problem.equation = equation;
  problem.initial_state =
      ODE::State::ReadFromMessage(message.current_state());

  CHECK(message.HasExtension(
      serialization::AdaptiveStepSizeIntegratorInstance::extension))
      << "Not an adaptive-step integrator instance " << message.DebugString();
  auto const& extension = message.GetExtension(
      serialization::AdaptiveStepSizeIntegratorInstance::extension);
  bool const is_pre_hesse = !extension.has_step();
  bool const is_pre_cartan = is_pre_hesse && !extension.has_time_step();
  LOG_IF(WARNING, is_pre_hesse)
      << "Reading pre-" << (is_pre_cartan ? "Cartan" : "Hesse")
      << " AdaptiveStepSizeIntegrator Instance";

  auto const parameters =
      AdaptiveStepSizeIntegrator<ODE>::Parameters::ReadFromMessage(
          extension.parameters());
  typename ODE::IndependentVariableDifference step;
  bool first_use;
  if (is_pre_cartan) {
    step = parameters.first_step;
    first_use = true;
  } else if (is_pre_hesse) {
    step = Time::ReadFromMessage(extension.time_step());
    first_use = extension.first_use();
  } else {
    step = Serializer::ReadFromMessage(extension.step());
    first_use = extension.first_use();
  }

  switch (extension.integrator().kind()) {
    PRINCIPIA_ASS_INTEGRATOR_CASES(
        PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EEGRKN,
        PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EERKN,
        PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EERK)
    default:
      LOG(FATAL) << message.DebugString();
      std::abort();
  }
  LOG(FATAL) << message.DebugString();
  std::abort();
}

#undef PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EEGRKN
#undef PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EERKN
#undef PRINCIPIA_READ_ASS_INTEGRATOR_INSTANCE_EERK

#define PRINCIPIA_READ_FSS_INTEGRATOR_ELMS(method)                    \
  if constexpr (is_instance_of_v<                                     \
                    ExplicitFirstOrderOrdinaryDifferentialEquation,   \
                    ODE>) {                                           \
    return ExplicitLinearMultistepIntegrator<methods::method, ODE>(); \
  } else {                                                            \
    std::abort();                                                     \
  }

#define PRINCIPIA_READ_FSS_INTEGRATOR_ERK(method)                   \
  if constexpr (is_instance_of_v<                                   \
                    ExplicitFirstOrderOrdinaryDifferentialEquation, \
                    ODE>) {                                         \
    return ExplicitRungeKuttaIntegrator<methods::method, ODE>();    \
  } else {                                                          \
    std::abort();                                                   \
  }

#define PRINCIPIA_READ_FSS_INTEGRATOR_SLMS(method)                       \
  if constexpr (is_instance_of_v<SpecialSecondOrderDifferentialEquation, \
                                 ODE>) {                                 \
    return SymmetricLinearMultistepIntegrator<methods::method, ODE>();   \
  } else {                                                               \
    std::abort();                                                        \
  }

#define PRINCIPIA_READ_FSS_INTEGRATOR_SPRK(method)                             \
  if constexpr (is_instance_of_v<DecomposableFirstOrderDifferentialEquation,   \
                                 ODE>) {                                       \
    serialization::FixedStepSizeIntegratorInstance instance;                   \
    *instance.mutable_integrator() = message;                                  \
    return ReadSprkFromMessage<FixedStepSizeIntegrator<ODE> const&,            \
                               ODE,                                            \
                               methods::method,                                \
                               methods::method::first_same_as_last>(instance); \
  } else {                                                                     \
    std::abort();                                                              \
  }

#define PRINCIPIA_READ_FSS_INTEGRATOR_SRKN(method)                        \
  if constexpr (is_instance_of_v<SpecialSecondOrderDifferentialEquation,  \
                                 ODE>) {                                  \
    return SymplecticRungeKuttaNyströmIntegrator<methods::method, ODE>(); \
  } else {                                                                \
    std::abort();                                                         \
  }

template<typename ODE>
FixedStepSizeIntegrator<ODE> const& ReadFixedStepSizeIntegratorFromMessage(
    serialization::FixedStepSizeIntegrator const& message) {
  switch (message.kind()) {
    PRINCIPIA_FSS_INTEGRATOR_CASES(PRINCIPIA_READ_FSS_INTEGRATOR_ELMS,
                                   PRINCIPIA_READ_FSS_INTEGRATOR_ERK,
                                   PRINCIPIA_READ_FSS_INTEGRATOR_SLMS,
                                   PRINCIPIA_READ_FSS_INTEGRATOR_SPRK,
                                   PRINCIPIA_READ_FSS_INTEGRATOR_SRKN
                                  )
    default:
      LOG(FATAL) << message.kind();
      std::abort();
  }
}

#undef PRINCIPIA_READ_FSS_INTEGRATOR_ELMS
#undef PRINCIPIA_READ_FSS_INTEGRATOR_ERK
#undef PRINCIPIA_READ_FSS_INTEGRATOR_SLMS
#undef PRINCIPIA_READ_FSS_INTEGRATOR_SPRK
#undef PRINCIPIA_READ_FSS_INTEGRATOR_SRKN

#define PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_ELMS(method) LOG(FATAL) << "NYI"

#define PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_ERK(method) LOG(FATAL) << "NYI"

#define PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SLMS(method)                 \
  if constexpr (is_instance_of_v<SpecialSecondOrderDifferentialEquation,    \
                                 ODE>) {                                    \
    auto const& integrator =                                                \
        SymmetricLinearMultistepIntegrator<methods::method, ODE>();         \
    return ReadSlmsInstanceFromMessage(                                     \
        extension, problem, append_state, step, integrator);                \
  } else {                                                                  \
    LOG(FATAL) << "Incorrect ODE for an SLMS: " << extension.DebugString(); \
  }

// An SPRK can be viewed as an SRKN, so we need to check for both kinds of ODE.
#define PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SPRK(method)                  \
  if constexpr (is_instance_of_v<DecomposableFirstOrderDifferentialEquation, \
                                 ODE> ||                                     \
                is_instance_of_v<SpecialSecondOrderDifferentialEquation,     \
                                 ODE>) {                                     \
    return ReadSprkFromMessage<                                              \
        not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>,       \
        ODE,                                                                 \
        methods::method,                                                     \
        methods::method::first_same_as_last>(                                \
        extension, problem, append_state, step);                             \
  } else {                                                                   \
    LOG(FATAL) << "Incorrect ODE for an SPRK: " << extension.DebugString();  \
  }

#define PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SRKN(method)                 \
  if constexpr (is_instance_of_v<SpecialSecondOrderDifferentialEquation,    \
                                 ODE>) {                                    \
    auto const& integrator =                                                \
        SymplecticRungeKuttaNyströmIntegrator<methods::method, ODE>();      \
    return ReadSrknInstanceFromMessage(                                     \
        extension, problem, append_state, step, integrator);                \
  } else {                                                                  \
    LOG(FATAL) << "Incorrect ODE for an SRKN: " << extension.DebugString(); \
  }

template<typename ODE>
not_null<std::unique_ptr<typename Integrator<ODE>::Instance>>
ReadFixedStepSizeIntegratorInstanceFromMessage(
    serialization::IntegratorInstance const& message,
    ODE const& equation,
    typename FixedStepSizeIntegrator<ODE>::AppendState const& append_state)
  requires serializable<typename ODE::State> {
  InitialValueProblem<ODE> problem;
  problem.equation = equation;
  problem.initial_state =
      ODE::State::ReadFromMessage(message.current_state());

  CHECK(message.HasExtension(
      serialization::FixedStepSizeIntegratorInstance::extension))
      << "Not a fixed-step integrator instance " << message.DebugString();
  auto const& extension = message.GetExtension(
      serialization::FixedStepSizeIntegratorInstance::extension);
  Time const step = Time::ReadFromMessage(extension.step());

  switch (extension.integrator().kind()) {
    PRINCIPIA_FSS_INTEGRATOR_CASES(
        PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_ELMS,
        PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_ERK,
        PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SLMS,
        PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SPRK,
        PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SRKN
      )
    default:
      LOG(FATAL) << message.DebugString();
  }
}

#undef PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_ELMS
#undef PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_ERK
#undef PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SLMS
#undef PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SPRK
#undef PRINCIPIA_READ_FSS_INTEGRATOR_INSTANCE_SRKN

#undef PRINCIPIA_INTEGRATOR_CASE
#undef PRINCIPIA_ASS_INTEGRATOR_CASES
#undef PRINCIPIA_FSS_INTEGRATOR_CASES

}  // namespace internal
}  // namespace _integrator_deserialization
}  // namespace integrators
}  // namespace principia
