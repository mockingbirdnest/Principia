import std;

import "benchmark/benchmark.h";

import principia.base.not_null;
import principia.base.status_utilities;  // 🧙 For CHECK_OK.
import principia.geometry.frame;
import principia.geometry.instant;
import principia.geometry.space;
import principia.integrators.methods;
import principia.integrators.symplectic_runge_kutta_nyström_integrator;
import principia.ksp_plugin.frames;
import principia.physics.barycentric_rotating_reference_frame;
import principia.physics.body;
import principia.physics.body_centred_non_rotating_reference_frame;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory;
import principia.physics.discrete_trajectory_view;
import principia.physics.ephemeris;
import principia.physics.massive_body;
import principia.physics.massless_body;
import principia.physics.reference_frame;
import principia.physics.rigid_reference_frame;
import principia.physics.rotating_pulsating_reference_frame;
import principia.physics.solar_system;
import principia.quantities.astronomy;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;
import principia.testing_utilities.solar_system_factory;

// .\Release\x64\benchmarks.exe --benchmark_filter=Rotating.*ReferenceFrame --benchmark_repetitions=5  // NOLINT(whitespace/line_length)

namespace principia {
namespace physics {
namespace {

using namespace principia::base::_not_null;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::integrators::_methods;
using namespace principia::integrators::_symplectic_runge_kutta_nyström_integrator;  // NOLINT
using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_barycentric_rotating_reference_frame;
using namespace principia::physics::_body;
using namespace principia::physics::_body_centred_non_rotating_reference_frame;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_discrete_trajectory_view;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_massless_body;
using namespace principia::physics::_reference_frame;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::physics::_rotating_pulsating_reference_frame;
using namespace principia::physics::_solar_system;
using namespace principia::quantities::_astronomy;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_solar_system_factory;

using Rendering = Frame<struct RenderingTag>;

template<typename F, template<typename> class T>
void FillLinearTrajectory(Position<F> const& initial,
                          Velocity<F> const& velocity,
                          Instant const& t0,
                          Time const& Δt,
                          int const steps,
                          T<F>& trajectory) {
  for (int i = 0; i < steps; ++i) {
    Time const iΔt = i * Δt;
    Displacement<F> const displacement_i = velocity * iΔt;
    CHECK_OK(trajectory.Append(
        t0 + iΔt, DegreesOfFreedom<F>(initial + displacement_i, velocity)));
  }
}

// This code is derived from Plugin::RenderTrajectory.
std::vector<std::pair<Position<Barycentric>, Position<Barycentric>>>
ApplyReferenceFrame(
    not_null<ReferenceFrame<Barycentric, Rendering>*> const reference_frame,
    DiscreteTrajectoryView<Barycentric> const& trajectory) {
  std::vector<std::pair<Position<Barycentric>,
                        Position<Barycentric>>> result;

  // Compute the trajectory in the rendering frame.
  DiscreteTrajectory<Rendering> intermediate_trajectory;
  for (auto const& [time, degrees_of_freedom] : trajectory) {
    CHECK_OK(intermediate_trajectory.Append(
        time,
        reference_frame->ToThisFrameAtTimeSimilarly(time)(degrees_of_freedom)));
  }

  // Render the trajectory at current time in `Rendering`.
  Instant const& current_time = intermediate_trajectory.back().time;
  DiscreteTrajectory<Rendering>::iterator initial_it =
      intermediate_trajectory.begin();
  DiscreteTrajectory<Rendering>::iterator const intermediate_end =
      intermediate_trajectory.end();
  auto const& to_rendering_frame_at_current_time =
      reference_frame->FromThisFrameAtTimeSimilarly(current_time).similarity();
  if (initial_it != intermediate_end) {
    for (auto final_it = initial_it;
         ++final_it, final_it != intermediate_end;
         initial_it = final_it) {
      result.emplace_back(to_rendering_frame_at_current_time(
                              initial_it->degrees_of_freedom.position()),
                          to_rendering_frame_at_current_time(
                              final_it->degrees_of_freedom.position()));
    }
  }
  return result;
}

// This code is derived from Plugin::RenderTrajectory.
std::vector<std::pair<Position<Barycentric>, Position<Barycentric>>>
ApplyRigidReferenceFrame(
    not_null<RigidReferenceFrame<Barycentric,
                                 Rendering>*> const reference_frame,
    DiscreteTrajectoryView<Barycentric> const& trajectory) {
  std::vector<std::pair<Position<Barycentric>,
                        Position<Barycentric>>> result;

  // Compute the trajectory in the rendering frame.
  DiscreteTrajectory<Rendering> intermediate_trajectory;
  for (auto const& [time, degrees_of_freedom] : trajectory) {
    CHECK_OK(intermediate_trajectory.Append(
        time,
        reference_frame->ToThisFrameAtTime(time)(degrees_of_freedom)));
  }

  // Render the trajectory at current time in `Rendering`.
  Instant const& current_time = intermediate_trajectory.back().time;
  DiscreteTrajectory<Rendering>::iterator initial_it =
      intermediate_trajectory.begin();
  DiscreteTrajectory<Rendering>::iterator const intermediate_end =
      intermediate_trajectory.end();
  auto const& to_rendering_frame_at_current_time =
      reference_frame->FromThisFrameAtTime(current_time).rigid_transformation();
  if (initial_it != intermediate_end) {
    for (auto final_it = initial_it;
         ++final_it, final_it != intermediate_end;
         initial_it = final_it) {
      result.emplace_back(to_rendering_frame_at_current_time(
                              initial_it->degrees_of_freedom.position()),
                          to_rendering_frame_at_current_time(
                              final_it->degrees_of_freedom.position()));
    }
  }
  return result;
}

void BM_BodyCentredNonRotatingReferenceFrame(benchmark::State& state) {
  Time const Δt = 5 * Minute;
  int const steps = state.range(0);

  SolarSystem<Barycentric> const solar_system(
      SOLUTION_DIR / "astronomy" / "sol_gravity_model.proto.txt",
      SOLUTION_DIR / "astronomy" /
          "sol_initial_state_jd_2433282_500000000.proto.txt",
      /*ignore_frame=*/true);
  auto const ephemeris = solar_system.MakeEphemeris(
      /*accuracy_parameters=*/{/*fitting_tolerance=*/5 * Milli(Metre),
                               /*geopotential_tolerance=*/0x1p-24},
      Ephemeris<Barycentric>::FixedStepParameters(
          SymplecticRungeKuttaNyströmIntegrator<
              McLachlanAtela1992Order5Optimal,
              Ephemeris<Barycentric>::NewtonianMotionEquation>(),
          /*step=*/45 * Minute));
  CHECK_OK(ephemeris->Prolong(solar_system.epoch() + steps * Δt));

  not_null<MassiveBody const*> const earth =
      solar_system.massive_body(*ephemeris, "Earth");

  MasslessBody const probe;
  Position<Barycentric> const probe_initial_position =
      Barycentric::origin + Displacement<Barycentric>(
                                     {0.5 * AstronomicalUnit,
                                      -1 * AstronomicalUnit,
                                      0 * AstronomicalUnit});
  Velocity<Barycentric> const probe_velocity =
      Velocity<Barycentric>({0 * si::Unit<Speed>,
                             100 * Kilo(Metre) / Second,
                             0 * si::Unit<Speed>});
  DiscreteTrajectory<Barycentric> probe_trajectory;
  FillLinearTrajectory<Barycentric, DiscreteTrajectory>(probe_initial_position,
                                                        probe_velocity,
                                                        solar_system.epoch(),
                                                        Δt,
                                                        steps,
                                                        probe_trajectory);

  BodyCentredNonRotatingReferenceFrame<Barycentric, Rendering>
      reference_frame(ephemeris.get(), earth);
  for (auto _ : state) {
    auto v = ApplyRigidReferenceFrame(
        &reference_frame, DiscreteTrajectoryView(&probe_trajectory));
  }
}

void BM_BarycentricRotatingReferenceFrame(benchmark::State& state) {
  Time const Δt = 5 * Minute;
  int const steps = state.range(0);

  SolarSystem<Barycentric> const solar_system(
      SOLUTION_DIR / "astronomy" / "sol_gravity_model.proto.txt",
      SOLUTION_DIR / "astronomy" /
          "sol_initial_state_jd_2433282_500000000.proto.txt",
      /*ignore_frame=*/true);
  auto const ephemeris = solar_system.MakeEphemeris(
      /*accuracy_parameters=*/{/*fitting_tolerance=*/5 * Milli(Metre),
                               /*geopotential_tolerance=*/0x1p-24},
      Ephemeris<Barycentric>::FixedStepParameters(
          SymplecticRungeKuttaNyströmIntegrator<
              McLachlanAtela1992Order5Optimal,
              Ephemeris<Barycentric>::NewtonianMotionEquation>(),
          /*step=*/45 * Minute));
  CHECK_OK(ephemeris->Prolong(solar_system.epoch() + steps * Δt));

  not_null<MassiveBody const*> const earth =
      solar_system.massive_body(*ephemeris, "Earth");
  not_null<MassiveBody const*> const venus =
      solar_system.massive_body(*ephemeris, "Venus");

  MasslessBody const probe;
  Position<Barycentric> const probe_initial_position =
      Barycentric::origin + Displacement<Barycentric>({0.5 * AstronomicalUnit,
                                                       -1 * AstronomicalUnit,
                                                       0 * AstronomicalUnit});
  Velocity<Barycentric> const probe_velocity =
      Velocity<Barycentric>({0 * si::Unit<Speed>,
                             100 * Kilo(Metre) / Second,
                             0 * si::Unit<Speed>});
  DiscreteTrajectory<Barycentric> probe_trajectory;
  FillLinearTrajectory<Barycentric, DiscreteTrajectory>(probe_initial_position,
                                                        probe_velocity,
                                                        solar_system.epoch(),
                                                        Δt,
                                                        steps,
                                                        probe_trajectory);

  BarycentricRotatingReferenceFrame<Barycentric, Rendering>
      reference_frame(ephemeris.get(), earth, venus);
  for (auto _ : state) {
    auto v = ApplyRigidReferenceFrame(
        &reference_frame, DiscreteTrajectoryView(&probe_trajectory));
  }
}

void BM_RotatingPulsatingReferenceFrame(benchmark::State& state) {
  Time const Δt = 5 * Minute;
  int const steps = state.range(0);

  SolarSystem<Barycentric> const solar_system(
      SOLUTION_DIR / "astronomy" / "sol_gravity_model.proto.txt",
      SOLUTION_DIR / "astronomy" /
          "sol_initial_state_jd_2433282_500000000.proto.txt",
      /*ignore_frame=*/true);
  auto const ephemeris = solar_system.MakeEphemeris(
      /*accuracy_parameters=*/{/*fitting_tolerance=*/5 * Milli(Metre),
                               /*geopotential_tolerance=*/0x1p-24},
      Ephemeris<Barycentric>::FixedStepParameters(
          SymplecticRungeKuttaNyströmIntegrator<
              McLachlanAtela1992Order5Optimal,
              Ephemeris<Barycentric>::NewtonianMotionEquation>(),
          /*step=*/45 * Minute));
  CHECK_OK(ephemeris->Prolong(solar_system.epoch() + steps * Δt));

  MasslessBody const probe;
  Position<Barycentric> const probe_initial_position =
      Barycentric::origin + Displacement<Barycentric>({0.5 * AstronomicalUnit,
                                                       -1 * AstronomicalUnit,
                                                       0 * AstronomicalUnit});
  Velocity<Barycentric> const probe_velocity =
      Velocity<Barycentric>({0 * si::Unit<Speed>,
                             100 * Kilo(Metre) / Second,
                             0 * si::Unit<Speed>});
  DiscreteTrajectory<Barycentric> probe_trajectory;
  FillLinearTrajectory<Barycentric, DiscreteTrajectory>(probe_initial_position,
                                                        probe_velocity,
                                                        solar_system.epoch(),
                                                        Δt,
                                                        steps,
                                                        probe_trajectory);

  // The Sun-Neptune frame.
  std::vector<not_null<MassiveBody const*>> primaries;
  std::vector<not_null<MassiveBody const*>> secondaries;
  for (int i = SolarSystemFactory::Sun; i <= SolarSystemFactory::LastBody;
       ++i) {
    switch (i) {
      case SolarSystemFactory::Pluto:
      case SolarSystemFactory::Charon:
      case SolarSystemFactory::Eris:
        continue;
      case SolarSystemFactory::Neptune:
      case SolarSystemFactory::Triton:
        secondaries.push_back(
            solar_system.massive_body(*ephemeris, SolarSystemFactory::name(i)));
        break;
      default:
        primaries.push_back(
            solar_system.massive_body(*ephemeris, SolarSystemFactory::name(i)));
    }
  }

  RotatingPulsatingReferenceFrame<Barycentric, Rendering>
      reference_frame(ephemeris.get(), primaries, secondaries);
  for (auto _ : state) {
    auto v = ApplyReferenceFrame(&reference_frame,
                                 DiscreteTrajectoryView(&probe_trajectory));
  }
}

int const iterations = (1000 << 10) + 1;

BENCHMARK(BM_BodyCentredNonRotatingReferenceFrame)
    ->Arg(iterations)
    ->Unit(benchmark::kMillisecond);
BENCHMARK(BM_BarycentricRotatingReferenceFrame)
    ->Arg(iterations)
    ->Unit(benchmark::kMillisecond);
BENCHMARK(BM_RotatingPulsatingReferenceFrame)
    ->Arg(iterations)
    ->Unit(benchmark::kMillisecond);

}  // namespace
}  // namespace physics
}  // namespace principia
