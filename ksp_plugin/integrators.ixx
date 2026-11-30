export module principia.ksp_plugin.integrators;

import principia.ksp_plugin.frames;
import principia.physics.discrete_trajectory_segment;
import principia.physics.ephemeris;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace ksp_plugin {
namespace _integrators {
namespace internal {

using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_discrete_trajectory_segment;
using namespace principia::physics::_ephemeris;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

export {

// Parameters for downsampling after fixed-step integration.
DiscreteTrajectorySegment<Barycentric>::DownsamplingParameters
DefaultDownsamplingParameters();

// Parameters for the orbit analyser.  Finer-grained than the default to obtain
// reasonable element.  The 10'000 times smaller tolerance results in
// trajectories that are about 10 times as big.
DiscreteTrajectorySegment<Barycentric>::DownsamplingParameters
OrbitAnalyserDownsamplingParameters();

// Factories for parameters used to control integration.
Ephemeris<Barycentric>::AccuracyParameters
DefaultEphemerisAccuracyParameters();
Ephemeris<Barycentric>::FixedStepParameters
DefaultEphemerisFixedStepParameters();
Ephemeris<Barycentric>::GeneralizedAdaptiveStepParameters
DefaultBurnParameters();
Ephemeris<Barycentric>::FixedStepParameters DefaultHistoryParameters();
Ephemeris<Barycentric>::AdaptiveStepParameters DefaultPredictionParameters();
Ephemeris<Barycentric>::AdaptiveStepParameters DefaultPsychohistoryParameters();

}  // export
}  // namespace internal

export using internal::DefaultBurnParameters;
export using internal::DefaultDownsamplingParameters;
export using internal::DefaultEphemerisAccuracyParameters;
export using internal::DefaultEphemerisFixedStepParameters;
export using internal::DefaultHistoryParameters;
export using internal::DefaultPredictionParameters;
export using internal::DefaultPsychohistoryParameters;
export using internal::OrbitAnalyserDownsamplingParameters;

}  // namespace _integrators
}  // namespace ksp_plugin
}  // namespace principia
