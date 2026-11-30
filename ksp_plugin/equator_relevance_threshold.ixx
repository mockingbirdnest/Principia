export module principia.ksp_plugin.equator_relevance_threshold;

import principia.ksp_plugin.frames;
import principia.physics.rotating_body;
import principia.quantities.quantities;

namespace principia {
namespace ksp_plugin {
namespace _equator_relevance_threshold {
namespace internal {

using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_rotating_body;
using namespace principia::quantities::_quantities;

export {

// Returns a distance from `body` that we consider is too far for the equator to
// be of interest.  Specifically, this distance is the maximum of
// - the semimajor axis of a supersynchronous orbit (1 orbit for 2 body
//   revolutions);
// - the distance at which a `Geopotential` with a tolerance of 0x1p-24 starts
//   damping dynamical oblateness;
Length EquatorRelevanceThreshold(RotatingBody<Barycentric> const& body);

}  // export
}  // namespace internal

export using internal::EquatorRelevanceThreshold;

}  // namespace _equator_relevance_threshold
}  // namespace ksp_plugin
}  // namespace principia
