module principia.ksp_plugin.equator_relevance_threshold;

import std;

import principia.numerics.elementary_functions;
import principia.physics.geopotential;
import principia.physics.oblate_body;
import principia.quantities.si;

namespace principia {
namespace ksp_plugin {
namespace _equator_relevance_threshold {
namespace internal {

using namespace principia::numerics::_elementary_functions;
using namespace principia::physics::_geopotential;
using namespace principia::physics::_oblate_body;
using namespace principia::quantities::_si;

Length EquatorRelevanceThreshold(RotatingBody<Barycentric> const& body) {
  auto const* const oblate_body =
      dynamic_cast<OblateBody<Barycentric> const*>(&body);
  Length const j2_threshold =
      oblate_body == nullptr
          ? 0 * Metre
          : Geopotential<Barycentric>(
                oblate_body,
                /*tolerance=*/0x1p-24).degree_damping()[2].inner_threshold();
  Length const supersynchronous_threshold =
      Cbrt(body.gravitational_parameter() /
           Pow<2>(body.angular_frequency() / (2 * Radian)));
  return std::max(j2_threshold, supersynchronous_threshold);
}

}  // namespace internal
}  // namespace _equator_relevance_threshold
}  // namespace ksp_plugin
}  // namespace principia
