export module principia.ksp_plugin_test.mock_planetarium;

import "gmock/gmock.h";

import principia.base.not_null;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.orthogonal_map;
import principia.geometry.perspective;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.planetarium;  // 🧙 For Planetarium.
import principia.physics.ephemeris;
import principia.quantities.si;
import principia.testing_utilities.make_not_null;

namespace principia {
namespace ksp_plugin {
namespace _planetarium {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_perspective;
using namespace principia::geometry::_signature;
using namespace principia::geometry::_space;
using namespace principia::geometry::_space_transformations;
using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_ephemeris;
using namespace principia::quantities::_si;
using namespace principia::testing_utilities::_make_not_null;

export {

class MockPlanetarium : public Planetarium {
 public:
  MockPlanetarium()
      : Planetarium(
            Planetarium::Parameters(1.0, 1.0 * Radian, 1.0 * Radian),
            Perspective<Navigation, Camera>(
                RigidTransformation<Navigation, Camera>(
                    Navigation::origin,
                    Camera::origin,
                    Signature<Navigation, Camera>::CentralInversion()
                    .Forget<OrthogonalMap>()).Forget<Similarity>(),
                1 * Metre),
            make_not_null<Ephemeris<Barycentric> const*>(),
            make_not_null<NavigationFrame const*>(),
            [](Instant const&, Position<Navigation> const& plotted_point) {
              constexpr auto inverse_scale_factor = 1 / (6000 * Metre);
              return ScaledSpacePoint::FromCoordinates(
                  ((plotted_point - Navigation::origin) *
                   inverse_scale_factor).coordinates());
            }) {}
};

}  // export
}  // namespace internal

export using internal::MockPlanetarium;

}  // namespace _planetarium

export namespace _mock_planetarium = _planetarium;

}  // namespace ksp_plugin

export namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
