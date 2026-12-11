export module principia.ksp_plugin_test.mock_renderer;

import std;

import "gmock/gmock.h";

import principia.base.not_null;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.geometry.space_transformations;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.renderer;  // 🧙 For Renderer.
import principia.ksp_plugin_test.mock_celestial;
import principia.physics.mock_rigid_reference_frame;
import principia.physics.reference_frame;

namespace principia {
namespace ksp_plugin {
namespace _renderer {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space;
using namespace principia::geometry::_space_transformations;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_renderer;
using namespace principia::ksp_plugin_test::_mock_celestial;
using namespace principia::physics::_mock_rigid_reference_frame;
using namespace principia::physics::_rigid_reference_frame;

export {

MockCelestial* const sun = new MockCelestial;

class MockRenderer : public Renderer {
 public:
  MockRenderer()
      : Renderer(sun,
                 std::make_unique<
                     MockRigidReferenceFrame<Barycentric, Navigation>>()){};

  MOCK_METHOD(void,
              SetPlottingFrame,
              (not_null<std::unique_ptr<PlottingFrame>> plotting_frame),
              (override));

  MOCK_METHOD(not_null<PlottingFrame const*>,
              GetPlottingFrame,
              (),
              (const, override));

  MOCK_METHOD((OrthogonalMap<Barycentric, World>),
              BarycentricToWorld,
              ((Rotation<Barycentric, AliceSun> const& planetarium_rotation)),
              (const, override));
  MOCK_METHOD((Similarity<Navigation, World>),
              PlottingToWorld,
              (Instant const& time,
               Position<World> const& sun_world_position,
               (Rotation<Barycentric, AliceSun> const& planetarium_rotation)),
              (const, override));
  MOCK_METHOD((Similarity<World, Navigation>),
              WorldToPlotting,
              (Instant const& time,
               Position<World> const& sun_world_position,
               (Rotation<Barycentric, AliceSun> const& planetarium_rotation)),
              (const, override));
};

}  // export
}  // namespace internal

export using internal::MockRenderer;

}  // namespace _renderer

export namespace _mock_renderer = _renderer;

}  // namespace ksp_plugin

export namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
