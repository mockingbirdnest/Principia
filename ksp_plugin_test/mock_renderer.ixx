export module principia.ksp_plugin_test.mock_renderer;

import std;

import "gmock/gmock.h";

import principia.ksp_plugin_test.mock_celestial;
import principia.physics.mock_rigid_reference_frame;
import principia.physics.rigid_reference_frame;

namespace principia {
namespace ksp_plugin {
namespace _renderer {
namespace internal {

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

namespace _mock_renderer = _renderer;

}  // namespace ksp_plugin

namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
