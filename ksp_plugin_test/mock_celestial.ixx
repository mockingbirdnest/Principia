export module principia.ksp_plugin_test.mock_celestial;

import "gmock/gmock.h";

import principia.geometry.instant;
import principia.geometry.space;
import principia.ksp_plugin.celestial;  // 🧙 For Celestial.
import principia.ksp_plugin.frames;
import principia.physics.body;
import principia.physics.degrees_of_freedom;
import principia.testing_utilities.make_not_null;

namespace principia {
namespace ksp_plugin {
namespace _celestial {
namespace internal {

using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_rotating_body;
using namespace principia::testing_utilities::_make_not_null;

export {

class MockCelestial : public Celestial {
 public:
  MockCelestial()
      : Celestial(make_not_null<RotatingBody<Barycentric> const*>()) {}

  MOCK_METHOD(DegreesOfFreedom<Barycentric>,
              current_degrees_of_freedom,
              (Instant const& current_time),
              (const, override));
  MOCK_METHOD(Position<Barycentric>,
              current_position,
              (Instant const& current_time),
              (const, override));
  MOCK_METHOD(Velocity<Barycentric>,
              current_velocity,
              (Instant const& current_time),
              (const, override));
};

}  // export
}  // namespace internal

export using internal::MockCelestial;

}  // namespace _celestial

export namespace _mock_celestial = _celestial;

}  // namespace ksp_plugin

export namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
