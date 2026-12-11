export module principia.ksp_plugin_test.mock_manœuvre;

import "gmock/gmock.h";

import principia.geometry.grassmann;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.ksp_plugin.manœuvre;  // 🧙 For Manœuvre.
import principia.physics.reference_frame;
import principia.quantities.quantities;

namespace principia {
namespace ksp_plugin {
namespace _manœuvre {
namespace internal {

using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_space;
using namespace principia::physics::_reference_frame;
using namespace principia::quantities::_quantities;

export {

template<typename InertialFrame, typename Frame>
class MockManœuvre : public Manœuvre<InertialFrame, Frame>{
 public:
  using Intensity = typename Manœuvre<InertialFrame, Frame>::Intensity;
  using Timing = typename Manœuvre<InertialFrame, Frame>::Timing;
  using Burn = typename Manœuvre<InertialFrame, Frame>::Burn;

  MockManœuvre(Mass const& initial_mass,
               Burn const& burn)
    : Manœuvre<InertialFrame, Frame>(initial_mass, burn) {}

  MOCK_METHOD((Vector<double, InertialFrame>),
              InertialDirection,
              (),
              (const, override));

  MOCK_METHOD((OrthogonalMap<Frenet<Frame>, InertialFrame>),
              FrenetFrame,
              (),
              (const, override));
};

}  // export
}  // namespace internal

export using internal::MockManœuvre;

}  // namespace _manœuvre

export namespace _mock_manœuvre = _manœuvre;

}  // namespace ksp_plugin

export namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
