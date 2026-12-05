export module principia.ksp_plugin_test.mock_manœuvre;

import "gmock/gmock.h";

import principia.ksp_plugin.manœuvre;  // 🧙 For Manœuvre.

namespace principia {
namespace ksp_plugin {
namespace _manœuvre {
namespace internal {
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

namespace _mock_manœuvre = _manœuvre;

}  // namespace ksp_plugin

namespace ksp_plugin_test = ksp_plugin;

}  // namespace principia
