export module principia.physics.degrees_of_freedom;

import principia.geometry.direct_sum;
import principia.geometry.space;

namespace principia {
namespace physics {
namespace _degrees_of_freedom {
namespace internal {

using namespace principia::geometry::_direct_sum;
using namespace principia::geometry::_space;

export {

template<typename Frame>
using DegreesOfFreedom = DirectSum<Position<Frame>, Velocity<Frame>>;

template<typename Frame>
using RelativeDegreesOfFreedom =
    DirectSum<Displacement<Frame>, Velocity<Frame>>;

}  // export
}  // namespace internal

export using internal::DegreesOfFreedom;
export using internal::RelativeDegreesOfFreedom;

}  // namespace _degrees_of_freedom
}  // namespace physics
}  // namespace principia
