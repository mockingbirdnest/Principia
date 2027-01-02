export module principia.physics.tensors;

import principia.base.algebra;
import principia.geometry.grassmann;
import principia.geometry.symmetric_bilinear_form;
import principia.quantities.named_quantities;
import principia.quantities.quantities;

namespace principia {
namespace physics {
namespace _tensors {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_symmetric_bilinear_form;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

template<typename Frame>
using InertiaTensor = BivectorSymmetricBilinearForm<MomentOfInertia, Frame>;

// The type of the Jacobian of the gravitational acceleration field.
template<typename Frame>
using JacobianOfAcceleration =
    VectorSymmetricBilinearForm<Inverse<Square<Time>>, Frame>;

}  // export
}  // namespace internal

export using internal::InertiaTensor;
export using internal::JacobianOfAcceleration;

}  // namespace _tensors
}  // namespace physics
}  // namespace principia
