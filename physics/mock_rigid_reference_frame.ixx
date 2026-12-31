export module principia.physics.mock_rigid_reference_frame;

import "absl/hash/hash.h";
import "base/macros.hpp"; // 🧙 For PRINCIPIA_COMPILER_MSVC.
import "gmock/gmock.h";
import "serialization/physics.pb.h";

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.space;
import principia.physics.reference_frame;
import principia.physics.rigid_motion;
import principia.physics.rigid_reference_frame;
import principia.quantities.named_quantities;

namespace principia {
namespace physics {
namespace _rigid_reference_frame {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::physics::_reference_frame;
using namespace principia::physics::_rigid_motion;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::quantities::_named_quantities;

export {

template<typename InertialFrame, typename ThisFrame>
class
#if PRINCIPIA_COMPILER_MSVC && (_MSC_FULL_VER == 195'336'930 || \
                                _MSC_FULL_VER == 195'337'101)
      __declspec(empty_bases)
#endif
      MockRigidReferenceFrame
      : public RigidReferenceFrame<InertialFrame, ThisFrame> {
 public:
  MOCK_METHOD((RigidMotion<InertialFrame, ThisFrame>),
              ToThisFrameAtTime,
              (Instant const& t),
              (const, override));
  MOCK_METHOD((RigidMotion<ThisFrame, InertialFrame>),
              FromThisFrameAtTime,
              (Instant const& t),
              (const, override));

  MOCK_METHOD(Instant, t_min, (), (const, override));
  MOCK_METHOD(Instant, t_max, (), (const, override));

  MOCK_METHOD(void, HashValue, (absl::HashState state), (const, override));

  MOCK_METHOD(void,
              WriteToMessage,
              (not_null<serialization::ReferenceFrame*> message),
              (const, override));

  MOCK_METHOD((Vector<Acceleration, InertialFrame>),
              GravitationalAcceleration,
              (Instant const& t, Position<InertialFrame> const& q),
              (const, override));
  MOCK_METHOD(SpecificEnergy,
              GravitationalPotential,
              (Instant const& t, Position<InertialFrame> const& q),
              (const, override));

  MOCK_METHOD((AcceleratedRigidMotion<InertialFrame, ThisFrame>),
              MotionOfThisFrame,
              (Instant const& t),
              (const, override));
  MOCK_METHOD(bool,
              Equals,
              ((ReferenceFrame<InertialFrame, ThisFrame>) const& right),
              (const, override));
};

}  // export
}  // namespace internal

export using internal::MockRigidReferenceFrame;

}  // namespace _rigid_reference_frame

export namespace _mock_rigid_reference_frame = _rigid_reference_frame;

}  // namespace physics
}  // namespace principia
