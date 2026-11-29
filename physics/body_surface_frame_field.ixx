export module principia.physics.body_surface_frame_field;

import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.numerics.elementary_functions;
import principia.physics.ephemeris;
import principia.physics.frame_field;
import principia.physics.rotating_body;
import principia.quantities.quantities;

namespace principia {
namespace physics {
namespace _body_surface_frame_field {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_frame_field;
using namespace principia::physics::_rotating_body;

export {

// The z-axis goes from the point `q` to the centre of `body` at `t`  The
// x-axis is orthogonal to the z-axis and in the plane defined by the z-axis and
// the polar axis of `body`; its angle with the polar axis is less than π/2 in
// absolute value.  The y-axis is chosen to form a direct basis.  In other
// words, the frame field is (north, east, nadir).
template<typename Frame, typename ThisFrame>
class BodySurfaceFrameField : public FrameField<Frame, ThisFrame> {
 public:
  BodySurfaceFrameField(Ephemeris<Frame> const& ephemeris,
                        Instant const& t,
                        not_null<RotatingBody<Frame> const*> body);

  Rotation<ThisFrame, Frame> FromThisFrame(
      Position<Frame> const& q) const override;

 private:
  Vector<double, Frame> const body_axis_;
  Position<Frame> const body_position_;
};

}  // export
}  // namespace internal

export using internal::BodySurfaceFrameField;

}  // namespace _body_surface_frame_field
}  // namespace physics
}  // namespace principia

#include "physics/body_surface_frame_field_body.hpp"
