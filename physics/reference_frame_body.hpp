#pragma once

#include "physics/reference_frame.hpp"

#include <memory>

#include "geometry/r3x3_matrix.hpp"
#include "numerics/elementary_functions.hpp"
#include "quantities/si.hpp"

namespace principia {
namespace physics {
namespace _reference_frame {
namespace internal {

using namespace principia::geometry::_r3x3_matrix;
using namespace principia::numerics::_elementary_functions;
using namespace principia::quantities::_si;

template<typename InertialFrame_, typename ThisFrame_>
SimilarMotion<InertialFrame_, ThisFrame_>
ReferenceFrame<InertialFrame_, ThisFrame_>::ToThisFrameAtTimeSimilarly(
    Instant const& t) const {
  return FromThisFrameAtTimeSimilarly(t).Inverse();
}

template<typename InertialFrame_, typename ThisFrame_>
SimilarMotion<ThisFrame_, InertialFrame_>
ReferenceFrame<InertialFrame_, ThisFrame_>::FromThisFrameAtTimeSimilarly(
    Instant const& t) const {
  return ToThisFrameAtTimeSimilarly(t).Inverse();
}

template<typename InertialFrame_, typename ThisFrame_>
Rotation<Frenet<ThisFrame_>, ThisFrame_>
ReferenceFrame<InertialFrame_, ThisFrame_>::FrenetFrame(
    Instant const& t,
    DegreesOfFreedom<ThisFrame> const& degrees_of_freedom) const {
  Velocity<ThisFrame> const& velocity = degrees_of_freedom.velocity();
  Vector<Acceleration, ThisFrame> const acceleration =
      GeometricAcceleration(t, degrees_of_freedom);
  Vector<Acceleration, ThisFrame> const normal_acceleration =
      acceleration.OrthogonalizationAgainst(velocity);
  Vector<double, ThisFrame> const tangent = Normalize(velocity);
  Vector<double, ThisFrame> const normal = Normalize(normal_acceleration);
  Bivector<double, ThisFrame> const binormal = Wedge(tangent, normal);
  // Maps `tangent` to {1, 0, 0}, `normal` to {0, 1, 0}, and `binormal` to
  // {0, 0, 1}.
  return Rotation<Frenet<ThisFrame>, ThisFrame>(tangent, normal, binormal);
}

template<typename InertialFrame, typename ThisFrame>
bool operator==(ReferenceFrame<InertialFrame, ThisFrame> const& left,
                ReferenceFrame<InertialFrame, ThisFrame> const& right) {
  return left.Equals(right);
}

}  // namespace internal
}  // namespace _reference_frame
}  // namespace physics
}  // namespace principia
