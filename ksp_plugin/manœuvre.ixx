export module principia.ksp_plugin.manœuvre;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "base/macros.hpp";  // 🧙 For PRINCIPIA_COMPILER_MSVC.
import "serialization/ksp_plugin.pb.h";

import principia.base.not_null;
import principia.geometry.frame;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.permutation;
import principia.geometry.r3_element;
import principia.geometry.space;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory;
import principia.physics.discrete_trajectory_segment_iterator;
import principia.physics.ephemeris;
import principia.physics.reference_frame;
import principia.physics.reference_frame_deserialization;
import principia.physics.rigid_motion;
import principia.physics.rigid_reference_frame;
import principia.quantities.named_quantities;
import principia.quantities.quantities;

namespace principia {
namespace ksp_plugin {

class ManœuvreTest;

namespace _manœuvre {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_frame;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_permutation;
using namespace principia::geometry::_r3_element;
using namespace principia::geometry::_space;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory_segment_iterator;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_reference_frame;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

export {

// This class represents a constant-thrust burn.  `InertialFrame` is an
// underlying inertial reference frame, `Frame` is the reference frame used to
// compute the Frenet frame.
template<typename InertialFrame, typename Frame>
class Manœuvre {
 public:
  // Characterization of intensity.  In order to preserve the coordinates
  // entered by the user, this class is, by special privilege, constructed from
  // coordinates and not a `Vector`.  The coordinates are always interpreted in
  // `Frenet<Frame>` (for cartesian coordinates) or in `PermutedFrenet<Frame>`
  // (for spherical coordinates).  The `permutation` is used to specify the
  // polar axis of the coordinates as an even permutation of (T, N, B).
  class Intensity {
   public:
    explicit Intensity(R3Element<Speed> const& Δv_cartesian_coordinates);
    Intensity(
        Permutation<PermutedFrenet<Frame>, Frenet<Frame>> const& permutation,
        SphericalCoordinates<Speed> const& Δv_spherical_coordinates);

    Vector<double, Frenet<Frame>> const& direction() const;
    Velocity<Frenet<Frame>> const& Δv() const;

    // Changes `Δv` without affecting the nature of the representation
    // (cartesian or spherical) or the permutation.
    void set_Δv(Velocity<Frenet<Frame>> const& Δv);

    // Construction parameters and coordinate conversion.
    bool has_spherical_coordinates() const;
    R3Element<Speed> Δv_cartesian_coordinates() const;
    Permutation<PermutedFrenet<Frame>, Frenet<Frame>> const&
    permutation() const;
    SphericalCoordinates<Speed> Δv_spherical_coordinates() const;


    void WriteToMessage(not_null<serialization::Intensity*> message) const;
    static Intensity ReadFromMessage(serialization::Intensity const& message);

   private:
    struct SphericalIntensity final {
      Permutation<PermutedFrenet<Frame>, Frenet<Frame>> permutation;
      SphericalCoordinates<Speed> Δv_spherical_coordinates;
    };

    std::variant<R3Element<Speed>, SphericalIntensity> Δv_coordinates_;
    Velocity<Frenet<Frame>> Δv_;
    Vector<double, Frenet<Frame>> direction_;
  };

  // Characterization of timing.  All members for exactly one of the groups
  // must be supplied.
  struct Timing final {
    // Group 1.
    std::optional<Instant> initial_time;
    // Group 2.
    std::optional<Instant> time_of_half_Δv;
  };

  // Complete description of a burn.
  struct Burn final {
    Intensity intensity;
    Timing timing;
    serialization::Actuator actuator;
    Force thrust;
    // Specific impulse by mass, because specific impulse by weight is insane.
    // This is defined as the ratio of thrust to mass flow.
    // If the burn is done with a single engine (in a vacuum), this will be its
    // exhaust velocity.  For several engines, this is the total thrust divided
    // by the sum of the individual mass flows (where each mass flow is the
    // individual thrust divided by the exhaust velocity).
    SpecificImpulse specific_impulse;
    // Defines the Frenet frame.
    not_null<std::shared_ptr<RigidReferenceFrame<InertialFrame, Frame> const>>
        frame;
    // If true, the direction of the burn remains fixed in a nonrotating frame.
    // Otherwise, the direction of the burn remains fixed in the Frenet frame of
    // the trajectory.
    bool is_inertially_fixed;
  };

  // A manœuvre is a burn applied to a vessel specified by its initial mass and
  // attached to a coasting trajectory.
  Manœuvre(Mass const& initial_mass,
           Burn const& burn);
  virtual ~Manœuvre() = default;

  Mass const& initial_mass() const;

  // Return the data passed at construction, with the same optionals set.
  Intensity const& intensity() const;
  Timing const& timing() const;
  Burn const& burn() const;

  // Individual intensity and timing fields.
  Vector<double, Frenet<Frame>> const& direction() const;
  Time const& duration() const;
  Velocity<Frenet<Frame>> const& Δv() const;
  Instant const& initial_time() const;
  Instant const& time_of_half_Δv() const;

  // Individual burn fields.
  serialization::Actuator actuator() const;
  Force const& thrust() const;
  SpecificImpulse const& specific_impulse() const;
  not_null<std::shared_ptr<RigidReferenceFrame<InertialFrame, Frame> const>>
  frame() const;
  bool is_inertially_fixed() const;

  // Derived quantities.
  Variation<Mass> mass_flow() const;
  Mass final_mass() const;
  Time time_to_half_Δv() const;
  Instant final_time() const;

  // Returns true if ‖Δv‖ is NaN or infinite.
  bool IsSingular() const;

  // Returns true if and only if time < initial_time;
  bool IsAfter(Instant const& time) const;

  // Returns true if and only if [initial_time, final_time] ⊆ ]begin, end[.
  bool FitsBetween(Instant const& begin, Instant const& end) const;

  void clear_coasting_trajectory();

  // Sets the trajectory segment at the end of which the manœuvre takes place.
  // Must be called before any of the functions below.  `trajectory` must have a
  // point at `initial_time()`.
  void set_coasting_trajectory(
      DiscreteTrajectorySegmentIterator<InertialFrame> trajectory);

  // This manœuvre must be inertially fixed.
  virtual Vector<double, InertialFrame> InertialDirection() const;

  // The result is valid until `*this` is destroyed.  This manœuvre must be
  // inertially fixed.
  typename Ephemeris<InertialFrame>::IntrinsicAcceleration
  InertialIntrinsicAcceleration() const;

  // Same as above for a manœuvre that is not inertially fixed.
  typename Ephemeris<InertialFrame>::GeneralizedIntrinsicAcceleration
  FrenetIntrinsicAcceleration() const;

  // Frenet frame at the beginning of the manœuvre.
  virtual OrthogonalMap<Frenet<Frame>, InertialFrame> FrenetFrame() const;

  // Note that `coasting_trajectory` is neither written nor read.
  void WriteToMessage(not_null<serialization::Manoeuvre*> message) const;
  static Manœuvre ReadFromMessage(
      serialization::Manoeuvre const& message,
      not_null<Ephemeris<InertialFrame>*> ephemeris);

 private:
  // Computes the Frenet frame at instant `t`, assuming that the motion has the
  // given `position` and `velocity`.
  OrthogonalMap<Frenet<Frame>, InertialFrame>
  ComputeFrenetFrame(
      Instant const& t,
      DegreesOfFreedom<InertialFrame> const& degrees_of_freedom) const;

  // Computes the acceleration at instant `t`, assuming that it happens in the
  // given `direction`.
  Vector<Acceleration, InertialFrame>
  ComputeIntrinsicAcceleration(
      Instant const& t,
      Vector<double, InertialFrame> const& direction) const;

  // Returns a struct where all the optionals are set.
  Timing const& full_timing() const;

  // Циолковский's equation, used to convert the legacy representation of an
  // intensity using a duration into a Δv.
  static Velocity<Frenet<Frame>> ComputeЦиолковскийΔv(
      Vector<double, Frenet<Frame>> const& direction,
      Mass const& initial_mass,
      Time const& duration,
      Force const& thrust,
      SpecificImpulse const& specific_impulse);

  Mass initial_mass_;
  Burn construction_burn_;  // As given at construction.
  Burn burn_;  // All optionals filled.
  Time duration_;
  std::optional<DegreesOfFreedom<InertialFrame>> initial_degrees_of_freedom_;

  friend class ksp_plugin::ManœuvreTest;
};

}  // export
}  // namespace internal

export using internal::Manœuvre;

}  // namespace _manœuvre
}  // namespace ksp_plugin
}  // namespace principia

#include "ksp_plugin/manœuvre_body.hpp"
