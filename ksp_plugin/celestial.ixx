export module principia.ksp_plugin.celestial;

import std;

import "serialization/ksp_plugin.pb.h";

import principia.base.not_null;
import principia.geometry.instant;
import principia.geometry.space;
import principia.ksp_plugin.frames;
import principia.physics.body;
import principia.physics.continuous_trajectory;
import principia.physics.degrees_of_freedom;
import principia.physics.rotating_body;

namespace principia {
namespace ksp_plugin {
namespace _celestial {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_body;
using namespace principia::physics::_continuous_trajectory;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_rotating_body;

export {

// Represents a KSP `CelestialBody`.
class Celestial {
 public:
  explicit Celestial(not_null<RotatingBody<Barycentric> const*> body);
  Celestial(Celestial const&) = delete;
  Celestial(Celestial&&) = delete;
  virtual ~Celestial() = default;

  // True if, and only if, `trajectory_` is not null.
  bool is_initialized() const;
  void set_trajectory(
      not_null<ContinuousTrajectory<Barycentric> const*> trajectory);
  ContinuousTrajectory<Barycentric> const& trajectory() const;
  virtual DegreesOfFreedom<Barycentric> current_degrees_of_freedom(
      Instant const& current_time) const;
  virtual Position<Barycentric> current_position(
      Instant const& current_time) const;
  virtual Velocity<Barycentric> current_velocity(
      Instant const& current_time) const;

  not_null<RotatingBody<Barycentric> const*> body() const;
  bool has_parent() const;
  Celestial const* parent() const;  // Null for the Sun.
  void set_parent(not_null<Celestial const*> parent);

 private:
  not_null<RotatingBody<Barycentric> const*> body_;
  // The parent body for the 2-body approximation. Not owning, must only
  // be null for the sun.
  Celestial const* parent_ = nullptr;
  ContinuousTrajectory<Barycentric> const* trajectory_ = nullptr;
};

}  // export
}  // namespace internal

export using internal::Celestial;

}  // namespace _celestial
}  // namespace ksp_plugin
}  // namespace principia
