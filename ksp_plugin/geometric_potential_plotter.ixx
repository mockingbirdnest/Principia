export module principia.ksp_plugin.geometric_potential_plotter;

import std;

import "absl/base/thread_annotations.h";

import principia.base.not_null;
import principia.geometry.instant;
import principia.ksp_plugin.frames;
import principia.physics.ephemeris;
import principia.physics.equipotential;
import principia.physics.lagrange_equipotentials;
import principia.physics.massive_body;

namespace principia {
namespace ksp_plugin {
namespace _geometric_potential_plotter {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::ksp_plugin::_frames;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_equipotential;
using namespace principia::physics::_lagrange_equipotentials;
using namespace principia::physics::_massive_body;

export {

class GeometricPotentialPlotter {
 public:
  using Parameters =
      LagrangeEquipotentials<Barycentric, Navigation>::Parameters;

  struct Equipotentials {
    Equipotential<Barycentric, Navigation>::Lines lines;
    Parameters parameters;
  };

  explicit GeometricPotentialPlotter(
      not_null<Ephemeris<Barycentric>*> ephemeris);

  // Cancel any computation in progress, causing the next call to
  // `RequestEquipotentials` to be processed as fast as possible.
  void Interrupt();

  // Sets the parameters that will be used for the computation of the next
  // equipotentials.
  void RequestEquipotentials(Parameters const& parameters);

  // The last value passed to `RequestEquipotentials`.
  std::optional<Parameters> const& last_parameters() const;

  // Sets `equipotentials()` to the latest computed equipotentials.
  void RefreshEquipotentials();

  Equipotentials const* equipotentials() const;

 private:
  absl::Status PlotEquipotentials(Parameters const& parameters);

  not_null<Ephemeris<Barycentric>*> const ephemeris_;

  std::optional<Parameters> last_parameters_;
  std::optional<Equipotentials> equipotentials_;

  mutable absl::Mutex lock_;
  std::jthread plotter_;

  // The `plotter_` is idle:
  // — if it is not joinable, e.g. because it was stopped by `Interrupt()`, or
  // — if it is done computing `next_equipotentials_` and has stopped or is
  //   about to stop executing.
  // If it is joined once idle (and joinable), it will not attempt to acquire
  // `lock_`.
  bool plotter_idle_ ABSL_GUARDED_BY(lock_) = true;
  // `next_analysis_` is set by the `analyser_` thread; it is read and cleared
  // by the main thread.
  std::optional<Equipotentials> next_equipotentials_ ABSL_GUARDED_BY(lock_);
};

}  // export
}  // namespace internal

export using internal::GeometricPotentialPlotter;

}  // namespace _geometric_potential_plotter
}  // namespace ksp_plugin
}  // namespace principia
