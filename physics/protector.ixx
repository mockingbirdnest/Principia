export module principia.physics.protector;

import std;

import "absl/base/thread_annotations.h";
import "absl/synchronization/mutex.h";

import principia.geometry.instant;

namespace principia {
namespace physics {
namespace _protector {
namespace internal {

using namespace principia::geometry::_instant;

export {

// The protector helps with preventing asynchronous changes to timelines, i.e.,
// classes that associate some data with distinct instants.  It makes it
// possible to protect time ranges of the form [t_min, +∞[.  Any client that
// would want to touch the time range ]-∞, t[ should do so through
// RunWhenUnprotected, and the change will be delayed until ]-∞, t[ becomes
// unprotected.  This class is thread-safe.
class Protector {
 public:
  // A callback that may be run immediately or in a delayed manner when the
  // state of the protector permits it.
  using Callback = std::function<void()>;

  // If the range ]-∞, t[ is unprotected, `callback` is run immediately and this
  // function returns true.  Otherwise `callback` is delayed and will be run as
  // soon as ]-∞, t[ becomes unprotected; returns false in this case.  The
  // callbacks are run without any lock held, in time order.
  bool RunWhenUnprotected(Instant const& t, Callback callback);

  // Protects and unprotects the time range [t_min, +∞[.
  void Protect(Instant const& t_min);
  void Unprotect(Instant const& t_min);

 private:
  absl::Mutex lock_;
  std::multimap<Instant, Callback> callbacks_ ABSL_GUARDED_BY(lock_);
  std::multiset<Instant> protection_start_times_ ABSL_GUARDED_BY(lock_);
};

}  // export
}  // namespace internal

export using internal::Protector;

}  // namespace _protector
}  // namespace physics
}  // namespace principia
