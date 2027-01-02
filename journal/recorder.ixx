export module principia.journal.recorder;

import std;

import "absl/synchronization/mutex.h";
import "base/macros.hpp";  // 🧙 For forward declarations.
import "serialization/journal.pb.h";

import principia.base.not_null;

namespace principia {
namespace journal {

FORWARD_DECLARE(template<typename Profile> class, Method, FROM(method));

class RecorderTest;

namespace _recorder {
namespace internal {

using namespace principia::base::_not_null;

export {

class Recorder final {
 public:
  explicit Recorder(std::filesystem::path const& path);

  // Locking is used to ensure that the pairs of writes don't get intermixed.
  void WriteAtConstruction(serialization::Method const& method);
  void WriteAtDestruction(serialization::Method const& method);

  static void Activate(not_null<Recorder*> recorder);
  static void Deactivate();
  static bool IsActivated();

 private:
  void WriteLocked(serialization::Method const& method);

  absl::Mutex lock_;
  std::ofstream stream_;

  static Recorder* active_recorder_;

  template<typename>
  friend class _method::Method;
};

}  // export
}  // namespace internal

export using internal::Recorder;

}  // namespace _recorder
}  // namespace journal
}  // namespace principia
