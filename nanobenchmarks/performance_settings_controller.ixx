export module principia.nanobenchmarks.performance_settings_controller;

import std;

import principia.base.not_null;

namespace principia {
namespace nanobenchmarks {
namespace _performance_settings_controller {
namespace internal {

using namespace base::_not_null;

export {

class PerformanceSettingsController {
 public:
  static not_null<std::unique_ptr<PerformanceSettingsController>> New();
  virtual ~PerformanceSettingsController() = default;
};

}  // export
}  // namespace internal

export using internal::PerformanceSettingsController;

}  // namespace _performance_settings_controller
}  // namespace nanobenchmarks
}  // namespace principia
