export module principia.benchmarks.metric;

namespace principia {
namespace benchmarks {
namespace _metric {
namespace internal {
export {

enum class Metric {
  Latency,
  Throughput
};

}  // export
}  // namespace internal

export using internal::Metric;

}  // namespace _metric
}  // namespace benchmarks
}  // namespace principia
