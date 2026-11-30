import "benchmark/benchmark.h";

import principia.benchmarks.quantities;
import principia.quantities.named_quantities;

// .\Release\x64\benchmarks.exe --benchmark_repetitions=3 --benchmark_filter=DiscreteCosine  // NOLINT(whitespace/line_length)

#include<vector>

namespace principia {
namespace quantities {
namespace {

using namespace principia::benchmarks::_quantities;
using namespace principia::quantities::_named_quantities;

void BM_DimensionfulDiscreteCosineTransform(benchmark::State& state) {
  std::vector<Momentum> output;
  for (auto _ : state) {
    DimensionfulDiscreteCosineTransform(output);
  }
}

void BM_DoubleDiscreteCosineTransform(benchmark::State& state) {
  std::vector<double> output;
  for (auto _ : state) {
    DoubleDiscreteCosineTransform(output);
  }
}

BENCHMARK(BM_DimensionfulDiscreteCosineTransform);
BENCHMARK(BM_DoubleDiscreteCosineTransform);

}  // namespace
}  // namespace quantities
}  // namespace principia
