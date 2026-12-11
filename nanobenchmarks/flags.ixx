export module principia.nanobenchmarks.flags;

import std;

import "absl/flags/declare.h";

export {
ABSL_DECLARE_FLAG(std::size_t, loop_iterations);
ABSL_DECLARE_FLAG(std::size_t, samples);
ABSL_DECLARE_FLAG(std::string, benchmark_filter);
ABSL_DECLARE_FLAG(std::string, log_to_mathematica);
ABSL_DECLARE_FLAG(double, input);
ABSL_DECLARE_FLAG(std::vector<double>, quantiles);
}  // export
