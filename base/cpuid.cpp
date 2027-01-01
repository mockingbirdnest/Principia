module principia.base.cpuid;

import std;

import "absl/log/check.h";
import "absl/log/log.h";
import "absl/strings/str_join.h";
import "base/macros.hpp";  // 🧙 For PRINCIPIA_COMPILER_MSVC.

import principia.base.not_null;

#if PRINCIPIA_COMPILER_MSVC
import <intrin.h>;
#else
import <cpuid.h>;
#endif


namespace principia {
namespace base {
namespace _cpuid {
namespace internal {

using namespace principia::base::_not_null;

namespace {

CPUIDResult CPUID(std::uint32_t const eax, std::uint32_t const ecx) {
#if PRINCIPIA_COMPILER_MSVC
  int result[4];
  __cpuidex(result, eax, ecx);
  return {.eax = static_cast<std::uint32_t>(result[0]),
          .ebx = static_cast<std::uint32_t>(result[1]),
          .ecx = static_cast<std::uint32_t>(result[2]),
          .edx = static_cast<std::uint32_t>(result[3])};
#else
  CPUIDResult result;
  __cpuid_count(eax, ecx, result.eax, result.ebx, result.ecx, result.edx);
  return result;
#endif
}

}  // namespace

std::string_view CPUIDFeatureFlag::name() const {
  return name_;
}

bool CPUIDFeatureFlag::IsSet() const {
  return static_cast<bool>(CPUID(leaf_, sub_leaf_).*field_ & (1 << bit_));
}



static constexpr std::array cpuid_flags = {
    &cpuid_feature_flags::FPU,
    &cpuid_feature_flags::PSN,
    &cpuid_feature_flags::SSE,
    &cpuid_feature_flags::SSE2,
    &cpuid_feature_flags::SSE3,
    &cpuid_feature_flags::FMA,
    &cpuid_feature_flags::SSE4_1,
    &cpuid_feature_flags::AVX,
    &cpuid_feature_flags::AVX2,
    &cpuid_feature_flags::AVX512F,
    &cpuid_feature_flags::AVX512DQ,
    &cpuid_feature_flags::AVX512VL,
    &cpuid_feature_flags::AVX512_FP16};

std::string CPUVendorIdentificationString() {
  auto const leaf_0 = CPUID(0, 0);
  std::string result(12, '\0');
  std::memcpy(&result[0], &leaf_0.ebx, 4);
  std::memcpy(&result[4], &leaf_0.edx, 4);
  std::memcpy(&result[8], &leaf_0.ecx, 4);
  return result;
}

std::string ProcessorBrandString() {
  std::string result(48, '\0');
  for (int n = 0; n < 3; ++n) {
    auto const piece = CPUID(0x80000002 + n, 0);
    std::memcpy(&result[n * 16], &piece.eax, 4);
    std::memcpy(&result[n * 16 + 4], &piece.ebx, 4);
    std::memcpy(&result[n * 16 + 8], &piece.ecx, 4);
    std::memcpy(&result[n * 16 + 12], &piece.edx, 4);
  }
  return result;
}

std::string CPUFeatures() {
#if PRINCIPIA_COMPILER_MSVC
  return cpuid_flags
      | std::views::filter(&CPUIDFeatureFlag::IsSet)
      | std::views::transform(&CPUIDFeatureFlag::name)  // NOLINT
      | std::views::join_with(' ')
      | std::ranges::to<std::string>();
#else  // TODO(egg): Get rid of this once clang really has C++23.
  std::vector<std::string_view> set_flags;
  for (auto* const flag : cpuid_flags) {
    if (flag->IsSet()) {
      set_flags.push_back(flag->name());
    }
  }
  return absl::StrJoin(set_flags, " ");
#endif
}

}  // namespace internal
}  // namespace _cpuid
}  // namespace base
}  // namespace principia
