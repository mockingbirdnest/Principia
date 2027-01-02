export module principia.base.cpuid;

import std;

import "absl/log/check.h";
import "base/macros.hpp";  // 🧙 For CONSTEXPR_CHECK.

namespace principia {
namespace base {
namespace _cpuid {
namespace internal {
export {

#define PRINCIPIA_CPUID_FLAG(name, ...) \
  constexpr CPUIDFeatureFlag name{#name, __VA_ARGS__};

struct CPUIDResult {
  std::uint32_t eax;
  std::uint32_t ebx;
  std::uint32_t ecx;
  std::uint32_t edx;
};

constexpr std::uint32_t CPUIDResult::*EAX = &CPUIDResult::eax;
constexpr std::uint32_t CPUIDResult::*EBX = &CPUIDResult::ebx;
constexpr std::uint32_t CPUIDResult::*ECX = &CPUIDResult::ecx;
constexpr std::uint32_t CPUIDResult::*EDX = &CPUIDResult::edx;

class CPUIDFeatureFlag {
 public:
  constexpr CPUIDFeatureFlag(std::string_view const name,
                             std::uint32_t const leaf,
                             std::uint32_t CPUIDResult::* const field,
                             std::int8_t const bit)
      : CPUIDFeatureFlag(name, leaf, 0, field, bit) {}

  CPUIDFeatureFlag(CPUIDFeatureFlag const&) = delete;

  std::string_view name() const;
  bool IsSet() const;

 private:
  constexpr CPUIDFeatureFlag(std::string_view name,
                             std::uint32_t leaf,
                             std::uint32_t sub_leaf,
                             std::uint32_t CPUIDResult::* field,
                             std::int8_t bit)
      : name_(name),
        leaf_(leaf),
        sub_leaf_(sub_leaf),
        field_(field),
        bit_(bit) {
     CONSTEXPR_CHECK(bit >= 0);
     CONSTEXPR_CHECK(bit < 32);
  }

  std::string_view name_;
  std::uint32_t leaf_;
  std::uint32_t sub_leaf_;
  std::uint32_t CPUIDResult::*field_;
  std::int8_t bit_;
};

namespace cpuid_feature_flags {

  // Table 3-11.
PRINCIPIA_CPUID_FLAG(FPU, 0x01, EDX, 0);  // x87 Floating Point Unit on chip.

PRINCIPIA_CPUID_FLAG(PSN, 0x01, EDX, 18);     // Processor Serial Number.
PRINCIPIA_CPUID_FLAG(SSE, 0x01, EDX, 25);     // Streaming SIMD Extensions.
PRINCIPIA_CPUID_FLAG(SSE2, 0x01, EDX, 26);    // Streaming SIMD Extensions 2.
PRINCIPIA_CPUID_FLAG(SSE3, 0x01, ECX, 0);     // Streaming SIMD Extensions 3.
PRINCIPIA_CPUID_FLAG(FMA, 0x01, ECX, 12);     // Fused Multiply Add.
PRINCIPIA_CPUID_FLAG(SSE4_1, 0x01, ECX, 19);  // Streaming SIMD Extensions 4.1.
PRINCIPIA_CPUID_FLAG(AVX, 0x01, ECX, 28);     // Advanced Vector eXtensions.

// Table 3-8, Structured Extended Feature Flags Enumeration Leaf.
PRINCIPIA_CPUID_FLAG(AVX2, 0x07, EBX, 5);       // Advanced Vector eXtensions 2.
PRINCIPIA_CPUID_FLAG(AVX512F, 0x07, EBX, 16);   // AVX-512 Foundation.
PRINCIPIA_CPUID_FLAG(AVX512DQ, 0x07, EBX, 17);  // DWORD and QWORD instructions.
PRINCIPIA_CPUID_FLAG(AVX512VL, 0x07, EBX, 31);  // Vector Length Extensions.
PRINCIPIA_CPUID_FLAG(AVX512_FP16, 0x07, ECX, 23);  // IEEE-754 binary16.

}  // namespace cpuid_feature_flags

std::string CPUVendorIdentificationString();
std::string ProcessorBrandString();

std::string CPUFeatures();

}  // export
}  // namespace internal

#undef PRINCIPIA_CPUID_FLAG

export using internal::CPUFeatures;
export using internal::CPUIDFeatureFlag;
export using internal::CPUVendorIdentificationString;
export using internal::ProcessorBrandString;
export namespace cpuid_feature_flags = internal::cpuid_feature_flags;

}  // namespace _cpuid
}  // namespace base
}  // namespace principia
