import std;

import "absl/log/check.h";
import "absl/log/globals.h";
import "absl/log/log.h";
import "gmock/gmock.h";
import "gtest/gtest.h";
import "serialization/geometry.pb.h";

import principia.astronomy.solar_system_fingerprints;
import principia.astronomy.stabilize_ksp;
import principia.geometry.frame;
import principia.physics.solar_system;

namespace principia {
namespace astronomy {

using ::testing::Eq;
using namespace principia::astronomy::_solar_system_fingerprints;
using namespace principia::astronomy::_stabilize_ksp;
using namespace principia::geometry::_frame;
using namespace principia::physics::_solar_system;

class KSPFingerprintTest : public ::testing::Test {
 protected:
  using Barycentric = Frame<serialization::Frame::PluginTag,
                            Inertial,
                            Handedness::Right,
                            serialization::Frame::BARYCENTRIC>;

  KSPFingerprintTest()
      : solar_system_(
            SOLUTION_DIR / "astronomy" / "kerbol_gravity_model.proto.txt",
            SOLUTION_DIR / "astronomy" / "kerbol_initial_state_0_0.proto.txt") {
    absl::SetStderrThreshold(absl::LogSeverityAtLeast::kInfo);
  }

  SolarSystem<Barycentric> solar_system_;
};

TEST_F(KSPFingerprintTest, Stock) {
  std::uint64_t const fingerprint = solar_system_.Fingerprint();
  LOG(INFO) << "Stock KSP fingerprint is 0x" << std::noshowbase << std::hex
            << std::uppercase << fingerprint;
  EXPECT_THAT(fingerprint, Eq(KSPStockSystemFingerprints[KSP191]));
}

TEST_F(KSPFingerprintTest, Corrected) {
  StabilizeKSP(solar_system_);
  std::uint64_t const fingerprint = solar_system_.Fingerprint();
  LOG(INFO) << "Corrected KSP fingerprint is 0x" << std::noshowbase << std::hex
            << std::uppercase << fingerprint;
  EXPECT_THAT(fingerprint, Eq(KSPStabilizedSystemFingerprints[KSP191]));
}

}  // namespace astronomy
}  // namespace principia
