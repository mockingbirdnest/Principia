export module principia.astronomy.time_scales;

import std;

import "base/macros.hpp";  // 🧙 For CONSTEXPR_CHECK.
import "absl/log/check.h";
import "absl/log/log.h";

import principia.astronomy.date_time;
import principia.astronomy.epoch;
import principia.geometry.instant;
import principia.numerics.double_precision;
import principia.numerics.elementary_functions;
import principia.quantities.numbers;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace astronomy {
namespace _time_scales {
namespace internal {

using namespace principia::astronomy::_date_time;
using namespace principia::geometry::_instant;
using namespace principia::quantities::_quantities;

export {

// NOTE(egg): We cannot use literal operator templates for strings, so if an
// invalid date is given and the result does not need to be constexpr the
// literal will fail at runtime; if proposal N3599 ever gets anywhere we'll be
// able to solve this.
// See http://www.open-std.org/jtc1/sc22/wg21/docs/papers/2013/n3599.html,
// http://wg21.cmeerw.net/ewg/issue66.
// FWIW it seems that clang supports this proposal with
// -Wno-gnu-string-literal-operator-template.

constexpr Angle EarthRotationAngle(Instant tt);

// Astronomical time scales:
// — Temps Atomique International;
// — Temps Terrestre;
// — Coordinated Universal Time;
// — Universal Time (UT1).
// `Instant` represents TT; note that the conversion from TAI, UTC, and UT1
// converts to TT(TAI), not TT(BIPM); this may cause issues where long-term
// frequency stability and high frequency accuracy are needed, see
// https://www.bipm.org/en/bipm-services/timescales/time-ftp/ttbipm.html.

constexpr Instant ParseTAI(std::string_view s);
constexpr Instant ParseTT(std::string_view s);
constexpr Instant ParseUTC(std::string_view s);
constexpr Instant ParseUT1(std::string_view s);

consteval Instant operator""_TAI(char const* str, std::size_t size);
consteval Instant operator""_TT(char const* str, std::size_t size);
consteval Instant operator""_UTC(char const* str, std::size_t size);
consteval Instant operator""_UT1(char const* str, std::size_t size);

// GNSS time scales.
// As documented, e.g., in p. 32 of the RINEX specification, v. 3.03, update 1,
// ftp://igs.org/pub/data/format/rinex303_update1.pdf,
// apart from the small errors in the realizations of the different time
// systems,
//   TAI - 19 s = GPS Time
//              = Galileo System Time (GST)
//              = 準天頂衛星 (Quasi-Zenith Satellite) Time (QZST)
//              = IRNSS Network Time (IRNWT),
//   TAI - 33 s = 北斗 (BeiDou) Time (北斗时, BDT),
//   UTC        = ГЛОНАСС Time.
// The errors in realization are on the order of nanoseconds (nominally 1 μs for
// GPS, 50 ns for Galileo, 50 ns for 北斗).
// Note that by not distinguishing TT(TAI) from TT(BIPM), we disregard much
// larger errors between TAI and TT; for instance,
//   TT(BIPM17) = TAI + 32.184 s + 27661.0 ns
// at the end of 2017.
// Even ignoring the 27.6 μs offset, TT(BIPMyy) varies with respect to TAI on
// the order of nanoseconds over a few weeks.
// Since we disregard small errors in realization, we identify ГЛОНАСС time with
// UTC, and the GNSS time scales other than 北斗 and ГЛОНАСС with GPS time.
// We do not support Julian dates in GNSS time scales.

constexpr Instant ParseGPSTime(std::string_view s);
constexpr Instant Parse北斗Time(std::string_view s);

consteval Instant operator""_GPS(char const* str, std::size_t size);
consteval Instant operator""_北斗(char const* str, std::size_t size);

// The following functions effectively round their argument toward InfinitePast
// to various granularities.

// Returns the TT day containing t.
constexpr Date TTDay(Instant const& t);
// Returns a DateTime representing the beginning of the TT second containing t.
constexpr DateTime TTSecond(Instant const& t);
// TODO(egg): TTMillisecond, but this is trickier because we use binary
// floating-point.  UTC would be nice, too.

constexpr Instant DateTimeAsTT(DateTime const& tt);

}  // export
}  // namespace internal

export using internal::DateTimeAsTT;
export using internal::EarthRotationAngle;
export using internal::Parse北斗Time;
export using internal::ParseGPSTime;
export using internal::ParseTAI;
export using internal::ParseTT;
export using internal::ParseUT1;
export using internal::ParseUTC;
export using internal::TTDay;
export using internal::TTSecond;
export using internal::operator""_北斗;
export using internal::operator""_GPS;
export using internal::operator""_TAI;
export using internal::operator""_TT;
export using internal::operator""_UT1;
export using internal::operator""_UTC;

}  // namespace _time_scales
}  // namespace astronomy
}  // namespace principia

#include "astronomy/time_scales_body.hpp"
