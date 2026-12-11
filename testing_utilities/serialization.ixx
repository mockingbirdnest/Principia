export module principia.testing_utilities.serialization;

import std;

import "absl/log/check.h";
import "google/protobuf/io/zero_copy_stream_impl.h";
import "google/protobuf/text_format.h";
import "serialization/testing_utilities.pb.h";

import principia.base.array;
import principia.base.base32768;

namespace principia {
namespace testing_utilities {
namespace _serialization {
namespace internal {

using namespace principia::base::_array;

export {

#if PRINCIPIA_COMPILER_MSVC
inline std::u16string ReadFromBase32768File(
    std::filesystem::path const& filename);
#endif

inline std::vector<std::uint8_t> ReadFromBinaryFile(
    std::filesystem::path const& filename);

inline std::string ReadFromHexadecimalFile(
    std::filesystem::path const& filename);

inline std::vector<std::string> ReadLinesFromBase64File(
    std::filesystem::path const& filename);

inline std::vector<std::string> ReadLinesFromHexadecimalFile(
    std::filesystem::path const& filename);

inline serialization::TabulatedData ReadFromTabulatedData(
    std::filesystem::path const& filename);

#if PRINCIPIA_COMPILER_MSVC
inline void WriteToBase32768File(std::filesystem::path const& filename,
                                 Array<std::uint8_t const> serialized);
#endif

inline void WriteToBinaryFile(std::filesystem::path const& filename,
                              Array<std::uint8_t const> serialized);

inline void WriteToHexadecimalFile(std::filesystem::path const& filename,
                                   Array<std::uint8_t const> serialized);

}  // export
}  // namespace internal

#if PRINCIPIA_COMPILER_MSVC
export using internal::ReadFromBase32768File;
#endif
export using internal::ReadFromBinaryFile;
export using internal::ReadFromHexadecimalFile;
export using internal::ReadFromTabulatedData;
export using internal::ReadLinesFromBase64File;
export using internal::ReadLinesFromHexadecimalFile;
#if PRINCIPIA_COMPILER_MSVC
export using internal::WriteToBase32768File;
#endif
export using internal::WriteToBinaryFile;
export using internal::WriteToHexadecimalFile;

}  // namespace _serialization
}  // namespace testing_utilities
}  // namespace principia

#include "testing_utilities/serialization_body.hpp"
