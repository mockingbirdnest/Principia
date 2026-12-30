export module principia.tools.generate_kopernicus;

import std;

namespace principia {
namespace tools {
namespace _generate_kopernicus {
namespace internal {
export {

void GenerateKopernicusForSlippist1(
    std::string const& gravity_model_stem,
    std::string const& initial_state_stem);

}  // export
}  // namespace internal

export using internal::GenerateKopernicusForSlippist1;

}  // namespace _generate_kopernicus
}  // namespace tools
}  // namespace principia
