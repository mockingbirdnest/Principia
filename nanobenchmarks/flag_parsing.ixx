export module principia.nanobenchmarks.flag_parsing;

import std;

// Adding support for flag types only works using ADL (or by being in
// marshalling.h), so we do this, which is UB.
namespace std {
export {

extern bool AbslParseFlag(std::string_view text,
                          std::vector<double>* flag,
                          std::string* error);

extern std::string AbslUnparseFlag(std::vector<double> const& flag);

}  // export
}  // namespace std
