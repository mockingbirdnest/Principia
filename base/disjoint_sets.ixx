export module principia.base.disjoint_sets;

import std;

import principia.base.not_null;

namespace principia {
namespace base {
namespace _disjoint_sets {
namespace internal {

using namespace principia::base::_not_null;

export {

template<typename T>
concept properties = requires(T x, T y) { x.MergeWith(y); };

// For the purposes of this class, `T` represents the set of its values, and
// a single globally unique partition is being built.  If `MakeSingleton` is
// called on an element `e` of type `T`, all properties of the subset previously
// containing `e` are invalidated.
//
// `T` must export a getter that returns a `Node` owned by a value of `T` in
// constant time thus:
//   class T {
//    public:
//     not_null<Subset<T, ...>::Node*> subset_node() const;
//   };
//
// (This cannot be expressed as a concept because `T` is typically an
// incomplete type when `Subset` is instantiated.)
//
// `Properties` holds any properties about a subset of `T` that can be
// efficiently maintained when merging (e.g., a list of elements).  It must
// export a method `MergeWith` to do the merging (see the `properties` concept).
//
// To use an union-find algorithm on elements of `T`, run
// `Subset<T>::MakeSingleton` on all elements involved, and proceed with calls
// to `Subset<T>::Unite` and `Subset<T>::Find`.
template<typename T, properties Properties_>
class Subset final {
 public:
  using Properties = Properties_;

  // The `SubsetPropertiesArgs` are forwarded to the constructor of
  // `Properties`; the constructed `Properties` are owned by
  // `*Node::Get(element)`, and thus by element.
  template<typename... SubsetPropertiesArgs>
  static Subset MakeSingleton(
      T& element,
      SubsetPropertiesArgs... properties_args);

  // The arguments are invalidated; the result may be used to get information
  // about the united subset.
  static Subset Unite(Subset left, Subset right);
  // Returns the subset containing `element`.
  static Subset Find(T& element);

  Properties const& properties() const;
  Properties& mutable_properties();

  class Node final {
   public:
    Node();

   private:
    not_null<Node*> Root();

    not_null<Node*> parent_;
    int rank_ = 0;

    // Do not require a default constructor for `Properties`.
    std::optional<Properties> properties_;

    friend class Subset<T, Properties>;
  };

  // These operators cannot be defaulted because that would force instantiation
  // of `not_null<Node*>` which itself would force instantiation of
  // `std::optional<Properties>` which itself would force instantiation of
  // `Properties`, thereby preventing further specialization in
  // `part_subset.hpp`.
  friend bool operator==(Subset left, Subset right) {
    return left.node_ == right.node_;
  }
  friend bool operator!=(Subset left, Subset right) {
    return left.node_ != right.node_;
  }

 private:
  explicit Subset(not_null<Node*> node);

  not_null<Node*> const node_;
};

}  // export
}  // namespace internal

export using internal::Subset;

}  // namespace _disjoint_sets
}  // namespace base
}  // namespace principia

#include "base/disjoint_sets_body.hpp"
