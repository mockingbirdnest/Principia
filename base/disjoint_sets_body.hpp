#pragma once

#include "base/disjoint_sets.hpp"

#include <utility>

namespace principia {
namespace base {
namespace _disjoint_sets {
namespace internal {

template<typename T, properties Properties_>
typename Subset<T, Properties_>::Properties const&
Subset<T, Properties_>::properties() const {
  return *node_->properties_;
}

template<typename T, properties Properties_>
typename Subset<T, Properties_>::Properties&
Subset<T, Properties_>::mutable_properties() {
  return *node_->properties_;
}

template<typename T, properties Properties_>
Subset<T, Properties_>::Subset(not_null<Node*> node) : node_(std::move(node)) {}

template<typename T, properties Properties_>
template<typename... SubsetPropertiesArgs>
Subset<T, Properties_> Subset<T, Properties_>::MakeSingleton(
    T& element,
    SubsetPropertiesArgs... subset_properties_args) {
  not_null<Node*> const node = element.subset_node();
  node->parent_ = node;
  node->rank_ = 0;
  node->properties_ =
      Properties(std::forward<SubsetPropertiesArgs>(subset_properties_args)...);
  return Subset(node);
}

template<typename T, properties Properties_>
Subset<T, Properties_> Subset<T, Properties_>::Unite(Subset left,
                                                     Subset right) {
  not_null<Node*> const left_root = left.node_;
  not_null<Node*> const right_root = right.node_;
  if (left_root == right_root) {
    return left;
  } else if (left_root->rank_ < right_root->rank_) {
    left_root->parent_ = right_root;
    right_root->properties_->MergeWith(*left_root->properties_);
    return Subset(right_root);
  } else if (right_root->rank_ < left_root->rank_) {
    right_root->parent_ = left_root;
    left_root->properties_->MergeWith(*right_root->properties_);
    return Subset(left_root);
  } else {
    right_root->parent_ = left_root;
    ++left_root->rank_;
    left_root->properties_->MergeWith(*right_root->properties_);
    return Subset(left_root);
  }
}

template<typename T, properties Properties_>
Subset<T, Properties_> Subset<T, Properties_>::Find(T& element) {
  return Subset(element.subset_node()->Root());
}

template<typename T, properties Properties_>
Subset<T, Properties_>::Node::Node() : parent_(this) {}

template<typename T, properties Properties_>
not_null<typename Subset<T, Properties_>::Node*>
Subset<T, Properties_>::Node::Root() {
  if (parent_ != this) {
    // Path compression.
    parent_ = parent_->Root();
  }
  return parent_;
}

}  // namespace internal
}  // namespace _disjoint_sets
}  // namespace base
}  // namespace principia
