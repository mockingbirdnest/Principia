#pragma once

#include "base/disjoint_sets.hpp"

#include <utility>

namespace principia {
namespace base {
namespace _disjoint_sets {
namespace internal {

template<typename T, typename Properties>
typename Subset<T, Properties>::Properties const&
Subset<T, Properties>::properties() const {
  return *node_->properties_;
}

template<typename T, typename Properties>
typename Subset<T, Properties>::Properties&
Subset<T, Properties>::mutable_properties() {
  return *node_->properties_;
}

template<typename T, typename Properties>
Subset<T, Properties>::Subset(not_null<Node*> node) : node_(std::move(node)) {}

template<typename T, typename Properties>
template<typename... SubsetPropertiesArgs>
Subset<T, Properties> Subset<T, Properties>::MakeSingleton(
    T& element,
    SubsetPropertiesArgs... subset_properties_args) {
  not_null<Node*> const node = element.subset_node();
  node->parent_ = node;
  node->rank_ = 0;
  node->properties_ =
      Properties(std::forward<SubsetPropertiesArgs>(subset_properties_args)...);
  return Subset(node);
}

template<typename T, typename Properties>
Subset<T, Properties> Subset<T, Properties>::Unite(Subset left, Subset right) {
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

template<typename T, typename Properties>
Subset<T, Properties> Subset<T, Properties>::Find(T& element) {
  return Subset(element.subset_node()->Root());
}

template<typename T, typename Properties>
Subset<T, Properties>::Node::Node() : parent_(this) {}

template<typename T, typename Properties>
not_null<typename Subset<T, Properties>::Node*>
Subset<T, Properties>::Node::Root() {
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
