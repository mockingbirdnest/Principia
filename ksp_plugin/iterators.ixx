export module principia.ksp_plugin.iterators;

import std;

import "absl/log/check.h";

import principia.base.not_null;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.plugin;
import principia.physics.discrete_trajectory;

namespace principia {
namespace ksp_plugin {
namespace _iterators {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_plugin;
using namespace principia::physics::_discrete_trajectory;

export {

// A wrapper for a container and an iterator into that container.
class Iterator {
 public:
  virtual ~Iterator() = default;

  virtual bool AtEnd() const = 0;
  virtual void Increment() = 0;
  virtual void Reset() = 0;
  virtual int Size() const = 0;
};

// A concrete, typed subclass of `Iterator` which holds a `Container`.
template<typename Container>
class TypedIterator : public Iterator {
 public:
  // The `plugin` may be nullptr but it must be provided.
  TypedIterator(Container container,
                Plugin const* plugin);

  // Obtains the element denoted by this iterator and converts it to some
  // `Interchange` type using `convert`.
  template<typename Interchange>
  Interchange Get(
      std::function<Interchange(typename Container::value_type const&)> const&
          convert) const;

  bool AtEnd() const override;
  void Increment() override;
  void Reset() override;
  int Size() const override;

  Plugin const* plugin() const;

 private:
  Container container_;
  // libc++ does not implement P2278, so `std::span` has no `const_iterator`.
#if __cpp_lib_ranges_as_const >= 202207L
  typename Container::const_iterator iterator_;
#else
  typename Container::iterator iterator_;
#endif
  Plugin const* plugin_;
};

// A specialization for `DiscreteTrajectory<World>`.
template<>
class TypedIterator<DiscreteTrajectory<World>> : public Iterator {
 public:
  TypedIterator(DiscreteTrajectory<World> trajectory,
                not_null<Plugin const*> plugin);

  // Obtains the element denoted by this iterator and converts it to some
  // `Interchange` type using `convert`.
  template<typename Interchange>
  Interchange Get(
      std::function<Interchange(
          DiscreteTrajectory<World>::iterator const&)> const& convert) const;

  bool AtEnd() const override;
  void Increment() override;
  void Reset() override;
  int Size() const override;

  DiscreteTrajectory<World>::iterator iterator() const;
  not_null<Plugin const*> plugin() const;

 private:
  DiscreteTrajectory<World> trajectory_;
  DiscreteTrajectory<World>::iterator iterator_;
  not_null<Plugin const*> plugin_;
};

}  // export
}  // namespace internal

export using internal::Iterator;
export using internal::TypedIterator;

}  // namespace _iterators
}  // namespace ksp_plugin
}  // namespace principia

#include "ksp_plugin/iterators_body.hpp"
