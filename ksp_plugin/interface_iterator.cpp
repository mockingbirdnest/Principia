import std;

import "absl/log/check.h";
import "absl/log/die_if_null.h";
import "absl/log/log.h";
import "ksp_plugin/interface.hpp";

import principia.base.not_null;
import principia.geometry.rp2_point;
import principia.graphics.colours;
import principia.graphics.graph;
import principia.journal.method;
import principia.journal.profiles;  // 🧙 For generated profiles.
import principia.ksp_plugin.frames;
import principia.ksp_plugin.identification;
import principia.ksp_plugin.iterators;
import principia.ksp_plugin.renderer;
import principia.ksp_plugin.vessel;
import principia.physics.discrete_trajectory;
import principia.quantities.quantities;

namespace principia {
namespace interface {

using namespace principia::base::_not_null;
using namespace principia::geometry::_rp2_point;
using namespace principia::graphics::_colours;
using namespace principia::graphics::_graph;
using namespace principia::journal::_method;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_identification;
using namespace principia::ksp_plugin::_iterators;
using namespace principia::ksp_plugin::_renderer;
using namespace principia::ksp_plugin::_vessel_containers;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::quantities::_quantities;

bool __cdecl principia__IteratorAtEnd(Iterator const* const iterator) {
  journal::Method<journal::IteratorAtEnd> m({iterator});
  return m.Return(ABSL_DIE_IF_NULL(iterator)->AtEnd());
}

void __cdecl principia__IteratorDelete(Iterator** const iterator) {
  journal::Method<journal::IteratorDelete> m({iterator}, {iterator});
  TakeOwnership(iterator);
  return m.Return();
}

char const* __cdecl principia__IteratorGetCelestialName(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetCelestialName> m({iterator});
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<std::vector<std::string>> const*>(iterator));
  return m.Return(typed_iterator->Get<char const*>(
      [](std::string const& name) -> char const* {
        return name.c_str();
      }));
}

QP __cdecl principia__IteratorGetDiscreteTrajectoryQP(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetDiscreteTrajectoryQP> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<DiscreteTrajectory<World>> const*>(iterator));
  return m.Return(typed_iterator->Get<QP>(
      [](DiscreteTrajectory<World>::iterator const& iterator) -> QP {
        return ToQP(iterator->degrees_of_freedom);
      }));
}

double __cdecl principia__IteratorGetDiscreteTrajectoryTime(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetDiscreteTrajectoryTime> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<DiscreteTrajectory<World>> const*>(iterator));
  auto const plugin = typed_iterator->plugin();
  return m.Return(typed_iterator->Get<double>(
      [plugin](DiscreteTrajectory<World>::iterator const& iterator) -> double {
        return ToGameTime(*plugin, iterator->time);
      }));
}

XYZ __cdecl principia__IteratorGetDiscreteTrajectoryXYZ(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetDiscreteTrajectoryXYZ> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<DiscreteTrajectory<World>> const*>(iterator));
  return m.Return(typed_iterator->Get<XYZ>(
      [](DiscreteTrajectory<World>::iterator const& iterator) -> XYZ {
        return ToXYZ(iterator->degrees_of_freedom.position());
      }));
}

QP __cdecl principia__IteratorGetDistinguishedPointsQP(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetDistinguishedPointsQP> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<DistinguishedPoints<World>> const*>(iterator));
  return m.Return(typed_iterator->Get<QP>(
      [](DistinguishedPoints<World>::value_type const& v) -> QP {
        auto const& [_, degrees_of_freedom] = v;
        return ToQP(degrees_of_freedom);
      }));
}

double __cdecl principia__IteratorGetDistinguishedPointsTime(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetDistinguishedPointsTime> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<DistinguishedPoints<World>> const*>(iterator));
  auto const* const plugin = typed_iterator->plugin();
  return m.Return(typed_iterator->Get<double>(
      [plugin](DistinguishedPoints<World>::value_type const& v) -> double {
        auto const& [time, _] = v;
        return ToGameTime(*plugin, time);
      }));
}

XYZ __cdecl principia__IteratorGetDistinguishedPointsXYZ(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetDistinguishedPointsXYZ> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<DistinguishedPoints<World>> const*>(iterator));
  return m.Return(typed_iterator->Get<XYZ>(
      [](DistinguishedPoints<World>::value_type const& v) -> XYZ {
        auto const& [_, degrees_of_freedom] = v;
        return ToXYZ(degrees_of_freedom.position());
      }));
}

GraphLabel* __cdecl principia__IteratorGetGraphLabel(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetGraphLabel> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<std::span<Label const>> const*>(iterator));
  return m.Return(
      typed_iterator->Get<GraphLabel*>([](Label const& label) -> GraphLabel* {
        auto* const result = new GraphLabel{
            .x = label.x,
            .y = -label.y,
            .text = label.text.data(),
            .colour = std::bit_cast<std::uint32_t>(Opaque(label.colour)),
        };
        switch (label.placement) {
          case Label::TextPlacement::Above:
            result->anchor = TextAnchor::LOWER_CENTER;
            break;
          case Label::TextPlacement::Below:
            result->anchor = TextAnchor::UPPER_CENTER;
            break;
          case Label::TextPlacement::Left:
            result->anchor = TextAnchor::MIDDLE_RIGHT;
            break;
          case Label::TextPlacement::Right:
            result->anchor = TextAnchor::MIDDLE_LEFT;
            break;
        }
        return result;
      }));
}

Node __cdecl principia__IteratorGetNode(Iterator const* const iterator) {
  journal::Method<journal::IteratorGetNode> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<std::vector<Renderer::Node>> const*>(
          iterator));
  auto const* const plugin = typed_iterator->plugin();
  return m.Return(typed_iterator->Get<Node>(
      [plugin](Renderer::Node const& node) { return ToNode(*plugin, node); }));
}

Iterator* __cdecl principia__IteratorGetRP2LinesIterator(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetRP2LinesIterator> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<RP2Lines<Length, Camera>> const*>(iterator));
  return m.Return(typed_iterator->Get<Iterator*>(
      [](RP2Line<Length, Camera> const& rp2_line) -> Iterator* {
        return new TypedIterator<RP2Line<Length, Camera>>(rp2_line,
                                                          /*plugin=*/nullptr);
      }));
}

XY __cdecl principia__IteratorGetRP2LineXY(Iterator const* const iterator) {
  journal::Method<journal::IteratorGetRP2LineXY> m({iterator});
  CHECK(iterator != nullptr);
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<RP2Line<Length, Camera>> const*>(iterator));
  return m.Return(typed_iterator->Get<XY>(
      [](RP2Point<Length, Camera> const& rp2_point) -> XY {
        return ToXY(rp2_point);
      }));
}

char const* __cdecl principia__IteratorGetVesselGuid(
    Iterator const* const iterator) {
  journal::Method<journal::IteratorGetVesselGuid> m({iterator});
  auto const typed_iterator = check_not_null(
      dynamic_cast<TypedIterator<VesselSet> const*>(iterator));
  return m.Return(typed_iterator->Get<char const*>(
      [](Vessel* const vessel) -> char const* {
        return vessel->guid().c_str();
      }));
}

void __cdecl principia__IteratorIncrement(Iterator* const iterator) {
  journal::Method<journal::IteratorIncrement> m({iterator});
  ABSL_DIE_IF_NULL(iterator)->Increment();
  return m.Return();
}

void __cdecl principia__IteratorReset(Iterator* const iterator) {
  journal::Method<journal::IteratorReset> m({iterator});
  ABSL_DIE_IF_NULL(iterator)->Reset();
  return m.Return();
}

int __cdecl principia__IteratorSize(Iterator const* const iterator) {
  journal::Method<journal::IteratorSize> m({iterator});
  return m.Return(ABSL_DIE_IF_NULL(iterator)->Size());
}

}  // namespace interface
}  // namespace principia
