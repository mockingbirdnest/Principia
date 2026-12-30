module principia.nanobenchmarks.hermite3_nanobenchmark;

import principia.geometry.instant;
import principia.geometry.space;
import principia.nanobenchmarks.dependencies;
import principia.nanobenchmarks.nanobenchmark;  // 🧙 For NANOBENCHMARK_*.
import principia.numerics.hermite3;
import principia.physics.degrees_of_freedom;
import principia.quantities.si;

namespace principia {
namespace nanobenchmarks {
namespace {

using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::nanobenchmarks::_dependencies;
using namespace principia::nanobenchmarks::_nanobenchmark;
using namespace principia::numerics::_hermite3;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::quantities::_si;

template<typename Value_, typename Concrete_>
class Hermite3Nanobenchmark : public Nanobenchmark<Value_, Instant, Concrete_> {
 protected:
  using Base = Nanobenchmark<Value_, Instant, Concrete_>;
  using typename Base::Value;
  using typename Base::Argument;

  using H = Hermite3<Displacement<World>, Instant>;

  Hermite3Nanobenchmark()
      : t0_(Instant() + 0.3 * Second),
        t1_(Instant() + 3 * Second),
        d0_({0 * Metre, 0 * Metre, 1 * Metre}),
        d1_({1 * Metre, 3 * Metre, 1 * Metre}),
        v0_({0 * Metre / Second, 1 * Metre / Second, 0 * Metre / Second}),
        v1_({0 * Metre / Second, 3 * Metre / Second, 3 * Metre / Second}),
        h_({t0_, t1_}, {d0_, d1_}, {v0_, v1_}) {};

  Instant const t0_;
  Instant const t1_;
  Displacement<World> const d0_;
  Displacement<World> const d1_;
  Velocity<World> const v0_;
  Velocity<World> const v1_;
  H const h_;
};

template<typename Concrete_>
using Hermite3DisplacementNanobenchmark =
    Hermite3Nanobenchmark<Displacement<World>, Concrete_>;
template<typename Concrete_>
using Hermite3RelativeDegreesOfFreedomNanobenchmark =
    Hermite3Nanobenchmark<RelativeDegreesOfFreedom<World>, Concrete_>;

NANOBENCHMARK_FIXTURE(Hermite3DisplacementNanobenchmark, ConstructionAndValue) {
  H const h({t0_, argument}, {d0_, d1_}, {v0_, v1_});
  return h(argument);
}

NANOBENCHMARK_FIXTURE(Hermite3DisplacementNanobenchmark, Value) {
  return h_(argument);
}

NANOBENCHMARK_FIXTURE(Hermite3RelativeDegreesOfFreedomNanobenchmark,
                      ValueAndDerivative) {
  return RelativeDegreesOfFreedom<World>(h_(argument),
                                         h_.EvaluateDerivative(argument));
}

NANOBENCHMARK_FIXTURE(Hermite3RelativeDegreesOfFreedomNanobenchmark,
                      WithDerivative) {
  Displacement<World> d;
  Velocity<World> v;
  h_.EvaluateWithDerivative(argument, d, v);
  return RelativeDegreesOfFreedom<World>(d, v);
}

}  // namespace
}  // namespace nanobenchmarks
}  // namespace principia
