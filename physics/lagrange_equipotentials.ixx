export module principia.physics.lagrange_equipotentials;

import std;

import "base/stoppable_thread.hpp";  // 🧙 For RETURN_IF_STOPPED.

import principia.base.not_null;
import principia.geometry.barycentre_calculator;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.plane;
import principia.geometry.space;
import principia.integrators.embedded_explicit_runge_kutta_integrator;
import principia.integrators.methods;
import principia.numerics.elementary_functions;
import principia.numerics.global_optimization;
import principia.numerics.root_finders;
import principia.physics.ephemeris;
import principia.physics.equipotential;
import principia.physics.massive_body;
import principia.physics.rotating_pulsating_reference_frame;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace physics {
namespace _lagrange_equipotentials {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_equipotential;
using namespace principia::physics::_massive_body;
using namespace principia::quantities::_named_quantities;

export {

template<typename Inertial, typename RotatingPulsating>
class LagrangeEquipotentials {
 public:
  explicit LagrangeEquipotentials(
      not_null<Ephemeris<Inertial> const*> ephemeris);

  struct Parameters {
    std::vector<not_null<MassiveBody const*>> primaries;
    std::vector<not_null<MassiveBody const*>> secondaries;
    Instant time;
    // The number of energy levels at which to draw equipotentials.
    int levels = 8;
    // The level of the equipotential going through the L₁ Lagrange point.
    int l1_level = 7;
    // Whether to draw an additional equipotential going through the L₂
    // point.
    bool show_l245_level = true;
  };

  using LinesBySpecificEnergy =
      std::map<SpecificEnergy,
               typename Equipotential<Inertial, RotatingPulsating>::Lines>;
  using PositionsBySpecificEnergy =
      std::map<SpecificEnergy, Position<RotatingPulsating>>;

  struct Equipotentials {
    LinesBySpecificEnergy lines;
    PositionsBySpecificEnergy maxima;
  };

  absl::StatusOr<Equipotentials> ComputeLines(Parameters const& parameters);

 private:
  not_null<Ephemeris<Inertial> const*> const ephemeris_;
};

}  // export
}  // namespace internal

export using internal::LagrangeEquipotentials;

}  // namespace _lagrange_equipotentials
}  // namespace physics
}  // namespace principia

#include "physics/lagrange_equipotentials_body.hpp"
