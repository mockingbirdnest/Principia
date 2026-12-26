export module principia.numerics.global_optimization;

import std;

import "absl/log/check.h";
import "absl/log/log.h";

import principia.base.algebra;
import principia.base.not_null;
import principia.geometry.barycentre_calculator;
import principia.geometry.differential_geometry;
import principia.geometry.grassmann;
import principia.geometry.hilbert;
import principia.numerics.elementary_functions;
import principia.numerics.gradient_descent;
import principia.numerics.nearest_neighbour;
import principia.quantities.numbers;
import principia.quantities.quantities;

namespace principia {
namespace numerics {
namespace _global_optimization {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_not_null;
using namespace principia::geometry::_differential_geometry;
using namespace principia::geometry::_hilbert;
using namespace principia::numerics::_nearest_neighbour;
using namespace principia::quantities::_quantities;

export {

// NOTE(phl): This could nearly be a self-standing function (it doesn't have
// much state) but having the type `Box` floating around would be unpleasant.
// Plus, that would be too many parameters in that function.
// The parameter `dimensions` may be used to specify the dimension of the
// problem.  It it is 1 or 2, the box is 1- or 2-dimensional and the computation
// of rₖ is adjusted accordingly.  In all cases, the dimensions of the box must
// be nonzero.
template<homogeneous_field Scalar,
         homogeneous_euclidean_space<Scalar> Argument,
         int dimensions = 3>
  requires(std::totally_ordered<Scalar>)
class MultiLevelSingleLinkage {
 public:
  using Arguments = std::vector<Argument>;
  using NormType = NormType<Difference<Argument>>;

  // A parallelepiped defined by its centre and the displacements of three
  // vertices.  Random points are uniformly distributed in the box.
  struct Box {
    Argument centre;
    std::array<Difference<Argument>, dimensions> vertices;

    NormType diametre() const;

    using Measure = Exponentiation<NormType, dimensions>;
    Measure measure() const;
  };

  MultiLevelSingleLinkage(Box const& box,
                          VectorField<Scalar, Argument> f,
                          GradientField<Scalar, Argument> grad_f);

  // If `number_of_rounds` is given, the algorithm does `number_of_rounds`
  // iterations, each time adding `points_per_round` to the sample.
  // If `number_of_rounds` is omitted, the first iteration uses
  // `points_per_round` points, and subsequent iterations adjust the number of
  // points (or the decision to terminate) based on the optimal Bayesian
  // stopping rule.
  // Beware!  The Bayesian stopping rule is typically more efficient, but it is
  // only technically correct (the best kind of correct) if the relative sizes
  // of the regions of attraction follow a uniform distribution.
  Arguments FindGlobalMaxima(std::int64_t points_per_round,
                             std::optional<std::int64_t> number_of_rounds,
                             NormType local_search_tolerance);

  // Same as above, but minimization instead of maximization.
  Arguments FindGlobalMinima(std::int64_t points_per_round,
                             std::optional<std::int64_t> number_of_rounds,
                             NormType local_search_tolerance);

 private:
  using Norm²Type = Norm²Type<Difference<Argument>>;

  // Implementation method for `FindGlobalMaxima` and `FindGlobalMinima`.
  Arguments FindGlobalMinima(std::int64_t points_per_round,
                             std::optional<std::int64_t> number_of_rounds,
                             NormType local_search_tolerance,
                             VectorField<Scalar, Argument> const& f,
                             GradientField<Scalar, Argument> const& grad_f);

  // Return true iff `x` is sufficiently close to a known stationary point.
  static bool IsCloseToKnownStationaryPoint(
      Argument const& x,
      PrincipalComponentPartitioningTree<Argument> const&
          stationary_point_neighbourhoods,
      NormType const local_search_tolerance);

  // Returns true iff the given `stationary_point` is sufficiently far from the
  // ones already in `stationary_point_neighbourhoods`.
  static bool IsNewStationaryPoint(
      Argument const& stationary_point,
      PrincipalComponentPartitioningTree<Argument> const&
          stationary_point_neighbourhoods,
      NormType local_search_tolerance);

  // Returns a vector of size `values_per_round`.  The points are in `box_`.
  Arguments RandomArguments(std::int64_t values_per_round);

  // Returns the radius rₖ from [RT87a], eqn. 35, specialized for `dimensions`.
  NormType CriticalRadius(double σ, std::int64_t kN);

  Box const box_;
  NormType const box_diametre_;
  typename Box::Measure const box_measure_;
  VectorField<Scalar, Argument> const f_;
  GradientField<Scalar, Argument> const grad_f_;

  std::mt19937_64 random_;
  std::uniform_real_distribution<> distribution_;
};

}  // export
}  // namespace internal

export using internal::MultiLevelSingleLinkage;

}  // namespace _global_optimization
}  // namespace numerics
}  // namespace principia

#include "numerics/global_optimization_body.hpp"
