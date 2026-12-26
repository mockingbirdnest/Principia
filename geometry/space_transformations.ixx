export module principia.geometry.space_transformations;

import principia.geometry.affine_map;
import principia.geometry.orthogonal_map;
import principia.geometry.orthogonal_map;
import principia.quantities.quantities;

namespace principia {
namespace geometry {
namespace _space_transformations {
namespace internal {

using namespace principia::geometry::_affine_map;
using namespace principia::geometry::_conformal_map;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::quantities::_quantities;

export {

// An arbitrary rigid transformation.  Simultaneous positions between two frames
// are always related by such a transformation.
template<typename FromFrame, typename ToFrame>
using RigidTransformation =
    AffineMap<FromFrame, ToFrame, Length, OrthogonalMap>;

template<typename FromFrame, typename ToFrame>
using DoubleConformalMap = ConformalMap<double, FromFrame, ToFrame>;

template<typename FromFrame, typename ToFrame>
using Similarity =
    AffineMap<FromFrame, ToFrame, Length, DoubleConformalMap>;

}  // export
}  // namespace internal

export using internal::DoubleConformalMap;
export using internal::RigidTransformation;
export using internal::Similarity;

}  // namespace _space_transformations
}  // namespace geometry
}  // namespace principia
