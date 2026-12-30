export module principia.mathematica.integrator_plots;

namespace principia {
namespace mathematica {
namespace _integrator_plots {
namespace internal {
export {

void GenerateSimpleHarmonicMotionWorkErrorGraphs();
void GenerateKeplerProblemWorkErrorGraphs(double eccentricity);

}  // export
}  // namespace internal

export using internal::GenerateKeplerProblemWorkErrorGraphs;
export using internal::GenerateSimpleHarmonicMotionWorkErrorGraphs;

}  // namespace _integrator_plots
}  // namespace mathematica
}  // namespace principia
