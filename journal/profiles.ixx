export module principia.journal.profiles;

import "serialization/journal.pb.h";

import principia.base.not_constructible;
import principia.base.not_null;
import principia.base.pull_serializer;
import principia.base.push_deserializer;
import principia.base.push_pull_callback;
import principia.graphics.colours;
import principia.journal.player;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.interface;  // 🧙 For symbols in interface.
import principia.ksp_plugin.pile_up;
import principia.ksp_plugin.planetarium;
import principia.ksp_plugin.plugin;
import principia.ksp_plugin.plugin_reader;
import principia.ksp_plugin.vessel;
import principia.physics.apsides;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory;
import principia.quantities.quantities;

namespace principia {
namespace journal {
export {

// This file is not included from other headers, only translation units, so we
// allow pollution of the `journal` namespace.
export using interface::Actuator;
export using interface::AdaptiveStepParameters;
export using interface::BodyGeopotentialElement;
export using interface::BodyParameters;
export using interface::Burn;
export using interface::ConfigurationAccuracyParameters;
export using interface::ConfigurationAdaptiveStepParameters;
export using interface::ConfigurationDownsamplingParameters;
export using interface::ConfigurationFixedStepParameters;
export using interface::CoordinateSystem;
export using interface::ElementGraphs;
export using interface::EquatorialCrossings;
export using interface::FlightPlanAdaptiveStepParameters;
export using interface::GraphLabel;
export using interface::Intensity;
export using interface::Interval;
export using interface::Iterator;
export using interface::KeplerianElements;
export using interface::LidovGrid;
export using interface::NavigationFrameParameters;
export using interface::NavigationManoeuvre;
export using interface::NavigationManoeuvreFrenetTrihedron;
export using interface::Node;
export using interface::OrbitalElements;
export using interface::OrbitAnalysis;
export using interface::OrbitAnalysisPlotOptions;
export using interface::OrbitRecurrence;
export using interface::Origin;
export using interface::PlottingFrameParameters;
export using interface::PlottingFramePayload;
export using interface::QP;
export using interface::QPRW;
export using interface::SolarTimesOfNodes;
export using interface::SphericalCoordinates;
export using interface::Status;
export using interface::TextAnchor;
export using interface::TQP;
export using interface::WXYZ;
export using interface::XY;
export using interface::XYZ;
using namespace principia::base::_not_constructible;
using namespace principia::base::_not_null;
using namespace principia::base::_pull_serializer;
using namespace principia::base::_push_deserializer;
using namespace principia::base::_push_pull_callback;
using namespace principia::graphics::_colours;
using namespace principia::journal::_player;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_pile_up;
using namespace principia::ksp_plugin::_planetarium;
using namespace principia::ksp_plugin::_plugin;
using namespace principia::ksp_plugin::_plugin_reader;
using namespace principia::ksp_plugin::_vessel;
using namespace principia::physics::_apsides;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::quantities::_quantities;

#include "journal/profiles.generated.h"

}  // export
}  // namespace journal
}  // namespace principia
