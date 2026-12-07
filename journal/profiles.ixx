export module principia.journal.profiles;

import "ksp_plugin/interface.hpp";  // 🧙 For symbols in interface.
import "serialization/journal.pb.h";

import principia.base.not_constructible;
import principia.base.not_null;
import principia.base.pull_serializer;
import principia.base.push_deserializer;
import principia.base.push_pull_callback;
import principia.graphics.colours;
import principia.journal.player;
import principia.ksp_plugin.frames;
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
using interface::Actuator;
using interface::AdaptiveStepParameters;
using interface::BodyGeopotentialElement;
using interface::BodyParameters;
using interface::Burn;
using interface::ConfigurationAccuracyParameters;
using interface::ConfigurationAdaptiveStepParameters;
using interface::ConfigurationDownsamplingParameters;
using interface::ConfigurationFixedStepParameters;
using interface::CoordinateSystem;
using interface::ElementGraphs;
using interface::EquatorialCrossings;
using interface::FlightPlanAdaptiveStepParameters;
using interface::GraphLabel;
using interface::Intensity;
using interface::Interval;
using interface::Iterator;
using interface::KeplerianElements;
using interface::LidovGrid;
using interface::NavigationFrameParameters;
using interface::NavigationManoeuvre;
using interface::NavigationManoeuvreFrenetTrihedron;
using interface::Node;
using interface::OrbitalElements;
using interface::OrbitAnalysis;
using interface::OrbitAnalysisPlotOptions;
using interface::OrbitRecurrence;
using interface::Origin;
using interface::PlottingFrameParameters;
using interface::PlottingFramePayload;
using interface::QP;
using interface::QPRW;
using interface::SolarTimesOfNodes;
using interface::SphericalCoordinates;
using interface::Status;
using interface::TextAnchor;
using interface::TQP;
using interface::WXYZ;
using interface::XY;
using interface::XYZ;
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
