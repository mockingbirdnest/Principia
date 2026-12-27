export module principia.ksp_plugin.plugin;

import std;

import "absl/container/flat_hash_map.h";
import "absl/status/status.h";
import "serialization/astronomy.pb.h";
import "serialization/ksp_plugin.pb.h";

import principia.base.disjoint_sets;
import principia.base.monostable;
import principia.base.not_null;
import principia.base.thread_pool;
import principia.geometry.affine_map;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.orthogonal_map;
import principia.geometry.perspective;
import principia.geometry.point;
import principia.geometry.orthogonal_map;
import principia.geometry.space;
import principia.integrators.integrators;
import principia.ksp_plugin.celestial;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.geometric_potential_plotter;
import principia.ksp_plugin.identification;
import principia.ksp_plugin.pile_up;
import principia.ksp_plugin.planetarium;
import principia.ksp_plugin.renderer;
import principia.ksp_plugin.vessel;
import principia.numerics.elementary_functions;
import principia.physics.apsides;
import principia.physics.body;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory_segment;
import principia.physics.discrete_trajectory_view;
import principia.physics.ephemeris;
import principia.physics.frame_field;
import principia.physics.hierarchical_system;
import principia.physics.massive_body;
import principia.physics.rigid_motion;
import principia.physics.rigid_reference_frame;
import principia.physics.rotating_body;
import principia.physics.tensors;
import principia.physics.trajectory;
import principia.quantities.named_quantities;
import principia.quantities.quantities;
import principia.quantities.si;

namespace principia {
namespace ksp_plugin {

class TestablePlugin;

namespace _plugin {
namespace internal {

using namespace principia::base::_disjoint_sets;
using namespace principia::base::_monostable;
using namespace principia::base::_not_null;
using namespace principia::base::_thread_pool;
using namespace principia::geometry::_affine_map;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_orthogonal_map;
using namespace principia::geometry::_perspective;
using namespace principia::geometry::_point;
using namespace principia::geometry::_rotation;
using namespace principia::geometry::_space;
using namespace principia::integrators::_integrators;
using namespace principia::ksp_plugin::_celestial;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_geometric_potential_plotter;
using namespace principia::ksp_plugin::_identification;
using namespace principia::ksp_plugin::_pile_up;
using namespace principia::ksp_plugin::_planetarium;
using namespace principia::ksp_plugin::_renderer;
using namespace principia::ksp_plugin::_vessel;
using namespace principia::ksp_plugin::_vessel_containers;
using namespace principia::numerics::_elementary_functions;
using namespace principia::physics::_apsides;
using namespace principia::physics::_body;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory_segment;
using namespace principia::physics::_discrete_trajectory_view;
using namespace principia::physics::_ephemeris;
using namespace principia::physics::_frame_field;
using namespace principia::physics::_hierarchical_system;
using namespace principia::physics::_massive_body;
using namespace principia::physics::_rigid_motion;
using namespace principia::physics::_rigid_reference_frame;
using namespace principia::physics::_rotating_body;
using namespace principia::physics::_tensors;
using namespace principia::physics::_trajectory;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;
using namespace principia::quantities::_si;

export {

class Plugin {
 public:
  Plugin() = delete;
  Plugin(Plugin const&) = delete;
  Plugin(Plugin&&) = delete;
  Plugin& operator=(Plugin const&) = delete;
  Plugin& operator=(Plugin&&) = delete;
  virtual ~Plugin();

  // Constructs a `Plugin`. The current time of that instance is
  // `solar_system_epoch`.  The angle between the axes of `World` and
  // `Barycentric` at `solar_system_epoch` is set to `planetarium_rotation`.
  // The epochs must be given in a format parseable by ParseTT.
  Plugin(std::string const& game_epoch,
         std::string const& solar_system_epoch,
         Angle const& planetarium_rotation);

  // Inserts a celestial body with `CityHash` `celestial_city` and the given
  // `gravity_model` and `initial_state`. If `parent_city` is nullopt, inserts
  // the sun, otherwise the parent of the new body is the body with `CityHash`
  // `*parent_city`, which must already have been inserted.
  // All the bodies must be inserted using the same method.
  virtual void InsertCelestialAbsoluteCartesian(
      CityHash celestial_city,
      std::optional<CityHash> const& parent_city,
      serialization::GravityModel::Body const& gravity_model,
      serialization::InitialState::Cartesian::Body const& initial_state);
  virtual void InsertCelestialJacobiKeplerian(
      CityHash celestial_city,
      std::optional<CityHash> const& parent_city,
      serialization::GravityModel::Body const& gravity_model,
      serialization::InitialState::Keplerian::Body const& initial_state);

  virtual void InitializeDownsamplingParameters(
      DiscreteTrajectorySegment<Barycentric>::DownsamplingParameters const&
          downsampling_parameters);
  virtual void InitializeEphemerisParameters(
      Ephemeris<Barycentric>::AccuracyParameters const& accuracy_parameters,
      Ephemeris<Barycentric>::FixedStepParameters const& fixed_step_parameters);
  virtual void InitializeHistoryParameters(
      Ephemeris<Barycentric>::FixedStepParameters const& fixed_step_parameters);
  virtual void InitializePsychohistoryParameters(
      Ephemeris<Barycentric>::AdaptiveStepParameters const& parameters);
  // No setter for the default prediction parameters, as that default is always
  // overriden by the vessel-specific `SetPredictionAdaptiveStepParameters`.

  // Ends initialization.  The sun must have been inserted.
  virtual void EndInitialization();

  // And there shall, in that time, be rumors of things going astray, and there
  // will be a great confusion as to where things really are, and nobody will
  // really know where lieth those little things with the sort of raffia work
  // base, that has an attachment.
  virtual bool HasEncounteredApocalypse(std::string* details) const;

  // Sets the parent of the celestial body with `CityHash` `celestial_city` to
  // the one with `CityHash` `parent_city`. Both bodies must already have been
  // inserted. Must be called after initialization.
  // For a KSP `CelestialBody` `b`, the parent corresponds to
  // `b.orbit.referenceBody`.
  virtual void UpdateCelestialHierarchy(CityHash celestial_city,
                                        CityHash parent_city) const;

  // Sets the celestial whose axis of rotation will coincide with the `Alice`
  // z axis.
  virtual void SetMainBody(CityHash city);
  virtual Rotation<BodyWorld, World> CelestialRotation(CityHash city) const;
  virtual Rotation<CelestialSphere, World> CelestialSphereRotation() const;

  virtual Angle CelestialInitialRotation(CityHash celestial_city) const;
  virtual Time CelestialRotationPeriod(CityHash celestial_city) const;

  virtual void ClearWorldRotationalReferenceFrame();
  virtual void SetWorldRotationalReferenceFrame(CityHash celestial_city);

  virtual CityHash CelestialCityHashOfBody(MassiveBody const& body) const;

  // Inserts a new vessel with GUID `vessel_guid` if it does not already exist,
  // and flags the vessel with GUID `vessel_guid` so it is kept when calling
  // `FreeVesselsAndPartsAndCollectPileUps`. The parent body for the vessel is
  // set to the one with `CityHash` `parent_city`, which must have been inserted
  // during initialization.
  // Sets `inserted` to true if a new vessel was inserted, to false otherwise.
  // If `InsertOrKeepVessel` is called with `loaded=false`, and returns
  // `inserted=true`, `InsertUnloadedPart` must be called for its parts
  // before the call to `AdvanceTime`, giving the vessel an initial state.
  // For a KSP `Vessel` `v`, the arguments correspond to `v.id`,
  // `v.orbit.referenceBody`, `v.loaded`.
  virtual void InsertOrKeepVessel(GUID const& vessel_guid,
                                  std::string const& vessel_name,
                                  CityHash parent_city,
                                  bool loaded,
                                  bool& inserted);

  // Adds a part with the given `part_id` to the vessel with the given `GUID`,
  // which must be unloaded, putting the part at the given offset from the
  // parent body of the vessel.  The part is given unit mass; this does not
  // matter, since the `PileUp` will be deformed when it first loads anyway.
  virtual void InsertUnloadedPart(
      PartId part_id,
      std::string const& name,
      GUID const& vessel_guid,
      RelativeDegreesOfFreedom<AliceSun> const& from_parent);

  // Inserts a new part with the given ID if it does not already exist, and
  // flags the part with the given ID so it is kept when calling
  // `FreeVesselsAndPartsAndCollectPileUps`.
  // The part is created in the given `vessel`, or if it already existed in
  // another vessel, is moved to that one.  If the part is created, its degrees
  // of freedom are set using those given and the `main_body_city`; otherwise
  // these three parameters are ignored.
  virtual void InsertOrKeepLoadedPart(
      PartId part_id,
      std::string const& name,
      Mass const& mass,
      Position<EccentricPart> const& centre_of_mass,
      InertiaTensor<RigidPart> const& inertia_tensor,
      bool is_solid_rocket_motor,
      GUID const& vessel_guid,
      CityHash main_body_city,
      DegreesOfFreedom<World> const& main_body_degrees_of_freedom,
      RigidMotion<EccentricPart, World> const& part_rigid_motion,
      Time const& Δt);

  // Calls `apply_intrinsic_force` and `apply_intrinsic_torque` on the
  // relevant part, which must be in a loaded vessel.
  virtual void ApplyPartIntrinsicForce(
      PartId part_id,
      Vector<Force, World> const& force) const;
  virtual void ApplyPartIntrinsicForceAtPosition(
      PartId part_id,
      Vector<Force, World> const& force,
      Displacement<World> const& lever_arm) const;
  virtual void ApplyPartIntrinsicTorque(
      PartId part_id,
      Bivector<Torque, World> const& torque) const;

  virtual bool PartIsTruthful(PartId part_id) const;

  // Calls `MakeSingleton` for all parts in loaded vessels, enabling the use of
  // union-find for pile up construction.  This must be called after the calls
  // to `ApplyPartIntrinsicForce`, and before the calls to
  // `ReportGroundCollision` or `ReportPartCollision`.
  virtual void PrepareToReportCollisions();

  // Notifies `this` that the given part is touching the ground.
  virtual void ReportGroundCollision(PartId part) const;

  // Notifies `this` that the given parts are touching, and should gravitate
  // as part of a single rigid body.
  virtual void ReportPartCollision(PartId part1, PartId part2) const;

  // Destroys the vessels for which `InsertOrKeepVessel` has not been called
  // since the last call to `FreeVesselsAndCollectPileUps`, as well as the
  // vessels which transitively touch the ground.  Destroys the parts in loaded
  // vessels for which `InsertOrKeepLoadedPart` has not been called.  Updates
  // the list of `pile_ups_` according to the reported collisions.
  virtual void FreeVesselsAndPartsAndCollectPileUps(Time const& Δt);

  // Calls `SetPartApparentRigidMotion` on the pile-up containing the relevant
  // part.  This part must be in a loaded vessel.
  virtual void SetPartApparentRigidMotion(
      PartId part_id,
      RigidMotion<EccentricPart, ApparentWorld> const& rigid_motion);

  // Returns the motion of the given part in `World`, assuming that
  // the origin of `World` is fixed at the centre of mass of the
  // `part_at_origin`.
  virtual RigidMotion<EccentricPart, World> GetPartActualMotion(
      PartId part_id,
      RigidMotion<Barycentric, World> const& barycentric_to_world) const;

  // Returns the `World` degrees of freedom of the `Celestial` with the given
  // `CityHash`, identifying the origin of `World` with the centre of mass of
  // the `Part` with the given `PartId`.
  virtual DegreesOfFreedom<World> CelestialWorldDegreesOfFreedom(
      CityHash city,
      RigidMotion<Barycentric, World> const& barycentric_to_world,
      Instant const& time) const;

  virtual RigidMotion<Barycentric, World> BarycentricToWorld(
      bool reference_part_is_unmoving,
      PartId reference_part_id,
      std::optional<Position<World>> const& main_body_centre) const;

  // Simulates the system until instant `t`.  Sets `current_time_` to `t`.
  // Must be called after initialization.
  // Clears the intrinsic force on all loaded parts.
  // `t` must be greater than `current_time_`.  `planetarium_rotation` is the
  // value of KSP's `Planetarium.InverseRotAngle` at instant `t`, which provides
  // the rotation between the `World` axes and the `Barycentric` axes (we don't
  // use Planetarium.Rotation since it undergoes truncation to single-precision
  // even though it's a double-precision value).  Note that KSP's
  // `Planetarium.InverseRotAngle` is in degrees.
  virtual void AdvanceTime(Instant const& t, Angle const& planetarium_rotation);

  // Advances time to `current_time_` for all pile ups that are not already
  // there, filling the tails of all their parts up to that instant; then
  // advances time on all vessels that are not yet at `current_time_`.  Inserts
  // the set of vessels that have collided with a celestial into
  // `collided_vessels`.
  virtual void CatchUpLaggingVessels(VesselSet& collided_vessels);

  // Advances time to `current_time_` on the pile up containing the given
  // vessel if the pile up is not there already, and advances time to
  // `current_time_` on that vessel.  This operation is asynchronous: the caller
  // must wait on the returned future before using the trajectories of the
  // vessel.  The caller must ensure that the vessels don't change while this
  // method is running.
  virtual not_null<std::unique_ptr<PileUpFuture>> CatchUpVessel(
      GUID const& vessel_guid);

  // Waits for the `future` to return and inserts the set of vessels that have
  // collided with a celestial into `collided_vessels`.
  virtual void WaitForVesselToCatchUp(PileUpFuture& pile_up_future,
                                      VesselSet& collided_vessels);

  // Returns the displacement and velocity of the vessel with GUID `vessel_guid`
  // relative to its parent at current time. For a KSP `Vessel` `v`, the
  // argument corresponds to  `v.id.ToString()`, the return value to
  // `{v.orbit.pos, v.orbit.vel}`.
  // A vessel with GUID `vessel_guid` must have been inserted and kept.  Must
  // be called after initialization.
  virtual RelativeDegreesOfFreedom<AliceSun> VesselFromParent(
      CityHash parent_city,
      GUID const& vessel_guid) const;

  // Returns the displacement and velocity of the celestial with `CityHash`
  // `celestial_city` relative to its parent at current time. For a KSP
  // `CelestialBody` `b`, the returned value corresponds to `{b.orbit.pos,
  // b.orbit.vel}`.
  // A celestial with `CityHash` `celestial_city` must have been inserted, and
  // it must not be the sun.  Must be called after initialization.
  virtual RelativeDegreesOfFreedom<AliceSun> CelestialFromParent(
      CityHash celestial_city) const;

  virtual void SetPredictionAdaptiveStepParameters(
      GUID const& vessel_guid,
      Ephemeris<Barycentric>::AdaptiveStepParameters const&
          prediction_adaptive_step_parameters) const;

  // Updates the prediction for the vessels with guids in `vessel_guids`.
  void UpdatePrediction(std::vector<GUID> const& vessel_guids) const;

  virtual void CreateFlightPlan(GUID const& vessel_guid,
                                Instant const& final_time,
                                Mass const& initial_mass) const;

  // If there is a target vessel, increases the size of the prediction to try
  // and cover the actual final time of the flight plan.
  virtual void ExtendPredictionForFlightPlan(GUID const& vessel_guid) const;

  // Computes the apsides of the trajectory defined by `begin` and `end` with
  // respect to the celestial with `CityHash` `celestial_city`.
  virtual void ComputeAndRenderApsides(
      CityHash celestial_city,
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      Position<World> const& sun_world_position,
      int max_points,
      DistinguishedPoints<World>& apoapsides,
      DistinguishedPoints<World>& periapsides) const;

  // Computes the first collision between the trajectory defined by `begin` and
  // `end` and the celestial with `CityHash` `celestial_city`.
  virtual std::optional<DistinguishedPoints<World>::value_type>
  ComputeAndRenderFirstCollision(
      CityHash celestial_city,
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      Position<World> const& sun_world_position,
      int max_points,
      std::function<Length(Angle const& latitude,
                           Angle const& longitude)> const& radius) const;

  // Computes the closest approaches of the trajectory defined by `begin` and
  // `end` with respect to the trajectory of the targetted vessel.
  virtual void ComputeAndRenderClosestApproaches(
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      Position<World> const& sun_world_position,
      int max_points,
      DistinguishedPoints<World>& closest_approaches) const;

  // Computes the nodes of the trajectory defined by `begin` and `end` with
  // respect to plane of the trajectory of the targetted vessel.
  virtual void ComputeAndRenderNodes(
      DiscreteTrajectoryView<Barycentric> const& trajectory,
      Position<World> const& sun_world_position,
      int max_points,
      std::vector<Renderer::Node>& ascending,
      std::vector<Renderer::Node>& descending) const;

  virtual bool HasCelestial(CityHash city) const;
  virtual Celestial const& GetCelestial(CityHash city) const;
  virtual std::vector<not_null<Celestial const*>> GetAllCelestials() const;

  virtual bool HasVessel(GUID const& vessel_guid) const;
  virtual not_null<Vessel*> GetVessel(GUID const& vessel_guid) const;

  virtual void ClearOrbitAnalysersOfVesselsOtherThan(Vessel const& vessel);

  virtual not_null<std::unique_ptr<Planetarium>> NewPlanetarium(
      Planetarium::Parameters const& parameters,
      Perspective<Navigation, Camera> const& perspective,
      Planetarium::PlottingToScaledSpaceConversion plotting_to_scaled_space)
      const;

  virtual not_null<std::unique_ptr<NavigationFrame>>
  NewBarycentricRotatingNavigationFrame(CityHash primary_city,
                                        CityHash secondary_city) const;

  virtual not_null<std::unique_ptr<NavigationFrame>>
  NewBodyCentredBodyDirectionNavigationFrame(CityHash primary_city,
                                             CityHash secondary_city) const;

  virtual not_null<std::unique_ptr<NavigationFrame>>
  NewBodyCentredNonRotatingNavigationFrame(CityHash reference_body_city) const;

  virtual not_null<std::unique_ptr<NavigationFrame>>
  NewBodySurfaceNavigationFrame(CityHash reference_body_city) const;

  virtual not_null<std::unique_ptr<PlottingFrame>>
  NewRotatingPulsatingPlottingFrame(
      std::vector<CityHash> const& primary_cities,
      std::vector<CityHash> const& secondary_cities) const;

  virtual void SetTargetVessel(GUID const& vessel_guid,
                               CityHash reference_body_city);

  // The navball field at `current_time` for the current `plotting_frame_`.
  virtual std::unique_ptr<FrameField<World, Navball>> NavballFrameField(
      Position<World> const& sun_world_position) const;

  // The unit tangent, normal, or binormal vector to the trajectory of the
  // vessel with the given GUID in the current `plotting_frame_`.
  virtual Vector<double, World> VesselTangent(GUID const& vessel_guid) const;
  virtual Vector<double, World> VesselNormal(GUID const& vessel_guid) const;
  virtual Vector<double, World> VesselBinormal(GUID const& vessel_guid) const;

  // TODO(egg): UnmanageableVesselTangent, Normal, Binormal.

  // Takes degrees of freedom relative to the celestial with the given
  // `CityHash`, and returns the velocity in the plotting frame expressed in the
  // coordinates of `World`.  This is used to display the velocity of a vessel
  // not known to the plugin.
  virtual Velocity<World> UnmanageableVesselVelocity(
      RelativeDegreesOfFreedom<AliceSun> const& degrees_of_freedom,
      CityHash parent_city) const;
  // Same as `UnmanageableVesselVelocity`, but uses the known degrees of freedom
  // of a vessel in `vessels_`.
  virtual Velocity<World> VesselVelocity(GUID const& vessel_guid) const;

  void RequestReanimation(Instant const& desired_t_min) const;

  virtual Instant GameEpoch() const;

  virtual Instant CurrentTime() const;

  // The rotation between the `AliceWorld` basis at `current_time_` and the
  // `Barycentric` axes. Since `AliceSun` is not a rotating reference frame,
  // this change of basis is all that's required to convert relative velocities
  // or displacements between simultaneous events.
  virtual Rotation<Barycentric, AliceSun> const& PlanetariumRotation() const;
  virtual Rotation<CameraCompensatedReference, CameraReference> const&
  CameraCompensation() const;

  virtual Renderer& renderer();
  virtual Renderer const& renderer() const;

  virtual GeometricPotentialPlotter& geometric_potential_plotter();
  virtual GeometricPotentialPlotter const& geometric_potential_plotter() const;

  // Must be called after initialization.
  virtual void WriteToMessage(not_null<serialization::Plugin*> message) const;
  static not_null<std::unique_ptr<Plugin>> ReadFromMessage(
      serialization::Plugin const& message,
      std::function<void(bool will_be_slow)> expected_performance_callback =
          nullptr);

 private:
  using GUIDToOwnedVessel = std::map<GUID, not_null<std::unique_ptr<Vessel>>>;
  using CityHashToOwnedCelestial =
      std::map<CityHash, not_null<std::unique_ptr<Celestial>>>;
  using NewtonianMotionEquation =
      Ephemeris<Barycentric>::NewtonianMotionEquation;

  // This constructor should only be used during deserialization.  The plugin is
  // not fully initialized when it returns.
  Plugin(Ephemeris<Barycentric>::FixedStepParameters history_parameters,
         Ephemeris<Barycentric>::AdaptiveStepParameters
             psychohistory_parameters);

  void InsertIntoMaps(std::string const& name,
                      CityHash celestial_city,
                      std::optional<CityHash> const& parent_city);

  // Computes the value returned by `PlanetariumRotation`.  Must be called
  // whenever `main_body_` or `planetarium_rotation_` changes.
  void UpdatePlanetariumRotation();

  Velocity<World> VesselVelocity(
      Instant const& time,
      DegreesOfFreedom<Barycentric> const& degrees_of_freedom) const;

  // Fill `celestials` using the `city` and `parent_city` fields found in
  // `celestial_messages`.  To be able to interpret indices in pre-Lie saves we
  // map indices to `CityHash` if needed.
  static void ReadCelestialsFromMessages(
      Ephemeris<Barycentric> const& ephemeris,
      google::protobuf::RepeatedPtrField<
          serialization::Plugin::CelestialParenthood> const& celestial_messages,
      CityHashToOwnedCelestial& celestials,
      std::map<std::string, CityHash>& name_to_city,
      absl::flat_hash_map<int, CityHash>& legacy_index_to_city);

  // Constructs a part using the constructor arguments, and add it to a vessel,
  // recording it in the appropriate map and setting up a deletion callback.
  template<typename... Args>
  void AddPart(not_null<Vessel*> vessel,
               PartId part_id,
               std::string const& name,
               Args&&... args);

  // Whether `loaded_vessels_` contains `vessel`.
  bool is_loaded(not_null<Vessel*> vessel) const;

  // Initialization objects.
  ElementaryFunctionsConfigurationSaver configuration_saver_;  // Must be first.
  bool uses_correct_sin_cos_ = true;
  Monostable initializing_;
  serialization::GravityModel gravity_model_;
  serialization::InitialState initial_state_;
  std::map<std::string, CityHash> name_to_city_;
  std::map<CityHash, std::string> city_to_name_;
  std::uint64_t system_fingerprint_ = 0;
  std::map<CityHash, std::optional<CityHash>> parents_;
  // The ephemeris is only constructed once, so this is an initialization
  // object.  The other parameters must be persisted to create new vessels.
  // Since this is not persisted directly, it is optional so that it can be null
  // in a deserialized object.
  std::optional<Ephemeris<Barycentric>::AccuracyParameters>
      ephemeris_accuracy_parameters_;
  std::optional<Ephemeris<Barycentric>::FixedStepParameters>
      ephemeris_fixed_step_parameters_;

  GUIDToOwnedVessel vessels_;
  // For each part, the vessel that this part belongs to. The part is guaranteed
  // to be in the parts() map of the vessel, and owned by it.
  absl::flat_hash_map<PartId, not_null<Vessel*>> part_id_to_vessel_;
  CityHashToOwnedCelestial celestials_;

  // Not null after initialization.
  std::unique_ptr<Ephemeris<Barycentric>> ephemeris_;

  // The parameters for computing the various trajectories.
  DiscreteTrajectorySegment<Barycentric>::DownsamplingParameters
      history_downsampling_parameters_;
  Ephemeris<Barycentric>::FixedStepParameters history_fixed_step_parameters_;
  Ephemeris<Barycentric>::AdaptiveStepParameters psychohistory_parameters_;

  // The thread pool for advancing vessels.
  ThreadPool<absl::Status> vessel_thread_pool_;

  Angle planetarium_rotation_;
  std::optional<Rotation<Barycentric, AliceSun>> cached_planetarium_rotation_;
  std::optional<Rotation<CameraCompensatedReference, CameraReference>>
      camera_compensation_;
  // The game epoch in real time.
  Instant game_epoch_;
  // The current in-game universal time.
  Instant current_time_;

  Celestial* sun_ = nullptr;  // Not owning, not null after initialization.

  // Not null after initialization.
  std::unique_ptr<Renderer> renderer_;

  RotatingBody<Barycentric> const* main_body_ = nullptr;
  AngularVelocity<Barycentric> angular_velocity_of_world_;

  // Do not `erase` from this list, use `Part::reset_containing_pile_up` instead
  // and the pile-up will remove itself once no part owns it.  The elements are
  // not `not_null<>` because we temporarily need to insert null pointers.
  std::list<PileUp*> pile_ups_;

  // The vessels that are currently loaded, i.e. in the physics bubble.
  VesselSet loaded_vessels_;
  // The vessels that will be kept during the next call to `AdvanceTime`.
  VesselConstSet kept_vessels_;
  // Contains the adaptive step parameters for the vessel that existed in the
  // past but are no longer known to the plugin.  Useful to avoid losing the
  // parameters, e.g., when a vessel hits the ground.
  // NOTE(phl): This is a leaky map, in the sense that we don't remove deleted
  // vessels from it.  Hopefully it's small enough that we don't care.
  std::map<GUID, Ephemeris<Barycentric>::AdaptiveStepParameters>
  zombie_prediction_adaptive_step_parameters_;

  std::optional<GeometricPotentialPlotter> geometric_potential_plotter_;

  friend class NavballFrameField;
  friend class ksp_plugin::TestablePlugin;
};

}  // export
}  // namespace internal

export using internal::Plugin;

}  // namespace _plugin
}  // namespace ksp_plugin
}  // namespace principia
