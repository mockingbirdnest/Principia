export module principia.ksp_plugin.pile_up:part;

import std;

import "absl/log/check.h";
import "base/macros.hpp";  // 🧙 For forward declations.
import "serialization/ksp_plugin.pb.h";

import :part_subsets;
import :pile_up;

import principia.base.algebra;
import principia.base.disjoint_sets;
import principia.base.not_null;
import principia.geometry.grassmann;
import principia.geometry.instant;
import principia.geometry.space;
import principia.ksp_plugin.frames;
import principia.ksp_plugin.identification;
import principia.physics.degrees_of_freedom;
import principia.physics.discrete_trajectory;
import principia.physics.discrete_trajectory;
import principia.physics.rigid_motion;
import principia.physics.tensors;
import principia.quantities.named_quantities;
import principia.quantities.quantities;

namespace principia {


FORWARD_DECLARE(class, Part, FROM(ksp_plugin, part), INTO(base, disjoint_sets));

namespace base {
namespace _disjoint_sets {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_pile_up;
using namespace principia::physics::_ephemeris;

export {

// Within an union-find on `Part`s, we maintain lists of the elements in the
// disjoint sets.  Moreover, we keep track of the inclusion relations of those
// sets to the sets of `Part`s in existing `PileUp`s, destroying existing
// `PileUp`s as we learn that they will not appear in the new arrangement.
// The `Collect` operation finalizes this, destroying existing `PileUp` which
// are strict supersets of the new sets, and creating the new `PileUp`s.
template<>
class Subset<Part>::Properties final {
  using PileUps = std::list<PileUp*>;

 public:
  // `*part` must outlive the constructed object.
  explicit Properties(not_null<Part*> part);

  // If `*this` and `other` are subsets of different `PileUp`s, or one is a
  // subset and not the other, the relevant `PileUp`s are erased.
  // Otherwise, `this->subset_of_existing_pile_up_` keeps track of the number of
  // missing parts.
  // Maintains `parts_` by joining the lists.
  void MergeWith(Properties& other);

  // “What’s this thing suddenly coming towards me very fast? Very very fast.
  // So big and flat and round, it needs a big wide sounding name like … ow …
  // ound … round … ground! That’s it! That’s a good name – ground!  I wonder if
  // it will be friends with me?”
  void Ground();
  bool grounded() const;

  // If `collected_`, performs no action.
  // Otherwise, sets `collected_`, and:
  // - if `EqualsExistingPileUp()`, performs no action.
  // - if `StrictSubsetOfExistingPileUp()`, erases the existing `PileUp` inserts
  //   a new `PileUp` into `pile_ups` with the parts in `parts_`.
  // - if `!subset_of_existing_pile_up_`, inserts a new `PileUp` into `pile_ups`
  //   with the parts in `parts_`.  The new `PileUp` is created using the given
  //   parameters.
  void Collect(
      PileUps& pile_ups,
      Instant const& t,
      Ephemeris<Barycentric>::AdaptiveStepParameters const&
          adaptive_step_parameters,
      Ephemeris<Barycentric>::FixedStepParameters const&
          fixed_step_parameters,
      not_null<Ephemeris<Barycentric>*> ephemeris);

 private:
  // Whether `left` and `right` are both subsets of the same existing `PileUp`.
  // Implies `left.SubsetOfExistingPileUp()` and
  // `right.SubsetOfExistingPileUp()`.
  static bool SubsetsOfSamePileUp(Properties const& left,
                                  Properties const& right);
  // Whether the set of `Part`s in `parts_` is equal to the set of `Part`s
  // in an existing `PileUp`.  Implies `SubsetOfExistingPileUp()`.
  bool EqualsExistingPileUp() const;
  // Whether the set of `Part`s in `parts_` is a subset of the set of
  // `Part`s in an existing `PileUp`.  In that case
  // `parts_.front()->containing_pile_up()` is that `PileUp`.
  bool SubsetOfExistingPileUp() const;
  // Whether the set of `Part`s in `parts_` is a strict subset of the set of
  // `Part`s in an existing `PileUp`.  Implies `SubsetOfExistingPileUp()`.
  bool StrictSubsetOfExistingPileUp() const;

  // Whether `Collect` has been called.
  bool collected_ = false;
  // if `SubsetOfExistingPileUp()`, `missing_` is the number of parts in that
  // `PileUp` that are not in this subset.
  int missing_;
  // The list of parts in this subset.
  std::list<not_null<Part*>> parts_;
  // Whether the subset touches the ground.
  bool grounded_ = false;
};

}  // export
}  // namespace internal
}  // namespace _disjoint_sets
}  // namespace base

namespace ksp_plugin {
namespace _part {
namespace internal {

using namespace principia::base::_algebra;
using namespace principia::base::_disjoint_sets;
using namespace principia::base::_not_null;
using namespace principia::geometry::_grassmann;
using namespace principia::geometry::_instant;
using namespace principia::geometry::_space;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_identification;
using namespace principia::ksp_plugin::_pile_up;
using namespace principia::physics::_degrees_of_freedom;
using namespace principia::physics::_discrete_trajectory;
using namespace principia::physics::_discrete_trajectory_segment_iterator;
using namespace principia::physics::_rigid_motion;
using namespace principia::physics::_tensors;
using namespace principia::quantities::_named_quantities;
using namespace principia::quantities::_quantities;

// Represents a KSP part.
class Part final {
 public:
  // A truthful part.
  Part(PartId part_id,
       std::string const& name,
       Mass const& mass,
       Position<EccentricPart> const& centre_of_mass,
       InertiaTensor<RigidPart> const& inertia_tensor,
       RigidMotion<EccentricPart, Barycentric> const& rigid_motion,
       std::function<void()> deletion_callback);

  // An untruthful part.
  Part(PartId part_id,
       std::string const& name,
       DegreesOfFreedom<Barycentric> const& degrees_of_freedom,
       std::function<void()> deletion_callback);

  // Calls the deletion callback passed at construction, if any.  This part must
  // not be piled up.
  ~Part();

  PartId part_id() const;

  // When a part is not truthful, all its properties except for name and part_id
  // are lies and should not be propagated to the game.
  bool truthful() const;
  void make_truthful();

  // Sets or returns the mass and inertia tensor.  Even though a part is
  // massless in the sense that it doesn't exert gravity, it has a mass and an
  // inertia used to determine its intrinsic acceleration and rotational
  // properties.
  void set_mass(Mass const& mass);
  Mass const& mass() const;
  void set_centre_of_mass(Position<EccentricPart> const& centre_of_mass);
  // Returns the transformation from the part-centre-of-mass-centred to the
  // part-position-centred frame; the offset is set by `set_centre_of_mass`.
  RigidMotion<RigidPart, EccentricPart> MakeRigidToEccentricMotion() const;
  void set_inertia_tensor(InertiaTensor<RigidPart> const& inertia_tensor);
  InertiaTensor<RigidPart> const& inertia_tensor() const;
  // Whether this part is a solid rocket motor, whose lost mass is expelled with
  // its angular momentum.
  void set_is_solid_rocket_motor(bool is_solid_rocket_motor);
  bool is_solid_rocket_motor() const;

  // The difference between successive values passed to `set_mass()`.
  Mass const& mass_change() const;

  // Clears, increments or returns the intrinsic force exerted on the part by
  // its engines (or a tractor beam).
  void clear_intrinsic_force();
  void apply_intrinsic_force(
      Vector<Force, Barycentric> const& intrinsic_force);
  Vector<Force, Barycentric> const& intrinsic_force() const;

  void clear_intrinsic_torque();
  void apply_intrinsic_torque(
      Bivector<Torque, Barycentric> const& intrinsic_torque);
  Bivector<Torque, Barycentric> const& intrinsic_torque() const;

  void ApplyIntrinsicForceWithLeverArm(
      Vector<Force, Barycentric> const& intrinsic_force,
      Displacement<Barycentric> const& lever_arm);

  // Sets or returns the rigid motion of the part.
  void set_rigid_motion(
      RigidMotion<RigidPart, Barycentric> const& rigid_motion);
  RigidMotion<RigidPart, Barycentric> const& rigid_motion() const;

  // Return iterators to the beginning and end of the history and psychohistory
  // of the part, respectively.  Either trajectory may be empty, but they are
  // not both empty.
  DiscreteTrajectory<Barycentric>::iterator history_begin();
  DiscreteTrajectory<Barycentric>::iterator history_end();
  DiscreteTrajectory<Barycentric>::iterator psychohistory_begin();
  DiscreteTrajectory<Barycentric>::iterator psychohistory_end();

  // Appends a point to the history or psychohistory of this part.  These
  // temporarily hold the trajectory of the part and are constructed by
  // `PileUp::AdvanceTime`.  They are consumed by `Vessel::AdvanceTime` for the
  // containing `Vessel`.
  // Note that `AppendToHistory` clears the psychohistory so the order of the
  // calls matter.
  void AppendToHistory(
      Instant const& time,
      DegreesOfFreedom<Barycentric> const& degrees_of_freedom);
  void AppendToPsychohistory(
      Instant const& time,
      DegreesOfFreedom<Barycentric> const& degrees_of_freedom);

  // Clears the history and psychohistory.
  void ClearHistory();

  // Requires `!is_piled_up()`.  The part assumes co-ownership of the `pile_up`.
  void set_containing_pile_up(not_null<std::shared_ptr<PileUp>> const& pile_up);

  // A pointer to the containing pile up, if any.
  PileUp* containing_pile_up() const;

  // Whether this part is in a `PileUp`, i.e., has a non-null
  // `containing_pile_up`.
  bool is_piled_up() const;

  // Remove this part from its pile-up, if any.  This may cause the pile-up to
  // be destroyed if this was the last part owning the pile-up.
  void reset_containing_pile_up();

  void WriteToMessage(not_null<serialization::Part*> message,
                      PileUp::SerializationIndexForPileUp const&
                          serialization_index_for_pile_up) const;
  static not_null<std::unique_ptr<Part>> ReadFromMessage(
      serialization::Part const& message,
      std::function<void()> deletion_callback);
  void FillContainingPileUpFromMessage(
      serialization::Part const& message,
      PileUp::PileUpForSerializationIndex const&
          pile_up_for_serialization_index);

  // Returns "part name (part ID)".
  std::string ShortDebugString() const;

  // Computes the torque that implements the bogus PhysX exponential decay of
  // the angular velocity.  It is here for ease of testing.  It cannot be a
  // nonstatic member function of `Part` because this is computed before the
  // `Part` has been constructed/updated.
  static Bivector<Torque, RigidPart> DragTorqueFromAngularVelocity(
      Inverse<Time> const& angular_drag,
      Time const& Δt,
      AngularVelocity<RigidPart> const& angular_velocity,
      InertiaTensor<RigidPart> const& inertia_tensor);

 private:
  Part(PartId part_id,
       std::string name,
       bool truthful,
       Mass const& mass,
       InertiaTensor<RigidPart> const& inertia_tensor,
       RigidMotion<RigidPart, Barycentric> rigid_motion,
       std::function<void()> deletion_callback);

  static RigidMotion<RigidPart, EccentricPart> MakeRigidToEccentricMotion(
      Position<EccentricPart> const& centre_of_mass);

  PartId const part_id_;
  std::string const name_;
  bool truthful_;
  Mass mass_;
  Position<EccentricPart> centre_of_mass_ = EccentricPart::origin;
  // NOTE(eggrobin): `mass_change_` and `is_solid_rocket_motor_` are set by
  // `InsertOrKeepLoadedPart`, and used by `PileUp::RecomputeFromParts`.
  // Ultimately, both are called in the adapter in `WaitedForFixedUpdate`.
  // They therefore do not need to be serialized.
  Mass mass_change_;
  bool is_solid_rocket_motor_ = false;
  InertiaTensor<RigidPart> inertia_tensor_;
  Vector<Force, Barycentric> intrinsic_force_;
  Bivector<Torque, Barycentric> intrinsic_torque_;

  std::shared_ptr<PileUp> containing_pile_up_;

  RigidMotion<RigidPart, Barycentric> rigid_motion_;

  // See the comments in pile_up.hpp for an explanation of the terminology.

  // The trajectory of the part, composed of (at most) two segments, the
  // history and the psychohistory.
  DiscreteTrajectory<Barycentric> trajectory_;

  // The `history_` is nearly always present, except in some transient
  // situations.
  DiscreteTrajectorySegmentIterator<Barycentric> history_;

  // The `psychohistory_` is destroyed by `AppendToHistory` and is recreated
  // as needed by `AppendToPsychohistory`.
  DiscreteTrajectorySegmentIterator<Barycentric> psychohistory_;

  // We will use union-find algorithms on `Part`s.
  not_null<std::unique_ptr<Subset<Part>::Node>> const subset_node_;
  friend class Subset<Part>::Node;

  // Called in the destructor.
  std::function<void()> deletion_callback_;
};

// A factory that creates an inertia tensor for a solid sphere of water having
// the given mass.  Useful, e.g., for save compatibility.
InertiaTensor<RigidPart> MakeWaterSphereInertiaTensor(Mass const& mass);

std::ostream& operator<<(std::ostream& out, Part const& part);

}  // namespace internal

export using internal::Part;
export using internal::MakeWaterSphereInertiaTensor;

}  // namespace _part
}  // namespace ksp_plugin

namespace base {
namespace _disjoint_sets {
namespace internal {

using namespace principia::base::_not_null;
using namespace principia::geometry::_instant;
using namespace principia::ksp_plugin::_frames;
using namespace principia::ksp_plugin::_part;
using namespace principia::physics::_ephemeris;

export {

template<>
inline not_null<Subset<Part>::Node*> Subset<Part>::Node::Get(Part& element) {
  return element.subset_node_.get();
}

Subset<Part>::Properties::Properties(not_null<Part*> const part) {
  if (part->is_piled_up()) {
    missing_ = part->containing_pile_up()->parts().size() - 1;
  }
  parts_.emplace_back(part);
}

void Subset<Part>::Properties::MergeWith(Properties& other) {
  if (SubsetsOfSamePileUp(*this, other)) {
    // The subsets `*this` and `other` are disjoint.
    CHECK_EQ(missing_ - other.parts_.size(),
             other.missing_ - parts_.size());
    missing_ -= other.parts_.size();
    CHECK_GE(missing_, 0);
  } else {
    for (auto const part : parts_) {
      part->reset_containing_pile_up();
    }
    for (auto const part : other.parts_) {
      part->reset_containing_pile_up();
    }
  }
  parts_.splice(parts_.end(), other.parts_);
  grounded_ |= other.grounded_;
}

void Subset<Part>::Properties::Ground() {
  grounded_ = true;
}

bool Subset<Part>::Properties::grounded() const {
  return grounded_;
}

void Subset<Part>::Properties::Collect(
    PileUps& pile_ups,
    Instant const& t,
    Ephemeris<Barycentric>::AdaptiveStepParameters const&
        adaptive_step_parameters,
    Ephemeris<Barycentric>::FixedStepParameters const& fixed_step_parameters,
    not_null<Ephemeris<Barycentric>*> ephemeris) {
  if (collected_) {
    return;
  }
  collected_ = true;
  if (EqualsExistingPileUp()) {
    PileUp& pile_up = *parts_.front()->containing_pile_up();
    pile_up.RecomputeFromParts();
  } else {
    if (StrictSubsetOfExistingPileUp()) {
      for (auto const part : parts_) {
        part->reset_containing_pile_up();
      }
    }
    CHECK(!parts_.empty());

    // First push a nullptr to be able to capture an iterator to the new
    // location in the list in the deletion callback.
    pile_ups.push_front(nullptr);
    auto deletion_callback = [it = pile_ups.begin(), &pile_ups]() {
      pile_ups.erase(it);
    };
    auto const pile_up =
        make_not_null_shared<PileUp>(std::move(parts_),
                                     t,
                                     adaptive_step_parameters,
                                     fixed_step_parameters,
                                     ephemeris,
                                     std::move(deletion_callback));
    *pile_ups.begin() = pile_up.get();

    // The pile-up is now co-owned by all its parts.
    for (not_null<Part*> const part : pile_up->parts()) {
      part->set_containing_pile_up(pile_up);
    }
  }
}

bool Subset<Part>::Properties::SubsetsOfSamePileUp(
    Properties const& left,
    Properties const& right) {
  return left.SubsetOfExistingPileUp() && right.SubsetOfExistingPileUp() &&
         left.parts_.front()->containing_pile_up() ==
             right.parts_.front()->containing_pile_up();
}

bool Subset<Part>::Properties::EqualsExistingPileUp() const {
  return SubsetOfExistingPileUp() && missing_ == 0;
}

bool Subset<Part>::Properties::SubsetOfExistingPileUp() const {
  return parts_.front()->is_piled_up();
}

bool Subset<Part>::Properties::StrictSubsetOfExistingPileUp()
    const {
  return SubsetOfExistingPileUp() && missing_ > 0;
}

}  // export
}  // namespace internal
}  // namespace _disjoint_sets
}  // namespace base
}  // namespace principia
