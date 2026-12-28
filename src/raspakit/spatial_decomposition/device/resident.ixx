module;

export module spatial_decomposition_device_resident;

import std;

import double3;
import double3x3;
import simd_quatd;
import simulationbox;
import system;
import framework;
import spatial_decomposition_cell_list;
import spatial_decomposition_device_context;
import spatial_decomposition_device_step;

/**
 * \brief The MD state of one System resident on the device, and the velocity-Verlet integrator over it.
 *
 * With the device pair kernel, mesh and bonded terms the forces of a step are complete on the device; this class
 * keeps the integration variables there as well, so that a step moves no atom data between host and device:
 *
 *  - Positions, velocities, centers of mass, quaternions and their conjugate momenta are double-float numbers
 *    (hi + lo floats, ~48 bits of mantissa: "emulated double"), the forces are the single-precision device
 *    forces; the per-step arithmetic is that of Integrators::updateVelocities / updatePositions /
 *    noSquishFreeRotorOrderTwo / createCartesianPositions / updateCenterOfMassAndQuaternionGradients for rigid
 *    and flexible molecules (resident_kernel_source.cpp).
 *  - The first half of a step (thermostat scaling, kick, drift, free rotor, cartesian positions) also packs the
 *    slot positions for the force kernels and reduces the largest displacement since the list build and since
 *    the list compaction; the host reads those two numbers and decides whether to rebuild or compact, exactly
 *    as the host path does with the atom positions.
 *  - The second half (molecular gradients and torques, kick, kinetic energies) kicks into a second set of
 *    velocity buffers that the host accepts with acceptVelocities(); a lane-list overflow then just repeats the
 *    chain and the second half with the corrected forces.
 *  - The Nose-Hoover chain stays on the host: it needs the two kinetic-energy sums of the step, which are
 *    reduced on the device in double-float, and returns the scale factors that enter the next first half.
 *  - The barostat (Martyna-Tobias-Klein, molecular coupling) stays on the host as well: it needs the
 *    molecular virial of the forces and the kinetic virial tensor of the centre-of-mass velocities (reduced
 *    on the device with the kinetic energies), and returns the velocity propagator and the cell and drift
 *    factors of the step (Coupling), which the kernels apply to the centres of mass; the atoms of a flexible
 *    molecule follow their centre of mass. The slot positions are wrapped with the integer wrap counts of the
 *    binning and the current cell (setBox), so that the box may change between the list builds.
 *
 * The host state of the System is refreshed by download() (positions, velocities, molecule records, gradients)
 * when the driver needs it (property sampling, restart files); upload() makes the device state from the host
 * state. The slot layout follows the list builds of DeviceStep through setLayout(); the constant tables (masses,
 * molecule and component records, body-fixed reference positions) are written by upload().
 *
 * Mobile frameworks use a single force topology. Each rigid group has its own integration record.
 * Flexible atoms use Cartesian updates and fixed atoms have zero inverse mass.
 * Covers rigid and flexible molecules (no semi-flexible components or particle exchange) in the
 * NVE and NVT ensembles and the NPT and NPT-PR ensembles with molecular coupling. Movable value type.
 */
export class DeviceResident
{
 public:
  DeviceResident() = default;
  DeviceResident(const DeviceResident&) = delete;
  DeviceResident& operator=(const DeviceResident&) = delete;
  DeviceResident(DeviceResident&&) noexcept = default;
  DeviceResident& operator=(DeviceResident&&) noexcept = default;

  /// Whether the resident integrator covers the system (else `reason`).
  static bool supports(const System& system, std::string& reason);

  /// Compiles the kernels on the context of the device step.
  void initialize(DeviceContext& context);
  bool initialized() const { return context != nullptr; }

  /// Host -> device: the constant tables and the dynamic state of the system (positions, velocities, molecule
  /// records), the current gradients into the force buffer of the step, and the slot layout of the step.
  void upload(const System& system, DeviceStep& step, const CellList& cells,
              const Framework* mobileFramework = nullptr);
  /// The slot layout and the wrap counts of the atoms after a list build (the device state is unchanged); sets
  /// the box as well.
  void setLayout(DeviceStep& step, const CellList& cells, const SimulationBox& box);
  /// The cell of the box translations of the slot positions (after a cell change of the barostat; before the
  /// first half of the step that packs with the new cell).
  void setBox(const SimulationBox& box);
  /// The deformations H(t) H(t0)^{-1} of the box since the list build and since the list compaction: the pack
  /// measures the displacement that spends the skin against the reference positions transported with the cell, as
  /// the host does (the raw displacement misses an atom that holds its place while the cell contracts around it).
  void setReferenceMaps(const double3x3& sinceBuild, const double3x3& sinceCompaction);

  /// Scale factors of the velocities (translational, rotational) applied at the start of the next first half.
  struct Scaling
  {
    double translational{1.0};
    double rotational{1.0};
  };

  /// Barostat coupling of a step (molecular coupling; see the class comment): the velocity
  /// propagator S applied to the centre-of-mass velocities in both halves, the cell factor e = exp(dt v_cell) and
  /// the drift factor d = dt phi_1(dt v_cell) of the centres of mass in the first half, R' = e R + d V.
  struct Coupling
  {
    bool enabled{false};
    bool tensor{false};
    double3x3 propagator{double3x3::identity()};
    double3x3 cellFactor{double3x3::identity()};
    double3x3 driftFactor{};
  };

  /// First half of the step: scaling and kick with the forces in the step's force buffer, drift, free rotor,
  /// cartesian positions, slot positions and the displacement reduction (read back; complete after the wait on
  /// the returned event, or after the second half when deferring the wait). With `coupling.enabled` the barostat coupling of the velocities and the cell
  /// propagation of the centres of mass are applied as well (setBox must hold the propagated cell).
  DeviceEvent enqueueFirstHalf(const Scaling& scaling, double timeStep, const Coupling& coupling, bool deferPackWait);
  /// Largest squared displacements since the list build and since the list compaction, after the wait.
  struct Displacement
  {
    double sinceBuild{0.0};
    double sinceCompaction{0.0};
  };
  Displacement collectDisplacement() const;
  /// Slot positions and displacements only (after a list build: the positions did not change, the layout did).
  DeviceEvent enqueuePack(bool deferWait = false);

  /// Second half of the step with the forces in the step's force buffer: molecular gradients and torques, kick
  /// into the pending velocity buffers (with the barostat coupling of the velocities when enabled), kinetic
  /// energies (read back; complete after the wait).
  DeviceEvent enqueueSecondHalf(double timeStep, const Coupling& coupling);
  /// Kinetic energies and the molecular kinetic virial of the pending velocities after the wait.
  struct Kinetic
  {
    double translational{0.0};
    double rotational{0.0};
    double3x3 virial{};  ///< Only the trace (stored in ax) is needed for an isotropic step.
  };
  Kinetic collectKinetic() const;
  /// Makes the pending velocities the current ones (the second half is accepted).
  void acceptVelocities();

  /// Scales the current velocities (translational, rotational) on the device.
  void enqueueScale(const Scaling& scaling);

  /// Device -> host: positions, velocities, molecule records and the gradients of the last step into the system
  /// (blocking).
  void download(System& system, const DeviceStep& step, const CellList& cells);
  /// Device -> host: the positions only (blocking; for the binning of a list rebuild).
  void downloadPositions(System& system);

  std::size_t numberOfAtoms() const { return atoms; }
  std::size_t numberOfMolecules() const { return molecules; }

 private:
  DeviceContext* context{nullptr};
  DeviceKernel atomsA{}, coupleA{}, atomsCoupledA{}, moleculesA{}, pack{}, torques{}, atomsB{}, moleculesB{},
      scaleAtoms{}, scaleMolecules{};
  DeviceStep::ResidentTargets targets{};

  std::size_t atoms{0}, molecules{0}, components{0}, references{0};
  std::size_t atomGroups{0}, moleculeGroups{0};
  std::size_t guestAtoms{0}, guestGroups{0}, kineticGroups{0};

  // atoms (system order); the velocities in two sets (current and pending, see acceptVelocities)
  DeviceBufferOwner positionHi{}, positionLo{};
  std::array<DeviceBufferOwner, 2> velocityHi{}, velocityLo{};
  std::optional<std::array<float, 24>> referenceMaps{};
  DeviceBufferOwner atomMass{}, atomInfo{}, slotOfAtom{}, wrapOfAtom{}, cellTable{};
  // molecules
  DeviceBufferOwner comHi{}, comLo{};
  std::array<DeviceBufferOwner, 2> moleculeVelocityHi{}, moleculeVelocityLo{};
  DeviceBufferOwner orientationHi{}, orientationLo{};
  std::array<DeviceBufferOwner, 2> momentumHi{}, momentumLo{};
  DeviceBufferOwner moleculeGradient{}, moleculeTorque{}, moleculeMass{}, moleculeInfo{};
  // the barostat coupling of the flexible molecules (per molecule: the shift of the centre of mass, its kicked
  // velocity and the velocity increment of its atoms)
  DeviceBufferOwner comShiftHi{}, comShiftLo{}, comKickedHi{}, comKickedLo{}, comIncrementHi{}, comIncrementLo{};
  // components
  DeviceBufferOwner componentInertia{}, componentReferenceOffset{}, referenceHi{}, referenceLo{};
  // reductions (float2 per work-group)
  DeviceBufferOwner packPartials{}, kineticPartials{}, moleculePartials{};
  std::size_t current{0};  ///< index of the current velocity buffers (the other set is the pending one)

  std::vector<float> packHost{}, kineticHost{};
  bool tensorKinetic{false};
  std::vector<float> stage{};           ///< host staging of the uploads and downloads (float4 arrays)
  std::vector<std::uint32_t> stageU{};  ///< host staging of the uint arrays

  void ensureBuffers(const System& system, std::size_t rigidGroups, std::size_t guestCount);
  void writeFloat4(DeviceBufferOwner& buffer, std::span<const float> values);
  void readFloat4(const DeviceBufferOwner& buffer, std::size_t count, std::vector<float>& into);
};
