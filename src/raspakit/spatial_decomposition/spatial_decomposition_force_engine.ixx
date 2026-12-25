module;

export module spatial_decomposition_force_engine;

import std;

import double3;
import bond_dipole_definition;
import double3x3;
import running_energy;
import energy_status;
import forcefield;
import system;
import simulationbox;
import spatial_decomposition_settings;
import spatial_decomposition_cell_list;
import spatial_decomposition_pppm;
import spatial_decomposition_pair_kernel;
import spatial_decomposition_cluster_kernel;
import spatial_decomposition_device_step;
import spatial_decomposition_device_resident;
import spatial_decomposition_device_polymer_topology;
import spatial_decomposition_worker_team;

/**
 * \brief Multithreaded spatial-decomposition evaluation of the MD forces of one System.
 *
 * A drop-in replacement for Integrators::updateGradients for molecules in a periodic box: it fills the atomic
 * gradients of `system.atomDynamics` and returns the same RunningEnergy contributions (molecule-molecule VDW and
 * real-space Coulomb, Ewald reciprocal / self / exclusion, intramolecular terms). Instead of the O(N^2) pair loop
 * and the direct k-space sum it uses
 *
 *  - a cell list with per-sub-domain Verlet lists (CellList): each worker thread owns a balanced share of the
 *    atoms and evaluates every pair of the system exactly once with Newton's third law on a compact private copy
 *    of its atoms and their ghost images (periodic shifts resolved at list build, so the kernel has no
 *    minimum-image operation); the forces on the images are collected by the owners in a reduction phase, so no
 *    two threads ever write the same force;
 *  - specialised pair kernels (Lennard-Jones + Ewald real space) when the force field is plain 12-6
 *    Lennard-Jones with Ewald (or no) electrostatics and all atoms are fully coupled: a scalar kernel over the
 *    half lists in double with the tabulated erfc (PairPrecision::Double) or the SIMD cluster kernel
 *    (ClusterPairKernel: spatially sorted clusters, a pruned dual list, closed-form erfc) in mixed precision
 *    (PairPrecision::Mixed); otherwise the generic Potentials::potentialVDW / potentialCoulomb kernels of the
 *    rest of the code;
 *  - a smooth particle-mesh Ewald sum (PPPM) for the reciprocal-space Coulomb energy with the force field's
 *    Ewald alpha, so the self and intramolecular exclusion terms of the exact Ewald code apply unchanged;
 *  - the bonded terms, the scaled (1-4) pairs and the self / exclusion corrections per molecule, handed out to
 *    the threads in chunks; with the mesh this work overlaps with the FFTs, which only thread 0 drives.
 *
 * Same-molecule non-bonded pairs follow the IntraMolecularExclusions of the component: the excluded pairs (1-2,
 * 1-3, same rigid fragment) and the scaled pairs are left out of the cell lists (and the device lists); every
 * other same-molecule pair is a plain pair of the lists, evaluated by the pair kernels alongside the
 * molecule-molecule pairs and booked with them in `moleculeMoleculeVDW` / `moleculeMoleculeCharge`. Only the
 * scaled pairs (their f q q / r - q q erf(alpha r) / r form has no equivalent in the kernels) are evaluated per
 * molecule and reported in `intraVDW` / `intraCoul`. The totals equal those of the exact code; the split
 * between the molecule-molecule and intramolecular slots differs for molecules with unscaled same-molecule
 * pairs (1-5 and beyond), which the exact code reports as intramolecular. This keeps the memory per molecule
 * at the excluded + scaled pairs instead of all non-bonded pairs, and the hot pair loops unchanged.
 *
 * The threads form a persistent WorkerTeam; one call of computeGradients is one task in which the phases
 * (position refresh and rebuild check, optional rebuild, pairs + mesh spreading, ghost-force and mesh reduction,
 * forward FFT || bonded, influence function, backward FFT || bonded, interpolation + scatter) are separated by
 * barriers. With one thread the same phases run inline on the calling thread, which makes the serial cell-list +
 * PPPM run the reference for the parallel ones.
 *
 * Dipolar frameworks require a device mesh. Mobile sites require resident integration.
 * NPT and NPT-PR couple flexible framework atoms individually and rigid groups through their centers of mass.
 * The engine excludes external fields, cross-links and fractional molecules,
 * MD-stage particle exchange, 'OmitInterInteractions' and dual cutoffs.
 */
export class SpatialDecompositionForceEngine
{
 public:
  explicit SpatialDecompositionForceEngine(const SpatialDecompositionSettings& settings);
  ~SpatialDecompositionForceEngine();
  SpatialDecompositionForceEngine(const SpatialDecompositionForceEngine&) = delete;
  SpatialDecompositionForceEngine& operator=(const SpatialDecompositionForceEngine&) = delete;
  /// Movable (the worker team and the FFTW resources are owned through handles), so the engine is a value that
  /// can live in a container or a ForceEngine variant.
  SpatialDecompositionForceEngine(SpatialDecompositionForceEngine&&) noexcept;
  SpatialDecompositionForceEngine& operator=(SpatialDecompositionForceEngine&&) noexcept;

  struct Validation
  {
    double engineEnergy{};
    double referenceEnergy{};
    double engineReciprocalEnergy{};
    double referenceReciprocalEnergy{};
    double maximumGradientDifference{};
    double rmsGradientDifference{};
    double rmsGradient{};
    double referenceSeconds{};  ///< Wall time of the exact reference evaluation.
    double engineSeconds{};     ///< Wall time of the engine evaluation (includes the first list build).
  };

  struct Timings
  {
    std::chrono::duration<double> total{};
    std::chrono::duration<double> rebuild{};
    std::chrono::duration<double> influence{};  ///< influence-function recomputation after a cell change (NPT)
    std::chrono::duration<double> pack{};       ///< device pairs: staging of the positions for the device (all threads)
    std::chrono::duration<double> pairs{};
    std::chrono::duration<double> mesh{};
    std::chrono::duration<double> bonded{};
    std::chrono::duration<double> polymer{};       ///< the polymer-bond overlay (Polymerization driver)
    std::chrono::duration<double> device{};        ///< execution time of the OpenCL pair kernel on the device
    std::chrono::duration<double> devicePrune{};   ///< execution time of the OpenCL list compaction kernel
    std::chrono::duration<double> deviceMesh{};    ///< execution time of the OpenCL mesh chain (spread, FFTs, ...)
    std::chrono::duration<double> deviceBonded{};  ///< execution time of the OpenCL bonded / exclusion kernel
    std::chrono::duration<double> deviceBuild{};   ///< wall time of the device list builds (layout, upload, build)
    std::chrono::duration<double> deviceWait{};    ///< time thread 0 waited for the device results
    std::size_t steps{};
    std::size_t rebuilds{};
    std::size_t residentReuse{}, rebuildReplays{}, pruneReplays{};
    std::size_t influenceUpdates{};
  };

  /// Returns whether the engine covers the system; on false, `reason` names the unsupported feature.
  static bool supports(const System& system, std::string& reason);

  /// Checks that the box, the Verlet skin and the requested device can host the engine, without baking the
  /// pair-kernel flags, the switching polynomials or the PPPM mesh (those follow the composition and the box
  /// at initialize()). The MD spatial-decomposition driver uses this before the MC initialization cycles.
  void validateLayout(const System& system) const;

  /// Builds the worker team, the cell list and the mesh for the system's current box and atoms.
  void initialize(System& system, const SimulationBox* meshReference = nullptr);

  /// Evaluates all forces and energies of the system (the replacement of Integrators::updateGradients). With
  /// `withVirial` the configurational molecular pressure tensor is accumulated in the same pass.
  RunningEnergy computeGradients(System& system, bool withVirial = true);

  /// Tells the engine that the bonded topology or the atom types of the system changed (a reaction of the
  /// Polymerization driver): the pair kernel is prepared again (a retyping can introduce a type that was absent
  /// when the kernel flags and the switching polynomials were chosen), the position-independent sums are
  /// refreshed and the lists are rebuilt at the next evaluation (the device copies of the atom types follow the
  /// build); with the device bonded terms their topology (masses, charge sums) is re-uploaded and the device
  /// polymer overlay is rebuilt at the next step.
  void topologyChanged(System& system);

  /// Configurational part of the molecular pressure tensor at the configuration of the last
  /// computeGradients(system, true): the same quantity as System::computeMolecularPressure().second (strain
  /// derivative of the potential energy, molecular center-of-mass convention, tail correction included).
  const double3x3& molecularPressureTensor() const { return pressureTensor; }

  /// The same tensor before its off-diagonal pairs are averaged, the arm in the rows and the gradient in the
  /// columns: the force on the cell rate of an upper-triangular cell mode, which has no transposed partner (the
  /// antisymmetric part is the torque on the molecules; see System::computeMolecularPressure).
  const double3x3& unsymmetrizedMolecularPressureTensor() const { return unsymmetrizedPressureTensor; }

  /// Whether the MD state is resident on the device (DeviceResident): the driver then integrates with
  /// residentVelocityVerlet and refreshes the host state with downloadResidentState when it needs it.
  bool usesResident() const { return residentEnabled; }
  /// One velocity-Verlet step with the Nose-Hoover thermostat and, when the system has one, the molecular
  /// barostat of the system (the NVT / NPT steps of the driver with the engine forces), entirely on the device:
  /// positions, velocities and molecule records stay there in double-float arithmetic; the thermostat and
  /// barostat chains run on the host from the device reductions. The first call after a host-side evaluation
  /// (computeGradients) uploads the host state. Returns the energies of the step (potential terms, kinetic
  /// energies, thermostat and barostat energies); the molecular pressure tensor is available as after
  /// computeGradients(system, true), and the simulation box of the system follows the barostat.
  RunningEnergy residentVelocityVerlet(System& system, bool withBarostat = true);

  /// Decompose the current host state of a bulk system, retaining the mesh used by the integrator.
  void sampleBulkEnergy(System& system, const RunningEnergy& energy, EnergyStatus& status);

  /// Per-component energy breakdown of the last device force evaluation, before the next force evaluation.
  bool canSampleComponentEnergy() const { return componentSample.has_value(); }
  bool componentEnergyReady() const { return componentSample && componentSample->current; }
  void sampleComponentEnergy(const System& system, const RunningEnergy& energy, EnergyStatus& status);
  EnergyStatus sampleComponentEnergy(const System& system, const RunningEnergy& energy)
  {
    EnergyStatus status;
    sampleComponentEnergy(system, energy, status);
    return status;
  }
  /// Copies the device state (positions, velocities, molecule records, gradients) into the system; no-op when
  /// the host copy is current.
  void downloadResidentState(System& system);

  /// Compares the engine against Integrators::updateGradients on the system's current configuration; the
  /// system's gradients are left as computed by the engine.
  Validation validate(System& system);

  std::size_t numberOfThreads() const { return settings.numberOfThreads; }
  const Timings& timings() const { return timing; }
  bool initialized() const { return initializedFlag; }

  /// Runs `body(member, numberOfMembers)` once on every member of the engine's worker team (the caller is
  /// member 0) and returns when all have finished: the driver uses it to run the host-side integrator passes
  /// over disjoint molecule ranges in parallel between two force evaluations. Before the team exists the body
  /// runs inline as a team of one.
  void runOnTeam(const std::function<void(std::size_t, std::size_t)>& body);

  std::string writeStatus() const;
  std::string writeTimings() const;
  auto lastMutualSolve() const { return devicePairs.lastMutualSolve(); }

  /// Whether the specialised Lennard-Jones + tabulated Ewald kernel is in use (else the generic kernels).
  bool usesFastKernel() const { return fastKernel; }
  /// Whether the pairs are evaluated on the OpenCL device.
  bool usesDevice() const { return deviceKernel; }
  /// Whether the particle-mesh Ewald sum runs on the OpenCL device.
  bool usesDeviceMesh() const { return deviceMesh; }
  /// Whether the bonded terms and the self / exclusion corrections run on the OpenCL device.
  bool usesDeviceBonded() const { return deviceBonded; }
  /// Whether the polymer-bond overlay of the Polymerization driver runs on the device (with the device bonded
  /// terms); else it is evaluated on the host after the step.
  bool usesDevicePolymerOverlay() const { return devicePolymer; }

 private:
  SpatialDecompositionSettings settings;
  std::unique_ptr<WorkerTeam> team{};
  CellList cellList{};
  PPPM pppm{};
  std::vector<BondDipoleSite> dipoles{};
  bool hostDipolePairs{false};  ///< Also covers direct polarization by charges with an empty dipolar species.
  std::vector<PPPM::Dipole> meshDipoles{}, dipoleGradients{};
  double3x3 meshTransform{};
  void prepareDipoles(const System& system);
  RunningEnergy dipolePairs(System& system, double3x3& strain);
  void scatterDipoles(System& system, double3x3& strain);
  bool useMesh{false};
  bool initializedFlag{false};

  // shared force accumulators in sorted order; every slot is written by the owner of the atom only
  std::vector<double> fx{}, fy{}, fz{};
  // per-thread private force buffers over the compact local atoms (owned atoms, then ghost images, padded to the
  // clusters of the cluster kernel); the image part is collected by the owners of the atoms after the pair phase
  std::vector<std::vector<LocalForce>> localForce{};

  // specialised pair kernels: per pair-type Lennard-Jones table and the tabulated Ewald real-space term, evaluated
  // by the scalar kernel (double) or on clusters (ClusterPairKernel, mixed precision; the double instantiation
  // on request for validation)
  bool fastKernel{false};
  bool fastCoulomb{false};
  /// The force-field values the kernels were prepared with (prepareKernel bakes the cutoffs, the Ewald alpha and the
  /// switching polynomials into the cluster / device kernel parameters): a change (the automatic cutoffs after a
  /// cell change of the barostat) prepares them again.
  struct PreparedParameters
  {
    double cutOffMoleculeVDW{-1.0};
    double cutOffFrameworkVDW{-1.0};
    double cutOffCoulomb{-1.0};
    double ewaldAlpha{-1.0};
    bool useCharge{false};
    bool operator==(const PreparedParameters&) const = default;
  };
  PreparedParameters prepared{};
  static PreparedParameters parametersOf(const ForceField& forceField);
  std::size_t numberOfPseudoAtomTypes{0};
  std::vector<LennardJonesPair> lennardJones{};
  LennardJonesSwitching lennardJonesSwitching{};
  EwaldRealSpaceTable ewaldTable{};
  ClusterPairKernel<double> clusterKernelDouble{};
  ClusterPairKernel<float> clusterKernelMixed{};
  // the pairs on a device (settings.pairDevice != CPU): the device builds its own list from the cell binning, the
  // per-domain Verlet lists and ghost images are not built, and the device work overlaps with the mesh and bonded
  // phases of the threads
  bool deviceKernel{false};
  DeviceStep devicePairs{};
  // with the device pairs: the mesh (settings.deviceMesh) and the per-molecule terms (settings.deviceBonded, when
  // the device bonded kernels cover the system's intramolecular potentials) run on the device as well; the device results of
  // the mesh that computeGradients needs after the step
  bool deviceMesh{false};
  bool deviceBonded{false};
  /// The 1-4 Lennard-Jones pairs of the present types switch differently from the regular pairs (prepareKernel).
  bool pair14SwitchingDisagrees{false};
  std::string deviceBondedFallback{};  ///< why the bonded work stayed on the host (status line)
  double deviceSingleIonSum{0.0};
  double3x3 deviceReciprocalStrain{};
  double3x3 deviceSingleIonStrain{};
  // the polymer-bond overlay of the Polymerization driver on the device (with the device bonded terms): the
  // flattened terms follow the table after every reaction (topologyChanged), the ramp factors every step while
  // ramps are in progress
  bool devicePolymer{false};
  bool polymerHostFallback{false};  ///< the device does the pairs but the overlay stayed on the host (status line)
  PolymerOverlayTopology polymerTopology{};
  std::vector<float> polymerLambdas{};
  bool polymerOverlayOutdated{true};
  bool polymerLambdasActive{false};
  void preparePolymerOverlay(System& system);
  /// The pairs the lists leave out changed (the molecules or the polymer bonds): the device table is re-uploaded
  /// before the next build.
  bool pairExclusionsOutdated{true};
  void binAtoms(const System& system);
  void preparePairListExclusions(System& system);
  // the resident integrator (settings.resident, with the complete step on the device)
  bool residentEnabled{false};
  bool residentValid{false};  ///< the device holds the authoritative state (else the host does)
  bool residentHostCurrent{true};  ///< the host copy equals the device state
  std::string residentFallback{};  ///< why the integration stayed on the host (status line)
  DeviceResident resident{};
  DeviceResident::Scaling residentPendingScale{};  ///< thermostat factor of the last step, not yet applied
  DeviceResident::Kinetic residentKinetic{};       ///< kinetic energies and virial of the current (scaled) velocities
  std::size_t residentSteps{0};
  /// The barostat of the resident step: the chain and the first half-kick of the cell velocity, the
  /// propagation of the cell (and the force-field parameters that follow it); returns the coupling of the step.
  void residentCellKick(System& system, const double3x3& kinetic);
  DeviceResident::Coupling residentBarostatFirstHalf(System& system);
  bool mixedPrecision() const { return settings.pairPrecision == PairPrecision::Mixed; }
  bool usesClusterKernel() const { return mixedPrecision() || settings.clusterKernelForDouble; }
  std::vector<std::uint8_t> rebuildRequested{};
  std::uint8_t influenceUpdateRequested{0};  ///< set by thread 0 in phase 0, read by all after the barrier
  std::vector<RunningEnergy> threadEnergies{};
  std::vector<double3x3> threadStrain{};      ///< pair + exclusion strain derivatives per thread
  std::vector<double3x3> threadCorrection{};  ///< atomic-to-molecular virial correction per thread
  bool virialRequested{false};
  double3x3 pressureTensor{};
  double3x3 unsymmetrizedPressureTensor{};

  // The bonded / exclusion work in units handed out through the team's work counter, so that it is done by
  // whichever threads are free (it overlaps with the FFTs of thread 0 when the mesh is in use). Small molecules
  // are evaluated whole, in runs of molecules. A large molecule (a protein, a polymer) is sliced into ranges of
  // its atoms (self energy, exclusion corrections, center-of-mass sums) and ranges of its terms per kind, so that
  // one molecule spreads over all threads: the term slices write their gradients to per-term slots (as the device
  // kernels do), gathered per atom in the scatter phase, so that no two units write the gradient of one atom.
  struct BondedUnit
  {
    enum class Kind : std::uint8_t
    {
      Molecules,  ///< the molecules [begin, end), whole
      Atoms,      ///< the atoms [begin, end) of `molecule`
      Terms       ///< the terms [begin, end) of kind `termKind` of `molecule`
    };
    Kind kind{Kind::Molecules};
    std::uint8_t termKind{0};
    std::uint32_t molecule{0};
    std::uint32_t begin{0}, end{0};
  };
  struct SplitMolecule
  {
    std::uint32_t molecule{0};
    std::uint32_t slotBase{0};               ///< first gradient slot of the molecule in `termGradient`
    std::uint32_t firstUnit{0}, endUnit{0};  ///< its atom units (consecutive in `bondedUnits`)
  };
  /// The gradient slots of the terms of a component (for its split molecules): per kind the offset of the first
  /// slot, and per atom the slots of the terms it takes part in (CSR).
  struct SplitTermLayout
  {
    bool built{false};
    std::vector<std::uint32_t> kindOffset{};
    std::vector<std::uint32_t> atomGradientStart{}, atomGradients{};
    std::uint32_t gradients{0};
  };
  static constexpr std::uint32_t notSplit = std::numeric_limits<std::uint32_t>::max();
  std::size_t partitionedMolecules{0};
  std::vector<std::size_t> partitionedPerComponent{};  ///< the molecule counts the units were built for
  std::vector<BondedUnit> bondedUnits{};
  std::vector<SplitMolecule> splitMolecules{};
  /// Center of mass of every split molecule, reduced from its atom units at the start of the scatter phase by
  /// every thread for itself (per thread, `splitMolecules.size()` entries).
  std::vector<double3> splitCenterOfMass{};
  std::vector<SplitTermLayout> splitLayouts{};  ///< per component
  std::vector<std::uint32_t> atomSplit{};       ///< per atom: its SplitMolecule, or notSplit
  std::vector<double3> termGradient{};          ///< the gradient slots of the term units
  /// Energies, strain derivatives and virial corrections per unit: whichever thread takes a unit, the sums are
  /// reduced in unit order, so that the results do not depend on the scheduling (bit-reproducible runs). The atom
  /// units of a split molecule also leave their mass-weighted position sum and mass, and the outer-product and
  /// plain sums of their exclusion gradients (the virial correction needs the center of mass, known only after all
  /// atom units of the molecule are done).
  std::vector<RunningEnergy> unitEnergies{};
  std::vector<double3x3> unitStrain{}, unitCorrection{}, unitExclusionOuter{};
  std::vector<double3> unitMassPosition{}, unitExclusionGradient{};
  std::vector<double> unitMass{};
  /// Mass-weighted center of mass of the molecule of every atom (original atom order), set in the bonded work for
  /// the whole molecules (the split molecules read it from their SplitMolecule) and used for the
  /// atomic-to-molecular virial correction of the pair + mesh gradients in the scatter phase.
  std::vector<double3> atomCenterOfMass{};
  [[nodiscard]] bool bondedWorkOutdated(const System& system) const;
  void buildSplitLayout(const System& system, std::size_t componentId);
  void bondedMoleculesUnit(System& system, const BondedUnit& unit, std::size_t index);
  void bondedAtomsUnit(System& system, const BondedUnit& unit, std::size_t index);
  void bondedTermsUnit(System& system, const BondedUnit& unit, std::size_t index);

  double reciprocalEnergy{0.0};
  Timings timing{};

  /// Position-independent sums over the atoms used by finishStep every step (net charge for the Bogusz
  /// correction, scaled atom count per type for the tail virial), valid for `staticSumsAtoms` atoms.
  double staticNetCharge{0.0};
  std::vector<double> staticScaledCountPerType{}, frameworkCounts{};
  double3x3 frameworkCell{};
  // Private device layout, guests followed by one flexible block of framework sites.
  std::unique_ptr<System> mobileLayout{};
  struct ComponentSample
  {
    std::vector<std::size_t> ids{};
    std::vector<DeviceStep::GuestRange> ranges{};
    std::vector<double> guestCorrection{}, hostGuestTailVolume{}, tailVolume{};
    std::vector<DeviceStep::GuestEnergy> energy{};
    bool samplePairs{}, current{};
  };
  std::optional<ComponentSample> componentSample{};
  double fixedCharge{}, fixedReciprocal{};
  double3x3 fixedReciprocalStrain{};
  void prepareComponentSampling(const System& system);
  void prepareMobileLayout(const System& physical);
  void importMobileState(const System& physical);
  void exportMobileState(System& physical, bool full) const;
  std::size_t staticSumsAtoms{std::numeric_limits<std::size_t>::max()};
  void refreshStaticSums(const System& system);

  void prepareBondedWork(const System& system);
  void followComposition(System& system);
  void refreshCutoffs(System& system);
  RunningEnergy finishStep(const System& system, RunningEnergy total, double3x3 strain, double3x3 correction);
  void residentRebuild(System& system);
  void step(std::size_t thread, System& system);
  void pairPhase(std::size_t thread, const System& system, RunningEnergy& energy);
  template <bool Fast>
  void pairLoop(std::size_t thread, const System& system, RunningEnergy& energy);
  void clusterPairLoop(std::size_t thread, RunningEnergy& energy);
  void buildClusterLists(std::size_t thread);
  void collectGhostForces(std::size_t thread);
  void prepareKernel(const System& system);
  void bondedWork(System& system);
  void scatterPhase(std::size_t thread, System& system);
};
