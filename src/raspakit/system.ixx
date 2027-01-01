module;

export module system;

import std;

import ewald_structure_factor;

import archive;
import double3;
import double3x3;
import randomnumbers;
import threadpool;

import atom;
import atom_dynamics;
import molecule;
import framework;
import component;
import simulationbox;
import forcefield;
import averages;
import running_energy;
import energy_status;
import property_loading;
import sample_movies;
import property_enthalpy;
import property_partial_molar_properties;
import property_lambda_probability_histogram;
import property_simulationbox;
import property_energy;
import property_pressure;
import property_elastic_constants_fluctuation;
import property_conventional_rdf;
import property_rdf;
import property_density_grid;
import property_temperature;
import property_energy_histogram;
import property_number_of_molecules_histogram;
import property_molecule_properties;
import property_molecule_shape;
import property_molecule_backbone;
import property_msd;
import property_vacf;
import property_end_to_end_acf;
import property_number_of_molecules_evolution;
import property_volume_evolution;
import property_conserved_energy_evolution;
import units;
import bond_potential;
import move_statistics;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import mc_moves_cputime;
import reaction;
import reactions;
import cross_links;
import polymer_links;
import property_radical_waiting_times;
import property_polymer_chains;
import transition_matrix;
import equation_of_states;
import thermostat;
import thermobarostat;
import json;
import interpolation_energy_grid;
export import energy_bias_grid;
import mc_cell_list;
import spatial_decomposition_settings;
import cbmc_grow_context;
import write_lammps_data;
import minimization_cell_layout;
import mbx_engine;
import mbx_state;

/**
 * \brief Represents the central system for simulations.
 *
 * The System struct holds all objects required for simulations, such as atom lists,
 * frameworks, and simulation boxes. It is passed to various simulation methods,
 * like MonteCarlo, to conduct simulations. The system can contain frameworks (zeolite/MOF)
 * or a simulation box, and it manages various simulation parameters and states.
 */
export struct System
{
  /**
   * \brief Default constructor for the System class.
   *
   * Initializes a System object with default values.
   */
  System() {};

  /**
   * \brief Constructs a System object programmatically.
   *
   * Initializes a System with the provided parameters, including system ID,
   * simulation box, temperature, pressure, force field, framework components,
   * and other simulation-related configurations.
   *
   * \param id The identifier for the system.
   * \param box The optional simulation box for the system.
   * \param T The temperature of the system.
   * \param P The optional pressure of the system.
   * \param forcefield The force field used in the simulation.
   * \param frameworkComponent The list of framework components in the system.
   * \param components The list of components in the system.
   * \param initialNumberOfMolecules The initial number of molecules per component.
   * \param numberOfBlocks The number of blocks in the simulation.
   * \param systemProbabilities The move probabilities for the Monte Carlo simulation.
   * \param sampleMoviesEvery Interval in which movies are written to PDB.
   */
  System(ForceField forcefield, std::optional<SimulationBox> box, bool hasExternalField, double T,
         std::optional<double> P, double heliumVoidFraction, std::optional<Framework> framework,
         std::vector<Component> components, std::vector<std::vector<double3>> initialPositions,
         std::vector<std::size_t> initialNumberOfMolecules, std::size_t numberOfBlocks,
         const MCMoveProbabilities& systemProbabilities = MCMoveProbabilities(), bool writeEnergyLog = false,
         bool computeZeroLoadingHeatOfAdsorption = false, const MBXSystemOptions& mbxOptions = {});

  /// The version of the binary restart: 2 is RASPA 3.1.0, 3 everything added since (the energy log, the heat of
  /// adsorption at zero loading, the MBX state and the energy-biased insertion). One number per release: what is
  /// added before the next release belongs to 3 as well.
  std::uint64_t versionNumber{3};

  /// The MBX settings, options and caches of the system (mbx/mbx_state.ixx). Without MBX they are unused.
  MBXState mbx{};
  [[nodiscard]] bool mbxBlockUsesHostField() const;
  /// Returns an empty text when the guest Ewald block reference is available for this system, else the reason.
  std::string mbxGuestEwaldIneligibility() const;
  /// Evaluates the full MBX energy (from the state-energy memo when possible) and recalculates the reference
  /// electrostatics from the coordinates, without the incremental state.
  MBXGuestEwaldGap mbxGuestEwaldGap() const;
  void setMBXPerformanceTracking(bool enabled) const { mbx.engine.performanceTracking = enabled; }
  bool writeEnergyLog{false};
  bool computeZeroLoadingHeatOfAdsorption{false};
  void refreshMBXFrameworkEnergy();
  void ensureCurrentMBXFrameworkEnergy(const MBXEngine::Host& currentHost) const;
  void validateMBXMonteCarloConfiguration(bool transitionMatrixDriver = false) const;
  static bool mbxAvailable() { return MBXEngine::available(); }
  bool usesMBX() const { return !mbx.settings.empty(); }

  // The CIF snapshot stays fixed during each guest sweep. Framework MC has a separate
  // topology and fixed-cell move kernel. This is not a mobile-atom MD system.
  struct UffHost
  {
    std::uint64_t topologyId{};
    std::array<double, 6> box{};  // {ax, by, cz, bx, cx, cy} of X-aligned cell
    std::vector<double> sigma, epsilon, coeff;
    std::vector<int> ids;
    std::vector<unsigned char> skip;
    std::vector<std::size_t> map;
    std::size_t steps{};
    std::size_t equilibrationSteps{};
    std::size_t writeEvery{10};
    double amplitude{};
    bool gpu{}, verify{}, trace{true};
    std::size_t mdSteps{};
    double dtFs{};
    std::vector<double> mass;
  };
  // Fixed-cell, joint HMC experiments. All paths default to the original implementation.
  bool uffGPUIntegrate{}, uffReuseEnergy{}, uffRollback{}, uffDeferEwald{}, uffDeferBare{}, uffGPUHostGuest{},
      uffKeepSlots{};
  std::shared_ptr<const UffHost> uffHost{};
  static bool uffCudaAvailable() noexcept;
  void configureUFFHost(const std::string&, bool, std::size_t, std::size_t, double, bool, std::size_t, double,
                        bool = true, std::size_t = 10);
  double uffInternalEnergy() const;
  void sampleUFFHost(RandomNumber&, std::size_t, bool);
  [[nodiscard]] bool mbxPolarizationEnabled() const;
  double waterDeformationDifference(std::span<const Atom> trial, std::span<const Atom> current) const;
  /// Throws when one of 'systems' uses MBX: for the drivers whose exchanges and estimators take the classical
  /// energy (the input reader refuses them; a system handed over through the library did not pass it).
  static void requireWithoutMBX(std::span<const System> systems, std::string_view driver);
  /// Throws when one of 'systems' has a move that changes the lambda of a fractional molecule (CFCMC or CB/CFCMC) in
  /// its tables: for the drivers of a pinned lambda, thermodynamic integration and its replica-exchange form.
  static void requireWithoutLambdaMoves(std::span<const System> systems, std::string_view driver);
  void configureMBX(const std::string& path);
  /// Returns the text of the MBX settings with the values of mbx.settingOverrides. Without such a value the
  /// text stays unchanged.
  std::string mbxSettingsWithOverrides(std::string settings) const;
  /// Throws when a requested value differs from the value in mbx.settings. A binary restart uses this check.
  void requireMBXSettingOverrides(const MBXSettingOverrides& requested) const;
  void validateMBX() const;
  void validateMBXComponentDefinitions(bool allowFlexible = false) const;
  void validateMBXMinimization() const;
  void prepareMBXMinimizationMeshes();
  std::string mbxMinimizationMeshesJSON() const;
  /// Full MBX energy, atomic gradients and optional affine strain derivative in RASPA units.
  /// Overwrites the guest atom gradients. Unlike the rigid-MC target, includes monomer deformation.
  double mbxMinimizationEnergyGradient(double3x3* strainDerivative = nullptr);
  /// The cell and the charges of the fixed framework, as MBX takes them.
  MBXEngine::Host mbxHost() const;
  /// The molecules of 'atoms' (those of the system, in its order) as MBX takes them. With 'replacedMolecule' that
  /// molecule of 'component' is left out and 'trial' takes its place; a trial alone stands behind the last molecule
  /// of 'component', where an insertion puts it.
  MBXEngine::Configuration mbxConfiguration(std::span<const Atom> atoms, std::size_t component = 0,
                                            std::optional<std::size_t> replacedMolecule = {},
                                            std::span<const Atom> trial = {}) const;
  /// (with 'directPolarizationOnly' the energy without mutual induction, whatever the system samples)
  double mbxEnergy(std::size_t component = 0, std::optional<std::size_t> replacedMolecule = {},
                   std::span<const Atom> trial = {}, std::array<double, 7>* terms = nullptr,
                   bool directPolarizationOnly = false) const;
  // This exact reference is confined to a single synchronous MC move loop.
  bool beginMBXTrialWindow() const;
  bool endMBXTrialWindow() const;
  /// Accepted-state warm-start key of one exact evaluation: content keys of the parent MC state and of the
  /// evaluated configuration, the parent molecule count, and the removed (parent index) and added molecule.
  struct MBXWarmKey
  {
    std::uint64_t parent{}, token{};
    int parentMolecules{-1}, removed{-1}, added{-1};
  };
  double mbxEnergyPrepared(std::size_t component, std::optional<std::size_t> replacedMolecule,
                           std::span<const Atom> trial, std::array<double, 7>* terms, bool directPolarizationOnly,
                           const MBXEngine::Host* host, const MBXEngine::Configuration* next,
                           const MBXWarmKey* warm = nullptr, MBXEngine::FieldSplit* split = nullptr) const;

  /// The direct polarization of the configuration in kcal/mol: the induced energy of dipoles that follow the field
  /// of the permanent charges alone. The induced energy of MBX minus this is the mutual induction.
  [[nodiscard]] double mbxDirectPolarization() const;
  /// Water ESP has no analytic tensor. Its scalar pressure is automatic, including for rigid water.
  [[nodiscard]] bool usesIsotropicMBXPressure() const noexcept
  {
    return mbx.gpuFlexibleWaterPressureVirial || mbx.gpuRigidWaterPressureVirial || mbx.acceleration.gpuWaterESP;
  }
  [[nodiscard]] bool hasMolecularPressure() const
  {
    return !usesMBX() ||
           (!framework.has_value() && (mbx.mutualInduction || MBXEngine::gradientsWithoutMutualInduction()));
  }
  [[nodiscard]] std::string mbxPressureEstimator() const;
  [[nodiscard]] std::string mbxEffectiveTwoBodyRoute() const;
  [[nodiscard]] nlohmann::json jsonMBXW512Diagnostics(const MBXEngine::Statistics& stats,
                                                      const MBXPressureDiagnostics& pressureStats) const;
  [[nodiscard]] std::string formatMBXW512Diagnostics(std::string_view label, const MBXEngine::Statistics& stats,
                                                     const MBXPressureDiagnostics& pressureStats) const;
  /// The MBX energy of the molecules at 'moleculeAtoms'; its gradients are added to 'moleculeDynamics' and its
  /// strain derivative to '*strainDerivative'.
  RunningEnergy mbxGradients(std::span<const Atom> moleculeAtoms, std::span<AtomDynamics> moleculeDynamics,
                             double3x3* strainDerivative = nullptr) const;
  /// The classical force field of the terms MBX leaves in place: the van der Waals energy of the molecules with the
  /// framework. The charges and the interactions between the molecules are those of MBX.
  ForceField mbxRetainedForceField() const;
  RunningEnergy mbxTrialDifference(std::size_t component, std::optional<std::size_t> replacedMolecule,
                                   std::span<const Atom> trial, const RunningEnergy& shortRange,
                                   std::array<double, 7>* terms = nullptr, std::string* deferredRow = nullptr) const;
  /// Whether the transition matrix records the acceptance of this swap move: it is then tested once, with the MBX
  /// difference folded into its acceptance probability, so that the recorded probability is that of the sampled
  /// energy.
  [[nodiscard]] bool mbxFoldsSwap(Move::Types move, std::size_t component) const
  {
    return usesMBX() && (move == Move::Types::Swap || move == Move::Types::SwapCBMC) && tmmc.doTMMC &&
           (tmmc.joint || tmmcTracks(component));
  }
  /// Whether 'move' of 'component' is tested once, on the sampled energy, instead of first on the classical one.
  /// The moves inside a polarization block are: the block is the delayed acceptance there, with MBX without
  /// induction as its first test.
  [[nodiscard]] bool mbxSingleTest(Move::Types move, std::size_t component) const
  {
    return usesMBX() && !mbx.blockClassicalActive &&
           (!mbx.delayedAcceptance || mbx.blockSurrogate || mbxFoldsSwap(move, component));
  }
  /// The second test of a move of 'component' that the classical force field accepted on
  /// exp(-beta 'classicalEnergyDifference'): it accepts with min(1, exp(-beta (dU_sampled - dU_classical))), which
  /// makes the product exact for the sampled energy. On acceptance 'energyDifference' becomes the sampled
  /// difference (the running energies are those of the sampled energy) and '*acceptanceProbability' is multiplied
  /// by the probability of this test. True without MBX and for a move that was tested once ('mbxSingleTest').
  bool acceptMBX(RandomNumber& random, Move::Types move, std::size_t component,
                 std::optional<std::size_t> replacedMolecule, std::span<const Atom> trial,
                 const RunningEnergy& shortRange, double classicalEnergyDifference, RunningEnergy& energyDifference,
                 std::array<double, 7>* terms = nullptr, double* acceptanceProbability = nullptr);
  /// The classical energy of the configuration, in full: the state the moves are proposed with.
  RunningEnergy computeClassicalEnergies(bool* overlap = nullptr);
  /// The sampled energy of the configuration, the classical overlap test of the framework included.
  RunningEnergy computeMBXEnergies(bool* overlap = nullptr, std::span<double> mbxEnergyTerms = {},
                                   bool deferClassical = false, bool hmcGPU = false, bool probeHG = false);
  std::string writeMBXStatistics() const;

  double temperature{300.0};
  double pressure{1e4};
  double input_pressure{1e4};
  double3 pressureTensorDiagonal{1e4, 1e4, 1e4};
  double3 input_pressureTensorDiagonal{1e4, 1e4, 1e4};
  double beta{1.0 / (Units::KB * 300.0)};
  CellMinimizationType cellMinimizationType{CellMinimizationType::Fixed};
  MonoclinicAngleType monoclinicAngleType{MonoclinicAngleType::Beta};

  double heliumVoidFraction{0.29};

  std::size_t numberOfFrameworks{0};
  std::size_t numberOfFrameworkAtoms{0};
  std::size_t numberOfRigidFrameworkAtoms{0};

  std::optional<Framework> framework;
  std::vector<Component> components;

  EquationOfState equationOfState;
  MolecularDynamicsEnsemble molecularDynamicsEnsemble{MolecularDynamicsEnsemble::NVE};
  std::optional<Thermostat> thermostat;
  std::optional<Thermobarostat> thermobarostat;

  LoadingData loadings;

  std::vector<std::size_t> swappableComponents{};
  std::vector<std::size_t> initialNumberOfMolecules{};

  // total # of molecules per component (include fractional molecules)
  std::vector<std::size_t> numberOfMoleculesPerComponent{};

  // # integer molecules
  std::vector<std::size_t> numberOfIntegerMoleculesPerComponent{};

  // # fractional molecules
  std::vector<std::size_t> numberOfFractionalMoleculesPerComponent{};

  // # fractional molecules for CFCMC grand-canonical or CFCMC Widom
  std::vector<std::size_t> numberOfGCFractionalMoleculesPerComponent_CFCMC{};

  // no longer allocated (the CB/CFCMC swap shares the molecule of the CFCMC swap); kept for the restart files
  std::vector<std::size_t> numberOfPairGCFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for ion-pair insertion/deletion CFCMC (PairSwapCFCMC)
  std::vector<std::size_t> numberOfPairSwapFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for ion-pair insertion/deletion CB/CFCMC (PairSwapCBCFCMC)
  std::vector<std::size_t> numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for group insertion/deletion CFCMC (GroupSwapCFCMC); a component may hold
  // more than one slot when it occurs multiple times in a group (e.g. two Cl of CaCl2)
  std::vector<std::size_t> numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for group insertion/deletion CB/CFCMC (GroupSwapCBCFCMC)
  std::vector<std::size_t> numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for GibbsSwapCFCMC / GibbsSwapCBCFCMC
  std::vector<std::size_t> numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC{};

  // # fractional molecules for GibbsConventionalCFCMC
  std::vector<std::size_t> numberOfGibbsFractionalMoleculesPerComponent_CFCMC{};

  // # parallel-reaction fractional molecules (ReactionConventionalCFCMC)
  std::vector<std::size_t> numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC{};

  // # serial-reaction fractional molecules (ReactionCFCMC)
  std::vector<std::size_t> numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC{};

  // # reactant fractional molecules for all reactions using CFCMC
  std::vector<std::vector<std::size_t>> numberOfReactionFractionalMoleculesPerComponent_CFCMC{};

  std::vector<double> idealGasEnergiesPerComponent{};

  ForceField forceField;
  bool hasExternalField{true};

  /// Non-serialized energy-output state. Copying a System deliberately
  /// leaves the copy unbound so scratch/replica copies never share an open file;
  /// moving a System transfers ownership of the stream.
  struct EnergyTermsLogSink
  {
    std::unique_ptr<std::ofstream> numerical{};
    std::string numericalPath{};
    std::string_view phase{"other"};
    std::size_t cycle{}, step{}, pcgTrials{}, rows{}, compared{}, flips{};
    std::unique_ptr<std::ofstream> stream{};
    std::string filePath{};
    bool headerWritten{false};
    std::unique_ptr<std::ofstream> widomStream{};
    std::unique_ptr<std::ofstream> hostGuestStream{};
    std::unique_ptr<std::ofstream> uffTraceStream{};
    std::unique_ptr<std::ofstream> uffPerfStream{};
    std::unique_ptr<std::ofstream> uffXyzStream{};
    std::string hostGuestElement{};
    std::string widomFilePath{};
    bool widomHeaderWritten{false};

    EnergyTermsLogSink() = default;
    EnergyTermsLogSink(const EnergyTermsLogSink&) noexcept {}
    EnergyTermsLogSink& operator=(const EnergyTermsLogSink&) noexcept
    {
      numerical.reset();
      numericalPath.clear();
      phase = "other";
      cycle = step = pcgTrials = rows = compared = flips = 0;
      stream.reset();
      filePath.clear();
      headerWritten = false;
      widomStream.reset();
      hostGuestStream.reset();
      uffTraceStream.reset();
      uffPerfStream.reset();
      uffXyzStream.reset();
      hostGuestElement.clear();
      widomFilePath.clear();
      widomHeaderWritten = false;
      return *this;
    }
    EnergyTermsLogSink(EnergyTermsLogSink&&) noexcept = default;
    EnergyTermsLogSink& operator=(EnergyTermsLogSink&&) noexcept = default;
  };
  mutable EnergyTermsLogSink energyTermsLogSink{};
  mutable std::size_t retainedCacheCheckpointWrites{};
  std::size_t acceptedLogSnapshotFlushes{};

  std::vector<std::vector<std::size_t>> numberOfPseudoAtoms;
  std::vector<std::size_t> totalNumberOfPseudoAtoms;

  // Brick-CFCMC-style aggregated van der Waals tail-correction accounting.
  // effectiveNumberOfPseudoAtomsVDW[type] = sum over all molecule atoms of that type of scalingVDW
  // (integer atoms contribute 1, fractional atoms contribute their lambda-scaled scalingVDW).
  std::vector<double> effectiveNumberOfPseudoAtomsVDW;
  // Per dU/dlambda group (0-based index = groupId - 1), the number of molecule atoms of each type
  // that belong to that group; used to reconstruct the tail dU/dlambda contribution.
  std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> fractionalPseudoAtomCountsPerGroup;

  std::size_t translationalCenterOfMassConstraint{};
  std::size_t translationalDegreesOfFreedom{};
  std::size_t rotationalDegreesOfFreedom{};

  std::optional<double> frameworkMass() const;

  double timeStep{0.0005};

  SimulationBox simulationBox;
  // Reference cell h_0 of the constant-stress enthalpy sampled by the anisotropic volume move: the box the
  // system was constructed with. Only the deviatoric part of the imposed pressure tensor refers to it
  // (see 'MC_Moves::anisotropicPressureWork'); a hydrostatic pressure tensor does not depend on it.
  SimulationBox referenceSimulationBox;
  /// Per component: whether this box holds the fractional molecule of the serial Gibbs CFCMC swaps of that
  /// component (the other box of the pair then holds a switched-off placeholder, 'lambda = 0'). Each component has
  /// its own entry: a transfer of the fractional molecule of one component leaves those of the others where they
  /// are. (One flag for the whole box made the fractional molecules of the other components follow, switched on
  /// in place at the position of a placeholder; that position is no coordinate of the state -- it is a copy of
  /// the other box's -- and the volume moves and the transfer then aimed at different distributions.) One for
  /// every component of a box that does not take part in a serial Gibbs CFCMC swap.
  std::vector<std::uint8_t> containsTheFractionalMoleculeOfComponent;
  /// Sets the entry of every component (see 'containsTheFractionalMoleculeOfComponent').
  void setContainsTheFractionalMolecules(bool value)
  {
    containsTheFractionalMoleculeOfComponent.assign(components.size(), value ? std::uint8_t{1} : std::uint8_t{0});
  }
  /// Whether this box holds the serial Gibbs CFCMC fractional molecule of 'componentId' (true without an entry).
  bool containsTheFractionalMolecule(std::size_t componentId) const
  {
    return componentId >= containsTheFractionalMoleculeOfComponent.size() ||
           containsTheFractionalMoleculeOfComponent[componentId] != 0;
  }

  // A contiguous list of adsorbate atoms per component for easy and fast looping
  // The atoms-order is defined as increasing per component and molecule.
  // Because the number of atoms is fixed per component it is easy to access the n-th molecule
  std::vector<Atom> atomData;
  // Cold per-atom molecular-dynamics fields (velocity, gradient), stored parallel to atomData with
  // identical length and indexing. Split out of Atom to keep Atom a single 64-byte cache line so the
  // energy inner loops touch only the bytes they need.
  std::vector<AtomDynamics> atomDynamics;
  // A persistent name for every atom of 'atomData', parallel to it, for clients that address atoms across the
  // insertions and deletions of a run. A tag never changes for the life of its atom: an insertion takes the lowest
  // free tags, or new ones above the highest in use; a deletion frees the tags; an exchange within the system and
  // a replica exchange move the tags with their atoms; an exchange with another system leaves them with the slot;
  // a new framework or a restart file without tags numbers the atoms afresh in storage order. The framework
  // atoms, never deleted, keep their tags for the whole run. Without deletions the tags are the storage indices.
  std::vector<std::uint32_t> atomTags;
  // The storage index of the atom holding each tag, 'noAtom' for a free tag; exactly as long as the highest tag
  // in use plus one, so it is bounded by the largest atom count the system has held.
  std::vector<std::uint32_t> atomIndexOfTag;
  /// A lower bound of the lowest free tag of 'atomIndexOfTag' (every slot below it is in use): the search of an
  /// insertion starts here instead of at zero. Not persisted; zero is always a valid bound.
  std::size_t lowestFreeTagBound{0};
  static constexpr std::uint32_t noAtom = std::numeric_limits<std::uint32_t>::max();
  std::vector<Molecule> moleculeData;
  // Rigid-body state of every rigid group of every semi-flexible molecule, in molecule order
  // (each molecule contributes 'component.numberOfRigidGroups()' consecutive entries). Empty when
  // no semi-flexible molecules are present. Maintained during molecular dynamics; derived from the
  // atom positions at the molecular-dynamics/hybrid-Monte-Carlo boundary via 'initializeGroupData'.
  std::vector<GroupState> groupData;
  // Whether 'groupData' is kept aligned with the molecules ('initializeGroupData' has made it). That was told by
  // the list not being empty, which it also is when the last semi-flexible molecule has left: the states of the
  // next one to come in were then not made, and the list stayed empty next to a molecule that needs them. It is
  // not stored: a system that is read back has it from the list it read.
  bool groupDataInUse{false};
  bool keepsGroupData() const { return groupDataInUse || !groupData.empty(); }
  // Rigid-body state of every Rigid framework group (separate from molecule groupData).
  std::vector<GroupState> frameworkGroupData;
  std::vector<double> electricPotential;
  std::vector<double3> electricField;
  std::vector<double3> electricFieldNew;

  /// The conserved (extended-system) energy after the last MD step.
  double conservedEnergy{};
  /// The reference of the drift report: the conserved energy at the start of the stage, shifted by the work
  /// of the polymer force ramps (see 'accountConservedEnergy'), so that the drift is the integration error only.
  double referenceEnergy{};
  /// Sum over the steps of the stage of the relative drift |E - E_ref| / E_ref ("Average drift" per step).
  double accumulatedDrift{};
  /// The work of the polymer force ramps in the stage: the change of the conserved energy over the steps in
  /// which a ramp is active, plus the jump of the potential at each topology change (the model's heat of
  /// reaction, removed by the thermostat). Excluded from the drift.
  double polymerRampWork{};
  /// The part of 'polymerRampWork' that is the jump of the potential at the topology changes themselves (the
  /// terms a reaction changes without a ramp: the non-bonded parameters of the retyped atoms).
  double polymerReactionJumps{};
  /// Whether a polymer ramp was active in the previous step (the step that ends a ramp still changes lambda).
  bool polymerRampWasActive{false};
  RunningEnergy rigidEnergies;
  RunningEnergy runningEnergies;

  /// Diagnostics for delayed decisions in this run segment. Reinitialized on
  /// production entry, including after a checkpoint. No Markov state is stored.
  struct MutualMCStatistics
  {
    std::size_t screens{}, solves{}, accepted{}, iterations{}, maximumIterations{};
    double maximumRelativeResidual{};
  } mutualMC{};

  double3x3 currentExcessPressureTensor;
  EnergyStatus currentEnergyStatus;

  std::size_t numberOfHybridMCSteps{10};
  /// The hybrid MC move integrates its trajectory with the spatial-decomposition force engine (the MD engine:
  /// cell lists, particle-mesh Ewald, threads) when the engine covers the system ('HybridMCUseForceEngine'); the
  /// acceptance uses the exact energies either way. The settings are those of the MD engine ('NumberOfThreads',
  /// 'VerletSkin', 'PPPMMeshSpacing', ...).
  bool hybridMCUseForceEngine{true};
  SpatialDecompositionSettings forceEngineSettings{};
  /// The engine kept between hybrid MC moves (type-erased: the engine module depends on this one). Not archived;
  /// shared between copies of a system, which the move detects and rebuilds.
  std::shared_ptr<void> hybridMCForceEngine{};

  /// The device the multiple-try CBMC moves (SwapMultiTrialCBMC, ReinsertionMultiTrialCBMC,
  /// GibbsSwapMultiTrialCBMC) grow their trial molecules on ('CBMCDevice' in the input; CPU: the host grower). A
  /// device grows rigid molecules in single precision as a proposal and the host re-evaluates the selected one in
  /// double (see cbmc_multi_trial_device); components it does not cover are grown on the host. Not archived.
  PairDevice cbmcDevice{PairDevice::CPU};

  std::vector<std::complex<double>> eik_xy{};
  std::vector<std::complex<double>> eik_x{};
  std::vector<std::complex<double>> eik_y{};
  std::vector<std::complex<double>> eik_z{};
  EwaldStructureFactor storedEik{};
  EwaldStructureFactor fixedFrameworkStoredEik{};
  // Fixed + mobile sources for host-only reciprocal polarization. Derived, rebuilt after a restart.
  EwaldStructureFactor mobileFrameworkFieldEik{};
  EwaldStructureFactor& frameworkFieldEik();
  EwaldStructureFactor* mobileFieldCache()
  {
    return framework && framework->hasMobileAtoms() && !forceField.useEwaldGuestPolarization
               ? &mobileFrameworkFieldEik : nullptr;
  }
  EwaldStructureFactor trialEik{};
  double CoulombicFourierEnergySingleIon{0.0};
  /// Net charge of the system as the Ewald net-charge correction sees it: the framework charge plus the
  /// Coulomb-scaled charge sum(scalingCoulomb * charge) of the molecule atoms (a fractional molecule counts with
  /// its scaled charge). Maintained incrementally by the molecule insertions and deletions and rebuilt from the
  /// atoms by 'computeTailCorrectionCounts' (every accepted scaling change calls it).
  double netCharge{0.0};
  double netChargeFramework{0.0};
  double netChargeAdsorbates{0.0};
  std::vector<double> netChargePerComponent;

  MCMoveProbabilities mc_moves_probabilities;
  MCMoveStatistics mc_moves_statistics;
  MCMoveCpuTime mc_moves_cputime;

  Reactions reactions;
  TransitionMatrix tmmc;

  /// Cross-links: inter-molecular bonds between the reactive sites of the components, with their
  /// bond types. Owned and mutated by the system (topology moves, renumbering on molecule deletion).
  CrossLinkTable crossLinks;

  /// Polymer bonds formed by the chain-growth polymerization of the 'Polymerization' driver (irreversible
  /// inter-molecular bonds with the full bonded topology of the product; see PolymerLinkTable).
  PolymerLinkTable polymerLinks;

  // property measurements
  PropertyEnergy averageEnergies;
  PropertyLoading averageLoadings;
  PropertyEnthalpy averageEnthalpiesOfAdsorption;
  PropertyPartialMolarProperties averagePartialMolarProperties;
  PropertyTemperature averageTemperature;
  PropertyTemperature averageTranslationalTemperature;
  PropertyTemperature averageRotationalTemperature;
  PropertyPressure averagePressure;
  PropertySimulationBox averageSimulationBox;
  std::optional<PropertyElasticConstantsFluctuation> propertyElasticConstantsFluctuation;
  std::size_t elasticConstantsSampleEvery{100};

  std::optional<SampleMovie> samplePDBMovie;

  std::optional<PropertyConventionalRadialDistributionFunction> propertyConventionalRadialDistributionFunction;
  std::optional<PropertyRadialDistributionFunction> propertyRadialDistributionFunction;
  std::optional<PropertyDensityGrid> propertyDensityGrid;
  std::optional<PropertyEnergyHistogram> averageEnergyHistogram;
  std::optional<PropertyNumberOfMoleculesHistogram> averageNumberOfMoleculesHistogram;
  std::optional<PropertyMoleculeProperties> propertyMoleculeProperties;
  std::optional<PropertyMoleculeShape> propertyMoleculeShape;
  std::optional<PropertyMoleculeBackbone> propertyMoleculeBackbone;
  std::optional<PropertyMeanSquaredDisplacement> propertyMSD;
  std::optional<PropertyVelocityAutoCorrelationFunction> propertyVACF;
  std::optional<PropertyEndToEndAutoCorrelationFunction> propertyEndToEndACF;
  /// Waiting times of the living radicals of a polymerization ('ComputeRadicalWaitingTimes'); the samples are
  /// added by the Polymerization driver at the reactions.
  std::optional<PropertyRadicalWaitingTimes> propertyRadicalWaitingTimes;
  /// Size and shape of the chains of a polymerization per chain length ('ComputePolymerChains'); sampled by the
  /// Polymerization driver.
  std::optional<PropertyPolymerChains> propertyPolymerChains;
  std::optional<WriteLammpsData> writeLammpsData;

  std::optional<PropertyNumberOfMoleculesEvolution> propertyNumberOfMoleculesEvolution;
  std::optional<PropertyVolumeEvolution> propertyVolumeEvolution;
  std::optional<PropertyConservedEnergyEvolution> propertyConservedEnergyEvolution;

  // Breakthrough settings
  std::size_t columnNumberOfGridPoints{100};
  double columnTotalPressure{1e5};
  double columnPressureGradient{0.0};
  double columnVoidFraction{0.4};
  double columnParticleDensity{1000};
  double columnEntranceVelocity{0.1};
  double columnLength{0.3};
  double columnTimeStep{0.0005};
  std::size_t columnNumberOfTimeSteps{0};
  bool columnAutoNumberOfTimeSteps{true};

  std::vector<std::optional<InterpolationEnergyGrid>> interpolationGrids;
  std::optional<InterpolationEnergyGrid> externalFieldInterpolationGrid;

  EnergyBiasSettings energyBiasSettings{};
  bool energyBiasInputSpecified{false};
  std::vector<std::optional<bool>> componentEnergyBiasEnabled{};
  std::vector<std::optional<EnergyBiasGrid>> energyBiasGrids{};
  std::vector<double3> energyBiasReferenceFrameworkPositions{};
  SimulationBox energyBiasReferenceBox{};
  std::size_t energyBiasFrameworkMovesSinceRebuild{0};
  std::size_t energyBiasRebuildCount{0};
  /// Set at the start of production: the maps then follow the host at every accepted move or not at all.
  bool energyBiasGridsFixed{false};
  /// Set by the drivers whose initialization and equilibration are not sampled and that fix the maps when production
  /// starts (MonteCarlo, MonteCarloTransitionMatrix). Elsewhere the maps never adapt to the visited host.
  bool energyBiasAdaptationAllowed{false};

  [[nodiscard]] bool hasCustomEnergyBiasConfig() const noexcept
  {
    if (!energyBiasSettings.isDefault()) return true;
    return std::ranges::any_of(componentEnergyBiasEnabled,
                               [](const std::optional<bool>& flag) { return flag.has_value(); });
  }

  [[nodiscard]] bool componentUsesEnergyBias(std::size_t componentId) const noexcept
  {
    if (componentId < componentEnergyBiasEnabled.size() && componentEnergyBiasEnabled[componentId].has_value())
    {
      return *componentEnergyBiasEnabled[componentId];
    }
    return energyBiasSettings.enabled;
  }

  [[nodiscard]] const EnergyBiasGrid* energyBiasGridForComponent(std::size_t componentId) const noexcept
  {
    if (componentId < energyBiasGrids.size() && energyBiasGrids[componentId].has_value() &&
        !energyBiasGrids[componentId]->empty())
    {
      return &(*energyBiasGrids[componentId]);
    }
    return nullptr;
  }

  // Fractional molecules per component are stored in Move::Types enum order, then integer molecules.
  // Regions: SwapCFCMC (GC) -> SwapCBCFCMC (pair) -> PairSwapCFCMC -> PairSwapCBCFCMC -> GroupSwapCFCMC ->
  //          GroupSwapCBCFCMC -> GibbsSwapCFCMC -> ReactionConventionalCFCMC -> ReactionCFCMC ->
  //          GibbsConventionalCFCMC
  [[nodiscard]] std::size_t indexOfGCFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfPairGCFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfPairSwapFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfPairSwapCBFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGroupSwapFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfParallelReactionFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfSerialReactionFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  /// The serial-reaction fractional molecules of a component that are present (the active side of each
  /// serial reaction); the Gibbs-conventional region starts after them.
  [[nodiscard]] std::size_t numberOfPresentSerialReactionFractionalMolecules(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGibbsConventionalFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept;
  [[nodiscard]] std::size_t indexOfGibbsFractionalMoleculesPerComponent_CFCMC(
      std::size_t selectedComponent) const noexcept
  {
    return indexOfGibbsConventionalFractionalMoleculesPerComponent_CFCMC(selectedComponent);
  }
  [[nodiscard]] std::size_t indexOfFractionalMoleculeForMove(Move::Types move, std::size_t selectedComponent,
                                                             std::size_t subIndex = 0) const noexcept;
  [[nodiscard]] std::size_t parallelReactionFractionalMoleculeIndex(std::size_t reactionId, std::size_t componentId,
                                                                    bool isProduct,
                                                                    std::size_t localIndex) const noexcept;
  [[nodiscard]] std::size_t serialReactionFractionalMoleculeIndex(std::size_t reactionId, std::size_t componentId,
                                                                  std::size_t localIndex) const noexcept;

  void addComponent(const Component&& component) noexcept(false);

  void createFrameworks();
  /// Marks the pseudo atoms of the framework atoms as framework types (and no others), which selects the cut-off of
  /// their pairs in ForceField::cutOffVDW: the shifts, switching constants and tail corrections then follow the
  /// cut-off at which the pairs with the framework are truncated. Refuses a type that is both in the framework and
  /// in a component when the framework and molecule cut-offs differ: one set of pair constants can not hold both.
  void assignFrameworkPseudoAtoms();
  void createInitialMolecules(const std::vector<std::vector<double3>>& initialPositions);

  /**
   * \brief Retargets this system in place to a different framework and simulation box.
   *
   * Reinitializes all framework-dependent state (framework atoms and per-atom dynamics/field buffers,
   * framework atom counts, net charges, flexible-framework degrees of freedom, pseudo-atom counts, Ewald
   * parameters, and the rigid reciprocal-space precompute) so an existing System can be reused for a new
   * framework and cell without going through the full constructor. This is the single-object equivalent of
   * the constructor's framework setup. Any guest-molecule atoms (the storage after the framework prefix) are
   * preserved; because their positions are expressed in the previous cell, callers that also change the box
   * (e.g. reduction to a primitive cell for phonon dispersion) should apply this to a framework-only system
   * or a copy so the retained conventional-cell system is not disturbed.
   *
   * \param newFramework New framework whose atoms and intramolecular potentials replace the current ones.
   * \param newSimulationBox Simulation box associated with \p newFramework.
   */
  void rebuildForFramework(const Framework& newFramework, const SimulationBox& newSimulationBox);

  void checkCartesianPositions();

  /**
   * \brief Starts the conserved-energy bookkeeping of an MD stage from 'runningEnergies'.
   *
   * Sets the drift reference and the current conserved energy, and clears the ramp-work sum.
   */
  void resetConservedEnergyBookkeeping();

  /**
   * \brief Conserved-energy bookkeeping after an MD step ('runningEnergies' holds the energies of the step).
   *
   * The change of the conserved energy over a step in which a polymer force ramp is active (or that ends one)
   * is the work of the time-dependent Hamiltonian, not integration error: it is added to 'polymerRampWork' and
   * to the drift reference, so that 'conservedEnergy - referenceEnergy' stays the integration drift across
   * the reactions. The integration error of the ramp steps themselves is attributed to the ramp work (a few
   * K per ramp against the 1e4-1e5 K a ramp injects). The relative drift of the step is accumulated for the
   * "Average drift".
   */
  void accountConservedEnergy();

  /**
   * \brief Accounts a jump of the conserved energy at a topology change (a reaction) as polymer ramp work.
   *
   * 'runningEnergies' holds the energies of the new topology; the jump against the previous value of
   * 'conservedEnergy' shifts the drift reference.
   */
  void accountTopologyChange();

  void precomputeTotalRigidEnergy() noexcept;
  /// Rebuilds the stored Ewald structure factors (and, with polarization, the stored electric field) from the
  /// current positions and box. Needed before an incremental Monte Carlo move that follows a phase that moved
  /// the atoms without maintaining them: the integrators fill 'trialEik' only.
  void refreshStoredEwaldStructureFactors();
  /// Whether a sphere of the given radius (the maximum pair or group distance) fits the box under the minimum
  /// image: 2 R <= the smallest perpendicular width. The pair and group moves place a partner in the sphere and
  /// count partners by minimum image; in a smaller box the two no longer describe the same set, in either
  /// direction, so the moves are not performed there (refused at the start, see 'checkPairAndGroupDistances').
  [[nodiscard]] bool pairSphereFitsBox(double radius) const noexcept
  {
    const double3 widths = simulationBox.perpendicularWidths();
    return 2.0 * radius <= std::min({widths.x, widths.y, widths.z});
  }
  /// The largest maximum pair or group distance among the components with a pair or group move (zero without).
  [[nodiscard]] double largestPairOrGroupDistance() const noexcept;
  /// Throws when a maximum pair or group distance of a component with such a move does not fit the box.
  void checkPairAndGroupDistances() const;
  /// Throws when the cell is narrower than twice a cut-off that the energies of the molecules take by minimum image:
  /// the molecule-molecule and framework-molecule van der Waals cut-offs and the Coulomb cut-off, unless automatic.
  /// The interactions of a framework with itself are not checked, they are listed over the periodic images in a
  /// narrow cell (a flexible framework minimized in a single unit cell); a system without components has no others.
  void checkMinimumImageCutOffs() const;
  /// The largest cut-off that the energies of the molecules take by minimum image in this system: a cut-off that is
  /// set automatically follows the box, the framework cut-off counts only with a framework and the Coulomb cut-off
  /// only with charges (their defaults are no demand on a bulk fluid or on an uncharged system). The cell of a
  /// barostat is held to it like the cell the run starts with.
  double minimumImageCutOff() const;
  /// Validates force-field, host, guest, and move invariants for PHAST mutual induction and PHAST-MBD.
  void validatePHASTConfiguration(bool requireMonteCarloMoves, std::string_view prefix = "[System]") const;

  /// Whether molecular dynamics conserves a total momentum that can be removed from the velocities (with its three
  /// degrees of freedom): more than one mobile entity, no lab-fixed framework atoms and no external field.
  [[nodiscard]] bool conservesCenterOfMassMomentum() const noexcept;

  /// Sets the degrees of freedom to those of the mobile framework atoms and of the molecules present, as the
  /// constructor and the insertions and deletions keep them, and passes them on to the thermostat when they
  /// changed. For a system read from a restart file: its components are rebuilt on reading and may count
  /// differently from the file (the distance constraints of FIXED bonds take degrees of freedom off that a file
  /// of before them still has in its totals).
  void reconcileDegreesOfFreedom();

  /// The atomic velocities read next to the positions of a restart file ('"Velocities"' of 'RestartFileName'), per
  /// component for the molecules read from that file, molecule after molecule [Angstrom/ps]. Molecular dynamics
  /// starts from them (see 'applyInitialVelocities'); empty for a component without them.
  std::vector<std::vector<double3>> initialVelocities{};

  /// Gives the molecules read from the restart file the velocities read with them, after the velocities of all
  /// molecules were drawn: molecules created next to them keep the drawn ones. The velocities are used once.
  /// Returns whether any velocity was set. The group data and the Cartesian positions must be current.
  bool applyInitialVelocities();

  /// Throws when molecular dynamics cannot hold the FIXED terms of a component as constraints (see
  /// 'Component::distanceConstraints'), or when constrained molecules meet something that needs the atomic virial,
  /// which leaves the constraint forces out: atomic barostat coupling, the stress-fluctuation elastic constants.
  void requireSupportedDynamicsConstraints() const;
  /// Throws when a component or a framework that is not rigid has a FIXED or RIGID term outside a fixed or rigid
  /// group. Such a term has no energy, gradient or Hessian and is held by nothing where every flexible atom moves
  /// freely: in the minimization, the normal modes, the elastic constants and the force constants of the phonons.
  void requireSupportedMinimizationConstraints() const;
  /// Throws for a system with an energy term that the analytic derivatives (gradient, Hessian, force constants) do
  /// not hold: an external field, or bonds between molecules (cross-links, polymer bonds). 'what' names the caller.
  void requireSupportedDerivativeTerms(std::string_view what) const;
  /// The framework part of 'requireSupportedDynamicsConstraints' (also the limits of a hybrid MC trajectory).
  void requireSupportedFrameworkDynamicsConstraints() const;
  /// Sets the translational centre-of-mass constraint of the system and its thermostat accordingly.
  void updateCenterOfMassConstraint() noexcept;
  void precomputeTotalGradients();
  /// Framework-molecule and molecule-molecule VDW tail corrections (energy and dU/dlambda) of the current
  /// configuration, evaluated from aggregated per-type counts (O(N)). The gradient routines do not include them.
  RunningEnergy computeTailCorrectionEnergies() const noexcept;

  /// Tail increment for a fractional move, optionally following a first change in the same trial.
  [[nodiscard]] RunningEnergy tailEnergyDifference(std::span<const Atom> added, std::span<const Atom> removed,
                                                   std::span<const Atom> priorAdded = {},
                                                   std::span<const Atom> priorRemoved = {}) const noexcept;
  /// The total energy of the configuration. With 'overlap' the pairs are tested as the moves of a single molecule
  /// test them (a molecule-molecule or framework-molecule van der Waals pair above the overlap criterion, an atom
  /// outside the confining geometry of an external field) and '*overlap' is set when one is found; the energy
  /// returned is then not a total (the kernels stop at the pair). '*overlap' is never cleared.
  RunningEnergy computeTotalEnergies(bool* overlap = nullptr, std::span<double> mbxEnergyTerms = {});
  RunningEnergy computeTotalEnergies(std::span<double> mbxEnergyTerms) { return computeTotalEnergies(nullptr, mbxEnergyTerms); }
  RunningEnergy computePolarizationEnergy();
  void computeTotalElectrostaticPotential();

  [[nodiscard]] const Framework* frameworkWithBondDipoles() const
  {
    return framework && !framework->bondDipoleDefinitions.empty() ? &*framework : nullptr;
  }
  /// Guest or mobile framework sources require the response of the live reciprocal field.
  [[nodiscard]] bool usesLivePolarization() const
  {
    return forceField.computePolarization && forceField.usesEwaldFourier() &&
           (forceField.useEwaldGuestPolarization || (framework && framework->hasMobileAtoms()));
  }
  [[nodiscard]] bool usesMeshFramework() const
  {
    return framework && (frameworkWithBondDipoles() || (forceField.computePolarization && forceField.usesEwaldFourier()));
  }
  [[nodiscard]] bool hasMobileMeshFramework() const
  {
    return usesMeshFramework() && framework->hasMobileAtoms();
  }
  [[nodiscard]] bool hasBondDipoles() const
  {
    return frameworkWithBondDipoles() ||
           std::ranges::any_of(components, [](const Component& c) { return !c.bondDipoles.empty(); });
  }
  void validateBondDipoles() const;
  // A staged move may use a background containing earlier trial molecules or excluding removed ones.
  // Single-molecule moves can gather the signed fields and neighbour delta in the energy traversal.
  RunningEnergy bondDipoleRealDifference(std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms,
                                         std::optional<std::span<const Atom>> background = std::nullopt,
                                         std::span<double3> newField = {}, std::span<double3> oldField = {},
                                         std::span<double3> neighborDelta = {}) const;

  /**
   * \brief Change of the cross-link energy when molecule 'selectedMolecule' of 'selectedComponent'
   *        takes the positions 'newAtoms' instead of its current positions 'oldAtoms'.
   *
   * Returns zero when the system has no cross-links or the molecule carries none, so coordinate
   * moves can add it unconditionally to their energy difference before the acceptance test.
   */
  RunningEnergy crossLinkEnergyDifference(std::size_t selectedComponent, std::size_t selectedMolecule,
                                          std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms) const;

  /// Whether the trial conformation 'trialAtoms' (the whole molecule, local atom order) of a cross-linked molecule
  /// stands above the overlap criterion with an atom of another molecule, the pairs its links exclude passed by.
  /// False for an unlinked molecule, whose moves test the wall in their pair sums.
  bool crossLinkedMoleculeOverlaps(std::size_t selectedComponent, std::size_t selectedMolecule,
                                   std::span<const Atom> trialAtoms) const;

  /// Cross-link energy of the current configuration (all links), in the given box.
  RunningEnergy computeCrossLinkEnergy(const SimulationBox& box, std::span<const Atom> moleculeAtoms) const;

  /// The atoms of the molecule that currently carry a cross-link (sorted, unique); empty when unlinked.
  std::vector<std::size_t> crossLinkedSiteAtoms(std::size_t selectedComponent, std::size_t selectedMolecule) const;

  /// The cross-links of the molecule as tethers for a CBMC regrowth (see CrossLinkTether); empty when
  /// unlinked. The tethers freeze the partner positions, so they are valid for one move only.
  std::vector<CrossLinkTether> crossLinkTethers(std::size_t selectedComponent, std::size_t selectedMolecule) const;

  /**
   * \brief The placed set of a CBMC regrowth of a cross-linked molecule: its linked sites plus the
   *        given fixed atoms (sorted, unique). The linked sites stay in place, so the links are kept
   *        and only the rest of the molecule is regrown ('CBMC::FirstBeadScheme::AlreadyPlaced').
   *
   * std::nullopt when nothing would be regrown (every atom is a linked site or fixed).
   */
  std::optional<std::vector<std::size_t>> crossLinkRegrowthPlacedSet(std::size_t selectedComponent,
                                                                     std::size_t selectedMolecule,
                                                                     std::span<const std::size_t> fixedAtoms = {}) const;
  void computeTotalElectricField();

  std::size_t randomFramework(RandomNumber& random)
  {
    return std::size_t(random.uniform() * static_cast<double>(numberOfFrameworks));
  }
  /// A component for the next Monte Carlo step, uniform over the components that have at least one move (a step
  /// spent on an immobile species, one without any move, would be a no-op). Uniform over all when none has a move.
  /// A driver can supply a component with its own moves outside the ordinary move table.
  std::size_t randomComponent(RandomNumber& random, std::optional<std::size_t> alwaysMovable = std::nullopt)
  {
    const auto hasMoves = [&](const Component& component)
    {
      return (alwaysMovable && &component == &components[*alwaysMovable]) ||
             std::ranges::any_of(component.mc_moves_probabilities.probabilities, [](double p) { return p > 0.0; });
    };
    const std::size_t numberOfMovable = static_cast<std::size_t>(std::ranges::count_if(components, hasMoves));
    if (numberOfMovable == 0) return std::size_t(random.uniform() * static_cast<double>(components.size()));
    std::size_t draw = std::size_t(random.uniform() * static_cast<double>(numberOfMovable));
    for (std::size_t i = 0; i != components.size(); ++i)
    {
      if (hasMoves(components[i]) && draw-- == 0) return i;
    }
    return components.size() - 1;
  }
  std::size_t numerOfAdsorbateComponents() { return components.size(); }
  /// The number of components of type Adsorbate (the cations are not counted).
  [[nodiscard]] std::size_t adsorbateComponentCount() const
  {
    std::size_t count = 0uz;
    for (const Component& component : components)
    {
      if (component.type == Component::Type::Adsorbate) ++count;
    }
    return count;
  }

  /// The change of the intramolecular Coulomb energy when molecules are rescaled in place (same positions, new
  /// Coulomb scaling: a CFCMC lambda change, a fractional molecule made whole or a whole one made fractional).
  /// For a flexible molecule the non-excluded intramolecular pairs carry the scaled exclusion kernel
  /// lambda_A lambda_B C q_A q_B K(r) (Potentials::intraMolecularCoulomb), which compensates the scaled pair the
  /// Ewald Fourier sum counts; the Fourier difference of such a move changes by the opposite amount, so a move
  /// that adds only that difference drifts in both terms. 'newAtoms' and 'oldAtoms' hold the same slots in the
  /// same order (several molecules are split by their molecule id); only a molecule whose positions are unchanged
  /// is rescaled in place and counted (a slot that receives another conformation, as in the Gibbs transfers, has
  /// its internal energies accounted by the move itself); zero for rigid molecules.
  /// The intramolecular Coulomb energy of 'atoms' at their own Coulomb scaling minus the intramolecular Coulomb
  /// energy the ideal-gas conformations of the conventional (non-CBMC) moves are Boltzmann samples of (see
  /// 'equilibratedIdealGasConformation'). A conformation drawn from exp(-beta U_ideal) and placed in the box with
  /// the kernel energy U_kernel(s) has this difference in the acceptance (and its inverse in the reverse deletion);
  /// the rest of its intramolecular energy cancels against the generation probability.
  ///
  /// With Ewald the kernel of a non-excluded pair is f C q_A q_B / r - s^2 C q_A q_B erf(alpha r)/r: the second term
  /// cancels the pair's share of the Fourier sum, which an isolated molecule does not have. The ideal-gas energy is
  /// therefore the bare f C q_A q_B / r, the kernel at zero scaling, and the difference is the compensation term
  /// itself, also for a whole molecule (s = 1). Referenced to the kernel at full coupling, the conformations were
  /// those of a molecule with alpha-dependent charges-in-a-background interactions: the acceptance was that of an
  /// ideal-gas partition function Z(alpha) instead of the molecule's own, a shift of the chemical potential that
  /// differs between two Gibbs boxes with different alpha.
  ///
  /// With the finite-cutoff methods (Wolf, damped shifted force, ...) the kernel at full coupling is the model's
  /// own energy of the isolated molecule (there is no Fourier sum that adds to it), and with the methods without
  /// corrections the kernel does not depend on the scaling: the reference is the kernel at full coupling.
  /// Zero without charges and for rigid molecules.
  ///
  /// The finite-cutoff methods give a molecule a second energy of its own, the self term of its charges and the
  /// completion of its excluded pairs ('isolatedChargeCorrectionEnergy'), which is there for a rigid molecule as
  /// for a flexible one. The box adds it with the Fourier difference of the move, at the scaling of the atoms; the
  /// isolated molecule has it at full coupling, and the conformations are drawn with it. So it is taken off here
  /// at full coupling: left in the acceptance, every insertion against a fugacity was favoured by its Boltzmann
  /// factor, and a rigid dipolar molecule in an empty box came to more than its ideal-gas density (water under
  /// the Wolf method by 4 per cent at 500 K with the default damping, and by the cube of the damping beyond).
  [[nodiscard]] double intraCoulombScalingEnergy(std::span<const Atom> atoms) const
  {
    if (!forceField.useCharge) return 0.0;
    const double referenceScaling = forceField.usesEwaldFourier() ? 0.0 : 1.0;
    return intraCoulombRescaleDifference(atoms, atoms, referenceScaling).potentialEnergy() -
           isolatedChargeCorrectionEnergy(atoms);
  }

  /// The energy a finite-cutoff charge method gives the molecules in 'atoms' in isolation, at full coupling: the
  /// self term of their charges and the completion of their excluded pairs
  /// ('Interactions::isolatedRealSpaceChargeCorrectionEnergy'). It belongs to the ideal-gas molecule the fugacity
  /// of an open ensemble refers to: the growth of the isolated molecule weighs it, the conformations of the
  /// conventional moves are drawn with it, and a rigid molecule has its Boltzmann factor for an ideal-gas
  /// Rosenbluth weight. Zero with the Ewald summation and without charges.
  [[nodiscard]] double isolatedChargeCorrectionEnergy(std::span<const Atom> atoms) const;

  /// The logarithm of the ideal-gas weight a finite-cutoff charge method gives a molecule of one conformation (a
  /// rigid or single-site component) in this box, -beta 'isolatedChargeCorrectionEnergy': what an insertion into
  /// the box divides by and a deletion multiplies by. Within one box it is the computed ideal-gas Rosenbluth
  /// weight of such a component; the Gibbs transfers leave the ideal-gas weights out because they cancel between
  /// the boxes, and this part does not cancel when the boxes have different Coulomb cut-offs (the default, an
  /// automatic cut-off, follows each box). Zero for a flexible molecule, with the Ewald summation and without
  /// charges.
  [[nodiscard]] double logIsolatedChargeWeightOfRigidComponent(std::size_t componentId) const;

  /// The free energy a finite-cutoff charge method gives a molecule of component 'componentId' in isolation when its
  /// charges are coupled, F(lambda = 1) - F(lambda = 0) of the molecule on its own. A lambda path couples it with
  /// the charges, and the ideal-gas molecule that an excess chemical potential refers to has it as well: it is what
  /// is taken off the free energy between the ends of a path and off the integral of dU/dlambda. For a molecule of
  /// one conformation it is the energy 'isolatedChargeCorrectionEnergy'; for a flexible one it is the average over
  /// its conformations that the preparation left in 'Component::isolatedChargeFreeEnergy'. Zero with the Ewald
  /// summation, without charges and with MBX.
  [[nodiscard]] double isolatedChargeFreeEnergy(std::size_t componentId) const;

  /// The intramolecular Coulomb kernel energy of a conformation of component 'componentId' at full coupling minus
  /// its ideal-gas (bare) intramolecular Coulomb energy: the Ewald compensation -C q_A q_B erf(alpha r)/r summed over
  /// the non-excluded pairs inside the cutoff. Zero unless the Fourier part of the Ewald sum is used.
  [[nodiscard]] double ewaldIntraCoulombCompensationEnergy(std::size_t componentId, std::span<const Atom> atoms) const
  {
    if (!forceField.useCharge || !forceField.usesEwaldFourier()) return 0.0;
    const auto& potentials = components[componentId].intraMolecularPotentials;
    return potentials.computeInternalIntraCoulombEnergies(forceField, simulationBox, atoms, 1.0).potentialEnergy() -
           potentials.computeInternalIntraCoulombEnergies(forceField, simulationBox, atoms, 0.0).potentialEnergy();
  }

  [[nodiscard]] RunningEnergy intraCoulombRescaleDifference(std::span<const Atom> newAtoms,
                                                            std::span<const Atom> oldAtoms,
                                                            std::optional<double> referenceScaling = std::nullopt) const
  {
    RunningEnergy difference{};
    if (!forceField.useCharge || newAtoms.size() != oldAtoms.size()) return difference;
    std::size_t begin = 0;
    while (begin < newAtoms.size())
    {
      std::size_t end = begin + 1;
      while (end < newAtoms.size() && newAtoms[end].moleculeId == newAtoms[begin].moleculeId) ++end;
      const std::size_t componentId = static_cast<std::size_t>(newAtoms[begin].componentId);
      bool inPlace = true;
      for (std::size_t a = begin; newAtoms.data() != oldAtoms.data() && a < end && inPlace; ++a)
      {
        const double3 d = newAtoms[a].position - oldAtoms[a].position;
        inPlace = d.x == 0.0 && d.y == 0.0 && d.z == 0.0;
      }
      if (inPlace && componentId < components.size())
      {
        const auto& potentials = components[componentId].intraMolecularPotentials;
        difference = difference +
                     potentials.computeInternalIntraCoulombEnergies(forceField, simulationBox,
                                                                    newAtoms.subspan(begin, end - begin)) -
                     potentials.computeInternalIntraCoulombEnergies(
                         forceField, simulationBox, oldAtoms.subspan(begin, end - begin), referenceScaling);
      }
      begin = end;
    }
    return difference;
  }

  /// The net charge the Monte Carlo moves hand to the Ewald energy difference for its net-charge correction:
  /// the whole system's, or under 'omitInterInteractions' the framework's alone (the correction is then the
  /// cross term of the moved charge with the framework, as in the full evaluations).
  [[nodiscard]] double ewaldMoveNetCharge() const
  {
    return forceField.omitInterInteractions ? netChargeFramework : netCharge;
  }

  /// The per-group charge of the dU/dlambda-tagged molecule atoms other than 'replaced', the atoms a move replaces
  /// (they are still in place): the 'netChargeDerivativeExternal' of the Ewald energy difference. A move that changes
  /// the net charge Q changes dU_Ion/dlambda_g = 2 u_Ion Q dQ/dlambda_g through the fractional molecules it leaves in
  /// the box as well; without them the running dU/dlambda drifted whenever an ion moved beside a fractional molecule.
  [[nodiscard]] std::array<double, maximumNumberOfDUDlambdaGroups> ewaldMoveChargeDerivative(
      std::span<const Atom> replaced) const
  {
    std::array<double, maximumNumberOfDUDlambdaGroups> derivative{};
    for (const Atom& atom : spanOfMoleculeAtoms())
    {
      if (atom.groupId != 0) derivative[atom.groupId - 1] += atom.charge;
    }
    for (const Atom& atom : replaced)
    {
      if (atom.groupId != 0) derivative[atom.groupId - 1] -= atom.charge;
    }
    return derivative;
  }

  /// The same for a sub-step of a chained move ('netChargeDerivativeExternal' of 'energyDifferenceEwaldFourier'):
  /// the dU/dlambda-group charges of the molecule atoms other than the molecules 'replaced' (system atoms, as they are
  /// now: the sub-step's own molecule, and those earlier sub-steps took out), plus those of the trial molecules
  /// 'added' by earlier sub-steps and not yet in the system. Every dU/dlambda-tagged charge outside the sub-step
  /// counts, the fractional molecules of other moves included: passing only the move's own partners (or nothing)
  /// drifted the running dU/dlambda of the net-charge correction whenever a sub-step changed the net charge.
  [[nodiscard]] std::array<double, maximumNumberOfDUDlambdaGroups> ewaldMoveChargeDerivative(
      std::span<const std::span<const Atom>> replaced, std::span<const std::span<const Atom>> added) const
  {
    std::array<double, maximumNumberOfDUDlambdaGroups> derivative = ewaldMoveChargeDerivative({});
    for (const std::span<const Atom>& atoms : replaced)
    {
      for (const Atom& atom : atoms)
      {
        if (atom.groupId != 0) derivative[atom.groupId - 1] -= atom.charge;
      }
    }
    for (const std::span<const Atom>& atoms : added)
    {
      for (const Atom& atom : atoms)
      {
        if (atom.groupId != 0) derivative[atom.groupId - 1] += atom.charge;
      }
    }
    return derivative;
  }

  // --- transition-matrix Monte Carlo (TMMC) ------------------------------------------------------
  // The macrostate is the molecule count of one component, the adsorbate. A cation beside it is a
  // component too, picked for its own moves, but the matrix is not of its count: its moves must neither
  // see the bias (a cation count outside the adsorbate's window would be refused as out of bound, and
  // biased by the adsorbate's ln Pi otherwise) nor write into the collection matrix.

  /// The component whose molecule count is the TMMC macrostate: the first adsorbate whose count changes
  /// (a swappable one), the first adsorbate when none does, and component 0 when there is no adsorbate. An
  /// adsorbate of a fixed number listed before the exchanged species (a co-adsorbed solvent, a template) is
  /// part of the environment like a cation: taken as the tracked component, the macrostate never moved and the
  /// samples carried the fugacity of a component that has none.
  [[nodiscard]] std::size_t tmmcComponent() const
  {
    std::optional<std::size_t> firstAdsorbate;
    for (std::size_t componentId = 0uz; componentId < components.size(); ++componentId)
    {
      if (components[componentId].type != Component::Type::Adsorbate) continue;
      if (components[componentId].swappable) return componentId;
      if (!firstAdsorbate.has_value()) firstAdsorbate = componentId;
    }
    return firstAdsorbate.value_or(0uz);
  }
  /// Whether the transition matrix biases and records the moves of 'componentId': TMMC is on and the
  /// component is the one whose count is the macrostate.
  [[nodiscard]] bool tmmcTracks(std::size_t componentId) const { return tmmc.doTMMC && componentId == tmmcComponent(); }
  /// The transition-matrix bias of a move of 'componentId' from 'oldN' to 'newN' molecules; 1 when the
  /// matrix does not track that component.
  [[nodiscard]] double tmmcBiasFactor(std::size_t componentId, std::size_t newN, std::size_t oldN)
  {
    return tmmcTracks(componentId) ? tmmc.biasFactor(newN, oldN) : 1.0;
  }
  /// Whether the transition matrix owns the GC lambda of 'componentId': on an (N, lambda) chain the lambda hops and
  /// the endpoint crossings of the tracked component are biased by the matrix and leave the bias factors of the
  /// histogram 'lambdaGC' out. A bias that is not applied is not one to reweight by (a 'LambdaBiasFileName' read
  /// in multiplied every sampled average by exp(-bias) all the same), and the histogram, flattened by the matrix
  /// with its own bias at zero, holds no excess chemical potential: ln Pi of the chain does.
  [[nodiscard]] bool tmmcOwnsGCLambda(std::size_t componentId) const
  {
    return tmmcTracks(componentId) && tmmc.lambdaChain();
  }
  /// Whether the integer swaps of 'componentId' (Swap, SwapCBMC, SwapMultiTrialCBMC, the pair and group
  /// swaps, and every Gibbs transfer: N -> N +/- 1 with the lambda of the chain unchanged) are steps of the
  /// transition matrix. On a plain N chain they are. On the (N, lambda) chain of SwapCFCMC/SwapCBCFCMC the
  /// only steps are the lambda hops (N, k) -> (N, k +/- 1) and the endpoint crossings (N, last) <-> (N+1, 0);
  /// an integer swap jumps (N, k) -> (N +/- 1, k), which the tridiagonal matrix cannot hold, so such a move
  /// is refused and not recorded (the input reader refuses the mix up front). The Gibbs CFCMC transfers are
  /// such jumps too: the direct ones turn the fractional molecule whole at its bin and make a molecule of the
  /// other box fractional at that same bin, and the conventional ones drive the Gibbs lambda, not the chain's.
  [[nodiscard]] bool tmmcTracksIntegerSwap(std::size_t componentId) const
  {
    return tmmcTracks(componentId) && !tmmc.lambdaChain();
  }
  /// The transition-matrix bias of an integer swap of 'componentId' from 'oldN' to 'newN' molecules: 1 when
  /// the matrix does not track that component, 0 (refused) on an (N, lambda) chain.
  [[nodiscard]] double tmmcIntegerSwapBiasFactor(std::size_t componentId, std::size_t newN, std::size_t oldN)
  {
    if (!tmmcTracks(componentId)) return 1.0;
    if (tmmc.lambdaChain()) return 0.0;
    return tmmc.biasFactor(newN, oldN);
  }
  /// The transition-matrix bias of a Gibbs transfer of one molecule of 'componentId' from 'losing' (which holds
  /// 'oldNLosing') into 'gaining' (which holds 'oldNGaining').
  ///
  /// In a two-box Gibbs ensemble N_A + N_B is conserved, so (N_A, N_B) is one macrostate coordinate. Both boxes
  /// record the same transfers in their own collection matrices, so each reconstructs the same distribution,
  /// Pi_A(N_A) = Pi_B(N_tot - N_A), and each bias is -ln of it. Multiplying the two biases squared the
  /// flattening factor and drove the walk to 1 / Pi (stable basins turned into barriers, and the product of two
  /// clamped exponentials overflowed). One box carries the bias: the tracking box, or of two tracking boxes the
  /// first in the driver's list of systems (the lower address; the systems live in one vector), so that a move
  /// and its reverse, called with the roles of the boxes exchanged, see the same bias function of the state. The
  /// other box contributes only its window bound. On an (N, lambda) chain a Gibbs transfer is refused (0).
  /// This is a rule for two boxes: among three, the pairs (0, 1) and (0, 2) take the bias of box 0 and the pair
  /// (1, 2) that of box 1, which is not the change of one function of the state (around the cycle 1 -> 0, 2 -> 1,
  /// 0 -> 2 the factors do not multiply to one). The input reader and the driver refuse TMMC with Gibbs transfers
  /// among more than two boxes (tmmcTracksGibbsTransfers).
  [[nodiscard]] static double gibbsTransferTMMCBiasFactor(System& gaining, System& losing, std::size_t componentId,
                                                          std::size_t oldNGaining, std::size_t oldNLosing)
  {
    const bool gainingTracks = gaining.tmmcTracks(componentId);
    const bool losingTracks = losing.tmmcTracks(componentId);
    if ((gainingTracks && gaining.tmmc.lambdaChain()) || (losingTracks && losing.tmmc.lambdaChain())) return 0.0;
    if (losingTracks && oldNLosing == 0uz) return 0.0;

    // The window bound of the box that does not carry the bias, with the rule of TransitionMatrix::biasFactor: a
    // step out of the window is refused, and a box that starts outside its window (a restart file) is let back in
    // by the steps toward it. Held to the new count alone, a box above its window refused the transfer that
    // brought it one molecule closer, while the window of the other box refused the reverse: neither box moved.
    auto windowFactor = [](const System& system, std::size_t newN, std::size_t oldN) -> double
    {
      if (!system.tmmc.rejectOutOfBound) return 1.0;
      const std::size_t lowest = system.tmmc.minMacrostate;
      const std::size_t highest = system.tmmc.maxMacrostate;
      if (oldN > highest) return newN < oldN ? 1.0 : 0.0;
      if (oldN < lowest) return newN > oldN ? 1.0 : 0.0;
      return (newN < lowest || newN > highest) ? 0.0 : 1.0;
    };
    const bool gainingIsReference = gainingTracks && (!losingTracks || &gaining < &losing);
    if (gainingIsReference)
    {
      return gaining.tmmc.biasFactor(oldNGaining + 1uz, oldNGaining) *
             (losingTracks ? windowFactor(losing, oldNLosing - 1uz, oldNLosing) : 1.0);
    }
    if (losingTracks)
    {
      return losing.tmmc.biasFactor(oldNLosing - 1uz, oldNLosing) *
             (gainingTracks ? windowFactor(gaining, oldNGaining + 1uz, oldNGaining) : 1.0);
    }
    return 1.0;
  }
  /// Whether this system makes Gibbs transfers of the component its transition matrix tracks (the transfers
  /// gibbsTransferTMMCBiasFactor biases), which only two boxes can share.
  [[nodiscard]] bool tmmcTracksGibbsTransfers() const
  {
    if (!tmmc.doTMMC || components.empty()) return false;
    const Component& tracked = components[tmmcComponent()];
    return std::ranges::any_of(std::array{Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapMultiTrialCBMC},
                               [&](Move::Types move)
                               { return tracked.mc_moves_probabilities.getProbability(move) != 0.0; });
  }
  /// The change of the molecule count of 'componentId' by one group insertion of the group of
  /// 'centralComponent' (the central molecule and its satellites; a group deletion removes the same).
  [[nodiscard]] std::size_t groupMoleculeCountChange(std::size_t centralComponent, std::size_t componentId) const
  {
    std::size_t change = (centralComponent == componentId) ? 1uz : 0uz;
    for (std::size_t satelliteComponent : components[centralComponent].groupComponentIds)
    {
      if (satelliteComponent == componentId) ++change;
    }
    return change;
  }
  /// Whether a group swap of 'centralComponent' fits the one-dimensional nearest-neighbour transition
  /// matrix of the tracked component 'trackedComponent': the group changes the tracked count by one (its
  /// central molecule, or a single satellite: the move is then the N -> N +/- 1 step of the matrix, recorded
  /// on the tracked member, see groupSwapTMMCMember), or not at all. A group with more tracked molecules moves
  /// the macrostate by more than one. A single tracked satellite of an untracked central molecule was refused
  /// too (a cation driving a 1:1 group with the adsorbate, where the pair swap of the same two is accepted),
  /// with an error that called a change of one incompatible with N -> N +/- 1.
  [[nodiscard]] bool groupSwapFitsTMMC(std::size_t centralComponent, std::size_t trackedComponent) const
  {
    return groupMoleculeCountChange(centralComponent, trackedComponent) <= 1uz;
  }
  /// The component whose count is the macrostate a group swap of 'centralComponent' steps: the tracked
  /// component when the group holds exactly one molecule of it; empty when TMMC is off or the group holds none.
  [[nodiscard]] std::optional<std::size_t> groupSwapTMMCMember(std::size_t centralComponent) const
  {
    if (!tmmc.doTMMC || centralComponent >= components.size()) return std::nullopt;
    const std::size_t tracked = tmmcComponent();
    if (groupMoleculeCountChange(centralComponent, tracked) == 1uz) return tracked;
    return std::nullopt;
  }
  /// The same for the tracked component of this system; true when TMMC is off.
  [[nodiscard]] bool groupSwapFitsTMMC(std::size_t centralComponent) const
  {
    return !tmmc.doTMMC || groupSwapFitsTMMC(centralComponent, tmmcComponent());
  }
  /// The member of the pair driven by 'drivingComponent' whose count is the TMMC macrostate: the driving component
  /// itself or its partner; empty when TMMC is off, when the component does not drive a pair (the lower index of
  /// the two does), or when neither member is the tracked component. A pair swap changes the count of both
  /// members by one, so it is the ordinary N -> N +/- 1 step of the matrix whichever member is tracked. Only the
  /// driving component was looked at: an adsorbate paired with a cation listed before it (the cation then drives)
  /// could not be swapped under TMMC at all, the pair swap being refused on the cation and inert on the adsorbate.
  [[nodiscard]] std::optional<std::size_t> pairSwapTMMCMember(std::size_t drivingComponent) const
  {
    if (!tmmc.doTMMC || drivingComponent >= components.size()) return std::nullopt;
    const std::optional<std::size_t>& partner = components[drivingComponent].pairComponentId;
    if (!partner.has_value() || partner.value() >= components.size() || drivingComponent >= partner.value())
    {
      return std::nullopt;
    }
    const std::size_t tracked = tmmcComponent();
    if (drivingComponent == tracked || partner.value() == tracked) return tracked;
    return std::nullopt;
  }
  /// Whether a CFCMC pair or group swap of 'componentId' walking the histogram 'lambda' is a step of the
  /// matrix: only on a plain N chain with a single bin, where the swap is a direct crossing. With more bins the
  /// walk moves inside one macrostate of the N chain, biased by the histogram's own Wang-Landau factors, which
  /// the matrix cannot see, and the acceptance of the endpoint crossing would stand in for the whole
  /// N -> N +/- 1 transition: refused and not recorded (the input reader refuses the mix up front). True when
  /// the matrix does not track the component.
  /// On an (N, lambda) chain such a swap is an integer jump (N, k) -> (N +/- 1, k), which that matrix cannot hold.
  /// (A histogram without bins, as a default-constructed one, is no single bin: it has no bias to read.)
  [[nodiscard]] bool cfcmcSwapFitsTMMC(std::size_t componentId, const PropertyLambdaProbabilityHistogram& lambda) const
  {
    return !tmmcTracks(componentId) || (lambda.numberOfSamplePoints == 1uz && !tmmc.lambdaChain());
  }
  /// Whether the serial Gibbs CFCMC swaps (GibbsSwapCFCMC, GibbsSwapCBCFCMC) of 'componentId' fit the matrix: only
  /// when it does not track the component. One fractional molecule is shared by the two boxes, and the box that
  /// holds it, chi, is a coordinate of the walk: a molecule enters a box only while that box holds the fractional
  /// molecule and leaves it only while the other does. A row of the collection matrix therefore estimates
  /// p(chi | N) times the acceptance, and the walk over chi is flattened by the Wang-Landau factors of the two
  /// lambda histograms, at a single bin as well (there they are the two weights of chi). The physical p(chi | N)
  /// carries the ratio of the box volumes, which the flattened one loses: ln Pi(N) came out without it.
  [[nodiscard]] bool serialGibbsCFCMCFitsTMMC(std::size_t componentId) const { return !tmmcTracks(componentId); }
  std::size_t randomMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent);
  std::size_t randomIntegerMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent);
  /// A random fractional molecule of the component (they come before the integer molecules); there must be one.
  std::size_t randomFractionalMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent);

  std::size_t globalIndexOfComponentAndMolecule(std::size_t selectedComponent, std::size_t selectedMolecule);

  std::size_t indexOfFirstMolecule(std::size_t selectedComponent);
  std::vector<Atom>::iterator iteratorForMolecule(std::size_t selectedComponent, std::size_t selectedMolecule);
  std::vector<double3>::iterator iteratorForElectricField(std::size_t selectedComponent, std::size_t selectedMolecule);
  std::vector<Molecule>::iterator indexForMolecule(std::size_t selectedComponent, std::size_t selectedMolecule);
  std::size_t moleculeIndexOfComponent(std::size_t selectedComponent, std::size_t selectedMolecule);
  std::span<Atom> spanOfMolecule(std::size_t selectedComponent, std::size_t selectedMolecule);
  const std::span<const Atom> spanOfMolecule(std::size_t selectedComponent, std::size_t selectedMolecule) const;
  const std::span<const Atom> spanOfIntegerAtomsOfComponent(std::size_t selectedComponent) const;
  std::span<const Atom> spanOfFrameworkAtoms() const;
  std::span<Atom> spanOfFrameworkAtoms();
  std::span<const Atom> spanOfRigidFrameworkAtoms() const;
  std::span<const Atom> spanOfFlexibleAtoms() const;
  std::span<const Atom> spanOfMoleculeAtoms() const;
  std::span<Atom> spanOfMoleculeAtoms();

  /**
   * \brief The CBMC growth context of this system: its environment (force field, box, framework,
   * grids, all molecule atoms as background, beta) with the cut-offs of 'mode'.
   *
   * The default 'Growth' mode makes the dual cut-off decision (inner cut-off when the force field
   * enables the scheme, full cut-offs otherwise); the CBMC entry points correct their results to the
   * full cut-offs themselves whenever the context grew at the inner cut-off. The inter-molecular
   * background is queried through 'cellList()' (built on demand) and the framework through
   * 'frameworkCellList()'.
   */
  CBMC::GrowContext makeGrowContext(CBMC::CutOffMode mode = CBMC::CutOffMode::Growth) const;
  CBMC::GrowContext makeAcceptedGuestGrowContext() const;

  /**
   * \brief The CBMC growth context of this system grown against 'background' instead of its own
   * molecule atoms (e.g. the molecule atoms with a pair removed, or with already grown group
   * members appended).
   *
   * Equivalent to 'makeGrowContext(mode).withMoleculeAtoms(background)' but does not touch
   * 'cellList()': the molecule cell list describes 'spanOfMoleculeAtoms()' only, so a context over
   * another background falls back to the brute-force loop anyway and building (or rebuilding) the
   * list for it would be wasted work. The framework cell list is kept since the framework is the same.
   */
  CBMC::GrowContext makeGrowContext(std::span<const Atom> background,
                                    CBMC::CutOffMode mode = CBMC::CutOffMode::Growth) const;

  /**
   * \brief Persistent cell list over 'spanOfMoleculeAtoms()' for the Monte Carlo energy differences.
   *
   * A cache, hence mutable and not archived: 'cellList()' returns it current (rebuilt when the atom
   * array, box or cut-off changed, or after 'invalidateCellList'). Accepted single-molecule moves apply
   * their new positions with 'cellListAtomsMoved'; moves that change positions in any other way are
   * followed by 'invalidateCellList' (see 'MC_Moves::maintainsCellList'), as are molecule insertions
   * and deletions ('updateMoleculeAtomInformation'). The list is disabled (and the queries use their
   * brute-force loops) when the box holds fewer than four cells of the cut-off in every direction.
   */
  mutable MCCellList moleculeCellList;
  // Component topology only. Geometry and scaling come from the live atoms, including fractional trials.
  struct DipoleIndex
  {
    std::vector<std::size_t> offsets;
    std::vector<Component::BondDipole> bonds;
    std::span<const Component::BondDipole> startingAt(std::size_t atom) const
    {
      if (bonds.empty()) return {};
      return std::span(bonds).subspan(offsets[atom], offsets[atom + 1] - offsets[atom]);
    }
  };
  mutable std::vector<DipoleIndex> dipoleIndices;
  // Upper bound since the last cell-list build, including any subsequently stretched bonds.
  mutable double maxDipoleBondLengthSquared{};
  void extendDipoleBondBound(std::span<const Atom> changedAtoms) const;
  [[nodiscard]] const MCCellList &cellList() const;
  /// The cell list rebuilt from the current positions (for full recomputations that must not trust the
  /// incremental maintenance); O(N).
  [[nodiscard]] const MCCellList &rebuiltCellList() const;
  [[nodiscard]] double cellListCutOff() const;
  void invalidateCellList() const { moleculeCellList.invalidate(); }
  /// 'movedAtoms' must be a sub-span of 'spanOfMoleculeAtoms()' whose positions were just updated.
  void cellListAtomsMoved(std::span<const Atom> movedAtoms) const;
  /// Rebuilds a reference list and compares it with the maintained one (consistency check).
  [[nodiscard]] bool verifyCellList() const;

  /**
   * \brief Cell list over 'spanOfFrameworkAtoms()' for the framework-molecule energies of trial positions
   * (the Monte Carlo moves and the CBMC grows without interpolation grids).
   *
   * A cache like 'moleculeCellList': 'frameworkCellList()' returns it current for the framework atoms, the
   * box and the framework cut-off ('frameworkCellListCutOff'). The framework atoms never move in a Monte Carlo
   * simulation with a rigid framework, so the list is built once (and again after a box change); for a
   * framework with mobile atoms it is kept disabled (the queries then gather by a pass over the framework
   * atoms, which reads the current positions).
   */
  mutable MCCellList frameworkMCCellList;
  [[nodiscard]] const MCCellList& frameworkCellList() const;
  [[nodiscard]] double frameworkCellListCutOff() const;
  void invalidateFrameworkCellList() const { frameworkMCCellList.invalidate(); }

  /**
   * \brief Solute tempering (replica exchange with solute scaling, REST2).
   *
   * The Hamiltonian of one component (the 'solute') is scaled: its intramolecular energy and the
   * pair interactions among its atoms by lambda, its interactions with everything else by
   * sqrt(lambda), realized through the pair parameters of its pseudo-atom types, which therefore
   * must not be shared with any other component or the framework, and its partial charges (scaled
   * by sqrt(lambda)). lambda = T / T_effective: the solute samples as if at a higher temperature
   * while the solvent stays at the system temperature, and the exchange acceptance between replicas
   * depends on the solute-involving energies only (see MC_Moves::ParallelTemperingLogAcceptance).
   */
  std::optional<std::size_t> soluteTemperingComponent{};
  double soluteTemperingLambda{1.0};

  /// The pseudo-atom types used by 'componentId' (one flag per pseudo-atom of the force field).
  [[nodiscard]] std::vector<bool> pseudoAtomTypesOfComponent(std::size_t componentId) const;

  /**
   * \brief Scales the Hamiltonian of 'componentId' by 'lambda' (see 'soluteTemperingComponent').
   *
   * Applies the scaling to the force field, the component definition and the charges of the present
   * molecules, and recomputes the derived state (Ewald structure factors, running energies). Throws
   * when the component shares a pseudo-atom type with another component or the framework. Cumulative:
   * the stored lambda is multiplied, so this is normally called once on a freshly constructed system.
   */
  void scaleSoluteHamiltonian(std::size_t componentId, double lambda);

  /// Multiplies the partial charges of the solute molecules present in the system by 'factor' and
  /// updates the per-component net charges (used after a configuration exchange between replicas
  /// with different lambda: the atoms travel, the Hamiltonian stays).
  void rescaleSoluteCharges(double factor);

  /**
   * \brief Takes over the interpolation grids of 'reference' (a replica of the same system), scaled to the
   * Hamiltonian of this system.
   *
   * The replicas of a parallel-tempering run share the framework and external-field grids, which are computed
   * once. The framework Van der Waals grid of a pseudo-atom type tabulates the framework interaction with the
   * force field it was built with; under solute tempering the solute's framework interaction is scaled by
   * sqrt(lambda), so the solute-type grids of a replica with a different lambda are the reference grids times
   * sqrt(lambda / lambda_reference). The Coulomb grid is per unit charge and the solute charges carry their own
   * scaling, so it is shared as is. The running energies are not recomputed.
   */
  void copyInterpolationGridsFrom(const System& reference);
  // Whether the grids of 'reference' tabulate the framework interaction of this system as well. They do not when
  // a Van der Waals potential depends on the temperature (Feynman-Hibbs) and the two are at different
  // temperatures: such a replica builds its own grids (createFrameworkInterpolationGrids).
  bool canShareInterpolationGridsWith(const System& reference) const;
  // The grids of a replica: copied from the reference when they can be shared, and its own otherwise.
  void shareOrCreateInterpolationGrids(const System& reference, std::ostream& stream);

  /**
   * \brief Recomputes everything derived from the configuration after the atoms/molecules were
   * replaced wholesale (configuration exchange between replicas, restart): Ewald parameters and
   * structure factors, running energies, loadings, per-molecule bookkeeping, pseudo-atom and
   * tail-correction counts, net charge.
   */
  void rebuildConfigurationDerivedState();

  /**
   * \brief The growth context of an isolated molecule: no framework, no interpolation grids, no
   * external field, and no background molecules, evaluated at the full cut-offs and always grown with
   * configurational bias.
   *
   * For the ideal-gas grows (the conformation reservoirs and the recoil-growth reference
   * conformations): the external energies are identically zero, only the intramolecular terms act.
   * Configurational bias is forced because these conformations seed recoil growth's own reference
   * and Widom sampling, which must not depend on the production chain scheme.
   */
  CBMC::GrowContext makeIdealGasGrowContext() const;

  std::span<const AtomDynamics> spanOfFrameworkDynamics() const;
  std::span<AtomDynamics> spanOfFrameworkDynamics();
  std::span<const AtomDynamics> spanOfMoleculeDynamics() const;
  std::span<AtomDynamics> spanOfMoleculeDynamics();

  /// Rebuilds 'groupData' from the current molecule atom positions: one rigid-body state per rigid
  /// fragment of every semi-flexible molecule, recovered exactly via 'Component::deriveFragmentState'.
  void initializeGroupData();
  void initializeFrameworkGroupData();
  std::span<GroupState> spanOfGroupData();
  std::span<const GroupState> spanOfGroupData() const;
  /// The index in 'groupData' of the first rigid-fragment state of molecule 'moleculeId' of component 'componentId'.
  std::size_t groupDataOffsetOfMolecule(std::size_t componentId, std::size_t moleculeId) const;
  /// Keeps 'groupData' (when in use) aligned with the molecules as they are inserted, deleted, moved and exchanged:
  /// the rigid-fragment states of an inserted molecule are derived from its atoms (as 'initializeGroupData' derives
  /// a fresh state), those of a deleted one are removed. A misaligned 'groupData' was read past its end by the kinetic
  /// energies, and grafted the momenta of one molecule onto another.
  void groupDataMoleculeInserted(std::size_t selectedComponent, std::size_t moleculeIndex);
  void groupDataMoleculeDeleted(std::size_t selectedComponent, std::size_t moleculeIndex);
  std::span<GroupState> spanOfFrameworkGroupData();
  std::span<const GroupState> spanOfFrameworkGroupData() const;
  std::span<double> spanOfMoleculeElectrostaticPotential();
  std::span<double3> spanOfMoleculeElectricField();
  std::span<const double3> spanOfMoleculeElectricField() const;
  std::span<double3> spanOfMoleculeElectricFieldNew();
  std::span<double3> spanElectricFieldNew(std::size_t selectedComponent, std::size_t selectedMolecule);
  const std::span<const double3> spanElectricFieldNew(std::size_t selectedComponent,
                                                      std::size_t selectedMolecule) const;
  std::span<double3> spanElectricFieldOld(std::size_t selectedComponent, std::size_t selectedMolecule);
  const std::span<const double3> spanElectricFieldOld(std::size_t selectedComponent,
                                                      std::size_t selectedMolecule) const;

  /// Makes the framework and external-field interpolation grids carry gradients (tricubic instead of the default
  /// polynomial scheme, whose gradient is zero) when a move that integrates or drifts along the forces is on: the
  /// hybrid MC/MD move and the smart Monte Carlo moves. Called by every Monte Carlo driver before it builds the
  /// grids: the drivers that did not left those moves without the forces of the framework.
  void upgradeInterpolationSchemeForGradientMoves()
  {
    bool usesGradientMove = mc_moves_probabilities.getProbability(Move::Types::HybridMC) > 0.0 ||
                            mc_moves_probabilities.getProbability(Move::Types::TranslationSmartMCAll) > 0.0 ||
                            mc_moves_probabilities.getProbability(Move::Types::RotationSmartMCAll) > 0.0;
    for (const Component& component : components)
    {
      usesGradientMove |= component.mc_moves_probabilities.getProbability(Move::Types::TranslationSmartMC) > 0.0 ||
                          component.mc_moves_probabilities.getProbability(Move::Types::RotationSmartMC) > 0.0 ||
                          component.mc_moves_probabilities.getProbability(Move::Types::TranslationRotationSmartMC) > 0.0;
    }
    // the force-based RDF takes the framework forces from the grids as well (precomputeTotalGradients): with the
    // polynomial scheme they were zero for every gridded pseudo-atom
    usesGradientMove |= propertyRadialDistributionFunction.has_value();
    if (usesGradientMove &&
        forceField.settings.interpolationScheme == ForceFieldSettings::InterpolationScheme::Polynomial)
    {
      forceField.settings.interpolationScheme = ForceFieldSettings::InterpolationScheme::Tricubic;
    }
  }

  /// Why the molecular dynamics of this system can not integrate its molecules (nullopt when it can): an atom
  /// without mass outside a rigid group. Inside a rigid group the force on such a site (the charge site of a
  /// four-site water) goes to the centre of mass and the torque of the group. On its own it takes no kick, and
  /// with an inverse mass of zero the distance constraints leave it where it is: it stays fixed in space while the
  /// atoms bound to it are held at their distance from that point, its force is dropped, and its three degrees of
  /// freedom still count for the temperature.
  ///
  /// The same holds for a body without any mass: a rigid molecule or a rigid group of massless sites only (its
  /// velocity is drawn with, and kicked by, a division by its mass, and the infinite velocity spreads to every
  /// pressure and energy of the system), and a mobile framework site without mass (never kicked, while counted with
  /// three degrees of freedom).
  std::optional<std::string> masslessFlexibleSiteReason() const
  {
    for (std::size_t componentId = 0; componentId != components.size(); ++componentId)
    {
      const Component& component = components[componentId];
      if (component.rigid)
      {
        // (a massless probe that is defined but never present, as for Widom insertions, is not integrated)
        const bool present = (componentId < numberOfMoleculesPerComponent.size() &&
                              numberOfMoleculesPerComponent[componentId] > 0) ||
                             component.swappable;
        if (present && !(component.totalMass > 0.0))
        {
          return std::format("the rigid molecules of component '{}', which have no mass", component.name);
        }
        continue;
      }
      for (const auto& fragment : component.fragmentGraph.fragments)
      {
        if (fragment.isRigidBody() && !(fragment.mass > 0.0))
        {
          return std::format("a rigid group of component '{}', the atoms of which have no mass (put them in a "
                             "rigid group with the atoms that carry them)",
                             component.name);
        }
      }
      for (std::size_t i = 0; i < component.atoms.size(); ++i)
      {
        if (component.rigidFragmentContaining(i).has_value()) continue;
        if (!(component.atomMass(i, component.atoms[i]) > 0.0))
        {
          return std::format(
              "atom {} of component '{}', which has no mass and is not part of a rigid group (put it in a rigid "
              "group with the atoms that carry it, 'RigidBodies', or make the molecule rigid)",
              i, component.name);
        }
      }
    }
    if (framework.has_value() && framework->hasMobileAtoms())
    {
      for (const FrameworkGroup& group : framework->groups)
      {
        if (group.isRigidBody() && !(group.mass > 0.0))
        {
          return std::format("a rigid group of framework '{}', the atoms of which have no mass", framework->name);
        }
      }
      const std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
      for (std::size_t i = 0; i < frameworkAtoms.size(); ++i)
      {
        if (!framework->isFlexibleAtom(i)) continue;
        if (!(forceField.pseudoAtoms[static_cast<std::size_t>(frameworkAtoms[i].type)].mass > 0.0))
        {
          return std::format("atom {} of framework '{}', which is mobile and has no mass (fix it, or put it in a "
                             "rigid group with the atoms that carry it)",
                             i, framework->name);
        }
      }
    }
    return std::nullopt;
  }

  /// Why the time-correlation properties of this system (MSD, VACF, end-to-end ACF) can not be sampled with its
  /// Monte Carlo moves (nullopt when they can). They follow each molecule of a continuous trajectory by its index
  /// within its component: an identity change or a reaction moves a molecule from one component to another, an
  /// insertion or deletion renumbers the molecules, a CFCMC swap exchanges the fractional molecule with an integer
  /// one, and a double bridging exchanges the chain ends of two molecules. With 'movesDuringSampling' (the Monte
  /// Carlo drivers, whose moves are the trajectory) the MSD also refuses the moves that place a molecule at a random
  /// position (a random translation, a reinsertion): its unwrapped trajectory jumps.
  std::optional<std::string> timeCorrelationUnsupportedReason(bool movesDuringSampling) const
  {
    const bool timeCorrelation =
        propertyMSD.has_value() || propertyVACF.has_value() || propertyEndToEndACF.has_value();
    if (!timeCorrelation) return std::nullopt;
    static constexpr std::array componentMoves{
        Move::Types::IdentityChangeCBMC, Move::Types::IdentitySwitchCBMC, Move::Types::GibbsIdentityChangeCBMC,
        Move::Types::FractionalIdentityExchange,
        Move::Types::Swap, Move::Types::SwapCBMC, Move::Types::SwapMultiTrialCBMC, Move::Types::SwapCFCMC,
        Move::Types::SwapCBCFCMC, Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapMultiTrialCBMC,
        Move::Types::GibbsSwapCFCMC, Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsConventionalCFCMC,
        Move::Types::GibbsConventionalCBCFCMC, Move::Types::PairSwap, Move::Types::PairSwapCBMC,
        Move::Types::PairSwapCFCMC, Move::Types::PairSwapCBCFCMC, Move::Types::GroupSwap, Move::Types::GroupSwapCBMC,
        Move::Types::GroupSwapCFCMC, Move::Types::GroupSwapCBCFCMC, Move::Types::DoubleBridging};
    static constexpr std::array teleportingMoves{Move::Types::RandomTranslation, Move::Types::ReinsertionCBMC,
                                                 Move::Types::ReinsertionMultiTrialCBMC,
                                                 Move::Types::FractionalReinsertionCBMC};
    for (const Component& component : components)
    {
      if (std::ranges::any_of(componentMoves, [&](Move::Types move)
                              { return component.mc_moves_probabilities.getProbability(move) > 0.0; }))
      {
        return std::format(
            "MSD, VACF and end-to-end ACF are not supported with insertion, deletion, swap, identity-change or "
            "double-bridging moves (component '{}'): they track molecules by their index within a component",
            component.name);
      }
      if (movesDuringSampling && propertyMSD.has_value() &&
          std::ranges::any_of(teleportingMoves, [&](Move::Types move)
                              { return component.mc_moves_probabilities.getProbability(move) > 0.0; }))
      {
        return std::format(
            "the Monte Carlo MSD is not supported with random-translation or reinsertion moves (component '{}'): "
            "they place a molecule at a random position, a jump of the trajectory it samples",
            component.name);
      }
    }
    // A fractional molecule is counted in its component and so followed as one of its molecules, which it is
    // not: uncoupled it moves through the others (ballistically in molecular dynamics), and the trajectory around
    // it is that of a biased, partially coupled system (a pinned lambda, the Widom CFCMC moves).
    for (std::size_t i = 0; i < components.size(); ++i)
    {
      if (i < numberOfFractionalMoleculesPerComponent.size() && numberOfFractionalMoleculesPerComponent[i] > 0)
      {
        return std::format(
            "MSD, VACF and end-to-end ACF are not supported with fractional molecules (component '{}'): the "
            "fractional molecule would be followed as a molecule of the ensemble",
            components[i].name);
      }
    }
    static constexpr std::array reactionMoves{Move::Types::ReactionCBMC, Move::Types::ReactionConventionalCFCMC,
                                              Move::Types::ReactionConventionalCBCFCMC, Move::Types::ReactionCFCMC,
                                              Move::Types::ReactionCBCFCMC};
    if (std::ranges::any_of(reactionMoves,
                            [&](Move::Types move) { return mc_moves_probabilities.getProbability(move) > 0.0; }))
    {
      return "MSD, VACF and end-to-end ACF are not supported with reaction moves: they track molecules by their "
             "index within a component";
    }
    if (const std::optional<std::string> reason = timeCorrelationReplicaExchangeReason(
            mc_moves_probabilities.getProbability(Move::Types::ParallelTempering) > 0.0))
    {
      return reason;
    }
    return std::nullopt;
  }

  /// Why the time-correlation properties can not be sampled when the configurations of the systems are exchanged
  /// (nullopt when they can): the properties stay with the system, a state point, while the trajectory they follow
  /// leaves for another one. An exchange is a jump of every position (and, in molecular dynamics, a rescaling of
  /// every velocity) in the middle of the open correlation windows, and what is written as the MSD or VACF of one
  /// temperature is a mixture over the trajectories of the whole ladder.
  std::optional<std::string> timeCorrelationReplicaExchangeReason(bool exchanges) const
  {
    if (!exchanges || !(propertyMSD.has_value() || propertyVACF.has_value() || propertyEndToEndACF.has_value()))
    {
      return std::nullopt;
    }
    return "MSD, VACF and end-to-end ACF are not supported with replica exchange: the exchange of two configurations "
           "is a jump of the trajectory these properties follow";
  }

  /// Why a thermobarostat cannot deform the cell of this system (nullopt when it can): a lab-frozen framework keeps
  /// its atoms in place while its periodic images move with the cell, and the framework interpolation grids tabulate
  /// the framework of the initial cell. An automatic cut-off follows the cell, and so makes the energy a function of
  /// the volume through the cut-off, a derivative that the virial leaves out (the barostat then samples another
  /// density, and the conserved energy drifts): only the automatic Coulomb cut-off of an Ewald summation with
  /// automatic parameters, whose energy does not depend on the cut-off within its precision, follows the cell.
  std::optional<std::string> thermobarostatUnsupportedReason(bool affineFixedSites = false) const
  {
    if (!thermobarostat.has_value()) return std::nullopt;
    if (forceField.cutOffFrameworkVDWAutomatic || forceField.cutOffMoleculeVDWAutomatic)
      return "a barostat with an automatic van der Waals cut-off (it would follow the cell); give 'CutOffVDW' a "
             "value";
    if (forceField.useCharge && forceField.cutOffCoulombAutomatic &&
        !(forceField.chargeMethod == ForceField::ChargeMethod::Ewald && forceField.automaticEwald))
      return "a barostat with an automatic Coulomb cut-off for a method other than Ewald with automatic parameters "
             "(it would follow the cell); give 'CutOffCoulomb' a value";
    if (!framework.has_value()) return std::nullopt;
    if (framework->rigid && !framework->isMixed())
      return "a barostat with a rigid framework (its atoms do not follow the cell); make the framework flexible";
    // Normally Fixed sites are lab-frozen. The resident mobile framework integrator can instead
    // keep their fractional coordinates fixed and remove their mutual Fourier term in the new cell.
    if (framework->numberOfFixedAtoms() > 0 && !affineFixedSites)
      return "a barostat with a framework that has Fixed atoms (they do not follow the cell, and their mutual "
             "interactions are not in the virial); make them flexible or a rigid group";
    if (!forceField.settings.gridPseudoAtomIndices.empty())
      return "a barostat with framework interpolation grids (tabulated for the initial cell); switch off "
             "'UseInterpolationGrids'";
    return std::nullopt;
  }

  /// Why the thermostat and the barostat of this system do not make the ensemble it names (nullopt when they do).
  /// The input reader builds them from the 'Ensemble', but the ensemble, the thermostat and the barostat can be set
  /// apart from Python: an 'NVT' run without a thermostat integrates at constant energy, and one with a barostat
  /// deforms the cell, while the canonical (or isobaric) averages and fluctuation formulas are applied.
  std::optional<std::string> molecularDynamicsEnsembleMismatchReason() const
  {
    const std::string name = molecularDynamicsEnsembleName(molecularDynamicsEnsemble);
    if (molecularDynamicsUsesThermostat(molecularDynamicsEnsemble) && !thermostat.has_value())
      return std::format("the ensemble {} without a thermostat (it would run at constant energy); set one with "
                         "'set_thermostat'",
                         name);
    const bool isotropic = molecularDynamicsUsesIsotropicBarostat(molecularDynamicsEnsemble);
    const bool flexible = molecularDynamicsUsesFlexibleBarostat(molecularDynamicsEnsemble);
    if ((isotropic || flexible) && !thermobarostat.has_value())
      return std::format("the ensemble {} without a barostat (the volume would stay fixed); set one with "
                         "'set_thermobarostat'",
                         name);
    if (!isotropic && !flexible && thermobarostat.has_value())
      return std::format("the fixed-cell ensemble {} with a barostat (it would deform the cell)", name);
    if (thermobarostat.has_value() && (isotropic != molecularDynamicsUsesIsotropicBarostat(thermobarostat->ensemble) ||
                                       flexible != molecularDynamicsUsesFlexibleBarostat(thermobarostat->ensemble)))
      return std::format("the ensemble {} with the barostat of the ensemble {}", name,
                         molecularDynamicsEnsembleName(thermobarostat->ensemble));
    return std::nullopt;
  }

  /// The linear momentum, the velocity of the centre of mass and the centre of mass of everything that moves: the
  /// molecules, and the flexible atoms and rigid groups of a mobile framework (the status output).
  std::tuple<double3, double3, double3> totalMomentumAndCenterOfMass() const;

  /// The points the ideal-gas pressure counts: the integer molecules and the mobile framework points (each flexible
  /// framework atom, and each rigid framework group as one), whose virial the excess pressure tensor holds as well.
  std::size_t numberOfIdealGasPressurePoints() const
  {
    std::size_t points =
        std::accumulate(numberOfIntegerMoleculesPerComponent.begin(), numberOfIntegerMoleculesPerComponent.end(), 0uz);
    if (framework.has_value() && framework->hasMobileAtoms())
    {
      for (std::size_t i = 0; i < numberOfFrameworkAtoms; ++i)
      {
        if (framework->isFlexibleAtom(i)) ++points;
      }
      points += framework->numberOfRigidGroups();
    }
    return points;
  }

  std::size_t numberOfMolecules() const
  {
    return std::accumulate(numberOfMoleculesPerComponent.begin(), numberOfMoleculesPerComponent.end(), std::size_t(0),
                           [](const std::size_t& acc, const std::size_t& b) { return acc + b; });
  }

  /// Whether the box is a bulk fluid of the molecules of component 'componentId' alone: no framework, no external
  /// field and no molecule of another component. The bulk vapour-liquid analysis of the reweighting drivers takes
  /// the box without molecules of that component for an empty one (a partition function of one), the ideal gas of
  /// the component in the whole volume for its dilute limit, and the mass of the component over the volume for
  /// the density. A box without a framework can still hold molecules whose number is fixed (ions, a solvent) or
  /// lie in an external field: none of the three holds then, and the coexistence it reported was that of another
  /// system.
  bool isBulkFluidOfComponent(std::size_t componentId) const
  {
    if (framework.has_value() || hasExternalField) return false;
    for (std::size_t i = 0; i < numberOfMoleculesPerComponent.size(); ++i)
    {
      if (i == componentId) continue;
      if (numberOfMoleculesPerComponent[i] != 0uz) return false;
      // (nor a component that is exchanged with a reservoir: the box is that of a mixture, also where it holds no
      // molecule of it at the moment it is asked, the last cycle of the run)
      if (i < components.size() && components[i].swappable) return false;
    }
    return true;
  }

  std::size_t numberOfIntegerMolecules() const
  {
    return std::accumulate(numberOfIntegerMoleculesPerComponent.begin(), numberOfIntegerMoleculesPerComponent.end(),
                           std::size_t(0), [](const std::size_t& acc, const std::size_t& b) { return acc + b; });
  }

  // The weight of a configuration in the averages of the system: one where every fractional molecule is decoupled
  // (lambda = 0), zero elsewhere, times 1 / V for every fractional slot the volume moves scale.
  //
  // The averages were taken over all lambda, with the bias removed (exp(-sum_i W_i), the product of the weights of
  // the lambda histograms). That gives the unbiased expanded ensemble, whose integer molecules feel the fractional
  // one: P(N, lambda) ~ (beta f)^N / N! Z(N) <exp(-beta dU_frac(lambda))>_N. It is the distribution asked for at
  // lambda = 0 only, where the fractional molecule does not interact. Where the excess chemical potential is far
  // below zero nearly all of the unbiased weight lies at lambda near one: the fractional molecule then sat on the
  // best site with its full energy and virial in the averages, and was not counted as a molecule (a pore of one
  // site reported an empty pore). At lambda = 0 the bias is a constant, and the samples there count alike.
  //
  // A volume move weighs every scaled centre of mass with a factor V, the fractional slots included
  // ('numberOfScaledMolecules'): that is what the lambda path needs (the ratio of the ends is then <V W> / <V>, the
  // identity of the isobaric ensemble). The configurations at lambda = 0 then carry one V too many per slot for the
  // system of the integer molecules, which the factor 1 / V takes off where the volume changes.
  //
  // The fractional molecules of the two boxes of the conventional Gibbs CFCMC moves walk together, the one whole
  // where the other is decoupled: both ends of their lambda are states of the pair of boxes, and both count
  // ('gibbsConventionalEndpointWeight').
  //
  // The fractional molecule of the serial Gibbs CFCMC swaps is in one box of the pair at a time. The state of the
  // pair is the one asked for where that molecule is decoupled, whichever box holds it, and the weight is that of
  // the pair in both boxes ('gibbsPair').
  //
  // A lambda that is pinned (thermodynamic integration at one lambda) is the state point asked for and has no
  // decoupled state to wait for: it counts with one. So does the lambda of an (N, lambda) transition-matrix chain,
  // which keeps its own statistics. The parallel reaction move has fractional molecules of both sides, and no
  // lambda at which all of them are decoupled: it counts at the two ends of its path, where the molecules of one
  // side are whole and those of the other are not there ('parallelReactionEndpointWeight').
  // The ion-pair and group CFCMC lambda coordinates live on the driving component of the pair/group
  // (see componentDrivesPairSwapLambda / componentDrivesGroupSwapLambda) and are included under the
  // same gating as in sampleProperties().
  // Improving the accuracy of computing chemical potentials in CFCMC simulations
  // A. Rahbari, R. Hens, D. Dubbeldam, and T.J.H Vlugt
  // Mol. Phys.  117(23-24), 3493-3508, 2019
  double weight() const { return decoupledWeight(nullptr) * fractionalSlotVolumeWeight(); }

  /// What a box of the conventional Gibbs CFCMC moves knows of the other box of its pair: its whole molecules per
  /// component, its volume, and for every component the bias of its Gibbs lambda in the bins of this box (the
  /// fractional molecules of the two boxes walk together, bin_A + bin_B = M - 1). Empty where the pair was never
  /// brought together. It is no state of the box: the drivers bring it up to date before a move, before the
  /// properties are sampled and before the output is written ('shareGibbsConventionalState'), and it is not
  /// written to a restart file.
  struct GibbsConventionalPartner
  {
    std::vector<std::size_t> integerMolecules;
    std::vector<std::vector<double>> complementaryBias;
    double volume{0.0};
  };
  GibbsConventionalPartner gibbsConventionalPartner;

  /// Brings 'gibbsConventionalPartner' of the two boxes of a pair up to date (nothing where neither has the moves).
  static void shareGibbsConventionalState(System& first, System& second);

  /// What a box knows of the other boxes of a Gibbs ensemble for the weight of its averages, next to the state of
  /// the conventional Gibbs CFCMC moves above. Like that state it is no state of the box: the drivers bring it up to
  /// date ('shareGibbsState'), and it is not written to a restart file.
  ///
  /// The serial Gibbs CFCMC swaps have one fractional molecule of a component for the two boxes, in box chi with
  /// its lambda, and sample V_chi^(N_chi + 1) V'^N' / (N! N'!) times the Boltzmann factors and the bias. The Gibbs
  /// ensemble of the whole molecules is where that molecule is decoupled, with a factor V_chi too many: the weight
  /// of the pair is one at lambda = 0 and zero elsewhere, times 1 / V_chi where the volumes change. It is the
  /// weight of both boxes. The box without the fractional molecule took one at every lambda of the other box, and
  /// no 1 / V_chi: its averages were those of the states with a coupled molecule in the other box as well, and
  /// mixed weights of one with weights of 1 / V of the configurations in which it held the molecule itself. Two
  /// boxes of an ideal gas with volume exchange then reported a third of the total volume each.
  ///
  /// The swaps run among three boxes or more as well, with the one fractional molecule in any of them: 'the other
  /// box' is every other box of the list, and the volume move reaches a box from its neighbours in the list (the
  /// moves pair a box with a neighbour).
  struct GibbsPair
  {
    /// a fractional molecule of the serial Gibbs CFCMC swaps in another box is coupled (not at lambda = 0)
    bool coupledInPartner{false};
    /// the product of V'^-k over the other boxes, for the k fractional molecules of the serial Gibbs CFCMC swaps
    /// such a box holds, where its volume changes (one otherwise)
    double partnerSlotVolumeWeight{1.0};
    /// the Gibbs volume move of a neighbouring box changes the volume of this one (the move is selected through
    /// the table of either box, and a box that did not enable it itself is scaled all the same)
    bool volumeExchange{false};
  };
  GibbsPair gibbsPair;

  /// Brings 'gibbsPair' and 'gibbsConventionalPartner' of two boxes that stand on their own up to date.
  static void shareGibbsState(System& first, System& second);
  /// The same for the boxes of a driver, however many: every box takes the fractional molecules of all the others,
  /// and the volume exchange of its neighbours in the list. Among three boxes, taken pair by pair as the moves
  /// draw them, a box forgot the fractional molecule that the third one held (its averages took the states with
  /// that molecule coupled again), and the volume exchange that the other neighbour had enabled.
  static void shareGibbsState(std::span<System> systems);
  /// The part of it that follows from the moves alone: which boxes the Gibbs volume move of a neighbour scales
  /// ('volumeFluctuates' reads it). The input reader sets it, and the drivers that pair boxes without a
  /// fractional molecule to share (thermodynamic integration, where every box has its own pinned one).
  static void shareGibbsVolumeExchange(std::span<System> systems);
  /// Adds what 'other' holds to 'gibbsPair' of this box (the fractional molecules of the serial swaps in it).
  void addGibbsPartner(const System& other);

  /// The bias of the Gibbs lambda of the other box in the bins of this one, where it is known ('nullptr'
  /// otherwise): what the output of the lambda histogram of the pair takes out next to the bias of this box.
  const std::vector<double>* gibbsConventionalPartnerBias(std::size_t componentId) const
  {
    if (componentId >= gibbsConventionalPartner.complementaryBias.size()) return nullptr;
    const std::vector<double>& bias = gibbsConventionalPartner.complementaryBias[componentId];
    return bias.size() == components[componentId].lambdaGibbs.biasFactor.size() && !bias.empty() ? &bias : nullptr;
  }

  /// Whether the fractional molecule of the conventional Gibbs CFCMC moves of a component is a whole molecule of
  /// the sampled state of this box: at the last bin of its lambda, where that of the other box is decoupled
  /// ('gibbsConventionalEndpointWeight'). It is then in the energies and in the virial with its full interactions,
  /// and counted with the whole molecules ('numberOfSampledMoleculesPerComponent', 'sampledIdealPressure',
  /// 'sampledMoleculeAtoms'). Not where the lambda is pinned (the molecule is then counted as a pinned one), and
  /// not where the other box is not known (only the decoupled end is sampled then).
  bool gibbsConventionalFractionalMoleculeIsWhole(std::size_t componentId) const
  {
    const Component& component = components[componentId];
    if (!component.hasFractionalMolecule || !component.usesGibbsConventionalCFCMC()) return false;
    if (component.fixedLambdaBin.has_value() && &component.fixedLambdaHistogram() == &component.lambdaGibbs)
      return false;
    if (componentId >= gibbsConventionalPartner.integerMolecules.size()) return false;
    const PropertyLambdaProbabilityHistogram& lambda = component.lambdaGibbs;
    return lambda.numberOfSamplePoints > 1uz && lambda.currentBin + 1uz == lambda.numberOfSamplePoints;
  }

  /// The factor of 'decoupledWeight' for a component of the conventional Gibbs CFCMC moves.
  ///
  /// The two boxes hold N and N' whole molecules and a fractional molecule each, whose lambdas add up to one, and
  /// the moves sample V^(N+1) V'^(N'+1) / (N! N'!) exp(eta(lambda)) times the Boltzmann factors, with eta the sum
  /// of the biases of the two boxes. Both ends of the lambda are states of the Gibbs ensemble of the N + N' + 1
  /// molecules:
  ///
  ///  - at lambda = 0 the fractional molecule of this box is decoupled and that of the other box is whole: this
  ///    box holds M = N and the other M' = N' + 1 molecules. The Gibbs ensemble has V^M V'^M' / (M! M'!): the
  ///    configurations carry a factor V too many, and a factor M' = N' + 1 (the fractional molecule of the other
  ///    box can be any of its M' molecules);
  ///  - at lambda = 1 it is the other way round, M = N + 1 and M' = N', with a factor V' and a factor N + 1.
  ///
  /// The weight is exp(-eta) / (V_d (N_c + 1)), with V_d the volume of the box whose fractional molecule is
  /// decoupled and N_c the whole molecules of the other one, and zero between the ends. (The factor 1 / V of this
  /// box is taken off by 'fractionalSlotVolumeWeight' where the volume changes: V / V' is left for the end at
  /// lambda = 1, at a fixed volume too, where it is the ratio of the two ends.) A distribution that both ends
  /// reach, 1 <= M <= N + N', is then counted twice, and the two that only one end reaches (this box empty, the
  /// other box empty) once: the weight is halved where the box of the decoupled molecule holds a whole molecule.
  ///
  /// With the end at lambda = 0 alone, and no factor 1 / (N' + 1), a box was sampled more often the more molecules
  /// the other box held: two boxes of an ideal gas of N_total molecules reported (N_total - 1) / 2 molecules each,
  /// one molecule lost. With that factor and still one end, the state in which the other box is empty was never
  /// sampled (its fractional molecule is whole at that end): seven molecules of an ideal gas in two equal boxes
  /// gave 441 / 127 = 3.47 molecules per box where there are 7 / 2, a single molecule was never seen in either
  /// box, and with volume exchange the two volumes added up to (n + 1) / (n + 2) of the total.
  ///
  /// (Where the other box is not known the decoupled end is sampled alone, with one.)
  double gibbsConventionalEndpointWeight(std::size_t componentId) const
  {
    const PropertyLambdaProbabilityHistogram& lambda = components[componentId].lambdaGibbs;
    const std::size_t bin = lambda.currentBin;
    const GibbsConventionalPartner& partner = gibbsConventionalPartner;
    if (componentId >= partner.integerMolecules.size()) return bin == 0uz ? 1.0 : 0.0;
    // A lambda of one bin has one state: the fractional molecules of both boxes are decoupled, and the pair is
    // the Gibbs ensemble of the whole molecules with a factor V and a factor V' too many (that of this box is
    // taken off by 'fractionalSlotVolumeWeight'). Its single bin is the first and the last one at once: read as
    // an end at which the molecule of the other box is whole, it was weighed with 1 / (N' + 1) and a half, for a
    // molecule that is not there.
    if (lambda.numberOfSamplePoints <= 1uz)
    {
      return volumeFluctuates() && partner.volume > 0.0 ? 1.0 / partner.volume : 1.0;
    }
    const std::size_t last = lambda.numberOfSamplePoints - std::min(lambda.numberOfSamplePoints, 1uz);
    if (bin != 0uz && bin != last) return 0.0;
    const bool wholeHere = bin != 0uz;
    const std::size_t here = numberOfIntegerMoleculesPerComponent[componentId];
    const std::size_t there = partner.integerMolecules[componentId];
    double w = wholeHere ? 1.0 / static_cast<double>(here + 1uz) : 1.0 / static_cast<double>(there + 1uz);
    if (wholeHere && partner.volume > 0.0) w *= simulationBox.volume / partner.volume;
    if ((wholeHere ? there : here) >= 1uz) w *= 0.5;
    // (the bias of the pair at this end, against the mean of the two ends: a constant of the production run that
    // keeps the weights of the size of one)
    if (const std::vector<double>* other = gibbsConventionalPartnerBias(componentId); other != nullptr && last != 0uz)
    {
      const double atFirst = lambda.biasFactor[0uz] + (*other)[0uz];
      const double atLast = lambda.biasFactor[last] + (*other)[last];
      w *= std::exp((wholeHere ? -0.5 : 0.5) * (atLast - atFirst));
    }
    return w;
  }

  /// The first factor of 'weight': whether every fractional molecule is decoupled, that of the lambda histogram
  /// 'excluded' left aside (the lambda histogram of a fractional molecule and its dU/dlambda are sampled at every
  /// lambda of their own, in the configurations where the others are decoupled).
  double decoupledWeight(const PropertyLambdaProbabilityHistogram* excluded) const
  {
    // (the fractional molecule of the serial Gibbs CFCMC swaps that the other box of the pair holds: 'gibbsPair')
    if (gibbsPair.coupledInPartner) return 0.0;
    double w = 1.0;
    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      const Component& component = components[componentId];
      if (!component.hasFractionalMolecule)
      {
        continue;
      }
      const auto factor = [&](const PropertyLambdaProbabilityHistogram& histogram)
      {
        if (&histogram == excluded) return 1.0;
        if (component.fixedLambdaBin.has_value() && &component.fixedLambdaHistogram() == &histogram) return 1.0;
        return histogram.currentBin == 0uz ? 1.0 : 0.0;
      };

      // the GC lambda is the active box's: the inactive box of a serial Gibbs swap holds a switched-off
      // placeholder
      // (and only of a component that has a GC lambda coordinate at all, see usesGCLambda)
      if (gcFractionalMoleculeIsActive(componentId) && usesGCLambda(componentId))
      {
        w *= factor(component.lambdaGC);
      }
      // (of a component that has the conventional Gibbs CFCMC move only: the histogram of another holds no
      // molecule)
      if (component.usesGibbsConventionalCFCMC())
      {
        // (no part of the identities of this lambda itself, which are those of the pair of boxes at every lambda,
        // and one for a pinned lambda: 'factor')
        const bool pinned =
            component.fixedLambdaBin.has_value() && &component.fixedLambdaHistogram() == &component.lambdaGibbs;
        if (&component.lambdaGibbs != excluded && !pinned) w *= gibbsConventionalEndpointWeight(componentId);
      }
      if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCFCMC))
      {
        w *= factor(component.lambdaPairSwap);
      }
      if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCBCFCMC))
      {
        w *= factor(component.lambdaPairSwapCB);
      }
      if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCFCMC))
      {
        w *= factor(component.lambdaGroupSwap);
      }
      if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCBCFCMC))
      {
        w *= factor(component.lambdaGroupSwapCB);
      }
    }

    if (usesReactionConventionalCFCMC())
    {
      for (const Reaction& reaction : reactions.list)
      {
        // (a reaction of the ReactionCBMC move among them has no fractional molecules and no lambda)
        if (!reaction.isSerialRxCFC()) continue;
        const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
        if (&histogram == excluded) continue;
        w *= histogram.currentBin == 0uz ? 1.0 : 0.0;
      }
      w *= parallelReactionEndpointWeight(excluded);
    }

    return w;
  }

  /// Brings the electric field, the Ewald structure factors and the cell list of the molecules up to the present
  /// positions and box, where dU/dlambda of the polarization is about to be sampled from them (a fractional
  /// molecule with its charges partly coupled). The Monte Carlo moves keep them current; an MD step moves every
  /// atom and updates none of them (its fields and structure factors are those of the integrator), so that
  /// 'Interactions::computePolarizationDUdlambda' read those of the configuration before the dynamics, and after
  /// a change of the box a structure factor of another number of wave vectors, beyond its end. To be called by
  /// the MD drivers before 'sampleProperties'. Nothing is done, and nothing is paid, where it is not needed.
  void refreshPolarizationCachesForDUdlambda();

  /// The factor of 'decoupledWeight' of the parallel reaction moves (Rx/CFC with fractional molecules of the
  /// reactants and of the products, coupled with 1 - lambda and with lambda), those of the lambda histogram
  /// 'excluded' left aside.
  ///
  /// The bias was taken off at every lambda (exp(-eta)), as if every lambda were a state of the system asked for.
  /// In between the ends it is none: at lambda = 1/2 the molecules of both sides have their full van der Waals
  /// interaction at once, and where the molecules are bound (adsorption, a liquid) nearly all of the unbiased weight
  /// is there, the energy of nu_R + nu_P molecules too many in every average. The states asked for are the two
  /// ends: at lambda = 0 the fractional reactants are whole molecules and the fractional products do not interact,
  /// at lambda = 1 the other way round. The weight is zero elsewhere.
  ///
  /// At an end the box holds M_i = N_i + c_i molecules of component i, the N_i whole ones and the c_i coupled
  /// fractional ones ('coupledReactionFractionalMoleculesPerComponent'). The moves sample the whole molecules with
  /// (q_i V)^N_i / N_i! (Rosch and Maginn, eq. 27) and the fractional ones with no such factor, where the reaction
  /// ensemble has (q_i V)^M_i / M_i!: the weight is exp(-eta) prod_i (q_i V)^c_i N_i! / (N_i + c_i)!. With it the
  /// two ends are the same ensemble, and both are sampled. A composition that both ends reach (N_i + c_i molecules
  /// as reactants coupled and as products coupled) is then counted twice, one that only one end reaches (fewer
  /// molecules of a component than the other side needs) once: the weight is divided by the number of ends, over
  /// all parallel reactions, that reach the composition. (The factor V^c here and the 1 / V for every fractional
  /// slot of 'fractionalSlotVolumeWeight' leave 1 / V for the decoupled molecules only.)
  [[nodiscard]] double parallelReactionEndpointWeight(const PropertyLambdaProbabilityHistogram* excluded) const;

  /// The fractional molecules of the parallel reaction moves that are whole at the present lambda, per component:
  /// those of the reactants of a reaction at lambda = 0 and of its products at lambda = 1, none in between (and
  /// none of the reaction of the lambda histogram 'excluded'). They are molecules of the sampled state: with the
  /// whole molecules in the energies and in the virial, and to be counted with them.
  [[nodiscard]] std::vector<std::size_t> coupledReactionFractionalMoleculesPerComponent(
      const PropertyLambdaProbabilityHistogram* excluded = nullptr) const;

  /// The molecules of the sampled state per component: the integer molecules, the coupled fractional molecules
  /// of the parallel reaction moves, and the fractional molecule of the conventional Gibbs CFCMC moves where it is
  /// whole ('gibbsConventionalFractionalMoleculeIsWhole').
  [[nodiscard]] std::vector<std::size_t> numberOfSampledMoleculesPerComponent() const;

  /// The atoms of the molecules as the samplers of the structure take them (the radial distribution functions, the
  /// density grids and the properties, shapes and backbones of the molecules): those samplers leave out the atoms
  /// that are marked fractional. The fractional molecules of a parallel reaction that are whole at the sampled end
  /// of its path are molecules of the sampled state, counted in the loadings and in the energies, and are handed
  /// over as whole ones (in 'storage'; the atoms of the system themselves where there are none). Left out, the
  /// density grids held nu molecules fewer than the loading they are compared with, the histograms of a box of one
  /// molecule A <-> B stayed empty, and the pairs of the coupled molecules were missing from the distribution
  /// functions.
  [[nodiscard]] std::span<const Atom> sampledMoleculeAtoms(std::vector<Atom>& storage) const;

  /// Whether the volume of the box changes during the run (a barostat or a volume move). The Gibbs volume move
  /// scales both boxes of the pair whichever of them enabled it: read from the table of this box alone, the box
  /// that left the move to the other one kept the factor V of its fractional slots in its averages.
  bool volumeFluctuates() const
  {
    return thermobarostat.has_value() || mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
           mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0 ||
           mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0 || gibbsPair.volumeExchange;
  }

  /// The pressure term of the enthalpy of this box: the function of the box that its volume changes are weighed
  /// with. That is p V for a barostat (it holds the scalar pressure) and for the volume moves under a hydrostatic
  /// pressure tensor. Under 'ExternalPressureX/Y/Z' the volume moves weigh their boxes with the constant-stress
  /// work of 'MC_Moves::anisotropicPressureWork', the state function
  /// p_h V + V_0 sum_a (p_aa - p_h) (L_a / L_a^0 - 1) with p_h the mean of the tensor and the reference cell of
  /// the system; the scalar pressure is then that of the reservoir only. The fluctuation formulas (the enthalpy
  /// of adsorption) need the covariance with the term that is in the weight: with p V under such a tensor they
  /// were those of another ensemble than the one sampled.
  double pressureEnthalpyTerm() const
  {
    const double3& p = pressureTensorDiagonal;
    if (thermobarostat.has_value() || (p.x == p.y && p.y == p.z)) return pressure * simulationBox.volume;
    const double hydrostaticPressure = (p.x + p.y + p.z) / 3.0;
    const SimulationBox& reference = referenceSimulationBox;
    return hydrostaticPressure * simulationBox.volume +
           reference.volume * ((p.x - hydrostaticPressure) * (simulationBox.lengthA / reference.lengthA - 1.0) +
                               (p.y - hydrostaticPressure) * (simulationBox.lengthB / reference.lengthB - 1.0) +
                               (p.z - hydrostaticPressure) * (simulationBox.lengthC / reference.lengthC - 1.0));
  }

  /// The second factor of 'weight': V^-k for the k fractional slots the volume moves scale with the box (every
  /// record of 'moleculeData' that is no integer molecule, less inactive Gibbs placeholders and pinned TI
  /// molecules, which belong to the sampled state). One at a fixed volume.
  ///
  /// 'ownSlots' of them are left out of k. The identities of a lambda histogram are those of the ensemble with a
  /// factor V for each fractional molecule on that lambda; the slots of the other lambdas are no part of it, and a
  /// decoupled molecule still favours a large box.
  ///
  /// The fractional molecules of the serial Gibbs CFCMC swaps that the other box of the pair holds are slots of
  /// the pair, with the volume of that box ('gibbsPair').
  double fractionalSlotVolumeWeight(std::size_t ownSlots = 0uz) const
  {
    if (!volumeFluctuates()) return gibbsPair.partnerSlotVolumeWeight;
    const std::size_t integerMolecules = std::accumulate(numberOfIntegerMoleculesPerComponent.begin(),
                                                         numberOfIntegerMoleculesPerComponent.end(), std::size_t{0});
    std::size_t slots = moleculeData.size() - std::min(moleculeData.size(), integerMolecules);
    for (std::size_t componentId = 0; componentId < numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC.size();
         ++componentId)
    {
      if (!containsTheFractionalMolecule(componentId))
      {
        slots -= std::min(slots, numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId]);
      }
    }
    slots -= std::min(slots, numberOfPinnedFractionalMolecules());
    slots -= std::min(slots, ownSlots);
    return std::pow(simulationBox.volume, -static_cast<double>(slots)) * gibbsPair.partnerSlotVolumeWeight;
  }

  /// Whether the number of molecules of a component is fixed: no move exchanges it with a reservoir, another box
  /// or another species. Its fugacity then follows from the density of one molecule more (the Widom insertions and
  /// the Widom CFCMC lambda path add a molecule to N of them; see sampleProperties and PropertyWidom).
  ///
  /// The window of a transition matrix that holds a single molecule count pins the count whatever the moves: every
  /// swap out of it is refused (one dimension of a joint matrix, or the whole window of a single-component one).
  /// The moves are read from the tables of all components: the count of the partner of a pair swap, of a satellite
  /// of a group swap and of the target of an identity change fluctuates through the table of another component.
  /// A reaction changes the counts of its reactants and products only, and only while a reaction move is on: an
  /// inert solvent of a reactive system has a fixed number of molecules.
  bool numberOfMoleculesIsFixed(std::size_t componentId) const
  {
    if (tmmc.doTMMC && tmmc.joint)
    {
      const auto& joint = *tmmc.joint;
      const auto found = std::ranges::find(joint.componentIds, componentId);
      if (found != joint.componentIds.end())
      {
        const auto dimension = static_cast<std::size_t>(found - joint.componentIds.begin());
        if (joint.minMacrostate[dimension] == joint.maxMacrostate[dimension]) return true;
      }
    }
    if (tmmcTracks(componentId) && !tmmc.joint && tmmc.rejectOutOfBound && tmmc.minMacrostate == tmmc.maxMacrostate &&
        numberOfIntegerMoleculesPerComponent[componentId] == tmmc.minMacrostate)
    {
      return true;
    }
    if (swappableFromMoves()[componentId]) return false;
    return !reactionChangesNumberOfMolecules(componentId);
  }

  /// Whether a reaction move changes the number of molecules of 'componentId': a reaction move is on and one of the
  /// reactions has more of the component on one side than on the other. A species with the same stoichiometry on
  /// both sides (a catalyst) is taken out and put back in the same move: its number of molecules is fixed.
  bool reactionChangesNumberOfMolecules(std::size_t componentId) const
  {
    const bool reactionMoves = std::ranges::any_of(
        std::array{Move::Types::ReactionCBMC, Move::Types::ReactionConventionalCFCMC,
                   Move::Types::ReactionConventionalCBCFCMC, Move::Types::ReactionCFCMC, Move::Types::ReactionCBCFCMC},
        [&](Move::Types move)
        {
          return mc_moves_probabilities.getProbability(move) > 0.0 ||
                 std::ranges::any_of(components, [&](const Component& component)
                                     { return component.mc_moves_probabilities.getProbability(move) > 0.0; });
        });
    return reactionMoves &&
           std::ranges::any_of(reactions.list,
                               [&](const Reaction& reaction)
                               {
                                 const std::size_t reactants = componentId < reaction.reactantStoichiometry.size()
                                                                   ? reaction.reactantStoichiometry[componentId]
                                                                   : 0uz;
                                 const std::size_t products = componentId < reaction.productStoichiometry.size()
                                                                  ? reaction.productStoichiometry[componentId]
                                                                  : 0uz;
                                 return reactants != products;
                               });
  }

  /// Wang-Landau updates the GC lambda bias only while this box holds a real fractional molecule.
  /// `containsTheFractionalMolecule` alone is not enough: it is true for every component of a box outside a
  /// serial Gibbs swap, including conventional GCMC that has no lambda coordinate.
  /// 'hasFractionalMolecule' is not enough either: it is also set for a component whose only fractional molecule
  /// is that of a conventional Gibbs, a pair or a group CFCMC move (the partner and the satellites included).
  /// Such a component never leaves bin 0 of its GC histogram, which was lowered there on every step, some twenty
  /// times deeper than the histogram the move really walks.
  bool lambdaWangLandauIsActive(std::size_t componentId) const
  {
    return gcFractionalMoleculeIsActive(componentId) && usesGCLambda(componentId);
  }
  /// Whether the fractional molecule of 'componentId' on the GC lambda coordinate is active in this box.
  /// 'containsTheFractionalMolecule' belongs to the serial Gibbs CFCMC swaps: the fractional molecule of a
  /// component that uses them is active in one box at a time and switched off in the other, each component on
  /// its own. The fractional molecule of a box-local move (SwapCFCMC, SwapCBCFCMC, their Widom moves, a pinned GC
  /// lambda) of another component in the same boxes never leaves its box and is never switched off: read through
  /// the flag of the box, its Wang-Landau bias, lambda histogram, dU/dlambda and its factor in System::weight()
  /// were dropped whenever the Gibbs fractional molecule of the other component was in the other box.
  bool gcFractionalMoleculeIsActive(std::size_t componentId) const
  {
    if (componentId < numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC.size() &&
        numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz)
    {
      return containsTheFractionalMolecule(componentId);
    }
    return true;
  }
  /// Whether 'componentId' has a fractional molecule on the GC lambda coordinate (the histogram 'lambdaGC'):
  /// that of SwapCFCMC, SwapCBCFCMC, their Widom moves, a pinned GC lambda, or the serial Gibbs CFCMC swaps.
  bool usesGCLambda(std::size_t componentId) const
  {
    return componentId < components.size() &&
           (numberOfGCFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz ||
            numberOfPairGCFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz ||
            numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz);
  }

  void removeRedundantMoves();
  void rescaleMoveProbabilities();
  void determineSwappableComponents();
  void determineFractionalComponents();
  /// A reason when a component enables a fractional-molecule move for which the system holds no fractional
  /// molecule (the moves were switched on after the system was built), std::nullopt otherwise.
  std::optional<std::string> missingFractionalMoleculeReason() const;
  /// The components a move of the tables inserts or deletes (their own swaps, and the partners, satellites and
  /// targets of the swaps of others).
  std::vector<bool> swappableFromMoves() const;
  /// Why the move tables no longer match the state derived from them at construction; empty when they do.
  std::optional<std::string> staleMoveSetupReason() const;
  void createReactionFractionalMolecules();
  void createParallelReactionFractionalMolecules();
  void createSerialReactionFractionalMolecules();
  void precomputeReactionFractionalLayout() noexcept;
  void syncReactionFractionalMoleculeIndices() noexcept;
  void incrementReactionFractionalMoleculeIds(std::size_t componentId) noexcept;
  void initializeReactionLambdaHistograms(std::size_t numberOfBlocks, std::size_t numberOfLambdaBins);
  [[nodiscard]] double reactionDUdlambda(const Reaction& reaction) const noexcept;

  /// Instantaneous dU/dlambda of the lambda coordinate driving dUdlambda-group 'groupId'. The
  /// VDW/charge/Ewald parts are maintained incrementally in 'runningEnergies'; the polarization part is
  /// evaluated on demand from the incrementally-maintained stored electric field.
  [[nodiscard]] double currentDUdlambda(double lambda, std::size_t groupId) const noexcept;
  void syncReactionLambdaBin(Reaction& reaction) noexcept;
  void syncReactionLambdaBins() noexcept;
  [[nodiscard]] bool usesReactionConventionalCFCMC() const noexcept;
  [[nodiscard]] bool usesSerialReactionCFCMC() const noexcept;
  [[nodiscard]] bool usesParallelReactionCFCMC() const noexcept;
  [[nodiscard]] bool usesGibbsConventionalCFCMC() const noexcept;
  /// Whether a component moves by the serial Gibbs swap (GibbsSwapCFCMC or GibbsSwapCBCFCMC): one active
  /// fractional molecule travels between the boxes, the other box holds a switched-off placeholder.
  [[nodiscard]] bool usesGibbsSwapCFCMC() const noexcept;
  void initializeGibbsConventionalFractionalMolecules(bool complementaryBox = false) noexcept;
  void initializeFixedLambdaFractionalMolecules();

  /// Visit each (component, local slot) coupled to this pinned coordinate, including repeated satellites.
  template <typename Visitor>
  void forEachFixedLambdaMolecule(std::size_t componentId, Visitor visit) const
  {
    const Component& component = components[componentId];
    switch (component.fixedLambdaCoordinate)
    {
      case Component::FixedLambdaCoordinate::GC:
      {
        visit(componentId, indexOfGCFractionalMoleculesPerComponent_CFCMC(componentId));
        break;
      }
      case Component::FixedLambdaCoordinate::PairSwap:
      {
        // both fractional molecules of the ion-pair are coupled to the driving component's histogram
        const std::size_t partner = component.pairComponentId.value();
        visit(componentId, indexOfPairSwapFractionalMoleculesPerComponent_CFCMC(componentId));
        visit(partner, indexOfPairSwapFractionalMoleculesPerComponent_CFCMC(partner));
        break;
      }
      case Component::FixedLambdaCoordinate::GroupSwap:
      {
        // all fractional molecules of the group (the central component and every satellite
        // occurrence) are coupled to the central component's histogram: those sub-slots of every member
        // that belong to this group, and no other group's
        for (std::size_t member = 0; member < components.size(); ++member)
        {
          const auto [first, count] = groupSwapFractionalSubSlotRange(member, componentId, Move::Types::GroupSwapCFCMC);
          const std::size_t begin = indexOfGroupSwapFractionalMoleculesPerComponent_CFCMC(member) + first;
          for (std::size_t k = 0; k < count; ++k)
          {
            visit(member, begin + k);
          }
        }
        break;
      }
    }
  }

  [[nodiscard]] double sampledIdealPressure() const
  {
    // (the fractional molecules of a parallel reaction that are whole at the sampled end of its lambda path are
    // molecules of the state as well, with their virial in the excess pressure: left out, the pressure was
    // k_B T / V per such molecule too low)
    // (and so is the fractional molecule of the conventional Gibbs CFCMC moves at the end of its lambda where it
    // is whole)
    const std::vector<std::size_t> coupled = coupledReactionFractionalMoleculesPerComponent();
    std::size_t wholeGibbsMolecules = 0;
    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      if (gibbsConventionalFractionalMoleculeIsWhole(componentId)) ++wholeGibbsMolecules;
    }
    return static_cast<double>(numberOfIdealGasPressurePoints() + numberOfPinnedFractionalMolecules() +
                               std::accumulate(coupled.begin(), coupled.end(), 0uz) + wholeGibbsMolecules) /
           (beta * simulationBox.volume);
  }

  [[nodiscard]] std::size_t numberOfPinnedFractionalMolecules() const
  {
    std::size_t count{};
    for (std::size_t id = 0; id < components.size(); ++id)
    {
      const Component& component = components[id];
      if (!component.fixedLambdaBin || !component.hasFractionalMolecule) continue;
      if (component.fixedLambdaCoordinate == Component::FixedLambdaCoordinate::GC && !gcFractionalMoleculeIsActive(id))
        continue;
      forEachFixedLambdaMolecule(id, [&](std::size_t, std::size_t) { ++count; });
    }
    return count;
  }
  void initializeGibbsSwapFractionalMoleculeGroupIds() noexcept;
  [[nodiscard]] bool hasReactionFractionalMolecules() const noexcept;
  [[nodiscard]] PropertyLambdaProbabilityHistogram& activeReactionLambdaHistogram(Reaction& reaction) noexcept;
  [[nodiscard]] const PropertyLambdaProbabilityHistogram& activeReactionLambdaHistogram(
      const Reaction& reaction) const noexcept;
  void reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase phase) noexcept;
  void reactionLambdaSampleOccupancy() noexcept;
  void reactionLambdaClearBookkeeping() noexcept;
  void reactionLambdaFinalize() noexcept;
  [[nodiscard]] bool componentDrivesPairSwapLambda(std::size_t componentId, Move::Types move) const noexcept;
  [[nodiscard]] bool componentDrivesGroupSwapLambda(std::size_t componentId, Move::Types move) const noexcept;
  /// The component whose group-swap lambda histogram drives the first group fractional sub-slot of
  /// 'componentId' for the given group CFCMC move (the driver itself or the first component listing
  /// 'componentId' among its GroupComponents). Returns std::nullopt when there is none. A component may
  /// belong to several groups (a counter-ion shared by two salts): its group sub-slots are laid out
  /// driver by driver in component order, each driver's central slot first and then one per occurrence
  /// among that driver's satellites; see groupSwapFractionalSubSlotRange and groupSwapLambdaDriverOfSubSlot.
  [[nodiscard]] std::optional<std::size_t> groupSwapLambdaDriver(std::size_t componentId,
                                                                 Move::Types move) const noexcept;
  /// The group fractional sub-slots of 'componentId' that belong to the group of 'driverComponentId' for
  /// the given group CFCMC move: {first sub-slot, count} (count 0 when the component is not in that group).
  [[nodiscard]] std::pair<std::size_t, std::size_t> groupSwapFractionalSubSlotRange(std::size_t componentId,
                                                                                    std::size_t driverComponentId,
                                                                                    Move::Types move) const noexcept;
  /// The driver whose group owns the group fractional sub-slot 'subIndex' of 'componentId'.
  [[nodiscard]] std::optional<std::size_t> groupSwapLambdaDriverOfSubSlot(std::size_t componentId, std::size_t subIndex,
                                                                          Move::Types move) const noexcept;
  void assignDUdlambdaGroups();
  [[nodiscard]] std::uint8_t fractionalSlotDUdlambdaGroupId(std::size_t componentId,
                                                            std::size_t slotIndex) const noexcept;
  /// The largest Wang-Landau scaling factor of the lambda biases that are walked in this system (a pinned lambda
  /// has none); empty without such a bias. A lambda on the chain of a transition matrix is not among them.
  [[nodiscard]] std::optional<double> largestLambdaWangLandauFactor() const;
  void pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase phase) noexcept;
  void pairSwapLambdaSampleOccupancy() noexcept;
  void pairSwapLambdaClearBookkeeping() noexcept;
  [[nodiscard]] double pairSwapLambdaMinBias() const noexcept;
  void pairSwapLambdaNormalize(double minBias) noexcept;
  void pairSwapLambdaWriteBiasingFiles(std::size_t systemId);
  [[nodiscard]] double reactionLambdaMinBias() const noexcept;
  void reactionLambdaNormalize(double minBias) noexcept;
  /// Shifts every lambda bias of this system (GC, pair and group swaps, reactions) so that its smallest value
  /// is zero, each histogram by its own minimum: a shift common to all of them would underflow the weight of
  /// a shallow histogram next to a deep one. The histograms of one serial Rx/CFC reaction share a shift, the
  /// side-switch acceptance comparing the two. For the drivers whose systems do not exchange lambda biases.
  void normalizeLambdaBiasFactors() noexcept;
  /// The same for the systems of one simulation. The GC histograms of a component that the serial Gibbs CFCMC
  /// swaps move between the boxes share one shift: the box switch compares the bias of the two boxes at the same
  /// bin. One shift for every histogram of every system, as was applied, left a shallow histogram hundreds
  /// above a deep one (a conventional Gibbs or pair histogram next to a GC one, a co-adsorbate with its own
  /// lambda), and its weight exp(-bias) at zero for the whole production run.
  static void normalizeLambdaBiasFactors(std::span<System> systems) noexcept;
  void reactionLambdaWriteBiasingFiles(std::size_t systemId);
  void reactionLambdaSampleProductionHistograms(std::size_t blockIndex) noexcept;
  void rescaleMolarFractions();
  /// For each component the driver of the pair swap it is the partner ion of, if any.
  static std::vector<std::optional<std::size_t>> pairSwapDriverOf(std::span<const Component> components)
  {
    return Component::pairSwapDriverOf(components);
  }
  /// ln(beta f) of each component with a 'ChemicalPotential'; both ions of a pair-swap salt carry the mean of theirs.
  static std::vector<std::optional<double>> imposedLogFugacities(std::span<const Component> components, double beta);
  /// Sets the mole fractions (and unit fugacity coefficients) of the components with a 'ChemicalPotential' at the
  /// given temperature and returns the reservoir fugacity P = sum_i f_i in internal units (zero without one).
  static double imposeChemicalPotentials(std::vector<Component>& components, double temperature);
  void computeComponentFluidProperties();
  void computeNumberOfPseudoAtoms();
  /// Rebuilds the scaling-dependent aggregates from the current molecule atoms: effectiveNumberOfPseudoAtomsVDW and
  /// fractionalPseudoAtomCountsPerGroup (tail corrections) and the Coulomb-scaled net charges (Ewald net-charge
  /// correction, see 'computeNetCharge'). Called after every accepted change of the atom scaling.
  void computeTailCorrectionCounts();
  /// Rebuilds netChargeAdsorbates, netChargePerComponent and netCharge as the Coulomb-scaled charge of the current
  /// molecule atoms plus the framework charge.
  void computeNetCharge();
  /// Coulomb-scaled charge sum(scalingCoulomb * charge) of a set of atoms.
  [[nodiscard]] static double scaledNetCharge(std::span<const Atom> atoms);
  /// Incrementally adds a single atom's contribution to the aggregated tail-correction counts.
  void addAtomToTailCorrectionCounts(const Atom& atom);
  /// Incrementally removes a single atom's contribution from the aggregated tail-correction counts.
  void removeAtomFromTailCorrectionCounts(const Atom& atom);
  void optimizeMCMoves();

  std::string writeOutputHeader() const;
  std::string writeNumberOfPseudoAtoms() const;
  std::string writePreInitializationStatusReport(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  std::string writeInitializationStatusReport(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  std::string writeEquilibrationStatusReportMC(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  /// One line describing the Monte Carlo cell list (grid, neighbourhood size, rebuild count), or that it is disabled.
  std::string writeCellListStatus() const;
  std::string writeEquilibrationStatusReportMD(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  /// Production status report; 'progress' = (current cycle, number of cycles) enables the rate/ETA line.
  std::string writeProductionStatusReportMC(
      const std::string& statusLine, std::optional<std::pair<std::size_t, std::size_t>> progress = std::nullopt) const;
  std::string writeProductionStatusReportMD(std::size_t currentCycle, std::size_t numberOfProductionCycles) const;
  /// Writes the files of the properties sampled by the Monte Carlo drivers (radial distribution functions, density
  /// grid, energy and number-of-molecules histograms, molecule properties, end-to-end ACF, shape and backbone).
  void writeSampledPropertiesMC(std::size_t systemId, std::size_t currentCycle);
  /// Writes the time-evolution properties (number of molecules, volume, conserved energy) at 'absoluteCurrentCycle';
  /// 'lastWrite' (with the number of cycles completed) writes every collected sample.
  void writePropertiesEvolution(std::size_t systemId, std::size_t absoluteCurrentCycle, bool lastWrite = false);
  std::string writeMBXStatus() const;
  void configureEnergyTermsLog(std::string filePath, bool append);
  void flushEnergyTermsLog() const;
  void validateHostGuestLog(bool surrogateBlocks = false) const;
  void beginHostGuestLog(std::size_t systemId, bool resume, std::size_t completed, bool surrogateBlocks = false);
  void writeHostGuestLog(std::size_t cycle) const;
  void writeAcceptedEnergyLog(std::string_view moveType, std::size_t componentId, const RunningEnergy& totalEnergy,
                              std::span<const double> mbxTerms, double energyDifference,
                              double acceptanceProbability) const;

  /**
   * Write one completed, non-mutating Widom trial to the dedicated Widom CSV.
   * The live loading remains N; trialTotalEnergy describes only the hypothetical N+1 state.
   */
  void writeWidomEnergyLog(std::size_t componentId, const RunningEnergy& trialTotalEnergy,
                           std::span<const double> mbxTerms, double insertionEnergy, double widomWeight) const;

  std::string writeSystemStatus() const;
  std::string writeComponentStatus() const;
  std::string writeMCMoveStatistics() const;

  /// Whether the periodic status reports include the compact move-statistics table ('PrintMoveStatistics').
  bool printMoveStatistics{true};

  /// Cycle and wall-clock time of the previous periodic status report (for the rate/ETA line).
  mutable std::optional<std::pair<std::size_t, std::chrono::steady_clock::time_point>> previousStatusReport;

  /**
   * \brief Compact move-statistics table for the periodic status reports.
   *
   * One line per Monte Carlo move (per component and for the system moves) with the attempts and
   * acceptance since the previous report and cumulative, the current maximum change, and the share of
   * the move CPU time. Moves with at least 1000 attempts and no acceptance are flagged. Marks the
   * statistics as reported (start of the next window). Empty when there are no moves.
   */
  std::string writeMoveStatisticsSummary() const;

  /// Elapsed time since the previous report, cycle rate, and estimated time to the end of the stage.
  std::string writeProgressLine(std::size_t currentCycle, std::size_t numberOfCycles) const;

  nlohmann::json jsonSystemStatus() const;
  nlohmann::json jsonMBXMCExecution() const;
  nlohmann::json jsonComponentStatus() const;
  nlohmann::json jsonMCMoveStatistics() const;

  void insertMolecule(std::size_t selectedComponent, const Molecule& molecule, std::vector<Atom> atoms);
  void insertMoleculePolarization(std::size_t selectedComponent, const Molecule& molecule, std::vector<Atom> atoms,
                                  std::span<double3> electricField);
  void insertFractionalMolecule(std::size_t selectedComponent, const Molecule& molecule, std::vector<Atom> atoms,
                                std::size_t moleculeIndex);
  void insertFractionalMoleculeAtIndex(std::size_t selectedComponent, std::size_t moleculeIndex,
                                       const Molecule& molecule, std::vector<Atom> atoms);
  void insertReactionFractionalMolecule(std::size_t selectedComponent, std::size_t moleculeIndex,
                                        const Molecule& molecule, std::vector<Atom> atoms, bool isReactant,
                                        double lambda, std::uint8_t dUdlambdaGroupId);
  void insertSerialReactionFractionalMolecule(std::size_t selectedComponent, std::size_t moleculeIndex,
                                              const Molecule& molecule, std::vector<Atom> atoms, double lambda,
                                              std::uint8_t dUdlambdaGroupId);
  void deleteMolecule(std::size_t selectedComponent, std::size_t selectedMolecule, const std::span<Atom> atoms);
  void deleteFractionalMolecule(std::size_t selectedComponent, std::size_t selectedMolecule,
                                const std::span<Atom> atoms);

  /**
   * \brief Exchanges two molecules of one component, slot for slot.
   *
   * The atoms with their dynamics and stored electric field, and the molecule record, change places; what
   * names a slot stays behind: the molecule id of the atoms and the atom index of the record. The cross-link
   * sites follow their molecules. The counts, the charges and the tail-correction bookkeeping are unchanged by
   * construction. The cell list is kept current.
   */
  void swapMolecules(std::size_t selectedComponent, std::size_t moleculeA, std::size_t moleculeB);

  /**
   * \brief Makes fractional molecule 'moleculeIndex' of the component a whole molecule in place: it moves to the
   * end of the component with its atoms, dynamics, field, tags and record (the molecules after it shift down by
   * one), and leaves the fractional count for the integer count.
   *
   * The scaling of its atoms is the caller's, and so are the net charge and the tail-correction counts that depend
   * on it ('computeTailCorrectionCounts'). The cell list is invalidated.
   */
  void makeFractionalMoleculeWhole(std::size_t selectedComponent, std::size_t moleculeIndex);

  /**
   * \brief Makes whole molecule 'moleculeIndex' of the component the fractional molecule of slot 'slotIndex' in
   * place: it moves to the slot with its atoms, dynamics, field, tags and record (the molecules from the slot up
   * to its old position shift up by one), and leaves the integer count for the fractional count. The molecule must
   * not carry cross-links. The scaling and the counts are the caller's, as in 'makeFractionalMoleculeWhole'.
   */
  void makeWholeMoleculeFractional(std::size_t selectedComponent, std::size_t moleculeIndex, std::size_t slotIndex);

  /// Moves molecule 'moleculeIndex' of the component to 'newIndex' of the component, the molecules in between
  /// shifting by one; the atoms with their dynamics, field and tags, the record and the cross-link sites follow.
  void moveMolecule(std::size_t selectedComponent, std::size_t moleculeIndex, std::size_t newIndex);

  /**
   * \brief The exchange of 'swapMolecules' between a molecule of this system and one of 'other', of the same
   * component index in both (the boxes of a Gibbs ensemble).
   *
   * The cell list of each system is refreshed for its slot; a caller that goes on editing the exchanged atoms (a
   * slot records the group id and scaling of its atom) applies the span again with 'cellListAtomsMoved'. Calling
   * it a second time with the same arguments undoes the exchange. A molecule carrying a cross-link can not change
   * system (the moves guarantee that): the call throws.
   */
  void exchangeMolecule(System& other, std::size_t selectedComponent, std::size_t molecule, std::size_t otherMolecule);

  /**
   * \brief Exchanges the configuration with 'other' (replica exchange).
   *
   * Everything that belongs to the positions changes systems: the adsorbate atoms with their dynamics, electric
   * fields and potentials, the molecule and rigid-group records, the molecule counts, the adsorbate charges and
   * degrees of freedom, the cross-link topology, the fractional-molecule state with its lambda bins, and the box
   * when there is no framework. Shared dipolar templates also exchange mobile framework atoms and groups.
   * The thermodynamic state, the force field, the learned biases, the move controls
   * and the statistics stay. The cell lists are invalidated; both systems need 'rebuildConfigurationDerivedState'
   * afterwards.
   */
  void exchangeConfiguration(System& other);

  /**
   * \brief Swaps the ensemble averages of two systems.
   *
   * For an exchange that moves the thermodynamic state between two systems and leaves the configurations where
   * they are (the lambda exchange of the parallel thermodynamic integration): the averages are those of a state,
   * so they move with it. Swapped are the block averages (energies, loadings, enthalpies, partial molar
   * properties, temperatures, pressure, box), the elastic-constant fluctuations, the radial distribution
   * functions, the density grid, the histograms and the molecule properties. The time series and correlation
   * functions (mean-squared displacement, autocorrelations, evolutions, movies) describe the trajectory of the
   * configuration and stay, as do the lambda histograms, which are binned by lambda already. The Widom averages
   * and the move statistics of every component, and the move statistics of the system, go with the state too.
   */
  void swapEnsembleAverages(System& other) noexcept;

  /**
   * \brief Exchanges what names and accompanies the atoms at two storage indices, leaving the atoms themselves
   * as they are: the tags (with their inverse entries), the dynamics and the stored electric field.
   *
   * For a move that has written exchanged coordinates into two slots, so that the physical atoms changed slots
   * while the slots kept their chemistry (double bridging: two chains exchange their tails).
   */
  void exchangeAtomTags(std::size_t atomA, std::size_t atomB);

  /// Throws when the polymer link table is activated: its group bookkeeping is laid out over the molecules at
  /// activation, so no molecule may be inserted, deleted, moved or exchanged afterwards ('operation' names the
  /// attempt). Called by every primitive above that changes the molecule layout.
  void checkPolymerLayoutIsFixed(std::string_view operation) const;

  /// Hands the lowest free tags, or new ones, to 'count' atoms just inserted at 'offset' of 'atomData'.
  void insertAtomTags(std::size_t offset, std::size_t count);
  /// Frees the tags of the 'count' atoms at 'offset' of 'atomData' (before their erase) and erases them.
  void eraseAtomTags(std::size_t offset, std::size_t count);
  /// Numbers the atoms afresh in storage order.
  void resetAtomTags();
  /// Rebuilds 'atomIndexOfTag' from 'atomTags' (a restart); throws when a tag is the free-tag marker.
  void rebuildAtomIndexOfTag();
  /// Throws when the tags are not distinct with 'atomIndexOfTag' their exact inverse.
  void checkAtomTags() const;

  /// Rewrites the molecule records and the per-atom molecule and component ids after the atom array changed size
  /// or order. The layout of the components before 'firstComponent' is unchanged by an insertion into or a
  /// deletion from a later one and is left alone.
  void updateMoleculeAtomInformation(std::size_t firstComponent = 0);
  void checkMoleculeIds();

  std::vector<Atom> randomConfiguration(RandomNumber& random, std::size_t selectedComponent,
                                        const std::span<const Atom> atoms);

  /**
   * \brief Generates an equilibrated ideal-gas molecule placed randomly in the simulation box.
   *
   * Produces a trial molecule at a uniformly random center-of-mass position in the box with a uniformly
   * random overall orientation. Rigid components use their fixed reference geometry. Flexible components
   * draw an internal conformation from the ideal-gas (intra-molecular) Boltzmann distribution
   * exp(-beta * U_intra) via equilibratedIdealGasConformation, so that the conventional (non-CBMC)
   * swap/CFCMC/Gibbs acceptance rules, which do not include the intra-molecular energy, sample the correct
   * distribution.
   *
   * \param random A random number generator instance.
   * \param selectedComponent The component to generate a molecule for.
   * \return A pair containing the equilibrated molecule and its corresponding atoms.
   */
  std::pair<Molecule, std::vector<Atom>> equilibratedIdealGasMoleculeRandomInBox(RandomNumber& random,
                                                                                 std::size_t selectedComponent);

  /// Same as 'equilibratedIdealGasMoleculeRandomInBox', but draws the starting-bead position from the component's
  /// pretabulated EnergyBiasGrid when active, returning {molecule, atoms, logImportanceWeight}.
  std::tuple<Molecule, std::vector<Atom>, double> equilibratedIdealGasMoleculeBiasedInBox(
      RandomNumber& random, std::size_t selectedComponent);

  /**
   * \brief Samples an ideal-gas (isolated) internal conformation of a flexible molecule.
   *
   * Runs a short Markov chain of CBMC reinsertion moves on an isolated scratch molecule (no framework, no
   * other molecules, no external field), so the growth samples only the intra-molecular potential. The
   * accepted conformation is therefore an unbiased draw from the ideal-gas Boltzmann distribution
   * exp(-beta * U_intra). The result is returned centered on its mass center. Rigid components (or those
   * with fewer than two atoms) return the reference geometry unchanged.
   *
   * \param random A random number generator instance.
   * \param selectedComponent The component to sample an internal conformation for.
   * \param singleTrialDirection Grow with one trial direction per step (the same distribution, see
   *        buildConformationReservoirs).
   * \return The sampled, mass-centered internal conformation.
   */
  std::vector<Atom> equilibratedIdealGasConformation(RandomNumber& random, std::size_t selectedComponent,
                                                     bool singleTrialDirection = false);

  /**
   * \brief Fills each flexible/semi-flexible component's ideal-gas conformation reservoir.
   *
   * For every component with more than one atom that is not fully rigid, draws a fixed number of
   * independent conformations from the ideal-gas Boltzmann distribution exp(-beta * U_intra) (via
   * equilibratedIdealGasConformation) and stores them in Component::conformationReservoir. The CBMC
   * internal Monte-Carlo seeds each grow from a random member, which decorrelates successive grows and
   * (together with the ring conformer-hopping move) samples every ring conformer. The reservoir seeds
   * the internal MC only; it does not enter any Rosenbluth weight. Built once at the system temperature
   * with a fixed local RNG so it does not perturb the simulation's random stream; a temperature change
   * (e.g. parallel tempering) would require rebuilding it. Because drivers that change the temperature
   * call this to rebuild, it first re-prepares the growth plans for the current 'beta'
   * (prepareGrowthPlans).
   */
  void buildConformationReservoirs();

  /**
   * \brief Prepares every component's cached CBMC growth plans for the system's current 'beta'
   * (Component::prepareGrowthPlans): fills the frozen base-coupling constants of the flexible attach
   * steps. Must run before the first grow, and again after any change of the temperature.
   */
  void prepareGrowthPlans();

  /**
   * \brief Fills each flexible component's recoil-growth openness reference conformations.
   *
   * When recoil growth is enabled, draws a few independent ideal-gas conformations per flexible
   * multi-atom component (via equilibratedIdealGasConformation, forced through the CBMC path) and
   * stores them in Component::recoilReferenceConformations. The recoil-growth open/closed test measures
   * every trial direction against the same growth step evaluated in these conformations (per-step
   * maximum energy), so molecules whose correctly grown chains carry unavoidable intramolecular strain
   * (crowded united-atom beads) are not rejected as 'closed'. Built once with a fixed local RNG so the
   * reference is a fixed constant of the run (grow and retrace share it; detailed balance holds).
   */
  void buildRecoilReferenceConformations();

  /**
   * \brief Works out the blocking pockets of the components that asked for them.
   *
   * A component with 'BlockingPockets' : 'auto' has its spheres measured from the framework here, for a probe
   * standing for the molecule, and the request is cleared once they are. This has to happen after the
   * framework is in place and before a single molecule is put anywhere, which is the whole of the reason it
   * is done by the system rather than by the reader: the spheres are a property of the framework, and the
   * framework does not exist while the components are being read.
   *
   * \throws std::runtime_error If a component asking for them has no framework or no atoms.
   */
  void computeAutomaticBlockingPockets();

  bool insideBlockedPockets(const Component& component, std::span<const Atom> molecule_atoms) const;

  /// Whether the decoupled fractional molecules (at zero scaling) that carry one of these dU/dlambda groups lie outside
  /// the blocking pockets. The pockets do not act on them before they couple.
  bool decoupledMoleculesOutsidePockets(std::initializer_list<std::uint8_t> groupIds) const;

  /**
   * \brief Samples the block averages of the thermodynamic properties of the current state.
   *
   * \param kineticEnergiesFromRunningEnergies When true the temperatures are formed from the kinetic energies
   *        stored in 'runningEnergies' (set by the molecular-dynamics step) instead of being recomputed from the
   *        velocities in 'moleculeData' / the atom dynamics. The GPU-resident integrator keeps the velocities on
   *        the device and only downloads them when the host needs them (every 'PrintEvery' cycles or for a
   *        per-step property), so the host velocities are stale in between; the kinetic energies of the step are
   *        reduced on the device and are current every cycle.
   */
  void sampleProperties(std::size_t systemId, std::size_t currentBlock, std::size_t currentCycle,
                        bool kineticEnergiesFromRunningEnergies = false, bool excessPressureIsCurrent = true);
  void samplePropertiesEvolution(std::size_t absoluteCurrentCycle);

  void writeCPUTimeStatistics(std::ostream& stream) const;

  /**
   * Molecular (center-of-mass) excess pressure: evaluates framework + intermolecular + Ewald site
   * forces (no intramolecular) into a scratch gradient buffer, then applies the atomic-to-molecular
   * virial correction. Does not mutate live AtomDynamics gradients used by MD.
   */
  // 'symmetrize' averages the off-diagonal pairs of the tensor (the reported pressure and the symmetric cell
  // modes). Without it the tensor is the derivative of the energy to the cell rate itself, element (row i, column
  // j) for the rate that moves coordinate i along the arm j: its antisymmetric part holds the torques on the
  // molecules, which the upper-triangular cell modes of the barostat have to see.
  [[nodiscard]] std::pair<EnergyStatus, double3x3> computeMolecularPressure(bool symmetrize = true);
  /// Refresh the MC pressure sample, with a scalar virial when selected. Full tensor callers keep
  /// computeMolecularPressure().
  void updateMolecularPressureForMC(double logVolumeStep = 1.e-5);
  [[nodiscard]] MBXEngine::Options::LocalEnergyModes mbxEffectiveLocalEnergyModes() const
  {
    const bool localWater =
        mbx.acceleration.localWaterClusters && !components.empty() && components.front().name == "h2o";
    return mbxScalarOptions(false).localEnergyModes(localWater);
  }

 private:
  [[nodiscard]] MBXEngine::Options mbxScalarOptions(bool directPolarizationOnly) const;
  [[nodiscard]] std::optional<double> waterIsotropicMBXVirial(double logVolumeStep, std::string_view& backend) const;
  std::pair<EnergyStatus, double3x3> computeMolecularPressureImpl(bool symmetrize, bool separateMBXVirial);
  /// 'updateMolecularPressureForMC' with MBX: the scalar virial of the strained cells, or the analytic one.
  void updateMBXPressureForMC(double logVolumeStep);
  /// Leaves the energy terms that MBX replaces out of 'pressureInfo' and adds the energy of MBX. Its gradients and
  /// virial are added as well, unless 'separateMBXVirial' is set or no pressure is reported.
  void addMBXMolecularPressure(std::pair<EnergyStatus, double3x3>& pressureInfo,
                               std::span<AtomDynamics> pressureDynamics, bool separateMBXVirial) const;

 public:
  /// True when the force-based RDF is enabled and should sample on this cycle.
  [[nodiscard]] bool forceBasedRDFSampleDue(std::size_t currentCycle) const;

  /**
   * Accumulate the Borgis force-based RDF from site gradients already stored in atomDynamics
   * (e.g. after an MD integrator force evaluation). Does not recompute forces.
   *
   * The estimator integrates over the positions of the sites that move. Molecular dynamics moves every site but the
   * lab-fixed ones of the framework. Monte Carlo ('movedByMoves') moves the sites that its moves displace: the
   * framework only with hybrid Monte Carlo, and a component only when a move works on it.
   */
  void sampleForceBasedRDFFromCurrentGradients(std::size_t currentCycle, std::size_t currentBlock,
                                               bool movedByMoves = false);

  /// Why the force-based RDF can not be computed for this system (its forces are not those of the sampled
  /// distribution), or nothing when it can.
  [[nodiscard]] std::optional<std::string> forceBasedRDFUnsupportedReason() const;

  /**
   * Evaluate full site gradients (framework + inter + Ewald + intramolecular) and sample the
   * force-based RDF. Use this on the MC path so flexible molecules get bonded forces in Borgis.
   */
  void sampleForceBasedRDFWithFullGradients(std::size_t currentCycle, std::size_t currentBlock);

  /**
   * Rigidly translate every molecule so its center of mass scales with the box, keeping internal geometry
   * fixed. Returns the scaled molecules and the scaled *molecule* atoms only (framework atoms excluded),
   * matching the molecule-atom spans expected by the inter-molecular and Ewald energy routines.
   */
  std::pair<std::vector<Molecule>, std::vector<Atom>> scaledCenterOfMassPositions(double scale) const;

  std::pair<std::vector<Molecule>, std::vector<Atom>> scaledCenterOfMassPositions(const SimulationBox& oldBox,
                                                                                  const SimulationBox& newBox) const;

  void writeComponentFittingStatus(std::ostream& stream, const std::vector<std::pair<double, double>>& rawData) const;

  void createExternalFieldInterpolationGrid(std::ostream& stream, std::size_t systemId);
  void createFrameworkInterpolationGrids(std::ostream& stream);
  void createEnergyBiasGrids(std::ostream& stream, bool verbose = true);
  void maybeRebuildEnergyBiasGridsAfterFrameworkMove();
  /// Whether the maps of the energy bias are kept a function of the current host ('EnergyBiasRebuildEvery' 1).
  [[nodiscard]] bool energyBiasGridsFollowHost() const;
  /// Whether this system and 'reference' would make the same maps of the energy bias from the same host.
  [[nodiscard]] bool makesSameEnergyBiasGridsAs(const System& reference) const;
  /// Whether the maps of 'holder' were made from the host and the box that this system has now.
  [[nodiscard]] bool hasHostOfEnergyBiasGrids(const System& holder) const;
  /// Makes maps that follow the host again when the host or the box is no longer the one they were made from.
  void synchronizeEnergyBiasGridsWithHost();
  /// Ends the adaptation of the maps to a moving host: one last rebuild from the current host, after which
  /// 'maybeRebuildEnergyBiasGridsAfterFrameworkMove' rebuilds only with 'EnergyBiasRebuildEvery' 1.
  void fixEnergyBiasGridsForProduction();

  /// The number of blocks the averages of the system are kept in.
  std::size_t numberOfBlocks() const { return averageEnergies.numberOfBlocks; }

  /// Whether the system, its components and its reactions all keep their statistics in this number of blocks.
  bool hasNumberOfBlocks(std::size_t numberOfBlocks) const;

  /// Sizes the averages and the sampled properties of the system, of its components and of its reactions for
  /// another number of blocks. What is not sized for it yet is made anew, without the samples taken so far; the
  /// settings are kept. A driver has one number of blocks, and a sample of a later block written to statistics
  /// of fewer blocks went past their end.
  void setNumberOfBlocks(std::size_t numberOfBlocks);

  void setThermostat(const std::optional<Thermostat>& thermo);
  void setThermobarostat(const std::optional<Thermobarostat>& barostat);

  void setSamplePDBMovie(const std::optional<SampleMovie>& movie);
  void updateSamplePDBMovie(std::size_t systemId, std::size_t currentCycle);

  void setNumberOfMoleculesHistogram(const std::optional<PropertyNumberOfMoleculesHistogram>& hist);
  void setAverageEnergyHistogram(const std::optional<PropertyEnergyHistogram>& hist);
  void setPropertyDensityGrid(const std::optional<PropertyDensityGrid>& grid);

  void setPropertyNumberOfMoleculesEvolution(std::optional<PropertyNumberOfMoleculesEvolution> property);
  void setPropertyVolumeEvolution(std::optional<PropertyVolumeEvolution> property);
  void setPropertyConservedEnergyEvolution(std::optional<PropertyConservedEnergyEvolution> property);

  void setPropertyConventionalRDF(const std::optional<PropertyConventionalRadialDistributionFunction>& rdf);
  void setPropertyRDF(const std::optional<PropertyRadialDistributionFunction>& rdf);
  /// Sets the MD time step, also of the thermostat, the thermobarostat and the correlation functions that were set
  /// up with the time step before (each keeps a copy of it).
  void setTimeStep(double dt);
  void setPropertyMSD(const std::optional<PropertyMeanSquaredDisplacement>& msd);
  void setPropertyVACF(const std::optional<PropertyVelocityAutoCorrelationFunction>& vacf);
  void setPropertyRadicalWaitingTimes(const std::optional<PropertyRadicalWaitingTimes>& property);
  void setPropertyPolymerChains(const std::optional<PropertyPolymerChains>& property);

  /// Creates the intra-molecular analyses requested by the components (their 'moleculePropertiesSettings',
  /// 'moleculeShapeSettings', 'moleculeBackboneSettings' and 'endToEndACFSettings'): the molecule-properties
  /// histograms, the shape descriptors, the backbone statistics and the end-to-end autocorrelation function.
  /// Call once the components, the molecules and the time step are known; throws when a component asks for an
  /// analysis it cannot support (e.g. the autocorrelation function without end-to-end atoms).
  /// 'timeAxisInPicoseconds' selects the lag axis of the autocorrelation function: the MD time step for the
  /// molecular-dynamics drivers, cycles for the Monte Carlo drivers (where 'timeStep' is meaningless).
  void initializeMoleculeProperties(std::size_t numberOfBlocks, bool timeAxisInPicoseconds);

  /// The same for a system that an earlier driver has run: each of the four analyses is kept, with what it has
  /// sampled, when the system holds it with the settings the components have now, is made again when a setting of
  /// a component was changed, added or taken away, and is dropped when no component asks for it any more. The
  /// autocorrelation function is made again as well when its lag axis is of the other kind of driver (cycles
  /// against picoseconds: lags of Monte Carlo cycles and of time are not one function) or the numbers of molecules
  /// have changed.
  void completeMoleculeProperties(std::size_t numberOfBlocks, bool timeAxisInPicoseconds);

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const System& s);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, System& s);
  static Archive<std::ifstream>& readArchive(Archive<std::ifstream>& archive, System& s, bool forMinimization);
  /// The MBX part of the binary restart (mbx/system_mbx.cpp). Without 'stored' (a restart of RASPA 3.1.0) the MBX
  /// state is set to its defaults.
  void writeMBXArchive(Archive<std::ofstream>& archive) const;
  void readMBXArchive(Archive<std::ifstream>& archive, bool inArchive, bool forMinimization);
  void releaseMBXCachesForCheckpoint() const;

  nlohmann::json moleculeCoordinatesJSON() const;
  void writeProductionFrame(std::size_t systemId, std::size_t completedCycle) const;
  void writeRestartFile(std::size_t systemId);

  std::string repr() const;
};
