module;

export module component;

import std;

import stringutils;
import archive;
import randomnumbers;
import int3;
import double3;
import double4;
import simd_quatd;
import averages;
import atom;
export import bond_dipole_definition;
import molecule;
import forcefield;
import property_lambda_probability_histogram;
import simulationbox;
import property_widom;
import property_gibbs_widom;
import move_statistics;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import mc_moves_cputime;
import bond_potential;
import urey_bradley_potential;
import bend_potential;
import inversion_bend_potential;
import out_of_plane_bend_potential;
import torsion_potential;
import bond_bond_potential;
import bond_bend_potential;
import bond_torsion_potential;
import bend_bend_potential;
import bend_torsion_potential;
import cmap_potential;
import van_der_waals_potential;
import coulomb_potential;
import intra_molecular_potentials;
import chiral_center;
import connectivity_table;
import intra_molecular_exclusions;
import cross_links;
import reactive_group;
export import fragment;
export import fragment_graph;
export import cbmc_growth_plan;
import cbmc_closure_guide;
import cbmc_lookahead_guide;
import json;
import cbmc_statistics;
export import molecule_property_settings;

/**
 * \brief Represents a component within the simulation system.
 *
 * The Component struct encapsulates all properties and behaviors associated with a
 * simulation component, such as adsorbates or cations. It includes various physical
 * properties, molecular structures, and simulation parameters necessary for conducting
 * simulations. The struct provides constructors for initializing components from files
 * or programmatically and includes methods for computing physical properties and
 * manipulating molecular positions.
 */
export struct Component
{
  /**
   * \brief Enumeration of component types.
   */
  enum class Type : std::size_t
  {
    Adsorbate = 0,  ///< Represents an adsorbate component.
    Cation = 1      ///< Represents a cation component.
  };

  /**
   * \brief Enumeration of molecular shapes.
   */
  enum class Shape : std::size_t
  {
    NonLinear = 0,  ///< Non-linear molecular shape.
    Linear = 1,     ///< Linear molecular shape.
    Point = 2       ///< Point-particle molecular shape.
  };

  enum class Chirality : std::size_t
  {
    NoChirality = 0,
    S_Chiral = 1,
    R_Chiral = 2
  };

  /**
   * \brief Default constructor for the Component struct.
   *
   * Initializes a Component object with default values.
   */
  Component();

  /**
   * \brief Constructs a Component from a file.
   *
   * Initializes a Component by reading data from a specified file, using the provided
   * force field and simulation parameters.
   *
   * \param type The type of the component (Adsorbate or Cation).
   * \param currentComponent The current component ID.
   * \param forceField The force field used for parsing atom types and interactions.
   * \param componentName The name of the component.
   * \param fileName Optional filename containing component data.
   * \param numberOfBlocks The number of simulation blocks.
   * \param numberOfLambdaBins The number of lambda bins for scaling.
   * \param systemProbabilities Move probabilities for the Monte Carlo simulation.
   * \param fugacityCoefficient Optional fugacity coefficient.
   * \param thermodynamicIntegration Flag indicating if thermodynamic integration is used.
   *
   * \throws std::runtime_error If the component file cannot be read or parsed.
   */
  Component(Component::Type type, std::size_t componentId, const ForceField &forceField,
            const std::string &componentName, std::optional<const std::string> fileName, std::size_t numberOfBlocks,
            std::size_t numberOfLambdaBins, const MCMoveProbabilities &systemProbabilities = MCMoveProbabilities(),
            std::optional<double> fugacityCoefficient = std::nullopt,
            bool thermodynamicIntegration = false) noexcept(false);

  /**
   * \brief Constructs a Component programmatically.
   *
   * Initializes a Component with specified physical properties and molecular structure.
   *
   * \param forceField The force field used for defining atom properties.
   * \param componentName The name of the component.
   * \param T_c The critical temperature of the component.
   * \param P_c The critical pressure of the component.
   * \param w The acentric factor of the component.
   * \param atomList A list of atoms defining the component's molecular structure.
   * \param numberOfBlocks The number of simulation blocks.
   * \param numberOfLambdaBins The number of lambda bins for scaling.
   * \param systemProbabilities Move probabilities for the Monte Carlo simulation.
   * \param fugacityCoefficient Optional fugacity coefficient.
   * \param thermodynamicIntegration Flag indicating if thermodynamic integration is used.
   * \param blockingPockets Blocking pockets of the component.
   * \param rigidBodies The atoms that move as one rigid unit, as 'RigidBodies' of a molecule file: every atom that
   *        is not listed is a flexible fragment of its own. Without rigid bodies a component without bond
   *        potentials is a single rigid body, and one with bond potentials is fully flexible.
   * \param intra14VanDerWaalsScaling Scaling of the van der Waals interaction of the 1-4 pairs.
   * \param intra14ChargeChargeScaling Scaling of the Coulomb interaction of the 1-4 pairs.
   *
   * \throws std::runtime_error If pseudo-atoms are not recognized or data is invalid.
   */
  Component(const ForceField &forceField, std::string componentName, double T_c, double P_c,
            double w, std::vector<Atom> definedAtoms, const ConnectivityTable &connectivityTable,
            const Potentials::IntraMolecularPotentials &intraMolecularPotentials, std::size_t numberOfBlocks,
            std::size_t numberOfLambdaBins, const MCMoveProbabilities &particleProbabilities = MCMoveProbabilities(),
            std::optional<double> fugacityCoefficient = std::nullopt,
            bool thermodynamicIntegration = false, std::vector<double4> blockingPockets = {},
            std::vector<std::vector<std::size_t>> rigidBodies = {}, double intra14VanDerWaalsScaling = 0.0,
            double intra14ChargeChargeScaling = 0.0) noexcept(false);

  std::uint64_t versionNumber{2};  ///< Version number for serialization.

  Type type{0};  ///< Type of the component (Adsorbate or Cation).

  std::string name{};                         ///< Name of the component.
  std::optional<std::string> filenameData{};  ///< Optional filename containing component data.
  std::string filename{};                     ///< Filename associated with the component.


  bool rigid{true};                             ///< Flag indicating if the component is rigid.
  std::size_t translationalDegreesOfFreedom{};  ///< Number of translational degrees of freedom.
  std::size_t rotationalDegreesOfFreedom{};     ///< Number of rotational degrees of freedom.

  /// A holonomic distance constraint of molecular dynamics: beads 'a' and 'b' are kept 'length' apart.
  struct DistanceConstraint
  {
    std::size_t a{};
    std::size_t b{};
    double length{};
  };
  /// The distance constraints that molecular dynamics imposes with SHAKE/RATTLE: the FIXED bonds, the FIXED
  /// Urey-Bradley distances, and the FIXED or RIGID bends between two FIXED bonds (as the 1-3 distance that closes
  /// the triangle). Terms inside one rigid fragment are held by the rigid body and are not listed. Built by
  /// 'buildDistanceConstraints'; Monte Carlo keeps the same terms through its moves and does not read the list.
  std::vector<DistanceConstraint> distanceConstraints{};
  /// The FIXED and RIGID terms that are no distance constraint between flexible atoms (a bend with a flexible arm,
  /// a torsion, a term between a rigid fragment and an atom outside it): molecular dynamics cannot hold them and
  /// refuses the component, see 'requireSupportedDynamicsConstraints'.
  std::vector<std::string> unsupportedDynamicsConstraints{};
  /// The number of degrees of freedom the distance constraints remove (subtracted from the translational ones):
  /// the number of independent constraints, the rank of their Jacobian at a generic conformation.
  std::size_t numberOfConstrainedDegreesOfFreedom{};
  double constraintTolerance{1.0e-8};            ///< Relative tolerance of the constrained lengths (and velocities).
  std::size_t constraintMaximumIterations{500};  ///< Iteration limit of SHAKE and of RATTLE per molecule and step.

  /// Derives 'distanceConstraints' from the intramolecular potentials and the fragment graph, and sets the
  /// degrees of freedom of a non-rigid component (those of its atoms and rigid fragments, less the constraints).
  void buildDistanceConstraints();
  /// Throws when the component has FIXED or RIGID terms that molecular dynamics cannot hold as constraints.
  void requireSupportedDynamicsConstraints() const;

  double criticalTemperature{0.0};  ///< Critical temperature of the component [K].
  double criticalPressure{0.0};     ///< Critical pressure of the component [Pa].
  double acentricFactor{0.0};       ///< Acentric factor of the component [-].
  double molFraction{1.0};          ///< Mole fraction of the component [-].
  bool swappable{false};            ///< Flag indicating if the component is swappable.
  double partialPressure{0.0};      ///< Partial pressure of the component [Pa].

  double totalMass{0.0};                        ///< Total mass of the component [kg].
  std::optional<double> fugacityCoefficient{};  ///< Optional fugacity coefficient [-].
  double amountOfExcessMolecules{0.0};          ///< Amount of excess molecules [-].
  /// The volume [A^3] of the box that the excess molecules were computed for, set with them by the equation of state.
  /// The excess of an average is scaled from this volume to its own. Zero: not known (a component of which the
  /// excess was not computed, or one of a restart file of RASPA 3.1.0), the reference volume of the system is used.
  double excessReferenceVolume{0.0};
  double bulkFluidDensity{0.0};                 ///< Bulk fluid density [kg/m³].
  double compressibility{0.0};                  ///< Compressibility of the component [-].

  std::optional<double> idealGasRosenbluthWeight{};  ///< Optional ideal gas Rosenbluth weight [-].
  /// How an ideal-gas Rosenbluth weight that was not given but computed was got: from grows of the isolated
  /// molecule at the start of the run ('Preparation::prepareIdealGasRosenbluthWeights'), or, with no grows, from the
  /// one conformation of a rigid molecule or a single atom, whose weight is known and takes the place of one that was
  /// given. Empty for a weight that was given. A computed weight belongs to its temperature and is computed again at
  /// another.
  struct IdealGasRosenbluthWeightEstimate
  {
    double temperature{0.0};       ///< The temperature the weight was computed at [K].
    /// The logarithm of the weight. The weight of a long chain or a low temperature is not a double (ln W beyond
    /// -745 or 709): 'idealGasRosenbluthWeight' is then zero or infinite, and the moves use this.
    double logRosenbluthWeight{0.0};
    double relativeError{0.0};     ///< The standard error of the mean weight over the mean weight [-].
    std::size_t numberOfGrows{0};  ///< The number of grows the weight is the mean of.
    bool converged{false};         ///< Whether the error came below the tolerance.
  };
  std::optional<IdealGasRosenbluthWeightEstimate> idealGasRosenbluthWeightEstimate{};
  /// The logarithm of the ideal-gas Rosenbluth weight, zero without one: what the acceptance rules add and subtract.
  /// A computed weight gives the logarithm it was computed as (the weight itself may have under- or overflowed);
  /// a weight that was given, or set after it was computed, gives its own logarithm.
  double logIdealGasRosenbluthWeight() const
  {
    if (!idealGasRosenbluthWeight.has_value()) return 0.0;
    // (compared as bits: for a chain whose weight overflows both sides are infinite, and a comparison of
    // infinities is not defined under the fast-math flags)
    if (idealGasRosenbluthWeightEstimate.has_value() &&
        std::bit_cast<std::uint64_t>(idealGasRosenbluthWeight.value()) ==
            std::bit_cast<std::uint64_t>(std::exp(idealGasRosenbluthWeightEstimate->logRosenbluthWeight)))
    {
      return idealGasRosenbluthWeightEstimate->logRosenbluthWeight;
    }
    return std::log(idealGasRosenbluthWeight.value());
  }
  /// The standard error of the mean over the mean to which a weight that is not given is computed
  /// ('IdealGasRosenbluthWeightTolerance'); without it, that of 'Preparation::IdealGasSettings'.
  std::optional<double> idealGasRosenbluthWeightTolerance{};
  /// The ideal-gas Rosenbluth weights of a temperature ladder, one per temperature of the ladder (in its order):
  /// the weight is the average over the intramolecular Boltzmann distribution and depends on the temperature. A
  /// driver that replicates one system over a ladder gives each replica its own
  /// ('Preparation::prepareIdealGasReferences').
  std::vector<double> idealGasRosenbluthWeightLadder{};
  /// The logarithm of what divides beta f in the activity the insertions of a flexible molecule sample in
  /// configuration space, pi ~ (beta f e^{-L})^N e^{-beta U}: the ideal-gas Rosenbluth weight times the
  /// normalization of the bonded distributions the growth draws from, which is the intramolecular configuration
  /// integral of the molecule when the weight is the right one. Known up to a constant that the temperatures of
  /// one ladder share; it is what an exchange of configurations with different molecule counts, and a reweighting,
  /// between two temperatures need. Set by 'Preparation::prepareIdealGasReferences'.
  std::optional<double> logInsertionNormalization{};
  /// The free energy it takes to couple the charges of the isolated flexible molecule under a finite-cutoff charge
  /// method: the part of the free energy along a lambda path of this component that the ideal-gas molecule has as
  /// well ('System::isolatedChargeFreeEnergy'). Set by 'Preparation::prepareIdealGasRosenbluthWeights' and
  /// 'Preparation::prepareIdealGasReferences' at the temperature and the Coulomb cut-off of the system; zero for a
  /// component without fractional molecules, and for a rigid one, whose energy is taken from its atoms.
  double isolatedChargeFreeEnergy{0.0};
  std::optional<double> idealGasEnergy{};            ///< Optional ideal gas energy [J].
  /// The ideal-gas energies of a temperature ladder [J], one per temperature of the ladder (in its order): the mean
  /// intramolecular energy of a flexible molecule in the ideal gas depends on the temperature. A driver that
  /// replicates one system over a ladder gives each replica its own ('Preparation::prepareIdealGasEnergies').
  std::vector<double> idealGasEnergyLadder{};

  /// Probe cross-section for BET surface area [Å²]. Required with 'ComputeBET'.
  std::optional<double> crossSection{};
  /// Liquid molar volume for Gurvich packing and t-plot [Å³ / molecule]. Required with 'ComputeBET'.
  std::optional<double> liquidVolume{};
  /// Saturation pressure P0 for relative-pressure BET [Pa]. Required with 'ComputeBET'.
  std::optional<double> saturationPressure{};

  /// Partner component index for distance-biased ion-pair GCMC (Orkoulas & Panagiotopoulos).
  std::optional<std::size_t> pairComponentId{};
  /// Maximum ion-pair separation R_max for distance-biased pair insertion/deletion [m].
  std::optional<double> maximumPairDistance{};

  /// Satellite component indices for group GCMC (one entry per satellite molecule, repetitions
  /// allowed, e.g. {1, 1} inserts two molecules of component 1 together with one molecule of this
  /// component). The molecule of this component is placed at a random position; every satellite is
  /// placed with its starting bead inside a sphere of radius 'maximumGroupDistance' around it.
  std::vector<std::size_t> groupComponentIds{};
  /// Maximum satellite separation R_max from the central molecule for group insertion/deletion [m].
  std::optional<double> maximumGroupDistance{};

  /// Discrete candidate positions for the tethered proton-hop move, grouped per tethering site (e.g. the four
  /// oxygens around one framework Al). Each inner vector holds the fractional coordinates (in the
  /// simulation box) of the sites belonging to one group; a proton always occupies one site of its
  /// group and the move relocates it uniformly among that group's sites. Empty when the move is
  /// unused.
  std::vector<std::vector<double3>> tetheredProtonHopSiteGroups{};

  // Input diagnostic only. Component-level charge overrides are explicit too.
  std::optional<std::size_t> missingChargeType{};
  double netCharge{0.0};                                ///< Net charge of the component [e].
  std::size_t startingBead{0};                          ///< Starting bead index for simulations.
  /// Optional per-component override of 'UseEnergyBias' from 'Components[]' in simulation.json.
  std::optional<bool> useEnergyBias{};

  // Fraction of pivot-move attempts that randomize the rotation angle completely (uniform in
  // [-pi, pi]) instead of perturbing it within the adaptive window. Sampling both length scales is
  // robustly more efficient than either alone: small steps relax dense (collapsed) states, full
  // randomizations decorrelate expanded states and escape local minima (Vitalis & Pappu, Methods
  // 2009). The two channels have separate acceptance statistics, so the randomizations do not bias
  // the adaptive maximum angle.
  double pivotRandomizationFraction{0.2};  ///< Fraction of pivot attempts with a fully random angle.
  // Configurational-bias pivot: number of trial angles 'k' among which the rotation angle is
  // selected with Rosenbluth weights (k = 1 is the plain pivot), and the fraction of attempts that
  // draw the trial angles from the full circle instead of the adaptive window. The bias pays off
  // for the large rotations, so the randomization fraction defaults higher than for the plain pivot.
  std::size_t pivotCBMCNumberOfTrialAngles{10};  ///< Number of trial angles of the CBMC pivot.
  double pivotCBMCRandomizationFraction{0.5};    ///< Fraction of CBMC-pivot attempts with trial angles in [-pi, pi].
  /// Number of complete trial molecules M of the multiple-try moves (SwapMultiTrialCBMC,
  /// ReinsertionMultiTrialCBMC, GibbsSwapMultiTrialCBMC); M = 1 reduces them to the ordinary CBMC moves.
  std::size_t numberOfTrialMolecules{10};
  // Fraction of crankshaft-move attempts that randomize the rotation angle completely (uniform in
  // [-pi, pi]) instead of perturbing it within the adaptive window; same rationale as
  // 'pivotRandomizationFraction'.
  double crankshaftRandomizationFraction{0.2};  ///< Fraction of crankshaft attempts with a fully random angle.
  // Maximum number of atoms in the rotated segment of a crankshaft unit. Small segments carry small
  // lever arms and accept at large angles; without a cap the unit list of a long chain would be
  // dominated by large segments with poor acceptance, which would also drag the shared adaptive
  // angle window down for the useful small segments.
  std::size_t crankshaftMaxSegmentSize{4};  ///< Maximum size of the rotated segment of a crankshaft unit.
  // Fraction of concerted-rotation attempts that randomize the driver angle completely (uniform in
  // [-pi, pi]) instead of perturbing it within the adaptive window; same rationale as
  // 'pivotRandomizationFraction'.
  double concertedRotationRandomizationFraction{0.2};  ///< Fraction of ConRot attempts with a fully random driver.
  // Fraction of bead-flip attempts that randomize the rotation completely (uniform angle in
  // [-pi, pi] about the neighbour axis, or a uniform bond direction for a terminal bead) instead of
  // perturbing it within the adaptive window; same rationale as 'pivotRandomizationFraction'.
  double beadFlipRandomizationFraction{0.2};  ///< Fraction of bead-flip attempts with a full randomization.

  using BondDipole = BondDipoleDefinition;
  std::vector<BondDipole> bondDipoles{};

  std::vector<std::pair<Atom, double>> definedAtoms{};  ///< List of defined atoms and their masses.

  /// The masses of the force field's pseudo-atoms by type (ForceField::pseudoAtoms[].mass), so that the mass of
  /// an atom can follow its current type: a reaction of the Polymerization driver retypes atoms
  /// (PolymerLinkTable::retype, which also updates Molecule::mass), and the dynamics of a flexible molecule use
  /// the mass of the atom's current pseudo-atom. For an atom of the component's own type this is
  /// 'definedAtoms[i].second'.
  std::vector<double> pseudoAtomMasses{};

  /// The mass of bead 'index' of a molecule of this component whose current atom is 'atom': the pseudo-atom mass
  /// of the atom's type ('definedAtoms[index].second' when the table does not cover the type).
  double atomMass(std::size_t index, const Atom &atom) const
  {
    const std::size_t type = static_cast<std::size_t>(atom.type);
    return type < pseudoAtomMasses.size() ? pseudoAtomMasses[type] : definedAtoms[index].second;
  }

  double3 inertiaVector{};         ///< Inertia vector of the component.
  double3 inverseInertiaVector{};  ///< Inverse of the inertia vector.
  Shape shapeType;                 ///< Shape type of the molecule.
  std::vector<Atom> atoms{};       ///< List of atoms in the component.

  ConnectivityTable connectivityTable{};                            ///< Connectivity table for the component.
  /// The internal potentials: the bonded terms and, as 'intraMolecularPotentials.exclusions', the non-bonded
  /// exclusion topology (the 1-2, 1-3 and same-rigid-fragment pairs that do not interact through the pair
  /// potentials, every pair for a rigid molecule, and the 1-4 pairs with their scaling). The non-excluded pairs are
  /// implicit (enumerated, not stored); the explicit pair lists of the potentials are empty for a component.
  Potentials::IntraMolecularPotentials intraMolecularPotentials{};

  double intra14VanDerWaalsScaling{0.0};   ///< Scaling of the van der Waals interaction of the 1-4 pairs.
  double intra14ChargeChargeScaling{0.0};  ///< Scaling of the Coulomb interaction of the 1-4 pairs.

  /// Atoms of this molecule that can form cross-links (inter-molecular bonds owned by the system's
  /// CrossLinkTable). Read from the component's 'ReactiveSites'. Empty for ordinary components.
  std::vector<ReactiveSite> reactiveSites{};

  /// Reactive functional groups of this molecule for the reaction rules of the 'Polymerization' driver (the
  /// bonds formed are owned by the system's PolymerLinkTable). Read from the component's 'ReactiveGroups';
  /// independent of 'ReactiveSites'. Empty for ordinary components.
  std::vector<ReactiveGroup> reactiveGroups{};

  /// The fragment decomposition of the molecule and its deterministic CBMC growth structure. Every
  /// molecule has one: a fully flexible molecule is all single-atom fragments, a fully rigid molecule
  /// is a single fragment covering all atoms, and a semi-flexible molecule mixes rigid-body fragments
  /// with single-atom (flexible) fragments. Flexible rings (simple, fused, or bridged) appear as the
  /// closure bonds of the graph. Replaces RASPA2's 'MoleculeGroup'/'atomGroupIds'.
  FragmentGraph fragmentGraph{};
  // Reservoir of independent ideal-gas conformations of this component, each an unbiased draw from
  // exp(-beta * U_intra) produced by 'System::equilibratedIdealGasConformation'. It seeds the CBMC
  // internal Monte-Carlo that samples a step's base conformation: that MC only sees the bonded
  // energy, so it cannot relax a self-overlapping cold seed, and a single shared warm start would
  // couple successive grows and (for rings) get stuck in one pucker basin. Drawing an independent,
  // well-mixed member per grow removes that correlation and, together with the ring conformer-hopping
  // move, samples every conformer. The seed only sets the starting point of the internal MC (which
  // still defines the sampled distribution), so no Rosenbluth bookkeeping depends on it. Built once
  // per component at the system temperature (see 'System::buildConformationReservoirs'); empty for
  // fully rigid or single-atom components, and empty during its own construction so the grows that
  // fill it cold-start. Not serialized (a restart rebuilds it) and not thread-shared.
  mutable std::vector<std::vector<Atom>> conformationReservoir{};
  // A few equilibrated ideal-gas conformations used as the energy reference of the recoil-growth
  // open/closed test: a trial direction's openness is measured against the same growth step evaluated
  // in these conformations (per-step maximum), so a molecule whose best placements carry intrinsic
  // positive non-bonded strain (crowded united-atom beads, intramolecular charges) still tests 'open'
  // where a correctly grown chain must pass. Built once at setup with a fixed local RNG (a fixed
  // constant during the run, so grow and retrace share it and detailed balance is unaffected); empty
  // for rigid/single-atom components and when recoil growth is disabled. Not serialized (a restart
  // rebuilds it) and not thread-shared.
  std::vector<std::vector<Atom>> recoilReferenceConformations{};
  // Persistent scratch conformation of a flexible molecule grown in isolation (ideal-gas), i.e. drawn
  // from exp(-beta * U_intra). Kept between calls so the CBMC reinsertion Markov chain that produces
  // equilibrated ideal-gas conformations (System::equilibratedIdealGasConformation) stays warm.
  // Derived scratch state: not serialized (re-seeded from the reference geometry after a restart).
  mutable std::vector<Atom> grownIdealGasAtoms{};
  std::vector<std::vector<std::size_t>> partialReinsertionFixedAtoms{};
  // The repeat units of a periodic chain molecule ('RepeatUnits' in the molecule JSON): an ordered
  // partition of the atoms into monomer blocks (backbone plus side group), used by the reptation
  // move. Validated at parse time to be shift-periodic: identical pseudo-atom types and charges per
  // block slot, and connectivity, intramolecular potential terms and rigid fragments that map onto
  // themselves under the one-unit shift. Empty when the molecule declares no repeat units; the
  // reptation move then rejects immediately.
  std::vector<std::vector<std::size_t>> repeatUnits{};
  // The two atoms whose distance is the molecule's end-to-end distance (sampled by the
  // molecule-properties histograms). Explicitly set with 'EndToEndAtoms' in the molecule JSON;
  // otherwise inferred: for a chain declared with 'RepeatUnits' the backbone entry bead of the
  // first unit and the backbone exit bead of the last unit (side chains never qualify), else the
  // endpoints of the topological diameter of the bond graph (the chain termini of a linear
  // molecule). Nullopt for rigid or single-bead molecules.
  std::optional<std::array<std::size_t, 2>> endToEndAtoms{};

  /// The backbone of the molecule: the atoms on the shortest topological path between the
  /// 'endToEndAtoms', in order from the first end to the second. Empty when the molecule has no
  /// end-to-end atoms (rigid or single-bead molecules). Shared by the bridging moves and the
  /// backbone-statistics sampling.
  std::vector<std::size_t> backboneAtoms() const;
  // Cache of CBMC growth plans keyed by the set of already-placed beads. A plan is deterministic
  // (it depends only on the molecule's topology and the placed set), and building one filters the
  // intramolecular potentials per step, so the plans for the common placed sets (the starting bead
  // and the partial-reinsertion fixed sets) are built once and reused for every grow and retrace.
  // Derived data: rebuilt on demand, never serialized. Marked 'mutable' so retraces on a
  // 'const Component&' can populate it.
  mutable std::map<std::vector<std::size_t>, std::vector<CBMC::GrowStep>> growthPlanCache{};
  // The inverse temperature the cached plans' base-coupling constants were prepared for (see
  // 'prepareGrowthPlans'); nullopt until the system prepares the component. The memo shares one
  // frozen estimate among congruent steps of all plans of this component. Derived data, not
  // serialized: a restart re-prepares at setup.
  mutable std::optional<double> growthPlanBeta{};
  mutable std::map<std::string, CBMC::BaseCouplingConstants> baseCouplingConstantsMemo{};
  // The closure-guide tables of fixed-endpoint regrowth (see cbmc_closure_guide), memoised per path
  // signature for the same 'growthPlanBeta'; shared by every plan of the component. Not serialized.
  mutable std::map<std::string, std::shared_ptr<const CBMC::ClosureGuideTable>> closureGuideMemo{};
  // The lookahead-guide tables of the torsion-spin selection (see cbmc_lookahead_guide), memoised per
  // model signature for the same 'growthPlanBeta'; shared by every plan of the component. Not serialized.
  mutable std::map<std::string, std::shared_ptr<const CBMC::LookaheadGuideTable>> lookaheadGuideMemo{};
  // Per-plan recoil-growth openness reference (see 'recoilReferenceStepEnergies'), keyed like the
  // plan cache. Derived from 'recoilReferenceConformations' and the plan; dropped when either
  // changes. Not serialized.
  mutable std::map<std::vector<std::size_t>, std::vector<double>> recoilReferenceStepEnergiesCache{};

  /// A valid pivot axis of the molecule together with the atoms that rotate about it. The bond is
  /// not part of a ring, not interior to a rigid fragment, and the rotated set (the smaller of the
  /// two molecule parts hanging off the bond, chosen deterministically) is non-empty.
  struct PivotBond
  {
    std::array<std::size_t, 2> bond{};        ///< The two atoms defining the rotation axis.
    std::vector<std::size_t> rotatedAtoms{};  ///< The atoms rotated about the axis (the smaller side).
  };
  // Cache of the valid pivot bonds used by the pivot move. Derived data: rebuilt on demand from the
  // connectivity table and the fragment graph, never serialized. Marked 'mutable' so the pivot move
  // can populate it on a 'const Component&'.
  mutable std::optional<std::vector<PivotBond>> pivotBondsCache{};

  /// A valid crankshaft unit of the molecule: two anchor atoms defining the rotation axis and the
  /// connected segment between them (attached to the rest of the molecule only through the two
  /// anchors) that rotates about it. The segment has at most 'crankshaftMaxSegmentSize' atoms and
  /// every rigid fragment lies entirely inside or entirely outside it.
  struct CrankshaftUnit
  {
    std::array<std::size_t, 2> axis{};        ///< The two anchor atoms defining the rotation axis.
    std::vector<std::size_t> rotatedAtoms{};  ///< The segment rotated about the axis.
  };
  // Cache of the valid crankshaft units used by the crankshaft move. Derived data: rebuilt on
  // demand from the connectivity table and the fragment graph, never serialized. Marked 'mutable'
  // so the crankshaft move can populate it on a 'const Component&'.
  mutable std::optional<std::vector<CrankshaftUnit>> crankshaftUnitsCache{};

  /// A concerted-rotation window (Dodd, Boone and Theodorou, Mol. Phys. 78, 961 (1993)): a backbone
  /// path a0-a1-a2-a3-a4-a5-a6-a7 of the bond graph, optionally continued by a8 (any further
  /// neighbour of a7). The driver rotates a2 about the a0-a1 axis, the trimer a3, a4, a5 is
  /// re-bridged onto the fixed a6, a7; a0, a1, a6, a7, a8 and everything outside the window keep
  /// their positions. Side groups hanging off a2 ... a5 move rigidly with the local frame of their
  /// backbone atom.
  struct ConcertedRotationWindow
  {
    std::array<std::size_t, 8> backbone{};                  ///< a0 ... a7.
    std::optional<std::size_t> a8{};                        ///< A neighbour of a7 other than a6, if any.
    std::array<std::vector<std::size_t>, 4> substituents{};  ///< Side-group atoms carried by a2 ... a5.
  };
  // Cache of the valid concerted-rotation windows. Derived data, never serialized; 'mutable' so the
  // move can populate it on a 'const Component&'.
  mutable std::optional<std::vector<ConcertedRotationWindow>> concertedRotationWindowsCache{};

  /// The backbone decomposition used by the connectivity-altering bridging moves (double bridging
  /// and intramolecular double rebridging; Karayiannis, Mavrantzas and Theodorou, Phys. Rev. Lett.
  /// 88, 105503 (2002), J. Chem. Phys. 117, 5465 (2002)). The molecule is viewed as an ordered
  /// sequence of backbone units, each a backbone atom together with the side-group atoms hanging off
  /// it. A bridging site 's' denotes the trimer of units s+1, s+2, s+3, anchored on the dimer
  /// (s-1, s) upstream and the dimer (s+4, s+5) downstream (unit s+6, when present, is the third
  /// downstream atom of the closure chart). Only acyclic molecules with a backbone of at least seven
  /// units have sites.
  struct BridgingTopology
  {
    struct Unit
    {
      std::size_t backboneAtom{};            ///< The backbone atom of the unit.
      std::vector<std::size_t> sideAtoms{};  ///< Side-group atoms in breadth-first order from the backbone atom.
    };
    std::vector<Unit> units{};            ///< The units in backbone order.
    std::vector<std::size_t> unitOfAtom{};  ///< Maps each atom to its unit.
    /// Valid trimer sites 's' of the double-bridging move (the same site is used on both chains,
    /// which keeps every chain length unchanged).
    std::vector<std::size_t> sites{};
    /// Valid site pairs (a, b), b >= a + 5, of the intramolecular double rebridging: the trimers at
    /// a and b are excised and the segment of units a+4 ... b between them is reversed, which
    /// requires unit k and unit a+4+b-k to be congruent (same types, charges and side-group
    /// structure).
    std::vector<std::array<std::size_t, 2>> sitePairs{};
    /// Per site pair: how the side groups of the reversed segment are placed. True: carried rigidly from the
    /// local frame (atom, previous, next) of the source unit to that of the target slot, which keeps the
    /// handedness of every unit with respect to the chain direction. False: copied in place, which inverts it
    /// (the chain runs through the unit in the opposite direction). Decided from the declared chiral centres
    /// in the reference geometry so that the move maps the declared stereo pattern onto itself (an isotactic
    /// pattern, alternating along the chain, needs the in-place copy for pairs with a + b odd); true when no
    /// centre decides it.
    std::vector<bool> sitePairReprojectsSideGroups{};
    /// Upper bound [Angstrom] on the distance a trimer can bridge (the sum of its four backbone bond
    /// lengths in the reference geometry). Used as the deterministic, symmetric criterion that
    /// selects bridging partners.
    double maximumBridgeDistance{};
  };
  // Cache of the bridging topology (see bridgingTopology()). Derived data, never serialized;
  // 'mutable' so the moves can populate it on a 'const Component&'.
  mutable std::optional<BridgingTopology> bridgingTopologyCache{};

  // Cache of the beads that may be displaced individually (see displaceableBeads()). Derived data,
  // never serialized; 'mutable' so the move can populate it on a 'const Component&'.
  mutable std::optional<std::vector<std::size_t>> displaceableBeadsCache{};

  /// A bead that can be rotated on its own while keeping every bond length: a terminal bead (one
  /// bonded neighbour) rotates on the sphere about its neighbour, a bead with two bonded neighbours
  /// rotates about the axis through them (kink jump).
  struct FlipBead
  {
    std::size_t atom{};                     ///< The rotated bead.
    std::vector<std::size_t> neighbours{};  ///< Its one or two bonded neighbours (the rotation anchors).
  };
  // Cache of the valid flip beads (see flipBeads()). Derived data, never serialized.
  mutable std::optional<std::vector<FlipBead>> flipBeadsCache{};
  std::vector<std::size_t> identityChanges{};
  std::vector<std::size_t> gibbsIdentityChanges{};
  std::vector<std::size_t> identitySwitches{};  ///< Partner components for the canonical identity-switch move.

  std::size_t initialNumberOfMolecules{0};  ///< Initial number of molecules in the component.

  PropertyLambdaProbabilityHistogram lambdaGC;     ///< Lambda probability histogram for Grand-Canonical simulations.
  PropertyLambdaProbabilityHistogram lambdaGibbs;  ///< Lambda probability histogram for Gibbs simulations.
  PropertyLambdaProbabilityHistogram lambdaPairSwap;    ///< Lambda probability histogram for ion-pair CFCMC swaps.
  PropertyLambdaProbabilityHistogram lambdaPairSwapCB;  ///< Lambda probability histogram for ion-pair CB/CFCMC swaps.
  PropertyLambdaProbabilityHistogram lambdaGroupSwap;    ///< Lambda probability histogram for group CFCMC swaps.
  PropertyLambdaProbabilityHistogram lambdaGroupSwapCB;  ///< Lambda probability histogram for group CB/CFCMC swaps.
  bool hasFractionalMolecule{false};               ///< Flag indicating if the component has fractional molecules.

  /// Which lambda coordinate a fixed lambda-bin (thermodynamic integration at constant lambda)
  /// applies to. Inferred from the component definition: GroupComponents -> GroupSwap,
  /// PairComponent -> PairSwap, otherwise the grand-canonical lambda.
  enum class FixedLambdaCoordinate : std::size_t
  {
    GC = 0,        ///< grand-canonical lambda (lambdaGC), single fractional molecule
    PairSwap = 1,  ///< ion-pair lambda (lambdaPairSwap), fractional molecule on both pair components
    GroupSwap = 2  ///< group lambda (lambdaGroupSwap), fractional molecules on central + satellites
  };

  /// Fixed lambda-bin for thermodynamic integration at constant lambda ("SimulationType":
  /// "ThermodynamicIntegration"). When set, fractional molecule(s) are created and pinned at
  /// lambda = fixedLambdaBin * delta; <dU/dlambda> accumulates in that single bin.
  std::optional<std::size_t> fixedLambdaBin{std::nullopt};
  FixedLambdaCoordinate fixedLambdaCoordinate{FixedLambdaCoordinate::GC};

  /// The lambda histogram pinned by 'fixedLambdaBin'.
  const PropertyLambdaProbabilityHistogram &fixedLambdaHistogram() const
  {
    switch (fixedLambdaCoordinate)
    {
      case FixedLambdaCoordinate::PairSwap:
        return lambdaPairSwap;
      case FixedLambdaCoordinate::GroupSwap:
        return lambdaGroupSwap;
      default:
        return lambdaGC;
    }
  }
  PropertyLambdaProbabilityHistogram &fixedLambdaHistogram()
  {
    return const_cast<PropertyLambdaProbabilityHistogram &>(std::as_const(*this).fixedLambdaHistogram());
  }

  MCMoveProbabilities mc_moves_probabilities;  ///< Move probabilities for Monte Carlo simulations.

  /// Whether this component has a conventional Gibbs CFCMC move, and with it a fractional molecule on the Gibbs
  /// lambda 'lambdaGibbs'. The lambda bookkeeping of that histogram (Wang-Landau, occupancy, sampling, the factor
  /// in the weight of a configuration) is of such a component only: run for every component of a system in which
  /// some component has the move, it lowered the bias of bin 0 of a histogram no molecule is on, step after
  /// step, and the weight exp(-bias) of that bin entered every weighted average.
  [[nodiscard]] bool usesGibbsConventionalCFCMC() const
  {
    return mc_moves_probabilities.getProbability(Move::Types::GibbsConventionalCFCMC) > 0.0 ||
           mc_moves_probabilities.getProbability(Move::Types::GibbsConventionalCBCFCMC) > 0.0;
  }
  MCMoveStatistics mc_moves_statistics;
  MCMoveCpuTime mc_moves_cputime;  ///< CPU time statistics for Monte Carlo moves.

  // Per-bead counters and adaptive step sizes of the CBMC internal Monte-Carlo samplers (ring closure,
  // rigid tilt), indexed by the anchor bead of a growth step. Marked 'mutable' so that the samplers,
  // which only update these counters, can run on a 'const Component&'.
  mutable std::vector<CBMC::InternalMoveStatistics> cbmcMoveStatistics;

  // Diagnostic counters of the recoil-growth chain scheme (grow outcomes, available directions per
  // step); 'mutable' for the same reason, updated from the recoil grow on a 'const Component&'.
  mutable CBMC::RecoilGrowthStatistics recoilGrowthStatistics{};

  PropertyWidom averageRosenbluthWeights;            ///< Average Rosenbluth weights for Widom insertion.
  PropertyGibbsWidom averageGibbsRosenbluthWeights;  ///< Average Rosenbluth weights for Widom insertion.
  
  std::vector<double4> blockingPockets{};  ///< List of blocking pockets defined by position and radius.

  /// Whether the blocking pockets are to be worked out from the framework rather than read. Set by
  /// 'BlockingPockets' : 'auto', and cleared by the system once it has the framework and has done so; the
  /// spheres depend on the framework, which does not exist yet when the components are read.
  bool automaticBlockingPockets{false};

  double lnPartitionFunction{0};  ///< Natural logarithm of the partition function [-].

  // Inputs a driver derives anew at each state point (the replicas of 'ParallelTempering' run at their own
  // temperatures; the reader derived them at the first): the 'ChemicalPotential' (energy units), the
  // 'LnPartitionFunction' given as a species of the thermochemical database (JANAF or NASA), and whether the
  // 'FugacityCoefficient' was given rather than taken from the Peng-Robinson equation of state.
  std::optional<double> chemicalPotential{};
  std::optional<std::string> lnPartitionFunctionSpecies{};
  bool lnPartitionFunctionFromJANAF{false};
  bool fugacityCoefficientGiven{false};

  /// Evaluates 'lnPartitionFunction' at 'temperature' when it was given as a thermochemical species.
  void updateLnPartitionFunction(double temperature);

  // Intra-molecular analyses requested for this component ('Compute...' keys of the 'Components'
  // block). Nullopt: not sampled. The accumulators are the 'Property...' members of the System.
  std::optional<MoleculePropertiesSettings> moleculePropertiesSettings{};
  std::optional<MoleculeShapeSettings> moleculeShapeSettings{};
  std::optional<MoleculeBackboneSettings> moleculeBackboneSettings{};
  std::optional<EndToEndACFSettings> endToEndACFSettings{};

  //MultiSiteIsotherm isotherm{};            ///< Isotherm information for the component.
  //double massTransferCoefficient{0.0};     ///< Mass transfer coefficient [1/s].
  //double axialDispersionCoefficient{0.0};  ///< Axial dispersion coefficient [m²/s].
  //bool isCarrierGas{false};                ///< Flag indicating if the component is a carrier gas.

  //std::size_t columnPressure{0};  ///< Column index for pressure data.
  //std::size_t columnLoading{1};   ///< Column index for loading data.
  //std::size_t columnError{2};     ///< Column index for error data.

  /**
   * \brief Enumeration of pressure scaling types.
   */
  enum class PressureScale
  {
    Log = 0,    ///< Logarithmic pressure scaling.
    Normal = 1  ///< Normal pressure scaling.
  };

  PressureScale pressureScale{PressureScale::Log};  ///< Pressure scaling type.

  /**
   * \brief Reads component data from a file.
   *
   * Parses component information from the specified file using the provided force field.
   *
   * \param forceField The force field used for parsing atom types and interactions.
   * \param fileName The name of the file containing component data.
   *
   * \throws std::runtime_error If the file cannot be found, opened, or parsed correctly.
   */
  void readComponent(std::size_t componentId, const ForceField &forceField, const std::string &fileName);

  /**
   * \brief Generates a string representing the component's current status.
   *
   * Compiles various properties and parameters of the component into a formatted string.
   *
   * \param forceField The force field used for interpreting atom types.
   * \return A string detailing the component's status.
   */
  std::string printStatus(std::size_t componentId, const ForceField &forceField, double inputPressure) const;

  /**
   * \brief Scales the component's own Hamiltonian by 'lambda' (solute tempering, REST2).
   *
   * The partial charges of the atom definitions are scaled by sqrt(lambda) and the complete
   * intramolecular potential (bonded terms, intramolecular van der Waals and Coulomb) by lambda.
   * The scaling of the inter-molecular pair parameters of the component's pseudo-atom types is
   * the force field's task (ForceField::scaleSoluteInteractions).
   */
  void scaleSoluteHamiltonian(double lambda);

  /**
   * \brief Serializes the component's status to JSON.
   *
   * Converts the component's current status and properties into a JSON object.
   *
   * \return A JSON object representing the component's status.
   */
  nlohmann::json jsonStatus() const;

  /// Per-sub-move acceptance tables (partial-reinsertion fixed sets, reptation directions, pivot
  /// bonds); empty when none of these moves was attempted.
  std::string writeSubMoveStatistics() const;
  nlohmann::json jsonSubMoveStatistics() const;
  /// Human-readable description of each sub-choice of 'move' (same order as the statistics index).
  std::vector<std::string> subMoveLabels(Move::Types move) const;

  /**
   * \brief Computes rigid body properties of the component.
   *
   * Calculates properties such as the center of mass, inertia tensor, and degrees of freedom
   * based on the defined atoms.
   */
  void computeRigidProperties();

  /**
   * \brief Computes the center of mass for a given list of atoms.
   *
   * Calculates the center of mass position based on the provided atom list.
   *
   * \param atom_list The list of atoms to compute the center of mass for.
   * \return The center of mass position as a double3 vector.
   */
  double3 computeCenterOfMass(std::span<Atom> atom_list) const;

  /**
   * \brief Builds the 'Molecule' record for freshly grown atom positions.
   *
   * Computes the mass-weighted center of mass. For a fully rigid component the orientation
   * quaternion is recovered by an orthogonal Procrustes fit of the body-frame reference geometry
   * ('atoms', COM-centered in the principal frame) onto the laboratory positions, following the
   * rigid-molecule convention p = com + buildRotationMatrixInverse(q) * atoms[i].position. For a
   * flexible or semi-flexible component the orientation is the identity (per-fragment rigid-body
   * states are tracked separately).
   *
   * \param moleculeAtoms The grown laboratory-frame atom positions of one molecule.
   * \return The molecule record (center of mass, orientation, mass, component id, atom count).
   */
  Molecule createMoleculeRecord(std::span<const Atom> moleculeAtoms) const;

  /**
   * \brief Rotates the positions of all atoms using a given quaternion.
   *
   * Applies a rotation to the atom positions based on the provided quaternion.
   *
   * \param q The quaternion representing the rotation.
   * \return A vector of atoms with updated positions after rotation.
   */
  std::vector<Atom> rotatePositions(const simd_quatd &q) const;

  /**
   * \brief Creates a copy of the component's atoms based on a molecule span.
   *
   * Copies and adjusts the positions of atoms relative to a given molecule.
   *
   * \param molecule A span representing the molecule to copy atoms from.
   * \return A vector of copied atoms with adjusted positions.
   */
  std::vector<Atom> copiedAtoms(std::span<Atom> molecule) const;

  /**
   * \brief Translates a molecule by a specified displacement.
   *
   * Moves the entire molecule by the given displacement vector.
   *
   * \param molecule The molecule to translate.
   * \param molecule_atoms A span representing the atoms of the molecule.
   * \param displacement The displacement vector to apply.
   * \return A pair containing the translated molecule and its corresponding atoms.
   */
  std::pair<Molecule, std::vector<Atom>> translate(const Molecule &molecule, std::span<Atom> molecule_atoms,
                                                   double3 displacement) const;

  /**
   * \brief Rotates a molecule using a specified rotation quaternion.
   *
   * Applies a rotation to the entire molecule based on the provided quaternion.
   *
   * \param molecule The molecule to rotate.
   * \param molecule_atoms A span representing the atoms of the molecule.
   * \param rotation The quaternion representing the rotation to apply.
   * \return A pair containing the rotated molecule and its corresponding atoms.
   */
  std::pair<Molecule, std::vector<Atom>> rotate(const Molecule &molecule, std::span<Atom> molecule_atoms,
                                                simd_quatd rotation) const;

  ConnectivityTable readConnectivityTable(std::size_t size,
                                          const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  std::vector<BondPotential> readBondPotentials(const ForceField &forceField,
                                                const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<BendPotential> readBendPotentials(const ForceField &forceField,
                                                const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<TorsionPotential> readTorsionPotentials(const ForceField &forceField,
                                                      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  std::vector<UreyBradleyPotential> readUreyBradleyPotentials(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<InversionBendPotential> readInversionBendPotentials(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<OutOfPlaneBendPotential> readOutOfPlaneBendPotentials(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<TorsionPotential> readImproperTorsionPotentials(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<BondBondPotential> readBondBondPotentials(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<BondBendPotential> readBondBendPotentials(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<BondTorsionPotential> readBondTorsionPotentials(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<BendBendPotential> readBendBendPotentials(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);
  std::vector<BendTorsionPotential> readBendTorsionPotentials(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \brief Reads the CMAP correction terms into 'intraMolecularPotentials' ('cmapMaps' and 'cmaps').
   *
   * 'CMAPs' lists the maps of the component ({"Name", "Resolution", "Energies"}, energies in K with the first angle as
   * the slow index, angles from -180 degrees); the maps of the force field ('CMAPs' in force_field.json) are
   * available as well. 'CMAPTorsions' lists the terms as [[A, B, C, D, E], "MapName"]: phi = (A, B, C, D) and
   * psi = (B, C, D, E).
   */
  void readCMAPPotentials(const ForceField &forceField, const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /// Reads 'Intra14VanDerWaalsScalingValue' / 'Intra14ChargeChargeScalingValue' (zero when absent).
  static double readIntra14Scaling(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data, std::string_view key);

  /**
   * \brief Builds the exclusion topology of the molecule ('intraMolecularPotentials.exclusions').
   *
   * The excluded pairs are the 1-2 and 1-3 pairs of the bond graph and the pairs inside one rigid fragment (every
   * pair for a rigid molecule). Every other pair interacts implicitly at full strength, the 1-4 pairs with the 1-4
   * scalings. Explicit pair terms present in 'intraMolecularPotentials.vanDerWaals' / '.coulombs' (programmatic
   * components) are taken as scaling overrides of their pairs and removed: a component has no explicit pair terms.
   * The parameters to materialise the implicit pairs for the CBMC growth plans are captured from the force field.
   */
  void buildIntraMolecularNonBondedPairs(const ForceField &forceField);

  /// Reads and validates the 'RepeatUnits' of a periodic chain molecule (see 'repeatUnits'); throws
  /// with a descriptive message when the units do not form a shift-periodic partition.
  std::vector<std::vector<std::size_t>> readRepeatUnits(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /// Resolves 'endToEndAtoms' (see that field): the explicit 'EndToEndAtoms' key when present,
  /// otherwise inference from 'repeatUnits' or the bond-graph diameter. Requires 'connectivityTable'
  /// and 'repeatUnits' to be set.
  std::optional<std::array<std::size_t, 2>> determineEndToEndAtoms(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data) const;

  std::vector<std::vector<std::size_t>> readPartialReinsertionFixedAtoms(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \brief Reads the optional 'ReactiveSites' of a molecule: the atoms that can carry cross-links.
   *
   * Each entry is an object {"Atom": index, "Type": "name", "Valence": n} (Valence optional, default 1)
   * or the shorthand [index, "name"]. The type names are matched against the 'CrossLinkBonds' of the
   * system. Throws for indices out of range, duplicates, or a zero valence.
   */
  std::vector<ReactiveSite> readReactiveSites(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data) const;
  /**
   * \brief Reads the optional 'ReactiveGroups' of a molecule (see ReactiveGroup): objects
   *        {"Type" : "name", "State" : "initial", "Atoms" : {"role" : index, ...}}.
   *
   * Throws for indices out of range, an atom in two groups or twice in one group, duplicate roles, or an
   * empty 'Atoms'.
   */
  std::vector<ReactiveGroup> readReactiveGroups(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data) const;

  /**
   * \brief Reads the optional 'ChiralCenters' of a molecule: a list of atom-index quadruples
   *        [center, neighbor1, neighbor2, neighbor3].
   *
   * The handedness of each center is taken from the reference geometry: the sign of the signed
   * volume of the tetrahedron (neighbor1 - center, neighbor2 - center, neighbor3 - center). CBMC
   * growth preserves this parity: branch swaps and ring-conformation moves that would invert a
   * declared center are rejected. Throws when an index is out of range, the four indices are not
   * distinct, a neighbor is not bonded to the center (the growth and the rigid-rotation moves rely on
   * the centers being local), or the reference geometry of the center is (near-)planar so its parity
   * is undefined.
   */
  std::vector<ChiralCenter> readChiralCenters(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \brief Reads the optional 'RigidBodies' of a molecule: a list of atom-index lists, each a rigid
   *        unit. Every atom not listed becomes a single-atom (flexible) fragment.
   *
   * Returns the rigid-body atom lists; the fragment graph is built from them by 'buildFragmentGraph'.
   * Throws when a rigid body references an out-of-range atom, when an atom appears twice, or when a
   * rigid body is not a connected subgraph of the connectivity table.
   */
  std::vector<std::vector<std::size_t>> readRigidBodies(
      const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /**
   * \brief Builds 'fragmentGraph' from the connectivity table, the given rigid bodies, the starting
   *        bead, and the component reference geometry ('atoms').
   *
   * Computes each fragment's rigid-body reference data (from the reference geometry so the body-fixed
   * positions match the offsets the CBMC growth places), the spanning tree, growth order, and closure
   * bonds, and updates the component translational/rotational degrees of freedom.
   */
  void buildFragmentGraph(const std::vector<std::vector<std::size_t>> &rigidBodies);

  /**
   * \brief Moves the CBMC starting bead and reroots the growth graph (and drops the cached growth plans) at it.
   *
   * Throws when the bead is outside the molecule.
   */
  void setStartingBead(std::size_t bead);

  /**
   * \brief Returns the (cached) deterministic CBMC growth plan starting from 'beadsAlreadyPlaced'.
   *
   * The plan is built once per distinct placed set and reused afterwards; grow and retrace of the
   * same move obtain the identical plan, as required for detailed balance. The returned reference
   * stays valid for the lifetime of the component (the cache never erases entries). When the
   * component has been prepared for a temperature ('prepareGrowthPlans'), a plan built here is
   * prepared as well, so every returned step carries its base-coupling constants.
   */
  const std::vector<CBMC::GrowStep> &growthPlan(const std::vector<std::size_t> &beadsAlreadyPlaced) const;

  /// Whether a configured Monte Carlo move of the component (or its partial-reinsertion sets / reactive sites)
  /// may grow the molecule through a growth plan; decides whether the plans are built when the component is read.
  bool mayUseGrowthPlans() const;

  /**
   * \brief Prepares the cached growth plans for inverse temperature 'beta': fills the frozen
   * base-coupling constants of every flexible attach step (see 'CBMC::BaseCouplingConstants').
   *
   * Called by the system at setup and whenever a driver changes the system temperature; plans built
   * later by 'growthPlan' are prepared on construction. The estimates are memoised per step signature
   * in 'baseCouplingConstantsMemo' so congruent steps share one number (their factors then cancel
   * exactly in the reptation acceptance). A no-op when already prepared for this 'beta'. Const
   * because it only touches derived, mutable caches (retraces hold a 'const Component&').
   *
   * This is the ONLY place the constants are produced: the operator engine never prepares on the
   * fly (the sampler is a hot path and a 'const Component&' shared between threads) and throws
   * std::logic_error when asked to grow a flexible attach step with base coupling that was not
   * prepared for the context's 'beta'. Code that drives the engine without a System (unit tests)
   * must call this itself.
   */
  void prepareGrowthPlans(double beta) const;

  /**
   * \brief Sets the recoil-growth openness reference conformations and drops the derived per-plan
   * reference step energies (see 'recoilReferenceStepEnergies').
   */
  void setRecoilReferenceConformations(std::vector<std::vector<Atom>> conformations);

  /**
   * \brief The per-step openness reference energies of recoil growth for the plan starting from
   * 'beadsAlreadyPlaced' (cached on the same key as the plan).
   *
   * Per step: the maximum over 'recoilReferenceConformations' of the step's intramolecular vdW plus
   * Coulomb energy, floored at zero; with no reference conformations built (e.g. a unit test that
   * constructs the context directly) the component's declared geometry is used instead. The returned
   * reference stays valid for the lifetime of the component (the cache never erases entries).
   */
  const std::vector<double> &recoilReferenceStepEnergies(const ForceField &forceField,
                                                         const SimulationBox &simulationBox,
                                                         const std::vector<std::size_t> &beadsAlreadyPlaced) const;

  /// Returns the valid pivot bonds of the molecule (see PivotBond); computed on first use and
  /// cached, since the topology of a component does not change during a simulation.
  const std::vector<PivotBond> &pivotBonds() const;

  /// Returns the valid crankshaft units of the molecule (see CrankshaftUnit); computed on first use
  /// and cached.
  const std::vector<CrankshaftUnit> &crankshaftUnits() const;

  /// Returns the valid concerted-rotation windows of the molecule (see ConcertedRotationWindow);
  /// computed on first use and cached. Empty for molecules without a flexible backbone path of
  /// eight atoms.
  const std::vector<ConcertedRotationWindow> &concertedRotationWindows() const;

  /// Returns the bridging topology of the molecule (see BridgingTopology); computed on first use
  /// and cached. The site lists are empty for cyclic, rigid, or short molecules.
  const BridgingTopology &bridgingTopology() const;

  /// Returns the beads that the single-bead displacement move may move: beads that are not part of
  /// a rigid fragment and do not take part in any FIXED or RIGID bond, bend or torsion (a random
  /// displacement would violate such a holonomic constraint). Computed on first use and cached.
  const std::vector<std::size_t> &displaceableBeads() const;

  /// Returns the beads that the bead-flip move may rotate (see FlipBead): beads with one or two
  /// bonded neighbours that are not part of a rigid fragment and whose rotation does not change a
  /// FIXED or RIGID bend or torsion (all bond lengths are preserved by construction). Computed on
  /// first use and cached.
  const std::vector<FlipBead> &flipBeads() const;

  /**
   * \brief Returns whether all given atom indices lie inside one and the same rigid-body fragment.
   *
   * Used to skip bond/bend/torsion potentials whose atoms all belong to a single rigid fragment:
   * the geometry of a rigid fragment is fixed and must not be sampled.
   */
  bool isInsideRigidFragment(std::span<const std::size_t> ids) const;

  /**
   * \brief Returns the index of the rigid-body fragment that 'bead' belongs to, or nullopt when the
   *        bead is a single-atom (flexible) fragment.
   */
  std::optional<std::size_t> rigidFragmentContaining(std::size_t bead) const;

  /**
   * \brief Returns whether this component is semi-flexible: it has at least one rigid body and more
   *        than one fragment (so it is neither fully rigid nor fully flexible).
   */
  bool isSemiFlexible() const;

  /// Number of rigid-body fragments. Zero for fully flexible molecules; one for fully rigid molecules
  /// (but such a molecule is not semi-flexible).
  std::size_t numberOfRigidFragments() const;

  /**
   * \brief Regenerates the laboratory positions of the atoms of fragment 'fragmentIndex' from its
   *        rigid-body state, writing into 'moleculeAtoms' (local molecule atom order).
   */
  void regenerateFragmentAtoms(const GroupState &state, std::size_t fragmentIndex,
                               std::span<Atom> moleculeAtoms) const;

  /**
   * \brief Recovers the rigid-body state (center of mass and orientation) of fragment
   *        'fragmentIndex' from the current laboratory atom positions.
   *
   * Exact for perfectly rigid geometry (orthogonal Procrustes fit); used to initialize GroupState
   * from atom positions after CBMC growth, on restart, or in any path that only maintains atoms.
   */
  GroupState deriveFragmentState(std::size_t fragmentIndex, std::span<const Atom> moleculeAtoms) const;

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const Component &c);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, Component &c);

  /**
   * \brief Returns a string representation of the Component.
   *
   * Generates a simple string indicating a test representation of the Component.
   *
   * \return A string representing the Component.
   */
  /// The number of blocks the statistics of the component are kept in.
  std::size_t numberOfBlocks() const { return lambdaGC.numberOfBlocks; }

  /// Sizes the statistics of the component (the lambda histograms and the Rosenbluth weights) for another number of
  /// blocks. The samples taken so far are dropped; the settings and the biasing factors are kept.
  void setNumberOfBlocks(std::size_t numberOfBlocks);

  std::string repr() const;

  /// For each component the driver of the pair swap it is the partner ion of, if any. The driver is the ion with the
  /// lower index, whether the move is named on that ion or on both. The two ions are one species of the bulk fluid,
  /// the salt: both carry its mole fraction, which counts once (System::rescaleMolarFractions, the mixture of
  /// EquationOfState).
  static std::vector<std::optional<std::size_t>> pairSwapDriverOf(std::span<const Component> components);

  static Component makeMethane(const ForceField &forceField, std::size_t id = 0);
  static Component makeCO2(const ForceField &forceField, std::size_t id = 0, bool useCharges = true);
  static Component makeN2(const ForceField &forceField, std::size_t id = 0, bool useCharges = true);
  /// One uncharged LJ site. Nitrogen critical constants so Peng-Robinson fugacity is still N2.
  /// `typeName` is a force-field pseudo-atom (the CLI custom probe is "-"). Mass 0 in the FF is
  /// replaced by 28.0134 g/mol.
  static Component makeSphericalProbe(const ForceField &forceField, std::size_t id, std::string_view typeName);
  static Component makeWater(const ForceField &forceField, std::size_t id = 0, bool useCharges = true);
  static Component makeIon(const ForceField &forceField, std::size_t id, std::string_view name, std::size_t type, double q);
};

/**
 * \brief Parses a list of parameters from a string.
 *
 * Template function that extracts a list of parameters of type T from a given string,
 * stopping at comment indicators or invalid entries.
 *
 * \tparam T The type of parameters to parse.
 * \param arguments The string containing the list of parameters.
 * \param lineNumber The line number for error reporting.
 * \return A vector containing the parsed parameters of type T.
 *
 * \throws std::runtime_error If no valid values are found before encountering a comment or invalid entry.
 */
template <typename T>
std::vector<T> parseListOfParameters(const std::string &arguments, std::size_t lineNumber)
{
  std::vector<T> list{};

  std::string str;
  std::istringstream ss(arguments);

  while (ss >> str)
  {
    if (trim(str).rfind("//", 0) == 0)
    {
      if (list.empty())
      {
        throw std::runtime_error(std::format("No values could be read at line: {}\n", lineNumber));
      }
      return list;
    }
    T value;
    std::istringstream s(str);
    if (s >> value)
    {
      list.push_back(value);
    }
    else
    {
      if (list.empty())
      {
        throw std::runtime_error(std::format("No values could be read at line: {}\n", lineNumber));
      }
      return list;
    }
  };

  return list;
}
