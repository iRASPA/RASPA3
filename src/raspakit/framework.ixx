module;

export module framework;

import std;

import stringutils;
import archive;
import randomnumbers;
import int3;
import double3;
import double2;
import averages;
import atom;
export import bond_dipole_definition;
import forcefield;
import simulationbox;
import property_widom;
import connectivity_table;
import intra_molecular_potentials;
import intra_molecular_exclusions;
import van_der_waals_potential;
import coulomb_potential;
import molecule;
export import fragment;
import json;

/**
 * \brief Kind of framework group for mixed rigid/flexible frameworks.
 *
 * Fixed atoms stay frozen in the laboratory (crystal) frame and contribute to the precomputed
 * Ewald structure factor. Rigid groups move as free rigid bodies (COM + quaternion). Flexible
 * atoms are integrated in Cartesian coordinates.
 */
export enum class FrameworkGroupType : std::uint8_t {
  Fixed = 0,
  Rigid = 1,
  Flexible = 2,
};

/**
 * \brief A subset of framework atoms that is Fixed, Rigid, or Flexible.
 *
 * A framework group is a 'Fragment' (atom subset plus rigid-body reference data: mass, principal-axis
 * body frame, inertia) tagged with a Fixed/Rigid/Flexible kind. The rigid-body data is meaningful
 * only for Rigid groups; Fixed and Flexible groups use just the atom subset. When Groups are present
 * they must partition every supercell atom exactly once.
 */
export struct FrameworkGroup : Fragment
{
  FrameworkGroupType type{FrameworkGroupType::Flexible};

  FrameworkGroup() = default;
  FrameworkGroup(FrameworkGroupType type, std::vector<std::size_t> atoms)
      : Fragment(std::move(atoms)), type(type)
  {
  }

  bool isFixed() const { return type == FrameworkGroupType::Fixed; }
  /// Deliberately shadows 'Fragment::isRigidBody' (atom count): here rigidity is a declared kind,
  /// and a Flexible framework group may contain many atoms.
  bool isRigidBody() const { return type == FrameworkGroupType::Rigid; }
  bool isFlexible() const { return type == FrameworkGroupType::Flexible; }

  friend Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const FrameworkGroup &g);
  friend Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, FrameworkGroup &g);
};

export struct FrameworkIntraMolecularImageShifts
{
  std::vector<std::array<int3, 2>> bonds{};
  std::vector<std::array<int3, 3>> bends{};
  std::vector<std::array<int3, 4>> torsions{};
  std::vector<std::array<int3, 4>> improperTorsions{};
  std::vector<std::array<int3, 2>> vanDerWaals{};
  std::vector<std::array<int3, 2>> coulombs{};
  /// Whether the non-bonded pairs are listed at every periodic image inside the cutoff (regenerateVanDerWaalsImageList,
  /// in a cell narrower than twice the cutoff). Otherwise each pair is at its minimum image, which follows the atoms
  /// (Framework::nonBondedPairImages); the shifts above are those of the positions the list was made for.
  bool vanDerWaalsReplicated{false};
  bool coulombsReplicated{false};
  /// The minimum-image pair lists (and shifts) the replicated lists replaced, restored when the cell is again at
  /// least twice the cutoff (a variable-cell minimization that grows past it kept the pruned list of a compressed
  /// step otherwise).
  std::vector<VanDerWaalsPotential> unreplicatedVanDerWaals{};
  std::vector<std::array<int3, 2>> unreplicatedVanDerWaalsImages{};
  std::vector<CoulombPotential> unreplicatedCoulombs{};
  std::vector<std::array<int3, 2>> unreplicatedCoulombImages{};
};

/**
 * \brief A type-based intramolecular potential definition parsed from a flexible-framework definition.
 *
 * Stores the pseudo-atom types the potential applies to, the potential-type keyword (e.g. "HARMONIC"),
 * and its numeric parameters. These definitions are retained on the Framework so the concrete
 * intramolecular potentials can be re-derived on a different atom set (e.g. a reduced primitive cell)
 * without re-reading the definition file. \tparam N Number of atoms the potential couples (2 bond, 3 bend,
 * 4 torsion/improper).
 */
export template <std::size_t N>
struct FrameworkPotentialDefinition
{
  std::array<std::size_t, N> atomTypes{};
  std::string potentialType{};
  std::vector<double> parameters{};
};

/**
 * \brief Represents a framework in the simulation system.
 *
 * The Framework struct encapsulates the properties and behaviors of a framework
 * (e.g., a solid lattice or crystalline structure) within the simulation. It includes
 * information about the simulation box, atoms within the framework, and various
 * structural and force field parameters. The struct provides constructors for initializing
 * frameworks from files or programmatically, and methods to process and output framework data.
 */
export struct Framework
{
  /**
   * \brief Default constructor for the Framework struct.
   *
   * Initializes an empty Framework object with default values.
   */
  Framework();

  /**
   * \brief Constructs a Framework programmatically with specified parameters.
   *
   * Initializes a Framework using provided simulation box, space group number, defined atoms,
   * and unit cell information, allowing for programmatic creation of frameworks without file input.
   *
   * \param componentId Identifier for the framework component.
   * \param forceField Reference to the force field containing pseudo-atom definitions.
   * \param componentName Name of the framework component.
   * \param simulationBox Simulation box defining the unit cell dimensions.
   * \param spaceGroupHallNumber Space group number according to the Hall notation.
   * \param definedAtoms Vector of atoms defining the fractional positions and types within the asymmetric unit cell.
   * \param fractionalAtoms Vector of atoms defining the fractional positions and types within the unit cell.
   * \param numberOfUnitCells Number of unit cells in each dimension to construct the supercell.
   */
  Framework(const ForceField& forceField, std::string componentName, SimulationBox simulationBox,
            std::size_t spaceGroupHallNumber, const std::vector<Atom>& definedAtoms,
            const std::vector<Atom>& fractionalAtoms, int3 numberOfUnitCells) noexcept(false);

  /**
   * \brief Constructs a Framework programmatically with specified parameters.
   *
   * Initializes a Framework using provided simulation box, space group number, defined atoms,
   * and unit cell information, allowing for programmatic creation of frameworks without file input.
   *
   * \param componentId Identifier for the framework component.
   * \param forceField Reference to the force field containing pseudo-atom definitions.
   * \param componentName Name of the framework component.
   * \param simulationBox Simulation box defining the unit cell dimensions.
   * \param spaceGroupHallNumber Space group number according to the Hall notation.
   * \param definedAtoms Vector of atoms defining the fractional positions and types within the asymmetric unit cell.
   * \param numberOfUnitCells Number of unit cells in each dimension to construct the supercell.
   */
  Framework(const ForceField& forceField, std::string componentName, SimulationBox simulationBox,
            std::size_t spaceGroupHallNumber, const std::vector<Atom>& definedAtoms,
            int3 numberOfUnitCells) noexcept(false);

  std::uint64_t versionNumber{2};  ///< Version 2 adds bond dipoles and the supercell atom map.

  SimulationBox simulationBox;          ///< Simulation box defining the unit cell dimensions.
  std::size_t spaceGroupHallNumber{1};  ///< Space group number according to the Hall notation.
  int3 numberOfUnitCells{1, 1, 1};      ///< Number of unit cells in each dimension for the supercell.

  std::string name{};      ///< Name of the framework component.
  std::string filename{};  ///< File name of the framework.
  std::size_t numberOfComponents{1};

  bool rigid{true};  ///< Flag indicating if the framework is fully lab-frozen (legacy all-or-nothing).

  double mass{0.0};          ///< Total mass of the framework.
  double unitCellMass{0.0};  ///< Mass of the unit cell.

  double netCharge{0.0};       ///< Net charge of the framework.
  double smallestCharge{0.0};  ///< Smallest atomic charge in the framework.
  double largestCharge{0.0};   ///< Largest atomic charge in the framework.

  std::vector<Atom> definedAtoms{};           ///< Fractional Atoms defining the unit cell before symmetry operations.
  std::vector<Atom> fractionalUnitCellAtoms;  ///< Fractional atoms in the unit cell after applying symmetry operations.
  std::vector<Atom> unitCellAtoms;            ///< Cartesian atoms in the unit cell after applying symmetry operations.
  std::vector<Atom> atoms{};  ///< All Cartesian atoms in the framework after constructing the supercell.
  /// Atom order when Groups are present: [Fixed | Rigid-group atoms | Flexible atoms].
  std::unordered_set<std::size_t> uniqueAtomTypes{};

  std::vector<FrameworkGroup> groups{};
  std::vector<std::size_t> atomGroupIds{};  ///< Per-atom index into groups (empty when no Groups).
  std::size_t fixedAtomCount{0};
  /// The leading atoms that were the Fixed atoms of a mixed framework flattened into independent Cartesian sites
  /// (the copy of computeGeneralizedDispersion): their derivatives are projected out afterwards, so the reciprocal
  /// field of their charges is that of lab-fixed hosts, as in the mixed framework. Not archived (zero elsewhere).
  std::size_t flattenedFixedAtomCount{0};
  std::size_t rigidGroupAtomCount{0};
  std::size_t flexibleAtomCount{0};
  std::size_t rigidGroupCount{0};
  bool mixed{false};  ///< True when Groups are defined (mixed Fixed/Rigid/Flexible layout).

  ConnectivityTable connectivityTable{};                            ///< Periodic framework bond connectivity.
  Potentials::IntraMolecularPotentials intraMolecularPotentials{};  ///< Indexed internal framework potentials.
  FrameworkIntraMolecularImageShifts intraMolecularImageShifts{};   ///< Periodic images for internal potentials.

  ///@{
  /// Retained nonbonded intra-framework generation options. Stored so the van der Waals pair list can
  /// be regenerated for a finalized simulation box and cutoff (e.g. with periodic-image replicas when a
  /// cell is smaller than twice the cutoff).
  bool excludeIntra12Interactions{true};
  bool excludeIntra13Interactions{true};
  bool excludeIntraBondInteractions{false};
  bool excludeIntraBendInteractions{false};
  double intra14VanDerWaalsScaling{0.0};
  double intra14ChargeChargeScaling{0.0};
  /// Name/path of the flexible-framework intramolecular definition (empty for rigid or programmatic
  /// frameworks). Retained so the intramolecular topology can be re-derived on a reduced primitive cell.
  std::string frameworkDefinitionName{};
  /// Parsed type-based potential definitions retained from the framework definition. Together with the
  /// exclusion/scaling options above these are the complete input to generateIntraMolecularPotentials(),
  /// so the intramolecular topology can be re-derived on any atom set without re-reading the file.
  // The definition indexes the symmetry-expanded unit cell. Fixed sites are built once per replica.
  std::vector<BondDipoleDefinition> bondDipoleDefinitions;
  std::vector<BondDipoleSite> bondDipoles;  ///< Fixed-fixed sites only, included in the cached structure factor.
  std::vector<BondDipoleDefinition> mobileBondDipoles;  ///< Supercell endpoints in current atom order.
  std::vector<std::size_t> dipoleAtomMap;  ///< Original supercell index to fixed-first index for mixed hosts.
  std::vector<std::size_t> dipoleOffsets;  ///< Sites grouped by first endpoint for atom cell-list queries.
  double dipoleReach{};                  ///< Largest distance from the first endpoint to its midpoint.
  void setBondDipoles(std::vector<BondDipoleDefinition> definitions);
  /// Update the reference geometry and fixed bond sites after affine cell propagation.
  void updateBondDipoleCell(const SimulationBox& superCell);

  std::vector<FrameworkPotentialDefinition<2>> bondDefinitions{};
  std::vector<FrameworkPotentialDefinition<3>> bendDefinitions{};
  std::vector<FrameworkPotentialDefinition<4>> torsionDefinitions{};
  std::vector<FrameworkPotentialDefinition<4>> improperTorsionDefinitions{};
  ///@}

  void determineUniqueAtomTypes();

  /**
   * \brief Derives connectivity and all intramolecular potentials from the stored type-based definitions.
   *
   * Detects the framework bond connectivity from covalent radii, matches every bond/bend/torsion/improper
   * against the retained potential definitions, and generates the nonbonded (van der Waals / Coulomb) pair
   * list honoring the retained exclusion and 1-4 scaling options. The periodic-image shifts for every
   * potential are recomputed for the current simulation box. Operates on the current \c atoms using the
   * stored \c bondDefinitions / \c bendDefinitions / \c torsionDefinitions / \c improperTorsionDefinitions,
   * so it can be re-run after reducing the framework to a primitive cell without touching the file system.
   *
   * \param forceField Force field providing pseudo-atom radii, van der Waals parameters, and charge usage.
   */
  void generateIntraMolecularPotentials(const ForceField& forceField);

  /**
   * \brief Makes the framework rigid or flexible, whatever its definition says (the input's 'FrameworkType').
   *
   * What was derived for the other type is derived again: the bond dipoles are split into the static and the
   * mobile ones by the atoms that are fixed, and only a flexible framework has intramolecular pairs.
   */
  void setRigid(const ForceField& forceField, bool makeRigid);

  /**
   * \brief Rebuilds the intra-framework van der Waals pair list with periodic-image replicas if needed.
   *
   * When the smallest perpendicular width of \p box is at least twice \p cutOffFrameworkVDW a single
   * minimum image is sufficient and the list is left unchanged. Otherwise the van der Waals potentials
   * and their periodic-image shifts are regenerated so that every atom pair (including an atom with its
   * own periodic images) contributes one entry per replica cell that falls within the cutoff. The 1-2/1-3
   * exclusions and 1-4 scaling apply only to the covalently bonded (minimum) image; all other images are
   * treated as full van der Waals neighbors. The real-space Coulomb list is unaffected, since Ewald always
   * uses a half-box cutoff for which the minimum image is exact.
   *
   * \param forceField Force field providing the van der Waals parameters.
   * \param box Finalized simulation box.
   * \param cutOffFrameworkVDW Finalized framework van der Waals cutoff distance.
   */
  void regenerateVanDerWaalsImageList(const ForceField& forceField, const SimulationBox& box,
                                      double cutOffFrameworkVDW, std::span<const Atom> currentAtoms = {});

  /// The image shifts of the non-bonded van der Waals ('coulombs' false) or Coulomb pairs for the atoms at 'atoms':
  /// a replicated list as listed, and otherwise the minimum image of every pair at these positions (an atom that
  /// moved across the half-box plane of its partner is evaluated at its nearest image, not at the one it had when
  /// the list was made).
  std::vector<std::array<int3, 2>> nonBondedPairImages(bool coulombs, const SimulationBox& box,
                                                       std::span<const Atom> atoms) const;

  /// Whether every bonded 1-2, 1-3 and 1-4 path of the connectivity (the sum of the minimum-image bond vectors along
  /// it) is shorter than half the smallest perpendicular width of \p box. The exclusions and the 1-4 scaling are
  /// keyed on the pair of atoms and applied at its minimum image; that is the image the path reaches only when the
  /// path is that short. In a cell of a few atoms a longer path can end at another image of its partner, at another
  /// image of its own start (a ring through the boundary), or two paths can end at two images of one atom, and the
  /// true covalent partner was then counted as a full non-bonded pair while a non-bonded image was excluded.
  bool bondedPathsAreShorterThanHalfTheCell(const SimulationBox& box) const;

  /// Whether every 1-3 and 1-4 path of the connectivity ends at the nearest periodic image of its last atom (and no
  /// ring closes through the boundary): the exact condition for the exclusions and the 1-4 scaling, which are applied
  /// at the minimum image of a pair. Weaker than 'bondedPathsAreShorterThanHalfTheCell', which bounds every path by
  /// the narrowest width of the cell whatever its direction.
  bool bondedPartnersAreNearestImages(const SimulationBox& box, std::span<const Atom> currentAtoms = {}) const;

  /**
   * Reads type-based intramolecular definitions and expands them over the framework supercell.
   */
  void readFrameworkDefinition(const ForceField& forceField, const std::string& definitionName);

  /**
   * Applies a framework definition that is already parsed: the content of a definition file, with its keys
   * ('Type', 'Bonds', 'Bends', 'Torsions', 'ImproperTorsions', 'Groups', the exclusion options and the 1-4
   * scalings). 'readFrameworkDefinition' reads the file and applies it with this.
   */
  void applyFrameworkDefinition(const ForceField& forceField, const nlohmann::basic_json<nlohmann::raspa_map>& data);

  /**
   * \brief Reads Fixed/Rigid/Flexible Groups from a framework definition and reorders atoms Fixed-first.
   */
  void readGroups(const nlohmann::basic_json<nlohmann::raspa_map> &parsed_data);

  /// Computes rigid-body mass/inertia/body frame for every Rigid group from current atom positions.
  void computeGroupRigidProperties(const ForceField& forceField);

  void finalizeGroupCache();

  /// True when Groups are present (mixed Fixed/Rigid/Flexible host).
  bool isMixed() const { return mixed; }

  /// Lab-fixed atom count for Ewald (all atoms when fully rigid, Fixed prefix when mixed, else 0).
  std::size_t numberOfFixedAtoms() const;

  /// Atoms that are not lab-fixed (Rigid-group members + Flexible atoms).
  std::size_t numberOfMobileAtoms() const;

  bool hasMobileAtoms() const { return numberOfMobileAtoms() > 0; }

  /// Replica exchange keeps the fixed prefix and transfers the mobile atoms and rigid groups.
  bool hasSameMotionLayout(const Framework& other) const
  {
    return hasMobileAtoms() == other.hasMobileAtoms() && fixedAtomCount == other.fixedAtomCount &&
           atomGroupIds == other.atomGroupIds;
  }

  /// Whether the non-bonded pairs are a periodic-image list (regenerateVanDerWaalsImageList) for a cell narrower than
  /// twice a cutoff. That list holds the images inside the cutoff at the geometry it was made for, and is exact for
  /// the minimization, which rebuilds it after every step; the dynamics (MD, hybrid MC) does not, and a pair that
  /// came inside the cutoff later was missing from the energy and the forces.
  bool hasReplicatedNonBondedPairs() const
  {
    return intraMolecularImageShifts.vanDerWaalsReplicated || intraMolecularImageShifts.coulombsReplicated;
  }

  std::size_t numberOfRigidGroups() const { return rigidGroupCount; }

  /// Skip internal potentials among lab-fixed atoms or within one rigid body.
  bool isInsideFixedOrRigidGroup(std::span<const std::size_t> ids) const;

  std::optional<std::size_t> rigidGroupContaining(std::size_t atom) const;
  std::optional<std::size_t> fixedGroupContaining(std::size_t atom) const;
  bool isFixedAtom(std::size_t atom) const;

  /// Generated supercells archive their exclusion topology in place of explicit nonbonded interactions.
  bool usesImplicitPairs() const { return intraMolecularPotentials.exclusions.numberOfAtoms != 0; }
  bool isFlexibleAtom(std::size_t atom) const;

  void regenerateGroupAtoms(const GroupState &state, std::size_t groupIndex, std::span<Atom> frameworkAtoms) const;
  GroupState deriveGroupState(std::size_t groupIndex, std::span<const Atom> frameworkAtoms) const;

  /**
   * \brief Constructs the supercell by replicating the unit cell atoms.
   *
   * Generates the full framework structure by replicating the unit cell atoms according
   * to the specified number of unit cells in each dimension.
   */
  void makeSuperCell();

  std::vector<Atom> makeSuperCell(int3 numberOfCells) const;

  std::vector<double3> fractionalAtomPositionsUnitCell() const;
  std::vector<double3> cartesianAtomPositionsUnitCell() const;
  std::vector<double2> atomUnitCellLennardJonesPotentialParameters(const ForceField& forceField) const;

  std::optional<double> computeLargestNonOverlappingFreeRadius(const ForceField& forceField, double3 probe_position,
                                                               double well_depth_factor) const;
  bool computeVanDerWaalsRadiusOverlap(const ForceField& forceField, double3 probe_position) const;
  bool computeOverlap(const ForceField& forceField, double3 probe_position, double well_depth_factor,
                      std::size_t probe_type, std::make_signed_t<std::size_t> skip) const;

  /**
   * \brief Generates a string representation of the framework status.
   *
   * Creates a formatted string containing detailed information about the framework,
   * including atom types, positions, charges, and bond information.
   *
   * \param forceField Reference to the force field containing pseudo-atom definitions.
   * \return A string representing the framework status.
   */
  std::string printStatus(const ForceField& forceField) const;

  /**
   * \brief Generates a string representation of the breakthrough status.
   *
   * \return A string representing the breakthrough status.
   */
  std::string printBreakthroughStatus() const;

  /**
   * \brief Generates a JSON representation of the framework status.
   *
   * Creates a JSON object containing detailed information about the framework, suitable
   * for serialization or logging.
   *
   * \return A JSON object representing the framework status.
   */
  nlohmann::json jsonStatus() const;

  friend Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const Framework& c);
  friend Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, Framework& c);

  /**
   * \brief Returns a string representation of the Framework.
   *
   * Generates a string that includes the framework's ID, name, number of atoms, net charge,
   * mass, and other relevant information.
   *
   * \return A string representing the Framework.
   */
  std::string repr() const;

  static Framework makeFAU(const ForceField& forceField, int3 replicate = {1, 1, 1});
  static Framework makeITQ29(const ForceField& forceField, int3 replicate = {1, 1, 1});
  static Framework makeMFI(const ForceField& forceField, int3 replicate = {1, 1, 1});
  static Framework makeCHA(const ForceField& forceField, int3 replicate = {1, 1, 1});
};

/**
 * \brief Parses a string of parameters into a vector of values.
 *
 * Parses a whitespace-separated string of parameters and converts them into a vector of
 * values of type T. Parsing stops if a comment is encountered or if a value cannot be read.
 *
 * \tparam T The type of the values to parse (e.g., int, double).
 * \param arguments The string containing the parameters.
 * \param lineNumber The line number in the input file for error reporting.
 * \return A vector of parsed values of type T.
 *
 * \throws std::runtime_error If no values could be read.
 */
template <typename T>
std::vector<T> parseListOfParameters(const std::string& arguments, std::size_t lineNumber)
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
