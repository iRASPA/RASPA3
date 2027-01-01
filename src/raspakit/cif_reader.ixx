module;

export module cif_reader;

import std;

import scanner;
import characterset;
import atom;
import simulationbox;
import forcefield;

/**
 * \brief Handles the parsing of CIF (Crystallographic Information File) data.
 *
 * The CIFReader struct is responsible for reading and interpreting CIF content,
 * extracting relevant information such as atomic positions, simulation box parameters,
 * and symmetry details. It utilizes a Scanner to navigate through the CIF content
 * and populates structures like fractionalAtoms and simulationBox based on the parsed data.
 */
export struct CIFReader
{
  /**
   * \brief Enumeration for specifying the source of atomic charges.
   *
   * UseChargesFrom defines the source from which atomic charges should be obtained.
   * Options include using charges from pseudo-atoms, the CIF file, Wilmer-Snurr
   * charge equilibration (EQeq), or PACMAN crystal graph convolutional neural networks
   * (DDEC6, Bader, CM5, and REPEAT).
   */
  enum class UseChargesFrom : std::size_t
  {
    PseudoAtoms = 0,          ///< Use charges from pseudo-atoms defined in the force field.
    CIF_File = 1,             ///< Use charges specified in the CIF file.
    ChargeEquilibration = 2,  ///< Compute charges using charge equilibration methods (EQeq).
    PACMAN = 3,               ///< Compute charges using PACMAN (default model: DDEC6).
    PACMAN_DDEC6 = 4,         ///< Compute DDEC6 charges using PACMAN.
    PACMAN_Bader = 5,         ///< Compute Bader charges using PACMAN.
    PACMAN_CM5 = 6,           ///< Compute CM5 charges using PACMAN.
    PACMAN_REPEAT = 7         ///< Compute REPEAT charges using PACMAN.
  };

  static constexpr bool isPACMAN(UseChargesFrom source) noexcept
  {
    return source == UseChargesFrom::PACMAN || source == UseChargesFrom::PACMAN_DDEC6 ||
           source == UseChargesFrom::PACMAN_Bader || source == UseChargesFrom::PACMAN_CM5 ||
           source == UseChargesFrom::PACMAN_REPEAT;
  }

  static std::optional<UseChargesFrom> pacmanModelFromString(std::string_view value);
  static std::string_view useChargesFromName(UseChargesFrom source) noexcept;

  enum class ParseError : std::size_t
  {
    invalidInput = 0,
    invalidForceField = 1,
    partialOccupancy = 2  ///< A site with an occupancy below one: a disordered model, which names no one structure.
  };

  /**
   * \brief Constructs a CIFReader with the given CIF content and force field.
   *
   * Initializes the CIFReader by setting up the scanner with the provided content
   * and processing the CIF data according to the specified force field.
   *
   * \param content The CIF file content as a string.
   * \param forceField The force field to be used for parsing atom types and interactions.
   */
  CIFReader(const std::string& content);

  static auto readCIFString(const std::string& content, const ForceField& forceField, CIFReader::UseChargesFrom useChargesFrom) ->
    std::expected<std::tuple<SimulationBox, std::size_t, std::vector<Atom>, std::vector<Atom>>, CIFReader::ParseError>;


  /**
   * \brief Parses a generic line from the CIF content.
   *
   * Processes a single line of CIF data, extracting relevant information based on the context.
   *
   * \param string The line of CIF content to parse.
   */
  void parseLine(std::string& string);

  /**
   * \brief Parses the audit section of the CIF content.
   *
   * Extracts audit-related information from the CIF data.
   *
   * \param string The audit line from the CIF content.
   */
  void parseAudit(std::string& string);

  /**
   * \brief Parses the chemical section of the CIF content.
   *
   * Extracts chemical composition and related information from the CIF data.
   *
   * \param string The chemical line from the CIF content.
   */
  void parseChemical(std::string& string);

  /**
   * \brief Parses the cell parameters from the CIF content.
   *
   * Extracts cell dimensions and angles to define the simulation box.
   *
   * \param string The cell parameter line from the CIF content.
   */
  void parseCell(std::string& string);

  /**
   * \brief Parses symmetry information from the CIF content.
   *
   * Extracts symmetry-related data, including space group information.
   *
   * \param string The symmetry line from the CIF content.
   */
  void parseSymmetry(std::string& string);

  /**
   * \brief Parses the name section of the CIF content.
   *
   * Extracts naming information from the CIF data.
   *
   * \param string The name line from the CIF content.
   */
  void parseName(std::string& string);

  /**
   * \brief Parses loop constructs within the CIF content.
   *
   * Handles loops in the CIF data, particularly those related to atomic sites.
   *
   * \param string The loop line from the CIF content.
   * \param forceField The force field used for interpreting atom types.
   */
  std::expected<void, ParseError> parseLoop([[maybe_unused]] std::string& string, const ForceField& forceField);

  /**
   * \brief Skips over comment lines in the CIF content.
   *
   * Advances the scanner past any comment lines to continue parsing relevant data.
   */
  void skipComment();

  /**
   * \brief Parses a value from the CIF content.
   *
   * Extracts a single value, ensuring it does not start a new data block or loop.
   *
   * \return An optional string containing the parsed value, or std::nullopt if none.
   */
  std::optional<std::string> parseValue();

  /**
   * \brief Scans and retrieves an integer value from the CIF content.
   *
   * Extracts an integer value, handling any non-alphanumeric characters appropriately.
   *
   * \return The scanned integer value.
   */
  std::size_t scanInt();

  /**
   * \brief Scans and retrieves a double value from the CIF content.
   *
   * Extracts a double-precision floating-point value from the CIF data.
   *
   * \return The scanned double value.
   */
  double scanDouble();
  void scanCellValue(double& value);

  /**
   * \brief Scans and retrieves a double value from a given string.
   *
   * Converts a string to a double, ignoring any non-digit characters.
   *
   * \param tempString The string to convert to a double.
   * \return The converted double value.
   */
  double scanDouble(std::string tempString);

  /**
   * \brief Scans and retrieves a string value from the CIF content.
   *
   * Extracts a value as it is written: the words up to the end of the line, a comment or the next tag, or the text of
   * a text field.
   *
   * \return An optional string containing the scanned value, or std::nullopt if none.
   */
  std::optional<std::string> scanString();

  /// Expands the asymmetric unit to the full cell. When the file lists its own symmetry operations,
  /// pass them: they describe the setting the coordinates are written in, which the Hall number alone
  /// does not preserve.
  static std::vector<Atom> expandDefinedAtomsToUnitCell(
      const SimulationBox &simulation_box, std::size_t spaceGroupHallNumber,
      const std::vector<Atom> &definedAtoms,
      const std::vector<std::string> &symmetryOperationStrings = {});

  void resolveSpaceGroupHallNumber(const SimulationBox& simulation_box);

  Scanner scanner;                                  ///< Scanner object for navigating through the CIF content.
  

  std::vector<Atom> fractionalAtoms;                ///< List of atoms with fractional coordinates.
  std::optional<std::size_t> spaceGroupHallNumber;  ///< Optional space group Hall number.
  /// Whether the Hall number came from a Hall symbol. A Hall symbol fixes the setting; a
  /// Hermann-Mauguin symbol does not, since forty of them name more than one setting.
  bool spaceGroupHallNumberFromHallSymbol{false};
  /// The setting each of the three tags names, kept apart: the Hall number above is taken from them in the order
  /// Hall symbol, Hermann-Mauguin symbol, number of the International Tables, whatever their order in the file.
  std::optional<std::size_t> hallNumberOfHallSymbol;
  std::optional<std::size_t> hallNumberOfHermannMauguinSymbol;
  std::optional<std::size_t> hallNumberOfInternationalNumber;
  std::optional<std::size_t> spaceGroupInternationalNumber;
  std::string hmSymbol;
  std::vector<std::string> symmetryOperationStrings;
  double a{0.0};                                    ///< Cell length a.
  double b{0.0};                                    ///< Cell length b.
  double c{0.0};                                    ///< Cell length c.
  double alpha{90.0};                               ///< Cell angle alpha in degrees.
  double beta{90.0};                                ///< Cell angle beta in degrees.
  double gamma{90.0};                               ///< Cell angle gamma in degrees.
  /// The charges of a loop of atom types (_atom_type_symbol with _atom_type_partial_charge), by type symbol.
  std::map<std::string, double> atomTypeCharges;
  /// Per atom read: its type symbol (empty for a row without one), its label, which names the type of such a row,
  /// and whether its row gave a charge (_atom_site_charge).
  std::vector<std::string> fractionalAtomTypeSymbols;
  std::vector<std::string> fractionalAtomSiteLabels;
  std::vector<bool> fractionalAtomHasSiteCharge;

  /// Forgets what was read of a data block (cell, symmetry, type charges): a new block starts.
  void resetBlock();
};
