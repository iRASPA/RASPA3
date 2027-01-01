module;

module cif_reader;

import std;

import double3;
import skspacegroup;
import skspacegroupdatabase;
import skdefinitions;
import skseitzmatrix;
import skelement;
import scanner;
import characterset;
import atom;
import forcefield;
import simulationbox;
import stringutils;
import charge_equilibration_wilmer_snurr;
import pacman_charge;

std::optional<CIFReader::UseChargesFrom> CIFReader::pacmanModelFromString(std::string_view value)
{
  const std::string text(value);
  if (caseInSensStringCompare(text, "DDEC6") || caseInSensStringCompare(text, "DDEC"))
  {
    return UseChargesFrom::PACMAN_DDEC6;
  }
  if (caseInSensStringCompare(text, "Bader"))
  {
    return UseChargesFrom::PACMAN_Bader;
  }
  if (caseInSensStringCompare(text, "CM5"))
  {
    return UseChargesFrom::PACMAN_CM5;
  }
  if (caseInSensStringCompare(text, "REPEAT"))
  {
    return UseChargesFrom::PACMAN_REPEAT;
  }
  return std::nullopt;
}

std::string_view CIFReader::useChargesFromName(UseChargesFrom source) noexcept
{
  switch (source)
  {
    case UseChargesFrom::PseudoAtoms:
      return "PseudoAtoms";
    case UseChargesFrom::CIF_File:
      return "CIF_File";
    case UseChargesFrom::ChargeEquilibration:
      return "ChargeEquilibration";
    case UseChargesFrom::PACMAN:
      return "PACMAN";
    case UseChargesFrom::PACMAN_DDEC6:
      return "PACMAN_DDEC6";
    case UseChargesFrom::PACMAN_Bader:
      return "PACMAN_Bader";
    case UseChargesFrom::PACMAN_CM5:
      return "PACMAN_CM5";
    case UseChargesFrom::PACMAN_REPEAT:
      return "PACMAN_REPEAT";
  }
  return "PseudoAtoms";
}

CIFReader::CIFReader(const std::string& content)
    :scanner(content, CharacterSet::whitespaceAndNewlineCharacterSet())
{
}

namespace
{
/// The start of the word the scanner just read.
std::string::const_iterator wordBegin(const Scanner& scanner, const std::string& word)
{
  return scanner.scanLocation() - static_cast<std::ptrdiff_t>(word.size());
}

/// A CIF 1.1 text field: a ';' as the first character of a line opens it, and the next ';' that is the first
/// character of a line closes it; everything in between, whitespace, quotes, '#', '_tags' and 'loop_' included, is
/// one value. When the word just scanned opens one, the scanner moves past the closing ';' and the text (trimmed of
/// the surrounding whitespace) is returned. (The words of a text field were read as values and keywords of their own.)
std::optional<std::string> consumeTextField(Scanner& scanner, const std::string& word)
{
  if (!word.starts_with(';')) return std::nullopt;
  const std::string& text = scanner.string();
  const std::string::const_iterator begin = wordBegin(scanner, word);
  if (begin != text.cbegin() && *(begin - 1) != '\n' && *(begin - 1) != '\r') return std::nullopt;
  const std::size_t open = static_cast<std::size_t>(begin - text.cbegin());
  std::size_t close = open + 1;
  while (true)
  {
    close = text.find(';', close);
    if (close == std::string::npos)
    {
      // unterminated: the text field runs to the end of the file
      close = text.size();
      break;
    }
    if (text[close - 1] == '\n' || text[close - 1] == '\r') break;
    ++close;
  }
  std::string content = text.substr(open + 1, close - open - 1);
  scanner.setScanLocation(close < text.size() ? text.cbegin() + static_cast<std::ptrdiff_t>(close + 1) : text.cend());
  const std::size_t first = content.find_first_not_of(" \t\r\n");
  if (first == std::string::npos) return std::string{};
  const std::size_t last = content.find_last_not_of(" \t\r\n");
  return content.substr(first, last - first + 1);
}

/// A CIF 1.1 quoted string: it opens with a ' or " that starts a word and closes at the same quote followed by
/// whitespace or the end of the file (so 'a dog's life' is one value); it does not run past the end of its line.
/// When the word just scanned opens one, the scanner moves past the closing quote and the text inside the quotes is
/// returned, its whitespace kept as written.
std::optional<std::string> consumeQuotedString(Scanner& scanner, const std::string& word)
{
  if (word.empty() || (word.front() != '\'' && word.front() != '"')) return std::nullopt;
  const char quote = word.front();
  const std::string& text = scanner.string();
  const std::size_t open = static_cast<std::size_t>(wordBegin(scanner, word) - text.cbegin());
  std::size_t position = open + 1;
  while (position < text.size() && text[position] != '\n' && text[position] != '\r')
  {
    if (text[position] == quote &&
        (position + 1 == text.size() || std::isspace(static_cast<unsigned char>(text[position + 1]))))
    {
      scanner.setScanLocation(text.cbegin() + static_cast<std::ptrdiff_t>(position + 1));
      return text.substr(open + 1, position - open - 1);
    }
    ++position;
  }
  // unterminated on its line: the rest of the line, without the opening quote
  scanner.setScanLocation(text.cbegin() + static_cast<std::ptrdiff_t>(position));
  return text.substr(open + 1, position - open - 1);
}

/// Whether a word is no value: a tag, or a keyword (the next loop_, a data block, a save frame, or the STAR stop_ and
/// global_).
bool isTagOrKeyword(const std::string& word)
{
  std::string lowered = word;
  std::transform(lowered.begin(), lowered.end(), lowered.begin(),
                 [](char c) { return static_cast<char>(std::tolower(static_cast<unsigned char>(c))); });
  return lowered.starts_with("_") || lowered.starts_with("loop_") || lowered.starts_with("data_") ||
         lowered.starts_with("save_") || lowered.starts_with("stop_") || lowered.starts_with("global_");
}

/// The first word of the next value, past the comments in front of it. Nothing at the end of the file, or where a tag
/// or keyword stands in place of a value: the scanner then stays where it was.
std::optional<std::string> firstWordOfValue(Scanner& scanner)
{
  const std::string::const_iterator previousScanLocation = scanner.scanLocation();
  std::string word;
  while (scanner.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), word))
  {
    if (word.starts_with('#'))
    {
      // (a comment runs to the end of its line)
      std::string comment;
      scanner.scanLine(comment);
      continue;
    }
    if (isTagOrKeyword(word))
    {
      scanner.setScanLocation(previousScanLocation);
      return std::nullopt;
    }
    return word;
  }
  return std::nullopt;
}

/// The name in front of the digits of a label (Zn1, O12) and of the oxidation state of a type symbol in either
/// notation (Zn2+, O2-, Na+, Cl-, Zn+2, O-2); empty when nothing is in front of them.
std::string withoutDigitsAndOxidationState(std::string name)
{
  std::replace_if(
      name.begin(), name.end(),
      [](char c) { return std::isdigit(static_cast<unsigned char>(c)) || c == '+' || c == '-'; }, ' ');
  std::istringstream stripped(name);
  std::string token;
  if (!(stripped >> token)) return {};
  return token;
}
}  // namespace

auto CIFReader::readCIFString(const std::string& content, const ForceField& forceField, CIFReader::UseChargesFrom useChargesFrom) ->
                              std::expected<std::tuple<SimulationBox, std::size_t, std::vector<Atom>, std::vector<Atom>>, CIFReader::ParseError>
{
  CIFReader cif_reader(content);

  while (!cif_reader.scanner.isAtEnd())
  {
    std::string tempString;

    // scan to first keyword
    if (cif_reader.scanner.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), tempString))
    {
      // the value of a tag that is not read (_publ_section_comment, _journal_name_full) can be a text field or a
      // quoted string: skipped whole, its words ('loop_', '_cell_length_a' in a comment) are no keywords
      if (consumeTextField(cif_reader.scanner, tempString) || consumeQuotedString(cif_reader.scanner, tempString))
      {
        continue;
      }

      // the tags and keywords of a CIF are case-insensitive (CIF 1.1): compared in lower case below (a file that
      // wrote _CELL_LENGTH_A or _Atom_Site_Fract_X was read without its cell or atoms)
      std::string keyword = tempString;
      std::transform(keyword.begin(), keyword.end(), keyword.begin(),
                     [](unsigned char character) { return static_cast<char>(std::tolower(character)); });

      if (keyword.starts_with(std::string("_audit")))
      {
        cif_reader.parseAudit(keyword);
      }
      else if (keyword.starts_with(std::string("_chemical")))
      {
        cif_reader.parseChemical(keyword);
      }
      else if (keyword.starts_with("_cell"))
      {
        cif_reader.parseCell(keyword);
      }
      else if (keyword.starts_with(std::string("_symmetry")))
      {
        cif_reader.parseSymmetry(keyword);
      }
      else if (keyword.starts_with(std::string("_space_group")))
      {
        cif_reader.parseSymmetry(keyword);
      }
      else if (keyword.starts_with(std::string("data_")))
      {
        // One structure is read: the first data block that has atoms. Read on to the end of the file, the atoms
        // and symmetry operations of every later block were added to it, in the cell of the last one.
        if (!cif_reader.fractionalAtoms.empty()) break;
        // (a block without atoms, 'data_global' with the publication details say, is not part of the structure:
        // a cell or space group it gave was kept for the block that followed)
        cif_reader.resetBlock();
        cif_reader.parseName(keyword);
      }
      else if (keyword.starts_with(std::string("loop_")))
      {
        if(auto loop = cif_reader.parseLoop(keyword, forceField); !loop.has_value()) return std::unexpected(loop.error());
      }
      else if (keyword.starts_with("#"))
      {
        cif_reader.skipComment();
      };
    }
  }

  // no cell (an empty file, or no CIF at all): the box would have no volume and no inverse
  if (!(cif_reader.a > 0.0) || !(cif_reader.b > 0.0) || !(cif_reader.c > 0.0))
  {
    return std::unexpected(CIFReader::ParseError::invalidInput);
  }

  // The box decides whether it is rectangular, by its own test on the angles: decided here within 1e-3 degrees, a
  // cell of 90.0005 degrees had a tilted cell matrix and the minimum image of a rectangular box, which reads the
  // diagonal alone.
  // angles that span no cell (one of zero or 180 degrees, or three that do not close): no volume, no inverse
  {
    const auto open = [](double degrees) { return degrees > 0.0 && degrees < 180.0; };
    const double cosAlpha = std::cos(cif_reader.alpha * std::numbers::pi / 180.0);
    const double cosBeta = std::cos(cif_reader.beta * std::numbers::pi / 180.0);
    const double cosGamma = std::cos(cif_reader.gamma * std::numbers::pi / 180.0);
    const double closure = 1.0 - cosAlpha * cosAlpha - cosBeta * cosBeta - cosGamma * cosGamma +
                           2.0 * cosAlpha * cosBeta * cosGamma;
    if (!open(cif_reader.alpha) || !open(cif_reader.beta) || !open(cif_reader.gamma) || !(closure > 1.0e-12))
    {
      return std::unexpected(CIFReader::ParseError::invalidInput);
    }
  }

  SimulationBox simulation_box(cif_reader.a, cif_reader.b, cif_reader.c,
                               cif_reader.alpha * std::numbers::pi / 180.0,
                               cif_reader.beta * std::numbers::pi / 180.0,
                               cif_reader.gamma * std::numbers::pi / 180.0);

  cif_reader.resolveSpaceGroupHallNumber(simulation_box);

  // The charges of a file that gives them per atom type (_atom_type_partial_charge) and not per site: taken for
  // the sites of that type. Without them 'UseChargesFrom' : 'CIF_File' left every charge at zero.
  // The type of a site is its _atom_site_type_symbol, as written. A site without one is of the type that its label
  // names (CIF core dictionary, _atom_site_label), in the order in which its pseudo-atom is looked up: the label as
  // written, then the label without its digits and oxidation state (O12 is of type O). Such a site was looked up
  // under an empty symbol, which no type has: a file with labels only and the charges per type had every charge
  // left at zero.
  for (std::size_t i = 0; i < cif_reader.fractionalAtoms.size(); ++i)
  {
    if (cif_reader.fractionalAtomHasSiteCharge[i]) continue;
    const std::string& typeSymbol = cif_reader.fractionalAtomTypeSymbols[i];
    auto typeCharge = cif_reader.atomTypeCharges.end();
    if (typeSymbol.empty())
    {
      const std::string& siteLabel = cif_reader.fractionalAtomSiteLabels[i];
      typeCharge = cif_reader.atomTypeCharges.find(siteLabel);
      if (const std::string name = withoutDigitsAndOxidationState(siteLabel);
          typeCharge == cif_reader.atomTypeCharges.end() && !name.empty())
      {
        typeCharge = cif_reader.atomTypeCharges.find(name);
      }
    }
    else
    {
      typeCharge = cif_reader.atomTypeCharges.find(typeSymbol);
    }
    if (typeCharge != cif_reader.atomTypeCharges.end())
    {
      cif_reader.fractionalAtoms[i].charge = typeCharge->second;
    }
  }

  if (useChargesFrom == UseChargesFrom::PseudoAtoms)
  {
    for (Atom& atom : cif_reader.fractionalAtoms)
    {
      atom.charge = forceField.pseudoAtoms[atom.type].charge;
    }
  }

  for (std::size_t i = 0; i < cif_reader.fractionalAtoms.size(); ++i)
  {
    cif_reader.fractionalAtoms[i].moleculeId = static_cast<std::uint32_t>(i);
  }

  std::vector<Atom> atoms = CIFReader::expandDefinedAtomsToUnitCell(simulation_box, cif_reader.spaceGroupHallNumber.value_or(1), cif_reader.fractionalAtoms, cif_reader.symmetryOperationStrings);

  auto assignSymmetrizedChargesFromUnitCell = [&](const std::vector<Atom>& unit_cell_atoms_cartesian)
  {
    std::vector<std::size_t> count_charge(cif_reader.fractionalAtoms.size());
    std::vector<double> sum_charge(cif_reader.fractionalAtoms.size());
    for (const Atom& atom : unit_cell_atoms_cartesian)
    {
      ++count_charge[atom.moleculeId];
      sum_charge[atom.moleculeId] += atom.charge;
    }
    for (std::size_t i = 0; i < cif_reader.fractionalAtoms.size(); ++i)
    {
      if (count_charge[i] > 0)
      {
        cif_reader.fractionalAtoms[i].charge = sum_charge[i] / static_cast<double>(count_charge[i]);
      }
    }
    // a defined atom whose whole orbit was removed as duplicates of a later atom's (a redundant symmetry-equivalent
    // site, or disorder) has no atom of its own in the unit cell: its charge is that of the site it coincides with
    // (the average over none used to be 0/0, NaN); an atom that coincides with nothing keeps the charge it had
    for (std::size_t i = 0; i < cif_reader.fractionalAtoms.size(); ++i)
    {
      if (count_charge[i] > 0) continue;
      const double3 position = simulation_box.cell * cif_reader.fractionalAtoms[i].position;
      for (const Atom& atom : unit_cell_atoms_cartesian)
      {
        const double3 dr = simulation_box.applyPeriodicBoundaryConditions(position - atom.position);
        if (double3::dot(dr, dr) < 0.1 * 0.1)
        {
          cif_reader.fractionalAtoms[i].charge = cif_reader.fractionalAtoms[atom.moleculeId].charge;
          break;
        }
      }
    }
    for (Atom& atom : atoms)
    {
      atom.charge = cif_reader.fractionalAtoms[atom.moleculeId].charge;
    }
  };

  if (useChargesFrom == UseChargesFrom::ChargeEquilibration)
  {
    std::vector<Atom> unit_cell_atoms_cartesian = atoms;
    for (Atom& atom : unit_cell_atoms_cartesian)
    {
      atom.position = simulation_box.cell * atom.position;
    }

    ChargeEquilibration::computeChargeEquilibration(forceField, simulation_box, unit_cell_atoms_cartesian,
                                                    ChargeEquilibration::Type::PeriodicEwaldSum);
    assignSymmetrizedChargesFromUnitCell(unit_cell_atoms_cartesian);
  }
  else if (CIFReader::isPACMAN(useChargesFrom))
  {
    PACMANCharge::Model pacmanModel = PACMANCharge::Model::DDEC6;
    switch (useChargesFrom)
    {
      case UseChargesFrom::PACMAN:
      case UseChargesFrom::PACMAN_DDEC6:
        pacmanModel = PACMANCharge::Model::DDEC6;
        break;
      case UseChargesFrom::PACMAN_Bader:
        pacmanModel = PACMANCharge::Model::Bader;
        break;
      case UseChargesFrom::PACMAN_CM5:
        pacmanModel = PACMANCharge::Model::CM5;
        break;
      case UseChargesFrom::PACMAN_REPEAT:
        pacmanModel = PACMANCharge::Model::REPEAT;
        break;
      default:
        break;
    }

    std::vector<Atom> unit_cell_atoms_fractional = atoms;
    PACMANCharge::computePACMANChargesFractional(forceField, simulation_box, unit_cell_atoms_fractional, pacmanModel);
    for (Atom& atom : unit_cell_atoms_fractional)
    {
      atom.position = simulation_box.cell * atom.position;
    }
    assignSymmetrizedChargesFromUnitCell(unit_cell_atoms_fractional);
  }

  return std::tuple<SimulationBox, std::size_t, std::vector<Atom>, std::vector<Atom>>{simulation_box, cif_reader.spaceGroupHallNumber.value_or(1), cif_reader.fractionalAtoms, atoms};
}

void CIFReader::parseLine([[maybe_unused]] std::string& string) {}

void CIFReader::parseAudit([[maybe_unused]] std::string& string) {}

void CIFReader::parseChemical([[maybe_unused]] std::string& string) {}

void CIFReader::parseCell(std::string& string)
{
  if (string == std::string("_cell_length_a") || string == std::string("_cell.length_a"))
  {
    scanCellValue(a);
  }
  if (string == std::string("_cell_length_b") || string == std::string("_cell.length_b"))
  {
    scanCellValue(b);
  }
  if (string == std::string("_cell_length_c") || string == std::string("_cell.length_c"))
  {
    scanCellValue(c);
  }

  if (string == std::string("_cell_angle_alpha") || string == std::string("_cell.angle_alpha"))
  {
    scanCellValue(alpha);
  }
  if (string == std::string("_cell_angle_beta") || string == std::string("_cell.angle_beta"))
  {
    scanCellValue(beta);
  }
  if (string == std::string("_cell_angle_gamma") || string == std::string("_cell.angle_gamma"))
  {
    scanCellValue(gamma);
  }
}

void CIFReader::parseSymmetry(std::string& string)
{
  if (string == std::string("_symmetry_cell_settings"))
  {
    return;
  }

  // (the tags are compared in lower case: CIF tags are case-insensitive, and the reader lowers them)
  // prefer setting spacegroup based on Hall-symbol
  // the IUCr core dictionary names it '_space_group_name_Hall' (CIF1) and '_space_group.name_Hall' (CIF2 / DDLm);
  // '_symmetry_space_group_name_Hall' is the older, deprecated name
  if ((string == std::string("_symmetry_space_group_name_hall")) ||
      (string == std::string("_symmetry.space_group_name_hall")) || (string == std::string("_space_group_name_hall")) ||
      (string == std::string("_space_group.name_hall")))
  {
    std::optional<std::string> possibleString = scanString();

    if (possibleString)
    {
      // Only a symbol that names a setting counts. The result of the look-up was assigned as it came, so a
      // placeholder ('?', '.', '') or a symbol that is not tabulated erased the setting an earlier
      // Hermann-Mauguin symbol or group number had given, and the crystal was expanded in P 1.
      if (const std::optional<std::size_t> hallNumber = SKSpaceGroup::HallNumber(*possibleString))
      {
        hallNumberOfHallSymbol = hallNumber;
      }
    }
  }

  // (the name of an mmCIF file, which was not read: with that name alone the structure was expanded in P 1. Its
  // companion '_symmetry.pdbx_full_space_group_name_H-M' tells the setting where this one may not, the axes of a
  // rhombohedral group say, and is kept whatever the order of the two.)
  const bool shortName = string == std::string("_symmetry.space_group_name_h-m");
  if ((string == std::string("_space_group_name_h-m_alt")) || (string == std::string("_space_group.name_h-m_alt")) ||
      (string == std::string("_symmetry_space_group_name_h-m")) || shortName ||
      (string == std::string("_symmetry.pdbx_full_space_group_name_h-m")))
  {
    std::optional<std::string> possibleString = scanString();
    if (possibleString && !(shortName && hallNumberOfHermannMauguinSymbol.has_value()))
    {
      // (a symbol that names no setting, a placeholder say, leaves the one of an earlier tag of this kind)
      if (const std::optional<std::size_t> hallNumber = SKSpaceGroup::HallNumberFromHMString(*possibleString))
      {
        hmSymbol = *possibleString;
        hallNumberOfHermannMauguinSymbol = hallNumber;
      }
      else if (hmSymbol.empty())
      {
        hmSymbol = *possibleString;
      }
    }
  }

  // (CIF2 / DDLm names it '_space_group.IT_number')
  if ((string == std::string("_space_group_it_number")) || (string == std::string("_space_group.it_number")) ||
      (string == std::string("_symmetry_int_tables_number")) || (string == std::string("_symmetry.int_tables_number")))
  {
    // (as for the symbols above: a number that names no group, the nought that a placeholder '?' or '.' is read
    // as, leaves the group of an earlier tag of this kind. It was assigned as it came, and a file that gives the
    // number under one name and a placeholder under the other was expanded in P 1.)
    const std::size_t number = scanInt();
    if (const std::optional<std::size_t> hallNumber = SKSpaceGroup::HallNumberFromSpaceGroupNumber(number))
    {
      spaceGroupInternationalNumber = number;
      hallNumberOfInternationalNumber = hallNumber;
    }
    else if (!spaceGroupInternationalNumber.has_value())
    {
      spaceGroupInternationalNumber = number;
    }
  }

  // The setting is taken from the most specific tag the block gives, whatever the order of the tags: the Hall
  // symbol, then the Hermann-Mauguin symbol, then the number of the International Tables, which names a group
  // and no setting. The first tag read used to win over a later Hermann-Mauguin symbol or number, so a file
  // that wrote _space_group_IT_number before _space_group_name_H-M_alt got the first setting of the group:
  // an axis permutation, an origin choice ('F d -3 m :1') or rhombohedral axes (':R') were not seen.
  spaceGroupHallNumberFromHallSymbol = hallNumberOfHallSymbol.has_value();
  spaceGroupHallNumber = hallNumberOfHallSymbol              ? hallNumberOfHallSymbol
                         : hallNumberOfHermannMauguinSymbol ? hallNumberOfHermannMauguinSymbol
                                                            : hallNumberOfInternationalNumber;
}

namespace
{
/// The setting whose operations are exactly the given ones, or nothing if no setting reproduces them.
///
/// This is deliberately not SKSpaceGroup::matchSpaceGroup, which is free to change basis and so answers
/// "which group is this" rather than "which setting are these coordinates in"; asked the latter about
/// ferrierite it returns the standard Pnnm for a file written in Pmnn. Two settings of one group differ
/// by a permutation of the axes or a shift of the origin, both of which move a general point, so the
/// orbit of a point lying on no symmetry element distinguishes them.
std::optional<std::size_t> settingFromSymmetryOperations(const std::vector<SKSeitzMatrix>& operations)
{
  const double3 generalPoint(0.13411, 0.25703, 0.38119);

  auto gather = [](std::vector<double3> positions)
  {
    std::vector<double3> unique{};
    for (const double3& position : positions)
    {
      const double3 wrapped = double3::fract(position);
      const bool seen = std::ranges::any_of(unique,
                                            [&](const double3& other)
                                            {
                                              double3 delta = wrapped - other;
                                              delta.x -= std::rint(delta.x);
                                              delta.y -= std::rint(delta.y);
                                              delta.z -= std::rint(delta.z);
                                              return delta.length_squared() < 1.0e-8;
                                            });
      if (!seen) unique.push_back(wrapped);
    }
    return unique;
  };

  std::vector<double3> fromFile{};
  fromFile.reserve(operations.size());
  for (const SKSeitzMatrix& operation : operations)
  {
    fromFile.push_back(operation.rotation * generalPoint + operation.translation);
  }
  const std::vector<double3> target = gather(fromFile);

  for (std::size_t hallNumber = 1; hallNumber < SKSpaceGroupDataBase::spaceGroupData.size(); ++hallNumber)
  {
    const std::vector<double3> candidate = gather(SKSpaceGroup(hallNumber).listOfSymmetricPositions(generalPoint));
    if (candidate.size() != target.size()) continue;

    if (std::ranges::all_of(target,
                            [&](const double3& position)
                            {
                              return std::ranges::any_of(candidate,
                                                         [&](const double3& other)
                                                         {
                                                           double3 delta = position - other;
                                                           delta.x -= std::rint(delta.x);
                                                           delta.y -= std::rint(delta.y);
                                                           delta.z -= std::rint(delta.z);
                                                           return delta.length_squared() < 1.0e-8;
                                                         });
                            }))
    {
      return hallNumber;
    }
  }

  return std::nullopt;
}
}  // namespace

void CIFReader::resolveSpaceGroupHallNumber(const SimulationBox& simulation_box)
{
  if (symmetryOperationStrings.empty())
  {
    return;
  }

  // A Hall symbol names one setting and nothing else, so it is already the answer. A Hermann-Mauguin
  // symbol is not: forty of them cover more than one setting, mostly the pairs that differ only in
  // where the origin sits. Those are settled below, from the operations the file lists.
  if (spaceGroupHallNumberFromHallSymbol)
  {
    return;
  }

  std::vector<SKSeitzMatrix> operations{};
  operations.reserve(symmetryOperationStrings.size());
  for (const std::string& symmetryOperationString : symmetryOperationStrings)
  {
    if (const std::optional<SKSeitzMatrix> operation =
            SKSpaceGroup::parseCifSymmetryOperation(symmetryOperationString))
    {
      operations.push_back(*operation);
    }
  }

  if (operations.empty())
  {
    return;
  }

  // the centring of the setting named by the file, from the Hall or Hermann-Mauguin symbol (a setting found by
  // the latter knows its own centring, which also covers the rhombohedral axes and H-prefixed spellings)
  Centring centering = Centring::primitive;
  if (spaceGroupHallNumber)
  {
    centering = SKSpaceGroup(spaceGroupHallNumber.value()).spaceGroupSetting().centring();
  }
  else if (!hmSymbol.empty())
  {
    centering = SKSpaceGroup::centringFromHMString(hmSymbol);
  }

  // The setting that reproduces the listed operations, when there is one.
  if (const std::optional<std::size_t> hallNumber = settingFromSymmetryOperations(operations))
  {
    spaceGroupHallNumber = hallNumber;
    return;
  }

  // Otherwise fall back on identifying the group, which tolerates a change of basis and so still says
  // something useful about a file whose operations match no tabulated setting exactly.
  if (const std::optional<std::size_t> hallNumber = SKSpaceGroup::HallNumberFromSymmetryOperations(
          operations, simulation_box.cell, centering, spaceGroupInternationalNumber))
  {
    spaceGroupHallNumber = hallNumber;
  }
}

void CIFReader::parseName([[maybe_unused]] std::string& string) {}

void CIFReader::resetBlock()
{
  spaceGroupHallNumber.reset();
  spaceGroupHallNumberFromHallSymbol = false;
  hallNumberOfHallSymbol.reset();
  hallNumberOfHermannMauguinSymbol.reset();
  hallNumberOfInternationalNumber.reset();
  spaceGroupInternationalNumber.reset();
  hmSymbol.clear();
  symmetryOperationStrings.clear();
  a = 0.0;
  b = 0.0;
  c = 0.0;
  alpha = 90.0;
  beta = 90.0;
  gamma = 90.0;
  atomTypeCharges.clear();
}

void CIFReader::skipComment()
{
  // The rest of the line, which is empty after a comment of one word ('#', '#=====', '#angstrom'). A scan up to the
  // next newline first skips the white space in front of it, newlines as well: after such a comment it went on to the
  // next line that holds something and dropped that one (a cell angle, the space group, 'loop_', an atom).
  std::string tempString;
  scanner.scanLine(tempString);
}

std::expected<void, CIFReader::ParseError> CIFReader::parseLoop([[maybe_unused]] std::string& string, const ForceField& forceField)
{
  std::string tempString;
  std::string::const_iterator previousScanLocation;
  std::vector<std::string> tags;

  // part 1: read the 'tags'
  previousScanLocation = scanner.scanLocation();
  while (scanner.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), tempString) &&
         (tempString.size() > 0) &&
         (tempString.starts_with(std::string("_")) || (tempString.starts_with(std::string("#")))))
  {
    // (case-insensitive, as the keywords: compared in lower case)
    std::string tag = tempString;
    std::transform(tag.begin(), tag.end(), tag.begin(),
                   [](unsigned char character) { return static_cast<char>(std::tolower(character)); });

    if (tag.starts_with(std::string("_")))
    {
      tags.push_back(tag);
      previousScanLocation = scanner.scanLocation();
    }
    else
    {
      // a comment among the tags runs to the end of its line: its words are not tags, and reading them as the
      // first value ended the header there
      skipComment();
      previousScanLocation = scanner.scanLocation();
    }
  }

  // set scanner back to the first <value>
  scanner.setScanLocation(previousScanLocation);

  // the operations under their DDL1 and DDL2 names, and under the current IUCr names of the space-group dictionary
  const auto isSymmetryOperationTag = [](const std::string& tag)
  {
    return tag == std::string("_symmetry_equiv_pos_as_xyz") || tag == std::string("_symmetry.equiv_pos_as_xyz") ||
           tag == std::string("_space_group_symop_operation_xyz") ||
           tag == std::string("_space_group_symop.operation_xyz");
  };
  const bool isSymmetryLoop = std::ranges::any_of(tags, isSymmetryOperationTag);

  if (isSymmetryLoop)
  {
    std::optional<std::string> symmetryValue = std::nullopt;
    do
    {
      for (const std::string& tag : tags)
      {
        if (isSymmetryOperationTag(tag))
        {
          symmetryValue = parseValue();
          if (symmetryValue)
          {
            symmetryOperationStrings.push_back(*symmetryValue);
          }
        }
        else
        {
          symmetryValue = parseValue();
        }
      }
    } while (symmetryValue);

    return std::expected<void, CIFReader::ParseError>();
  }

  std::optional<std::string> value1 = std::nullopt;
  do
  {
    std::map<std::string, std::string> dictionary{};

    for (const std::string& tag : tags)
    {
      if ((value1 = parseValue()))
      {
        // the DDL2 tags (_atom_site.fract_x) are read as their DDL1 equivalents (_atom_site_fract_x)
        if (tag.starts_with("_atom_site."))
        {
          dictionary["_atom_site_" + tag.substr(std::string_view("_atom_site.").size())] = *value1;
        }
        else
        {
          dictionary[tag] = *value1;
        }
      }
    }

    // a row of the atom types: the charge of a type, for the sites that give none of their own
    if (value1 && (dictionary.contains("_atom_type_symbol") || dictionary.contains("_atom_type.symbol")))
    {
      const std::string symbol = dictionary.contains("_atom_type_symbol") ? dictionary["_atom_type_symbol"]
                                                                          : dictionary["_atom_type.symbol"];
      for (const char* tag : {"_atom_type_partial_charge", "_atom_type.partial_charge"})
      {
        const auto charge = dictionary.find(tag);
        if (charge == dictionary.end() || charge->second == "?" || charge->second == ".") continue;
        atomTypeCharges[symbol] = scanDouble(charge->second);
      }
    }

    if (value1)
    {
      // an atom row has a type symbol or a site label (CSD, ICSD and RASPA2 files often give the label only)
      const std::map<std::string, std::string>::iterator index = dictionary.find(std::string("_atom_site_type_symbol"));
      if (index != dictionary.end() || dictionary.contains("_atom_site_label"))
      {
        // the type symbol is kept as written, so that a pseudo-atom named after the full symbol (O2-, Zn2+) is
        // found before the symbol is stripped to its element
        const std::string chemicalElement = index != dictionary.end() ? index->second : std::string{};

        // Before the pseudo-atom is looked up: a second table keyed by the site label (anisotropic displacements,
        // say) has no coordinates and is not a list of atoms, and its labels need not name a pseudo-atom.
        if (!dictionary.contains("_atom_site_fract_x") || !dictionary.contains("_atom_site_fract_y") ||
            !dictionary.contains("_atom_site_fract_z"))
        {
          if (dictionary.contains("_atom_site_cartn_x") || dictionary.contains("_atom_site_Cartn_x"))
          {
            // Cartesian coordinates are not read: an input that can not be used, rather than no atoms
            return std::unexpected(CIFReader::ParseError::invalidInput);
          }
          continue;
        }

        Atom atom = Atom();

        auto lookUpExact = [&](const std::string& name) -> std::optional<std::size_t>
        { return name.empty() ? std::nullopt : forceField.findPseudoAtom(name); };
        auto lookUpStripped = [&](std::string name) -> std::optional<std::size_t>
        {
          // the digits of a label (Zn1, O12) and the oxidation state of a type symbol in either notation (Zn2+,
          // O2-, Na+, Cl-, Zn+2, O-2) go; what is left in front is the name
          const std::string token = withoutDigitsAndOxidationState(std::move(name));
          if (token.empty()) return std::nullopt;
          return forceField.findPseudoAtom(token);
        };

        // The site label names the pseudo-atom when the force field has one of that name (Zn1 with its own
        // oxidation state next to a generic Zn, as in RASPA2 force fields); the element, _atom_site_type_symbol,
        // used to be tried first and took the generic type for the site. A label that is only a name (T1, O1 in
        // the IZA files) is not a pseudo-atom, and the element is used, as before. Digits are stripped last, so
        // that an exact type never loses to a stripped label or element. Of these two the type symbol comes first
        // in each of its notations: it states the element, where a stripped label only suggests one (a site Si1 that
        // holds Al3+ was read as Si, and one that holds Al as Al).
        std::string siteLabel;
        if (std::map<std::string, std::string>::iterator atomSiteIndex =
                dictionary.find(std::string("_atom_site_label"));
            (atomSiteIndex != dictionary.end()))
        {
          siteLabel = atomSiteIndex->second;
        }
        std::optional<std::size_t> index1 = lookUpExact(siteLabel);
        if (!index1.has_value()) index1 = lookUpExact(chemicalElement);
        if (!index1.has_value()) index1 = lookUpStripped(chemicalElement);
        if (!index1.has_value() && !chemicalElement.empty())
        {
          // an element symbol in the wrong case (ZN, CL, zn): a capital first letter and lower-case rest; only the
          // type symbol is normalised, a label like CO1 must not turn into cobalt
          std::string normalized = chemicalElement;
          normalized[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(normalized[0])));
          std::transform(normalized.begin() + 1, normalized.end(), normalized.begin() + 1,
                         [](char c) { return static_cast<char>(std::tolower(static_cast<unsigned char>(c))); });
          index1 = lookUpStripped(normalized);
        }
        if (!index1.has_value()) index1 = lookUpStripped(siteLabel);
        if (!index1.has_value())
        {
          return std::unexpected(CIFReader::ParseError::invalidForceField);
        }
        atom.type = static_cast<std::uint16_t>(index1.value());

        if (std::map<std::string, std::string>::iterator atomSiteForceFieldIndex =
                dictionary.find(std::string("_atom_site_forcefield_label"));
            (atomSiteForceFieldIndex != dictionary.end()))
        {
          //  atom->setUniqueForceFieldName(atomSiteForceFieldIndex->second);
        }

        std::map<std::string, std::string>::iterator atom_site_x = dictionary.find(std::string("_atom_site_fract_x"));
        std::map<std::string, std::string>::iterator atom_site_y = dictionary.find(std::string("_atom_site_fract_y"));
        std::map<std::string, std::string>::iterator atom_site_z = dictionary.find(std::string("_atom_site_fract_z"));
        // An atom row has fractional coordinates. A loop that names the sites without them (Cartesian coordinates
        // only, or another table keyed by the site label) added an atom at the origin for every row.
        if ((atom_site_x == dictionary.end()) || (atom_site_y == dictionary.end()) || (atom_site_z == dictionary.end()))
        {
          if (dictionary.contains("_atom_site_cartn_x") || dictionary.contains("_atom_site_Cartn_x"))
          {
            // Cartesian coordinates are not read: an input that can not be used, rather than no atoms
            return std::unexpected(CIFReader::ParseError::invalidInput);
          }
          continue;
        }
        // A site that was not located ('?', or '.' for a value that does not apply) is no atom of the model: it was
        // read as zero in each coordinate, an atom at the origin.
        {
          const auto unknown = [](const std::string& value) { return value == "?" || value == "."; };
          if (unknown(atom_site_x->second) || unknown(atom_site_y->second) || unknown(atom_site_z->second)) continue;
        }
        // A site that is not fully occupied is one of the alternatives of a disordered model, or a share of a mixed
        // one: the alternatives were all loaded as whole atoms, on top of or next to one another. Which of them is
        // there is not in the file, so the file is refused rather than read as a structure it does not describe.
        if (const auto occupancy = dictionary.find(std::string("_atom_site_occupancy"));
            occupancy != dictionary.end() && occupancy->second != "?" && occupancy->second != ".")
        {
          std::istringstream stream(occupancy->second);
          double value{};
          if ((stream >> value) && value < 1.0 - 1.0e-6)
          {
            return std::unexpected(CIFReader::ParseError::partialOccupancy);
          }
        }
        {
          double3 position;
          // bool succes = false;
          position.x = scanDouble(atom_site_x->second);
          position.y = scanDouble(atom_site_y->second);
          position.z = scanDouble(atom_site_z->second);
          atom.position = position;
        }

        // The charge of the site: _atom_site_charge, or the tags the charge-assignment tools write as a column of
        // the site loop (_atom_type_partial_charge by RASPA2, EQeq, REPEAT and the databases made with them;
        // _atom_site_partial_charge by others). Only the first was read here, and the second only in a loop over
        // the atom types, so that the charges of such a file were all left at zero.
        std::map<std::string, std::string>::iterator atom_charge = dictionary.end();
        for (const char* tag : {"_atom_site_charge", "_atom_site_partial_charge", "_atom_type_partial_charge",
                                "_atom_type.partial_charge"})
        {
          atom_charge = dictionary.find(std::string(tag));
          if (atom_charge != dictionary.end() && atom_charge->second != "?" && atom_charge->second != ".") break;
          atom_charge = dictionary.end();
        }
        // (the label is kept beside the type symbol: the charge of the type of a row without one is looked up under it)
        fractionalAtomTypeSymbols.push_back(chemicalElement);
        fractionalAtomSiteLabels.push_back(siteLabel);
        fractionalAtomHasSiteCharge.push_back(atom_charge != dictionary.end() && atom_charge->second != "?" &&
                                              atom_charge->second != ".");
        if (atom_charge != dictionary.end())
        {
          double q = scanDouble(atom_charge->second);
          bool succes = true;
          // charge = atom_charge->second.split('(').at(0).toDouble(&succes);
          if (succes)
          {
            atom.charge = q;
          }
        }

        if (std::map<std::string, std::size_t>::iterator chemicalElementIndex =
                PredefinedElements::atomicNumberData.find(chemicalElement);
            chemicalElementIndex != PredefinedElements::atomicNumberData.end())
        {
          // atom.type = chemicalElementIndex->second;
        }

        fractionalAtoms.push_back(atom);
      }
    }
  } while (value1);

  return std::expected<void, CIFReader::ParseError>();
}

std::optional<std::string> CIFReader::parseValue()
{
  // (the end of the file after trailing whitespace or a comment: no value, where an empty one was returned and
  // taken for a column of the row)
  const std::optional<std::string> word = firstWordOfValue(scanner);
  if (!word) return std::nullopt;

  // a text field (';' at the start of a line) is one value, whatever its words
  if (std::optional<std::string> textField = consumeTextField(scanner, *word)) return textField;

  // A quoted value ('P 1', '-x, y+1/2, -z') holds whitespace: it runs on to its closing quote, a quote followed by
  // whitespace (CIF 1.1). The words were each taken for a value of their own, which shifted every later column of
  // the row.
  if (std::optional<std::string> quoted = consumeQuotedString(scanner, *word)) return quoted;

  return word;
}

// (The value of a tag outside a loop is found as one in a loop is. The next word was taken whatever it was: the '#' of
// a comment between the tag and its value, which made the group number nought and left the structure in P 1, or the
// next tag where a value is missing.)
std::size_t CIFReader::scanInt()
{
  if (std::optional<std::string> text = parseValue())
  {
    std::replace_if(text->begin(), text->end(), [](unsigned char c) { return !std::isalnum(c); }, ' ');

    std::istringstream ss(*text);
    std::size_t value;
    if (ss >> value)
    {
      return value;
    }
  }
  return 0;
}

// A cell length or angle: the value is kept as it was (an angle at its default of 90 degrees) when the file gives
// none, the placeholders '?' and '.' of a CIF, and a value in quotes ('90.0') is read as the number it holds. Both
// were read as zero, and a cell with an angle of zero has no volume: every fractional position became a NaN.
// (Found as in 'scanInt': an angle after a comment stayed at 90 degrees.)
void CIFReader::scanCellValue(double& value)
{
  const std::optional<std::string> text = parseValue();
  if (!text || *text == "?" || *text == ".") return;
  std::istringstream ss(*text);
  double parsed;
  if (ss >> parsed) value = parsed;
}

double CIFReader::scanDouble()
{
  std::string tempString;
  if (scanner.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), tempString))
  {
    // std::replace_if(tempString.begin(), tempString.end(), [](char c) {return !std::isalnum(c); }, ' ');

    std::istringstream ss(tempString);
    double value;
    if (ss >> value)
    {
      return value;
    }
  }
  return 0.0;
}

double CIFReader::scanDouble(std::string tempString)
{
  // std::replace_if(tempString.begin(), tempString.end(), [](char c) {return !std::isdigit(c); }, ' ');

  std::istringstream ss(tempString);
  double value;
  if (ss >> value)
  {
    return value;
  }
  return 0.0;
}

// A space-group symbol as it is written, with its quotes: the look-up takes them off. Many files leave the quotes out
// that its spaces ask for (P 21/c), or write a qualifier behind them ('F d -3 m' :1), so it is all the words up to the
// end of the line, a comment outside the quotes, or the next tag.
// (It was the whole line: of a symbol with a tag behind it on the same line neither was read, of one after a comment
// the comment was read, and of one in a text field the ';' that closes it was taken for the start of another, which
// swallowed the atoms.)
std::optional<std::string> CIFReader::scanString()
{
  const std::optional<std::string> word = firstWordOfValue(scanner);
  if (!word) return std::nullopt;
  if (std::optional<std::string> textField = consumeTextField(scanner, *word)) return textField;

  const std::string::const_iterator begin = wordBegin(scanner, *word);
  std::string::const_iterator end = scanner.scanLocation();
  if (consumeQuotedString(scanner, *word))
  {
    // (to the closing quote, when there is one that white space follows)
    const std::string::const_iterator close = scanner.scanLocation();
    if (close - begin > 1 && *(close - 1) == *begin) end = close;
    scanner.setScanLocation(end);
  }
  const std::string newlines = CharacterSet::newlineCharacterSet().string();
  std::string next;
  while (scanner.scanUpToCharacters(CharacterSet::whitespaceAndNewlineCharacterSet(), next))
  {
    const std::string_view blanks(end, wordBegin(scanner, next));
    if (blanks.find_first_of(newlines) != std::string_view::npos || next.starts_with('#') || isTagOrKeyword(next))
    {
      break;
    }
    end = scanner.scanLocation();
  }
  scanner.setScanLocation(end);
  return std::string(begin, end);
}

std::vector<Atom> CIFReader::expandDefinedAtomsToUnitCell(const SimulationBox &simulation_box, std::size_t spaceGroupHallNumber, const std::vector<Atom> &definedAtoms, const std::vector<std::string> &symmetryOperationStrings)
{
  // A file that spells out its symmetry operations is also telling us which setting its coordinates are
  // written in, and that is not recoverable from the space-group number alone. Ferrierite arrives as
  // Pmnn, a non-standard setting of Pnnm (#58); generating positions from the standard setting instead
  // puts four of the thirty-six silicons on top of existing atoms, where the overlap test below removes
  // them, and the framework then has holes that read as very deep adsorption sites. So the operations in
  // the file win, and the database is the fallback for files that name a group without listing them.
  std::vector<SKSeitzMatrix> operations{};
  operations.reserve(symmetryOperationStrings.size());
  for (const std::string& symmetryOperationString : symmetryOperationStrings)
  {
    if (const std::optional<SKSeitzMatrix> operation =
            SKSpaceGroup::parseCifSymmetryOperation(symmetryOperationString))
    {
      operations.push_back(*operation);
    }
  }

  // expand the fractional atoms based on the space-group
  std::vector<Atom> fractional_expanded_atoms{};
  fractional_expanded_atoms.reserve(definedAtoms.size() * 256);

  if (!operations.empty())
  {
    for (Atom atomCopy : definedAtoms)
    {
      const double3 definedPosition = atomCopy.position;
      for (const SKSeitzMatrix& operation : operations)
      {
        atomCopy.position = (operation.rotation * definedPosition + operation.translation).fract();
        fractional_expanded_atoms.push_back(atomCopy);
      }
    }
  }
  else
  {
    SKSpaceGroup spaceGroup = SKSpaceGroup(spaceGroupHallNumber);

    for (Atom atomCopy : definedAtoms)
    {
      std::vector<double3> listOfPositions = spaceGroup.listOfSymmetricPositions(atomCopy.position);
      for (const double3& pos : listOfPositions)
      {
        atomCopy.position = pos.fract();
        fractional_expanded_atoms.push_back(atomCopy);
      }
    }
  }

  // eliminate duplicates
  std::vector<Atom> fractionalUnitCellAtoms{};
  for (std::size_t i = 0; i < fractional_expanded_atoms.size(); ++i)
  {
    bool overLap = false;
    double3 cartesian_position_A = simulation_box.cell * fractional_expanded_atoms[i].position;
    for (std::size_t j = i + 1; j < fractional_expanded_atoms.size(); ++j)
    {
      double3 cartesian_position_B = simulation_box.cell * fractional_expanded_atoms[j].position;
      double3 dr = cartesian_position_A - cartesian_position_B;
      dr = simulation_box.applyPeriodicBoundaryConditions(dr);
      double rr = double3::dot(dr, dr);
      if (rr < 0.1 * 0.1)
      {
        overLap = true;
        break;
      }
    }
    if (!overLap)
    {
      fractionalUnitCellAtoms.push_back(fractional_expanded_atoms[i]);
    }
  }

  return fractionalUnitCellAtoms;
}

