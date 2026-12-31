module;

module skposcarparser;

import std;

import finite_value;

import skelement;
import skatom;
import double3;
import double3x3;
import scanner;
import characterset;
import skparser;
import skstructure;
import skcell;
import bool3;

// A number of a POSCAR, the whole token: digits with an optional sign, point and exponent, the exponent also with
// the 'D' that Fortran writes. Read with stod, "0.5D-01" was 0.5 (the rest of the token was dropped, a factor of
// ten), and "nan" and "inf" were numbers that passed every check on the scaling factor and the cell.
double parseNumber(const std::string& token, const std::string& context)
{
  std::string text = token;
  bool wellFormed = !text.empty();
  for (char& character : text)
  {
    if (character == 'D' || character == 'd') character = 'e';
    if (!(std::isdigit(static_cast<unsigned char>(character)) || character == '+' || character == '-' ||
          character == '.' || character == 'e' || character == 'E'))
    {
      wellFormed = false;
    }
  }
  // from_chars takes no leading plus sign
  const std::size_t start = (wellFormed && text.front() == '+') ? 1 : 0;
  // (one sign: with the plus taken off, "+-1.0" was read as -1.0, and a typing error in a file went through as a
  // number)
  if (start == 1 && text.size() > 1 && (text[1] == '+' || text[1] == '-')) wellFormed = false;
  double value{};
  if (wellFormed)
  {
    const char* const first = text.data() + start;
    const char* const last = text.data() + text.size();
    const auto [end, error] = std::from_chars(first, last, value);
    wellFormed = error == std::errc{} && end == last;
  }
  if (!wellFormed)
  {
    throw std::runtime_error(std::format("POSCAR parse error: '{}' is not a number in {}", token, context));
  }
  return value;
}

// Carriage returns as line ends: a file with "\r\n" or with "\r" alone has the lines of one with "\n" (the
// comment line is read up to the "\n", which swallowed a file of "\r" lines whole)
std::string withUnixLineEnds(const std::string& content)
{
  std::string result;
  result.reserve(content.size());
  for (std::size_t i = 0; i < content.size(); ++i)
  {
    if (content[i] == '\r')
    {
      result.push_back('\n');
      if (i + 1 < content.size() && content[i + 1] == '\n') ++i;
    }
    else
    {
      result.push_back(content[i]);
    }
  }
  return result;
}

std::vector<std::string> splitTokens(const std::string& line)
{
  std::vector<std::string> tokens{};
  std::size_t position = 0;

  while (position < line.size())
  {
    while (position < line.size() && std::isspace(static_cast<unsigned char>(line[position])))
    {
      ++position;
    }

    if (position >= line.size())
    {
      break;
    }

    const std::size_t start = position;
    while (position < line.size() && !std::isspace(static_cast<unsigned char>(line[position])))
    {
      ++position;
    }

    tokens.push_back(line.substr(start, position - start));
  }

  return tokens;
}

// '#' and '!' both start a comment (VASP input uses either)
void stripInlineComment(std::string& line)
{
  const std::size_t commentPosition = line.find_first_of("#!");
  if (commentPosition != std::string::npos)
  {
    line.erase(commentPosition);
  }
}

std::string trim(const std::string& string)
{
  std::size_t start = 0;
  while (start < string.size() && std::isspace(static_cast<unsigned char>(string[start])))
  {
    ++start;
  }

  std::size_t end = string.size();
  while (end > start && std::isspace(static_cast<unsigned char>(string[end - 1])))
  {
    --end;
  }

  return string.substr(start, end - start);
}

bool isIntegerToken(const std::string& token)
{
  if (token.empty())
  {
    return false;
  }

  std::size_t index = 0;
  if (token[0] == '+' || token[0] == '-')
  {
    if (token.size() == 1)
    {
      return false;
    }
    index = 1;
  }

  return std::all_of(token.begin() + static_cast<std::ptrdiff_t>(index), token.end(),
                     [](char character) { return std::isdigit(static_cast<unsigned char>(character)); });
}

bool isAllIntegerTokens(const std::vector<std::string>& tokens)
{
  return !tokens.empty() &&
         std::all_of(tokens.begin(), tokens.end(),
                     [](const std::string& token) { return isIntegerToken(token); });
}

// The next line with content; blank lines are skipped by the scanner, and a line holding only a comment is skipped
// here (it used to come back empty, which the callers take for the end of the file).
std::string readLine(Scanner& scanner)
{
  std::string line;
  while (scanner.scanUpToCharacters(CharacterSet::newlineCharacterSet(), line))
  {
    stripInlineComment(line);
    line = trim(line);
    if (!line.empty()) return line;
  }
  return {};
}

std::string readRequiredLine(Scanner& scanner, const std::string& context)
{
  const std::string line = readLine(scanner);
  if (line.empty())
  {
    throw std::runtime_error(std::format("POSCAR parse error: {}", context));
  }

  return line;
}

// The second line: one universal scaling factor, or three factors for the x, y and z components of the lattice
// vectors and the Cartesian positions (VASP). The first of three was taken as the universal one: unit vectors
// under "4.0 5.0 6.0" gave a cubic cell of 4 A instead of a cell of 4 x 5 x 6 A.
struct ScaleFactor
{
  double universal{1.0};
  std::optional<double3> perAxis{};
};

ScaleFactor readScaleFactor(Scanner& scanner)
{
  const std::string scaleLine = readRequiredLine(scanner, "missing universal scaling factor");
  const std::vector<std::string> tokens = splitTokens(scaleLine);
  if (tokens.empty())
  {
    throw std::runtime_error("POSCAR parse error: missing universal scaling factor");
  }

  ScaleFactor factor{};
  factor.universal = parseNumber(tokens.front(), "the universal scaling factor");
  // (a comment may follow the one factor: three factors are three numbers)
  const auto isNumberToken = [](const std::string& token)
  {
    try
    {
      parseNumber(token, "a scaling factor");
      return true;
    }
    catch (const std::exception&)
    {
      return false;
    }
  };
  // Two numbers are neither: the line holds one factor or three. The second was dropped as if it were a comment
  // (text after the factor is one, but a number is not text), so that a line of three factors with one of them
  // missing gave a cell scaled by the first alone, without a word.
  if (tokens.size() >= 2 && isNumberToken(tokens[1]) && !(tokens.size() >= 3 && isNumberToken(tokens[2])))
  {
    throw std::runtime_error(std::format(
        "POSCAR parse error: two scaling factors ('{}' and '{}'); one universal factor or three factors for x, y "
        "and z are expected",
        tokens[0], tokens[1]));
  }
  if (tokens.size() >= 3 && isNumberToken(tokens[1]) && isNumberToken(tokens[2]))
  {
    const double3 axes(factor.universal, parseNumber(tokens[1], "the scaling factor of y"),
                       parseNumber(tokens[2], "the scaling factor of z"));
    if (!(axes.x > 0.0) || !(axes.y > 0.0) || !(axes.z > 0.0))
    {
      throw std::runtime_error("POSCAR parse error: three scaling factors have to be positive");
    }
    factor.perAxis = axes;
  }
  return factor;
}

double3x3 readLatticeVectors(Scanner& scanner, double scale)
{
  double3x3 unitCell{};

  for (int vectorIndex = 0; vectorIndex < 3; ++vectorIndex)
  {
    const std::string line =
        readRequiredLine(scanner, std::format("missing lattice vector {}", vectorIndex + 1));
    const std::vector<std::string> tokens = splitTokens(line);
    if (tokens.size() < 3)
    {
      throw std::runtime_error(std::format("POSCAR parse error: incomplete lattice vector {}", vectorIndex + 1));
    }

    double* components[3][3] = {{&unitCell.ax, &unitCell.ay, &unitCell.az},
                                {&unitCell.bx, &unitCell.by, &unitCell.bz},
                                {&unitCell.cx, &unitCell.cy, &unitCell.cz}};
    for (std::size_t componentIndex = 0; componentIndex < 3; ++componentIndex)
    {
      *components[vectorIndex][componentIndex] = scale * parseNumber(tokens[componentIndex], std::format("lattice vector {}", vectorIndex + 1));
    }
  }

  return unitCell;
}

std::vector<int> parseSpeciesCounts(const std::vector<std::string>& tokens, const std::string& context)
{
  if (tokens.empty())
  {
    throw std::runtime_error(std::format("POSCAR parse error: {}", context));
  }

  std::vector<int> counts{};
  counts.reserve(tokens.size());
  for (const std::string& token : tokens)
  {
    if (!isIntegerToken(token))
    {
      throw std::runtime_error(std::format("POSCAR parse error: expected species count in {}", context));
    }
    // (a count beyond an int left 'std::stoi' as std::out_of_range, not as the parse error of every other line)
    int count = 0;
    try
    {
      count = std::stoi(token);
    }
    catch (const std::exception&)
    {
      throw std::runtime_error(std::format("POSCAR parse error: species count {} in {} is out of range", token, context));
    }
    // a negative count would be summed into the number of atoms and cast to an unsigned size downstream
    if (count < 0)
    {
      throw std::runtime_error(std::format("POSCAR parse error: negative species count {} in {}", count, context));
    }
    counts.push_back(count);
  }

  return counts;
}

std::pair<std::vector<std::string>, std::vector<int>> readSpeciesLines(Scanner& scanner)
{
  const std::string firstSpeciesLine =
      readRequiredLine(scanner, "missing element symbols or species counts");
  const std::vector<std::string> firstTokens = splitTokens(firstSpeciesLine);

  if (isAllIntegerTokens(firstTokens))
  {
    return {{}, parseSpeciesCounts(firstTokens, "species counts line")};
  }

  const std::string countsLine = readRequiredLine(scanner, "missing species counts after element symbols");
  const std::vector<std::string> countTokens = splitTokens(countsLine);
  std::vector<int> counts = parseSpeciesCounts(countTokens, "species counts line");

  if (firstTokens.size() != counts.size())
  {
    throw std::runtime_error(std::format(
        "POSCAR parse error: number of element symbols ({}) does not match number of species counts ({})",
        firstTokens.size(), counts.size()));
  }

  return {firstTokens, counts};
}

bool isSelectiveDynamicsLine(const std::string& line)
{
  // VASP reads the first character alone: 'S' or 's' switches selective dynamics on ("S", "Sel", "selective
  // dynamics"), after any leading blanks
  const std::size_t first = line.find_first_not_of(" \t");
  return first != std::string::npos && (line[first] == 'S' || line[first] == 's');
}

void readCoordinateModeLine(Scanner& scanner, bool& cartesian, bool& hasSelectiveDynamics)
{
  hasSelectiveDynamics = false;

  std::string line = readRequiredLine(scanner, "missing coordinate mode or selective dynamics flag");
  if (isSelectiveDynamicsLine(line))
  {
    hasSelectiveDynamics = true;
    line = readRequiredLine(scanner, "missing coordinate mode after selective dynamics flag");
  }

  const std::vector<std::string> tokens = splitTokens(line);
  if (tokens.empty())
  {
    throw std::runtime_error("POSCAR parse error: missing Direct/Cartesian coordinate mode");
  }

  // VASP reads the first character of the line alone: 'C', 'c', 'K' or 'k' is Cartesian ("Cart" and "Cartesian"
  // are both written by common tools; only the full word and the single letter were accepted), 'D' or 'd' direct.
  const std::string& mode = tokens.front();
  const char first = static_cast<char>(std::tolower(static_cast<unsigned char>(mode.front())));
  if (first == 'd')
  {
    cartesian = false;
    return;
  }

  if (first == 'c' || first == 'k')
  {
    cartesian = true;
    return;
  }

  throw std::runtime_error(
      std::format("POSCAR parse error: expected Direct or Cartesian coordinate mode, got '{}'", mode));
}

double3 parseAtomPosition(const std::vector<std::string>& tokens, bool hasSelectiveDynamics)
{
  const std::size_t minimumTokenCount = hasSelectiveDynamics ? 6 : 3;
  if (tokens.size() < minimumTokenCount)
  {
    throw std::runtime_error("POSCAR parse error: incomplete atom coordinate line");
  }

  return double3(parseNumber(tokens[0], "an atom coordinate line"), parseNumber(tokens[1], "an atom coordinate line"),
                 parseNumber(tokens[2], "an atom coordinate line"));
}

// The selective-dynamics flags of an atom line: 'T' lets the atom move along that lattice vector, 'F' holds it.
// They were neither checked nor kept.
bool3 parseFixedFlags(const std::vector<std::string>& tokens)
{
  std::array<bool, 3> fixed{};
  for (std::size_t i = 0; i < 3; ++i)
  {
    const std::string& flag = tokens[3 + i];
    const char first = static_cast<char>(std::toupper(static_cast<unsigned char>(flag.front())));
    // VASP reads a Fortran logical: T or F, also written .TRUE. and .FALSE.
    const char letter = (first == '.' && flag.size() > 1)
                            ? static_cast<char>(std::toupper(static_cast<unsigned char>(flag[1])))
                            : first;
    if (letter != 'T' && letter != 'F')
    {
      throw std::runtime_error(
          std::format("POSCAR parse error: expected a selective dynamics flag T or F, got '{}'", flag));
    }
    fixed[i] = letter == 'F';
  }
  return bool3(fixed[0], fixed[1], fixed[2]);
}

std::string readFileContents(const std::filesystem::path& path)
{
  std::ifstream input(path);
  if (!input)
  {
    throw std::runtime_error(std::format("POSCAR parse error: could not open '{}'", path.string()));
  }

  const std::string content((std::istreambuf_iterator<char>(input)), std::istreambuf_iterator<char>());
  if (content.empty())
  {
    throw std::runtime_error(std::format("POSCAR parse error: file '{}' is empty", path.string()));
  }

  return content;
}

void assignAtomElement(std::shared_ptr<SKAsymmetricAtom>& atom, const std::string& chemicalElementString,
                     std::size_t speciesIndex)
{
  atom->setDisplayName(chemicalElementString);
  // a VASP species label carries its POTCAR variant ('Fe_pv', 'O_s', 'Fe_pv/5ae3c0' in VASP 5.4 and later): the
  // element is the part before it (the whole label missed the table and took the species index as atomic number,
  // hydrogen for the first species)
  const std::string element = chemicalElementString.substr(0, chemicalElementString.find_first_of("_/"));
  if (const auto elementIterator = PredefinedElements::atomicNumberData.find(element);
      elementIterator != PredefinedElements::atomicNumberData.end())
  {
    atom->setElementIdentifier(elementIterator->second);
  }
  else
  {
    // an unnamed species takes its number in the file for an element; past the table there is none
    atom->setElementIdentifier(speciesIndex + 1 < PredefinedElements::predefinedElements.size() ? speciesIndex + 1
                                                                                                : 0);
  }
}


SKPOSCARParser::SKPOSCARParser(const std::string& content, bool proteinOnlyAsymmetricUnitCell, bool asMolecule,
                               CharacterSet charactersToBeSkipped)
    : SKParser(),
      _scanner(withUnixLineEnds(content), charactersToBeSkipped),
      _proteinOnlyAsymmetricUnitCell(proteinOnlyAsymmetricUnitCell),
      _asMolecule(asMolecule),
      _frame(std::make_shared<SKStructure>()),
      _spaceGroupHallNumber(1)
{
  _frame->kind = SKStructure::Kind::crystal;
}

SKPOSCARParser SKPOSCARParser::fromFile(const std::filesystem::path& path, bool onlyAsymmetricUnitCell,
                                        bool asMolecule)
{
  return fromContent(readFileContents(path), onlyAsymmetricUnitCell, asMolecule);
}

SKPOSCARParser SKPOSCARParser::fromContent(const std::string& content, bool onlyAsymmetricUnitCell, bool asMolecule)
{
  return SKPOSCARParser(content, onlyAsymmetricUnitCell, asMolecule);
}

void SKPOSCARParser::startParsing() noexcept(false)
{
  // the first line is the comment, which may be empty (reading it as a token would skip a blank line and take the
  // scaling factor for the comment)
  std::string comment;
  _scanner.scanLine(comment);
  const ScaleFactor scaleFactors = readScaleFactor(_scanner);
  const double scaleFactor = scaleFactors.perAxis.has_value() ? 1.0 : scaleFactors.universal;
  // three factors scale the Cartesian components one by one
  const double3 axisScale = scaleFactors.perAxis.value_or(double3(1.0, 1.0, 1.0));
  const auto scaleComponents = [&](double3 vector)
  { return double3(axisScale.x * vector.x, axisScale.y * vector.y, axisScale.z * vector.z); };
  // a negative scaling factor is the volume of the cell: the lattice vectors are scaled to it
  double3x3 rawUnitCell = readLatticeVectors(_scanner, 1.0);
  if (scaleFactors.perAxis.has_value())
  {
    rawUnitCell.ax *= axisScale.x;
    rawUnitCell.bx *= axisScale.x;
    rawUnitCell.cx *= axisScale.x;
    rawUnitCell.ay *= axisScale.y;
    rawUnitCell.by *= axisScale.y;
    rawUnitCell.cy *= axisScale.y;
    rawUnitCell.az *= axisScale.z;
    rawUnitCell.bz *= axisScale.z;
    rawUnitCell.cz *= axisScale.z;
  }
  // Every number of the file is finite (parseNumber refuses the others), but what is worked out of them need not be:
  // a product of scaling factors and lattice vectors overflows, and a volume overflows or vanishes. That is asked of
  // the bits, because this is compiled with fast floating-point arithmetic, under which an infinite volume passes
  // the comparison with zero below. Lattice vectors of 1e150 scaled to a volume of 100 (a factor of -100) had an
  // infinite volume and so a scale of zero, a cell of zeros and Cartesian positions that are not numbers; vectors
  // of 1e-100 with a factor of 1e-100 a cell without volume, and vectors of 1e200 with a factor of 1e200 an infinite
  // one. None of them was an error.
  const auto isFiniteMatrix = [](const double3x3& matrix)
  {
    for (const double entry : {matrix.ax, matrix.ay, matrix.az, matrix.bx, matrix.by, matrix.bz, matrix.cx, matrix.cy,
                               matrix.cz})
    {
      if (!isFiniteValue(entry)) return false;
    }
    return true;
  };
  if (!isFiniteMatrix(rawUnitCell))
  {
    throw std::runtime_error("POSCAR parse error: the lattice vectors times the scaling factors are out of range");
  }
  // a zero scaling factor or a cell without volume gave infinite or NaN coordinates instead of an error
  if (scaleFactor == 0.0)
  {
    throw std::runtime_error("POSCAR parse error: the universal scaling factor is zero");
  }
  const double rawVolume = std::abs(rawUnitCell.determinant());
  if (!isFiniteValue(rawVolume))
  {
    throw std::runtime_error("POSCAR parse error: the volume of the lattice vectors is out of range");
  }
  if (!(rawVolume > 0.0))
  {
    throw std::runtime_error("POSCAR parse error: the lattice vectors do not span a cell (zero volume)");
  }
  const double scale = scaleFactor < 0.0 ? std::cbrt(-scaleFactor / rawVolume) : scaleFactor;
  if (!isFiniteValue(scale) || !(scale > 0.0))
  {
    throw std::runtime_error(std::format(
        "POSCAR parse error: the scaling to a cell volume of {} is out of range for these lattice vectors",
        -scaleFactor));
  }
  const double3x3 unitCell = scale * rawUnitCell;
  const double3x3 inverseUnitCell = unitCell.inverse();
  const double volume = std::abs(unitCell.determinant());
  if (!isFiniteMatrix(unitCell) || !isFiniteValue(volume) || !(volume > 0.0) || !isFiniteMatrix(inverseUnitCell))
  {
    throw std::runtime_error(
        "POSCAR parse error: the scaled cell is out of range (its vectors, its volume or its inverse is not a "
        "finite number, or the volume is zero)");
  }
  const auto [elementLabels, speciesCounts] = readSpeciesLines(_scanner);

  bool cartesian = false;
  bool hasSelectiveDynamics = false;
  readCoordinateModeLine(_scanner, cartesian, hasSelectiveDynamics);

  _frame->cell = std::make_shared<SKCell>(unitCell);

  for (std::size_t speciesIndex = 0; speciesIndex < speciesCounts.size(); ++speciesIndex)
  {
    const int numberOfAtoms = speciesCounts[speciesIndex];
    const std::string chemicalElementString =
        speciesIndex < elementLabels.size() ? trim(elementLabels[speciesIndex])
                                            : std::to_string(speciesIndex + 1);

    for (int atomIndex = 0; atomIndex < numberOfAtoms; ++atomIndex)
    {
      const std::string atomLine =
          readRequiredLine(_scanner, "unexpected end of file while reading atom positions");
      const std::vector<std::string> tokens = splitTokens(atomLine);
      const double3 position = parseAtomPosition(tokens, hasSelectiveDynamics);

      std::shared_ptr<SKAsymmetricAtom> atom = std::make_shared<SKAsymmetricAtom>();
      assignAtomElement(atom, chemicalElementString, speciesIndex);
      if (hasSelectiveDynamics) atom->setIsFixed(parseFixedFlags(tokens));
      // Cartesian positions are scaled by the scaling factor like the lattice vectors
      const double3 fractionalPosition = cartesian ? inverseUnitCell * (scale * scaleComponents(position)) : position;
      // (a Cartesian position times the scaling factors can overflow, as the cell can)
      if (!isFiniteValue(fractionalPosition.x) || !isFiniteValue(fractionalPosition.y) ||
          !isFiniteValue(fractionalPosition.z))
      {
        throw std::runtime_error(
            std::format("POSCAR parse error: the position on atom line '{}' is out of range", atomLine));
      }
      atom->setPosition(fractionalPosition);
      // the position that is stored is the fractional one, for either coordinate mode of the file, and the atom is
      // told so: its flag was left at the default, which says that the position is not fractional
      atom->fractional(true);
      _frame->atoms.push_back(atom);
    }
  }

  _movies.push_back({_frame});
}
