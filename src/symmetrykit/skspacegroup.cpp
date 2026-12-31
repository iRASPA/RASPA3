module;

module skspacegroup;

import std;

import int3;
import int3x3;
import double3;
import double3x3;
import ringmatrix;
import matrix;

import skdefinitions;
import skrotationmatrix;
import sktransformationmatrix;
import skseitzmatrix;
import skpointsymmetryset;
import sksymmetryoperationset;
import sksymmetrycell;
import skintegerchangeofbasis;
import skpointgroup;
import skspacegroupdatabase;
import skspacegroupsetting;
import skrotationalchangeofbasis;
import skseitzintegermatrix;
import skintegersymmetryoperationset;

// https://stackoverflow.com/questions/66897068/can-trim-of-a-string-be-done-inplace-with-c20-ranges
/*
inline std::string simplified(const std::string &a)
{
  std::string s = a;
  auto not_space = [](unsigned char c){ return !std::isspace(c); };

    // erase the the spaces at the back first
    // so we don't have to do extra work
    s.erase(
        std::ranges::find_if(s | std::views::reverse, not_space).base(),
        s.end());

    // erase the spaces at the front
    s.erase(
        s.begin(),
        std::ranges::find_if(s, not_space));

    return s;
}*/

inline std::string simplified(const std::string &a)
{
  std::string s = a;

  s.erase(std::find_if(s.rbegin(), s.rend(), [](unsigned char ch) {
        return !std::isspace(ch);
    }).base(), s.end());

  s.erase(s.begin(), std::find_if(s.begin(), s.end(), [](unsigned char ch) {
        return !std::isspace(ch);
    }));

  return s;
}

inline std::string toLower(const std::string &a)
{
  std::string data = a;
  std::transform(data.begin(), data.end(), data.begin(),
    [](unsigned char c){ return std::tolower(c); });
  return data;
}

SKSpaceGroup::SKSpaceGroup(std::size_t HallNumber)
{
  // the table holds the settings 1..530 (and a placeholder at 0); anything beyond used to be read past its end
  if (HallNumber >= SKSpaceGroupDataBase::spaceGroupData.size())
  {
    throw std::out_of_range(std::format("Hall number {} is out of range (the settings are numbered 1 to {})",
                                        HallNumber, SKSpaceGroupDataBase::spaceGroupData.size() - 1));
  }
  _spaceGroupSetting = SKSpaceGroupDataBase::spaceGroupData[HallNumber];
}

bool SKSpaceGroup::matchSpacegroup(std::string spaceSearchGroupString, std::string storedSpaceGroupString)
{
  if (storedSpaceGroupString == spaceSearchGroupString)
  {
    return true;
  }

  if ("'" + storedSpaceGroupString + "'" == spaceSearchGroupString)
  {
    return true;
  }

  if ("\"" + storedSpaceGroupString + "\"" == spaceSearchGroupString)
  {
    return true;
  }
  return false;
}

namespace
{
// whether 'qualifier' (lower case, as "ba-c", "2" or "r") names this setting: its axis qualifier, or its origin
// choice (stored as the number 1 or 2) or axes ('H' or 'R')
bool settingHasQualifier(const SKSpaceGroupSetting& setting, const std::string& qualifier)
{
  if (toLower(setting.qualifier()) == qualifier) return true;
  const char ext = setting.ext();
  if (ext == 0) return false;
  const std::string extQualifier =
      (ext > 0 && ext < 10) ? std::to_string(static_cast<int>(ext))
                            : std::string(1, static_cast<char>(std::tolower(static_cast<unsigned char>(ext))));
  return extQualifier == qualifier;
}

// A symbol as it is compared: without the quotes of a CIF value around it, without spaces at either end, and with
// one space where there were several. The quotes were left on (the CIF reader hands the value over as written) and
// only the spaces outside them removed, so the Hall symbols that start with a space, as the non-centrosymmetric
// ones are tabulated (' P 3 2', ' P 6 2'), matched no symbol as written, and with the spaces removed they are the
// symbols of other groups: ' P 3 2' of P 3 1 2 (149) was read as 'P 32' of P 3_2 (145), with half the operations,
// and ' P 6 2' of P 6 2 2 (177) as P 6_2 (171). Two spaces in a row ("P 3  2") did the same.
std::string normalizedSymbol(const std::string& symbol)
{
  std::string trimmed = simplified(symbol);
  if (trimmed.size() >= 2 && (trimmed.front() == '\'' || trimmed.front() == '"') && trimmed.back() == trimmed.front())
  {
    trimmed = simplified(trimmed.substr(1, trimmed.size() - 2));
  }
  std::string result;
  result.reserve(trimmed.size());
  for (const char c : trimmed)
  {
    const bool space = std::isspace(static_cast<unsigned char>(c)) != 0;
    if (space && !result.empty() && result.back() == ' ') continue;
    result.push_back(space ? ' ' : c);
  }
  return result;
}

// The short Hermann-Mauguin symbol of a monoclinic setting with unique axis b, "P 21/c" for "P 1 21/c 1": the
// table has the full symbols only, and the short one is what the International Tables and most CIF files give.
// Empty for every other setting (those with unique axis a or c have no short symbol of their own).
std::string monoclinicShortSymbol(const SKSpaceGroupSetting& setting)
{
  if (setting.number() < 3 || setting.number() > 15) return {};
  std::vector<std::string> tokens;
  std::istringstream stream(setting.HMString());
  for (std::string token; stream >> token;) tokens.push_back(token);
  if (tokens.size() != 4 || tokens[1] != "1" || tokens[3] != "1") return {};
  return tokens[0] + " " + tokens[2];
}

// The Hermann-Mauguin symbol of a setting as it is written since the nomenclature of 1992 where that differs from
// the symbol of the table: with 'e' for a double glide plane, "C m c e" for "C m c a" and "A e m 2" for "A b m 2".
// The table has the older symbols only, so that the symbols of today (the International Tables since the fifth
// edition, and the programs and data bases that follow them) named no setting: a CIF file with "C m c e" and no
// Hall symbol or list of operations was expanded with the first setting of its group number, or as P 1 without one.
// Empty for a setting whose symbol has not changed.
//
// In an orthorhombic cell with one centred face (A, B or C) the centring translation lies in the planes parallel to
// that face, those normal to a, b or c. An axial glide reflection in such a plane therefore comes with the one along
// the other axis of the plane, in the same plane: for A, (b/2) + (b/2 + c/2) = c/2 up to a lattice vector. That is
// the double glide plane 'e', and the old symbol named it by either of its two glides ("C m m a" and "C m m b" are
// both "C m m e"). The plane stands at the position of the symbol that belongs to the axis of the centring letter,
// and it is 'e' when the old letter there is an axial glide; a mirror plane there stays 'm' (it has the diagonal
// glide n with it, not an axial one). This is the case for the settings of the groups 39, 41, 64, 67 and 68, the
// five whose symbols changed, and for no other: a centring translation with a component along the normal (that of
// an I cell, and of an A, B or C cell for its other two planes) puts the second glide in a parallel plane a quarter
// of the cell away, and the symbols of the F groups, whose translations do lie in the planes, name mirror and
// diamond planes only. (The test of the table derives the same from the operations of every setting.)
std::string doubleGlidePlaneSymbol(const SKSpaceGroupSetting& setting)
{
  if (setting.number() < 16 || setting.number() > 74) return {};
  std::vector<std::string> tokens;
  std::istringstream stream(setting.HMString());
  for (std::string token; stream >> token;) tokens.push_back(token);
  if (tokens.size() != 4) return {};

  std::size_t position = 0;
  if (tokens[0] == "A") position = 1;
  if (tokens[0] == "B") position = 2;
  if (tokens[0] == "C") position = 3;
  if (position == 0) return {};
  if (tokens[position] != "a" && tokens[position] != "b" && tokens[position] != "c") return {};
  tokens[position] = "e";
  return tokens[0] + " " + tokens[1] + " " + tokens[2] + " " + tokens[3];
}

// splits a trailing ":qualifier" off a (lower-case, simplified) symbol; a quoted symbol closes after the qualifier
std::string splitQualifier(std::string& symbol)
{
  std::string qualifier{};
  if (const std::size_t colon = symbol.rfind(':'); colon != std::string::npos)
  {
    qualifier = simplified(symbol.substr(colon + 1));
    symbol = simplified(symbol.substr(0, colon));
    if (!qualifier.empty() && (qualifier.back() == '\'' || qualifier.back() == '"') && !symbol.empty() &&
        symbol.front() == qualifier.back())
    {
      symbol.push_back(qualifier.back());
      qualifier.pop_back();
      qualifier = simplified(qualifier);
    }
  }
  return qualifier;
}
}  // namespace

std::optional<std::size_t> SKSpaceGroup::HallNumber(std::string string)
{
  // Three pairs of origin-choice-1 settings of group 68 (C c c a / C c c b, A b a a / A c a a, B b c b / B b a b)
  // share a Hall symbol, their operations being identical; the bare symbol gives the first of a pair, and a
  // setting qualifier after a colon ("C 2 2 -1ac :ba-c") selects the other, as for the Hermann-Mauguin symbols.
  std::string spaceSearchGroupString = toLower(normalizedSymbol(string));
  const std::string qualifier = splitQualifier(spaceSearchGroupString);
  std::string spaceStrippedSearchString = spaceSearchGroupString;
  std::erase(spaceStrippedSearchString, ' ');

  // Every symbol is compared as written before any is compared with its spaces removed: the stripped forms collide
  // (" P 3 2" of P 3 1 2 and " P 32" of P 3_2 both become "p32"), so a stripped match of an earlier setting must not
  // pre-empt an exact match of a later one. The stripped pass serves symbols written like "P21/c".
  for (const bool stripped : {false, true})
  {
    // entry 0 is the placeholder "unknown", which has no operations: matched, it expanded every atom to none
    for (std::size_t i = 1; i <= 530; i++)
    {
      const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[i];
      if (!qualifier.empty() && !settingHasQualifier(setting, qualifier)) continue;
      std::string storedSpaceGroupString = toLower(simplified(setting.HallString()));
      if (stripped) std::erase(storedSpaceGroupString, ' ');
      if (SKSpaceGroup::matchSpacegroup(stripped ? spaceStrippedSearchString : spaceSearchGroupString,
                                        storedSpaceGroupString))
      {
        return i;
      }
    }
  }

  return std::nullopt;
}

std::optional<std::size_t> SKSpaceGroup::HallNumberFromHMString(std::string string)
{
  // The symbol may carry a setting qualifier after a colon, as in "F d -3 m :2" or "R -3 m :R"; several settings
  // share a bare symbol (the two origin choices, the hexagonal and rhombohedral axes, the axis permutations), so
  // the qualifier selects among them and, without one, the standard setting is preferred. The qualifier used to be
  // ignored, which made such symbols unreadable and left the alternative settings unreachable.
  std::string spaceSearchGroupString = toLower(normalizedSymbol(string));
  const std::string qualifier = splitQualifier(spaceSearchGroupString);
  std::string spaceStrippedSearchString = spaceSearchGroupString;
  std::erase(spaceStrippedSearchString, ' ');

  // Two passes, as in HallNumber: the symbols as written first, and only when none matches, with the spaces removed
  // (the stripped forms collide, "P 3 1 2" and "P 31 1 2" both becoming "p312")
  for (const bool stripped : {false, true})
  {
    std::optional<std::size_t> firstMatch{};
    // entry 0 is the placeholder "unknown", which has no operations: matched, it expanded every atom to none
    for (std::size_t i = 1; i <= 530; i++)
    {
      const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[i];
      std::string storedSpaceGroupString = toLower(simplified(setting.HMString()));
      // The short symbol of a monoclinic setting, "P 21/c" or "P21/c": none of them was found, and a CIF file
      // with such a symbol and no Hall symbol or list of operations was expanded with the first setting of its
      // group number ("P 21/n" as P 1 21/c 1), or as P 1 without a number.
      std::string shortSymbol = toLower(monoclinicShortSymbol(setting));
      // The symbol with 'e' for a double glide plane, "C m c e" or "Cmce". Two settings that differ in the glide
      // the old symbol named ("C m m a" and "C m m b") share it, and are told apart as the other settings with one
      // symbol are: by the qualifier, and without one the standard setting or else the first is taken.
      std::string doubleGlideSymbol = toLower(doubleGlidePlaneSymbol(setting));

      bool matches = false;
      if (!stripped)
      {
        matches = SKSpaceGroup::matchSpacegroup(spaceSearchGroupString, storedSpaceGroupString) ||
                  (!shortSymbol.empty() && SKSpaceGroup::matchSpacegroup(spaceSearchGroupString, shortSymbol)) ||
                  (!doubleGlideSymbol.empty() &&
                   SKSpaceGroup::matchSpacegroup(spaceSearchGroupString, doubleGlideSymbol));
        if (!matches && setting.qualifier() == "H")
        {
          matches = SKSpaceGroup::matchSpacegroup(spaceSearchGroupString, storedSpaceGroupString.replace(0, 1, "h"));
        }
      }
      else
      {
        // the symbol with its spaces removed, as "Fm-3m" is written (see HallNumber)
        std::erase(storedSpaceGroupString, ' ');
        std::erase(shortSymbol, ' ');
        std::erase(doubleGlideSymbol, ' ');
        matches = SKSpaceGroup::matchSpacegroup(spaceStrippedSearchString, storedSpaceGroupString) ||
                  (!shortSymbol.empty() && SKSpaceGroup::matchSpacegroup(spaceStrippedSearchString, shortSymbol)) ||
                  (!doubleGlideSymbol.empty() &&
                   SKSpaceGroup::matchSpacegroup(spaceStrippedSearchString, doubleGlideSymbol));
        // the H-prefixed symbol of the hexagonal-axes setting, as in the pass above: "H-3m" was not read while
        // "H -3 m" was
        if (!matches && setting.qualifier() == "H")
        {
          matches =
              SKSpaceGroup::matchSpacegroup(spaceStrippedSearchString, storedSpaceGroupString.replace(0, 1, "h"));
        }
      }
      if (!matches) continue;

      if (!qualifier.empty())
      {
        if (settingHasQualifier(setting, qualifier)) return i;
        continue;
      }
      if (setting.standardSetting()) return i;
      if (!firstMatch) firstMatch = i;
    }
    if (firstMatch) return firstMatch;
  }

  return std::nullopt;
}

std::optional<std::size_t> SKSpaceGroup::HallNumberFromSpaceGroupNumber([[maybe_unused]] std::size_t number)
{
  if (number > 0 && number <= 230)
  {
    std::vector<std::size_t> hall_numbers = SKSpaceGroupDataBase::spaceGroupHallData[number];
    if (hall_numbers.size() > 0)
    {
      return hall_numbers.front();
    }
  }
  return std::nullopt;
}

struct CifCoordinateExpression
{
  int xCoeff = 0;
  int yCoeff = 0;
  int zCoeff = 0;
  double translation = 0.0;
};

// A number in a CIF symmetry operation: an integer, a fraction "1/2", or a decimal "0.5" or ".5" (decimal
// translations such as "0.25+y" or "0.33333+x" used to be rejected).
std::optional<double> parseCifRational(std::string_view expression, std::size_t& position)
{
  const std::size_t start = position;
  while (position < expression.size() && std::isdigit(static_cast<unsigned char>(expression[position])))
  {
    ++position;
  }
  if (position < expression.size() && expression[position] == '.')
  {
    ++position;
    const std::size_t fractionStart = position;
    while (position < expression.size() && std::isdigit(static_cast<unsigned char>(expression[position])))
    {
      ++position;
    }
    if (position == start + 1 && position == fractionStart)
    {
      return std::nullopt;  // a lone '.'
    }
    // from_chars rather than stod: a number that does not fit is no number, where stod threw out of the parser
    double value{};
    const char* const first = expression.data() + start;
    const char* const last = expression.data() + position;
    if (const auto [end, error] = std::from_chars(first, last, value); error != std::errc{} || end != last)
    {
      return std::nullopt;
    }
    return value;
  }
  if (position == start)
  {
    return std::nullopt;
  }

  const auto parseInteger = [&expression](std::size_t from, std::size_t to) -> std::optional<int>
  {
    int value{};
    const char* const first = expression.data() + from;
    const char* const last = expression.data() + to;
    if (const auto [end, error] = std::from_chars(first, last, value); error != std::errc{} || end != last)
    {
      return std::nullopt;
    }
    return value;
  };

  const std::optional<int> parsedNumerator = parseInteger(start, position);
  if (!parsedNumerator)
  {
    return std::nullopt;
  }
  const int numerator = *parsedNumerator;
  if (position < expression.size() && expression[position] == '/')
  {
    ++position;
    const std::size_t denominatorStart = position;
    while (position < expression.size() && std::isdigit(static_cast<unsigned char>(expression[position])))
    {
      ++position;
    }
    if (position == denominatorStart)
    {
      return std::nullopt;
    }
    const std::optional<int> parsedDenominator = parseInteger(denominatorStart, position);
    if (!parsedDenominator)
    {
      return std::nullopt;
    }
    const int denominator = *parsedDenominator;
    if (denominator == 0)
    {
      return std::nullopt;
    }
    return static_cast<double>(numerator) / static_cast<double>(denominator);
  }

  return static_cast<double>(numerator);
}

std::optional<CifCoordinateExpression> parseCifCoordinateExpression(std::string expression)
{
  expression.erase(std::remove_if(expression.begin(), expression.end(),
                                  [](unsigned char character) { return std::isspace(character); }),
                   expression.end());
  if (expression.empty())
  {
    return std::nullopt;
  }

  CifCoordinateExpression coordinateExpression{};
  std::size_t position = 0;
  while (position < expression.size())
  {
    int sign = 1;
    if (expression[position] == '+')
    {
      ++position;
    }
    else if (expression[position] == '-')
    {
      sign = -1;
      ++position;
    }
    else if (position > 0)
    {
      // terms are joined by a sign: "xx" was read as 2x and "x1/2" as x+1/2
      return std::nullopt;
    }

    if (position >= expression.size())
    {
      return std::nullopt;
    }

    if (std::isdigit(static_cast<unsigned char>(expression[position])) || expression[position] == '.')
    {
      const std::optional<double> value = parseCifRational(expression, position);
      if (!value)
      {
        return std::nullopt;
      }
      coordinateExpression.translation += static_cast<double>(sign) * *value;
      continue;
    }

    const char variable = static_cast<char>(std::tolower(static_cast<unsigned char>(expression[position])));
    if (variable != 'x' && variable != 'y' && variable != 'z')
    {
      return std::nullopt;
    }
    ++position;

    int& coefficient = variable == 'x'   ? coordinateExpression.xCoeff
                       : variable == 'y' ? coordinateExpression.yCoeff
                                         : coordinateExpression.zCoeff;
    coefficient += sign;
  }

  return coordinateExpression;
}

std::string stripCifQuotes(std::string expression)
{
  expression.erase(std::remove_if(expression.begin(), expression.end(),
                                  [](unsigned char character) { return std::isspace(character); }),
                   expression.end());
  if (expression.size() >= 2 &&
      ((expression.front() == '\'' && expression.back() == '\'') ||
       (expression.front() == '"' && expression.back() == '"')))
  {
    expression = expression.substr(1, expression.size() - 2);
  }
  return expression;
}

std::vector<std::string> splitCifSymmetryCoordinates(std::string expression)
{
  std::vector<std::string> coordinates;
  std::string current;

  for (char character : expression)
  {
    if (character == ',')
    {
      coordinates.push_back(current);
      current.clear();
      continue;
    }
    current.push_back(character);
  }

  // the last field also when it is empty: "x,y,z," has four fields, of which the empty one used to be dropped
  coordinates.push_back(current);

  return coordinates;
}

Centring SKSpaceGroup::centringFromHMString(std::string hmString)
{
  hmString.erase(std::remove_if(hmString.begin(), hmString.end(),
                                [](unsigned char character)
                                { return character == '\'' || character == '"' || std::isspace(character); }),
                 hmString.end());
  if (hmString.empty())
  {
    return Centring::primitive;
  }

  // the centring as the database stores it for the setting the symbol names: a rhombohedral group on rhombohedral
  // axes ("R -3 m :R") is a primitive lattice there, and an H-prefixed symbol is its hexagonal-axes setting (as
  // HallNumberFromHMString reads it), which the database stores as an R lattice; no setting is H-centred
  std::string qualifier{};
  if (const std::size_t colon = hmString.rfind(':'); colon != std::string::npos)
  {
    qualifier = toLower(hmString.substr(colon + 1));
    hmString = hmString.substr(0, colon);
  }
  if (hmString.empty())
  {
    return Centring::primitive;
  }

  switch (std::toupper(static_cast<unsigned char>(hmString.front())))
  {
    case 'P':
      return Centring::primitive;
    case 'I':
      return Centring::body;
    case 'F':
      return Centring::face;
    case 'A':
      return Centring::a_face;
    case 'B':
      return Centring::b_face;
    case 'C':
      return Centring::c_face;
    case 'R':
      return qualifier == "r" ? Centring::primitive : Centring::r;
    case 'H':
      return Centring::r;
    default:
      return Centring::primitive;
  }
}

std::optional<SKSeitzMatrix> SKSpaceGroup::parseCifSymmetryOperation(std::string expression)
{
  expression = stripCifQuotes(std::move(expression));

  const std::vector<std::string> coordinates = splitCifSymmetryCoordinates(expression);
  if (coordinates.size() != 3)
  {
    return std::nullopt;
  }

  std::array<CifCoordinateExpression, 3> parsedCoordinates{};
  for (std::size_t i = 0; i < coordinates.size(); ++i)
  {
    const std::optional<CifCoordinateExpression> parsedCoordinate =
        parseCifCoordinateExpression(coordinates[i]);
    if (!parsedCoordinate)
    {
      return std::nullopt;
    }
    parsedCoordinates[i] = *parsedCoordinate;
  }

  const SKRotationMatrix rotation(
      int3(parsedCoordinates[0].xCoeff, parsedCoordinates[1].xCoeff, parsedCoordinates[2].xCoeff),
      int3(parsedCoordinates[0].yCoeff, parsedCoordinates[1].yCoeff, parsedCoordinates[2].yCoeff),
      int3(parsedCoordinates[0].zCoeff, parsedCoordinates[1].zCoeff, parsedCoordinates[2].zCoeff));
  // a symmetry operation maps the lattice onto itself: "x,x,x" (determinant 0) and "2x,y,z" are none
  if (std::abs(rotation.int3x3_m.determinant()) != 1)
  {
    return std::nullopt;
  }
  const double3 translation(parsedCoordinates[0].translation, parsedCoordinates[1].translation,
                            parsedCoordinates[2].translation);
  return SKSeitzMatrix(rotation, translation);
}

std::optional<std::size_t> SKSpaceGroup::HallNumberFromSymmetryOperations(
    const std::vector<SKSeitzMatrix>& operations, double3x3 lattice, Centring centering,
    std::optional<std::size_t> internationalNumber, double symmetryPrecision)
{
  if (operations.empty())
  {
    return std::nullopt;
  }

  std::vector<std::size_t> hallNumbers{};
  if (internationalNumber && *internationalNumber > 0 && *internationalNumber <= 230)
  {
    hallNumbers = SKSpaceGroupDataBase::spaceGroupHallData[*internationalNumber];
  }
  else
  {
    for (std::size_t internationalTableNumber = 1; internationalTableNumber <= 230; ++internationalTableNumber)
    {
      for (std::size_t hallNumber : SKSpaceGroupDataBase::spaceGroupHallData[internationalTableNumber])
      {
        hallNumbers.push_back(hallNumber);
      }
    }
  }

  // Preference among the settings that match up to an origin shift and a change of basis (origin choice 1 and 2,
  // or the axis permutations of a monoclinic or orthorhombic group, all match): the setting that reproduces the
  // operations as listed, with no origin shift in the given basis; otherwise the standard setting; otherwise the
  // first match.
  std::optional<std::size_t> standardMatch;
  std::optional<std::size_t> firstMatch;
  for (std::size_t hallNumber : hallNumbers)
  {
    // (listed operations: the precision is a tolerance on their fractional translations, the rounding of "0.3333")
    if (!matchSpaceGroup(hallNumber, lattice, centering, operations, symmetryPrecision, true))
    {
      continue;
    }

    const std::optional<double3> shift = getOriginShift(hallNumber, centering, SKRotationalChangeOfBasis::identity,
                                                        operations, double3x3::identity(), symmetryPrecision);
    if (shift && std::fabs(shift->x - std::rint(shift->x)) < symmetryPrecision &&
        std::fabs(shift->y - std::rint(shift->y)) < symmetryPrecision &&
        std::fabs(shift->z - std::rint(shift->z)) < symmetryPrecision)
    {
      return hallNumber;
    }

    if (!firstMatch) firstMatch = hallNumber;
    if (!standardMatch && SKSpaceGroupDataBase::spaceGroupData[hallNumber].standardSetting())
    {
      standardMatch = hallNumber;
    }
  }

  return standardMatch ? standardMatch : firstMatch;
}

std::vector<double3> SKSpaceGroup::listOfSymmetricPositions(double3 pos)
{
  std::unordered_set<SKSeitzIntegerMatrix, SKSeitzIntegerMatrix::hashFunction> seitzMatrices =
      _spaceGroupSetting.fullSeitzMatrices().operations;
  std::size_t m = seitzMatrices.size();

  std::vector<double3> positions = std::vector<double3>{};
  positions.reserve(m);

  for (const SKSeitzIntegerMatrix& elem : seitzMatrices)
  {
    positions.push_back(elem * pos);
  }
  return positions;
}

std::vector<std::string> SKSpaceGroup::latticeTranslationStrings(std::size_t HallNumber)
{
  std::vector<std::string> latticeStrings{"", "", "", ""};

  SKSpaceGroupSetting setting = SKSpaceGroup(HallNumber).spaceGroupSetting();  // range-checked
  // the translations and the inversion centre are stored in units of 1/24 of the cell
  std::vector<int3> latticeVectors = setting.latticeTranslations();

  std::size_t index = 0;
  for (int3 latticeVector : latticeVectors)
  {
    int3 gcd = int3::greatestCommonDivisor(latticeVector, 24);
    std::string latticeStringX =
        latticeVector.x == 0 ? "0" : std::to_string(latticeVector.x / gcd.x) + "/" + std::to_string(24 / gcd.x);
    std::string latticeStringY =
        latticeVector.y == 0 ? "0" : std::to_string(latticeVector.y / gcd.y) + "/" + std::to_string(24 / gcd.y);
    std::string latticeStringZ =
        latticeVector.z == 0 ? "0" : std::to_string(latticeVector.z / gcd.z) + "/" + std::to_string(24 / gcd.z);
    latticeStrings[index] = "(" + latticeStringX + "," + latticeStringY + "," + latticeStringZ + ")";
    index++;
  }

  return latticeStrings;
}

std::string SKSpaceGroup::inversionCenterString(std::size_t HallNumber)
{
  SKSpaceGroupSetting setting = SKSpaceGroup(HallNumber).spaceGroupSetting();  // range-checked
  int3 inversionCenter = setting.inversionCenter();
  int3 gcd = int3::greatestCommonDivisor(inversionCenter, 24);
  std::string latticeStringX =
      inversionCenter.x == 0 ? "0" : std::to_string(inversionCenter.x / gcd.x) + "/" + std::to_string(24 / gcd.x);
  std::string latticeStringY =
      inversionCenter.y == 0 ? "0" : std::to_string(inversionCenter.y / gcd.y) + "/" + std::to_string(24 / gcd.y);
  std::string latticeStringZ =
      inversionCenter.z == 0 ? "0" : std::to_string(inversionCenter.z / gcd.z) + "/" + std::to_string(24 / gcd.z);
  return "(" + latticeStringX + "," + latticeStringY + "," + latticeStringZ + ")";
}

SKSymmetryOperationSet SKSpaceGroup::findSpaceGroupSymmetry(
    double3x3 unitCell, const std::vector<std::tuple<double3, std::size_t, double>>& reducedAtoms,
    const std::vector<std::tuple<double3, std::size_t, double>>& atoms, SKPointSymmetrySet latticeSymmetries,
    bool allowPartialOccupancies, double symmetryPrecision = 1e-2)
{
  std::vector<SKSeitzMatrix> spaceGroupSymmetries{};

  for (const SKRotationMatrix& rotationMatrix : latticeSymmetries.rotations())
  {
    std::vector<double3> translations = SKSymmetryCell::primitiveTranslationVectors(
        unitCell, reducedAtoms, atoms, rotationMatrix, allowPartialOccupancies, symmetryPrecision);

    for (const double3& translation : translations)
    {
      SKSeitzMatrix matrix = SKSeitzMatrix(rotationMatrix, translation);

      // avoid duplicate Seitz-matrices: the same rotation with a translation within the precision, as a distance.
      // The translations are accepted within that distance, so two of one operation can be that far apart; the
      // fixed fractional tolerance of the equality operator is a different distance in every cell, which kept
      // both in a small cell (two identities, and no point group) and merged the centring translations of a
      // large one with the identity
      const auto sameOperation = [&](const SKSeitzMatrix& other)
      {
        if (!(other.rotation == matrix.rotation)) return false;
        double3 dr = other.translation - matrix.translation;
        dr = dr - double3::rint(dr);
        return (unitCell * dr).length_squared() < symmetryPrecision * symmetryPrecision;
      };
      if (std::none_of(spaceGroupSymmetries.begin(), spaceGroupSymmetries.end(), sameOperation))
      {
        spaceGroupSymmetries.push_back(matrix);
      }
    }
  }
  return SKSymmetryOperationSet(spaceGroupSymmetries);
}

std::optional<SKSpaceGroup::FoundPrimitiveCellInfo> SKSpaceGroup::SKFindPrimitive(
    double3x3 unitCell, const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
    bool allowPartialOccupancies, double symmetryPrecision = 1e-2)
{
  std::optional<FoundSpaceGroupInfo> foundSpaceGroup =
      findSpaceGroup(unitCell, atoms, allowPartialOccupancies, symmetryPrecision);
  if (foundSpaceGroup)
  {
    const auto& [HallNumber, origin, cell, changeOfBasis, transformationMatrix, rotationMatrix, atoms1, asymemtricAtoms,
                 foundPrecision] = *foundSpaceGroup;

    SKSpaceGroup spaceGroup = SKSpaceGroup(HallNumber);
    Centring centring = spaceGroup.spaceGroupSetting().centring();

    double3x3 transformation = double3x3::identity();
    switch (centring)
    {
      case Centring::primitive:
        transformation = double3x3::identity();
        break;
      case Centring::body:
        transformation = SKTransformationMatrix::bodyCenteredToPrimitive;
        break;
      case Centring::face:
        transformation = SKTransformationMatrix::faceCenteredToPrimitive;
        break;
      case Centring::a_face:
        transformation = SKTransformationMatrix::ACenteredToPrimitive;
        break;
      case Centring::b_face:
        transformation = SKTransformationMatrix::BCenteredToPrimitive;
        break;
      case Centring::c_face:
        transformation = SKTransformationMatrix::CCenteredToPrimitive;
        break;
      case Centring::r:
        transformation = SKTransformationMatrix::rhombohedralToPrimitive;
        break;
      case Centring::h:
        transformation = SKTransformationMatrix::hexagonalToPrimitive;
        break;
      default:
        transformation = double3x3::identity();
        break;
    }

    double3x3 primitiveUnitCell = cell.unitCell() * transformation;

    SKSymmetryCell primitiveCell = SKSymmetryCell::createFromUnitCell(primitiveUnitCell);

    // at the precision the group was found at: the requested one merged atoms that the shrunken search had kept
    // apart
    std::vector<std::tuple<double3, std::size_t, double>> positionInPrimitiveCell =
        SKSymmetryCell::trim(atoms1, cell.unitCell(), primitiveUnitCell, allowPartialOccupancies, foundPrecision);

    return SKSpaceGroup::FoundPrimitiveCellInfo{primitiveCell, positionInPrimitiveCell};
  }

  return std::nullopt;
}

// The search at the requested precision and, when that finds no consistent group, at a precision shrunk by five
// percent at a time, up to thirty times, as spglib does. Coordinates whose errors are around the precision give some
// rotations a translation and others none; the operations then do not close into a group, match no setting, and the
// search came back with nothing. At a smaller precision the doubtful operations drop out and the group the structure
// does support is found, at worst P 1. The result carries the precision it was found at.
std::optional<SKSpaceGroup::FoundSpaceGroupInfo> SKSpaceGroup::findSpaceGroup(
    double3x3 unitCell, const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
    bool allowPartialOccupancies, double symmetryPrecision = 1e-2)
{
  double precision = symmetryPrecision;
  for (int attempt = 0; attempt < 30; ++attempt, precision *= 0.95)
  {
    if (std::optional<FoundSpaceGroupInfo> found =
            findSpaceGroupAtPrecision(unitCell, atoms, allowPartialOccupancies, precision))
    {
      return found;
    }
  }
  return std::nullopt;
}

std::optional<SKSpaceGroup::FoundSpaceGroupInfo> SKSpaceGroup::findSpaceGroupAtPrecision(
    double3x3 unitCell, const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
    bool allowPartialOccupancies, double symmetryPrecision)
{
  // without atoms there is no least-occurring atom type to start from
  if (atoms.empty()) return std::nullopt;

  std::vector<std::tuple<double3, std::size_t, double>> reducedAtoms{};

  if (allowPartialOccupancies)
  {
    reducedAtoms = atoms;
  }
  else
  {
    std::map<std::size_t, std::size_t> histogram{};
    for (const std::tuple<double3, std::size_t, double>& atom : atoms)
    {
      histogram[std::get<1>(atom)] = histogram[std::get<1>(atom)] + 1;
    }
    std::map<std::size_t, std::size_t>::iterator index = std::min_element(
        histogram.begin(), histogram.end(), [](const auto& l, const auto& r) { return l.second < r.second; });
    std::size_t leastOccurringAtomType = index->first;

    std::copy_if(atoms.begin(), atoms.end(), std::back_inserter(reducedAtoms),
                 [leastOccurringAtomType](std::tuple<double3, std::size_t, double> a)
                 { return std::get<1>(a) == leastOccurringAtomType; });
  }

  double3x3 smallestUnitCell = SKSymmetryCell::findSmallestPrimitiveCell(reducedAtoms, atoms, unitCell,
                                                                         allowPartialOccupancies, symmetryPrecision);

  std::optional<double3x3> primitiveDelaunayUnitCell =
      SKSymmetryCell::computeDelaunayReducedCell(smallestUnitCell, symmetryPrecision);

  if (primitiveDelaunayUnitCell.has_value())
  {
    SKPointSymmetrySet latticeSymmetries =
        SKSymmetryCell::findLatticeSymmetry(primitiveDelaunayUnitCell.value(), symmetryPrecision);

    std::vector<std::tuple<double3, std::size_t, double>> positionInPrimitiveCell =
        SKSymmetryCell::trim(atoms, unitCell, primitiveDelaunayUnitCell.value(), allowPartialOccupancies, symmetryPrecision);

    SKSymmetryOperationSet spaceGroupSymmetries = SKSpaceGroup::findSpaceGroupSymmetry(
        primitiveDelaunayUnitCell.value(), positionInPrimitiveCell, positionInPrimitiveCell, latticeSymmetries,
        allowPartialOccupancies, symmetryPrecision);

    SKPointSymmetrySet pointSymmetry = SKPointSymmetrySet(spaceGroupSymmetries.rotations());

    std::optional<SKPointGroup> pointGroup = SKPointGroup::fromPointSymmetry(pointSymmetry);

    if (pointGroup)
    {
      // Use the axes directions of the Laue group-specific symmetry as a new basis
      std::optional<SKTransformationMatrix> Mprime = pointGroup->constructAxes(spaceGroupSymmetries.properRotations());

      if (Mprime)
      {
        // adjustment of (M',0) to (M,0) for certain combination of Laue and centring types
        switch (pointGroup->laue())
        {
          case Laue::laue_1:
          {
            // change the basis to the Niggli cell. The reduction's change of basis is relative to the cell it was
            // given, M', so it composes with M' (which is the identity for this Laue class, so the assignment that
            // replaced M' happened to be right)
            std::optional<std::pair<SKSymmetryCell, SKTransformationMatrix>> symmetryCell =
                SKSymmetryCell::createFromUnitCell(primitiveDelaunayUnitCell.value() * Mprime.value())
                    .computeReducedNiggliCellAndChangeOfBasisMatrix();
            if (!symmetryCell)
            {
              return std::nullopt;
            }
            Mprime = *Mprime * std::get<1>(*symmetryCell);
            break;
          }
          case Laue::laue_2m:
          {
            // Change the basis for this monoclinic centrosymmetric point group using Delaunay reduction in
            // 2D (algorithm of Atsushi Togo used) The unique axis is chosen as b, choose shortest a, c
            // lattice vectors
            // (|a| < |c|)
            std::optional<double3x3> computedDelaunayReducedCell2D = SKSymmetryCell::computeDelaunayReducedCell2D(
                primitiveDelaunayUnitCell.value() * Mprime.value(), symmetryPrecision);
            if (!computedDelaunayReducedCell2D)
            {
              return std::nullopt;
            }
            double3x3 temp = primitiveDelaunayUnitCell->inverse() * *computedDelaunayReducedCell2D;
            Mprime = SKTransformationMatrix(temp.toInt3x3());
            break;
          }
          default:
            break;
        }

        Centring centering = pointGroup->computeCentering(*Mprime);

        SKTransformationMatrix correctedBasis = pointGroup->computeBasisCorrection(*Mprime, centering);

        double3x3 primitiveLattice = primitiveDelaunayUnitCell.value() * correctedBasis;

        // transform the symmetries (rotation and translation) from the primtive cell to the conventional cell
        // the centering is used to add the additional translations
        SKSymmetryOperationSet symmetryInConventionalCell =
            spaceGroupSymmetries.changedBasis(correctedBasis).addingCenteringOperations(centering);

        for (std::size_t i = 1; i <= 230; i++)
        {
          std::size_t HallNumber = SKSpaceGroupDataBase::spaceGroupHallData[i].front();
          if (SKSpaceGroupDataBase::spaceGroupData[HallNumber].pointGroupNumber() == pointGroup->number())
          {
            std::optional<std::pair<double3, SKRotationalChangeOfBasis>> foundSpaceGroup =
                SKSpaceGroup::matchSpaceGroup(HallNumber, primitiveLattice, centering,
                                              symmetryInConventionalCell.operations, symmetryPrecision);
            if (foundSpaceGroup)
            {
              double3 origin = std::get<0>(*foundSpaceGroup);
              SKRotationalChangeOfBasis changeOfBasis = std::get<1>(*foundSpaceGroup);
              double3x3 conventionalBravaisLattice = primitiveLattice * changeOfBasis.inverseRotationMatrix;

              double3x3 transformationMatrix = conventionalBravaisLattice.inverse() * unitCell;

              const SKSpaceGroup spaceGroup = SKSpaceGroup(HallNumber);

              SKIntegerSymmetryOperationSet dataBaseSpaceGroupSymmetries =
                  spaceGroup.spaceGroupSetting().fullSeitzMatrices();

              double3x3 transform = conventionalBravaisLattice.inverse() * primitiveDelaunayUnitCell.value();

              std::vector<std::tuple<double3, std::size_t, double>> atomsInConventionalCell{};
              std::transform(positionInPrimitiveCell.begin(), positionInPrimitiveCell.end(),
                             std::back_inserter(atomsInConventionalCell),
                             [transform, origin](const std::tuple<double3, std::size_t, double>& tuple)
                             {
                               return std::make_tuple(double3::fract(transform * std::get<0>(tuple) + origin),
                                                      std::get<1>(tuple), std::get<2>(tuple));
                             });

              std::vector<std::tuple<double3, std::size_t, double>> symmetrizedAtomsInConventionalCell =
                  dataBaseSpaceGroupSymmetries.symmetrize(conventionalBravaisLattice, atomsInConventionalCell,
                                                          symmetryPrecision);

              std::vector<std::tuple<double3, std::size_t, double>> asymmetricAtoms =
                  dataBaseSpaceGroupSymmetries.asymmetricAtoms(
                      spaceGroup.spaceGroupSetting().asymmetricUnit(), symmetrizedAtomsInConventionalCell,
                      conventionalBravaisLattice, allowPartialOccupancies, symmetryPrecision);

              // The transformed primitive motif occupies one centering coset.
              // Return every coset in the conventional cell, preserving occupancies.
              const auto motifSize = symmetrizedAtomsInConventionalCell.size();
              for (const int3& offset : spaceGroup.spaceGroupSetting().latticeTranslations())
              {
                if (offset.x == 0 && offset.y == 0 && offset.z == 0) continue;
                for (std::size_t i = 0; i < motifSize; ++i)
                {
                  const auto [position, type, occupancy] = symmetrizedAtomsInConventionalCell[i];
                  symmetrizedAtomsInConventionalCell.emplace_back(
                      double3::fract(position + double3(offset) / 24.0), type, occupancy);
                }
              }

              SKSymmetryCell temp = SKSymmetryCell::createFromUnitCell(conventionalBravaisLattice);
              SKSymmetryCell cell = temp.idealized(spaceGroup.spaceGroupSetting().pointGroupNumber(),
                                                   spaceGroup.spaceGroupSetting().qualifier());
              double3x3 rotationMatrix = conventionalBravaisLattice * cell.unitCell().inverse();

              // must be a rigid rotation
              // assert((rotationMatrix.determinant() - 1.0) < 1e-5);

              return SKSpaceGroup::FoundSpaceGroupInfo{HallNumber,
                                                       origin,
                                                       cell,
                                                       changeOfBasis,
                                                       transformationMatrix,
                                                       rotationMatrix,
                                                       symmetrizedAtomsInConventionalCell,
                                                       asymmetricAtoms,
                                                       symmetryPrecision};
            }
          }
        }

        // special cases
        // Gross-Kunstleve: special case Pa-3 (205) hallSymbol 501
        std::size_t HallNumber = SKSpaceGroupDataBase::spaceGroupHallData[205].front();
        if (SKSpaceGroupDataBase::spaceGroupData[HallNumber].pointGroupNumber() == pointGroup->number())
        {
          std::optional<double3> originShift =
              getOriginShift(HallNumber, centering,
                             SKRotationalChangeOfBasis(SKRotationMatrix(int3(0, 0, 1), int3(0, -1, 0), int3(1, 0, 0))),
                             symmetryInConventionalCell.operations, primitiveLattice, symmetryPrecision);
          if (originShift)
          {
            double3 origin = *originShift;
            SKRotationalChangeOfBasis changeOfBasis =
                SKRotationalChangeOfBasis(SKRotationMatrix(int3(0, 0, 1), int3(0, -1, 0), int3(1, 0, 0)));
            double3x3 conventionalBravaisLattice = primitiveLattice * changeOfBasis.inverseRotationMatrix;

            double3x3 transformationMatrix = conventionalBravaisLattice.inverse() * unitCell;

            SKSpaceGroup spaceGroup = SKSpaceGroup(HallNumber);

            SKIntegerSymmetryOperationSet dataBaseSpaceGroupSymmetries =
                spaceGroup.spaceGroupSetting().fullSeitzMatrices();

            double3x3 transform = conventionalBravaisLattice.inverse() * primitiveDelaunayUnitCell.value();

            std::vector<std::tuple<double3, std::size_t, double>> atomsInConventionalCell{};
            std::transform(positionInPrimitiveCell.begin(), positionInPrimitiveCell.end(),
                           std::back_inserter(atomsInConventionalCell),
                           [transform, origin](const std::tuple<double3, std::size_t, double>& tuple)
                           {
                             return std::make_tuple(double3::fract(transform * std::get<0>(tuple) + origin),
                                                    std::get<1>(tuple), std::get<2>(tuple));
                           });

            std::vector<std::tuple<double3, std::size_t, double>> symmetrizedAtomsInConventionalCell =
                dataBaseSpaceGroupSymmetries.symmetrize(conventionalBravaisLattice, atomsInConventionalCell,
                                                        symmetryPrecision);

            std::vector<std::tuple<double3, std::size_t, double>> asymmetricAtoms =
                dataBaseSpaceGroupSymmetries.asymmetricAtoms(
                    spaceGroup.spaceGroupSetting().asymmetricUnit(), symmetrizedAtomsInConventionalCell,
                    conventionalBravaisLattice, allowPartialOccupancies, symmetryPrecision);

            SKSymmetryCell temp = SKSymmetryCell::createFromUnitCell(conventionalBravaisLattice);
            SKSymmetryCell cell = temp.idealized(spaceGroup.spaceGroupSetting().pointGroupNumber(),
                                                 spaceGroup.spaceGroupSetting().qualifier());
            double3x3 rotationMatrix = conventionalBravaisLattice * cell.unitCell().inverse();

            // must be a rigid rotation
            // assert((rotationMatrix.determinant() - 1.0) < 1e-5);

            return SKSpaceGroup::FoundSpaceGroupInfo{HallNumber,
                                                     origin,
                                                     cell,
                                                     changeOfBasis,
                                                     transformationMatrix,
                                                     rotationMatrix,
                                                     symmetrizedAtomsInConventionalCell,
                                                     asymmetricAtoms,
                                                     symmetryPrecision};
          }
        }
      }
    }
  }
  return std::nullopt;
}

std::optional<SKSpaceGroup::FoundNiggliCellInfo> SKSpaceGroup::findNiggliCell(
    double3x3 unitCell, const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
    bool allowPartialOccupancies, double symmetryPrecision = 1e-2)
{
  // without atoms there is no least-occurring atom type to start from
  if (atoms.empty()) return std::nullopt;

  std::vector<std::tuple<double3, std::size_t, double>> reducedAtoms{};

  std::size_t leastOccurringAtomType{};
  if (allowPartialOccupancies)
  {
    reducedAtoms = atoms;
  }
  else
  {
    std::map<std::size_t, std::size_t> histogram{};
    for (const std::tuple<double3, std::size_t, double>& atom : atoms)
    {
      histogram[std::get<1>(atom)] = histogram[std::get<1>(atom)] + 1;
    }
    std::map<std::size_t, std::size_t>::iterator index = std::min_element(
        histogram.begin(), histogram.end(), [](const auto& l, const auto& r) { return l.second < r.second; });
    leastOccurringAtomType = index->first;

    std::copy_if(atoms.begin(), atoms.end(), std::back_inserter(reducedAtoms),
                 [leastOccurringAtomType](std::tuple<double3, std::size_t, double> a)
                 { return std::get<1>(a) == leastOccurringAtomType; });
  }

  double3x3 smallestUnitCell = SKSymmetryCell::findSmallestPrimitiveCell(reducedAtoms, atoms, unitCell,
                                                                         allowPartialOccupancies, symmetryPrecision);

  std::optional<double3x3> primitiveDelaunayUnitCell =
      SKSymmetryCell::computeDelaunayReducedCell(smallestUnitCell, symmetryPrecision);

  if (primitiveDelaunayUnitCell)
  {
    std::vector<std::tuple<double3, std::size_t, double>> positionInPrimitiveDelaunayCell =
        SKSymmetryCell::trim(atoms, unitCell, *primitiveDelaunayUnitCell, allowPartialOccupancies, symmetryPrecision);

    std::optional<std::pair<SKSymmetryCell, SKTransformationMatrix>> NiggliSymmetryCell =
        SKSymmetryCell::createFromUnitCell(*primitiveDelaunayUnitCell).computeReducedNiggliCellAndChangeOfBasisMatrix();

    if (NiggliSymmetryCell)
    {
      double3x3 NiggliUnitCell = std::get<0>(*NiggliSymmetryCell).unitCell();
      SKTransformationMatrix changeOfBasis = std::get<1>(*NiggliSymmetryCell);

      std::vector<std::tuple<double3, std::size_t, double>> positionInNiggliCell{};
      std::transform(positionInPrimitiveDelaunayCell.begin(), positionInPrimitiveDelaunayCell.end(),
                     std::back_inserter(positionInNiggliCell),
                     [changeOfBasis](const std::tuple<double3, std::size_t, double>& tuple)
                     {
                       return std::make_tuple(double3x3(changeOfBasis.transformation).inverse() * std::get<0>(tuple),
                                              std::get<1>(tuple), std::get<2>(tuple));
                     });

      // Identify the space group of the Niggli cell with the procedure of findSpaceGroup: point group, conventional
      // basis, centring translations, origin shift. Matching the operations of the primitive Niggli cell directly
      // against the settings, with the identity basis and a primitive centring, could reach none of the 112 centred
      // groups and missed a primitive group whenever the Niggli order put its principal axis along a or b.
      const std::optional<FoundSpaceGroupInfo> found =
          findSpaceGroup(NiggliUnitCell, positionInNiggliCell, allowPartialOccupancies, symmetryPrecision);
      if (found)
      {
        return SKSpaceGroup::FoundNiggliCellInfo{found->HallNumber, found->cell, found->asymmetricAtoms};
      }
    }
  }
  return std::nullopt;
}

// the point group at the requested precision, or at a shrunken one when the rotations found match no point group
// (see findSpaceGroup)
std::optional<SKPointGroup> SKSpaceGroup::findPointGroup(
    double3x3 unitCell, const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
    bool allowPartialOccupancies, double symmetryPrecision = 1e-2)
{
  double precision = symmetryPrecision;
  for (int attempt = 0; attempt < 30; ++attempt, precision *= 0.95)
  {
    if (std::optional<SKPointGroup> found =
            findPointGroupAtPrecision(unitCell, atoms, allowPartialOccupancies, precision))
    {
      return found;
    }
  }
  return std::nullopt;
}

std::optional<SKPointGroup> SKSpaceGroup::findPointGroupAtPrecision(
    double3x3 unitCell, const std::vector<std::tuple<double3, std::size_t, double>>& atoms,
    bool allowPartialOccupancies, double symmetryPrecision)
{
  // without atoms there is no least-occurring atom type to start from
  if (atoms.empty()) return std::nullopt;

  std::vector<std::tuple<double3, std::size_t, double>> reducedAtoms{};

  if (allowPartialOccupancies)
  {
    reducedAtoms = atoms;
  }
  else
  {
    std::map<std::size_t, std::size_t> histogram{};
    for (const std::tuple<double3, std::size_t, double>& atom : atoms)
    {
      histogram[std::get<1>(atom)] = histogram[std::get<1>(atom)] + 1;
    }
    std::map<std::size_t, std::size_t>::iterator index = std::min_element(
        histogram.begin(), histogram.end(), [](const auto& l, const auto& r) { return l.second < r.second; });
    std::size_t leastOccurringAtomType = index->first;

    std::copy_if(atoms.begin(), atoms.end(), std::back_inserter(reducedAtoms),
                 [leastOccurringAtomType](std::tuple<double3, std::size_t, double> a)
                 { return std::get<1>(a) == leastOccurringAtomType; });
  }
  double3x3 smallestUnitCell = SKSymmetryCell::findSmallestPrimitiveCell(reducedAtoms, atoms, unitCell,
                                                                         allowPartialOccupancies, symmetryPrecision);

  std::optional<double3x3> primitiveDelaunayUnitCell =
      SKSymmetryCell::computeDelaunayReducedCell(smallestUnitCell, symmetryPrecision);

  if (primitiveDelaunayUnitCell)
  {
    SKPointSymmetrySet latticeSymmetries =
        SKSymmetryCell::findLatticeSymmetry(primitiveDelaunayUnitCell.value(), symmetryPrecision);

    std::vector<std::tuple<double3, std::size_t, double>> positionInPrimitiveCell =
        SKSymmetryCell::trim(atoms, unitCell, primitiveDelaunayUnitCell.value(), allowPartialOccupancies, symmetryPrecision);

    SKSymmetryOperationSet spaceGroupSymmetries = SKSpaceGroup::findSpaceGroupSymmetry(
        primitiveDelaunayUnitCell.value(), positionInPrimitiveCell, positionInPrimitiveCell, latticeSymmetries,
        allowPartialOccupancies, symmetryPrecision);

    SKPointSymmetrySet pointSymmetry = SKPointSymmetrySet(spaceGroupSymmetries.rotations());

    // nothing when the rotations match no point group, rather than a point group numbered 0
    return SKPointGroup::fromPointSymmetry(pointSymmetry);
  }
  return std::nullopt;
}

std::optional<std::pair<double3, SKRotationalChangeOfBasis>> SKSpaceGroup::matchSpaceGroup(
    std::size_t HallNumber, double3x3 lattice, Centring centering, const std::vector<SKSeitzMatrix>& seitzMatrices,
    double symmetryPrecision = 1e-2, bool fractionalPrecision)
{
  // the operations are in the basis of 'lattice': a precision in Angstrom is a distance in that lattice
  const double3x3 metric = fractionalPrecision ? double3x3::identity() : lattice;
  std::size_t pointGroupNumber = SKSpaceGroupDataBase::spaceGroupData[HallNumber].pointGroupNumber();
  switch (SKPointGroup::pointGroupData[pointGroupNumber].holohedry())
  {
    case Holohedry::none:
      break;
    case Holohedry::triclinic:
    {
      std::optional<double3> originShift =
          getOriginShift(HallNumber, centering, SKRotationalChangeOfBasis(SKRotationMatrix::identity), seitzMatrices,
                         metric, symmetryPrecision);
      if (originShift)
      {
        return std::make_pair(*originShift, SKRotationalChangeOfBasis(SKRotationMatrix::identity));
      }
      return std::nullopt;
    }
    case Holohedry::trigonal:
    case Holohedry::hexagonal:
    {
      // the identity, and the rotation by 180 degrees about c that takes the obverse rhombohedral setting into the
      // reverse one (operations listed in a reverse setting used to match nothing)
      static const std::vector<SKRotationalChangeOfBasis> changesOfHexagonalSetting{
          SKRotationalChangeOfBasis(SKRotationMatrix::identity),
          SKRotationalChangeOfBasis(SKRotationMatrix(int3(-1, 0, 0), int3(0, -1, 0), int3(0, 0, 1)))};
      for (const SKRotationalChangeOfBasis& changeOfBasis : changesOfHexagonalSetting)
      {
        std::optional<double3> originShift =
            getOriginShift(HallNumber, centering, changeOfBasis, seitzMatrices, metric, symmetryPrecision);
        if (originShift) return std::make_pair(*originShift, changeOfBasis);
      }
      return std::nullopt;
    }
    case Holohedry::tetragonal:
    case Holohedry::cubic:
    {
      // the identity first, then the permutations of the axes, for operations listed with the principal axis along
      // a or b (which used to match nothing)
      for (const SKRotationalChangeOfBasis& changeOfBasis : SKRotationalChangeOfBasis::changeOfOrthorhombicCentering)
      {
        std::optional<double3> originShift =
            getOriginShift(HallNumber, centering, changeOfBasis, seitzMatrices, metric, symmetryPrecision);
        if (originShift) return std::make_pair(*originShift, changeOfBasis);
      }
      return std::nullopt;
    }
    case Holohedry::monoclinic:
    {
      std::vector<std::pair<double3, SKRotationalChangeOfBasis>> solutions{};
      for (const SKRotationalChangeOfBasis& changeOfMonoclinicCentering :
           SKRotationalChangeOfBasis::changeOfMonoclinicCentering)
      {
        std::optional<double3> originShift =
            getOriginShift(HallNumber, centering, changeOfMonoclinicCentering, seitzMatrices, metric, symmetryPrecision);
        if (originShift)
        {
          solutions.push_back(std::make_pair(*originShift, changeOfMonoclinicCentering));
        }
      }
      std::sort(solutions.begin(), solutions.end(),
                [lattice](const std::pair<double3, SKRotationalChangeOfBasis>& a,
                          const std::pair<double3, SKRotationalChangeOfBasis>& b) -> bool
                {
                  double3x3 conventionalBravaisLatticeA = lattice * std::get<1>(a).inverseRotationMatrix;
                  SKSymmetryCell cellA = SKSymmetryCell::createFromUnitCell(conventionalBravaisLatticeA);
                  double3x3 conventionalBravaisLatticeB = lattice * std::get<1>(b).inverseRotationMatrix;
                  SKSymmetryCell cellB = SKSymmetryCell::createFromUnitCell(conventionalBravaisLatticeB);
                  return (cellA.a() + cellA.c()) < (cellB.a() + cellB.c());
                });
      if (!solutions.empty()) return solutions.front();

      return std::nullopt;
    }
    case Holohedry::orthorhombic:
    {
      std::vector<std::pair<double3, SKRotationalChangeOfBasis>> solutions{};
      for (const SKRotationalChangeOfBasis& changeOfOrthorhombicCentering :
           SKRotationalChangeOfBasis::changeOfOrthorhombicCentering)
      {
        std::optional<double3> originShift =
            getOriginShift(HallNumber, centering, changeOfOrthorhombicCentering, seitzMatrices, metric, symmetryPrecision);
        if (originShift)
        {
          solutions.push_back(std::make_pair(*originShift, changeOfOrthorhombicCentering));
        }
      }
      std::sort(solutions.begin(), solutions.end(),
                [lattice](const std::pair<double3, SKRotationalChangeOfBasis>& a,
                          const std::pair<double3, SKRotationalChangeOfBasis>& b) -> bool
                {
                  double3x3 conventionalBravaisLatticeA = lattice * std::get<1>(a).inverseRotationMatrix;
                  SKSymmetryCell cellA = SKSymmetryCell::createFromUnitCell(conventionalBravaisLatticeA);
                  double3x3 conventionalBravaisLatticeB = lattice * std::get<1>(b).inverseRotationMatrix;
                  SKSymmetryCell cellB = SKSymmetryCell::createFromUnitCell(conventionalBravaisLatticeB);
                  return std::pair(cellA.a(), cellA.b()) < std::pair(cellB.a(), cellB.b());
                });
      if (!solutions.empty()) return solutions.front();

      return std::nullopt;
    }
    default:
      break;
  }

  // qDebug() << "SHOULD NOT GET HERE";
  // assert(false);
  return std::nullopt;
}

std::optional<double3> SKSpaceGroup::getOriginShift(std::size_t HallNumber, Centring centering,
                                                    SKRotationalChangeOfBasis changeOfBasis,
                                                    const std::vector<SKSeitzMatrix>& seitzMatrices,
                                                    const double3x3& metric, double symmetryPrecision)
{
  // 'metric' is the lattice the residual translations are measured with, as a distance against the precision: the
  // lattice of the given operations for a precision in Angstrom (operations found from the coordinates), the
  // identity for a tolerance on the fractional translations themselves (operations listed in a file). The
  // fractional residuals used to be compared with the precision in Angstrom directly: at a precision of 0.2 the
  // screw translation 1/6 of P 6_1 passed for none, whatever the length of the axis.
  double3x3 translationsnew = double3x3();

  if (HallNumber >= SKSpaceGroupDataBase::spaceGroupData.size()) return std::nullopt;
  const SKSpaceGroupSetting& setting = SKSpaceGroupDataBase::spaceGroupData[HallNumber];

  // the operations must have the order of the candidate: its generators are found in every supergroup as well, and
  // the empty generator list of P 1 in every group; the operations may be listed with the centring translations
  // (the full order) or without them
  const std::size_t order = setting.order();
  const std::size_t centringTranslations = std::max(std::size_t{1}, setting.latticeTranslations().size());
  if (seitzMatrices.size() != order && seitzMatrices.size() * centringTranslations != order)
  {
    return std::nullopt;
  }

  const std::string& encodedGenerators = setting.encodedGenerators();
  if (encodedGenerators.empty())
  {
    if (centering != setting.centring())
    {
      return std::nullopt;
    }
    // P 1 has no generators to compare, and its one operation is the identity: any single operation, an inversion
    // or a glide listed alone, used to pass for it
    for (const SKSeitzMatrix& given : seitzMatrices)
    {
      const double3 translation = given.translation - double3::rint(given.translation);
      if (!(given.rotation == SKRotationMatrix::identity) || (metric * translation).length() > symmetryPrecision)
      {
        return std::nullopt;
      }
    }
    return double3(0.0, 0.0, 0.0);
  }

  std::vector<SKSeitzIntegerMatrix> dataBaseSpaceGroupGenerators =
      SKSeitzIntegerMatrix::SeitzMatricesFromGenerators(encodedGenerators);

  // apply change-of-basis to generators
  for (std::size_t i = 0; i < dataBaseSpaceGroupGenerators.size(); i++)
  {
    dataBaseSpaceGroupGenerators[i] = changeOfBasis * dataBaseSpaceGroupGenerators[i];
  }

  // apply change-of-basis to lattice translations
  std::vector<int3> spaceGroupLatticeTranslations = setting.latticeTranslations();
  for (std::size_t i = 0; i < spaceGroupLatticeTranslations.size(); i++)
  {
    spaceGroupLatticeTranslations[i] = changeOfBasis * spaceGroupLatticeTranslations[i];
  }

  // apply change-of-basis to centring: the transformed second lattice translation names it. A zero component is
  // the face the translation lies in, and three non-zero components are a body centring: the monoclinic changes of
  // basis turn a C centring into an I centring and back, which used to be left labelled as C (and I as I)
  Centring dataBaseSpaceGroupCentering = setting.centring();
  switch (dataBaseSpaceGroupCentering)
  {
    case Centring::a_face:
    case Centring::b_face:
    case Centring::c_face:
    case Centring::body:
    {
      const int3 translation = spaceGroupLatticeTranslations[1];
      const bool x = translation.x % 24 != 0;
      const bool y = translation.y % 24 != 0;
      const bool z = translation.z % 24 != 0;
      if (x && y && z)
      {
        dataBaseSpaceGroupCentering = Centring::body;
      }
      else if (!x)
      {
        dataBaseSpaceGroupCentering = Centring::a_face;
      }
      else if (!y)
      {
        dataBaseSpaceGroupCentering = Centring::b_face;
      }
      else
      {
        dataBaseSpaceGroupCentering = Centring::c_face;
      }
      break;
    }
    default:
      break;
  }

  // return if the centring is not equal to the spacegroup one
  if (centering != dataBaseSpaceGroupCentering)
  {
    return std::nullopt;
  }

  for (std::size_t i = 0; i < dataBaseSpaceGroupGenerators.size(); i++)
  {
    // math the rotional part of the generator with the Seitz-matrices
    SKRotationMatrix toFind = dataBaseSpaceGroupGenerators[i].rotation;
    auto index = std::find_if(seitzMatrices.begin(), seitzMatrices.end(),
                              [&toFind](const SKSeitzMatrix& m) { return m.rotation == toFind; });
    if (index == seitzMatrices.end())
    {
      return std::nullopt;
    }

    // and then take the translation part
    translationsnew[i] = index->translation;
  }

  SKTransformationMatrix transformation = SKTransformationMatrix::identity;
  switch (dataBaseSpaceGroupCentering)
  {
    case Centring::primitive:
      transformation = SKTransformationMatrix::identity;
      break;
    case Centring::body:
      transformation = SKTransformationMatrix::primitiveToBodyCentered;
      break;
    case Centring::face:
      transformation = SKTransformationMatrix::primitiveToFaceCentered;
      break;
    case Centring::a_face:
      transformation = SKTransformationMatrix::primitiveToACentered;
      break;
    case Centring::b_face:
      transformation = SKTransformationMatrix::primitiveToBCentered;
      break;
    case Centring::c_face:
      transformation = SKTransformationMatrix::primitiveToCCentered;
      break;
    case Centring::r:
      transformation = SKTransformationMatrix::primitiveToRhombohedral;
      break;
    case Centring::h:
      transformation = SKTransformationMatrix::primitiveToHexagonal;
      break;
    default:
      break;
  }

  if (dataBaseSpaceGroupCentering == Centring::r || dataBaseSpaceGroupCentering == Centring::h)
  {
    // the primitive cell of the setting's rhombohedral lattice, in the given basis: a rotation by 180 degrees about
    // c turns the obverse lattice into the reverse one, a different lattice, so the primitive cell has to follow the
    // change of basis (the face and body centrings are the same lattice in every permutation, so theirs need not).
    // The matrix holds the conventional basis in primitive coordinates, so the rotation multiplies from the right.
    transformation = SKTransformationMatrix(transformation.transformation * changeOfBasis.rotationMatrix.int3x3_m);
  }

  // SKIntegerChangeOfBasis changeToPrimitive = SKIntegerChangeOfBasis(inversionTransformation: transformation)
  SKIntegerChangeOfBasis changeToPrimitive = SKIntegerChangeOfBasis(transformation);

  SKRotationMatrix r1 = dataBaseSpaceGroupGenerators[0].rotation;
  SKRotationMatrix r2 =
      dataBaseSpaceGroupGenerators.size() > 1 ? dataBaseSpaceGroupGenerators[1].rotation : SKRotationMatrix::identity;
  SKRotationMatrix r3 =
      dataBaseSpaceGroupGenerators.size() > 2 ? dataBaseSpaceGroupGenerators[2].rotation : SKRotationMatrix::identity;

  SKTransformationMatrix t1 = changeToPrimitive * SKTransformationMatrix((r1 - SKRotationMatrix::identity).int3x3_m);
  SKTransformationMatrix t2 = changeToPrimitive * SKTransformationMatrix((r2 - SKRotationMatrix::identity).int3x3_m);
  SKTransformationMatrix t3 = changeToPrimitive * SKTransformationMatrix((r3 - SKRotationMatrix::identity).int3x3_m);

  // m is a 9x3 matrix
  RingMatrix m = RingMatrix(t1.transformation, t2.transformation, t3.transformation);

  // The system M * cp = b (mod Z) can be solved by computing the Smith normal form D = PMQ.
  // b is the translation difference, cp the origin shift
  // D is a matrix in diagonal form with diagonal entries d1, . . . , dn.
  // P is square, 9x9, invertible matrix
  // Q is square, 3x3, invertible matrix
  std::tuple<RingMatrix, RingMatrix, RingMatrix> sol = m.SmithNormalForm();
  RingMatrix P = std::get<0>(sol);
  RingMatrix Q = std::get<1>(sol);
  RingMatrix D = std::get<2>(sol);

  Matrix b = Matrix(9, 1, 0.0);
  for (std::size_t i = 0; i < dataBaseSpaceGroupGenerators.size(); i++)
  {
    // let seitzMatrix: SKSeitzIntegerMatrix? = dataBaseSpaceGroupSeitzMatrices.filter{$0.rotation ==
    // dataBaseSpaceGroupGenerators[i].rotation}.first guard seitzMatrix != nil else {return nil}

    double3 transPrimitive = changeToPrimitive * translationsnew[i];

    int3 dataBaseTranslation = changeToPrimitive * dataBaseSpaceGroupGenerators[i].translation;

    // the difference modulo the lattice as the residue nearest to zero. Wrapped into [0, 1) instead, a difference
    // of zero that the rounding of the listed translations left just below it ("0.24999" for 1/4) became 0.99999,
    // and the division by the invariant factors of the Smith normal form below turned that into a shift of 1/2 or
    // 1/3: a shift of the normaliser, so still a solution, but not the zero shift by which the setting that the
    // operations are listed in is told from the other settings of the group
    double3 translationDifference = transPrimitive - double3(dataBaseTranslation) / 24.0;
    translationDifference = translationDifference - double3::rint(translationDifference);
    b(3 * i, 0) = translationDifference.x;
    b(3 * i + 1, 0) = translationDifference.y;
    b(3 * i + 2, 0) = translationDifference.z;
  }

  // v (9x1) =  P (9x9) x b (9,1)
  Matrix v = P * b;

  // The system P * b = v, v = [v1,...,vn] has solutions(mod Z) if and only if vi==0 whenever di=0.
  // The entries of v are dimensionless and the precision is a distance in the units of 'metric': it is taken to the
  // largest residual of each v_k that translations within the precision leave, through the inverse lattice (a
  // displacement d of length <= precision has the fractional components |r_l| <= precision |row_l(metric^-1)|), the
  // change to the primitive basis and the rows of P. (The raw entries were compared with the precision in Angstrom;
  // the comparison of every operation below, with the metric, is the one that decides.)
  const double3x3 inverseMetric = metric.inverse();
  const std::array<double, 3> fractionalBound{
      symmetryPrecision * std::sqrt(inverseMetric.ax * inverseMetric.ax + inverseMetric.bx * inverseMetric.bx +
                                    inverseMetric.cx * inverseMetric.cx),
      symmetryPrecision * std::sqrt(inverseMetric.ay * inverseMetric.ay + inverseMetric.by * inverseMetric.by +
                                    inverseMetric.cy * inverseMetric.cy),
      symmetryPrecision * std::sqrt(inverseMetric.az * inverseMetric.az + inverseMetric.bz * inverseMetric.bz +
                                    inverseMetric.cz * inverseMetric.cz)};
  const std::array<double3, 3> primitiveColumns{changeToPrimitive * double3(1.0, 0.0, 0.0),
                                                changeToPrimitive * double3(0.0, 1.0, 0.0),
                                                changeToPrimitive * double3(0.0, 0.0, 1.0)};
  std::array<double, 3> primitiveBound{};
  for (std::size_t l = 0; l < 3; ++l)
  {
    primitiveBound[0] += std::fabs(primitiveColumns[l].x) * fractionalBound[l];
    primitiveBound[1] += std::fabs(primitiveColumns[l].y) * fractionalBound[l];
    primitiveBound[2] += std::fabs(primitiveColumns[l].z) * fractionalBound[l];
  }
  const auto residualTolerance = [&](std::size_t k)
  {
    double tolerance = 0.0;
    for (std::size_t j = 0; j < 9; ++j) tolerance += std::fabs(static_cast<double>(P(k, j))) * primitiveBound[j % 3];
    return tolerance;
  };
  if ((D(0, 0) == 0 && std::fabs(v(0, 0) - std::rint(v(0, 0))) > residualTolerance(0)) ||
      (D(1, 1) == 0 && std::fabs(v(1, 0) - std::rint(v(1, 0))) > residualTolerance(1)) ||
      (D(2, 2) == 0 && std::fabs(v(2, 0) - std::rint(v(2, 0))) > residualTolerance(2)))
  {
    return std::nullopt;
  }
  for (std::size_t i = 3; i < 9; i++)
  {
    if (std::fabs(v(i, 0) - std::rint(v(i, 0))) > residualTolerance(i))
    {
      return std::nullopt;
    }
  }

  Matrix Dinv = Matrix(3, 9, 0.0);
  for (std::size_t i = 0; i < 3; i++)
  {
    if (D(i, i) != 0)
    {
      Dinv(i, i) = 1.0 / double(D(i, i));
    }
  }

  // sol.Q (3x3), T (3x9), sol.P (9x9), bm (9x1) -> (3x1)
  Matrix cp = (Q * Dinv * P) * b;

  // the residue nearest to zero here as well: a shift just below zero in the primitive basis, wrapped to just below
  // one, is taken by the centring to a centring translation of the conventional basis, (1/2, 1/2, 0) for no shift
  double3 originShift(cp(0, 0), cp(1, 0), cp(2, 0));
  originShift = originShift - double3::rint(originShift);
  SKIntegerChangeOfBasis basis = SKIntegerChangeOfBasis(changeToPrimitive).inverse();
  // the shift in the basis of the given operations, and (the returned value) in the basis of the candidate setting
  const double3 shift = double3::fract(basis * originShift);
  const double3 shiftInSettingBasis = double3::fract(changeOfBasis.inverse() * shift);

  // The generators and a consistent shift are also found in a supergroup, and a centred subgroup has the same
  // order as a primitive group with as many operations: the groups are equal only when every operation of the
  // one is an operation of the other. An operation is compared by its rotation and by where it takes a probe
  // point, modulo lattice translations; the candidate's operation m acts in the given coordinates as
  // x -> m(x + s) - s with the origin shift s.
  const double3 probe(0.1234, 0.2345, 0.3456);
  std::vector<std::pair<SKRotationMatrix, double3>> candidateOperations{};
  for (const SKSeitzIntegerMatrix& operation : SKSeitzIntegerMatrix::SeitzMatrices(setting.encodedSeitz()))
  {
    const SKSeitzIntegerMatrix transformed = changeOfBasis * operation;
    candidateOperations.emplace_back(transformed.rotation, transformed * (probe + shift) - shift);
  }
  const auto sameOperation = [&probe, &metric, symmetryPrecision](
                                const std::pair<SKRotationMatrix, double3>& candidate, const SKSeitzMatrix& given)
  {
    if (!(candidate.first == given.rotation)) return false;
    const double3 difference = candidate.second - (given.rotation * probe + given.translation);
    return (metric * (difference - double3::rint(difference))).length() < symmetryPrecision;
  };
  if (seitzMatrices.size() == order)
  {
    // the full groups: every operation of the candidate is given
    for (const std::pair<SKRotationMatrix, double3>& candidate : candidateOperations)
    {
      if (std::none_of(seitzMatrices.begin(), seitzMatrices.end(),
                       [&](const SKSeitzMatrix& given) { return sameOperation(candidate, given); }))
      {
        return std::nullopt;
      }
    }
  }
  else
  {
    // the operations are given without the centring translations: every given operation is in the candidate,
    // which then is the given operations combined with its centring
    for (const SKSeitzMatrix& given : seitzMatrices)
    {
      if (std::none_of(candidateOperations.begin(), candidateOperations.end(),
                       [&](const std::pair<SKRotationMatrix, double3>& candidate)
                       { return sameOperation(candidate, given); }))
      {
        return std::nullopt;
      }
    }
  }
  return shiftInSettingBasis;
}
