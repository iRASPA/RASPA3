#include <gtest/gtest.h>

import std;

import double3;
import double3x3;
import skposcarparser;
import skstructure;
import skatom;
import skcell;
import bool3;

namespace
{

std::size_t totalAtomCount(const std::vector<std::tuple<double3, std::size_t, double>>& atoms)
{
  return atoms.size();
}

std::size_t uniqueTypeCount(const std::vector<std::tuple<double3, std::size_t, double>>& atoms)
{
  std::set<std::size_t> types{};
  for (const auto& atom : atoms)
  {
    types.insert(std::get<1>(atom));
  }
  return types.size();
}

}  // namespace

TEST(POSCARParser, ParsesVasp4SpeciesCounts)
{
  SKPOSCARParser parser = SKPOSCARParser::fromFile("testdata/poscar/vasp4_counts.poscar");
  parser.startParsing();

  const auto atoms = parser.firstTestFrame();
  EXPECT_EQ(totalAtomCount(atoms), 6U);
  EXPECT_EQ(uniqueTypeCount(atoms), 3U);
  EXPECT_DOUBLE_EQ(parser.movies().front().front()->cell->unitCell().ax, 10.0);
}

TEST(POSCARParser, ParsesVasp5ElementSymbols)
{
  const std::string poscar = R"(VASP5 example
1.0
4.0 0.0 0.0
0.0 4.0 0.0
0.0 0.0 4.0
Sn Cl K
1 2 1
Direct
0.0 0.0 0.0
0.25 0.25 0.25
0.5 0.5 0.5
0.75 0.75 0.75
)";

  SKPOSCARParser parser(poscar);
  parser.startParsing();

  const auto atoms = parser.firstTestFrame();
  EXPECT_EQ(totalAtomCount(atoms), 4U);
  EXPECT_EQ(uniqueTypeCount(atoms), 3U);
  EXPECT_EQ(std::get<1>(atoms[0]), 50U);
  EXPECT_EQ(std::get<1>(atoms[1]), 17U);
  EXPECT_EQ(std::get<1>(atoms[2]), 17U);
  EXPECT_EQ(std::get<1>(atoms[3]), 19U);
}

TEST(POSCARParser, ParsesSpglibVasp4WithCommentLineContainingElementLikeText)
{
  SKPOSCARParser parser = SKPOSCARParser::fromFile("testdata/poscar/vasp4_element_like_comment.poscar");
  parser.startParsing();

  const auto atoms = parser.firstTestFrame();
  EXPECT_EQ(totalAtomCount(atoms), 4U);
  EXPECT_EQ(uniqueTypeCount(atoms), 4U);
}

TEST(POSCARParser, AppliesScaleFactor)
{
  const std::string poscar = R"(scaled cell
2.0
1.0 0.0 0.0
0.0 1.0 0.0
0.0 0.0 1.0
1
Direct
0.0 0.0 0.0
)";

  SKPOSCARParser parser(poscar);
  parser.startParsing();

  const double3x3 unitCell = parser.movies().front().front()->cell->unitCell();
  EXPECT_DOUBLE_EQ(unitCell.ax, 2.0);
  EXPECT_DOUBLE_EQ(unitCell.by, 2.0);
  EXPECT_DOUBLE_EQ(unitCell.cz, 2.0);
}

TEST(POSCARParser, ParsesSelectiveDynamicsAndCartesianMode)
{
  const std::string poscar = R"(selective dynamics example
1.0
4.0 0.0 0.0
0.0 4.0 0.0
0.0 0.0 4.0
Fe
1
Selective dynamics
Cartesian
0.0 0.0 0.0 T T F
)";

  SKPOSCARParser parser(poscar);
  parser.startParsing();

  const auto atoms = parser.firstTestFrame();
  ASSERT_EQ(totalAtomCount(atoms), 1U);
  EXPECT_EQ(std::get<1>(atoms.front()), 26U);
  EXPECT_NEAR(std::get<0>(atoms.front()).x, 0.0, 1e-12);
}

// VASP reads the first character of the coordinate-mode line alone: "Cart" is Cartesian as "Cartesian" is.
TEST(POSCARParser, CoordinateModeIsItsFirstCharacter)
{
  // (the frame is in fractional coordinates: 2 Angstrom along an axis of 4 is a half, and a direct 2 is 2)
  for (const auto& [mode, x] : {std::pair{"Cart", 0.5}, std::pair{"cartesian", 0.5}, std::pair{"K", 0.5},
                                std::pair{"Direct", 2.0}, std::pair{"dir", 2.0}})
  {
    const std::string poscar = std::format(R"(coordinate mode
1.0
4.0 0.0 0.0
0.0 4.0 0.0
0.0 0.0 4.0
Fe
1
{}
2.0 0.0 0.0
)",
                                           mode);
    SKPOSCARParser parser(poscar);
    parser.startParsing();
    const auto atoms = parser.firstTestFrame();
    ASSERT_EQ(totalAtomCount(atoms), 1U) << mode;
    EXPECT_NEAR(std::get<0>(atoms.front()).x, x, 1e-12) << mode;
  }
}

TEST(POSCARParser, StripsInlineCommentsOnAtomLines)
{
  SKPOSCARParser parser = SKPOSCARParser::fromFile("testdata/poscar/vasp4_counts.poscar");
  parser.startParsing();
  EXPECT_EQ(totalAtomCount(parser.firstTestFrame()), 6U);
}

TEST(POSCARParser, RejectsMismatchedVasp5SpeciesLines)
{
  const std::string poscar = R"(bad vasp5
1.0
1.0 0.0 0.0
0.0 1.0 0.0
0.0 0.0 1.0
Sn Cl
1
Direct
0.0 0.0 0.0
)";

  SKPOSCARParser parser(poscar);
  EXPECT_THROW(parser.startParsing(), std::runtime_error);
}

// VASP species labels with the POTCAR variant ('Fe_pv', 'O_s', and with the hash VASP 5.4 appends): the element is
// the part before it. The whole label missed the element table and took the species index as atomic number, so iron
// came out as hydrogen and oxygen as helium.
TEST(POSCARParser, ParsesSpeciesLabelsWithPotcarVariants)
{
  const std::string poscar = R"(FeO with POTCAR labels
1.0
4.3 0.0 0.0
0.0 4.3 0.0
0.0 0.0 4.3
Fe_pv O_s/5ae3c0
1 1
Direct
0.0 0.0 0.0
0.5 0.5 0.5
)";

  SKPOSCARParser parser(poscar);
  parser.startParsing();

  const auto atoms = parser.firstTestFrame();
  ASSERT_EQ(totalAtomCount(atoms), 2U);
  EXPECT_EQ(std::get<1>(atoms[0]), 26U);
  EXPECT_EQ(std::get<1>(atoms[1]), 8U);
}

namespace
{
std::string poscarWith(const std::string& scale, const std::string& firstAtomLine,
                       const std::string& mode = "Direct")
{
  return "comment\n" + scale + "\n4.0 0.0 0.0\n0.0 4.0 0.0\n0.0 0.0 4.0\nSn Cl\n1 1\n" + mode + "\n" + firstAtomLine +
         "\n0.5 0.5 0.5 T T T\n";
}
}  // namespace

// A number is the whole token, with the 'D' exponent Fortran writes: "0.5D-01" was read as 0.5, and "nan" and
// "inf" as numbers.
TEST(POSCARParser, NumbersAreReadWhole)
{
  SKPOSCARParser parser(poscarWith("0.10000000D+01", "0.50000000D-01 +2.5d-1 1.0E-1"));
  parser.startParsing();
  const auto atoms = parser.firstTestFrame();
  ASSERT_EQ(atoms.size(), 2U);
  EXPECT_DOUBLE_EQ(std::get<0>(atoms[0]).x, 0.05);
  EXPECT_DOUBLE_EQ(std::get<0>(atoms[0]).y, 0.25);
  EXPECT_DOUBLE_EQ(std::get<0>(atoms[0]).z, 0.1);
  EXPECT_DOUBLE_EQ(parser.movies().front().front()->cell->unitCell().ax, 4.0);

  for (const auto& [scale, line] :
       {std::pair{"nan", "0 0 0"}, std::pair{"inf", "0 0 0"}, std::pair{"1.0", "nan 0 0"}, std::pair{"1.0", "0 inf 0"},
        std::pair{"1.0", "0.5x 0 0"}, std::pair{"1.0", "0 0 1e999"}, std::pair{"1.0abc", "0 0 0"}})
  {
    SKPOSCARParser refused(poscarWith(scale, line));
    EXPECT_THROW(refused.startParsing(), std::runtime_error) << scale << " / " << line;
  }
}

// The selective-dynamics flags are kept: 'F' holds the atom along that lattice vector.
TEST(POSCARParser, SelectiveDynamicsFlagsFixTheAtom)
{
  SKPOSCARParser parser(poscarWith("1.0", "0.0 0.0 0.0 F T .FALSE.", "Selective dynamics\nDirect"));
  parser.startParsing();
  const auto& atoms = parser.movies().front().front()->atoms;
  ASSERT_EQ(atoms.size(), 2U);
  EXPECT_TRUE(atoms[0]->isFixed().x);
  EXPECT_FALSE(atoms[0]->isFixed().y);
  EXPECT_TRUE(atoms[0]->isFixed().z);
  EXPECT_FALSE(atoms[1]->isFixed().x || atoms[1]->isFixed().y || atoms[1]->isFixed().z);

  SKPOSCARParser refused(poscarWith("1.0", "0.0 0.0 0.0 F T 7", "Selective dynamics\nDirect"));
  EXPECT_THROW(refused.startParsing(), std::runtime_error);
}

// Lines that end in a carriage return, with or without a line feed, are the lines of the file.
TEST(POSCARParser, CarriageReturnLineEnds)
{
  for (const std::string lineEnd : {"\r", "\r\n"})
  {
    std::string content = poscarWith("1.0", "0.25 0.5 0.75");
    std::string converted;
    for (const char character : content)
    {
      if (character == '\n')
        converted += lineEnd;
      else
        converted.push_back(character);
    }
    SKPOSCARParser parser(converted);
    ASSERT_NO_THROW(parser.startParsing());
    const auto atoms = parser.firstTestFrame();
    ASSERT_EQ(atoms.size(), 2U);
    EXPECT_DOUBLE_EQ(std::get<0>(atoms[0]).y, 0.5);
    EXPECT_EQ(std::get<1>(atoms[0]), 50U);
  }
}

// More unnamed species than there are elements: the ones past the table have no element (their number in the
// file was taken for one, and read past the end of the table of elements).
TEST(POSCARParser, UnnamedSpeciesPastTheTableOfElements)
{
  std::string content = "comment\n1.0\n40.0 0.0 0.0\n0.0 40.0 0.0\n0.0 0.0 40.0\n";
  const std::size_t numberOfSpecies = 125;
  for (std::size_t i = 0; i < numberOfSpecies; ++i) content += "1 ";
  content += "\nDirect\n";
  for (std::size_t i = 0; i < numberOfSpecies; ++i) content += std::format("{} 0.0 0.0\n", i / 200.0);

  SKPOSCARParser parser(content);
  ASSERT_NO_THROW(parser.startParsing());
  const auto atoms = parser.firstTestFrame();
  ASSERT_EQ(atoms.size(), numberOfSpecies);
  EXPECT_EQ(std::get<1>(atoms[0]), 1U);
  EXPECT_EQ(std::get<1>(atoms[117]), 118U);
  EXPECT_EQ(std::get<1>(atoms[118]), 0U);
  EXPECT_EQ(std::get<1>(atoms[124]), 0U);
}

// Three numbers on the second line scale the x, y and z components one by one (VASP): the first of them was taken
// as the universal factor.
TEST(POSCARParser, AppliesThreeScaleFactors)
{
  const std::string poscar = R"(three factors
4.0 5.0 6.0
1.0 0.0 0.0
0.0 1.0 0.0
0.0 0.0 1.0
1
Cartesian
0.5 0.5 0.5
)";

  SKPOSCARParser parser(poscar);
  parser.startParsing();

  const double3x3 unitCell = parser.movies().front().front()->cell->unitCell();
  EXPECT_DOUBLE_EQ(unitCell.ax, 4.0);
  EXPECT_DOUBLE_EQ(unitCell.by, 5.0);
  EXPECT_DOUBLE_EQ(unitCell.cz, 6.0);
  // the Cartesian position is scaled with the cell: the same fraction of it
  const auto atoms = parser.firstTestFrame();
  ASSERT_EQ(atoms.size(), 1uz);
  EXPECT_NEAR(std::get<0>(atoms.front()).x, 0.5, 1e-12);
  EXPECT_NEAR(std::get<0>(atoms.front()).y, 0.5, 1e-12);
  EXPECT_NEAR(std::get<0>(atoms.front()).z, 0.5, 1e-12);
}

// A species count beyond an int is a parse error like any other, not std::out_of_range.
TEST(POSCARParser, RefusesAnOversizedSpeciesCount)
{
  const std::string poscar = R"(too many
1.0
1.0 0.0 0.0
0.0 1.0 0.0
0.0 0.0 1.0
99999999999999999999
Direct
0.0 0.0 0.0
)";

  SKPOSCARParser parser(poscar);
  EXPECT_THROW(parser.startParsing(), std::runtime_error);
}

// A number has one sign. The leading plus is taken off before the number is read, which accepts none: "+-1.0" was
// then read as -1.0, and "++1.0" likewise went wrong, a typing error in a file taken for a number.
TEST(POSCARParser, NumbersHaveOneSign)
{
  for (const auto& [scale, line] :
       {std::pair{"+-1.0", "0 0 0"}, std::pair{"++1.0", "0 0 0"}, std::pair{"1.0", "+-0.5 0 0"},
        std::pair{"1.0", "0 ++0.5 0"}, std::pair{"1.0", "0 0 +"}})
  {
    SKPOSCARParser refused(poscarWith(scale, line));
    EXPECT_THROW(refused.startParsing(), std::runtime_error) << scale << " / " << line;
  }
  // one sign of either kind is a number, in the mantissa and in the exponent
  SKPOSCARParser parser(poscarWith("+1.0", "+0.5 -0.25 +2.5e-1"));
  parser.startParsing();
  const auto atoms = parser.firstTestFrame();
  ASSERT_EQ(atoms.size(), 2U);
  EXPECT_DOUBLE_EQ(std::get<0>(atoms[0]).x, 0.5);
  EXPECT_DOUBLE_EQ(std::get<0>(atoms[0]).z, 0.25);
}

namespace
{
std::string poscarOfCell(const std::string& scale, const std::string& length, const std::string& mode,
                         const std::string& atomLine)
{
  return std::format("comment\n{0}\n{1} 0.0 0.0\n0.0 {1} 0.0\n0.0 0.0 {1}\nSi\n1\n{2}\n{3}\n", scale, length, mode,
                     atomLine);
}

bool isFiniteNumber(double value)
{
  volatile std::uint64_t stored = std::bit_cast<std::uint64_t>(value);
  const std::uint64_t copy = stored;
  return ((copy >> 52) & 0x7FFu) != 0x7FFu;
}
}  // namespace

// Finite numbers whose products are not: lattice vectors of 1e150 scaled to a volume of 100 have an infinite raw
// volume, which gave a scale of zero, a cell of zeros and positions that are not numbers; vectors of 1e-100 with a
// factor of 1e-100 a cell without volume; vectors of 1e200 with a factor of 1e200 an infinite cell. All were read
// without an error.
TEST(POSCARParser, a_cell_or_a_position_that_overflows_or_vanishes_is_a_parse_error)
{
  struct Case
  {
    const char* scale;
    const char* length;
    const char* mode;
    const char* atomLine;
  };
  for (const Case& c : {Case{"-100.0", "1.0e150", "Cartesian", "0.5 0.5 0.5"},
                        Case{"-100.0", "1.0e150", "Direct", "0.5 0.5 0.5"},
                        Case{"1.0e-100", "1.0e-100", "Cartesian", "0.0 0.0 0.0"},
                        Case{"1.0e-100", "1.0e-100", "Direct", "0.5 0.5 0.5"},
                        Case{"1.0e200", "1.0e200", "Cartesian", "0.5 0.5 0.5"},
                        Case{"1.0e200", "1.0e200", "Direct", "0.5 0.5 0.5"},
                        Case{"1.0e200 1.0e200 1.0e200", "1.0e200", "Direct", "0.5 0.5 0.5"},
                        Case{"-1.0e-300", "1.0e80", "Direct", "0.5 0.5 0.5"},
                        Case{"-1.0e300", "1.0e-105", "Direct", "0.5 0.5 0.5"},
                        Case{"1.0e10", "4.0e-10", "Cartesian", "1.0e300 0.0 0.0"}})
  {
    SKPOSCARParser parser(poscarOfCell(c.scale, c.length, c.mode, c.atomLine));
    EXPECT_THROW(parser.startParsing(), std::runtime_error)
        << c.scale << " / " << c.length << " / " << c.mode << " / " << c.atomLine;
  }

  // cells and positions within range are read as before, also far from one: what is kept is finite
  for (const Case& c : {Case{"1.0", "4.0", "Cartesian", "1.0 2.0 3.0"}, Case{"-64.0", "1.0e100", "Cartesian", "0.25e100 0.5e100 0.75e100"},
                        Case{"1.0e-50", "4.0e50", "Cartesian", "1.0e50 2.0e50 3.0e50"},
                        Case{"2.0 1.0 0.5", "4.0", "Cartesian", "1.0 2.0 3.0"}})
  {
    SKPOSCARParser parser(poscarOfCell(c.scale, c.length, c.mode, c.atomLine));
    ASSERT_NO_THROW(parser.startParsing()) << c.scale << " / " << c.length;
    const double3x3 unitCell = parser.movies().front().front()->cell->unitCell();
    for (const double entry : {unitCell.ax, unitCell.by, unitCell.cz})
    {
      EXPECT_TRUE(isFiniteNumber(entry) && entry > 0.0) << c.scale << " / " << c.length;
    }
    const auto atoms = parser.firstTestFrame();
    ASSERT_EQ(atoms.size(), 1uz);
    const double3 position = std::get<0>(atoms.front());
    EXPECT_TRUE(isFiniteNumber(position.x) && isFiniteNumber(position.y) && isFiniteNumber(position.z))
        << c.scale << " / " << c.length;
  }
  // (a volume of 64 is a cell of 4, and the Cartesian positions are scaled with the lattice vectors)
  SKPOSCARParser scaledToVolume(poscarOfCell("-64.0", "1.0e100", "Cartesian", "0.25e100 0.5e100 0.75e100"));
  scaledToVolume.startParsing();
  EXPECT_NEAR(scaledToVolume.movies().front().front()->cell->unitCell().ax, 4.0, 1.0e-12);
  EXPECT_NEAR(std::get<0>(scaledToVolume.firstTestFrame().front()).x, 0.25, 1.0e-12);
}

// The second line holds one scaling factor or three. Two numbers are neither: the second was dropped like a comment,
// so that a line of three factors with one missing scaled the cell by the first alone.
TEST(POSCARParser, two_scaling_factors_are_a_parse_error)
{
  for (const char* scale : {"1.0 2.0", "4.0 5.0 six", "1.0 2"})
  {
    SKPOSCARParser parser(poscarOfCell(scale, "4.0", "Direct", "0.5 0.5 0.5"));
    EXPECT_THROW(parser.startParsing(), std::runtime_error) << scale;
  }
  // one factor with a comment after it, and three factors, are read as before
  for (const auto& [scale, expected] :
       {std::pair{"2.0", double3(8.0, 8.0, 8.0)}, std::pair{"2.0 lattice constant", double3(8.0, 8.0, 8.0)},
        std::pair{"2.0 # 3.0", double3(8.0, 8.0, 8.0)}, std::pair{"2.0 ! 3.0 4.0", double3(8.0, 8.0, 8.0)},
        std::pair{"2.0 3.0 4.0", double3(8.0, 12.0, 16.0)}, std::pair{"2.0 3.0 4.0 Angstrom", double3(8.0, 12.0, 16.0)}})
  {
    SKPOSCARParser parser(poscarOfCell(scale, "4.0", "Direct", "0.5 0.5 0.5"));
    ASSERT_NO_THROW(parser.startParsing()) << scale;
    const double3x3 unitCell = parser.movies().front().front()->cell->unitCell();
    EXPECT_DOUBLE_EQ(unitCell.ax, expected.x) << scale;
    EXPECT_DOUBLE_EQ(unitCell.by, expected.y) << scale;
    EXPECT_DOUBLE_EQ(unitCell.cz, expected.z) << scale;
  }
}

// The positions of the frame are fractional for either coordinate mode of the file, and the atoms say so.
TEST(POSCARParser, the_atoms_of_the_frame_say_that_their_positions_are_fractional)
{
  for (const char* mode : {"Direct", "Cartesian"})
  {
    SKPOSCARParser parser(poscarOfCell("1.0", "4.0", mode, "0.5 0.5 0.5"));
    parser.startParsing();
    const auto& atoms = parser.movies().front().front()->atoms;
    ASSERT_EQ(atoms.size(), 1uz) << mode;
    EXPECT_TRUE(atoms.front()->fractional()) << mode;
  }
}
