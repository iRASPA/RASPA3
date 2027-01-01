#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;

import skrotationmatrix;
import skpointsymmetryset;
import sksymmetrycell;
import skspacegroup;
import skcell;
import skscatteringfactors;
import skvoronoi;
import skapolloniusdiagram;

namespace
{
using Atom = std::tuple<double3, std::size_t, double>;

// (made from their bits: the tests are compiled with -ffast-math as the kits are)
const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});

bool isFiniteNumber(double value)
{
  volatile std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
  const std::uint64_t copy = bits;
  return ((copy >> 52) & 0x7FFu) != 0x7FFu;
}

bool isFiniteCell(const double3x3& cell)
{
  for (std::size_t column = 0; column < 3; ++column)
  {
    if (!isFiniteNumber(cell[column].x) || !isFiniteNumber(cell[column].y) || !isFiniteNumber(cell[column].z))
    {
      return false;
    }
  }
  return true;
}

bool sameBits(const double3x3& left, const double3x3& right)
{
  const auto bits = [](double value) { return std::bit_cast<std::uint64_t>(value); };
  for (std::size_t column = 0; column < 3; ++column)
  {
    if (bits(left[column].x) != bits(right[column].x) || bits(left[column].y) != bits(right[column].y) ||
        bits(left[column].z) != bits(right[column].z))
    {
      return false;
    }
  }
  return true;
}

const double3x3 cubic(double3(4.0, 0.0, 0.0), double3(0.0, 4.0, 0.0), double3(0.0, 0.0, 4.0));
const double3 centring(0.5, 0.5, 0.5);

// two atoms of one type half a body diagonal apart: a body-centred cell
std::vector<Atom> bodyCentred()
{
  return {Atom{double3(0.1, 0.2, 0.3), 1uz, 1.0}, Atom{double3(0.6, 0.7, 0.8), 1uz, 1.0}};
}

// The body-centred cell with one of its numbers made 'value': an entry of the cell, a coordinate of an atom, or
// the precision.
struct Input
{
  std::string what;
  double3x3 cell;
  std::vector<Atom> atoms;
  double precision;
};

std::vector<Input> inputsThatAreNotFinite()
{
  std::vector<Input> inputs;
  for (const double value : {notANumber, infinite, -infinite})
  {
    Input cell{std::format("a cell entry of {}", value), cubic, bodyCentred(), 1.0e-2};
    cell.cell.by = value;
    inputs.push_back(cell);

    Input position{std::format("a coordinate of {}", value), cubic, bodyCentred(), 1.0e-2};
    std::get<0>(position.atoms[1]).z = value;
    inputs.push_back(position);

    inputs.push_back(Input{std::format("a precision of {}", value), cubic, bodyCentred(), value});
  }
  return inputs;
}

// A layer of 100 x 100 atoms on a grid of 0.01 in a cubic cell of 10 Angstrom: every vector of the grid is a
// translation of it, and a vector off the grid by less than the precision is refined to the one of the grid.
const double3x3 layerCell(double3(10.0, 0.0, 0.0), double3(0.0, 10.0, 0.0), double3(0.0, 0.0, 10.0));

std::vector<Atom> layerOfAtoms()
{
  std::vector<Atom> atoms;
  atoms.reserve(10000);
  for (std::size_t i = 0; i < 100; ++i)
  {
    for (std::size_t j = 0; j < 100; ++j)
    {
      atoms.push_back(Atom{double3(static_cast<double>(i) / 100.0, static_cast<double>(j) / 100.0, 0.5), 1uz, 1.0});
    }
  }
  return atoms;
}

// three positions: one, and the two a given vector away from it
std::vector<Atom> positionsApart(const double3& first, const double3& second)
{
  const double3 origin(0.0, 0.0, 0.5);
  return {Atom{origin, 1uz, 1.0}, Atom{origin + first, 1uz, 1.0}, Atom{origin + second, 1uz, 1.0}};
}

double volumeOf(const double3x3& cell) { return std::fabs(cell.determinant()); }
}  // namespace

// The tests of a symmetry operation bin the atoms by their fractional position, and nothing looked at whether the
// cell, the positions and the precision are numbers: the number of bins and the bin of an atom were conversions of
// whatever came out, which for a NaN is anything at all (no bins, or a bin before the first, written to), and the
// comparisons of a distance that is not a number came out as a match, so that every translation was a symmetry of
// such input.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, an_operation_is_no_symmetry_of_values_that_are_not_finite)
{
  for (const Input& input : inputsThatAreNotFinite())
  {
    EXPECT_FALSE(SKSymmetryCell::testTranslationalSymmetry(centring, input.atoms, input.cell, false, input.precision))
        << input.what;
    EXPECT_FALSE(SKSymmetryCell::testSymmetry(centring, SKRotationMatrix::identity, input.atoms, input.cell, false,
                                              input.precision))
        << input.what;
    EXPECT_FALSE(SKSymmetryCell::testSymmetry(centring, SKRotationMatrix::identity, input.atoms, input.cell, true,
                                              input.precision))
        << input.what;
  }
  for (const double value : {notANumber, infinite, -infinite})
  {
    const double3 translation(0.5, value, 0.5);
    EXPECT_FALSE(SKSymmetryCell::testTranslationalSymmetry(translation, bodyCentred(), cubic, false, 1.0e-2)) << value;
    EXPECT_FALSE(
        SKSymmetryCell::testSymmetry(translation, SKRotationMatrix::identity, bodyCentred(), cubic, false, 1.0e-2))
        << value;
  }

  // and what is finite is tested as before
  EXPECT_TRUE(SKSymmetryCell::testTranslationalSymmetry(centring, bodyCentred(), cubic, false, 1.0e-2));
  EXPECT_TRUE(SKSymmetryCell::testSymmetry(centring, SKRotationMatrix::identity, bodyCentred(), cubic, false, 1.0e-2));
  EXPECT_FALSE(SKSymmetryCell::testTranslationalSymmetry(double3(0.5, 0.5, 0.0), bodyCentred(), cubic, false, 1.0e-2));
}

// The sum of an atom and a translation can be beyond the range of a double where both are within it. The bin of such
// an image was the conversion of a NaN, and its distance to every atom compared as a match. The image is made without
// the whole cells of the two, and is a point like others: this translation is one of whole cells, which is a symmetry
// of every crystal, and with half a cell added it is none of this one.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, an_image_beyond_the_range_of_a_double_is_that_within_the_cell)
{
  const std::vector<Atom> atoms{Atom{double3(1.5e308, 0.2, 0.3), 1uz, 1.0}, Atom{double3(0.6, 0.7, 0.8), 1uz, 1.0}};
  for (const double half : {0.0, 0.5})
  {
    const double3 translation(1.5e308, half, 0.0);
    const bool wholeCells = half == 0.0;
    EXPECT_EQ(SKSymmetryCell::testTranslationalSymmetry(translation, atoms, cubic, false, 1.0e-2), wholeCells);
    EXPECT_EQ(SKSymmetryCell::testSymmetry(translation, SKRotationMatrix::identity, atoms, cubic, false, 1.0e-2),
              wholeCells);
    EXPECT_EQ(SKSymmetryCell::refinedTranslation(translation, SKRotationMatrix::identity, atoms, cubic, false, 1.0e-2)
                  .has_value(),
              wholeCells);
  }
}

// The translation of an operation was refined to one that is not a number, and reported as found.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, a_translation_is_not_refined_on_values_that_are_not_finite)
{
  for (const Input& input : inputsThatAreNotFinite())
  {
    EXPECT_FALSE(SKSymmetryCell::refinedTranslation(centring, SKRotationMatrix::identity, input.atoms, input.cell,
                                                    false, input.precision)
                     .has_value())
        << input.what;
    EXPECT_TRUE(SKSymmetryCell::primitiveTranslationVectors(input.cell, input.atoms, input.atoms,
                                                            SKRotationMatrix::identity, false, input.precision)
                    .empty())
        << input.what;
  }
  for (const double value : {notANumber, infinite, -infinite})
  {
    EXPECT_FALSE(SKSymmetryCell::refinedTranslation(double3(value, 0.5, 0.5), SKRotationMatrix::identity, bodyCentred(),
                                                    cubic, false, 1.0e-2)
                     .has_value())
        << value;
  }

  // and what is finite is refined as before: the centring, from a translation a little off it
  const std::optional<double3> refined = SKSymmetryCell::refinedTranslation(
      double3(0.501, 0.5, 0.499), SKRotationMatrix::identity, bodyCentred(), cubic, false, 1.0e-2);
  ASSERT_TRUE(refined.has_value());
  EXPECT_NEAR((*refined - centring).length(), 0.0, 1.0e-12);
  const std::vector<double3> translations = SKSymmetryCell::primitiveTranslationVectors(
      cubic, bodyCentred(), bodyCentred(), SKRotationMatrix::identity, false, 1.0e-2);
  EXPECT_EQ(translations.size(), 2uz);
}

// Without numbers to compare there is no smaller cell to find: the cell comes back as it was given, as it does
// without atoms. (A precision of minus infinity gave half the cell, every comparison with it being a match.)
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, the_smallest_primitive_cell_of_values_that_are_not_finite_is_the_given_cell)
{
  for (const Input& input : inputsThatAreNotFinite())
  {
    const double3x3 smallest =
        SKSymmetryCell::findSmallestPrimitiveCell(input.atoms, input.atoms, input.cell, false, input.precision);
    EXPECT_TRUE(sameBits(smallest, input.cell)) << input.what;
  }

  // and of what is finite it is found as before: the body-centred cell has half the volume
  const double3x3 smallest =
      SKSymmetryCell::findSmallestPrimitiveCell(bodyCentred(), bodyCentred(), cubic, false, 1.0e-2);
  EXPECT_NEAR(volumeOf(smallest), 32.0, 1.0e-9);
}

// The comparisons of the other functions came out as a match as well: an atom without a position was a copy of the
// first atom of its type and was left out of the primitive cell, a metric that is not a number had all of the 6960
// candidate rotations as its symmetries, and a structure of two atoms, one of them at no position, had the space
// group of a cubic cell with the other alone.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, values_that_are_not_finite_are_like_nothing_and_have_no_space_group)
{
  for (const Input& input : inputsThatAreNotFinite())
  {
    const double3 first = std::get<0>(input.atoms[0]);
    const double3 second = std::get<0>(input.atoms[1]);
    EXPECT_FALSE(SKSymmetryCell::isOverlap(first, second, input.cell, input.precision)) << input.what;
    EXPECT_EQ(SKSymmetryCell::trim(input.atoms, input.cell, input.cell, false, input.precision).size(), 2uz)
        << input.what;
    EXPECT_FALSE(SKSpaceGroup::findSpaceGroup(input.cell, input.atoms, false, input.precision).has_value())
        << input.what;

    // (the position has no part in these)
    if (input.what.starts_with("a coordinate")) continue;
    const double3x3 metric = input.cell.transpose() * input.cell;
    EXPECT_FALSE(SKSymmetryCell::checkMetricSimilarity(metric, metric, input.precision)) << input.what;
    EXPECT_TRUE(SKSymmetryCell::findLatticeSymmetry(input.cell, input.precision).rotations().empty()) << input.what;
    EXPECT_FALSE(SKSymmetryCell::computeDelaunayReducedCell(input.cell, input.precision).has_value()) << input.what;
    EXPECT_FALSE(SKSymmetryCell::computeDelaunayReducedCell2D(input.cell, input.precision).has_value()) << input.what;
  }

  // and what is finite as before: the body-centred cell is that of a single atom (I m -3 m)
  EXPECT_TRUE(SKSymmetryCell::isOverlap(double3(0.1, 0.2, 0.3), double3(1.1, 0.2, -0.7), cubic, 1.0e-2));
  EXPECT_EQ(SKSymmetryCell::findLatticeSymmetry(cubic, 1.0e-2).rotations().size(), 48uz);
  const auto found = SKSpaceGroup::findSpaceGroup(cubic, bodyCentred(), false, 1.0e-2);
  ASSERT_TRUE(found.has_value());
  EXPECT_EQ(SKSpaceGroup(found->HallNumber).spaceGroupSetting().number(), 229uz);
}

// The smallest cell of translations is divided out by the integers that the inverse of its vectors, in units of
// the given cell, rounds to. Nothing looked at those integers. The translations (0.81, 0.51, 0) and (0.51, 0.73, 0)
// span, with c, a third of the cell, and an inverse of 2.20, -1.54, -1.54, 2.45 in the plane, which rounds to
// 2, -2, -2, 2: a matrix without an inverse, and the cell came back as infinities and NaNs. The two are what the
// vectors (0.8059, 0.5085, 0) and (0.5098, 0.7277, 0) between three positions are refined to over a layer of atoms
// on a grid of 0.01. The cell of the three translations is returned as it is.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, translations_whose_inverse_rounds_to_a_singular_matrix_give_their_own_cell)
{
  const std::vector<Atom> atoms = layerOfAtoms();
  const std::vector<Atom> positions = positionsApart(double3(0.8059, 0.5085, 0.0), double3(0.5098, 0.7277, 0.0));

  const double3x3 smallest = SKSymmetryCell::findSmallestPrimitiveCell(positions, atoms, layerCell, false, 0.05);

  ASSERT_TRUE(isFiniteCell(smallest));
  EXPECT_NEAR((smallest[0] - double3(8.1, 5.1, 0.0)).length(), 0.0, 1.0e-9);
  EXPECT_NEAR((smallest[1] - double3(5.1, 7.3, 0.0)).length(), 0.0, 1.0e-9);
  EXPECT_NEAR((smallest[2] - double3(0.0, 0.0, 10.0)).length(), 0.0, 1.0e-9);
  // three lattice points to the cell: the two translations and the identity
  EXPECT_NEAR(volumeOf(smallest), 331.2, 1.0e-6);
  EXPECT_EQ(std::rint(volumeOf(layerCell) / volumeOf(smallest)), 3.0);
}

// The integers can also have another determinant than the number of lattice points: (0.48, 0.38, 0) and
// (0.38, 0.98, 0) span, with c, 0.326 of the cell, three lattice points, and their inverse rounds to 3, -1, -1, 1,
// of determinant two. The cell came back with half the volume of the given one, a cell of two lattice points.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, translations_whose_inverse_rounds_to_another_determinant_give_their_own_cell)
{
  const std::vector<Atom> atoms = layerOfAtoms();
  const std::vector<Atom> positions = positionsApart(double3(0.48, 0.38, 0.0), double3(0.38, 0.98, 0.0));

  const double3x3 smallest = SKSymmetryCell::findSmallestPrimitiveCell(positions, atoms, layerCell, false, 0.05);

  ASSERT_TRUE(isFiniteCell(smallest));
  EXPECT_NEAR((smallest[0] - double3(4.8, 3.8, 0.0)).length(), 0.0, 1.0e-9);
  EXPECT_NEAR((smallest[1] - double3(3.8, 9.8, 0.0)).length(), 0.0, 1.0e-9);
  EXPECT_NEAR((smallest[2] - double3(0.0, 0.0, 10.0)).length(), 0.0, 1.0e-9);
  EXPECT_NEAR(volumeOf(smallest), 326.0, 1.0e-6);
  EXPECT_EQ(std::rint(volumeOf(layerCell) / volumeOf(smallest)), 3.0);

  // Where the integers fit, the cell is divided out by them as before: six atoms half the cell apart along a and
  // a third along b, each off its place by less than the precision, give a sixth of the cell exactly.
  std::vector<Atom> sixth;
  for (const double3& position : {double3(0.0, 0.0, 0.5), double3(0.5004, 0.0, 0.5), double3(0.0, 0.3331, 0.5),
                                  double3(0.5, 0.3336, 0.5), double3(0.0003, 0.6667, 0.5), double3(0.5, 0.6664, 0.5)})
  {
    sixth.push_back(Atom{position, 1uz, 1.0});
  }
  const double3x3 divided = SKSymmetryCell::findSmallestPrimitiveCell(sixth, sixth, layerCell, false, 0.05);
  ASSERT_TRUE(isFiniteCell(divided));
  EXPECT_NEAR(volumeOf(divided), 1000.0 / 6.0, 1.0e-9);
}

// The searches over the sites take the bins within their radius, and the number of those was converted to an
// integer and added to as it came: with radii of 3e10 Angstrom in a cell of 10 it is 3e9 or more, which the
// integer does not hold. What came of that was left to the machine: a negative number, with which the walk over
// the bins took no step and a sphere full of sites was certified as empty, or (as built for this machine) a walk
// through 2^32 bins along each axis, with which the diagram was never returned. Such a diagram cannot be made, a
// search having 3e9 images of every site along each axis to go through; it is refused.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, radii_whose_searches_take_in_more_bins_than_an_integer_counts_are_refused)
{
  const std::vector<double3> sites{double3(0.1, 0.2, 0.3), double3(0.6, 0.7, 0.8), double3(0.3, 0.8, 0.5),
                                   double3(0.8, 0.3, 0.1)};
  const std::vector<double> radii(sites.size(), 3.0e10);
  for (const SKApolloniusRegion region : {SKApolloniusRegion::FreeSpace, SKApolloniusRegion::EntireSpace})
  {
    EXPECT_THROW(SKApolloniusDiagram::create(layerCell, sites, radii, 1, region), std::invalid_argument);
  }

  // and radii the searches can be made with are taken as before
  const SKApolloniusDiagram diagram = SKApolloniusDiagram::create(layerCell, sites, std::vector<double>(4, 1.5));
  EXPECT_GT(diagram.largestEmptySphereRadius(), 0.0);
  EXPECT_FALSE(diagram.verification.solidThroughout);
}

// A sphere has no negative radius. The radical diagram took its square, a sphere of the absolute value, and the
// diagram of the spheres read it both ways: squared for the radical planes and for whether any space is free,
// signed for the tangent spheres and the clearances.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, a_negative_radius_is_refused_by_both_diagrams)
{
  const std::vector<double3> sites{double3(0.1, 0.2, 0.3), double3(0.6, 0.7, 0.8)};

  EXPECT_THROW(SKVoronoi(layerCell, sites, {1.0, -1.0}), std::runtime_error);
  EXPECT_THROW(SKVoronoi(layerCell, sites, {-1.0e-9, 1.0}), std::runtime_error);
  EXPECT_THROW(SKApolloniusDiagram::create(layerCell, sites, {1.0, -1.0}), std::invalid_argument);
  EXPECT_THROW(SKApolloniusDiagram::create(layerCell, sites, {-1.0e-9, 1.0}), std::invalid_argument);
  EXPECT_THROW(SKApolloniusDiagram::create(layerCell, {double3(0.5, 0.5, 0.5)}, {-100.0}), std::invalid_argument);

  // a radius of nought, of either sign, is a point, and is taken as before
  EXPECT_NO_THROW(SKVoronoi(layerCell, sites, {0.0, -0.0}));
  const SKApolloniusDiagram points = SKApolloniusDiagram::create(layerCell, sites, {0.0, -0.0});
  EXPECT_GT(points.largestEmptySphereRadius(), 0.0);
  SKVoronoi voronoi(layerCell, sites, {1.0, 1.2});
  EXPECT_NEAR(voronoi.computeCell(0).volume + voronoi.computeCell(1).volume, 1000.0, 1.0e-9);
}

// The cell of a site was computed without a look at its index: one past the sites read beyond the positions.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, the_voronoi_cell_of_a_site_that_is_not_there_is_refused)
{
  const std::vector<double3> sites{double3(0.1, 0.2, 0.3), double3(0.6, 0.7, 0.8)};
  const SKVoronoi voronoi(layerCell, sites);

  const auto refusal = [&](std::size_t siteIndex) -> std::string
  {
    try
    {
      static_cast<void>(voronoi.computeCell(siteIndex));
    }
    catch (const std::runtime_error& error)
    {
      return error.what();
    }
    return {};
  };
  ASSERT_EQ(refusal(sites.size()), "SKVoronoi: the cell of site 2 was asked of 2 sites");
  EXPECT_FALSE(refusal(std::numeric_limits<std::size_t>::max()).empty());

  // the sites there are have their cells as before
  EXPECT_NEAR(voronoi.computeCell(0).volume + voronoi.computeCell(1).volume, 1000.0, 1.0e-9);
}

// A vertex counts as on a plane within a tolerance, which was at least 1e-10 Angstrom squared for the product of the
// vertex with the vector to the neighbour: as a distance more than the width of the cell between two sites that are
// less than 1e-5 Angstrom apart. That cell was taken for the one of a hidden site, without faces or volume.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, the_voronoi_cells_of_sites_close_together_fill_the_cell)
{
  const auto sumOfVolumes = [](const SKVoronoi& voronoi, std::size_t facesAtLeast)
  {
    double sum = 0.0;
    for (const SKVoronoiCell& cell : voronoi.computeAllCells())
    {
      EXPECT_GE(cell.faces.size(), facesAtLeast);
      EXPECT_GT(cell.volume, 0.0);
      sum += cell.volume;
    }
    return sum;
  };
  for (const double distance : {1.0e-3, 1.0e-5, 1.0e-6, 1.0e-7})
  {
    const double d = distance / 10.0;
    const std::vector<double3> sites{double3(0.5, 0.5, 0.5), double3(0.5 + d, 0.5, 0.5), double3(0.5 - d, 0.5, 0.5)};
    const SKVoronoi voronoi(layerCell, sites);
    EXPECT_NEAR(sumOfVolumes(voronoi, 6), 1000.0, 1.0e-9) << distance;
    // the one in the middle is a slab as thick as the sites are apart
    EXPECT_NEAR(voronoi.computeCell(0).volume / (100.0 * distance), 1.0, 1.0e-6) << distance;
  }

  // a cell that is itself that thin
  const double3x3 plate(9.0e-6, 4.0e-4, 4.0e-4);
  EXPECT_NEAR(sumOfVolumes(SKVoronoi(plate, {double3(0.1, 0.2, 0.3)}), 6) / plate.determinant(), 1.0, 1.0e-9);

  // and one that is so much longer than it is thin that the shells of its neighbours cannot be counted is refused
  EXPECT_THROW(SKVoronoi(double3x3(9.0e-6, 9.0e-6, 1.0e5), {double3(0.1, 0.2, 0.3)}), std::runtime_error);
}

// The number of replicas that hold a cut-off was the bare conversion of twice the cut-off over the width of the
// cell: none for a cut-off of nought, a negative number for one below it, and the conversion of an infinity or of
// a NaN for a cell without a width.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, the_replicas_for_a_cut_off_are_at_least_the_cell_itself)
{
  SKCell cell(layerCell);
  const auto replicas = [](SKCell& of, double cutoff) -> std::array<int, 3>
  {
    const int3 counts = of.numberOfReplicas(cutoff);
    return {counts.x, counts.y, counts.z};
  };
  const std::array<int, 3> one{1, 1, 1};

  EXPECT_EQ(replicas(cell, 0.0), one);
  EXPECT_EQ(replicas(cell, -5.0), one);
  EXPECT_EQ(replicas(cell, notANumber), one);
  EXPECT_EQ(replicas(cell, infinite), one);
  // a number of replicas beyond what an int counts is the largest it does
  const int most = std::numeric_limits<int>::max();
  EXPECT_EQ(replicas(cell, 1.0e12), (std::array<int, 3>{most, most, most}));

  // a cell without volume has no width along any axis
  SKCell flat(double3x3(double3(10.0, 0.0, 0.0), double3(0.0, 10.0, 0.0), double3(10.0, 10.0, 0.0)));
  EXPECT_EQ(replicas(flat, 12.0), one);
  EXPECT_EQ(replicas(flat, 0.0), one);

  // and the cut-offs that had a number keep it
  EXPECT_EQ(replicas(cell, 4.0), one);
  EXPECT_EQ(replicas(cell, 5.01), (std::array<int, 3>{2, 2, 2}));
  EXPECT_EQ(replicas(cell, 12.0), (std::array<int, 3>{3, 3, 3}));
  SKCell slab(double3x3(double3(10.0, 0.0, 0.0), double3(0.0, 4.0, 0.0), double3(0.0, 0.0, 30.0)));
  EXPECT_EQ(replicas(slab, 12.0), (std::array<int, 3>{3, 6, 1}));
}

// An anode is a number, and one that is none of the five of the table read beyond the wavelengths and beyond the
// row of the corrections (the first of the next element's, for one past the last).
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, an_anode_outside_the_table_has_no_wavelengths_and_no_correction)
{
  using Anode = SKScatteringFactors::Anode;
  for (const std::size_t outside : {5uz, 6uz})
  {
    EXPECT_THROW(static_cast<void>(SKScatteringFactors::wavelengths(static_cast<Anode>(outside))),
                 std::invalid_argument);
    const std::complex<double> correction = SKScatteringFactors::anomalous(14, static_cast<Anode>(outside));
    EXPECT_EQ(correction.real(), 0.0);
    EXPECT_EQ(correction.imag(), 0.0);
  }
  // (not asked where the nearer ones were read: far outside is outside the memory of the program)
  if (HasFailure()) return;
  const Anode farOutside = static_cast<Anode>(std::numeric_limits<std::size_t>::max());
  EXPECT_THROW(static_cast<void>(SKScatteringFactors::wavelengths(farOutside)), std::invalid_argument);
  EXPECT_EQ(SKScatteringFactors::anomalous(14, farOutside).real(), 0.0);
  EXPECT_EQ(SKScatteringFactors::anomalous(14, farOutside).imag(), 0.0);

  // the anodes of the table are read as before
  EXPECT_NEAR(SKScatteringFactors::wavelengths(Anode::Silver).mean, 0.5608, 1.0e-12);
  EXPECT_NE(SKScatteringFactors::anomalous(14, Anode::Silver).real(), 0.0);
}

// Coordinates near the end of the range of a double are numbers like others, whole ones: they have no fraction. Whether
// a position has a bin was asked of the sum of its three magnitudes, which can be beyond the range where they are not,
// and the difference of two coordinates on either side of the cell can be as well: the distance was then not a number,
// and compared as a match.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, coordinates_at_the_end_of_the_range_are_taken_by_their_fraction)
{
  // the identity, for a sum of 2e308
  const std::vector<Atom> sum{Atom{double3(1.0e308, 1.0e308, 0.3), 1uz, 1.0}};
  EXPECT_TRUE(SKSymmetryCell::testTranslationalSymmetry(double3(0.0, 0.0, 0.0), sum, cubic, false, 1.0e-2));
  EXPECT_FALSE(SKSymmetryCell::testTranslationalSymmetry(double3(0.0, 0.0, 0.5), sum, cubic, false, 1.0e-2));

  // the inversion, whose image of the first coordinate is 2.4e308 away: (0, 0.8, 0.7) for an atom at (0, 0.2, 0.3)
  const std::vector<Atom> far{Atom{double3(1.2e308, 0.2, 0.3), 1uz, 1.0}};
  const SKRotationMatrix inversion(int3(-1, 0, 0), int3(0, -1, 0), int3(0, 0, -1));
  EXPECT_FALSE(SKSymmetryCell::testSymmetry(double3(0.0, 0.0, 0.0), inversion, far, cubic, false, 1.0e-2));
  EXPECT_TRUE(SKSymmetryCell::testSymmetry(double3(0.0, 0.4, 0.6), inversion, far, cubic, false, 1.0e-2));
  const std::optional<double3> refined =
      SKSymmetryCell::refinedTranslation(double3(0.0, 0.401, 0.6), inversion, far, cubic, false, 1.0e-2);
  ASSERT_TRUE(refined.has_value());
  EXPECT_NEAR((*refined - double3(0.0, 0.4, 0.6)).length(), 0.0, 1.0e-12);
}

// A position far from the cell is the same point of the crystal as the one within it, and is moved as that one. The
// image of an atom was made of the coordinate as it was given, and rounded to the digits that has after the point: a
// translation of 0.1 was lost at 2^50 and every translation from 2^53 on, so that the atom was its own image under
// any of them. It was also the match of the images of other atoms in its bin, half a cell away.
TEST(SYMMETRY_CELL_AND_DIAGRAM_FIXES, an_atom_far_from_the_cell_is_moved_as_the_one_within_it)
{
  const double3 tenth(0.1, 0.0, 0.0);
  const double3 third(0.3, 0.0, 0.0);
  for (const double x : {0.0, 1.0e6, 0x1p+50, 0x1p+52, 0x1p+53, 1.2e308, -0x1p+50, -1.2e308})
  {
    SCOPED_TRACE(x);
    const std::vector<Atom> one{Atom{double3(x, 0.2, 0.3), 1uz, 1.0}};
    EXPECT_TRUE(SKSymmetryCell::testTranslationalSymmetry(double3(0.0, 0.0, 0.0), one, cubic, false, 1.0e-2));
    EXPECT_FALSE(SKSymmetryCell::testTranslationalSymmetry(tenth, one, cubic, false, 1.0e-2));
    EXPECT_FALSE(SKSymmetryCell::testTranslationalSymmetry(third, one, cubic, false, 1.0e-2));
    EXPECT_FALSE(SKSymmetryCell::testSymmetry(third, SKRotationMatrix::identity, one, cubic, false, 1.0e-2));
    EXPECT_FALSE(
        SKSymmetryCell::refinedTranslation(third, SKRotationMatrix::identity, one, cubic, false, 1.0e-2).has_value());

    const std::vector<Atom> two{Atom{double3(x, 0.2, 0.3), 1uz, 1.0}, Atom{double3(0.2, 0.2, 0.3), 1uz, 1.0}};
    EXPECT_FALSE(SKSymmetryCell::testTranslationalSymmetry(third, two, cubic, false, 1.0e-2));

    // half a cell from its copy, which is a symmetry of the two
    const std::vector<Atom> pair{Atom{double3(x, 0.2, 0.3), 1uz, 1.0}, Atom{double3(0.5, 0.2, 0.3), 1uz, 1.0}};
    EXPECT_TRUE(
        SKSymmetryCell::testTranslationalSymmetry(double3(0.5, 0.0, 0.0), pair, cubic, false, 1.0e-2));
    EXPECT_NEAR(std::fabs(SKSymmetryCell::findSmallestPrimitiveCell(pair, pair, cubic, false, 1.0e-2).determinant()),
                0.5 * std::fabs(cubic.determinant()), 1.0e-6 * std::fabs(cubic.determinant()));
    EXPECT_EQ(SKSymmetryCell::primitiveTranslationVectors(cubic, pair, pair, SKRotationMatrix::identity, false, 1.0e-2)
                  .size(),
              2uz);

    EXPECT_TRUE(SKSymmetryCell::isOverlap(double3(x, 0.2, 0.3), double3(0.0, 0.2, 0.3), cubic, 1.0e-2));
    EXPECT_TRUE(SKSymmetryCell::isOverlap(double3(x, 0.2, 0.3), double3(-x, 0.2, 0.3), cubic, 1.0e-2));
    EXPECT_FALSE(SKSymmetryCell::isOverlap(double3(x, 0.2, 0.3), double3(0.3, 0.2, 0.3), cubic, 1.0e-2));

    // the translation can be the one that is far
    const std::vector<Atom> near{Atom{double3(0.2, 0.2, 0.3), 1uz, 1.0}};
    EXPECT_TRUE(SKSymmetryCell::testTranslationalSymmetry(double3(x, 0.0, 0.0), near, cubic, false, 1.0e-2));

    // and two coordinates that are added, by a rotation and by the change to the primitive cell of a body-centred one
    const std::vector<Atom> centred{Atom{double3(x, x, x), 1uz, 1.0}, Atom{double3(0.5, 0.5, 0.5), 1uz, 1.0}};
    const SKRotationMatrix shear(int3(1, 0, 0), int3(1, 1, 0), int3(0, 0, 1));
    EXPECT_TRUE(SKSymmetryCell::testSymmetry(double3(0.0, 0.0, 0.0), shear, {centred[0]}, cubic, false, 1.0e-2));
    const double h = 0.5 * cubic[0].x;
    const double3x3 primitive(double3(-h, h, h), double3(h, -h, h), double3(h, h, -h));
    EXPECT_EQ(SKSymmetryCell::trim(centred, cubic, primitive, false, 1.0e-2).size(), 1uz);
  }
}
