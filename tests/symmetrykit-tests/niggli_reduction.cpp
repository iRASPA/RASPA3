#include <gtest/gtest.h>

import std;

import double3;
import double3x3;

import sksymmetrycell;
import finite_value;
import sktransformationmatrix;

namespace
{
constexpr double radiansToDegrees = 180.0 / std::numbers::pi;

// An integer, determinant +1 change of basis. Re-expressing a lattice through it yields a different (skewed)
// presentation of the *same* lattice, whose Niggli-reduced cell must therefore be identical.
double3x3 unimodularSkew()
{
  return double3x3(double3(1.0, 0.0, 0.0), double3(1.0, 1.0, 0.0), double3(0.0, 1.0, 1.0));
}

void expectReducedCell(SKSymmetryCell& input, double a, double b, double c, double alphaDegrees,
                       double betaDegrees, double gammaDegrees, double tolerance = 1.0e-6)
{
  auto result = input.computeReducedNiggliCellAndChangeOfBasisMatrix();
  ASSERT_TRUE(result.has_value());
  const SKSymmetryCell& reduced = result->first;

  EXPECT_NEAR(reduced.a(), a, tolerance);
  EXPECT_NEAR(reduced.b(), b, tolerance);
  EXPECT_NEAR(reduced.c(), c, tolerance);
  EXPECT_NEAR(reduced.alpha() * radiansToDegrees, alphaDegrees, tolerance);
  EXPECT_NEAR(reduced.beta() * radiansToDegrees, betaDegrees, tolerance);
  EXPECT_NEAR(reduced.gamma() * radiansToDegrees, gammaDegrees, tolerance);

  // The returned change-of-basis matrix must map the input lattice onto the reduced cell.
  double3x3 reducedLattice = input.unitCell() * result->second;
  SKSymmetryCell fromLattice = SKSymmetryCell::createFromUnitCell(reducedLattice);
  EXPECT_NEAR(fromLattice.a(), reduced.a(), tolerance);
  EXPECT_NEAR(fromLattice.b(), reduced.b(), tolerance);
  EXPECT_NEAR(fromLattice.c(), reduced.c(), tolerance);
  EXPECT_NEAR(fromLattice.alpha(), reduced.alpha(), tolerance);
  EXPECT_NEAR(fromLattice.beta(), reduced.beta(), tolerance);
  EXPECT_NEAR(fromLattice.gamma(), reduced.gamma(), tolerance);
}
}  // namespace

// A simple-cubic lattice presented through a skew unimodular basis must reduce back to the cube.
TEST(NiggliReduction, SkewedSimpleCubicReducesToCube)
{
  double3x3 cubic(double3(1.0, 0.0, 0.0), double3(0.0, 1.0, 0.0), double3(0.0, 0.0, 1.0));
  SKSymmetryCell skewed = SKSymmetryCell::createFromUnitCell(cubic * unimodularSkew());
  expectReducedCell(skewed, 1.0, 1.0, 1.0, 90.0, 90.0, 90.0);
}

// A face-centered-cubic lattice reduces to the rhombohedral cell with 60 degree angles and edge a/sqrt(2).
TEST(NiggliReduction, SkewedFccReducesToRhombohedral60)
{
  double3x3 fcc(double3(0.0, 0.5, 0.5), double3(0.5, 0.0, 0.5), double3(0.5, 0.5, 0.0));
  const double edge = std::sqrt(0.5);
  SKSymmetryCell skewed = SKSymmetryCell::createFromUnitCell(fcc * unimodularSkew());
  expectReducedCell(skewed, edge, edge, edge, 60.0, 60.0, 60.0);
}

// A body-centered-cubic lattice reduces to a rhombohedral cell with cos(angle) = -1/3 and edge sqrt(3)/2.
TEST(NiggliReduction, SkewedBccReducesToRhombohedral109)
{
  double3x3 bcc(double3(-0.5, 0.5, 0.5), double3(0.5, -0.5, 0.5), double3(0.5, 0.5, -0.5));
  const double edge = std::sqrt(3.0) / 2.0;
  const double angle = std::acos(-1.0 / 3.0) * radiansToDegrees;
  SKSymmetryCell skewed = SKSymmetryCell::createFromUnitCell(bcc * unimodularSkew());
  expectReducedCell(skewed, edge, edge, edge, angle, angle, angle);
}

// An already-reduced triclinic cell must be returned unchanged (idempotence).
TEST(NiggliReduction, AlreadyReducedIsIdempotent)
{
  SKSymmetryCell reducedInput(3.0, 4.0, 5.0, 80.0, 85.0, 88.0);
  expectReducedCell(reducedInput, 3.0, 4.0, 5.0, 80.0, 85.0, 88.0);
}

// The reduction must be scale invariant: scaling every lattice vector by a constant scales the reduced edge
// lengths by the same constant and leaves the reduced angles unchanged. This exercises the relative-tolerance
// behaviour that the fixed absolute epsilon would otherwise break for large or small cells.
TEST(NiggliReduction, IsScaleInvariant)
{
  double3x3 fcc(double3(0.0, 0.5, 0.5), double3(0.5, 0.0, 0.5), double3(0.5, 0.5, 0.0));
  double3x3 skewed = fcc * unimodularSkew();

  for (const double scale : {1.0e-3, 1.0, 1.0e3})
  {
    SKSymmetryCell cell = SKSymmetryCell::createFromUnitCell(scale * skewed);
    auto result = cell.computeReducedNiggliCellAndChangeOfBasisMatrix();
    ASSERT_TRUE(result.has_value()) << "scale " << scale;
    const SKSymmetryCell& reduced = result->first;

    EXPECT_NEAR(reduced.a(), scale * std::sqrt(0.5), 1.0e-9 * scale) << "scale " << scale;
    EXPECT_NEAR(reduced.b(), scale * std::sqrt(0.5), 1.0e-9 * scale) << "scale " << scale;
    EXPECT_NEAR(reduced.c(), scale * std::sqrt(0.5), 1.0e-9 * scale) << "scale " << scale;
    EXPECT_NEAR(reduced.alpha() * radiansToDegrees, 60.0, 1.0e-6) << "scale " << scale;
    EXPECT_NEAR(reduced.beta() * radiansToDegrees, 60.0, 1.0e-6) << "scale " << scale;
    EXPECT_NEAR(reduced.gamma() * radiansToDegrees, 60.0, 1.0e-6) << "scale " << scale;
  }
}

// Two unimodular-equivalent presentations of the same lattice must yield identical reduced cells.
TEST(NiggliReduction, InvariantUnderUnimodularBasisChange)
{
  double3x3 bcc(double3(-0.5, 0.5, 0.5), double3(0.5, -0.5, 0.5), double3(0.5, 0.5, -0.5));

  SKSymmetryCell primitive = SKSymmetryCell::createFromUnitCell(bcc);
  SKSymmetryCell skewed = SKSymmetryCell::createFromUnitCell(bcc * unimodularSkew());

  auto reducedPrimitive = primitive.computeReducedNiggliCellAndChangeOfBasisMatrix();
  auto reducedSkewed = skewed.computeReducedNiggliCellAndChangeOfBasisMatrix();
  ASSERT_TRUE(reducedPrimitive.has_value());
  ASSERT_TRUE(reducedSkewed.has_value());

  EXPECT_NEAR(reducedPrimitive->first.a(), reducedSkewed->first.a(), 1.0e-9);
  EXPECT_NEAR(reducedPrimitive->first.b(), reducedSkewed->first.b(), 1.0e-9);
  EXPECT_NEAR(reducedPrimitive->first.c(), reducedSkewed->first.c(), 1.0e-9);
  EXPECT_NEAR(reducedPrimitive->first.alpha(), reducedSkewed->first.alpha(), 1.0e-9);
  EXPECT_NEAR(reducedPrimitive->first.beta(), reducedSkewed->first.beta(), 1.0e-9);
  EXPECT_NEAR(reducedPrimitive->first.gamma(), reducedSkewed->first.gamma(), 1.0e-9);
}

// A basis of long vectors that span a small volume (a reciprocal cell of the band path can be one): the reduced
// cell that is returned is the cell of the basis that the returned matrix changes to. The comparisons were
// normalized by (A B C)^(1/3) of the basis handed in, far above V^(2/3) here, which shrank the reduced metric to the
// size of the tolerance, and the sign steps turned entries that count as zero negative without a change of basis.
TEST(NiggliReduction, SkewedBasisReturnsTheCellOfItsChangeOfBasis)
{
  const std::array<double3x3, 2> bases{
      double3x3(double3(154.58, 113.80, -12.64), double3(-340.42, -250.81, 27.68), double3(78.35, 57.75, -6.39)),
      double3x3(double3(154.582, 113.797, -12.642), double3(-340.424, -250.806, 27.683),
                double3(78.349, 57.752, -6.387))};
  for (const double3x3& basis : bases)
  {
    SKSymmetryCell cell = SKSymmetryCell::createFromUnitCell(basis);
    auto result = cell.computeReducedNiggliCellAndChangeOfBasisMatrix();
    ASSERT_TRUE(result.has_value());
    EXPECT_EQ(std::abs(result->second.determinant()), 1);

    const double3x3 reducedBasis = basis * double3x3(result->second.transformation);
    const SKSymmetryCell& reduced = result->first;
    // the cell lengths and angles of the basis handed in resolve its metric to about 1e-16 of its size (1e5), and
    // the reduction carries that error along
    const double tolerance = 1.0e-6;
    EXPECT_NEAR(reduced.a(), reducedBasis[0].length(), tolerance);
    EXPECT_NEAR(reduced.b(), reducedBasis[1].length(), tolerance);
    EXPECT_NEAR(reduced.c(), reducedBasis[2].length(), tolerance);
    EXPECT_NEAR(reduced.a() * reduced.b() * std::cos(reduced.gamma()), double3::dot(reducedBasis[0], reducedBasis[1]),
                tolerance);
    EXPECT_NEAR(reduced.a() * reduced.c() * std::cos(reduced.beta()), double3::dot(reducedBasis[0], reducedBasis[2]),
                tolerance);
    EXPECT_NEAR(reduced.b() * reduced.c() * std::cos(reduced.alpha()), double3::dot(reducedBasis[1], reducedBasis[2]),
                tolerance);
    // reduced: ordered, and no vector is shortened by adding or subtracting another
    EXPECT_LE(reducedBasis[0].length(), reducedBasis[1].length() + tolerance);
    EXPECT_LE(reducedBasis[1].length(), reducedBasis[2].length() + tolerance);
    EXPECT_LE(reducedBasis[2].length(), 10.0);
  }
}

TEST(NiggliReduction, FiniteLengthsSurviveOverflowOfTheSquaredVolume)
{
  SKSymmetryCell cell(3.e60, 2.e60, 1.e60, 90.0, 90.0, 90.0);
  const auto result = cell.computeReducedNiggliCellAndChangeOfBasisMatrix();
  ASSERT_TRUE(result);
  const auto& reduced = result->first;
  ASSERT_TRUE(isFiniteValue(reduced.a()) && isFiniteValue(reduced.b()) && isFiniteValue(reduced.c()));
  EXPECT_NEAR(reduced.a() / 1.e60, 1.0, 1.e-12);
  EXPECT_NEAR(reduced.b() / 1.e60, 2.0, 1.e-12);
  EXPECT_NEAR(reduced.c() / 1.e60, 3.0, 1.e-12);
}

// Cells far from cubic, whose smallest squared length is below the tolerance of the comparisons once the metric is
// divided by V^(2/3). The first went back and forth between two bases (a small positive entry was taken for the
// negative of that length and reduced with the wrong sign); in the second an entry cancelled to zero, and its
// sign of zero left the change of basis as it was while the metric was changed. Both gave up without a cell.
TEST(NiggliReduction, StronglyAnisotropicCellsAreReducedWithTheirChangeOfBasis)
{
  // The last three went round for ever with a tolerance of its own for each step (relative to B in step 5, to A in
  // steps 6 and 7, and the fixed one elsewhere): the first two between steps 5, 6 and 8, the third between steps 4
  // and 6, on an entry eta = +A below the fixed tolerance.
  std::vector<std::array<double, 6>> cells = {{0.01, 10.0, 1000.0, 90.0, 90.0, 95.0},
                                              {1.0, 10000.0, 10000.0, 50.0, 89.9, 89.9},
                                              {1.0, 100.0, 100.0, 60.00026, 90.27216, 89.97135},
                                              {0.01, 10.0, 10.0, 60.0002, 90.01, 89.97},
                                              {0.01, 100.0, 100.0, 100.0, 90.0028647890, 95.0}};
  // and plates and needles at large, with angles near the ties of the reduction and away from them
  std::uint64_t state = 0x9E3779B97F4A7C15ull;
  const auto uniform = [&state]()
  {
    state = state * 6364136223846793005ull + 1442695040888963407ull;
    return static_cast<double>(state >> 11) / static_cast<double>(1ull << 53);
  };
  for (std::size_t i = 0; i < 2000; ++i)
  {
    const double a = std::pow(10.0, -2.0 + 4.0 * uniform());
    const double b = std::pow(10.0, -2.0 + 4.0 * uniform());
    const double c = std::pow(10.0, -2.0 + 4.0 * uniform());
    const auto angle = [&](double centre)
    { return i % 2 == 0 ? centre + 0.6 * (uniform() - 0.5) : 60.0 + 60.0 * uniform(); };
    cells.push_back({a, b, c, angle(60.0), angle(90.0), angle(90.0)});
  }
  for (const std::array<double, 6>& parameters : cells)
  {
    SKSymmetryCell cell(parameters[0], parameters[1], parameters[2], parameters[3], parameters[4], parameters[5]);
    auto result = cell.computeReducedNiggliCellAndChangeOfBasisMatrix();
    ASSERT_TRUE(result.has_value()) << parameters[0] << " " << parameters[1] << " " << parameters[2];
    const SKSymmetryCell& reduced = result->first;

    // the reduced cell is the one the returned matrix makes of the input lattice
    const SKSymmetryCell fromLattice = SKSymmetryCell::createFromUnitCell(cell.unitCell() * result->second);
    EXPECT_NEAR(fromLattice.a(), reduced.a(), 1.0e-6 * reduced.a());
    EXPECT_NEAR(fromLattice.b(), reduced.b(), 1.0e-6 * reduced.b());
    EXPECT_NEAR(fromLattice.c(), reduced.c(), 1.0e-6 * reduced.c());
    EXPECT_NEAR(fromLattice.alpha(), reduced.alpha(), 1.0e-6);
    EXPECT_NEAR(fromLattice.beta(), reduced.beta(), 1.0e-6);
    EXPECT_NEAR(fromLattice.gamma(), reduced.gamma(), 1.0e-6);
    // and has the volume of the input
    EXPECT_NEAR(std::abs(fromLattice.unitCell().determinant()), std::abs(cell.unitCell().determinant()),
                1.0e-6 * std::abs(cell.unitCell().determinant()));
    EXPECT_LE(reduced.a(), reduced.b() * (1.0 + 1.0e-6));
    EXPECT_LE(reduced.b(), reduced.c() * (1.0 + 1.0e-6));
  }
}
