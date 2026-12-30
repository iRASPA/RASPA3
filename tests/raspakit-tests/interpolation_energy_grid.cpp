#include <gtest/gtest.h>

import std;

import uint3;
import int3;
import double3;
import atom;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import simulationbox;
import interactions_framework_molecule_grid;
import interpolation_energy_grid;
import forcefield_settings;
import archive;
import tricubic_derivative_factor;
import triquintic_derivative_factor;

namespace
{
// A smooth periodic test function of the fractional coordinate.
double periodicFunction(const double3& s)
{
  return std::cos(2.0 * std::numbers::pi * s.x) + 0.5 * std::sin(2.0 * std::numbers::pi * s.y) +
         0.25 * std::cos(4.0 * std::numbers::pi * s.z) + 0.1 * std::sin(2.0 * std::numbers::pi * (s.x + s.y + s.z));
}

// Tabulates the function on the polynomial (energy-only) grid, whose last plane duplicates the first one
// (numberOfGridPoints = numberOfCells + 1).
InterpolationEnergyGrid makePolynomialGrid(const SimulationBox& box, std::size_t cells)
{
  InterpolationEnergyGrid grid(box, double3(0.0, 0.0, 0.0), uint3(cells + 1, cells + 1, cells + 1),
                               ForceFieldSettings::InterpolationScheme::Polynomial);
  const std::size_t points = cells + 1;
  for (std::size_t k = 0; k < points; ++k)
  {
    for (std::size_t j = 0; j < points; ++j)
    {
      for (std::size_t i = 0; i < points; ++i)
      {
        const double3 s(static_cast<double>(i) / static_cast<double>(cells),
                        static_cast<double>(j) / static_cast<double>(cells),
                        static_cast<double>(k) / static_cast<double>(cells));
        grid.data[i + points * (j + points * k)] = periodicFunction(s);
      }
    }
  }
  return grid;
}
}  // namespace

// The stencil of the polynomial scheme reaches across the cell boundaries. The grid stores numberOfCells + 1
// planes per axis with the last plane a copy of the first (s = 0 and s = 1), so a periodic wrap of a stencil
// index must be modulo numberOfCells: wrapping modulo numberOfGridPoints shifts the stencil values by one
// plane on either side of the unit cell. Positions in the first and last cell must be interpolated as
// accurately as positions in the interior.
TEST(interpolation_energy_grid, polynomial_stencil_wraps_periodically)
{
  const SimulationBox box(10.0, 10.0, 10.0);
  const std::size_t cells = 24;
  const InterpolationEnergyGrid grid = makePolynomialGrid(box, cells);

  double maximumInteriorError = 0.0;
  for (double t : {0.37, 0.5, 0.63})
  {
    const double3 s(t, t + 0.05, t - 0.05);
    maximumInteriorError =
        std::max(maximumInteriorError, std::abs(grid.interpolate(box.cell * s) - periodicFunction(s)));
  }
  EXPECT_LT(maximumInteriorError, 1e-4);

  // the boundary cells on both sides, along every axis
  for (double edge : {0.003, 0.02, 0.98, 0.997})
  {
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      double3 s(0.43, 0.51, 0.58);
      s[axis] = edge;
      const double error = std::abs(grid.interpolate(box.cell * s) - periodicFunction(s));
      EXPECT_LT(error, 10.0 * maximumInteriorError + 1e-6) << "axis " << axis << " s = " << edge;
    }
  }

  // the two copies of the boundary plane interpolate to the same value
  const double3 sLow(0.0, 0.3, 0.7);
  const double3 sHigh(1.0 - 1e-12, 0.3, 0.7);
  EXPECT_NEAR(grid.interpolate(box.cell * sLow), grid.interpolate(box.cell * sHigh), 1e-8);
}

// A grid is at least two points along every axis, and no larger than can be held: asked before the values are
// allocated. The test came after the member that holds them was made, of a size that is the product of the three
// counts: of no size for a count of nought, and of whatever the product wraps round to for counts that are too
// large (the size that a count of -1 in the input used to be read as).
TEST(interpolation_energy_grid, the_size_of_a_grid_is_asked_before_its_values_are_allocated)
{
  const SimulationBox box(10.0, 10.0, 10.0);
  const double3 origin(0.0, 0.0, 0.0);
  const auto make = [&](uint3 points)
  { return InterpolationEnergyGrid(box, origin, points, ForceFieldSettings::InterpolationScheme::Tricubic); };
  EXPECT_THROW(make(uint3(0, 8, 8)), std::runtime_error);
  EXPECT_THROW(make(uint3(8, 1, 8)), std::runtime_error);
  const std::size_t largest = std::numeric_limits<std::size_t>::max();
  EXPECT_THROW(make(uint3(largest, 8, 8)), std::runtime_error);
  EXPECT_THROW(make(uint3(largest, largest, largest)), std::runtime_error);
  // (2^22 points along every axis: 2^66 of them, which wraps round to nought)
  EXPECT_THROW(make(uint3(1uz << 22, 1uz << 22, 1uz << 22)), std::runtime_error);
  // (2^32 by 2^32 by 2: 2^65, which wraps round to nought as well)
  EXPECT_THROW(make(uint3(1uz << 32, 1uz << 32, 2)), std::runtime_error);
  EXPECT_NO_THROW(make(uint3(2, 2, 2)));
  EXPECT_EQ(make(uint3(4, 5, 6)).data.size(),
            std::to_underlying(ForceFieldSettings::InterpolationScheme::Tricubic) * 4uz * 5uz * 6uz);
}

// The values of a derivative factor are written to an archive and read back: the two operators the class declares
// are defined, in its namespace.
TEST(interpolation_energy_grid, derivative_factors_are_archived)
{
  const std::filesystem::path path = std::filesystem::temp_directory_path() / "raspa3_derivative_factor_round_trip.bin";
  const Potentials::TricubicDerivativeFactor cubic(1.5, -2.5, 3.5, -4.5);
  const Potentials::TriquinticDerivativeFactor quintic(1.5, -2.5, 3.5, -4.5, 5.5, -6.5, 7.5);
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << cubic;
    archive << quintic;
  }
  Potentials::TricubicDerivativeFactor cubicRead(0.0, 0.0, 0.0, 0.0);
  Potentials::TriquinticDerivativeFactor quinticRead(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> cubicRead;
    archive >> quinticRead;
  }
  std::filesystem::remove(path);
  EXPECT_EQ(cubicRead.energy, 1.5);
  EXPECT_EQ(cubicRead.firstDerivativeFactor, -2.5);
  EXPECT_EQ(cubicRead.secondDerivativeFactor, 3.5);
  EXPECT_EQ(cubicRead.thirdDerivativeFactor, -4.5);
  EXPECT_EQ(quinticRead.energy, 1.5);
  EXPECT_EQ(quinticRead.fourthDerivativeFactor, 5.5);
  EXPECT_EQ(quinticRead.fifthDerivativeFactor, -6.5);
  EXPECT_EQ(quinticRead.sixthDerivativeFactor, 7.5);
}

// The grid of the real-space Ewald term holds the potential of a unit charge: it has a sign, and no reader tests it
// against the overlap criterion. The overlap mark of the van der Waals grids (twice the criterion, the higher
// derivatives zero) was put on it as well, wherever the potential exceeded the criterion: next to a cation of a high
// charge, and never next to an anion. Two ions of opposite charge half a cell apart: the potential at a vertex next
// to the cation is minus that at the same vertex next to the anion, in every slot, and it is the potential as
// computed.
TEST(interpolation_energy_grid, the_ewald_grid_keeps_the_potential_next_to_a_cation_of_a_high_charge)
{
  ForceField forceField(
      {PseudoAtom("Zr", true, 91.224, 4.0, 0.0, 40, false), PseudoAtom("X", true, 15.9994, -4.0, 0.0, 8, false)},
      {VDWParameters(30.0, 3.0), VDWParameters(30.0, 3.0)}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0,
      12.0, true, false, true);
  forceField.EwaldAlpha = 0.25;

  const SimulationBox box(8.0, 8.0, 8.0);
  const std::vector<Atom> ions{Atom(double3(0.0, 0.0, 0.0), 4.0, 1.0, 0, 0, 0, false, false),
                               Atom(double3(0.5, 0.5, 0.5), -4.0, 1.0, 0, 1, 0, false, false)};
  const Framework framework(forceField, "ions", box, 1, ions, int3(1, 1, 1));

  const int3 numberOfUnitCells = box.smallestNumberOfUnitCellsForMinimumImagesConvention(forceField.cutOffCoulomb);
  const std::vector<Atom> superCellAtoms = framework.makeSuperCell(numberOfUnitCells);
  const SimulationBox superCellBox = box.scaled(numberOfUnitCells);

  const std::size_t cells = 32;
  const std::size_t points = cells + 1;
  for (const ForceFieldSettings::InterpolationScheme scheme :
       {ForceFieldSettings::InterpolationScheme::Polynomial, ForceFieldSettings::InterpolationScheme::Tricubic,
        ForceFieldSettings::InterpolationScheme::Triquintic})
  {
    InterpolationEnergyGrid grid(box, double3(0.0, 0.0, 0.0), uint3(points, points, points), scheme);
    std::ostringstream stream;
    grid.makeFrameworkInterpolationGrid(stream, ForceFieldSettings::InterpolationGridType::EwaldReal, forceField,
                                        framework, forceField.cutOffCoulomb, 0);

    const std::size_t slots = std::to_underlying(scheme);
    const auto at = [&](std::size_t i, std::size_t j, std::size_t k, std::size_t slot)
    { return grid.data[slot + slots * (i + points * (j + points * k))]; };

    // the vertex one step along the diagonal from the cation, and the same one from the anion
    const double3 position = box.cell * double3(1.0 / cells, 1.0 / cells, 1.0 / cells);
    const double computed = Interactions::calculateEnergyAtPosition(
        ForceFieldSettings::InterpolationGridType::EwaldReal, forceField, superCellBox, position, 0, superCellAtoms);
    ASSERT_GT(computed, forceField.energyOverlapCriteria) << "the vertex must be one that was marked";

    EXPECT_NEAR(at(1, 1, 1, 0), computed, 1.0e-9 * computed) << "scheme of " << slots << " slots";
    double largestHigher = 0.0;
    for (std::size_t slot = 0; slot < slots; ++slot)
    {
      EXPECT_NEAR(at(1, 1, 1, slot), -at(cells / 2 + 1, cells / 2 + 1, cells / 2 + 1, slot), 1.0e-9 * computed)
          << "scheme of " << slots << " slots, slot " << slot;
      if (slot >= 4) largestHigher = std::max(largestHigher, std::abs(at(1, 1, 1, slot)));
    }
    if (slots > 4)
    {
      EXPECT_GT(largestHigher, 1.0) << "scheme of " << slots << " slots: the higher derivatives were zeroed";
    }
  }
}
