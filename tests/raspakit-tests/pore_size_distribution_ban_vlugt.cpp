#include <gtest/gtest.h>

import std;

import int3;
import uint3;
import double3;
import double2;
import double4;
import atom;
import forcefield;
import vdwparameters;
import framework;
import double3x3;
import simulationbox;
import pore_size_distribution_ban_vlugt;
import opencl;

// The pore size of Ban and Vlugt at a grid point is the radius of the largest sphere that holds the point
// and no framework atom, the atoms being hard spheres of half their Lennard-Jones size. The sphere is grown
// from every grid point out to its nearest atom and laid over every grid point within it, wrapping round the
// cell as the structure does. The same thing, done in double on the host over the same grid points, is the
// reference.

namespace
{

constexpr double edge = 10.0;
const uint3 gridSize{10, 10, 10};

bool noDevice()
{
  OpenCL::initialize();
  return !OpenCL::clContext.has_value();
}

// One oxygen near a corner of a cubic cell, off every mirror plane of the cell: an atom on a corner would
// let every sphere that has to wrap round the cell be matched by its mirror image that does not, and the
// wrapping would go untested.
const double3 atomFractional(0.15, 0.1, 0.05);

Framework oneAtom(const ForceField &forceField)
{
  std::size_t typeO = forceField.findPseudoAtom("O").value();
  std::vector<Atom> atoms{Atom(atomFractional, 0.0, 1.0, 0, static_cast<std::uint16_t>(typeO), 0, false, false)};
  return Framework(forceField, "one-oxygen", SimulationBox(edge, edge, edge), 1, atoms, int3(1, 1, 1));
}

double3 wrapped(double3 d)
{
  d.x -= std::rint(d.x);
  d.y -= std::rint(d.y);
  d.z -= std::rint(d.z);
  return d;
}

std::vector<double> reference(double atomRadius)
{
  const std::size_t n = static_cast<std::size_t>(gridSize.x) * gridSize.y * gridSize.z;
  std::vector<double3> points(n);
  std::vector<double> clearance(n);
  for (std::size_t k = 0; k < gridSize.z; ++k)
  {
    for (std::size_t j = 0; j < gridSize.y; ++j)
    {
      for (std::size_t i = 0; i < gridSize.x; ++i)
      {
        std::size_t v = (k * gridSize.y + j) * gridSize.x + i;
        points[v] = double3(static_cast<double>(i) / static_cast<double>(gridSize.x),
                            static_cast<double>(j) / static_cast<double>(gridSize.y),
                            static_cast<double>(k) / static_cast<double>(gridSize.z));
        clearance[v] = edge * wrapped(points[v] - atomFractional).length() - atomRadius;
      }
    }
  }

  std::vector<double> largest(n, 0.0);
  for (std::size_t centre = 0; centre < n; ++centre)
  {
    if (!(clearance[centre] > 0.0)) continue;
    for (std::size_t p = 0; p < n; ++p)
    {
      double distance = edge * wrapped(points[p] - points[centre]).length();
      if (distance <= clearance[centre]) largest[p] = std::max(largest[p], clearance[centre]);
    }
  }
  return largest;
}

}  // namespace


TEST(pore_size_distribution_ban_vlugt, the_largest_sphere_is_grown_from_the_atom_surface_and_wraps_round_the_cell)
{
  if (noDevice()) GTEST_SKIP() << "no OpenCL device";
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Framework framework = oneAtom(forceField);
  const double sigma = framework.atomUnitCellLennardJonesPotentialParameters(forceField)[0].y;
  ASSERT_GT(sigma, 0.0);

  BanVlugtPoreSizeDistribution psd(gridSize);
  psd.run(forceField, framework);
  std::filesystem::remove(framework.name + ".PSD_ban_vlugt.gpu.txt");

  std::vector<double> expected = reference(0.5 * sigma);
  ASSERT_EQ(psd.poreSizes.size(), expected.size());

  // The grid point across the cell from the atom holds a sphere wider than half the cell.
  const std::size_t farCorner = (5 * gridSize.y + 6) * gridSize.x + 6;
  EXPECT_GT(expected[farCorner], 0.5 * edge);
  for (std::size_t v = 0; v < expected.size(); ++v)
  {
    EXPECT_NEAR(static_cast<double>(psd.poreSizes[v]), expected[v], 1.0e-4 * std::max(1.0, expected[v]))
        << "voxel " << v;
  }
}


namespace
{

// A cell with nothing square about it: three lengths, two of the axes at sixty degrees and the third leaning,
// with an oxygen and a silicon in it, which are not the same size. Everything a rectangular cell lets pass is
// asked of it here: the grid step along an axis is not the cell vector over the count where the axes are not
// at right angles, an offset in grid points is not a distance until it has been through the cell matrix, and
// the copy of an atom nearest in fractions of the cell is not always the nearest.
constexpr double degrees = std::numbers::pi / 180.0;
const uint3 skewedGrid{9, 11, 8};

Framework twoAtomsInASkewedCell(const ForceField &forceField)
{
  std::size_t typeO = forceField.findPseudoAtom("O").value();
  std::size_t typeSi = forceField.findPseudoAtom("Si").value();
  std::vector<Atom> atoms{
      Atom(double3(0.15, 0.1, 0.05), 0.0, 1.0, 0, static_cast<std::uint16_t>(typeO), 0, false, false),
      Atom(double3(0.6, 0.45, 0.7), 0.0, 1.0, 0, static_cast<std::uint16_t>(typeSi), 0, false, false)};
  return Framework(forceField, "two-atoms-skewed",
                   SimulationBox(9.0, 11.0, 8.0, 80.0 * degrees, 75.0 * degrees, 60.0 * degrees), 1, atoms,
                   int3(1, 1, 1));
}

// The shortest of the copies of a fractional displacement, in Ångström, by trying every one for three cells
// around.
double shortest(const double3x3 &cell, const double3 &fractional)
{
  double best = std::numeric_limits<double>::max();
  for (int i = -3; i <= 3; ++i)
    for (int j = -3; j <= 3; ++j)
      for (int k = -3; k <= 3; ++k)
        best = std::min(best, (cell * (fractional + double3(i, j, k))).length());
  return best;
}

}  // namespace


TEST(pore_size_distribution_ban_vlugt, a_skewed_cell_is_measured_in_angstrom_and_not_in_grid_points)
{
  if (noDevice()) GTEST_SKIP() << "no OpenCL device";
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Framework framework = twoAtomsInASkewedCell(forceField);
  const double3x3 cell = framework.simulationBox.cell;
  const std::vector<double3> atoms = framework.fractionalAtomPositionsUnitCell();
  const std::vector<double2> parameters = framework.atomUnitCellLennardJonesPotentialParameters(forceField);
  ASSERT_EQ(atoms.size(), 2uz);
  ASSERT_NE(parameters[0].y, parameters[1].y) << "the two atoms have to differ in size";

  BanVlugtPoreSizeDistribution psd(skewedGrid);
  psd.run(forceField, framework);
  std::filesystem::remove(framework.name + ".PSD_ban_vlugt.gpu.txt");

  const std::size_t n = static_cast<std::size_t>(skewedGrid.x) * skewedGrid.y * skewedGrid.z;
  ASSERT_EQ(psd.poreSizes.size(), n);
  std::vector<double3> points(n);
  std::vector<double> clearance(n);
  for (std::size_t k = 0; k < skewedGrid.z; ++k)
    for (std::size_t j = 0; j < skewedGrid.y; ++j)
      for (std::size_t i = 0; i < skewedGrid.x; ++i)
      {
        const std::size_t v = (k * skewedGrid.y + j) * skewedGrid.x + i;
        points[v] = double3(static_cast<double>(i) / static_cast<double>(skewedGrid.x),
                            static_cast<double>(j) / static_cast<double>(skewedGrid.y),
                            static_cast<double>(k) / static_cast<double>(skewedGrid.z));
        clearance[v] = std::numeric_limits<double>::max();
        for (std::size_t atom = 0; atom < atoms.size(); ++atom)
        {
          clearance[v] = std::min(clearance[v], shortest(cell, points[v] - atoms[atom]) - 0.5 * parameters[atom].y);
        }
      }

  std::vector<double> expected(n, 0.0);
  for (std::size_t centre = 0; centre < n; ++centre)
  {
    if (!(clearance[centre] > 0.0)) continue;
    for (std::size_t p = 0; p < n; ++p)
    {
      if (shortest(cell, points[p] - points[centre]) <= clearance[centre])
        expected[p] = std::max(expected[p], clearance[centre]);
    }
  }

  for (std::size_t v = 0; v < n; ++v)
  {
    EXPECT_NEAR(static_cast<double>(psd.poreSizes[v]), expected[v], 1.0e-4 * std::max(1.0, expected[v]))
        << "voxel " << v;
  }
  EXPECT_GT(*std::ranges::max_element(expected), 3.0) << "the cell has to have room in it";
}

// A site without a van der Waals interaction has no size. It was kept as a sphere of radius zero: a point that no
// pore sphere may hold, at which every sphere was cut off. With such a site in the widest part of the cell the pore
// sizes are those of the one atom that has a size; and a framework of nothing but such sites, whose "pore sizes"
// were those of a set of points, is refused.
TEST(pore_size_distribution_ban_vlugt, a_site_without_a_van_der_waals_interaction_is_no_atom)
{
  if (noDevice()) GTEST_SKIP() << "no OpenCL device";
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const std::size_t typeO = forceField.findPseudoAtom("O").value();
  const std::size_t typeSi = forceField.findPseudoAtom("Si").value();
  forceField.data[typeSi * forceField.numberOfPseudoAtoms + typeSi].type = VDWParameters::Type::None;

  const Atom oxygen(atomFractional, 0.0, 1.0, 0, static_cast<std::uint16_t>(typeO), 0, false, false);
  const Atom dummy(double3(0.6, 0.55, 0.5), 0.0, 1.0, 0, static_cast<std::uint16_t>(typeSi), 0, false, false);
  Framework framework(forceField, "oxygen-and-dummy", SimulationBox(edge, edge, edge), 1, {oxygen, dummy},
                      int3(1, 1, 1));
  const double sigma = framework.atomUnitCellLennardJonesPotentialParameters(forceField)[0].y;
  ASSERT_GT(sigma, 0.0);

  BanVlugtPoreSizeDistribution psd(gridSize);
  psd.run(forceField, framework);
  std::filesystem::remove(framework.name + ".PSD_ban_vlugt.gpu.txt");

  const std::vector<double> expected = reference(0.5 * sigma);
  ASSERT_EQ(psd.poreSizes.size(), expected.size());
  for (std::size_t v = 0; v < expected.size(); ++v)
  {
    EXPECT_NEAR(static_cast<double>(psd.poreSizes[v]), expected[v], 1.0e-4 * std::max(1.0, expected[v]))
        << "voxel " << v;
  }

  Framework dummies(forceField, "dummy-alone", SimulationBox(edge, edge, edge), 1, {dummy}, int3(1, 1, 1));
  EXPECT_THROW(psd.run(forceField, dummies), std::runtime_error);
}

// Which sites are atoms is told by the pair as it was given. A site whose pair interacts but has no size (a
// Buckingham pair, which has no length to take for one, or A / r^12 on its own, whose derived strength and size are
// both nought) is refused wherever it stands: next to an atom that has a size the first was kept as a point that
// cut every sphere off, and the second was dropped as if it did not interact. A Lennard-Jones pair of a sigma of
// nought is zero at every distance whatever its epsilon, and is a dummy like a site of the type 'None'.
TEST(pore_size_distribution_ban_vlugt, a_site_that_interacts_has_a_size_or_is_refused)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const std::size_t typeO = forceField.findPseudoAtom("O").value();
  const std::size_t typeSi = forceField.findPseudoAtom("Si").value();
  VDWParameters &silicon = forceField.data[typeSi * forceField.numberOfPseudoAtoms + typeSi];
  const double sigma = forceField[typeO].sizeParameter();
  ASSERT_GT(sigma, 0.0);

  const Atom oxygen(atomFractional, 0.0, 1.0, 0, static_cast<std::uint16_t>(typeO), 0, false, false);
  const Atom other(double3(0.6, 0.55, 0.5), 0.0, 1.0, 0, static_cast<std::uint16_t>(typeSi), 0, false, false);
  const auto mixed = [&](const std::string &name)
  { return Framework(forceField, name, SimulationBox(edge, edge, edge), 1, {oxygen, other}, int3(1, 1, 1)); };
  BanVlugtPoreSizeDistribution psd(gridSize);
  const auto run = [&](const Framework &framework)
  {
    psd.run(forceField, framework);
    std::filesystem::remove(framework.name + ".PSD_ban_vlugt.gpu.txt");
  };

  // (the checks come before anything is done on a device: these hold without one)
  silicon.type = VDWParameters::Type::BuckingHam;
  silicon.parameters = double4(1.0e6, 3.0, 500.0, 0.0);
  EXPECT_THROW(run(mixed("oxygen-and-buckingham")), std::runtime_error);

  silicon.type = VDWParameters::Type::Potential12_6;
  silicon.parameters = double4(1.0e7, 0.0, 0.0, 0.0);
  ASSERT_EQ(silicon.sizeParameter(), 0.0);
  ASSERT_EQ(silicon.strengthParameter(), 0.0);
  EXPECT_THROW(run(mixed("oxygen-and-repulsion")), std::runtime_error);

  silicon.type = VDWParameters::Type::LennardJones;
  silicon.parameters = double4(50.0, -1.0, 0.0, 0.0);
  EXPECT_THROW(run(mixed("oxygen-and-negative-size")), std::runtime_error);

  // A / r^12 - B / r^6 with both terms has the size (A / B)^(1/6)
  silicon.type = VDWParameters::Type::Potential12_6;
  silicon.parameters = double4(4.0 * 50.0 * std::pow(3.0, 12), 4.0 * 50.0 * std::pow(3.0, 6), 0.0, 0.0);
  ASSERT_NEAR(silicon.sizeParameter(), 3.0, 1.0e-12);
  EXPECT_NO_THROW(run(mixed("oxygen-and-twelve-six")));

  // a sigma of nought: no interaction, whatever the epsilon; the pore sizes are those of the oxygen alone
  silicon.type = VDWParameters::Type::LennardJones;
  silicon.parameters = double4(50.0, 0.0, 0.0, 0.0);
  const Framework withDummy = mixed("oxygen-and-sizeless");
  EXPECT_NO_THROW(run(withDummy));
  if (noDevice()) return;
  const std::vector<double> expected = reference(0.5 * sigma);
  ASSERT_EQ(psd.poreSizes.size(), expected.size());
  for (std::size_t v = 0; v < expected.size(); ++v)
  {
    EXPECT_NEAR(static_cast<double>(psd.poreSizes[v]), expected[v], 1.0e-4 * std::max(1.0, expected[v]))
        << "voxel " << v;
  }
}
