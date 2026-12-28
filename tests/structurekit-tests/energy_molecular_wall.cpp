#include <gtest/gtest.h>

import std;

import uint3;
import double3;
import unit_cell;
import crystal;
import units;
import opencl;
import pair_interactions;
import energy_shared_linear_probe;
import energy_shared_electrostatic_potential_grid;
import energy_molecular_energy_grid;
import energy_opencl_molecular_energy_grid;

// Which atom a point of the molecular grid is given to: the one that pulls hardest where the framework holds the
// molecule on balance, and the nearest where it pushes it away. Whether it holds it is a question about the whole
// energy. The Ewald sum is split in a near half, walked atom by atom, and a far half that belongs to no atom; where
// the split is put is arbitrary, so the balance may not be struck on the near half alone.

namespace
{

constexpr double edge = 30.0;
const uint3 gridSize{30, 30, 30};
constexpr double alpha = 0.25;
constexpr double probeCharge = 1.0;

// A dispersion cutoff well short of the electrostatic one, so that the point below feels the charges only.
PairInteractions shortDispersionLongCoulomb()
{
  PairInteractions interactions;
  interactions.numberOfTypes = 2;
  interactions.names = {"O", "Q"};
  interactions.charges = {0.0, probeCharge};
  interactions.parameters = {PairParameters{3.0, 100.0, 0.0}, PairParameters{3.0, 100.0, 0.0},
                             PairParameters{3.0, 100.0, 0.0}, PairParameters{3.0, 100.0, 0.0}};
  interactions.cutOffVDW = 4.0;
  interactions.cutOffCoulomb = 12.0;
  return interactions;
}

// Two charged atoms on the x axis: an attracting one on the origin, a repelling one halfway across the cell.
Crystal twoChargedAtoms()
{
  Crystal framework;
  framework.name = "two charges";
  framework.unitCell = UnitCell(edge, edge, edge);
  framework.mass = 2.0;
  framework.atoms.push_back(CrystalAtom{double3(0.0, 0.0, 0.0), -1.0, 0});
  framework.fractionalPositions.push_back(double3(0.0, 0.0, 0.0));
  framework.atoms.push_back(CrystalAtom{double3(0.5 * edge, 0.0, 0.0), 0.4, 0});
  framework.fractionalPositions.push_back(double3(0.5, 0.0, 0.0));
  return framework;
}

LinearProbe chargedSite()
{
  LinearProbe probe;
  probe.name = "Q";
  probe.headTailSymmetric = true;
  probe.sites.push_back(LinearProbe::Site{1, 0.0, probeCharge, "Q"});
  return probe;
}

// A far half that is the same everywhere, in energy per unit of charge.
ElectrostaticPotentialGrid uniformFarHalf(const Crystal &framework, double value)
{
  ElectrostaticPotentialGrid potential;
  potential.gridSize = gridSize;
  potential.unitCell = framework.unitCell;
  potential.alpha = alpha;
  potential.cutOff = 12.0;
  potential.smoothPotential.assign(static_cast<std::size_t>(gridSize.x) * gridSize.y * gridSize.z,
                                   static_cast<float>(value));
  return potential;
}

// The grid point 8 Å along x: 8 Å from the attracting atom and 7 Å from the repelling one. With the split put at
// this alpha the near half of the repulsion outweighs that of the attraction there,
//   -erfc(2) / 8 + 0.4 erfc(1.75) / 7 = +1.8e-4 [1/Å],
// though the attracting atom is the one that pulls.
constexpr std::size_t probeVoxel = 8;
double nearHalfOfTheSum()
{
  return Units::CoulombicConversionFactor * probeCharge *
         (-1.0 * std::erfc(alpha * 8.0) / 8.0 + 0.4 * std::erfc(alpha * 7.0) / 7.0);
}

}  // namespace


TEST(energy_molecular_wall, the_far_half_of_the_ewald_sum_counts_in_whether_the_framework_holds_the_point)
{
  PairInteractions interactions = shortDispersionLongCoulomb();
  Crystal framework = twoChargedAtoms();
  LinearProbe probe = chargedSite();
  const double nearHalf = nearHalfOfTheSum();
  ASSERT_GT(nearHalf, 0.0);

  // With no far half the framework pushes the molecule away at this point, which is then the nearest atom's.
  ElectrostaticPotentialGrid none = uniformFarHalf(framework, 0.0);
  std::vector<std::int32_t> pushed =
      MolecularEnergyGridCPU::strongestAtoms(interactions, framework, probe, gridSize, 1, 300.0, &none);
  ASSERT_EQ(pushed.size(), static_cast<std::size_t>(gridSize.x) * gridSize.y * gridSize.z);
  EXPECT_EQ(pushed[probeVoxel], 1);

  // A far half that outweighs the near one: the molecule is held, and the point is the pulling atom's.
  ElectrostaticPotentialGrid binding = uniformFarHalf(framework, -3.0 * nearHalf / probeCharge);
  std::vector<std::int32_t> held =
      MolecularEnergyGridCPU::strongestAtoms(interactions, framework, probe, gridSize, 1, 300.0, &binding);
  EXPECT_EQ(held[probeVoxel], 0);
}

TEST(energy_molecular_wall, the_device_strikes_the_same_balance)
{
  OpenCL::initialize();
  if (!OpenCL::clContext.has_value()) GTEST_SKIP() << "no OpenCL device";

  PairInteractions interactions = shortDispersionLongCoulomb();
  Crystal framework = twoChargedAtoms();
  LinearProbe probe = chargedSite();

  ElectrostaticPotentialGrid none = uniformFarHalf(framework, 0.0);
  std::vector<std::int32_t> pushed =
      MolecularEnergyGridOpenCL::strongestAtoms(interactions, framework, probe, gridSize, 1, 300.0, &none);
  ASSERT_EQ(pushed.size(), static_cast<std::size_t>(gridSize.x) * gridSize.y * gridSize.z);
  EXPECT_EQ(pushed[probeVoxel], 1);

  ElectrostaticPotentialGrid binding = uniformFarHalf(framework, -3.0 * nearHalfOfTheSum() / probeCharge);
  std::vector<std::int32_t> held =
      MolecularEnergyGridOpenCL::strongestAtoms(interactions, framework, probe, gridSize, 1, 300.0, &binding);
  EXPECT_EQ(held[probeVoxel], 0);
}
