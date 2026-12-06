#include <gtest/gtest.h>

import std;
import atom;
import component;
import double3;
import forcefield;
import framework;
import int3;
import running_energy;
import system;

namespace
{
double3 centroid(std::span<const Atom> moleculeAtoms) noexcept
{
  double3 center(0.0);

  for (const Atom& atom : moleculeAtoms)
  {
    center += atom.position;
  }

  return center / static_cast<double>(moleculeAtoms.size());
}

void translateAndRotateMolecule(std::span<Atom> moleculeAtoms, const double3& displacement,
                                const double3& rotationVector) noexcept
{
  const double3 center = centroid(moleculeAtoms);
  const double theta = rotationVector.length();

  if (theta < 1e-14)
  {
    for (Atom& atom : moleculeAtoms)
    {
      atom.position += displacement;
    }
    return;
  }

  const double3 axis = rotationVector / theta;

  for (Atom& atom : moleculeAtoms)
  {
    const double3 relative = atom.position - center;
    atom.position = center + axis.rotateAroundAxis(relative, theta) + displacement;
  }
}

}  // namespace

TEST(MBX, TwoComponentEnergyAndExchange)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, true, true);
  std::vector<Component> components;
  for (std::size_t i = 0; i < 2; ++i)
  {
    Component co2 = Component::makeCO2(ff, i, true);
    co2.name = "co2";
    std::swap(co2.definedAtoms[0], co2.definedAtoms[1]);
    components.push_back(co2);
  }
  System system(ff, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(ff, int3(2, 2, 2)), components, {}, {1, 1},
                5);
  system.configureMBX(MBX_SETTINGS_FILE);
  for (std::size_t c = 0; c < 2; ++c)
  {
    auto atoms = system.spanOfMolecule(c, 0);
    const double y = c == 0 ? 6.97475 : 2.97475;
    atoms[0].position = double3(10.011, y, 0.0);
    atoms[1].position = double3(10.011, y, 1.149);
    atoms[2].position = double3(10.011, y, -1.149);
  }

  system.runningEnergies = system.computeTotalEnergies();
  // Reference from the original RASPA–MBX two-CO2 MFI fixture, in RASPA internal units.
  EXPECT_NEAR(444.5797675540443, system.runningEnergies.mbxEnergy, 1e-6);
  auto molecule = system.spanOfMolecule(1, 0);
  EXPECT_NEAR(0.0, system.mbxTrialDifference(1, 0, molecule, {}).mbxEnergy, 1e-6);
  std::vector<Atom> copy(molecule.begin(), molecule.end());
  const auto deletion = system.mbxTrialDifference(1, 0, {}, {});
  const RunningEnergy old = system.runningEnergies;
  system.deleteMolecule(1, 0, molecule);
  system.runningEnergies = system.computeTotalEnergies();
  EXPECT_NEAR(system.runningEnergies.mbxEnergy - old.mbxEnergy, deletion.mbxEnergy, 1e-6);
  EXPECT_NEAR(system.runningEnergies.tail - old.tail, deletion.tail, 1e-8);
  EXPECT_NE(0.0, deletion.tail);
  const auto insertion = system.mbxTrialDifference(1, {}, copy, {});
  EXPECT_NEAR(-deletion.mbxEnergy, insertion.mbxEnergy, 1e-6);
  EXPECT_NEAR(-deletion.tail, insertion.tail, 1e-8);
}


// Forward and reverse ratios must be determined by the configurations, including after a bad
// accumulated energy has been restored. Compare the two native rigid moves with the direct fixture.
TEST(MBX, RigidMovesUseCurrentCoordinatesWhenRunningEnergyIsStale)
{
  ForceField ff = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component co2 = Component::makeCO2(ff, 0, true);
  co2.name = "co2";
  std::swap(co2.definedAtoms[0], co2.definedAtoms[1]);
  System system(ff, std::nullopt, false, 300.0, 1e4, 1.0, Framework::makeMFI(ff, int3(2, 2, 2)),
                {co2}, {}, {2}, 5);
  system.configureMBX(MBX_SETTINGS_FILE);
  auto atoms = system.spanOfMoleculeAtoms();
  for (std::size_t i = 0; i < 2; ++i)
  {
    const double y = i == 0 ? 6.97475 : 2.97475;
    atoms[3*i].position = {10.011, y, 0.0};
    atoms[3*i+1].position = {10.011, y, 1.149};
    atoms[3*i+2].position = {10.011, y, -1.149};
  }
  std::vector<Atom> trial(atoms.begin(), atoms.end());
  auto next = std::span<Atom>(trial);
  translateAndRotateMolecule(atoms.first(3), {0.010, -0.015, 0.020}, {0.004, -0.003, 0.002});
  translateAndRotateMolecule(atoms.last(3), {-0.012, 0.008, -0.010}, {-0.002, 0.005, -0.004});
  translateAndRotateMolecule(next.first(3), {0.035, -0.006, 0.016}, {0.011, -0.007, 0.006});
  translateAndRotateMolecule(next.last(3), {-0.025, 0.021, -0.018}, {-0.006, 0.009, -0.005});
  const double oldMBX = system.mbxEnergy();
  EXPECT_NEAR(oldMBX, 444.1757421121683, 1e-6);
  system.runningEnergies.mbxEnergy = oldMBX + 10000.0;
  RunningEnergy external;
  external.externalFieldVDW = 2.5;
  external.externalFieldCharge = -0.75;
  const auto first = system.mbxTrialDifference(0, 0, next.first(3), external);
  EXPECT_DOUBLE_EQ(first.externalFieldVDW, external.externalFieldVDW);
  EXPECT_DOUBLE_EQ(first.externalFieldCharge, external.externalFieldCharge);
  EXPECT_NEAR(first.mbxEnergy, -3.20172544713563, 1e-6);
  std::ranges::copy(next.first(3), atoms.begin());
  const auto second = system.mbxTrialDifference(0, 1, next.last(3), {});
  EXPECT_NEAR(second.mbxEnergy, -5.412401968369863, 1e-6);
  std::ranges::copy(next.last(3), atoms.begin() + 3);
  const double newMBX = system.mbxEnergy();
  EXPECT_NEAR(newMBX, 435.5616147453709, 1e-6);
  EXPECT_NEAR(first.mbxEnergy + second.mbxEnergy, newMBX - oldMBX, 1e-6);
}
