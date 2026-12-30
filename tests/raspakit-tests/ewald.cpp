#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import units;
import atom;
import atom_dynamics;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import json;
import component;
import system;
import simulationbox;
import running_energy;
import energy_status;
import units;
import interactions_intermolecular;
import interactions_framework_molecule;
import interactions_ewald;
import ewald_structure_factor;
import interactions_bond_dipole;
import interactions_direct_polarization;
import potential_pair_coulomb;
import interactions_polarization;
import mc_cell_list;

TEST(Ewald, AllocateDerivativeSumsOnlyForActiveGroups)
{
  EwaldStructureFactor sums;
  sums.beginFill(64);
  for (std::size_t k = 0; k < sums.size(); ++k) sums.set(k, {1, 0}, {});
  sums.beginFill(128, sums);
  EXPECT_EQ(sums.groupSums.capacity(), 0uz);
  EwaldStructureFactor copy;
  copy = sums;
  EXPECT_EQ(copy.groupSums.capacity(), 0uz);
  EwaldStructureFactor::GroupSums active{}, zero{};
  active[2] = {0.25, -0.5};
  sums.set(48, {}, active);
  EXPECT_EQ(sums.groups(48), active);
  sums.reserveWaveVectors(256);
  ASSERT_EQ(sums.groupSums.size(), sums.size());
  EXPECT_EQ(sums.groups(48), active);

  // The next integer fill leaves inactive data. Chained MC can introduce
  // a group before reading the rest of the very same array.
  sums.beginFill(256);
  sums.beginFill(256, sums);
  sums.set(21, {}, active);
  EXPECT_EQ(sums.groups(20), zero);
  EXPECT_EQ(sums.groups(21), active);
  EXPECT_EQ(sums.groups(48), zero);
}

TEST(Ewald, Test_2_CO2_in_Box_10_10_10)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);

  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.25;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  Component c = Component::makeCO2(forceField, 0, true);

  System system = System(forceField, SimulationBox(10.0, 10.0, 10.0), false, 300.0, 1e4, 1.0, {}, {c}, {}, {2}, 5);

  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  atomData[0].position = double3(-1.0, 0.0, 1.149);
  atomData[1].position = double3(-1.0, 0.0, 0.0);
  atomData[2].position = double3(-1.0, 0.0, -1.149);
  atomData[3].position = double3(1.0, 0.0, 1.149);
  atomData[4].position = double3(1.0, 0.0, 0.0);
  atomData[5].position = double3(1.0, 0.0, -1.149);

  Interactions::computeEwaldFourierEnergySingleIon(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                   system.forceField, system.simulationBox, double3(0.0, 0.0, 0.0),
                                                   1.0);
  system.precomputeTotalRigidEnergy();
  RunningEnergy energy = Interactions::computeEwaldFourierEnergy(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
      system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
      system.spanOfMoleculeAtoms());

  EXPECT_NEAR(energy.ewaldFourier() * Units::EnergyToKelvin, 90.54613836, 1e-6);
}

TEST(Ewald, Test_1_Na_1_Cl_in_Box_10_10_10_Gradient)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);

  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.25;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  Component na = Component::makeIon(forceField, 0, "Na", 6, 0.0);
  Component cl = Component::makeIon(forceField, 1, "Cl", 7, 0.0);

  System system = System(forceField, SimulationBox(10.0, 10.0, 10.0), false, 300.0, 1e4, 1.0, {}, {na, cl}, {}, {1, 1}, 5);

  std::span<Atom> spanOfMoleculeAtoms = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> spanOfMoleculeDynamics = system.spanOfMoleculeDynamics();
  std::vector<Atom> atomData = std::vector<Atom>(spanOfMoleculeAtoms.begin(), spanOfMoleculeAtoms.end());

  for (AtomDynamics& dyn : spanOfMoleculeDynamics)
  {
    dyn.gradient = double3(0.0, 0.0, 0.0);
  }

  RunningEnergy energy;

  system.precomputeTotalRigidEnergy();
  std::pair<EnergyStatus, double3x3> strainDerivative = Interactions::computeEwaldFourierEnergyStrainDerivative(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
      system.forceField, system.simulationBox, system.framework, system.components,
      system.numberOfMoleculesPerComponent, system.spanOfMoleculeAtoms(), spanOfMoleculeDynamics,
      system.netChargeFramework, system.netChargePerComponent);

  double delta = 1e-5;
  double tolerance = 1e-5;
  double3 gradient;
  for (size_t i = 0; i < atomData.size(); ++i)
  {
    RunningEnergy x1, x2, y1, y2, z1, z2;

    // finite difference x
    atomData[i].position.x = spanOfMoleculeAtoms[i].position.x + 0.5 * delta;
    x2 = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent, atomData);

    atomData[i].position.x = spanOfMoleculeAtoms[i].position.x - 0.5 * delta;
    x1 = Interactions::computeEwaldFourierEnergy(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                 system.fixedFrameworkStoredEik, system.storedEik, system.forceField,
                                                 system.simulationBox, system.components,
                                                 system.numberOfMoleculesPerComponent, std::span<const Atom>(atomData));
    atomData[i].position.x = spanOfMoleculeAtoms[i].position.x;

    // finite difference y
    atomData[i].position.y = spanOfMoleculeAtoms[i].position.y + 0.5 * delta;
    y2 = Interactions::computeEwaldFourierEnergy(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                 system.fixedFrameworkStoredEik, system.storedEik, system.forceField,
                                                 system.simulationBox, system.components,
                                                 system.numberOfMoleculesPerComponent, std::span<const Atom>(atomData));

    atomData[i].position.y = spanOfMoleculeAtoms[i].position.y - 0.5 * delta;
    y1 = Interactions::computeEwaldFourierEnergy(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                 system.fixedFrameworkStoredEik, system.storedEik, system.forceField,
                                                 system.simulationBox, system.components,
                                                 system.numberOfMoleculesPerComponent, std::span<const Atom>(atomData));
    atomData[i].position.y = spanOfMoleculeAtoms[i].position.y;

    // finite difference z
    atomData[i].position.z = spanOfMoleculeAtoms[i].position.z + 0.5 * delta;
    z2 = Interactions::computeEwaldFourierEnergy(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                 system.fixedFrameworkStoredEik, system.storedEik, system.forceField,
                                                 system.simulationBox, system.components,
                                                 system.numberOfMoleculesPerComponent, std::span<const Atom>(atomData));

    atomData[i].position.z = spanOfMoleculeAtoms[i].position.z - 0.5 * delta;
    z1 = Interactions::computeEwaldFourierEnergy(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                 system.fixedFrameworkStoredEik, system.storedEik, system.forceField,
                                                 system.simulationBox, system.components,
                                                 system.numberOfMoleculesPerComponent, std::span<const Atom>(atomData));
    atomData[i].position.z = spanOfMoleculeAtoms[i].position.z;

    gradient.x = (x2.ewaldFourier() - x1.ewaldFourier()) / delta;
    gradient.y = (y2.ewaldFourier() - y1.ewaldFourier()) / delta;
    gradient.z = (z2.ewaldFourier() - z1.ewaldFourier()) / delta;

    EXPECT_NEAR(spanOfMoleculeDynamics[i].gradient.x, gradient.x, tolerance) << "Wrong x-gradient";
    EXPECT_NEAR(spanOfMoleculeDynamics[i].gradient.y, gradient.y, tolerance) << "Wrong y-gradient";
    EXPECT_NEAR(spanOfMoleculeDynamics[i].gradient.z, gradient.z, tolerance) << "Wrong z-gradient";
  }
}

TEST(Ewald, Test_2_CO2_in_ITQ_29_1x1x1)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);

  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.25;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  Framework f = Framework::makeITQ29(forceField, int3(1, 1, 1));
  Component c = Component::makeCO2(forceField, 0, true);

  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {f}, {c}, {}, {2}, 5);

  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  atomData[0].position = double3(5.93355, 7.93355, 5.93355 + 1.149);
  atomData[1].position = double3(5.93355, 7.93355, 5.93355 + 0.0);
  atomData[2].position = double3(5.93355, 7.93355, 5.93355 - 1.149);
  atomData[3].position = double3(5.93355, 3.93355, 5.93355 + 1.149);
  atomData[4].position = double3(5.93355, 3.93355, 5.93355 + 0.0);
  atomData[5].position = double3(5.93355, 3.93355, 5.93355 - 1.149);

  system.precomputeTotalRigidEnergy();
  system.CoulombicFourierEnergySingleIon = Interactions::computeEwaldFourierEnergySingleIon(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.forceField, system.simulationBox,
      double3(0.0, 0.0, 0.0), 1.0);
  RunningEnergy energy = Interactions::computeEwaldFourierEnergy(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
      system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
      system.spanOfMoleculeAtoms());

  EXPECT_NEAR(system.CoulombicFourierEnergySingleIon * Units::EnergyToKelvin, 17464.2371790130, 1e-6);
  EXPECT_NEAR(energy.ewaldFourier() * Units::EnergyToKelvin, -702.65863478, 1e-6);
}

TEST(Ewald, Test_2_CO2_in_ITQ_29_2x2x2)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);

  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.25;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  Framework f = Framework::makeITQ29(forceField, int3(2, 2, 2));
  Component c = Component::makeCO2(forceField, 0, true);

  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {f}, {c}, {}, {2}, 5);

  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  atomData[0].position = double3(5.93355, 7.93355, 5.93355 + 1.149);
  atomData[1].position = double3(5.93355, 7.93355, 5.93355 + 0.0);
  atomData[2].position = double3(5.93355, 7.93355, 5.93355 - 1.149);
  atomData[3].position = double3(5.93355, 3.93355, 5.93355 + 1.149);
  atomData[4].position = double3(5.93355, 3.93355, 5.93355 + 0.0);
  atomData[5].position = double3(5.93355, 3.93355, 5.93355 - 1.149);

  system.precomputeTotalRigidEnergy();
  system.CoulombicFourierEnergySingleIon = Interactions::computeEwaldFourierEnergySingleIon(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.forceField, system.simulationBox,
      double3(0.0, 0.0, 0.0), 1.0);
  RunningEnergy energy = Interactions::computeEwaldFourierEnergy(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
      system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
      system.spanOfMoleculeAtoms());

  EXPECT_NEAR(system.CoulombicFourierEnergySingleIon * Units::EnergyToKelvin, 9673.9032373025, 1e-6);
  EXPECT_NEAR(energy.ewaldFourier() * Units::EnergyToKelvin, -721.64644486, 1e-6);
}

TEST(Ewald, Test_2_CO2_in_MFI_1x1x1)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);

  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.25;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  Framework f = Framework::makeMFI(forceField, int3(1, 1, 1));
  Component c = Component::makeCO2(forceField, 0, true);

  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {f}, {c}, {}, {2}, 5);

  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  atomData[0].position = double3(10.011, 4.97475 + 2.0, 1.149);
  atomData[1].position = double3(10.011, 4.97475 + 2.0, 0.0);
  atomData[2].position = double3(10.011, 4.97475 + 2.0, -1.149);
  atomData[3].position = double3(10.011, 4.97475 - 2.0, 1.149);
  atomData[4].position = double3(10.011, 4.97475 - 2.0, 0.0);
  atomData[5].position = double3(10.011, 4.97475 - 2.0, -1.149);

  system.precomputeTotalRigidEnergy();
  system.CoulombicFourierEnergySingleIon = Interactions::computeEwaldFourierEnergySingleIon(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.forceField, system.simulationBox,
      double3(0.0, 0.0, 0.0), 1.0);
  RunningEnergy energy = Interactions::computeEwaldFourierEnergy(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
      system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
      system.spanOfMoleculeAtoms());

  EXPECT_NEAR(system.CoulombicFourierEnergySingleIon * Units::EnergyToKelvin, 12028.1731827280, 1e-6);
  EXPECT_NEAR(energy.ewaldFourier() * Units::EnergyToKelvin, -1191.77790165, 1e-6);
}

TEST(Ewald, Test_2_CO2_in_MFI_2x2x2)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);

  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.25;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  Framework f = Framework::makeMFI(forceField, int3(2, 2, 2));
  Component c = Component::makeCO2(forceField, 0, true);

  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {f}, {c}, {}, {2}, 5);

  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  atomData[0].position = double3(10.011, 4.97475 + 2.0, 1.149);
  atomData[1].position = double3(10.011, 4.97475 + 2.0, 0.0);
  atomData[2].position = double3(10.011, 4.97475 + 2.0, -1.149);
  atomData[3].position = double3(10.011, 4.97475 - 2.0, 1.149);
  atomData[4].position = double3(10.011, 4.97475 - 2.0, 0.0);
  atomData[5].position = double3(10.011, 4.97475 - 2.0, -1.149);

  system.precomputeTotalRigidEnergy();
  system.CoulombicFourierEnergySingleIon = Interactions::computeEwaldFourierEnergySingleIon(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.forceField, system.simulationBox,
      double3(0.0, 0.0, 0.0), 1.0);
  RunningEnergy energy = Interactions::computeEwaldFourierEnergy(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
      system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
      system.spanOfMoleculeAtoms());

  EXPECT_NEAR(system.CoulombicFourierEnergySingleIon * Units::EnergyToKelvin, 6309.7866899037, 1e-6);
  EXPECT_NEAR(energy.ewaldFourier() * Units::EnergyToKelvin, -1197.23909965, 1e-6);
}

TEST(Ewald, Test_20_Na_Cl_in_Box_25x25x25)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);

  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.25;
  forceField.numberOfWaveVectors = int3(8, 8, 8);

  Component na = Component::makeIon(forceField, 0, "Na", 6, 0.0);
  Component cl = Component::makeIon(forceField, 1, "Cl", 7, 0.0);

  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {na, cl}, {}, {20, 20}, 5);

  // std::fill(system.forceField.data.begin(), system.forceField.data.end(), VDWParameters(0.0, 1.0));

  std::span<Atom> spanOfMoleculeAtoms = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> spanOfMoleculeDynamics = system.spanOfMoleculeDynamics();
  std::vector<Atom> atomData = std::vector<Atom>(spanOfMoleculeAtoms.begin(), spanOfMoleculeAtoms.end());
  std::vector<AtomDynamics> atomDynamics(atomData.size());

  for (size_t i = 0; i < 20; ++i)
  {
    atomData[i].charge = 1.0;
    system.atomData[i].charge = 1.0;
  }
  for (size_t i = 0; i < 20; ++i)
  {
    atomData[i + 20].charge = -1.0;
    system.atomData[i + 20].charge = -1.0;
  }

  for (AtomDynamics& dyn : atomDynamics)
  {
    dyn.gradient = double3(0.0, 0.0, 0.0);
  }

  RunningEnergy energy, rigidenergy;

  system.precomputeTotalRigidEnergy();
  [[maybe_unused]] RunningEnergy factor = Interactions::computeEwaldFourierGradient(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.trialEik, system.fixedFrameworkStoredEik,
      system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent, atomData,
      atomDynamics);

  double delta = 1e-4;
  double tolerance = 1e-4;
  double3 gradient;
  for (size_t i = 0; i < atomData.size(); ++i)
  {
    RunningEnergy forward1_x, forward2_x, backward1_x, backward2_x;
    RunningEnergy forward1_y, forward2_y, backward1_y, backward2_y;
    RunningEnergy forward1_z, forward2_z, backward1_z, backward2_z;

    // finite difference x
    atomData[i].position.x = spanOfMoleculeAtoms[i].position.x + 1.0 * delta;
    forward2_x = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.x = spanOfMoleculeAtoms[i].position.x + 0.5 * delta;
    forward1_x = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.x = spanOfMoleculeAtoms[i].position.x - 0.5 * delta;
    backward1_x = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.x = spanOfMoleculeAtoms[i].position.x - 1.0 * delta;
    backward2_x = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.x = spanOfMoleculeAtoms[i].position.x;

    // finite difference y
    atomData[i].position.y = spanOfMoleculeAtoms[i].position.y + 1.0 * delta;
    forward2_y = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.y = spanOfMoleculeAtoms[i].position.y + 0.5 * delta;
    forward1_y = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.y = spanOfMoleculeAtoms[i].position.y - 0.5 * delta;
    backward1_y = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.y = spanOfMoleculeAtoms[i].position.y - 1.0 * delta;
    backward2_y = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.y = spanOfMoleculeAtoms[i].position.y;

    // finite difference z
    atomData[i].position.z = spanOfMoleculeAtoms[i].position.z + 1.0 * delta;
    forward2_z = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.z = spanOfMoleculeAtoms[i].position.z + 0.5 * delta;
    forward1_z = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.z = spanOfMoleculeAtoms[i].position.z - 0.5 * delta;
    backward1_z = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.z = spanOfMoleculeAtoms[i].position.z - 1.0 * delta;
    backward2_z = Interactions::computeEwaldFourierEnergy(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms());
    atomData[i].position.z = spanOfMoleculeAtoms[i].position.z;

    gradient.x = (-forward2_x.ewaldFourier() + 8.0 * forward1_x.ewaldFourier() - 8.0 * backward1_x.ewaldFourier() +
                  backward2_x.ewaldFourier()) /
                 (6.0 * delta);
    gradient.y = (-forward2_y.ewaldFourier() + 8.0 * forward1_y.ewaldFourier() - 8.0 * backward1_y.ewaldFourier() +
                  backward2_y.ewaldFourier()) /
                 (6.0 * delta);
    gradient.z = (-forward2_z.ewaldFourier() + 8.0 * forward1_z.ewaldFourier() - 8.0 * backward1_z.ewaldFourier() +
                  backward2_z.ewaldFourier()) /
                 (6.0 * delta);

    EXPECT_NEAR(spanOfMoleculeDynamics[i].gradient.x, gradient.x, tolerance) << "Wrong x-gradient";
    EXPECT_NEAR(spanOfMoleculeDynamics[i].gradient.y, gradient.y, tolerance) << "Wrong y-gradient";
    EXPECT_NEAR(spanOfMoleculeDynamics[i].gradient.z, gradient.z, tolerance) << "Wrong z-gradient";
  }
}

// The single-ion Fourier energy is quadratic in the charge, its self term too: nought for a neutral ion and four times
// the unit-charge value for a charge of two (the self term was taken at a unit charge whatever the charge).
TEST(Ewald, single_ion_fourier_energy_is_quadratic_in_the_charge)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.EwaldAlpha = 0.25;
  forceField.numberOfWaveVectors = int3(8, 8, 8);
  System system = System(forceField, SimulationBox(10.0, 10.0, 10.0), false, 300.0, 1e4, 1.0, {}, {}, {}, {}, 5);
  auto energyAt = [&](double charge)
  {
    return Interactions::computeEwaldFourierEnergySingleIon(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                            system.forceField, system.simulationBox,
                                                            double3(0.0, 0.0, 0.0), charge);
  };
  const double unit = energyAt(1.0);
  ASSERT_NE(unit, 0.0);
  EXPECT_EQ(energyAt(0.0), 0.0);
  EXPECT_NEAR(energyAt(2.0), 4.0 * unit, 1e-12 * std::abs(unit));
}

// The automatic Ewald sum keeps every wave vector inside the sphere |k| <= 2 alpha tol1, whatever the shape of the
// cell: the truncation error of the reciprocal sum at the default precision is the same small fraction of the
// energy in a cubic, an elongated, a hexagonal and a strongly skewed triclinic cell. With the index ranges taken
// from the perpendicular widths and a sphere in the integer indices, wave vectors inside the sphere were left out
// in the skewed cells: the error was 5 times that of the cubic cell in the hexagonal cell and 30 times in the
// triclinic one.
TEST(Ewald, automatic_wave_vectors_reach_the_precision_in_skewed_cells)
{
  const double degrees = std::numbers::pi / 180.0;
  const std::vector<std::pair<std::string, SimulationBox>> boxes{
      {"cubic", SimulationBox(30.0, 30.0, 30.0)},
      {"elongated", SimulationBox(26.0, 26.0, 52.0)},
      {"hexagonal", SimulationBox(30.0, 30.0, 30.0, 90.0 * degrees, 90.0 * degrees, 120.0 * degrees)},
      {"triclinic", SimulationBox(34.0, 36.0, 38.0, 62.0 * degrees, 68.0 * degrees, 58.0 * degrees)}};

  for (const auto& [name, box] : boxes)
  {
    ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
    Component na = Component::makeIon(forceField, 0, "Na", 6, 0.0);
    Component cl = Component::makeIon(forceField, 1, "Cl", 7, 0.0);
    System system = System(forceField, box, false, 300.0, 1e4, 1.0, {}, {na, cl}, {}, {20, 20}, 5);
    for (std::size_t i = 0; i < 40; ++i) system.atomData[i].charge = (i < 20) ? 1.0 : -1.0;
    ASSERT_TRUE(system.forceField.usesEwaldFourier()) << name;

    const auto energy = [&]()
    {
      system.precomputeTotalRigidEnergy();
      return system.computeTotalEnergies().potentialEnergy() * Units::EnergyToKelvin;
    };

    // the automatic sum at the default precision
    system.forceField.automaticEwald = true;
    system.forceField.initializeEwaldParameters(system.simulationBox);
    const int3 automatic = system.forceField.numberOfWaveVectors;
    const double standard = energy();

    // the same alpha with the reciprocal sum carried far past the sphere: what is left is its truncation error
    system.forceField.automaticEwald = false;
    system.forceField.numberOfWaveVectors = int3(3 * automatic.x, 3 * automatic.y, 3 * automatic.z);
    system.forceField.reciprocalIntegerCutOffSquared = std::numeric_limits<std::size_t>::max();
    system.forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
    const double converged = energy();

    // the former selection: index ranges from the perpendicular widths, a sphere in the integer indices
    const double eps = system.forceField.EwaldPrecision;
    const double cutOff = system.forceField.cutOffCoulomb;
    const double alpha = system.forceField.EwaldAlpha;
    const double tol = std::sqrt(std::abs(std::log(eps * cutOff)));
    const double tol1 = std::sqrt(-std::log(eps * cutOff * (2.0 * tol * alpha) * (2.0 * tol * alpha)));
    const double3 widths = system.simulationBox.perpendicularWidths();
    const int3 former(static_cast<std::int32_t>(std::rint(0.25 + widths.x * alpha * tol1 / std::numbers::pi)),
                      static_cast<std::int32_t>(std::rint(0.25 + widths.y * alpha * tol1 / std::numbers::pi)),
                      static_cast<std::int32_t>(std::rint(0.25 + widths.z * alpha * tol1 / std::numbers::pi)));
    const std::size_t largest = static_cast<std::size_t>(std::max({former.x, former.y, former.z}));
    system.forceField.numberOfWaveVectors = former;
    system.forceField.reciprocalIntegerCutOffSquared = largest * largest;
    const double formerEnergy = energy();

    // the truncation error is the same small fraction of the energy in every cell (about 3e-5 at this precision)
    EXPECT_LT(std::abs(standard - converged), 1e-4 * std::abs(converged))
        << name << ": " << standard << " against " << converged << " [K] with " << automatic.x << " " << automatic.y
        << " " << automatic.z << " wave vectors";
    // and in the skewed cells several times smaller than that of the former selection
    if (name == "hexagonal" || name == "triclinic")
    {
      EXPECT_LT(std::abs(standard - converged), 0.3 * std::abs(formerEnergy - converged))
          << name << ": former selection " << former.x << " " << former.y << " " << former.z;
    }
  }
}

namespace
{
System dipolarSystem(bool charges, bool moments = true)
{
  ForceField ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.30;
  ff.numberOfWaveVectors = int3(9, 9, 9);
  ff.useEwaldRealSpaceTable = false;
  Component c = Component::makeCO2(ff, 0, charges);
  if (moments) c.bondDipoles.push_back({0, 2, 0.4});
  const SimulationBox box(26.0, 28.0, 30.0, 1.3, 1.45, 1.7);
  System s(ff, box, false, 300.0, 1e4, 1.0, {}, {c}, {}, {2}, 5);
  auto a = s.spanOfMoleculeAtoms();
  a[1].position = {2.0, 3.0, 5.0};
  a[4].position = {6.1, 5.0, 6.7};
  a[0].position = a[1].position - double3(0.0, 0.0, 1.149);
  a[2].position = a[1].position + double3(0.0, 0.0, 1.149);
  a[3].position = a[4].position - double3(1.149, 0.0, 0.0);
  a[5].position = a[4].position + double3(1.149, 0.0, 0.0);
  return s;
}

RunningEnergy dipoleChange(System& s, std::span<const Atom> trial, std::span<const Atom> old)
{
  return Interactions::computeInterMolecularEnergyDifference(s.forceField, s.simulationBox, s.spanOfMoleculeAtoms(),
                                                             trial, old, false)
             .value() +
         s.bondDipoleRealDifference(trial, old) +
         Interactions::energyDifferenceEwaldFourier(s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.storedEik, s.trialEik,
                                                    s.forceField, s.simulationBox, s.components, trial, old);
}
}  // namespace

TEST(BondDipoles, PermanentTholeUsesBothEndpointVolumes)
{
  using P = ForceFieldSettings::Polarization;
  auto s = dipolarSystem(false);
  auto& ff = s.forceField;
  ff.computePolarization = ff.useEwaldGuestPolarization = true;
  ff.omitInterPolarization = false;
  ff.settings.polarization = {P::Model::Mutual, P::Damping::Thole, 0.012, 1.e-10, 100};
  s.components[0].bondDipoles = {{0, 1, 0.4}};
  auto atoms = s.spanOfMoleculeAtoms();
  for (auto& atom : atoms) atom.charge = 0.0;
  ASSERT_NE(atoms[0].type, atoms[1].type);
  ff.pseudoAtoms[atoms[0].type].polarizability = 0.4;
  ff.pseudoAtoms[atoms[1].type].polarizability = 1.3;
  s.computeTotalElectricField();
  const auto bare = s.spanOfMoleculeElectricField()[0];
  ff.settings.polarization.damping = P::Damping::TholeFull;
  s.computeTotalElectricField();
  // Only the second molecule contributes a short-range correction.
  const double3 mu(0.4, 0.0, 0.0);
  const auto r = atoms[0].position - 0.5 * (atoms[3].position + atoms[4].position);
  const double rr = double3::dot(r, r);
  const double cube = rr * std::sqrt(rr);
  const double t = 0.012 * cube / std::sqrt(0.4 * 0.85);
  const auto correction = (Units::CoulombicConversionFactor * std::exp(-t) / cube) *
                          (mu - (3.0 * (1.0 + t) * double3::dot(mu, r) / rr) * r);
  EXPECT_GT(correction.length(), 1.e-3);
  EXPECT_NEAR((s.spanOfMoleculeElectricField()[0] - bare - correction).length(), 0.0, 1.e-8);
}

TEST(BondDipoles, TrialScreeningMatchesAnalyticFactors)
{
  namespace BD = Interactions::BondDipoles;
  auto ff = ForceField::makeZeoliteForceField(12.0, true, false, true);
  for (const double alpha : {0.11, 0.37, 0.83})
  {
    ff.EwaldAlpha = alpha;
    const auto check = [&](double r)
    {
      const auto exact = Potentials::potentialCoulomb<2>(ff, 1.0, 1.0, r, 1.0, 1.0);
      const auto pair = BD::trialFactors<true>(ff, r);
      const auto charge = BD::trialFactors<false>(ff, r);
      EXPECT_NEAR(pair.firstDerivativeFactor, exact.firstDerivativeFactor,
                  1.e-13 * std::max(1.0, std::abs(exact.firstDerivativeFactor)));
      EXPECT_NEAR(pair.secondDerivativeFactor, exact.secondDerivativeFactor,
                  1.e-13 * std::max(1.0, std::abs(exact.secondDerivativeFactor)));
      EXPECT_DOUBLE_EQ(charge.firstDerivativeFactor, pair.firstDerivativeFactor);
    };
    check(0.0);
    check(1.e-11);
    for (std::size_t i = 0; i <= 2 * BD::screeningLimit * BD::screeningResolution + 2; ++i)
      check(static_cast<double>(i) / (2.0 * BD::screeningResolution * alpha));
  }
}

TEST(BondDipoles, TrialFieldResetsAcrossStorageSizes)
{
  Interactions::TrialField field;
  for (const auto count : {3uz, 8uz, 15uz, 2uz, 15uz, 0uz})
  {
    auto values = field.reset(count);
    ASSERT_EQ(values.size(), count);
    for (auto& value : values)
    {
      EXPECT_EQ(value, double3{});
      value = {1.0, 2.0, 3.0};
    }
  }
}

TEST(BondDipoles, PolarizationWavesMatchDirectPhasesAcrossSystemChanges)
{
  auto s = dipolarSystem(true);
  auto atoms = s.spanOfMoleculeAtoms();
  atoms[0].setScalingToFractional(0.7, 1);
  auto& ff = s.forceField;
  ff.reciprocalCutOffSquared = 1.4;
  ff.reciprocalIntegerCutOffSquared = 24;
  const auto check = [&](std::span<const Atom> sources)
  {
    const auto waves = Interactions::polarizationWaves(ff, s.simulationBox, sources);
    std::size_t index = 0;
    for (int x = 0; x <= ff.numberOfWaveVectors.x; ++x)
      for (int y = -ff.numberOfWaveVectors.y; y <= ff.numberOfWaveVectors.y; ++y)
        for (int z = -ff.numberOfWaveVectors.z; z <= ff.numberOfWaveVectors.z; ++z)
        {
          const auto m = static_cast<std::size_t>(x * x + y * y + z * z);
          if (!m || m > ff.reciprocalIntegerCutOffSquared) continue;
          const auto& inv = s.simulationBox.inverseCell;
          const auto k = 2.0 * std::numbers::pi * double3(x * inv.ax + y * inv.ay + z * inv.az,
                                                        x * inv.bx + y * inv.by + z * inv.bz,
                                                        x * inv.cx + y * inv.cy + z * inv.cz);
          const double kk = k.length_squared();
          if (kk >= ff.reciprocalCutOffSquared) continue;
          ASSERT_LT(index, waves.size());
          const auto& wave = waves[index++];
          EXPECT_EQ(wave.index.x, x);
          EXPECT_EQ(wave.index.y, y);
          EXPECT_EQ(wave.index.z, z);
          std::complex<double> sum{};
          for (const auto& atom : sources)
            sum += atom.charge * atom.scalingCoulomb * std::polar(1.0, double3::dot(k, atom.position));
          const double weight = (x ? 8.0 : 4.0) * std::numbers::pi * Units::CoulombicConversionFactor *
                                std::exp(-kk / (4.0 * ff.EwaldAlpha * ff.EwaldAlpha)) / (s.simulationBox.volume * kk);
          EXPECT_NEAR((wave.k - k).length(), 0.0, 1.e-14);
          EXPECT_NEAR(wave.weight, weight, 1.e-11 * weight);
          EXPECT_NEAR(wave.structureReal, sum.real(), 1.e-13);
          EXPECT_NEAR(wave.structureImaginary, sum.imag(), 1.e-13);
        }
    EXPECT_EQ(index, waves.size());
  };
  check(atoms);
  check({});
  atoms[0].position.x += 0.3;
  check(atoms.first(3));
  ff.EwaldAlpha *= 1.2;
  ff.reciprocalIntegerCutOffSquared = 11;
  check(atoms);
}

TEST(BondDipoles, ShortBondsAndStrongSignedMoments)
{
  namespace BD = Interactions::BondDipoles;
  const double alpha = 0.32;
  // Analytic derivatives of -erf(alpha*r)/r at contact, including the fourth
  // radial derivative used by induced forces.
  for (const double rr : {0.0, 1.e-28, 1.e-20})
  {
    const auto f = BD::radial(alpha, rr, true);
    double factor = -2.0 * Units::CoulombicConversionFactor * alpha * std::numbers::inv_sqrtpi;
    for (std::size_t n = 0; n < f.size(); ++n)
    {
      const auto limit = factor / static_cast<double>(2 * n + 1);
      EXPECT_NEAR(f[n], limit, std::abs(limit) * 1.e-13);
      factor *= -2.0 * alpha * alpha;
    }
  }
  for (const double strength : {-1.e6, 0.0, 1.e6})
  {
    const double length = 1.e-10;
    const auto arm = double3(0.6, 0.8, 0.0) * length;
    const auto moment = double3(0.6, 0.8, 0.0) * strength;
    const auto gradient = BD::orientationGradient(arm, moment, double3(3.0, 4.0, -2.0));
    const auto scale = std::max(1.0, std::abs(strength) / length);
    EXPECT_NEAR(gradient.x / scale, 0.0, 1.e-13);
    EXPECT_NEAR(gradient.y / scale, 0.0, 1.e-13);
    EXPECT_NEAR(gradient.z / scale, -2.0 * strength / length / scale, 1.e-13);
  }
}

TEST(BondDipoles, FullPolarizationGatherMatchesDirectWaveLoop)
{
  Interactions::ElectrostaticScratchScope run;
  auto s = dipolarSystem(true);
  s.forceField.useEwaldGuestPolarization = true;
  std::vector<Atom> atoms;
  // Use 1,029 sites to exercise a second tile and a short final panel.
  for (std::size_t i = 0; i < 343; ++i)
    for (auto atom : s.spanOfMolecule(0, 0))
    {
      atom.moleculeId = static_cast<std::uint32_t>(i);
      atom.position += double3(0.73, 0.59, 0.17) * static_cast<double>(i);
      atoms.push_back(atom);
    }
  std::vector<double3> direct(atoms.size(), double3(1, -2, 3));
  auto blocked = direct;
  EwaldStructureFactor host, total;
  const auto evaluate = [&](auto& field, EwaldStructureFactor* split)
  {
    return Interactions::computeEwaldFourierElectricField(
        s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.fixedFrameworkStoredEik, total, s.forceField,
        s.simulationBox, field, s.components, {343}, atoms, 0.0, std::nullopt, {}, split);
  };
  const auto reference = evaluate(direct, &host);
  const auto energy = evaluate(blocked, nullptr);
  EXPECT_NEAR(energy.CoulombEnergy(), reference.CoulombEnergy(), 1.e-8);
  for (std::size_t i = 0; i < atoms.size(); ++i)
    ASSERT_NEAR((blocked[i] - direct[i]).length(), 0.0, 1.e-7) << i;
}

TEST(BondDipoles, ReciprocalFieldTilesMatchIndividualProbes)
{
  auto s = dipolarSystem(true);
  for (auto& atom : s.spanOfMolecule(0, 0)) atom.setScalingToFractional(0.82, 1);
  s.runningEnergies = s.computeTotalEnergies();
  auto old = s.spanOfMolecule(0, 0);
  std::vector<Atom> trial(old.begin(), old.end());
  trial.front().position += double3(0.1, 0.21, -0.37);
  (void)dipoleChange(s, trial, old);
  // A skew cell clips the two signs of kz differently. Cross both the small-probe
  // threshold and a full tile, leaving a non-aligned tail.
  std::vector<Atom> probes(263, old.front());
  for (std::size_t i = 0; i < probes.size(); ++i)
    probes[i].position += static_cast<double>(i) * double3(0.31, -0.75, 0.42);
  for (const auto group : {0uz, 1uz})
  {
    std::vector<double3> tiled(probes.size(), double3(1, -2, 3));
    auto reference = tiled;
    const auto gather = [&](std::size_t first, std::size_t n, auto& output)
    {
      Interactions::addEwaldFieldFromSums(s.forceField, s.simulationBox, std::span(probes).subspan(first, n),
                                          std::span(output).subspan(first, n), s.trialEik, s.storedEik, group);
    };
    gather(0, probes.size(), tiled);
    for (std::size_t i = 0; i < probes.size(); i += 17)
      gather(i, std::min(17uz, probes.size() - i), reference);
    ASSERT_GT((reference.front() - double3(1, -2, 3)).length(), 1.e-6);
    for (std::size_t i = 0; i < probes.size(); ++i)
      EXPECT_NEAR((tiled[i] - reference[i]).length(), 0.0, 1.e-9) << i;
  }
}

TEST(BondDipoles, RescaledGroupFieldTracksProbesSpectrumAndGrid)
{
  Interactions::ElectrostaticScratchScope run;
  auto s = dipolarSystem(true);
  for (auto& atom : s.spanOfMolecule(0, 0)) atom.setScalingToFractional(0.71, 1);
  for (auto& atom : s.spanOfMolecule(0, 1)) atom.setScalingToFractional(0.84, 2);
  s.runningEnergies = s.computeTotalEnergies();
  auto source = s.storedEik;
  ASSERT_TRUE(source.hasGroupSums);
  std::vector<Atom> atoms(257, s.spanOfMoleculeAtoms().front());
  for (std::size_t i = 0; i < atoms.size(); ++i)
    atoms[i].position += double3(0.1, -0.5, 0.43) * static_cast<double>(i);
  const auto check = [&](std::size_t group, double ds)
  {
    std::vector<double3> direct(atoms.size()), actual(atoms.size(), double3(1, -2, 3));
    Interactions::addEwaldFieldFromSums(s.forceField, s.simulationBox, atoms, direct, source, {}, group);
    Interactions::addRescaledGroupField(s.forceField, s.simulationBox, atoms, actual, source, group, ds);
    for (std::size_t i = 0; i < atoms.size(); ++i)
      ASSERT_NEAR((actual[i] - double3(1, -2, 3) - ds * direct[i]).length(), 0.0, 1.e-9) << i;
  };
  check(1, 0.35);
  check(1, -0.73);
  atoms.back().position.x += 0.7;
  check(1, -0.13);
  source.groupSums.front()[0] += std::complex<double>{0.2, 0.4};
  check(1, 0.5);
  check(2, 0.42);
  s.forceField.EwaldAlpha *= 0.8;
  check(2, 0.42);
  s.forceField.numberOfWaveVectors = int3(5, 6, 8);
  check(2, 0.42);
}

TEST(BondDipoles, ReciprocalPhasesFollowCoordinatesCellsAndWorkerLifetime)
{
  // End any scratch lifetime inherited from direct kernel tests on this thread
  // before measuring the capacity of a single tile.
  { Interactions::ElectrostaticScratchScope previous; }
  auto s = dipolarSystem(true);
  EwaldStructureFactor source;
  source.beginFill(10 * 19 * 19);
  for (std::size_t k = 0; k < source.size(); ++k)
    source.set(k, {std::cos(double(k)), std::sin(double(k))}, {});
  std::vector<Atom> probes(4097, s.spanOfMoleculeAtoms().front());
  for (std::size_t i = 0; i < probes.size(); ++i)
    probes[i].position += double(i % 41) * double3(0.52, -0.75, 0.63);
  const auto check = [&](std::size_t count)
  {
    std::vector<double3> field(count);
    auto direct = field;
    const auto gather = [&](std::size_t first, std::size_t n, auto& values)
    {
      Interactions::addEwaldFieldFromSums(s.forceField, s.simulationBox, std::span(probes).subspan(first, n),
                                          std::span(values).subspan(first, n), source, {});
    };
    gather(0, count, field);
    for (std::size_t i = 0; i < count; i += 17) gather(i, std::min(17uz, count - i), direct);
    for (std::size_t i = 0; i < count; ++i)
      ASSERT_NEAR((field[i] - direct[i]).length(), 0.0, 1.e-9) << count << " probes, index " << i;
  };
  {
    Interactions::ElectrostaticScratchScope run;
    check(1024);
    const auto bytes = Interactions::polarizationPhaseBytes();
    ASSERT_GT(bytes, 0uz);
    {
      Interactions::ElectrostaticScratchScope nested;
      probes[10].position.x += 0.1;
      std::swap(probes[21], probes[22]);
      check(1024);
      check(65);
      check(64);
      check(63);
      check(25);
      check(24);
      check(23);
      check(1025);
      check(2048);
      probes[1500].position.y += 0.25;
      check(2048);
      check(2049);
      check(2049);
      check(3072);
      check(3072);
      check(4096);
      check(4096);
      check(2119);
      probes[2097].position.x += 0.07;
      check(2119);
      check(probes.size());
      std::swap(probes[1188], probes.back());
      check(probes.size());
    }
    EXPECT_EQ(Interactions::polarizationPhaseBytes(), 2 * bytes);
    // Independent workers read the same source but have private phase tables.
    const auto worker = [&](std::size_t count)
    {
      EXPECT_EQ(Interactions::polarizationPhaseBytes(), 0uz);
      {
        Interactions::ElectrostaticScratchScope scope;
        check(count);
        EXPECT_GT(Interactions::polarizationPhaseBytes(), 0uz);
      }
      EXPECT_EQ(Interactions::polarizationPhaseBytes(), 0uz);
    };
    {
      std::jthread first(worker, 1024uz), second(worker, 2119uz);
      check(4097);
    }
    EXPECT_EQ(Interactions::polarizationPhaseBytes(), 2 * bytes);
    s.simulationBox = SimulationBox(26.0, 28.0, 30.0);
    check(71);
    s.forceField.numberOfWaveVectors = int3(5, 6, 8);
    check(71);
    s.forceField.numberOfWaveVectors = int3(0, 6, 8);
    check(1025);
    s.forceField.numberOfWaveVectors = int3(4, 5, 0);
    check(71);
  }
  EXPECT_EQ(Interactions::polarizationPhaseBytes(), 0uz);
  EXPECT_THROW(
      {
        Interactions::ElectrostaticScratchScope next;
        s.forceField.numberOfWaveVectors = int3(5, 0, 8);
        check(71);
        EXPECT_GT(Interactions::polarizationPhaseBytes(), 0uz);
        throw std::runtime_error("interrupted run");
      }, std::runtime_error);
  EXPECT_EQ(Interactions::polarizationPhaseBytes(), 0uz);
}

TEST(BondDipoles, RealSpaceScratchReleasedBetweenRuns)
{
  namespace BD = Interactions::BondDipoles;
  {
    Interactions::ElectrostaticScratchScope previous;
  }
  for (const bool charged : {true, false, true})
  {
    auto s = dipolarSystem(charged);
    const auto trial = [&]
    {
      Interactions::ElectrostaticScratchScope run;
      {
        Interactions::ElectrostaticScratchScope nested;
        (void)s.bondDipoleRealDifference({}, s.spanOfMolecule(0, 0));
      }
      EXPECT_GT(BD::realScratch().trialSites.capacity(), 0uz);
      if (!charged) throw std::runtime_error("interrupted run");
    };
    if (charged)
      trial();
    else
      EXPECT_THROW(trial(), std::runtime_error);
    EXPECT_EQ(BD::realScratch().trialSites.capacity(), 0uz);
    EXPECT_EQ(BD::realScratch().others.capacity(), 0uz);
  }
}

TEST(BondDipoles, PointChargeLimit)
{
  // Independent reference including periodic images, the self term and the direct intramolecular exclusion.
  System s = dipolarSystem(false);
  const auto point = s.computeTotalEnergies();
  s.components[0].bondDipoles.clear();
  auto a = s.spanOfMoleculeAtoms();
  const auto pair = [&](double h)
  {
    for (std::size_t i : {0uz, 3uz})
    {
      const double3 axis = i == 0 ? double3(0, 0, 1) : double3(1, 0, 0);
      a[i].position = a[i + 1].position - 0.5 * h * axis;
      a[i + 2].position = a[i + 1].position + 0.5 * h * axis;
      a[i].charge = -0.4 / h;
      a[i + 2].charge = 0.4 / h;
    }
    return s.computeTotalEnergies().CoulombEnergy();
  };
  const double coarse = pair(0.04);
  const double fine = pair(0.02);
  EXPECT_NEAR(point.CoulombEnergy(), (4.0 * fine - coarse) / 3.0, 2e-6);
  EXPECT_GT(std::abs(point.moleculeMoleculeCharge), 1.e-3);
}

TEST(BondDipoles, RotationTranslationAndDeletion)
{
  for (bool charged : {false, true})
  {
    System s = dipolarSystem(charged);
    s.components[0].bondDipoles.push_back({0, 1, -0.17});
    const auto original = s.computeTotalEnergies();
    auto old = s.spanOfMoleculeAtoms().first(3);
    std::vector<Atom> trial(old.begin(), old.end());
    trial[1].position += double3(0.45, 0.12, 0.31);
    trial[0].position = trial[1].position - double3(0, 1.149, 0);
    trial[2].position = trial[1].position + double3(0, 1.149, 0);
    const auto change = dipoleChange(s, trial, old);
    const auto proposed = s.trialEik.sum;
    std::ranges::copy(trial, old.begin());
    const auto updated = s.computeTotalEnergies();
    EXPECT_NEAR(updated.ewaldFourier() - original.ewaldFourier(), change.ewaldFourier(), 1.e-8);
    EXPECT_NEAR(updated.moleculeMoleculeCharge - original.moleculeMoleculeCharge, change.moleculeMoleculeCharge, 1.e-8);
    ASSERT_EQ(proposed.size(), s.storedEik.sum.size());
    for (std::size_t i = 0; i < proposed.size(); ++i)
      ASSERT_NEAR(std::abs(proposed[i] - s.storedEik.sum[i]), 0.0, 1.e-12);
    const auto removal = dipoleChange(s, {}, old);
    const auto remaining = Interactions::computeEwaldFourierEnergy(
        s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.fixedFrameworkStoredEik, s.storedEik, s.forceField, s.simulationBox,
        s.components, {1}, s.spanOfMoleculeAtoms().last(3));
    EXPECT_NEAR(remaining.ewaldFourier() - updated.ewaldFourier(), removal.ewaldFourier(), 1.e-8);
    EXPECT_NEAR(removal.moleculeMoleculeCharge, -updated.moleculeMoleculeCharge, 1.e-8);
    EXPECT_NEAR(dipoleChange(s, old, {}).CoulombEnergy(), -removal.CoulombEnergy(), 1.e-8);
  }
}

namespace
{
void checkRotationAndTranslation(System& s, double halfLength, double strength)
{
  auto before = s.computeTotalEnergies();
  auto old = s.spanOfMoleculeAtoms().first(3);
  std::vector<Atom> trial(old.begin(), old.end());
  for (const bool rotate : {true, false})
  {
    if (rotate)
    {
      trial[0].position = trial[1].position - double3(halfLength, 0.0, 0.0);
      trial[2].position = trial[1].position + double3(halfLength, 0.0, 0.0);
    }
    else
      for (auto& atom : trial) atom.position += double3(0.7, -0.5, 0.3);
    const auto change = dipoleChange(s, trial, old);
    const auto proposed = s.trialEik.sum;
    std::ranges::copy(trial, old.begin());
    const auto after = s.computeTotalEnergies();
    EXPECT_NEAR(change.CoulombEnergy(), after.CoulombEnergy() - before.CoulombEnergy(),
                1.e-8 * std::max(1.0, strength * strength));
    ASSERT_EQ(proposed.size(), s.storedEik.sum.size());
    for (std::size_t k = 0; k < proposed.size(); ++k)
      ASSERT_NEAR(std::abs(proposed[k] - s.storedEik.sum[k]), 0.0, 1.e-12 * std::max(1.0, std::abs(strength)));
    before = after;
  }
}
}  // namespace

TEST(BondDipoles, CenteredRotationAndTranslationMatchEveryWave)
{
  for (const bool charged : {false, true})
    for (const bool skewed : {false, true})
    {
      auto s = dipolarSystem(charged);
      if (!skewed) s.simulationBox = SimulationBox(26.0, 28.0, 30.0);
      checkRotationAndTranslation(s, 1.149, 0.4);
    }
}

TEST(BondDipoles, StrongSignedMomentsOnShortBondsInSkewedCell)
{
  for (bool charged : {false, true})
    for (double strength : {-1.e6, -0.4, 0.4, 1.e6})
      for (double halfLength : {1.149, 0x1p-20, 0x1p-30})
      {
        SCOPED_TRACE(::testing::Message() << charged << " " << strength << " " << halfLength);
        auto s = dipolarSystem(charged);
        s.simulationBox = SimulationBox(42.0, 46.0, 50.0, 1.16, 1.25, 0.67);
        s.components[0].bondDipoles[0].magnitude = strength;
        auto atoms = s.spanOfMoleculeAtoms();
        atoms[0].position = atoms[1].position - double3(0, 0, halfLength);
        atoms[2].position = atoms[1].position + double3(0, 0, halfLength);
        atoms[3].position = atoms[4].position - double3(halfLength, 0, 0);
        atoms[5].position = atoms[4].position + double3(halfLength, 0, 0);
        checkRotationAndTranslation(s, halfLength, strength);
      }
}

TEST(BondDipoles, StationaryMomentStillCorrectsMovingIntramolecularCharge)
{
  auto s = dipolarSystem(true);
  auto old = s.spanOfMoleculeAtoms().first(3);
  const auto before = s.computeTotalEnergies();
  std::vector<Atom> trial(old.begin(), old.end());
  trial[1].position += double3(0.1, 0.2, 0.3);
  const auto delta = dipoleChange(s, trial, old);
  const auto proposed = s.trialEik.sum;
  std::ranges::copy(trial, old.begin());
  const auto after = s.computeTotalEnergies();
  EXPECT_NEAR(delta.CoulombEnergy(), after.CoulombEnergy() - before.CoulombEnergy(), 1.e-8);
  ASSERT_EQ(proposed.size(), s.storedEik.sum.size());
  for (std::size_t k = 0; k < proposed.size(); ++k)
    ASSERT_NEAR(std::abs(proposed[k] - s.storedEik.sum[k]), 0.0, 1.e-12);
}

TEST(BondDipoles, PolarizationShearUsesTheOrderedDeformation)
{
  for (int mutual : {0, 1, 2})
  for (auto [moments, massless] : {std::pair{false, false}, {true, false}, {false, true}})
  {
    SCOPED_TRACE(moments);
    SCOPED_TRACE(massless);
    System s = dipolarSystem(true, moments);
    s.forceField.omitInterPolarization = false;
    s.forceField.useEwaldGuestPolarization = true;
    s.forceField.computePolarization = true;
    if (mutual)
    {
      s.forceField.settings.polarization.model = ForceFieldSettings::Polarization::Model::Mutual;
      if (mutual == 2) s.forceField.settings.polarization.damping = ForceFieldSettings::Polarization::Damping::TholeFull;
      s.forceField.settings.polarization.thole = mutual == 2 ? 0.012 : 0.1;
      s.forceField.settings.polarization.tolerance = 1.e-12;
    }
    for (auto& type : s.forceField.pseudoAtoms)
    {
      type.polarizability = 1.2;
      if (massless) type.mass = 0.0;
    }
    const auto pressure = s.computeMolecularPressure(false).second;
    const auto cell = s.simulationBox.cell;
    const auto a = s.spanOfMoleculeAtoms();
    const std::vector<Atom> reference(a.begin(), a.end());
    for (std::size_t column = 0; column < 3; ++column)
      for (std::size_t row = 0; row < 3; ++row)
      {
        const auto energy = [&](double strain)
        {
          auto deformation = double3x3::identity();
          deformation.mm[column][row] += strain;
          s.simulationBox = SimulationBox(deformation * cell);
          for (std::size_t i = 0; i < a.size(); ++i)
          {
            a[i].position = reference[i].position;
            a[i].position[row] += strain * reference[3 * (i / 3) + 1].position[column];
          }
          s.precomputeTotalRigidEnergy();
          return s.computeTotalEnergies().potentialEnergy();
        };
        constexpr double h = 1.e-5;
        EXPECT_NEAR(pressure.mm[column][row], -(energy(h) - energy(-h)) / (2 * h), 2.e-4) << column << " " << row;
      }
  }
}

TEST(BondDipoles, MolecularVirial)
{
  for (bool fullField : {false, true})
  {
    System s = dipolarSystem(true);
    s.components[0].bondDipoles.push_back({1, 2, 0.12});
    s.forceField.computePolarization = fullField;
    s.forceField.omitInterPolarization = false;
    s.forceField.useEwaldGuestPolarization = fullField;
    for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 1.2;
    const auto initial = s.computeTotalEnergies();
    const auto [status, virial] = s.computeMolecularPressure();
    EXPECT_NEAR(initial.potentialEnergy(), status.totalEnergy.energy, 1.e-7);
    const auto cell = s.simulationBox.cell;
    const auto a = s.spanOfMoleculeAtoms();
    const std::vector<Atom> reference(a.begin(), a.end());
    const auto energy = [&](double strain)
    {
      s.simulationBox = SimulationBox((1.0 + strain) * cell);
      for (std::size_t i = 0; i < 6; ++i)
        a[i].position = reference[i].position + strain * reference[3 * (i / 3) + 1].position;
      s.precomputeTotalRigidEnergy();
      return s.computeTotalEnergies().potentialEnergy();
    };
    const double h = 1.e-5;
    const double plus = energy(h), minus = energy(-h);
    EXPECT_NEAR(virial.ax + virial.by + virial.cz, -(plus - minus) / (2 * h), 1.e-4);
  }
}

TEST(BondDipoles, ChargedFrameworkAndOmittedGuestInteractions)
{
  ForceField ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.omitInterInteractions = true;
  ff.useEwaldRealSpaceTable = false;
  Framework framework = Framework::makeITQ29(ff, int3(2, 2, 2));
  Component c = Component::makeCO2(ff, 0, false);
  c.bondDipoles.push_back({0, 2, 0.3});
  System s(ff, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {c}, {}, {1}, 5);
  auto a = s.spanOfMoleculeAtoms();
  a[1].position = {5.9, 6.1, 6.35};
  a[0].position = a[1].position - double3(0, 0, 1.149);
  a[2].position = a[1].position + double3(0, 0, 1.149);
  const auto point = s.computeTotalEnergies();
  EXPECT_NEAR(point.ewald_self, 0.0, 1.e-10);
  EXPECT_NEAR(point.ewald_exclusion, 0.0, 1.e-10);
  EXPECT_GT(std::abs(point.frameworkMoleculeCharge), 1.e-3);
  EXPECT_NEAR(dipoleChange(s, {}, a).CoulombEnergy(), -point.CoulombEnergy(), 1.e-7);
  s.precomputeTotalGradients();
  const double gradient = s.spanOfMoleculeDynamics()[0].gradient.x;
  const double step = 1.e-5;
  a[0].position.x += step;
  const double plus = s.computeTotalEnergies().potentialEnergy();
  a[0].position.x -= 2 * step;
  const double minus = s.computeTotalEnergies().potentialEnergy();
  a[0].position.x += step;
  EXPECT_NEAR(gradient, (plus - minus) / (2 * step), 1.e-4);
  s.components[0].bondDipoles.clear();
  const auto pair = [&](double h)
  {
    a[0].position = a[1].position - double3(0, 0, 0.5 * h);
    a[2].position = a[1].position + double3(0, 0, 0.5 * h);
    a[0].charge = -0.3 / h;
    a[2].charge = 0.3 / h;
    return s.computeTotalEnergies();
  };
  // Both charges must see the same set of real-space partners as the midpoint. A pair straddling
  // the hard cutoff would differentiate the jump at the cutoff as well as the screened kernel.
  double h = 0.01;
  for (const Atom& atom : s.spanOfFrameworkAtoms())
  {
    const double r = s.simulationBox.applyPeriodicBoundaryConditions(atom.position - a[1].position).length();
    h = std::min(h, std::abs(r - s.forceField.cutOffCoulomb));
  }
  ASSERT_GT(h, 1.e-6);
  const auto coarse = pair(h);
  const auto fine = pair(h * 0.5);
  EXPECT_NEAR(point.frameworkMoleculeCharge,
              (4.0 * fine.frameworkMoleculeCharge - coarse.frameworkMoleculeCharge) / 3.0, 2.e-5)
      << h;
  EXPECT_NEAR(point.ewaldFourier(), (4.0 * fine.ewaldFourier() - coarse.ewaldFourier()) / 3.0, 2.e-5) << h;
}

TEST(BondDipoles, LocalTrialAtPeriodicBoundary)
{
  System s = dipolarSystem(true);
  s.simulationBox = SimulationBox(60.0, 60.0, 60.0);
  s.precomputeTotalRigidEnergy();
  const auto initial = s.computeTotalEnergies();
  ASSERT_TRUE(s.cellList().enabled);
  auto old = s.spanOfMoleculeAtoms().first(3);
  std::vector<Atom> trial(old.begin(), old.end());
  for (auto& atom : trial) atom.position += double3(55.0, 0.0, 0.0);
  const auto change = dipoleChange(s, trial, old);
  std::ranges::copy(trial, old.begin());
  const auto updated = s.computeTotalEnergies();
  EXPECT_NEAR(updated.moleculeMoleculeCharge - initial.moleculeMoleculeCharge, change.moleculeMoleculeCharge, 1.e-8);
  EXPECT_NEAR(updated.ewaldFourier() - initial.ewaldFourier(), change.ewaldFourier(), 1.e-8);
}

TEST(BondDipoles, SplittingParameterIndependence)
{
  System s = dipolarSystem(true);
  s.components[0].bondDipoles.push_back({1, 2, -0.19});
  s.forceField.numberOfWaveVectors = int3(21, 21, 21);
  const auto energy = [&](double alpha)
  {
    s.forceField.EwaldAlpha = alpha;
    s.precomputeTotalRigidEnergy();
    return s.computeTotalEnergies().CoulombEnergy();
  };
  const double low = energy(0.25);
  EXPECT_NEAR(low, energy(0.34), 1.e-7);
}

TEST(BondDipoles, EndpointGradients)
{
  for (bool charged : {false, true})
  {
    System s = dipolarSystem(charged);
    s.components[0].bondDipoles.push_back({0, 1, -0.17});
    s.components[0].bondDipoles.push_back({1, 2, 0.08});
    auto a = s.spanOfMoleculeAtoms();
    // A noncollinear geometry exercises both the midpoint and the normalized moment derivative.
    // The second molecule retains a charge exactly at a dipole midpoint.
    a[0].position += double3(0.31, 0.21, 0.09);
    s.precomputeTotalGradients();
    EXPECT_NEAR(s.runningEnergies.potentialEnergy(), s.computeTotalEnergies().potentialEnergy(), 1.e-7);
    double3 sum{};
    const double h = 1.e-5;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
      const auto gradient = s.spanOfMoleculeDynamics()[i].gradient;
      sum += gradient;
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        const double x = a[i].position[axis];
        a[i].position[axis] = x + h;
        const double plus = s.computeTotalEnergies().potentialEnergy();
        a[i].position[axis] = x - h;
        const double minus = s.computeTotalEnergies().potentialEnergy();
        a[i].position[axis] = x;
        EXPECT_NEAR(gradient[axis], (plus - minus) / (2 * h), 1.e-4) << i << " " << axis;
      }
    }
    EXPECT_NEAR(sum.length(), 0.0, 1.e-8);
  }
}

TEST(BondDipoles, EwaldGuestFieldMatchesUnitChargeForce)
{
  auto s = dipolarSystem(false);
  auto& ff = s.forceField;
  ff.computePolarization = true;
  ff.omitInterPolarization = false;
  ff.useEwaldGuestPolarization = true;
  for (auto& type : ff.pseudoAtoms) type.polarizability = 0.8;
  auto atoms = s.spanOfMoleculeAtoms();
  atoms[3].charge = 0.6;
  atoms[5].charge = -0.6;
  // The probe is on its own bond midpoint, where the primary-cell correction is finite.
  ff.numberOfWaveVectors = int3(21, 21, 21);
  ff.reciprocalCutOffSquared = 100.0;
  ff.reciprocalIntegerCutOffSquared = 3 * 21 * 21;
  ff.EwaldAlpha = 0.36;
  const auto initial = s.computeTotalEnergies();
  const auto field = s.spanOfMoleculeElectricField()[1];
  ASSERT_GT(field.length(), 1.e-3);
  s.computeTotalElectricField();
  EXPECT_NEAR((field - s.spanOfMoleculeElectricField()[1]).length(), 0.0, 1.e-10);
  ff.EwaldAlpha = 0.42;
  EXPECT_NEAR(initial.polarization, s.computeTotalEnergies().polarization, 1.e-7);
  EXPECT_NEAR((field - s.spanOfMoleculeElectricField()[1]).length(), 0.0, 1.e-6);

  ff.computePolarization = false;
  ff.useEwaldGuestPolarization = false;
  atoms[1].charge = 1.0;
  constexpr double h = 1.e-4;
  for (std::size_t axis = 0; axis < 3; ++axis)
  {
    auto& x = atoms[1].position[axis];
    const auto center = x;
    x = center + h;
    const auto plus = s.computeTotalEnergies().CoulombEnergy();
    x = center - h;
    const auto minus = s.computeTotalEnergies().CoulombEnergy();
    x = center;
    EXPECT_NEAR(field[axis], (minus - plus) / (2 * h), 1.e-5);
  }
}

TEST(BondDipoles, PolarizationEndpointGradients)
{
  for (int mutual : {0, 1, 2})
  for (bool moments : {false, true})
  for (bool charged : {false, true})
  for (bool fullField : {false, true})
  {
    if ((!charged && !moments) || (mutual && !fullField)) continue;
    auto s = dipolarSystem(charged, moments);
    if (moments)
    {
      s.components[0].bondDipoles.push_back({0, 1, -0.17});
      s.components[0].bondDipoles.push_back({1, 2, 0.08});
    }
    s.forceField.computePolarization = true;
    if (mutual)
    {
      s.forceField.settings.polarization.model = ForceFieldSettings::Polarization::Model::Mutual;
      if (mutual == 2) s.forceField.settings.polarization.damping = ForceFieldSettings::Polarization::Damping::TholeFull;
      s.forceField.settings.polarization.thole = mutual == 2 ? 0.012 : 0.1;
      s.forceField.settings.polarization.tolerance = 1.e-12;
    }
    s.forceField.useEwaldGuestPolarization = fullField;
    s.forceField.omitInterPolarization = false;
    for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 1.2;
    auto a = s.spanOfMoleculeAtoms();
    // A noncollinear geometry exercises both the midpoint and the normalized moment derivative.
    // The second molecule retains a charge exactly at a dipole midpoint.
    a[0].position += double3(0.31, 0.21, 0.09);
    s.precomputeTotalGradients();
    EXPECT_NEAR(s.runningEnergies.potentialEnergy(), s.computeTotalEnergies().potentialEnergy(), 1.e-7);
    double3 sum{};
    const double h = 1.e-5;
    for (std::size_t i = 0; i < a.size(); ++i)
    {
      const auto gradient = s.spanOfMoleculeDynamics()[i].gradient;
      sum += gradient;
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        const double x = a[i].position[axis];
        a[i].position[axis] = x + h;
        const double plus = s.computeTotalEnergies().potentialEnergy();
        a[i].position[axis] = x - h;
        const double minus = s.computeTotalEnergies().potentialEnergy();
        a[i].position[axis] = x;
        EXPECT_NEAR(gradient[axis], (plus - minus) / (2 * h), 1.e-4) << i << " " << axis;
      }
    }
    EXPECT_NEAR(sum.length(), 0.0, 1.e-8);
  }
}

TEST(BondDipoles, SingleBeadFourierUpdate)
{
  for (bool charged : {false, true})
  {
    System s = dipolarSystem(charged);
    for (std::size_t index : {1uz, 0uz, 2uz})
    {
      const auto initial = s.computeTotalEnergies();
      auto old = s.spanOfMoleculeAtoms().first(3);
      std::vector<Atom> trial(old.begin(), old.end());
      trial[index].position += double3(0.23, -0.17, 0.11);
      const std::array moved{index};
      const auto change = Interactions::energyDifferenceEwaldFourierMovedAtoms(
          s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.storedEik, s.trialEik, s.forceField, s.simulationBox, s.components,
          trial, old, moved);
      const auto proposed = s.trialEik.sum;
      old[index] = trial[index];
      const auto updated = s.computeTotalEnergies();
      EXPECT_NEAR(updated.ewaldFourier() - initial.ewaldFourier(), change.ewaldFourier(), 1.e-8);
      ASSERT_EQ(proposed.size(), s.storedEik.sum.size());
      for (std::size_t i = 0; i < proposed.size(); ++i)
        ASSERT_NEAR(std::abs(proposed[i] - s.storedEik.sum[i]), 0.0, 1.e-12);
      if (index == 1) s.components[0].bondDipoles.push_back({0, 1, -0.17});
    }
  }
}

TEST(BondDipoles, PartialMovesMatchCompleteMoleculeFields)
{
  for (const bool charged : {false, true})
    for (const bool reciprocal : {false, true})
    {
      SCOPED_TRACE(charged);
      SCOPED_TRACE(reciprocal);
      auto s = dipolarSystem(charged);
      s.forceField.computePolarization = true;
      s.forceField.useEwaldGuestPolarization = reciprocal;
      s.forceField.omitInterPolarization = false;
      for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 0.8;
      s.components[0].bondDipoles.push_back({0, 1, -0.17});
      s.simulationBox = SimulationBox(45, 50, 49, 1.38, 1.47, 1.59);
      s.precomputeTotalRigidEnergy();
      ASSERT_TRUE(s.rebuiltCellList().enabled);
      auto old = s.spanOfMolecule(0, 0);
      for (auto& atom : old) atom.setScalingToFractional(0.73, 1);
      const auto initial = s.computeTotalEnergies();
      const auto fields = s.electricField;
      // Either dipole can be stationary, or both can move with a shared endpoint.
      for (const auto& moved : std::array<std::vector<std::size_t>, 4>{{{1}, {2}, {0}, {2, 1}}})
      {
        std::vector<Atom> trial(old.begin(), old.end());
        for (const auto i : moved) trial[i].position += double3(0.23, -0.17, 0.11);
        const auto real = s.bondDipoleRealDifference(trial, old);
        const auto direct = s.bondDipoleRealDifference(trial, old, s.spanOfMolecule(0, 1));
        EXPECT_NEAR(real.moleculeMoleculeCharge, direct.moleculeMoleculeCharge, 1.e-10);
        const auto change = Interactions::energyDifferenceEwaldFourierMovedAtoms(
            s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.storedEik, s.trialEik, s.forceField, s.simulationBox, s.components,
            trial, old, moved);
        Interactions::PolarizationTrial polarization;
        const double directPolarization = polarization.evaluate(s, trial, old);
        EXPECT_EQ(s.electricField, fields);

        auto reference = s;
        std::ranges::copy(trial, reference.spanOfMolecule(0, 0).begin());
        const auto full = reference.computeTotalEnergies();
        EXPECT_NEAR(initial.ewaldFourier() + change.ewaldFourier(), full.ewaldFourier(), 1.e-8);
        EXPECT_NEAR(initial.polarization + directPolarization, full.polarization, 1.e-9);
        const auto expected = reference.spanOfMoleculeElectricField();
        const auto proposed = s.spanOfMoleculeElectricFieldNew();
        for (std::size_t i = 0; i < expected.size(); ++i)
          EXPECT_NEAR((proposed[i] - expected[i]).length(), 0.0, 1.e-8) << i;
      }
    }
}

TEST(BondDipoles, CellListAfterBondStretch)
{
  System s = dipolarSystem(false);
  s.simulationBox = SimulationBox(60.0, 60.0, 60.0);
  s.precomputeTotalRigidEnergy();
  auto a = s.spanOfMoleculeAtoms();
  ASSERT_TRUE(s.rebuiltCellList().enabled);
  // Move the first endpoint outside the original search radius, leaving the midpoint inside the cutoff.
  a[3].position = {17.0, 3.0, 6.5};
  a[4].position = {11.0, 3.0, 6.5};
  a[5].position = {5.0, 3.0, 6.5};
  s.cellListAtomsMoved(a.last(3));
  const auto removal = s.bondDipoleRealDifference({}, a.first(3));
  s.precomputeTotalGradients();  // direct pair sum
  const auto direct = s.runningEnergies.moleculeMoleculeCharge;
  EXPECT_GT(std::abs(direct), 1.e-5);
  EXPECT_NEAR(removal.moleculeMoleculeCharge, -direct, 1.e-10);
  EXPECT_NEAR(s.computeTotalEnergies().moleculeMoleculeCharge, direct, 1.e-10);

  // The fused trial traverses both directions. Check neutral probes, the signed old field
  // and every neighbour against a deliberately unindexed copy of the complete environment.
  s.forceField.computePolarization = true;
  s.forceField.omitInterPolarization = false;
  std::vector<Atom> trial(a.begin(), a.begin() + 3);
  trial[0].position.y += 0.4;
  const std::vector<Atom> background(a.begin(), a.end());
  std::array<double3, 3> proposed{}, previous{}, expectedNew{}, expectedOld{};
  std::array<double3, 6> delta{}, expectedDelta{};
  const auto local = s.bondDipoleRealDifference(trial, a.first(3), std::nullopt, proposed, previous, delta);
  const auto full = s.bondDipoleRealDifference(trial, a.first(3), background, expectedNew, expectedOld, expectedDelta);
  EXPECT_NEAR(local.moleculeMoleculeCharge, full.moleculeMoleculeCharge, 1.e-10);
  double norm = 0.0;
  for (std::size_t i = 0; i < proposed.size(); ++i)
  {
    EXPECT_NEAR((proposed[i] - expectedNew[i]).length(), 0.0, 1.e-10);
    EXPECT_NEAR((previous[i] - expectedOld[i]).length(), 0.0, 1.e-10);
    norm += proposed[i].length();
  }
  EXPECT_GT(norm, 1.e-6);
  for (std::size_t i = 0; i < delta.size(); ++i)
    EXPECT_NEAR((delta[i] - expectedDelta[i]).length(), 0.0, 1.e-10);
}

TEST(BondDipoles, Raspa2Reference)
{
  // Regenerate with tests/raspa2_bond_dipoles.py (RASPA2 2427b17).
  // Ewald alpha 0.30, 9 wavevectors per axis, no reciprocal sphere,
  // and a 10 A cutoff for all three real-space terms.
  System s = dipolarSystem(true);
  s.simulationBox = SimulationBox(26.0, 28.0, 30.0);
  s.forceField.reciprocalCutOffSquared = std::numeric_limits<double>::max();
  s.forceField.reciprocalIntegerCutOffSquared = 3 * 9 * 9;
  s.precomputeTotalRigidEnergy();
  const auto calculate = [&](double sign)
  {
    s.components[0].bondDipoles = {{0, 1, sign * 1.25 / Units::DebyeConversionFactor},
                                   {1, 2, -sign * 0.4 / Units::DebyeConversionFactor}};
    return s.computeTotalEnergies();
  };
  const auto compare = [&](double3 center, double3 arm, std::array<double, 3> real, std::array<double, 3> fourier)
  {
    auto atoms = s.spanOfMoleculeAtoms();
    atoms[3].position = center - arm;
    atoms[4].position = center;
    atoms[5].position = center + arm;
    // Reverse both moments to separate odd and even terms.
    const auto plus = calculate(1.0), minus = calculate(-1.0), zero = calculate(0.0);
    const auto check = [](double p, double m, double z, const std::array<double, 3>& ref)
    {
      EXPECT_NEAR(z, ref[0], 1.e-7);
      EXPECT_NEAR(0.5 * (p - m), ref[1], 1.e-7);
      EXPECT_NEAR(0.5 * (p + m) - z, ref[2], 1.e-7);
    };
    check(plus.moleculeMoleculeCharge, minus.moleculeMoleculeCharge, zero.moleculeMoleculeCharge, real);
    check(plus.ewaldFourier(), minus.ewaldFourier(), zero.ewaldFourier(), fourier);
  };
  compare({6.1, 5, 6.7}, {1.149, 0, 0},
          {0.7584061845222294, -42.09010622852003, -36.2166729716012},
          {-5.925495109422627, -27.8625766544027, -27.7307036468132});
  // Oblique across the periodic boundary, partially inside the cutoff, and reciprocal only.
  compare({24.9, 5, 6.7}, {0.6894, 0.9192, 0},
          {1.046488857851159, 26.78292382517908, 15.38775859391986},
          {12.91535677646607, 26.41302950501864, 10.14228732030746});
  compare({12.2, 3, 5}, {0.6894, 0, 0.9192},
          {-0.01618060497269643, -0.008361136814088576, 0.0006957111255631644},
          {0.4922143279727607, 1.315113835039341, 3.247170135529558});
  compare({13.9, 3, 5}, {0, 0, 1.149}, {0, 0, 0},
          {1.483885058387386, 1.371918391433411, 2.887850714859042});
}

TEST(BondDipoles, FixedFrameworkChargePairLimit)
{
  for (bool guestDipoles : {false, true})
  {
    ForceField ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
    ff.omitInterInteractions = true;
    ff.useEwaldRealSpaceTable = false;
    const auto type = static_cast<std::uint16_t>(*ff.findPseudoAtom("O"));
    const std::vector<Atom> unit = {Atom({0.96, 0.5, 0.5}, 0.0, 1.0, 0, type, 0, 0, true),
                                    Atom({0.04, 0.5, 0.5}, 0.0, 1.0, 0, type, 0, 0, true)};
    Framework host(ff, "periodic", SimulationBox(26, 26, 26), 1, unit, unit, {2, 1, 1});
    host.setBondDipoles({{0, 1, 0.31}});
    ASSERT_EQ(host.bondDipoles.size(), 2uz);
    EXPECT_NEAR(host.bondDipoles[0].position.x, 26.0, 1.e-12);
    EXPECT_NEAR(host.bondDipoles[1].position.x, 52.0, 1.e-12);
    Component c = Component::makeCO2(ff, 0, true);
    if (guestDipoles) c.bondDipoles.push_back({0, 1, -0.22});
    System s(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
    auto a = s.spanOfMoleculeAtoms();
    a[1].position = {4.7, 15.0, 14.0};
    a[0].position = a[1].position - double3(0, 0, 1.149);
    a[2].position = a[1].position + double3(0, 0, 1.149);
    const auto point = s.computeTotalEnergies();
    const auto cached = s.fixedFrameworkStoredEik.sum;
    EXPECT_GT(std::abs(point.frameworkMoleculeCharge), 1.e-3);
    EXPECT_NEAR(dipoleChange(s, {}, a).CoulombEnergy(), -point.CoulombEnergy(), 1.e-7);
    EXPECT_EQ(s.fixedFrameworkStoredEik.sum, cached);
    EXPECT_NEAR(s.computeMolecularPressure().first.totalEnergy.energy, point.potentialEnergy(), 1.e-7);
    s.precomputeTotalGradients();
    EXPECT_NEAR(s.runningEnergies.potentialEnergy(), point.potentialEnergy(), 1.e-7);
    const double gradient = s.spanOfMoleculeDynamics()[0].gradient.x;
    const double step = 1.e-5;
    a[0].position.x += step;
    const double plus = s.computeTotalEnergies().potentialEnergy();
    a[0].position.x -= 2 * step;
    const double minus = s.computeTotalEnergies().potentialEnergy();
    a[0].position.x += step;
    EXPECT_NEAR(gradient, (plus - minus) / (2 * step), 1.e-4);

    // Replace every host dipole by a neutral pair. Only host-guest Coulomb terms enter.
    s.framework->setBondDipoles({});
    const auto pair = [&](double h)
    {
      auto atoms = s.spanOfFrameworkAtoms();
      for (std::size_t i = 0; i < host.bondDipoles.size(); ++i)
      {
        const double3 center = host.bondDipoles[i].position;
        atoms[2 * i].position = center - double3(h / 2, 0, 0);
        atoms[2 * i + 1].position = center + double3(h / 2, 0, 0);
        atoms[2 * i].charge = -0.31 / h;
        atoms[2 * i + 1].charge = 0.31 / h;
      }
      s.frameworkMCCellList.invalidate();
      s.precomputeTotalRigidEnergy();
      return s.computeTotalEnergies();
    };
    const auto coarse = pair(0.02), fine = pair(0.01);
    EXPECT_NEAR(point.frameworkMoleculeCharge,
                (4.0 * fine.frameworkMoleculeCharge - coarse.frameworkMoleculeCharge) / 3.0, 1.e-5);
    EXPECT_NEAR(point.ewaldFourier(), (4.0 * fine.ewaldFourier() - coarse.ewaldFourier()) / 3.0, 1.e-5);
  }
}

TEST(BondDipoles, RigidFrameworkTrialMatchesDirectAcrossWrappedAndLocalStencils)
{
  namespace BD = Interactions::BondDipoles;
  System s = dipolarSystem(false);
  const auto atoms = s.spanOfMoleculeAtoms().first(3);
  std::vector<BD::Site> sites;
  BD::append(sites, s.components, atoms);
  for (const SimulationBox& box : {SimulationBox(21.0, 22.0, 30.0), SimulationBox(51.0, 53.0, 55.0)})
  {
    std::vector<Atom> host;
    for (std::size_t i = 0; i < 512; ++i)
    {
      const auto position = box.cell * double3(double(i % 8) / 8, double((i / 8) % 8) / 8, double(i / 64) / 8);
      host.emplace_back(position, i % 3 == 0 ? 0.0 : (i % 2 ? 0.2 : -0.2), 1.0, 0, 0, 0, false, true);
    }
    MCCellList cells;
    for (const double scaling : {1.0, 0.4})
    {
      host.front().charge = 0.7;
      host.front().scalingCoulomb = scaling;
      cells.build(host, box, s.forceField.cutOffCoulomb);
      ASSERT_TRUE(cells.enabled && cells.orthorhombic);
      for (const auto shift : {double3(), double3(-2.0, 1.0, 3.0)})
      {
        sites[0].position = atoms[1].position + box.cell * shift;
        const auto trial = BD::real<true>(s.forceField, box, host, atoms, sites, {}, {}, nullptr, &cells);
        const auto direct = BD::real<false>(s.forceField, box, host, atoms, sites, {}, {});
        EXPECT_NEAR(trial.frameworkMoleculeCharge, direct.frameworkMoleculeCharge, 1.e-8);
      }
    }
  }
}

TEST(BondDipoles, DynamicsCellListMatchesDirectSum)
{
  namespace BD = Interactions::BondDipoles;
  System s = dipolarSystem(true);
  s.components[0].bondDipoles.push_back({0, 1, -0.17});
  const SimulationBox box(45.0, 46.0, 47.0, 1.4, 1.45, 1.7);
  std::vector<Atom> atoms;
  // Include pairs across a periodic face and two dipoles sharing an endpoint.
  for (std::size_t i = 0; i < 80; ++i)
    for (Atom a : s.spanOfMoleculeAtoms().subspan(3 * (i % 2), 3))
    {
      a.position += box.cell * double3(double(i % 8) / 8, double((i / 8) % 5) / 5, double(i / 40) / 2);
      a.moleculeId = static_cast<std::uint32_t>(i);
      atoms.push_back(a);
    }
  ASSERT_TRUE(MCCellList::wouldBeEnabled(box, s.forceField.cutOffCoulomb));
  std::vector<AtomDynamics> direct(atoms.size()), local(atoms.size());
  std::vector<BD::Site> sites;
  BD::append(sites, s.components, atoms);
  const auto reference = BD::real<false>(s.forceField, box, {}, atoms, sites, atoms, sites, nullptr, nullptr,
                                         nullptr, direct);
  const auto result = BD::fullReal(s.forceField, box, s.components, {}, atoms, nullptr, local);
  EXPECT_NEAR(result.moleculeMoleculeCharge, reference.moleculeMoleculeCharge, 1.e-7);
  for (std::size_t i = 0; i < atoms.size(); ++i)
    ASSERT_NEAR((direct[i].gradient - local[i].gradient).length(), 0.0, 1.e-8) << i;
  // The next call on this thread has no cell list and fewer sites.
  const auto small = s.spanOfMoleculeAtoms();
  const auto again = BD::fullReal(s.forceField, box, s.components, {}, small);
  sites.clear();
  BD::append(sites, s.components, small);
  const auto expected = BD::real<false>(s.forceField, box, {}, small, sites, small, sites);
  EXPECT_NEAR(again.moleculeMoleculeCharge, expected.moleculeMoleculeCharge, 1.e-8);

  // Direct polarization indexes both charges and dipole centers. Alternate a direct
  // calculation with an indexed one to catch a stale grid on either path.
  for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 0.6;
  s.forceField.omitInterPolarization = false;
  const auto directPolarization = [&](std::span<const Atom> source)
  {
    std::vector<AtomDynamics> dynamics(source.size());
    std::vector<double3> field(source.size());
    sites.clear();
    BD::append(sites, s.components, source);
    return Interactions::Polarization::permanentGradient(s.forceField, box, source, dynamics, {}, sites, {}, field, {});
  };
  const auto smallEnergy = directPolarization(small);
  const auto largeEnergy = directPolarization(atoms);
  ASSERT_LT(smallEnergy, 0.0);
  ASSERT_LT(largeEnergy, 0.0);
  EXPECT_DOUBLE_EQ(directPolarization(small), smallEnergy);
  EXPECT_DOUBLE_EQ(directPolarization(atoms), largeEnergy);
}

TEST(BondDipoles, FixedFrameworkStrain)
{
  ForceField ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.automaticEwald = false;
  ff.EwaldAlpha = 0.30;
  ff.numberOfWaveVectors = int3(9, 9, 9);
  ff.useEwaldRealSpaceTable = false;
  const auto type = static_cast<std::uint16_t>(*ff.findPseudoAtom("O"));
  const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.0, 1.0, 0, type, 0, 0, true),
                                  Atom({0.04, 0.54, 0.5}, 0.0, 1.0, 0, type, 0, 0, true)};
  Component c = Component::makeCO2(ff, 0, true);
  c.bondDipoles.push_back({0, 1, -0.22});
  // Stretching along x rotates the oblique host moment while leaving the guest moment unchanged.
  const auto make = [&](double stretch)
  {
    Framework host(ff, "strain", SimulationBox(26 * stretch, 28, 30), 1, unit, unit, {1, 1, 1});
    host.setBondDipoles({{0, 1, 0.31}});
    System s(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
    auto a = s.spanOfMoleculeAtoms();
    a[1].position = {4.7 * stretch, 16, 16};
    a[0].position = a[1].position - double3(0, 0, 1.149);
    a[2].position = a[1].position + double3(0, 0, 1.149);
    return s;
  };
  const double step = 1.e-5;
  const double plus = make(1.0 + step).computeTotalEnergies().potentialEnergy();
  const double minus = make(1.0 - step).computeTotalEnergies().potentialEnergy();
  EXPECT_NEAR(make(1.0).computeMolecularPressure().second.ax, -(plus - minus) / (2 * step), 1.e-4);
}

TEST(BondDipoles, FractionalEnergyForcesAndDerivatives)
{
  for (bool charged : {false, true})
  {
    System s = dipolarSystem(charged);
    s.components[0].bondDipoles.push_back({0, 1, -0.17});
    auto a = s.spanOfMoleculeAtoms();
    const auto energy = [&](double x, double y)
    {
      for (Atom& atom : a.first(3)) atom.setScalingToFractional(x, 1);
      for (Atom& atom : a.last(3)) atom.setScalingToFractional(y, 2);
      return s.computeTotalEnergies();
    };
    const double x = 0.68, y = 0.82, h = 1.e-5;
    const auto dx = (energy(x + h, y) - energy(x - h, y)) * (0.5 / h);
    const auto dy = (energy(x, y + h) - energy(x, y - h)) * (0.5 / h);
    const auto current = energy(x, y);
    EXPECT_NEAR(current.dudlambda(x, 1), dx.potentialEnergy(), 2.e-5);
    EXPECT_NEAR(current.dudlambda(y, 2), dy.potentialEnergy(), 2.e-5);
    EXPECT_NEAR(s.computeMolecularPressure().first.totalEnergy.energy, current.potentialEnergy(), 1.e-7);
    s.precomputeTotalGradients();
    EXPECT_NEAR(s.runningEnergies.potentialEnergy(), current.potentialEnergy(), 1.e-7);
    EXPECT_NEAR(s.runningEnergies.dudlambda(x, 1), dx.potentialEnergy(), 2.e-5);
    const auto gradient = s.spanOfMoleculeDynamics()[0].gradient;
    a[0].position.x += h;
    const auto plus = s.computeTotalEnergies();
    a[0].position.x -= 2 * h;
    const auto minus = s.computeTotalEnergies();
    a[0].position.x += h;
    EXPECT_NEAR(gradient.x, (plus.potentialEnergy() - minus.potentialEnergy()) / (2 * h), 1.e-4);
    EXPECT_NEAR(energy(0.0, 0.5).CoulombEnergy(), 0.0, 1.e-10);
  }
}

TEST(BondDipoles, PolarizedFractionalDerivatives)
{
  for (auto [charged, fullField] : {std::pair{false, false}, {true, false}, {false, true}, {true, true}})
  {
    auto s = dipolarSystem(charged);
    s.components[0].bondDipoles.push_back({0, 1, -0.17});
    s.forceField.computePolarization = true;
    s.forceField.useEwaldGuestPolarization = fullField;
    s.forceField.omitInterPolarization = false;
    for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 0.8;
    auto atoms = s.spanOfMoleculeAtoms();
    for (bool sparse : {false, true})
    {
      s.forceField.pseudoAtoms[atoms.front().type].polarizability = sparse ? 0.0 : 0.8;
      for (bool shared : {false, true})
      {
        const auto energy = [&](double x)
        {
          for (auto& atom : atoms.first(3)) atom.setScalingToFractional(x, 1);
          for (auto& atom : atoms.last(3)) atom.setScalingToFractional(shared ? x : 0.84, shared ? 1 : 2);
          return s.computeTotalEnergies();
        };
        for (double x : {0.25, 0.64, 0.89})
        {
          constexpr double h = 1.e-5;
          const auto plus = energy(x + h);
          const auto minus = energy(x - h);
          s.runningEnergies = energy(x);
          const double derivative = s.currentDUdlambda(x, 1);
          EXPECT_NEAR(derivative, (plus.potentialEnergy() - minus.potentialEnergy()) / (2 * h), 2.e-5);
          EXPECT_NEAR(derivative - s.runningEnergies.dudlambda(x, 1),
                      (plus.polarization - minus.polarization) / (2 * h), 2.e-6);
          if (x > 0.5) EXPECT_LT(s.runningEnergies.polarization, 0.0);
        }
      }
    }
  }
}

TEST(BondDipoles, PolarizedPairInsertionMatchesFullFields)
{
  for (bool moments : {false, true})
  for (bool charged : {false, true})
  for (bool fullField : {false, true})
  {
    if (!charged && !moments) continue;
    auto s = dipolarSystem(charged, moments);
    s.forceField.computePolarization = true;
    s.forceField.useEwaldGuestPolarization = fullField;
    s.forceField.omitInterPolarization = false;
    for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 0.8;
    auto atoms = s.spanOfMoleculeAtoms();
    for (auto& atom : atoms) atom.setScalingToFractional(0.73, 1);
    const auto initial = s.computeTotalEnergies();
    std::vector<Atom> previous(atoms.begin(), atoms.end());
    for (auto& atom : atoms) atom.setScalingToInteger();

    System full(s.forceField, s.simulationBox, false, 300.0, 1e4, 1.0, {}, s.components, {}, {4}, 5);
    auto all = full.spanOfMoleculeAtoms();
    auto trials = all.last(6);
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
      all[i].position = atoms[i].position;
      trials[i].position = atoms[i].position + double3(-1.0, 4.1, 0.5);
      trials[i].setScalingToFractional(0.68, 1);
    }
    Interactions::TrialField fieldA, fieldB;
    std::span<double3> delta;
    auto old = std::span(previous);
    const std::array insertions{
        Interactions::FractionalInsertion{atoms.first(3), old.first(3), trials.first(3), fieldA},
        Interactions::FractionalInsertion{atoms.last(3), old.last(3), trials.last(3), fieldB}};
    const auto finalEnergy = full.computeTotalEnergies();
    s.trialEik = full.storedEik;
    const auto change = Interactions::fractionalInsertionPolarization(s, insertions, delta);
    EXPECT_NEAR(initial.polarization + change.polarization, finalEnergy.polarization, 1.e-9);
    const auto expected = full.spanOfMoleculeElectricField();
    for (std::size_t i = 0; i < atoms.size(); ++i)
    {
      EXPECT_NEAR((s.spanOfMoleculeElectricField()[i] + delta[i] - expected[i]).length(), 0.0, 1.e-9);
      const auto field = i < 3 ? fieldA.values()[i] : fieldB.values()[i - 3];
      EXPECT_NEAR((field - expected[i + 6]).length(), 0.0, 1.e-9);
    }
  }
}

TEST(BondDipoles, FractionalMoveUpdatesAllStructureFactors)
{
  for (bool charged : {false, true})
  {
    System s = dipolarSystem(charged);
    s.components[0].bondDipoles.push_back({0, 1, -0.17});
    auto a = s.spanOfMoleculeAtoms();
    auto old = a.first(3);
    for (Atom& atom : a.last(3)) atom.setScalingToFractional(0.76, 2);
    // Include a group-tagged molecule with no charges, even when its moment is switched off.
    for (const double lambda : {0.0, 0.5, 0.69, 0.81, 1.0, -1.0})
    {
      const auto initial = s.computeTotalEnergies();
      std::vector<Atom> trial(old.begin(), old.end());
      for (auto& atom : trial)
      {
        if (lambda < 0.0)
          atom.setScalingToInteger();
        else
          atom.setScalingToFractional(lambda, 1);
        if (lambda == 0.81) atom.position += double3(0.02, -0.03, 0.01);
      }
      const auto change = dipoleChange(s, trial, old);
      const auto proposed = s.trialEik;
      std::ranges::copy(trial, old.begin());
      const auto diff = s.computeTotalEnergies() - initial;
      EXPECT_NEAR(change.CoulombEnergy(), diff.CoulombEnergy(), 1.e-8);
      for (std::size_t g : {0uz, 1uz})
      {
        EXPECT_NEAR(change.dudlambdaEwald[g], diff.dudlambdaEwald[g], 1.e-8);
        EXPECT_NEAR(change.dudlambdaCharge[g], diff.dudlambdaCharge[g], 1.e-8);
        for (std::size_t i = 0; i < proposed.sum.size(); ++i)
          ASSERT_NEAR(std::abs(proposed.groups(i)[g] - s.storedEik.groups(i)[g]), 0.0, 1.e-12);
      }
    }
  }
}

TEST(BondDipoles, FractionalBatchRealDifference)
{
  System s = dipolarSystem(false);
  auto a = s.spanOfMoleculeAtoms();
  for (auto& atom : a) atom.setScalingToFractional(0.75, 1);
  const auto initial = s.computeTotalEnergies();
  std::vector<Atom> trial(a.begin(), a.end());
  for (std::size_t i = 0; i < trial.size(); ++i)
    trial[i].setScalingToFractional(i < 3 ? 0.81 : 0.64, i < 3 ? 1 : 2);
  // A collective change removes both molecules from the background. Their mutual pair must enter once.
  const auto delta = s.bondDipoleRealDifference(trial, a, std::span<const Atom>{});
  std::ranges::copy(trial, a.begin());
  const auto expected = s.computeTotalEnergies() - initial;
  EXPECT_NEAR(delta.moleculeMoleculeCharge, expected.moleculeMoleculeCharge, 1.e-9);
  for (std::size_t g : {0uz, 1uz}) EXPECT_NEAR(delta.dudlambdaCharge[g], expected.dudlambdaCharge[g], 1.e-9);
}

TEST(BondDipoles, FractionalGuestAgainstFixedDipoles)
{
  ForceField ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.omitInterInteractions = true;
  ff.useEwaldRealSpaceTable = false;
  const auto type = static_cast<std::uint16_t>(*ff.findPseudoAtom("O"));
  const std::vector<Atom> unit = {Atom({0.96, 0.5, 0.5}, 0.0, 1.0, 0, type, 0, 0, true),
                                  Atom({0.04, 0.5, 0.5}, 0.0, 1.0, 0, type, 0, 0, true)};
  Framework host(ff, "periodic", SimulationBox(26, 26, 26), 1, unit, unit, {1, 1, 1});
  host.setBondDipoles({{0, 1, 0.31}});
  Component c = Component::makeCO2(ff, 0, true);
  c.bondDipoles.push_back({0, 1, -0.22});
  System s(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
  auto a = s.spanOfMoleculeAtoms();
  a[1].position = {4.7, 15.0, 14.0};
  a[0].position = a[1].position - double3(0, 0, 1.149);
  a[2].position = a[1].position + double3(0, 0, 1.149);
  const auto full = s.computeTotalEnergies();
  const auto energy = [&](double lambda)
  {
    for (Atom& atom : a) atom.setScalingToFractional(lambda, 1);
    return s.computeTotalEnergies();
  };
  const double h = 1.e-5;
  const auto derivative = (energy(0.75 + h) - energy(0.75 - h)) * (0.5 / h);
  const auto half = energy(0.75);
  EXPECT_NEAR(half.CoulombEnergy(), 0.5 * full.CoulombEnergy(), 1.e-8);
  EXPECT_NEAR(half.dudlambda(0.75), derivative.potentialEnergy(), 1.e-5);
  const auto remove = dipoleChange(s, {}, a);
  EXPECT_NEAR(half.CoulombEnergy() + remove.CoulombEnergy(), 0.0, 1.e-8);
  EXPECT_NEAR(half.dudlambda(0.75) + remove.dudlambda(0.75), 0.0, 1.e-8);
}

TEST(BondDipoles, DirectPolarizationFromGuests)
{
  auto s = dipolarSystem(false);
  auto& ff = s.forceField;
  ff.computePolarization = true;
  ff.omitInterPolarization = false;
  auto atoms = s.spanOfMoleculeAtoms();
  for (auto& type : ff.pseudoAtoms) type.polarizability = 0.0;
  ff.pseudoAtoms[atoms[1].type].polarizability = 1.7;
  // Neutral field probes at both midpoints. Their own molecule is excluded.
  const auto point = s.computeTotalEnergies();
  const auto field = s.spanOfMoleculeElectricField();
  const auto first = field[1], second = field[4];
  EXPECT_GT(first.length(), 1.e-3);
  EXPECT_GT(second.length(), 1.e-3);
  EXPECT_NEAR(point.polarization,
              -0.5 * 1.7 / Units::CoulombicConversionFactor * (first.length_squared() + second.length_squared()),
              1.e-10);
  s.computeTotalElectricField();
  EXPECT_NEAR((first - field[1]).length(), 0.0, 1.e-10);
  EXPECT_NEAR((second - field[4]).length(), 0.0, 1.e-10);

  // The target coupling scales alpha, the source coupling scales E.
  for (auto& atom : atoms.first(3)) atom.setScalingToFractional(0.75, 1);
  const auto scaled = s.computeTotalEnergies();
  EXPECT_NEAR((first - field[1]).length(), 0.0, 1.e-10);
  EXPECT_NEAR((0.5 * second - field[4]).length(), 0.0, 1.e-10);
  EXPECT_NEAR(
      scaled.polarization,
      -0.5 * 1.7 / Units::CoulombicConversionFactor * (0.5 * first.length_squared() + 0.25 * second.length_squared()),
      1.e-10);
  ff.omitInterPolarization = true;
  const auto hostOnly = s.computeTotalEnergies();
  EXPECT_EQ(hostOnly.polarization, 0.0);
  EXPECT_NEAR(hostOnly.CoulombEnergy(), scaled.CoulombEnergy(), 1.e-9);
  ff.omitInterPolarization = false;
  ff.omitInterInteractions = true;
  EXPECT_EQ(s.computeTotalEnergies().polarization, 0.0);
  ff.omitInterInteractions = false;
  for (auto& atom : atoms.first(3)) atom.setScalingToFractional(1.0, 1);

  // Independent limit of a pair of opposite charges on each guest.
  s.components[0].bondDipoles.clear();
  const auto pair = [&](double h)
  {
    for (std::size_t i : {0uz, 3uz})
    {
      const auto axis = i == 0 ? double3(0, 0, 1) : double3(1, 0, 0);
      atoms[i].position = atoms[i + 1].position - 0.5 * h * axis;
      atoms[i + 2].position = atoms[i + 1].position + 0.5 * h * axis;
      atoms[i].charge = -0.4 / h;
      atoms[i + 2].charge = 0.4 / h;
    }
    s.computeTotalElectricField();
    return std::array{field[1], field[4]};
  };
  const auto coarse = pair(0.02), fine = pair(0.01);
  EXPECT_NEAR((first - (4.0 * fine[0] - coarse[0]) / 3.0).length(), 0.0, 1.e-7);
  EXPECT_NEAR((second - (4.0 * fine[1] - coarse[1]) / 3.0).length(), 0.0, 1.e-7);
}

TEST(BondDipoles, DirectPolarizationFromPeriodicFramework)
{
  ForceField ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.omitInterInteractions = true;
  ff.computePolarization = true;
  ff.useEwaldRealSpaceTable = false;
  const auto type = static_cast<std::uint16_t>(*ff.findPseudoAtom("O"));
  const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.25, 1.0, 0, type, 0, 0, true),
                                  Atom({0.04, 0.54, 0.5}, -0.25, 1.0, 0, type, 0, 0, true)};
  Framework host(ff, "polar", SimulationBox(26, 28, 30), 1, unit, unit, {1, 1, 1});
  host.setBondDipoles({{0, 1, -0.31}});
  auto c = Component::makeCO2(ff, 0, false);
  c.bondDipoles.push_back({0, 2, 0.17});
  for (auto& t : ff.pseudoAtoms) t.polarizability = 0;
  ff.pseudoAtoms[*ff.findPseudoAtom("C_co2")].polarizability = 1.4;
  System s(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
  auto a = s.spanOfMoleculeAtoms();
  for (double distance : {4.7, 11.9})
  {
    // At the second position only the reciprocal field reaches the probe.
    a[1].position = {distance, 16, 16};
    a[0].position = a[1].position - double3(0, 0, 1.149);
    a[2].position = a[1].position + double3(0, 0, 1.149);
    const auto energy = s.computeTotalEnergies();
    const auto field = s.spanOfMoleculeElectricField()[1];
    EXPECT_GT(field.length(), 1.e-4);
    EXPECT_NEAR(energy.polarization, -0.7 * field.length_squared() / Units::CoulombicConversionFactor, 1.e-10);
    s.computeTotalElectricField();
    EXPECT_NEAR((s.spanOfMoleculeElectricField()[1] - field).length(), 0.0, 1.e-10);

    // Probe with a unit charge. Its negative energy gradient is the field.
    s.forceField.computePolarization = false;
    EXPECT_NEAR(s.computeTotalEnergies().CoulombEnergy(), energy.CoulombEnergy(), 1.e-8);
    a[1].charge = 1.0;
    constexpr double h = 2.e-5;
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      a[1].position[axis] += h;
      const double plus = s.computeTotalEnergies().CoulombEnergy();
      a[1].position[axis] -= 2 * h;
      const double minus = s.computeTotalEnergies().CoulombEnergy();
      a[1].position[axis] += h;
      EXPECT_NEAR(field[axis], (minus - plus) / (2 * h), 3.e-5);
    }
    a[1].charge = 0.0;
    s.forceField.computePolarization = true;
  }
  EXPECT_NO_THROW(s.requireSupportedDynamicsConstraints());
  EXPECT_NO_THROW((void)s.computeMolecularPressure());
}

TEST(BondDipoles, PolarizationPreservesPermanentEwald)
{
  auto s = dipolarSystem(true);
  s.components[0].bondDipoles.push_back({0, 1, -0.17});
  for (auto& atom : s.spanOfMoleculeAtoms().first(3)) atom.setScalingToFractional(0.81, 1);
  for (auto& type : s.forceField.pseudoAtoms) type.polarizability = 0.8;
  const auto reference = s.computeTotalEnergies();
  const auto permanent = s.storedEik;
  s.forceField.computePolarization = true;
  s.forceField.omitInterPolarization = false;
  const auto actual = s.computeTotalEnergies();
  EXPECT_LT(actual.polarization, 0.0);
  EXPECT_NEAR(actual.potentialEnergy() - actual.polarization, reference.potentialEnergy(), 1.e-8);
  EXPECT_NEAR(actual.ewald_self, reference.ewald_self, 1.e-10);
  EXPECT_NEAR(actual.ewald_exclusion, reference.ewald_exclusion, 1.e-10);
  EXPECT_NEAR(actual.dudlambdaEwald[0], reference.dudlambdaEwald[0], 1.e-8);
  ASSERT_EQ(s.storedEik.size(), permanent.size());
  for (std::size_t i = 0; i < permanent.size(); ++i)
  {
    ASSERT_NEAR(std::abs(s.storedEik.sum[i] - permanent.sum[i]), 0.0, 1.e-12);
    ASSERT_NEAR(std::abs(s.storedEik.groups(i)[0] - permanent.groups(i)[0]), 0.0, 1.e-12);
  }
}

TEST(BondDipoles, DirectEwaldCallsRejectUnsupportedSources)
{
  auto s = dipolarSystem(true);
  s.computeTotalEnergies();
  const auto atoms = s.spanOfMoleculeAtoms();
  auto dynamics = s.spanOfMoleculeDynamics();
  s.forceField.computePolarization = true;
  s.forceField.omitInterPolarization = false;
  s.forceField.useEwaldGuestPolarization = true;
  s.forceField.omitInterInteractions = true;
  EXPECT_THROW(Interactions::computeEwaldFourierEnergy(
                   s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.fixedFrameworkStoredEik, s.storedEik, s.forceField,
                   s.simulationBox, s.components, s.numberOfMoleculesPerComponent, atoms),
               std::invalid_argument);
  EXPECT_THROW(Interactions::computeEwaldFourierGradient(
                   s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.trialEik, s.fixedFrameworkStoredEik, s.forceField,
                   s.simulationBox, s.components, s.numberOfMoleculesPerComponent, atoms, dynamics),
               std::invalid_argument);
}

TEST(BondDipoles, MobileFrameworkEndpointForces)
{
  for (bool mixed : {false, true})
  for (auto [hostDipoles, guestDipoles] : {std::pair{true, true}, {false, true}, {false, false}})
  for (auto [polarize, fullField, mutual] : {std::tuple{false, false, 0}, {true, false, 0},
                                              {true, true, 0}, {true, true, 1}, {true, true, 2}})
  {
    SCOPED_TRACE(testing::Message() << "mixed=" << mixed << " hostDipoles=" << hostDipoles
                                    << " polarize=" << polarize << " fullField=" << fullField);
    auto ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
    ff.useEwaldRealSpaceTable = false;
    ff.computePolarization = polarize;
    if (mutual)
    {
      ff.settings.polarization.model = ForceFieldSettings::Polarization::Model::Mutual;
      if (mutual == 2) ff.settings.polarization.damping = ForceFieldSettings::Polarization::Damping::TholeFull;
      ff.settings.polarization.thole = mutual == 2 ? 0.015 : 0.39;
      ff.settings.polarization.tolerance = 1.e-12;
    }
    ff.useEwaldGuestPolarization = fullField;
    ff.omitInterPolarization = false;
    for (auto& type : ff.pseudoAtoms) type.polarizability = 1.2;
    const auto t = static_cast<std::uint16_t>(*ff.findPseudoAtom("O"));
    const std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.25, 1.0, 0, t, 0, 0, true),
                                    Atom({0.04, 0.54, 0.5}, -0.25, 1.0, 0, t, 0, 0, true),
                                    Atom({0.17, 0.54, 0.55}, 0.23, 1.0, 0, t, 0, 0, true),
                                    Atom({0.28, 0.52, 0.57}, -0.23, 1.0, 0, t, 0, 0, true)};
    Framework host(ff, "live", SimulationBox(26, 28, 30), 1, unit, unit, {1, 1, 1});
    host.rigid = false;
    if (mixed)
      host.readGroups({{"Groups", {{{"Type", "Fixed"}, {"Atoms", {0}}},
                                   {{"Type", "Fixed"}, {"Atoms", {1}}},
                                   {{"Type", "Flexible"}, {"Atoms", {2, 3}}}}}});
    ASSERT_EQ(host.numberOfFixedAtoms(), mixed ? 2uz : 0uz);
    if (hostDipoles) host.setBondDipoles({{0, 1, -0.31}, {1, 2, 0.08}, {2, 3, 0.16}});
    auto c = Component::makeCO2(ff, 0, true);
    if (guestDipoles) c.bondDipoles.push_back({0, 2, 0.17});
    System s(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, {c}, {}, {1}, 5);
    auto a = s.spanOfMoleculeAtoms();
    a[1].position = {2.7, 19.8, 17.4};
    a[0].position = a[1].position - double3(0, 0, 1.149);
    a[2].position = a[1].position + double3(0, 0, 1.149);
    auto atoms = s.spanOfFrameworkAtoms();
    atoms[2].position.y += 0.21;
    if (!polarize)
    {
      // Transfer charge between the ligand and its central atom at constant total charge.
      s.computeTotalElectrostaticPotential();
      const auto potential = s.spanOfMoleculeElectrostaticPotential();
      const double gap = potential[0] - potential[1];
      constexpr double step = 1.e-5;
      const double q0 = a[0].charge, q1 = a[1].charge;
      const auto energyAt = [&](double delta)
      {
        a[0].charge = q0 + delta;
        a[1].charge = q1 - delta;
        return s.computeTotalEnergies().potentialEnergy();
      };
      const auto plus = energyAt(step), minus = energyAt(-step);
      EXPECT_NEAR(gap, (plus - minus) / (2 * step), 2.e-4);
      a[0].charge = q0;
      a[1].charge = q1;
    }
    s.precomputeTotalGradients();
    const double energy = s.computeTotalEnergies().potentialEnergy();
    EXPECT_NEAR(s.runningEnergies.potentialEnergy(), energy, 1.e-7);
    EXPECT_NEAR(s.computeMolecularPressure().first.totalEnergy.energy, energy, 1.e-7);
    if (polarize) EXPECT_LT(s.runningEnergies.polarization, -1.e-6);
    for (std::size_t i = 0; i < host.fixedAtomCount; ++i)
      EXPECT_EQ(s.spanOfFrameworkDynamics()[i].gradient.length_squared(), 0.0) << i;
    for (std::size_t i = host.fixedAtomCount; i < atoms.size() + a.size(); ++i)
    {
      auto& probe = i < atoms.size() ? atoms[i] : a[i - atoms.size()];
      const auto gradient = i < atoms.size() ? s.spanOfFrameworkDynamics()[i].gradient
                                             : s.spanOfMoleculeDynamics()[i - atoms.size()].gradient;
      for (std::size_t k = 0; k < 3; ++k)
      {
        const double x = probe.position[k], h = 1.e-5;
        probe.position[k] = x + h;
        const double plus = s.computeTotalEnergies().potentialEnergy();
        probe.position[k] = x - h;
        const double minus = s.computeTotalEnergies().potentialEnergy();
        probe.position[k] = x;
        EXPECT_NEAR(gradient[k], (plus - minus) / (2 * h), 2.e-4) << mixed << " " << i << " " << k;
      }
    }
  }
}

// The Fourier energy of a single ion is taken at the start of every run, whatever the charge method. It divides by
// the volume and its self term by nothing, but its prefactors hold alpha: without an Ewald sum (an alpha of nought)
// the factor exp(-k^2 / (4 alpha^2)) / k^2 and the rest are nought over nought. There is no Fourier energy then.
TEST(Ewald, the_fourier_energy_of_a_single_ion_without_an_ewald_sum_is_nought)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.automaticEwald = false;
  forceField.EwaldAlpha = 0.0;
  forceField.numberOfWaveVectors = int3(8, 8, 8);
  std::vector<std::complex<double>> eik_x, eik_y, eik_z, eik_xy;
  const double energy = Interactions::computeEwaldFourierEnergySingleIon(
      eik_x, eik_y, eik_z, eik_xy, forceField, SimulationBox(25.0, 25.0, 25.0), double3(1.0, 2.0, 3.0), 1.0);
  EXPECT_EQ(energy, 0.0);
}
