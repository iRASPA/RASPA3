#include <gtest/gtest.h>

import std;

import double3;
import double3x3;
import int3;
import atom;
import atom_dynamics;
import units;
import molecule;
import simd_quatd;
import forcefield;
import component;
import framework;
import connectivity_table;
import intra_molecular_potentials;
import bond_potential;
import pseudo_atom;
import system;
import simulationbox;
import normal_modes;
import phonon_force_constants;
import phonon_dynamical_matrix;
import phonon_kpath;

namespace
{
Atom fractionalAtom(double3 position, std::size_t type)
{
  return Atom(position, 0.0, 1.0, 0, static_cast<std::uint16_t>(type), 0, 0, true);
}

void setRigidMoleculePositions(System& system, std::size_t moleculeIndex)
{
  Molecule& molecule = system.moleculeData[moleculeIndex];
  const Component& component = system.components[molecule.componentId];
  const double3x3 rotation = double3x3::buildRotationMatrixInverse(molecule.orientation);
  for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
  {
    system.spanOfMoleculeAtoms()[molecule.atomIndex + localAtom].position =
        molecule.centerOfMassPosition + rotation * component.atoms[localAtom].position;
  }
}

// Flexible one-dimensional framework chain (a single harmonic bond wrapped across the x boundary, so
// the force constants carry a nonzero-image block) plus a flexible single-site adsorbate. Neutral and
// non-polarizable, so the real-space force constants are complete.
System makeFlexibleChainSystem()
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}, {"M", false, 16.0, 0.0, 0.0, 6, false}},
                        {{120.0, 3.4}, {100.0, 3.5}}, ForceField::MixingRule::Lorentz_Berthelot, 6.0, 6.0, 6.0, false,
                        false, false);
  const SimulationBox box(12.0, 12.0, 12.0);
  const std::size_t carbon = *forceField.findPseudoAtom("C");
  const std::size_t methaneLike = *forceField.findPseudoAtom("M");

  std::vector<Atom> frameworkAtoms{fractionalAtom({0.05, 0.5, 0.5}, carbon), fractionalAtom({0.95, 0.5, 0.5}, carbon)};
  Framework framework(forceField, "chain", box, 1, frameworkAtoms, frameworkAtoms, {1, 1, 1});
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                        std::vector<double>{1500.0, 1.2});
  framework.intraMolecularImageShifts.bonds.push_back({int3{0, 0, 0}, int3{-1, 0, 0}});

  Component molecule(forceField, "single-site", 16.0, 1.0e6, 0.011,
                     {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(methaneLike), 0, false, false)},
                     ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  molecule.rigid = false;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {framework}, {molecule}, {}, {1}, 5);
  system.spanOfMoleculeAtoms()[0].position = double3(0.6, 7.3, 6.0);  // ~1.3 A from framework atom 0
  return system;
}

// A charge-neutral gas of flexible single-atom ions (one +0.8 cation, two -0.4 anions) with Ewald
// summation enabled. Single-atom molecules have no intramolecular exclusions, so the reciprocal-space
// Ewald contribution to the dynamical matrix is complete: real-space force constants (van der Waals +
// erfc real Coulomb) plus the reciprocal Fourier term must reconstruct the full Gamma-point Hessian.
System makeChargedIonSystem()
{
  ForceField forceField({{"P", false, 15.0, 0.8, 0.0, 8, false}, {"N", false, 14.0, -0.4, 0.0, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 11.0, 11.0, 11.0, true,
                        false, true);
  const SimulationBox box(25.0, 25.0, 25.0);

  Component cation(forceField, "cation", 100.0, 1e6, 0.2,
                   {Atom({0.0, 0.0, 0.0}, 0.8, 1.0, 0, 0, 0, false, false)}, ConnectivityTable(1),
                   Potentials::IntraMolecularPotentials{}, 0, 0);
  cation.rigid = false;
  Component anion(forceField, "anion", 100.0, 1e6, 0.2,
                  {Atom({0.0, 0.0, 0.0}, -0.4, 1.0, 0, 1, 0, false, false)}, ConnectivityTable(1),
                  Potentials::IntraMolecularPotentials{}, 0, 0);
  anion.rigid = false;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {}, {cation, anion}, {}, {1, 2}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(9.4, 11.2, 12.7);   // cation
  atoms[1].position = double3(13.1, 10.3, 9.8);   // anion
  atoms[2].position = double3(11.6, 14.0, 13.2);  // anion
  return system;
}

// Two flexible bent three-site molecules (charges -0.4, +0.8, -0.4, each net neutral) with Ewald.
// Intramolecular Coulomb is fully excluded, so the reciprocal Fourier term is corrected by the
// intramolecular exclusion (folded into the real-space force constants). Mirrors the charged-pair
// system of the Ewald Hessian finite-difference test.
System makeChargedMoleculePairSystem()
{
  ForceField forceField({{"P", false, 15.0, 0.8, 0.0, 8, false}, {"N", false, 14.0, -0.4, 0.0, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 11.0, 11.0, 11.0, true,
                        false, true);
  const SimulationBox box(25.0, 25.0, 25.0);

  ConnectivityTable connectivityTable(3);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  connectivityTable[1, 2] = true;
  connectivityTable[2, 1] = true;

  Component component(forceField, "flexibleIon", 100.0, 1e6, 0.2,
                      {Atom({-0.9, 0.4, 0.1}, -0.4, 1.0, 0, 1, 0, false, false),
                       Atom({0.0, 0.0, 0.0}, 0.8, 1.0, 0, 0, 0, false, false),
                       Atom({1.0, 0.3, -0.2}, -0.4, 1.0, 0, 1, 0, false, false)},
                      connectivityTable, Potentials::IntraMolecularPotentials{}, 5, 21);
  component.rigid = false;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {}, {component}, {}, {2}, 5);
  const std::array<double3, 6> positions = {double3(9.1, 10.4, 10.1),  double3(10.0, 10.0, 10.0),
                                            double3(11.0, 10.3, 9.8),  double3(12.6, 11.9, 10.7),
                                            double3(13.5, 11.5, 10.6), double3(14.4, 11.8, 11.3)};
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t i = 0; i < positions.size(); ++i) atoms[i].position = positions[i];
  return system;
}

Atom chargedFrameworkAtom(double3 position, double charge, std::size_t type)
{
  return Atom(position, charge, 1.0, 0, static_cast<std::uint16_t>(type), 0, 0, true);
}

// A charge-neutral flexible framework (two bonded atoms +0.4/-0.4 across the x boundary, with a harmonic
// bond) plus one charged single-atom adsorbate. The bonded framework pair is a Coulomb exclusion, so the
// framework branch of the exclusion correction must be folded into the force constants; the reciprocal
// Fourier term includes the flexible framework atoms as sites.
System makeChargedFrameworkSystem()
{
  ForceField forceField({{"P", false, 15.0, 0.8, 0.0, 8, false}, {"N", false, 14.0, -0.4, 0.0, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 11.0, 11.0, 11.0, true,
                        false, true);
  const SimulationBox box(24.0, 24.0, 24.0);
  const std::size_t typeP = *forceField.findPseudoAtom("P");
  const std::size_t typeN = *forceField.findPseudoAtom("N");

  std::vector<Atom> frameworkAtoms{chargedFrameworkAtom({0.05, 0.5, 0.5}, 0.4, typeP),
                                   chargedFrameworkAtom({0.95, 0.5, 0.5}, -0.4, typeN)};
  Framework framework(forceField, "charged-chain", box, 1, frameworkAtoms, frameworkAtoms, {1, 1, 1});
  framework.rigid = false;
  framework.connectivityTable = ConnectivityTable(2);
  framework.connectivityTable[0, 1] = true;
  framework.connectivityTable[1, 0] = true;
  framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                        std::vector<double>{1500.0, 2.4});
  framework.intraMolecularImageShifts.bonds.push_back({int3{0, 0, 0}, int3{-1, 0, 0}});

  Component molecule(forceField, "ion", 30.0, 1.0e6, 0.011,
                     {Atom({0.0, 0.0, 0.0}, -0.4, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, false, false)},
                     ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  molecule.rigid = false;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {framework}, {molecule}, {}, {1}, 5);
  system.spanOfMoleculeAtoms()[0].position = double3(6.0, 14.0, 12.0);
  return system;
}

// A rigid charged framework (two fixed +0.4/-0.4 atoms) plus two flexible charged single-atom ions.
// The framework atoms carry no degrees of freedom, but their fixed charges shift each ion's self term
// through the static reciprocal structure factor.
System makeRigidChargedFrameworkSystem()
{
  ForceField forceField({{"P", false, 15.0, 0.8, 0.0, 8, false}, {"N", false, 14.0, -0.4, 0.0, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 11.0, 11.0, 11.0, true,
                        false, true);
  const SimulationBox box(24.0, 24.0, 24.0);
  const std::size_t typeP = *forceField.findPseudoAtom("P");
  const std::size_t typeN = *forceField.findPseudoAtom("N");

  std::vector<Atom> frameworkAtoms{chargedFrameworkAtom({0.25, 0.5, 0.5}, 0.4, typeP),
                                   chargedFrameworkAtom({0.75, 0.5, 0.5}, -0.4, typeN)};
  Framework framework(forceField, "rigid-charged", box, 1, frameworkAtoms, frameworkAtoms, {1, 1, 1});
  framework.rigid = true;

  Component cation(forceField, "cation", 30.0, 1.0e6, 0.011,
                   {Atom({0.0, 0.0, 0.0}, 0.4, 1.0, 0, static_cast<std::uint16_t>(typeP), 0, false, false)},
                   ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  cation.rigid = false;
  Component anion(forceField, "anion", 30.0, 1.0e6, 0.011,
                  {Atom({0.0, 0.0, 0.0}, -0.4, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, false, false)},
                  ConnectivityTable(1), Potentials::IntraMolecularPotentials{}, 0, 0);
  anion.rigid = false;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {framework}, {cation, anion}, {}, {1, 1}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  atoms[0].position = double3(6.0, 14.0, 12.0);
  atoms[1].position = double3(17.0, 9.5, 13.5);
  return system;
}

// Three rigid two-site "dumbbells" (linear, uncharged Lennard-Jones) in a periodic chain along x. Each
// molecule carries six generalized DOFs (center of mass + orientation); the linear geometry gives one
// zero-inertia rotation per molecule, so the phonon route must project the Cartesian force constants onto
// the center-of-mass/orientation coordinates and mass-weight with the inertia tensor. The nearest-neighbor
// coupling graph closes a loop with nonzero winding (0->1 and 1->2 in the home cell, 2->0 across the x
// boundary), so a single periodic image cannot be gauged away and the bands genuinely disperse.
System makeRigidMoleculeChainSystem()
{
  ForceField forceField({{"O", false, 16.0, 0.0, 0.0, 8, false}}, {{80.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 4.0, 4.0, 4.0, false, false, false);
  const SimulationBox box(9.0, 9.0, 9.0);
  const std::size_t type = *forceField.findPseudoAtom("O");

  Component dumbbell(forceField, "dumbbell", 32.0, 1.0e6, 0.02,
                     {Atom({-0.6, 0.0, 0.0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(type), 0, false, false),
                      Atom({0.6, 0.0, 0.0}, 0.0, 1.0, 0, static_cast<std::uint16_t>(type), 0, false, false)},
                     ConnectivityTable(2), Potentials::IntraMolecularPotentials{}, 0, 0);
  dumbbell.rigid = true;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {}, {dumbbell}, {}, {3}, 5);
  // The molecules are inserted with random center-of-mass positions and orientations. Pin them to a
  // deterministic chain along x whose center-of-mass separations (~3 A) are all inside the 4 A cutoff,
  // so every nearest-neighbor pair interacts regardless of the internal body-frame orientation. The
  // loop closes across the x boundary in a 9 A box (0->1 and 1->2 in the home cell, 2->0 wrapping), so
  // the coupling graph encloses a nonzero lattice vector and the bands genuinely disperse.
  const std::array<double3, 3> centersOfMass = {double3(1.5, 4.5, 4.5), double3(4.5, 5.3, 4.0),
                                                double3(7.5, 3.8, 5.0)};
  for (std::size_t moleculeIndex = 0; moleculeIndex < 3; ++moleculeIndex)
  {
    system.moleculeData[moleculeIndex].centerOfMassPosition = centersOfMass[moleculeIndex];
    system.moleculeData[moleculeIndex].orientation = simd_quatd(0.0, 0.0, 0.0, 1.0);
    setRigidMoleculePositions(system, moleculeIndex);
  }
  return system;
}

// Three rigid, charge-neutral two-site "dipoles" (+0.5 / -0.5, linear Lennard-Jones) in a periodic chain
// along x with Ewald summation enabled. Each molecule keeps six generalized DOFs, the intramolecular
// charge pair is a rigid constant (fully excluded), and the reciprocal-space Ewald term must be projected
// onto the center-of-mass/orientation coordinates like the short-ranged part. The nearest-neighbor loop
// wraps across the x boundary of the 9 A box, so the bands genuinely disperse.
System makeChargedRigidMoleculeChainSystem()
{
  ForceField forceField({{"P", false, 16.0, 0.5, 0.0, 8, false}, {"N", false, 16.0, -0.5, 0.0, 8, false}},
                        {{80.0, 3.0}, {80.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 4.0, 4.0, 4.0, false,
                        false, true);
  const SimulationBox box(9.0, 9.0, 9.0);
  const std::size_t typeP = *forceField.findPseudoAtom("P");
  const std::size_t typeN = *forceField.findPseudoAtom("N");

  Component dipole(forceField, "dipole", 32.0, 1.0e6, 0.02,
                   {Atom({-0.6, 0.0, 0.0}, 0.5, 1.0, 0, static_cast<std::uint16_t>(typeP), 0, false, false),
                    Atom({0.6, 0.0, 0.0}, -0.5, 1.0, 0, static_cast<std::uint16_t>(typeN), 0, false, false)},
                   ConnectivityTable(2), Potentials::IntraMolecularPotentials{}, 0, 0);
  dipole.rigid = true;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {}, {dipole}, {}, {3}, 5);
  const std::array<double3, 3> centersOfMass = {double3(1.5, 4.5, 4.5), double3(4.5, 5.3, 4.0),
                                                double3(7.5, 3.8, 5.0)};
  for (std::size_t moleculeIndex = 0; moleculeIndex < 3; ++moleculeIndex)
  {
    system.moleculeData[moleculeIndex].centerOfMassPosition = centersOfMass[moleculeIndex];
    system.moleculeData[moleculeIndex].orientation = simd_quatd(0.0, 0.0, 0.0, 1.0);
    setRigidMoleculePositions(system, moleculeIndex);
  }
  return system;
}

// Pin a semi-flexible molecule to its component reference geometry translated by `offset` (identity
// orientation). The rigid-group geometry is then exactly rigid, consistent with the rigid-body
// regeneration used by the group-aware derivative machinery.
void setSemiFlexibleMoleculePositions(System& system, std::size_t moleculeIndex, double3 offset)
{
  Molecule& molecule = system.moleculeData[moleculeIndex];
  const Component& component = system.components[molecule.componentId];
  for (std::size_t localAtom = 0; localAtom < molecule.numberOfAtoms; ++localAtom)
  {
    system.spanOfMoleculeAtoms()[molecule.atomIndex + localAtom].position =
        offset + component.atoms[localAtom].position;
  }
  molecule.centerOfMassPosition = offset;
  molecule.orientation = simd_quatd(0.0, 0.0, 0.0, 1.0);
}

// Turn a four-site flexible component into a semi-flexible one: a rigid bent three-site core
// (nonlinear, so all three rotations carry inertia) plus one flexible tail atom attached through the
// harmonic junction bond 2-3. Each molecule carries 9 generalized DOFs (6 rigid-body + 3 Cartesian).
void makeComponentSemiFlexible(Component& component)
{
  component.buildFragmentGraph({{0, 1, 2}});
}

// Three semi-flexible molecules (rigid bent three-site core + flexible tail atom, uncharged
// Lennard-Jones) in a periodic chain along x. The nearest-neighbor coupling loop wraps the x boundary
// of the 9 A box, so a single periodic image cannot be gauged away and the bands genuinely disperse.
System makeSemiFlexibleMoleculeChainSystem()
{
  ForceField forceField({{"O", false, 16.0, 0.0, 0.0, 8, false}}, {{80.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 4.0, 4.0, 4.0, false, false, false);
  const SimulationBox box(9.0, 9.0, 9.0);
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("O"));

  ConnectivityTable connectivityTable(4);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  connectivityTable[1, 2] = true;
  connectivityTable[2, 1] = true;
  connectivityTable[2, 3] = true;
  connectivityTable[3, 2] = true;

  Potentials::IntraMolecularPotentials potentials;
  potentials.bonds.emplace_back(std::array<std::size_t, 2>{2, 3}, BondType::Harmonic,
                                std::vector<double>{1500.0, 0.85});

  Component semiFlexible(forceField, "semi-flexible", 64.0, 1.0e6, 0.02,
                         {Atom({-0.6, 0.25, 0.0}, 0.0, 1.0, 0, type, 0, false, false),
                          Atom({0.0, -0.35, 0.0}, 0.0, 1.0, 0, type, 0, false, false),
                          Atom({0.6, 0.25, 0.0}, 0.0, 1.0, 0, type, 0, false, false),
                          Atom({1.2, -0.25, 0.35}, 0.0, 1.0, 0, type, 0, false, false)},
                         connectivityTable, potentials, 0, 0);
  makeComponentSemiFlexible(semiFlexible);

  System system(forceField, box, false, 300.0, 1e4, 1.0, {}, {semiFlexible}, {}, {3}, 5);
  const std::array<double3, 3> centersOfMass = {double3(1.5, 4.5, 4.5), double3(4.5, 5.3, 4.0),
                                                double3(7.5, 3.8, 5.0)};
  for (std::size_t moleculeIndex = 0; moleculeIndex < 3; ++moleculeIndex)
  {
    setSemiFlexibleMoleculePositions(system, moleculeIndex, centersOfMass[moleculeIndex]);
  }
  return system;
}

// Charged variant of the semi-flexible chain: the rigid core carries -0.3/+0.6/-0.3 (net neutral, the
// tail is uncharged) with Ewald summation enabled. The intramolecular exclusion pairs inside the rigid
// core are constants of the motion; their Cartesian force-constant blocks must cancel against the
// gradient-curvature term after projection onto the group degrees of freedom.
System makeChargedSemiFlexibleMoleculeChainSystem()
{
  ForceField forceField({{"N", false, 16.0, -0.3, 0.0, 8, false},
                         {"P", false, 16.0, 0.6, 0.0, 8, false},
                         {"T", false, 16.0, 0.0, 0.0, 8, false}},
                        {{80.0, 3.0}, {80.0, 3.0}, {80.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 4.0, 4.0,
                        4.0, false, false, true);
  const SimulationBox box(9.0, 9.0, 9.0);
  const std::uint16_t typeN = static_cast<std::uint16_t>(*forceField.findPseudoAtom("N"));
  const std::uint16_t typeP = static_cast<std::uint16_t>(*forceField.findPseudoAtom("P"));
  const std::uint16_t typeT = static_cast<std::uint16_t>(*forceField.findPseudoAtom("T"));

  ConnectivityTable connectivityTable(4);
  connectivityTable[0, 1] = true;
  connectivityTable[1, 0] = true;
  connectivityTable[1, 2] = true;
  connectivityTable[2, 1] = true;
  connectivityTable[2, 3] = true;
  connectivityTable[3, 2] = true;

  Potentials::IntraMolecularPotentials potentials;
  potentials.bonds.emplace_back(std::array<std::size_t, 2>{2, 3}, BondType::Harmonic,
                                std::vector<double>{1500.0, 0.85});

  Component semiFlexible(forceField, "semi-flexible-charged", 64.0, 1.0e6, 0.02,
                         {Atom({-0.6, 0.25, 0.0}, -0.3, 1.0, 0, typeN, 0, false, false),
                          Atom({0.0, -0.35, 0.0}, 0.6, 1.0, 0, typeP, 0, false, false),
                          Atom({0.6, 0.25, 0.0}, -0.3, 1.0, 0, typeN, 0, false, false),
                          Atom({1.2, -0.25, 0.35}, 0.0, 1.0, 0, typeT, 0, false, false)},
                         connectivityTable, potentials, 0, 0);
  makeComponentSemiFlexible(semiFlexible);

  System system(forceField, box, false, 300.0, 1e4, 1.0, {}, {semiFlexible}, {}, {3}, 5);
  const std::array<double3, 3> centersOfMass = {double3(1.5, 4.5, 4.5), double3(4.5, 5.3, 4.0),
                                                double3(7.5, 3.8, 5.0)};
  for (std::size_t moleculeIndex = 0; moleculeIndex < 3; ++moleculeIndex)
  {
    setSemiFlexibleMoleculePositions(system, moleculeIndex, centersOfMass[moleculeIndex]);
  }
  return system;
}
}  // namespace

TEST(phonon_dispersion, gamma_point_matches_normal_modes)
{
  System system = makeFlexibleChainSystem();

  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 9u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 9u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  // Both routines return ascending eigenvalues; at k = 0 the dynamical matrix is the mass-weighted
  // folded Hessian, so the squared frequencies must agree with the independent normal-mode analysis.
  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-7 * scale + 1e-10)
        << "mode=" << mode;
  }
}

TEST(phonon_dispersion, gamma_point_has_three_acoustic_zero_modes)
{
  System system = makeFlexibleChainSystem();
  const ForceConstants forceConstants = computeRealSpaceForceConstants(system);
  const std::vector<double> inverseSqrtMass = phononInverseSqrtMasses(system);

  const PhononModes gamma = computePhononModes(forceConstants, inverseSqrtMass, double3(0.0, 0.0, 0.0));
  ASSERT_EQ(gamma.eigenvalues.size(), 9u);

  double scale = 0.0;
  for (const double value : gamma.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  // Translational invariance of the force constants guarantees three zero-frequency acoustic modes
  // (uniform-translation eigenvectors), independent of the geometry. They need not be the lowest
  // eigenvalues away from a minimum, so count how many eigenvalues vanish.
  const auto zeroModes =
      std::ranges::count_if(gamma.eigenvalues, [&](double value) { return std::abs(value) < 1e-7 * scale; });
  EXPECT_EQ(zeroModes, 3);
}

TEST(phonon_dispersion, dynamical_matrix_is_hermitian_and_time_reversal_symmetric)
{
  System system = makeFlexibleChainSystem();
  const ForceConstants forceConstants = computeRealSpaceForceConstants(system);
  const std::vector<double> inverseSqrtMass = phononInverseSqrtMasses(system);
  const std::size_t dimension = forceConstants.dimension();

  const double3 k(0.3, 0.0, 0.0);
  const std::vector<std::complex<double>> matrix = computeDynamicalMatrix(forceConstants, inverseSqrtMass, k);
  ASSERT_EQ(matrix.size(), dimension * dimension);

  double maxHermitianError = 0.0;
  double maxMagnitude = 0.0;
  for (std::size_t row = 0; row < dimension; ++row)
  {
    for (std::size_t column = 0; column < dimension; ++column)
    {
      const std::complex<double> upper = matrix[row * dimension + column];
      const std::complex<double> lower = matrix[column * dimension + row];
      maxHermitianError = std::max(maxHermitianError, std::abs(upper - std::conj(lower)));
      maxMagnitude = std::max(maxMagnitude, std::abs(upper));
    }
  }
  ASSERT_GT(maxMagnitude, 0.0);
  EXPECT_LT(maxHermitianError, 1e-10 * maxMagnitude);

  // The nonzero image block makes the k-dependence real: at least one squared frequency must move.
  const PhononModes atK = computePhononModes(forceConstants, inverseSqrtMass, k);
  const PhononModes atGamma = computePhononModes(forceConstants, inverseSqrtMass, double3(0.0, 0.0, 0.0));
  double maxShift = 0.0;
  for (std::size_t mode = 0; mode < atK.eigenvalues.size(); ++mode)
  {
    maxShift = std::max(maxShift, std::abs(atK.eigenvalues[mode] - atGamma.eigenvalues[mode]));
  }
  EXPECT_GT(maxShift, 0.0);

  // Time-reversal symmetry: omega^2(k) = omega^2(-k).
  const PhononModes atMinusK = computePhononModes(forceConstants, inverseSqrtMass, double3(-0.3, 0.0, 0.0));
  double scale = 0.0;
  for (const double value : atK.eigenvalues) scale = std::max(scale, std::abs(value));
  for (std::size_t mode = 0; mode < atK.eigenvalues.size(); ++mode)
  {
    EXPECT_NEAR(atK.eigenvalues[mode], atMinusK.eigenvalues[mode], 1e-9 * scale + 1e-12) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, ewald_reciprocal_matrix_is_hermitian_and_nonzero)
{
  System system = makeChargedIonSystem();
  const std::vector<double> inverseSqrtMass = phononInverseSqrtMasses(system);
  const std::size_t dimension = 3 * inverseSqrtMass.size();

  const double3 k(0.35, -0.1, 0.2);
  const std::vector<std::complex<double>> reciprocal =
      computeEwaldReciprocalDynamicalMatrix(system, inverseSqrtMass, k);
  ASSERT_EQ(reciprocal.size(), dimension * dimension);

  double maxHermitianError = 0.0;
  double maxMagnitude = 0.0;
  for (std::size_t row = 0; row < dimension; ++row)
  {
    for (std::size_t column = 0; column < dimension; ++column)
    {
      const std::complex<double> upper = reciprocal[row * dimension + column];
      const std::complex<double> lower = reciprocal[column * dimension + row];
      maxHermitianError = std::max(maxHermitianError, std::abs(upper - std::conj(lower)));
      maxMagnitude = std::max(maxMagnitude, std::abs(upper));
    }
  }
  ASSERT_GT(maxMagnitude, 0.0);  // the reciprocal term must actually contribute
  EXPECT_LT(maxHermitianError, 1e-10 * maxMagnitude);

  // At k = 0 the reciprocal contribution is real (its imaginary part cancels between +/- G).
  const std::vector<std::complex<double>> atGamma =
      computeEwaldReciprocalDynamicalMatrix(system, inverseSqrtMass, double3(0.0, 0.0, 0.0));
  double maxImaginary = 0.0;
  for (const std::complex<double>& value : atGamma) maxImaginary = std::max(maxImaginary, std::abs(value.imag()));
  EXPECT_LT(maxImaginary, 1e-10 * maxMagnitude);
}

TEST(phonon_dispersion, gamma_point_with_ewald_matches_normal_modes)
{
  System system = makeChargedIonSystem();

  // computeNormalModes mass-weights the full generalized Hessian from evaluateDerivatives, which
  // already contains the Ewald Fourier + self + exclusion terms. For single-atom ions the exclusion
  // and (position-independent) self terms vanish, so the phonon route (real-space force constants +
  // reciprocal Fourier) must reproduce the same Gamma-point squared frequencies.
  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 9u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 9u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, ewald_reciprocal_shifts_gamma_frequencies)
{
  System system = makeChargedIonSystem();
  const ForceConstants forceConstants = computeRealSpaceForceConstants(system);
  const std::vector<double> inverseSqrtMass = phononInverseSqrtMasses(system);

  // Real-space-only versus real-space + reciprocal Fourier at Gamma; the long-ranged Coulomb term
  // must change the spectrum.
  const PhononModes realSpaceOnly = computePhononModes(forceConstants, inverseSqrtMass, double3(0.0, 0.0, 0.0));
  const PhononModes withReciprocal =
      computePhononModes(system, forceConstants, inverseSqrtMass, double3(0.0, 0.0, 0.0));
  ASSERT_EQ(realSpaceOnly.eigenvalues.size(), withReciprocal.eigenvalues.size());

  double maxShift = 0.0;
  for (std::size_t mode = 0; mode < realSpaceOnly.eigenvalues.size(); ++mode)
  {
    maxShift = std::max(maxShift, std::abs(realSpaceOnly.eigenvalues[mode] - withReciprocal.eigenvalues[mode]));
  }
  EXPECT_GT(maxShift, 0.0);

  // The reciprocal term preserves the three acoustic (translational) zero modes at Gamma.
  double scale = 0.0;
  for (const double value : withReciprocal.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);
  const auto zeroModes = std::ranges::count_if(withReciprocal.eigenvalues,
                                               [&](double value) { return std::abs(value) < 1e-7 * scale; });
  EXPECT_EQ(zeroModes, 3);
}

TEST(phonon_dispersion, gamma_point_with_ewald_matches_normal_modes_multi_atom_molecules)
{
  System system = makeChargedMoleculePairSystem();

  // Two three-site molecules -> 18 flexible DOFs. The intramolecular exclusion correction (folded into
  // the real-space force constants) together with the reciprocal Fourier term must reproduce the full
  // generalized Hessian used by computeNormalModes (which includes Ewald Fourier + self + exclusion).
  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 18u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 18u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, gamma_point_with_ewald_matches_normal_modes_rigid_charged_framework)
{
  System system = makeRigidChargedFrameworkSystem();

  // Two flexible ions in a fixed charged framework -> 6 flexible DOFs. The framework charges are static
  // (no rows), yet they enter each ion's reciprocal self term; the reconstruction must still match the
  // normal-mode spectrum. There is no acoustic sum rule here because the framework is fixed.
  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 6u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 6u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, gamma_point_matches_normal_modes_rigid_molecules)
{
  System system = makeRigidMoleculeChainSystem();

  // Three rigid dumbbells -> 18 generalized DOFs (3 x [center of mass + orientation]); the linear geometry
  // yields one zero-inertia rotation per molecule. computeNormalModes mass-weights the analytic
  // generalized Hessian directly; the phonon route must reproduce the same Gamma-point squared
  // frequencies by projecting the Cartesian force constants and adding the gradient-curvature term.
  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 18u);
  EXPECT_EQ(modes.discardedRotationalDofs, 3u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 18u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, rigid_molecule_dispersion_is_time_reversal_symmetric_and_k_dependent)
{
  System system = makeRigidMoleculeChainSystem();

  const std::array<double3, 3> kPath = {double3(0.0, 0.0, 0.0), double3(0.3, 0.0, 0.0), double3(-0.3, 0.0, 0.0)};
  const std::vector<PhononModes> dispersion = computePhononDispersion(system, kPath);
  ASSERT_EQ(dispersion.size(), 3u);
  for (const PhononModes& modes : dispersion) ASSERT_EQ(modes.eigenvalues.size(), 18u);

  double scale = 0.0;
  for (const double value : dispersion[1].eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  // The coupling loop encloses a nonzero lattice vector, so k must move at least one squared frequency.
  double maxShift = 0.0;
  for (std::size_t mode = 0; mode < 18u; ++mode)
  {
    maxShift = std::max(maxShift, std::abs(dispersion[1].eigenvalues[mode] - dispersion[0].eigenvalues[mode]));
  }
  EXPECT_GT(maxShift, 1e-6 * scale);

  // Time-reversal symmetry: omega^2(k) = omega^2(-k).
  for (std::size_t mode = 0; mode < 18u; ++mode)
  {
    EXPECT_NEAR(dispersion[1].eigenvalues[mode], dispersion[2].eigenvalues[mode], 1e-9 * scale + 1e-12) << "mode=" << mode;
  }
}

// A linear rigid molecule has no rotation about its axis. The metric discards it, and it stayed in the dynamical
// matrix as a branch of zero frequency at every k: a flat band in the dispersion and a peak at zero in the density
// of states that are no vibration. The dispersion along a path and the density of states leave these branches
// out; what remains are the other eigenvalues, unchanged.
TEST(phonon_dispersion, the_discarded_rotations_of_linear_molecules_are_no_bands)
{
  System system = makeRigidMoleculeChainSystem();

  const std::array<double3, 2> kPath = {double3(0.3, 0.0, 0.0), double3(0.1, 0.2, 0.4)};
  const std::vector<PhononModes> all = computePhononDispersion(system, kPath);
  const std::vector<PhononModes> bands = computePhononDispersion(system, kPath, true);
  ASSERT_EQ(all.size(), 2u);
  ASSERT_EQ(bands.size(), 2u);
  for (std::size_t index = 0; index < 2; ++index)
  {
    ASSERT_EQ(all[index].eigenvalues.size(), 18u);
    ASSERT_EQ(bands[index].eigenvalues.size(), 15u);
    double scale = 0.0;
    for (const double value : all[index].eigenvalues) scale = std::max(scale, std::abs(value));
    ASSERT_GT(scale, 0.0);

    // three eigenvalues of the full matrix are zero, away from Gamma where no acoustic mode is
    std::vector<double> kept;
    std::size_t zeros = 0;
    for (const double value : all[index].eigenvalues)
    {
      if (std::abs(value) < 1.0e-9 * scale) ++zeros;
      else kept.push_back(value);
    }
    EXPECT_EQ(zeros, 3u);
    ASSERT_EQ(kept.size(), 15u);
    for (std::size_t mode = 0; mode < 15u; ++mode)
    {
      EXPECT_NEAR(bands[index].eigenvalues[mode], kept[mode], 1.0e-9 * scale) << "index=" << index << " mode=" << mode;
    }
  }

  // the dispersion along a path and the density of states are without them
  const std::array<PhononPathNode, 2> nodes = {PhononPathNode{double3(0.0, 0.0, 0.0), "G"},
                                               PhononPathNode{double3(0.5, 0.0, 0.0), "X"}};
  const PhononDispersionResult dispersion = computePhononDispersionAlongPath(system, nodes, 4);
  for (const PhononModes& modes : dispersion.modes) EXPECT_EQ(modes.eigenvalues.size(), 15u);

  const PhononDensityOfStates dos = computePhononDensityOfStates(system, int3(3, 1, 1), 400, 2.0);
  ASSERT_GT(dos.frequency.size(), 1u);
  double integral = 0.0;
  for (const double value : dos.dos) integral += value * (dos.frequency[1] - dos.frequency[0]);
  EXPECT_NEAR(integral, 15.0, 0.05);
}

TEST(phonon_dispersion, gamma_point_matches_normal_modes_charged_rigid_molecules)
{
  System system = makeChargedRigidMoleculeChainSystem();

  // Three rigid charged dipoles -> 18 generalized DOFs. computeNormalModes mass-weights the analytic
  // generalized Hessian (real-space + Ewald Fourier + self + exclusion). The phonon route must reproduce
  // the same Gamma-point squared frequencies by adding the reciprocal-space Ewald matrix to the Cartesian
  // force constants, projecting onto the center-of-mass/orientation coordinates, and adding the
  // gradient-curvature term (whose driving gradient already includes the reciprocal force).
  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 18u);
  EXPECT_EQ(modes.discardedRotationalDofs, 3u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 18u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}

// A bent, charged rigid molecule: unlike a linear dipole it has three orientational DOFs, and the Ewald exclusion
// correction of its intramolecular pairs has to cancel exactly in the rigid-body projection.
TEST(phonon_dispersion, gamma_point_matches_normal_modes_bent_charged_rigid_molecules)
{
  ForceField forceField({{"P", false, 16.0, 0.5, 0.0, 8, false}, {"N", false, 16.0, -1.0, 0.0, 8, false}},
                        {{80.0, 3.0}, {80.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 4.0, 4.0, 4.0, true,
                        false, true);
  const SimulationBox box(9.0, 9.0, 9.0);
  Component trimer(forceField, "trimer", 48.0, 1.0e6, 0.02,
                   {Atom({-0.8, 0.0, -0.3}, 0.5, 1.0, 0, 0, 0, false, false),
                    Atom({0.0, 0.0, 0.3}, -1.0, 1.0, 0, 1, 0, false, false),
                    Atom({0.8, 0.0, -0.3}, 0.5, 1.0, 0, 0, 0, false, false)},
                   ConnectivityTable(3), Potentials::IntraMolecularPotentials{}, 0, 0);
  trimer.rigid = true;
  System system(forceField, box, false, 300.0, 1e4, 1.0, {}, {trimer}, {}, {3}, 5);
  const std::array<double3, 3> centersOfMass = {double3(1.5, 4.5, 4.5), double3(4.5, 5.3, 4.0),
                                                double3(7.5, 3.8, 5.0)};
  for (std::size_t moleculeIndex = 0; moleculeIndex < 3; ++moleculeIndex)
  {
    system.moleculeData[moleculeIndex].centerOfMassPosition = centersOfMass[moleculeIndex];
    system.moleculeData[moleculeIndex].orientation = simd_quatd(0.0, 0.0, 0.0, 1.0);
    setRigidMoleculePositions(system, moleculeIndex);
  }

  const NormalModesResult modes = computeNormalModes(system);
  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0.0, 0.0, 0.0)});
  ASSERT_EQ(dispersion[0].eigenvalues.size(), modes.numberOfModes);
  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);
  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, charged_rigid_molecule_dispersion_is_time_reversal_symmetric_and_k_dependent)
{
  System system = makeChargedRigidMoleculeChainSystem();

  const std::array<double3, 3> kPath = {double3(0.0, 0.0, 0.0), double3(0.3, 0.0, 0.0), double3(-0.3, 0.0, 0.0)};
  const std::vector<PhononModes> dispersion = computePhononDispersion(system, kPath);
  ASSERT_EQ(dispersion.size(), 3u);
  for (const PhononModes& modes : dispersion) ASSERT_EQ(modes.eigenvalues.size(), 18u);

  double scale = 0.0;
  for (const double value : dispersion[1].eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  // Both the short-ranged force constants and the reciprocal-space term carry the wrapped coupling, so k
  // must move at least one squared frequency.
  double maxShift = 0.0;
  for (std::size_t mode = 0; mode < 18u; ++mode)
  {
    maxShift = std::max(maxShift, std::abs(dispersion[1].eigenvalues[mode] - dispersion[0].eigenvalues[mode]));
  }
  EXPECT_GT(maxShift, 1e-6 * scale);

  // Time-reversal symmetry: omega^2(k) = omega^2(-k).
  for (std::size_t mode = 0; mode < 18u; ++mode)
  {
    EXPECT_NEAR(dispersion[1].eigenvalues[mode], dispersion[2].eigenvalues[mode], 1e-9 * scale + 1e-12) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, gamma_point_matches_normal_modes_semi_flexible_molecules)
{
  System system = makeSemiFlexibleMoleculeChainSystem();

  // Three semi-flexible molecules -> 27 generalized DOFs (per molecule: rigid-group center of mass +
  // orientation and one Cartesian tail atom). computeNormalModes mass-weights the group-aware analytic
  // generalized Hessian directly; the phonon route must reproduce the same Gamma-point squared
  // frequencies by projecting the Cartesian force constants of the de-grouped copy (which keeps the
  // junction bond stiffness) onto the group DOFs and adding the gradient-curvature term.
  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 27u);
  EXPECT_EQ(modes.discardedRotationalDofs, 0u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 27u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, semi_flexible_dispersion_is_time_reversal_symmetric_and_k_dependent)
{
  System system = makeSemiFlexibleMoleculeChainSystem();

  const std::array<double3, 3> kPath = {double3(0.0, 0.0, 0.0), double3(0.3, 0.0, 0.0), double3(-0.3, 0.0, 0.0)};
  const std::vector<PhononModes> dispersion = computePhononDispersion(system, kPath);
  ASSERT_EQ(dispersion.size(), 3u);
  for (const PhononModes& modes : dispersion) ASSERT_EQ(modes.eigenvalues.size(), 27u);

  double scale = 0.0;
  for (const double value : dispersion[1].eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  // The coupling loop encloses a nonzero lattice vector, so k must move at least one squared frequency.
  double maxShift = 0.0;
  for (std::size_t mode = 0; mode < 27u; ++mode)
  {
    maxShift = std::max(maxShift, std::abs(dispersion[1].eigenvalues[mode] - dispersion[0].eigenvalues[mode]));
  }
  EXPECT_GT(maxShift, 1e-6 * scale);

  // Time-reversal symmetry: omega^2(k) = omega^2(-k).
  for (std::size_t mode = 0; mode < 27u; ++mode)
  {
    EXPECT_NEAR(dispersion[1].eigenvalues[mode], dispersion[2].eigenvalues[mode], 1e-9 * scale + 1e-12) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, gamma_point_matches_normal_modes_charged_semi_flexible_molecules)
{
  System system = makeChargedSemiFlexibleMoleculeChainSystem();

  // Charged semi-flexible molecules: the reciprocal-space Ewald matrix is added to the Cartesian force
  // constants before the projection onto the group DOFs. The intramolecular exclusion pairs inside the
  // rigid core are constants of the motion; their projected force-constant blocks must cancel against
  // the gradient-curvature term, reproducing the group-aware analytic Hessian of computeNormalModes.
  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 27u);
  EXPECT_EQ(modes.discardedRotationalDofs, 0u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 27u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}

TEST(phonon_dispersion, ewald_exclusion_correction_contributes_at_gamma)
{
  // Without the intramolecular exclusion correction the reciprocal Fourier term over-counts the
  // intramolecular charge pairs, so the Gamma spectrum would not match the normal-mode analysis. This
  // guards that computeRealSpaceForceConstants actually folds in the exclusion for multi-atom molecules
  // by checking the reciprocal term is nonzero and the reconstruction is complete (covered above).
  System system = makeChargedMoleculePairSystem();
  const std::vector<double> inverseSqrtMass = phononInverseSqrtMasses(system);
  const std::vector<std::complex<double>> reciprocal =
      computeEwaldReciprocalDynamicalMatrix(system, inverseSqrtMass, double3(0.0, 0.0, 0.0));
  double maxMagnitude = 0.0;
  for (const std::complex<double>& value : reciprocal) maxMagnitude = std::max(maxMagnitude, std::abs(value));
  EXPECT_GT(maxMagnitude, 0.0);
}

TEST(phonon_dispersion, kpath_samples_segments_with_labels_and_monotonic_coordinate)
{
  const SimulationBox box(12.0, 12.0, 12.0);
  const std::array<PhononPathNode, 3> nodes = {PhononPathNode{double3(0.0, 0.0, 0.0), "G"},
                                               PhononPathNode{double3(0.5, 0.0, 0.0), "X"},
                                               PhononPathNode{double3(0.5, 0.5, 0.0), "M"}};

  const std::size_t pointsPerSegment = 10;
  const std::vector<PhononKPoint> path = buildPhononKPath(nodes, pointsPerSegment, box);

  // One shared start node plus pointsPerSegment per segment.
  ASSERT_EQ(path.size(), 1u + 2u * pointsPerSegment);

  // Endpoints carry their labels; the path coordinate starts at zero and never decreases.
  EXPECT_EQ(path.front().label, "G");
  EXPECT_EQ(path[pointsPerSegment].label, "X");
  EXPECT_EQ(path.back().label, "M");
  EXPECT_DOUBLE_EQ(path.front().pathCoordinate, 0.0);
  for (std::size_t index = 1; index < path.size(); ++index)
  {
    EXPECT_GE(path[index].pathCoordinate, path[index - 1].pathCoordinate) << "index=" << index;
  }
  EXPECT_GT(path.back().pathCoordinate, 0.0);

  // Interior nodes are unlabeled and the fractional coordinate interpolates linearly along a segment.
  EXPECT_TRUE(path[3].label.empty());
  EXPECT_NEAR(path[5].kFractional.x, 0.25, 1e-12);  // halfway along G->X
  EXPECT_NEAR(path[5].kFractional.y, 0.0, 1e-12);
}

TEST(phonon_dispersion, dispersion_along_path_matches_pointwise_and_gamma_normal_modes)
{
  System system = makeFlexibleChainSystem();

  const std::array<PhononPathNode, 2> nodes = {PhononPathNode{double3(0.0, 0.0, 0.0), "G"},
                                               PhononPathNode{double3(0.5, 0.0, 0.0), "X"}};
  const std::size_t pointsPerSegment = 8;
  const PhononDispersionResult dispersion = computePhononDispersionAlongPath(system, nodes, pointsPerSegment);

  ASSERT_EQ(dispersion.path.size(), 1u + pointsPerSegment);
  ASSERT_EQ(dispersion.modes.size(), dispersion.path.size());
  for (const PhononModes& modes : dispersion.modes) ASSERT_EQ(modes.eigenvalues.size(), 9u);

  // The first path point is Gamma, which must reproduce the independent normal-mode spectrum.
  const NormalModesResult gamma = computeNormalModes(system);
  double scale = 0.0;
  for (const double value : gamma.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);
  for (std::size_t mode = 0; mode < gamma.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion.modes.front().eigenvalues[mode], gamma.eigenvalues[mode], 1e-7 * scale + 1e-10)
        << "mode=" << mode;
  }

  // The along-path modes must agree with a direct pointwise evaluation at the same k-points.
  std::vector<double3> kPoints;
  for (const PhononKPoint& point : dispersion.path) kPoints.push_back(point.kFractional);
  const std::vector<PhononModes> pointwise = computePhononDispersion(system, kPoints);
  ASSERT_EQ(pointwise.size(), dispersion.modes.size());
  for (std::size_t index = 0; index < pointwise.size(); ++index)
  {
    for (std::size_t mode = 0; mode < 9u; ++mode)
    {
      EXPECT_DOUBLE_EQ(dispersion.modes[index].eigenvalues[mode], pointwise[index].eigenvalues[mode])
          << "index=" << index << " mode=" << mode;
    }
  }
}

TEST(phonon_dispersion, gamma_point_with_ewald_matches_normal_modes_charged_flexible_framework)
{
  System system = makeChargedFrameworkSystem();

  // Two flexible framework atoms + one adsorbate ion -> 9 flexible DOFs. The framework bonded pair is a
  // Coulomb exclusion, so the framework exclusion correction (folded into the force constants) plus the
  // reciprocal Fourier term must reproduce the full generalized Hessian used by computeNormalModes.
  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 9u);

  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), 9u);

  double scale = 0.0;
  for (const double value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);

  for (std::size_t mode = 0; mode < modes.numberOfModes; ++mode)
  {
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], modes.eigenvalues[mode], 1e-6 * scale + 1e-10) << "mode=" << mode;
  }
}


namespace
{
// The ions of 'makeChargedIonSystem' in a cell of 16 Å, repeated 'copies' times along x.
System makeChargedIonCrystal(std::size_t copies)
{
  ForceField forceField({{"P", false, 15.0, 0.8, 0.0, 8, false}, {"N", false, 14.0, -0.4, 0.0, 8, false}},
                        {{60.0, 3.0}, {40.0, 3.2}}, ForceField::MixingRule::Lorentz_Berthelot, 7.5, 7.5, 7.5, true,
                        false, true);
  const double edge = 16.0;
  const SimulationBox box(edge * static_cast<double>(copies), edge, edge);

  Component cation(forceField, "cation", 100.0, 1e6, 0.2,
                   {Atom({0.0, 0.0, 0.0}, 0.8, 1.0, 0, 0, 0, false, false)}, ConnectivityTable(1),
                   Potentials::IntraMolecularPotentials{}, 0, 0);
  cation.rigid = false;
  Component anion(forceField, "anion", 100.0, 1e6, 0.2,
                  {Atom({0.0, 0.0, 0.0}, -0.4, 1.0, 0, 1, 0, false, false)}, ConnectivityTable(1),
                  Potentials::IntraMolecularPotentials{}, 0, 0);
  anion.rigid = false;

  System system(forceField, box, false, 300.0, 1e4, 1.0, {}, {cation, anion}, {}, {copies, 2 * copies}, 5);
  std::span<Atom> atoms = system.spanOfMoleculeAtoms();
  for (std::size_t copy = 0; copy < copies; ++copy)
  {
    const double3 shift(edge * static_cast<double>(copy), 0.0, 0.0);
    atoms[copy].position = double3(5.4, 7.2, 8.7) + shift;
    atoms[copies + 2 * copy].position = double3(9.1, 6.3, 5.8) + shift;
    atoms[copies + 2 * copy + 1].position = double3(7.6, 10.0, 9.2) + shift;
  }
  return system;
}
}  // namespace

// A cell doubled along x has at Gamma the modes of the single cell at k = 0 and at k = (1/2, 0, 0) together. With
// Ewald charges that holds only with the G = 0 term of the reciprocal sum, which off Gamma is at q = k and is not
// nought: it was skipped along with the self term of G = 0, and the single cell at the zone boundary had modes the
// doubled cell does not.
TEST(phonon_dispersion, a_doubled_cell_with_ewald_folds_the_zone_boundary_onto_gamma)
{
  System single = makeChargedIonCrystal(1);
  System doubled = makeChargedIonCrystal(2);
  // the same splitting of the sum in both cells
  ASSERT_NEAR(single.forceField.EwaldAlpha, doubled.forceField.EwaldAlpha, 1e-12);

  const std::vector<PhononModes> primitive =
      computePhononDispersion(single, std::array<double3, 2>{double3(0.0, 0.0, 0.0), double3(0.5, 0.0, 0.0)});
  const std::vector<PhononModes> folded = computePhononDispersion(doubled, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(primitive.size(), 2u);
  ASSERT_EQ(folded.size(), 1u);
  ASSERT_EQ(folded[0].eigenvalues.size(), 18u);

  std::vector<double> together = primitive[0].eigenvalues;
  together.insert(together.end(), primitive[1].eigenvalues.begin(), primitive[1].eigenvalues.end());
  std::ranges::sort(together);
  std::vector<double> reference = folded[0].eigenvalues;
  std::ranges::sort(reference);
  ASSERT_EQ(together.size(), reference.size());

  double scale = 0.0;
  for (const double value : reference) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);
  for (std::size_t mode = 0; mode < reference.size(); ++mode)
  {
    EXPECT_NEAR(together[mode], reference[mode], 1e-4 * scale) << "mode=" << mode;
  }
}

namespace
{
// A flexible chain of five atoms, bonded 1.4 A apart along the cell of 8 A, whose two ends meet through the cell
// boundary: 5.6 A apart inside the cell, 2.4 A apart at the nearest image, which is where the van der Waals pair
// of the two ends is taken. With the bonds that closes a ring around the cell. 'copies' cells along x. With a
// cutoff of 3 A no other pair of the chain is in range, the pair of the ends is out of range inside one molecule
// of the doubled cell, and the same contact is there between the two molecules.
System makeChainThroughTheBoundary(std::size_t copies)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 2.2}},
                        ForceField::MixingRule::Lorentz_Berthelot, 3.0, 3.0, 3.0, false, false, false);
  const double edge = 8.0;
  const SimulationBox box(edge * static_cast<double>(copies), 9.0, 9.0);
  const std::uint16_t carbon = static_cast<std::uint16_t>(*forceField.findPseudoAtom("C"));

  const std::array<double3, 5> chain = {double3(1.0, 3.0, 3.0), double3(2.4, 3.2, 3.1), double3(3.8, 3.0, 2.9),
                                        double3(5.2, 3.2, 3.0), double3(6.6, 3.1, 3.2)};
  ConnectivityTable connectivity(5);
  Potentials::IntraMolecularPotentials potentials{};
  std::vector<Atom> definedAtoms;
  for (std::size_t atom = 0; atom < 5; ++atom)
  {
    definedAtoms.emplace_back(chain[atom] - chain[0], 0.0, 1.0, 0, carbon, 0, false, false);
    if (atom == 0) continue;
    connectivity[atom - 1, atom] = true;
    connectivity[atom, atom - 1] = true;
    potentials.bonds.emplace_back(std::array<std::size_t, 2>{atom - 1, atom}, BondType::Harmonic,
                                  std::vector<double>{1500.0, 1.4});
  }
  const Component molecule(forceField, "chain-through-the-boundary", 100.0, 1.0e6, 0.2, definedAtoms, connectivity,
                           potentials, 0, 0);

  std::vector<double3> positions;
  for (std::size_t copy = 0; copy < copies; ++copy)
  {
    for (const double3& position : chain) positions.push_back(position + double3(edge * static_cast<double>(copy), 0.0, 0.0));
  }
  return System(forceField, box, false, 300.0, 1e4, 1.0, {}, {molecule}, {positions}, {0}, 5);
}
}  // namespace

// The non-bonded pairs inside a molecule are taken at the nearest image of the pair. In a molecule longer than half
// the cell that is the copy of the partner a lattice vector away, and the coupling belongs in the force constants
// of that image, where it takes its phase off Gamma. It was filed under the home image with the bonded terms, and
// took none: the ring the chain closes around the cell was a ring inside it. A cell doubled along x, where the
// same contact is between two molecules, has at Gamma the modes of the single cell at k = 0 and at
// k = (1/2, 0, 0) together.
TEST(phonon_dispersion, a_pair_inside_a_molecule_through_the_boundary_takes_its_phase)
{
  System single = makeChainThroughTheBoundary(1);
  System doubled = makeChainThroughTheBoundary(2);
  ASSERT_FALSE(single.components[0].rigid);

  const std::vector<PhononModes> primitive =
      computePhononDispersion(single, std::array<double3, 2>{double3(0.0, 0.0, 0.0), double3(0.5, 0.0, 0.0)});
  const std::vector<PhononModes> folded = computePhononDispersion(doubled, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(primitive.size(), 2u);
  ASSERT_EQ(folded.size(), 1u);
  ASSERT_EQ(primitive[0].eigenvalues.size(), 15u);
  ASSERT_EQ(folded[0].eigenvalues.size(), 30u);

  std::vector<double> together = primitive[0].eigenvalues;
  together.insert(together.end(), primitive[1].eigenvalues.begin(), primitive[1].eigenvalues.end());
  std::ranges::sort(together);
  std::vector<double> reference = folded[0].eigenvalues;
  std::ranges::sort(reference);

  double scale = 0.0;
  for (const double value : reference) scale = std::max(scale, std::abs(value));
  ASSERT_GT(scale, 0.0);
  for (std::size_t mode = 0; mode < reference.size(); ++mode)
  {
    EXPECT_NEAR(together[mode], reference[mode], 1e-8 * scale) << "mode=" << mode;
  }

  // the contact of the ends is what carries the phase: the zone boundary is not Gamma
  double difference = 0.0;
  for (std::size_t mode = 0; mode < 15u; ++mode)
  {
    difference = std::max(difference, std::abs(primitive[1].eigenvalues[mode] - primitive[0].eigenvalues[mode]));
  }
  EXPECT_GT(difference, 1e-4 * scale);
}

namespace
{
System dipoleCrystal(std::size_t copies, bool moments = true)
{
  const auto pair = makeChargedMoleculePairSystem();
  auto component = pair.components[0];
  if (moments) component.bondDipoles = {{0, 1, -0.21}, {2, 1, -0.32}};
  System system(pair.forceField, SimulationBox(25.0 * static_cast<double>(copies), 25, 25), false, 300.0, 1.e4, 1.0, {},
                {component}, {}, {2 * copies}, 5);
  auto atoms = system.spanOfMoleculeAtoms();
  // Nearest contact is through the x face. The two directions have distinct
  // complex phases at k = 1/3, testing the sign of the periodic image.
  for (std::size_t c = 0; c < copies; ++c)
    for (std::size_t i = 0; i < 6; ++i)
      atoms[6 * c + i].position =
          pair.spanOfMoleculeAtoms()[i].position + double3(25.0 * static_cast<double>(c) + (i < 3 ? -8.0 : 7.5), 0, 0);

  // Match exactly the reciprocal shells of the cell and its repetitions.
  auto& ff = system.forceField;
  ff.automaticEwald = false;
  ff.useEwaldRealSpaceTable = false;
  ff.EwaldAlpha = 0.27;
  ff.numberOfWaveVectors = int3(5 * static_cast<int>(copies), 5, 5);
  ff.reciprocalCutOffSquared = 100.0;
  ff.reciprocalIntegerCutOffSquared = 1000;
  system.precomputeTotalRigidEnergy();
  return system;
}

auto dipoleMatrix(const System& system, double3 k)
{
  const auto weights = phononInverseSqrtMasses(system);
  auto matrix = computeDynamicalMatrix(computeRealSpaceForceConstants(system), weights, k);
  const auto reciprocal = computeEwaldReciprocalDynamicalMatrix(system, weights, k);
  for (std::size_t i = 0; i < matrix.size(); ++i) matrix[i] += reciprocal[i];
  return matrix;
}

void checkDipoleDispersion(const System& system)
{
  const auto modes = computeNormalModes(system);
  const double3 k(0.27, -0.16, 0.07);
  const auto path = computePhononDispersion(system, std::array<double3, 4>{{{}, k, -k, k + double3(1, 0, 0)}});
  ASSERT_EQ(path.size(), 4uz);
  ASSERT_EQ(path[0].eigenvalues.size(), modes.eigenvalues.size());
  double scale = 1.0;
  for (const auto value : modes.eigenvalues) scale = std::max(scale, std::abs(value));
  for (std::size_t i = 0; i < modes.numberOfModes; ++i)
  {
    EXPECT_NEAR(path[0].eigenvalues[i], modes.eigenvalues[i], 1.e-8 * scale) << i;
    EXPECT_NEAR(path[1].eigenvalues[i], path[2].eigenvalues[i], 1.e-9 * scale) << i;
    EXPECT_NEAR(path[1].eigenvalues[i], path[3].eigenvalues[i], 1.e-9 * scale) << i;
  }
}
}  // namespace

TEST(BondDipoles, PhononDispersion)
{
  auto flexible = dipoleCrystal(1);
  checkDipoleDispersion(flexible);
  auto rigid = makeChargedRigidMoleculeChainSystem();
  rigid.components[0].bondDipoles = {{0, 1, -0.23}};
  checkDipoleDispersion(rigid);
  auto semi = makeChargedSemiFlexibleMoleculeChainSystem();
  semi.components[0].bondDipoles = {{0, 1, -0.23}, {2, 3, 0.19}};
  checkDipoleDispersion(semi);
}

TEST(BondDipoles, FixedFrameworkPhonons)
{
  auto system = makeRigidChargedFrameworkSystem();
  system.framework->setBondDipoles({{0, 1, 0.31}});
  system.precomputeTotalRigidEnergy();
  checkDipoleDispersion(system);
  system.forceField.omitInterInteractions = true;
  checkDipoleDispersion(system);
  const auto origin = dipoleMatrix(system, {});
  const auto boundary = dipoleMatrix(system, {0.5, 0, 0});
  for (std::size_t i = 0; i < origin.size(); ++i) EXPECT_NEAR(std::abs(origin[i] - boundary[i]), 0.0, 1.e-10);

  system.forceField.omitInterInteractions = false;
  system.forceField.computePolarization = true;
  system.forceField.omitInterPolarization = false;
  system.forceField.useEwaldGuestPolarization = true;
  for (auto& type : system.forceField.pseudoAtoms) type.polarizability = 0.8;
  checkDipoleDispersion(system);
}

TEST(BondDipoles, PhononAcousticSumAndSymmetry)
{
  auto system = dipoleCrystal(1);
  for (auto& atom : system.spanOfMoleculeAtoms()) atom.charge = 0;
  const auto weights = phononInverseSqrtMasses(system);
  const auto gamma = dipoleMatrix(system, {});
  const double3 k(0.21, 0.13, -0.32);
  const auto plus = dipoleMatrix(system, k), minus = dipoleMatrix(system, -k);
  const auto n = 3 * weights.size();
  for (std::size_t row = 0; row < n; ++row)
  {
    std::array<std::complex<double>, 3> sum{};
    for (std::size_t col = 0; col < n; ++col)
    {
      const auto i = row * n + col;
      sum[col % 3] += gamma[i] / weights[col / 3];
      EXPECT_NEAR(std::abs(plus[i] - std::conj(plus[col * n + row])), 0.0, 1.e-9);
      EXPECT_NEAR(std::abs(plus[i] - std::conj(minus[i])), 0.0, 1.e-9);
    }
    for (const auto value : sum) EXPECT_NEAR(std::abs(value), 0.0, 1.e-8);
  }
}

TEST(BondDipoles, PhononMacroscopicField)
{
  auto system = dipoleCrystal(1);
  auto atoms = system.spanOfMoleculeAtoms();
  for (auto& atom : atoms) atom.charge = 0;
  // Isolate G = 0: a wave along x probes the change of mu_x when endpoint
  // zero moves along y. The term has a finite limit but vanishes at Gamma.
  system.forceField.reciprocalCutOffSquared = 0.01;
  const auto weights = phononInverseSqrtMasses(system);
  const auto gamma = computeEwaldReciprocalDynamicalMatrix(system, weights, {});
  const auto limit = computeEwaldReciprocalDynamicalMatrix(system, weights, {1.e-9, 0, 0});
  const auto bond = atoms[1].position - atoms[0].position;
  const double derivative =
      system.components[0].bondDipoles[0].magnitude * bond.x * bond.y / (bond.length_squared() * bond.length());
  const double expected = 4 * std::numbers::pi * Units::CoulombicConversionFactor / system.simulationBox.volume *
                          derivative * derivative * weights[0] * weights[0];
  const std::size_t yy = 3 * weights.size() + 1;
  EXPECT_GT(expected, 0.0);
  EXPECT_EQ(std::abs(gamma[yy]), 0.0);
  EXPECT_NEAR(limit[yy].real(), expected, 1.e-10 * expected);
}

static System dipoleFrameworkCrystal(int copies, bool guests, bool moments)
{
  auto pair = makeChargedMoleculePairSystem();
  auto& ff = pair.forceField;
  std::vector<Atom> unit = {Atom({0.96, 0.46, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true),
                                  Atom({0.04, 0.54, 0.5}, 0.0, 1.0, 0, 1, 0, 0, true),
                                  Atom({0.19, 0.47, 0.5}, 0.0, 1.0, 0, 1, 0, 0, true)};
  if (guests)
  {
    unit[0].charge = 0.3;
    unit[1].charge = -0.3;
  }
  Framework host(ff, "crystal", SimulationBox(25, 25, 25), 1, unit, unit, {copies, 1, 1});
  host.rigid = false;
  if (moments) host.setBondDipoles({{0, 1, 0.24}, {1, 2, -0.13}});
  System system(ff, std::nullopt, false, 300.0, 1.e4, 1.0, {host}, pair.components, {}, {guests ? static_cast<std::size_t>(copies) : 0uz}, 5);
  if (guests)
    for (std::size_t i = 0; i < system.spanOfMoleculeAtoms().size(); ++i)
      system.spanOfMoleculeAtoms()[i].position =
          pair.spanOfMoleculeAtoms()[i % 3].position + double3(25.0 * static_cast<double>(i / 3) - 7.0, 7.5, 2.8);
  system.forceField.automaticEwald = false;
  system.forceField.useEwaldRealSpaceTable = false;
  system.forceField.EwaldAlpha = 0.27;
  system.forceField.numberOfWaveVectors = int3(5 * copies, 5, 5);
  system.forceField.reciprocalCutOffSquared = 100.0;
  system.forceField.reciprocalIntegerCutOffSquared = 1000;
  system.precomputeTotalRigidEnergy();
  return system;
}

static void checkDipoleSupercell(bool polarize, bool framework = false, bool fullField = false, bool moments = true)
{
  auto primitive = framework ? dipoleFrameworkCrystal(1, polarize, moments) : dipoleCrystal(1, moments);
  auto supercell = framework ? dipoleFrameworkCrystal(3, polarize, moments) : dipoleCrystal(3, moments);
  if (polarize)
    for (auto* s : {&primitive, &supercell})
    {
      s->forceField.computePolarization = true;
      s->forceField.omitInterPolarization = false;
      s->forceField.useEwaldGuestPolarization = fullField;
      for (auto& type : s->forceField.pseudoAtoms) type.polarizability = 0.8;
    }
  if (polarize && framework)
  {
    EXPECT_LT(primitive.computeTotalEnergies().polarization, -1.e-6);
    checkDipoleDispersion(primitive);
  }
  const auto matrix = dipoleMatrix(primitive, {1.0 / 3.0, 0, 0});
  const auto weights = phononInverseSqrtMasses(primitive);
  const auto n = 3 * weights.size();
  constexpr double h = 2.e-5;
  // Independently displace successive cells by the real and imaginary parts
  // of the Bloch wave. Read the central difference of the MD gradients in
  // the home cell, including the forces from rotating normalized moments.
  for (std::size_t col = 0; col < n; ++col)
    for (bool imaginary : {false, true})
    {
      auto gradient = [&](double step)
      {
        auto displaced = supercell;
        for (std::size_t cell = 0; cell < 3; ++cell)
        {
          const double angle = 2 * std::numbers::pi * static_cast<double>(cell) / 3.0;
          const auto nf = primitive.spanOfFrameworkAtoms().size();
          const bool host = col / 3 < nf;
          auto atoms = host ? displaced.spanOfFrameworkAtoms() : displaced.spanOfMoleculeAtoms();
          const auto local = host ? col / 3 : col / 3 - nf;
          atoms[cell * (atoms.size() / 3) + local].position[col % 3] +=
              step * (imaginary ? std::sin(angle) : std::cos(angle));
        }
        displaced.precomputeTotalGradients();
        std::vector<double> result(n);
        const auto nf = primitive.spanOfFrameworkAtoms().size();
        for (std::size_t row = 0; row < n; ++row)
          result[row] = row / 3 < nf ? displaced.spanOfFrameworkDynamics()[row / 3].gradient[row % 3]
                                     : displaced.spanOfMoleculeDynamics()[row / 3 - nf].gradient[row % 3];
        return result;
      };
      const auto plus = gradient(h), minus = gradient(-h);
      for (std::size_t row = 0; row < n; ++row)
      {
        const double expected = (plus[row] - minus[row]) * weights[row / 3] * weights[col / 3] / (2 * h);
        const auto value = matrix[row * n + col];
        EXPECT_NEAR(imaginary ? value.imag() : value.real(), expected, 2.e-6 * std::max(1.0, std::abs(expected)))
            << row << " " << col << " imaginary=" << imaginary;
      }
    }
}

TEST(polarization_phonon, charge_only_supercell_finite_differences)
{
  checkDipoleSupercell(true, false, true, false);
  checkDipoleSupercell(true, true, false, false);
  checkDipoleSupercell(true, true, true, false);
}

TEST(BondDipoles, EwaldGuestPhononSupercellFiniteDifferences)
{
  checkDipoleSupercell(true, false, true);
  checkDipoleSupercell(true, true, true);
}

TEST(BondDipoles, PhononSupercellFiniteDifferences) { checkDipoleSupercell(false); }

TEST(BondDipoles, PolarizationPhononSupercellFiniteDifferences) { checkDipoleSupercell(true); }

TEST(BondDipoles, MobileFrameworkPhononSupercellFiniteDifferences) { checkDipoleSupercell(false, true); }

TEST(BondDipoles, PolarizedMobileFrameworkPhononSupercellFiniteDifferences) { checkDipoleSupercell(true, true); }

// Each mode enters the density of states as a Gaussian of unit area. Its value at the centre of a bin stood in for
// its mean over the bin, which holds only for a broadening well above the bin width: below it a mode on a centre
// counted for the bin width over sqrt(2 pi) sigma, many times one, and a mode between two centres for nothing. The
// bins now take the integral of the Gaussian between their edges, and the density integrates to the number of
// branches whatever the broadening (but for the tails beyond the padded range, 0.1 percent of the outermost modes).
TEST(phonon_dispersion, density_of_states_keeps_its_norm_for_a_broadening_below_the_bin_width)
{
  const System system = makeFlexibleChainSystem();
  const std::vector<PhononModes> gamma =
      computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)}, /*withoutDiscardedRotations=*/true);
  ASSERT_EQ(gamma.size(), 1u);
  const double branches = static_cast<double>(gamma.front().eigenvalues.size());
  ASSERT_GT(branches, 0.0);

  for (const double broadening : {1.0e-4, 1.0e-2, 0.3, 5.0})
  {
    const PhononDensityOfStates dos = computePhononDensityOfStates(system, int3(3, 1, 1), 60, broadening);
    ASSERT_EQ(dos.frequency.size(), 60u);
    const double binWidth = dos.frequency[1] - dos.frequency[0];
    double integral = 0.0;
    for (const double value : dos.dos)
    {
      EXPECT_GE(value, 0.0);
      integral += value * binWidth;
    }
    EXPECT_NEAR(integral, branches, 0.02) << "broadening " << broadening << ", bin width " << binWidth;
  }

  // (from its bits: the build may assume that there are no infinities, and hands on whatever it likes for one
  // written as such)
  const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
  EXPECT_THROW(computePhononDensityOfStates(system, int3(1, 1, 1), 60, infinite), std::invalid_argument);
}

// The force constants have no term for the forces of the MBX library: the phonons of an MBX system came back as
// those of its bonded terms and its framework alone. Each of the routes refuses it and says what there is instead.
// (Settings without an engine: nothing is evaluated.)
TEST(phonon_dispersion, an_mbx_system_has_no_force_constants_and_is_refused_by_every_route)
{
  const std::vector<double3> path{double3(0.0, 0.0, 0.0), double3(0.5, 0.0, 0.0)};
  const auto refuses = [](const auto& route, const std::string& name)
  {
    try
    {
      route();
      ADD_FAILURE() << name << " took an MBX system";
    }
    catch (const std::runtime_error& error)
    {
      EXPECT_NE(std::string_view(error.what()).find("an MBX system is not supported"), std::string_view::npos)
          << name << ": " << error.what();
    }
  };
  for (const bool rigid : {false, true})
  {
    System system = rigid ? makeChargedRigidMoleculeChainSystem() : makeChargedMoleculePairSystem();
    EXPECT_NO_THROW(static_cast<void>(computePhononDispersion(system, path)));
    std::vector<double> weights;
    ForceConstants forceConstants(0);
    if (!rigid)
    {
      weights = phononInverseSqrtMasses(system);
      forceConstants = computeRealSpaceForceConstants(system);
    }
    system.mbx.settings = "{}";
    ASSERT_TRUE(system.usesMBX());

    const std::string kind = rigid ? "rigid molecules, " : "flexible molecules, ";
    refuses([&] { static_cast<void>(computeRealSpaceForceConstants(system)); }, kind + "force constants");
    refuses([&] { static_cast<void>(computeEwaldReciprocalDynamicalMatrix(system, weights, path[1])); },
            kind + "reciprocal matrix");
    refuses([&] { static_cast<void>(computePhononModes(system, forceConstants, weights, path[1])); }, kind + "modes");
    refuses([&] { static_cast<void>(computePhononDispersion(system, path)); }, kind + "dispersion");
    refuses([&] { static_cast<void>(computePhononDensityOfStates(system, int3(1, 1, 1), 20, 1.0)); },
            kind + "density of states");
  }
}
