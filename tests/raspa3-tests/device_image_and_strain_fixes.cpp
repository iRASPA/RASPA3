#include <gtest/gtest.h>

import std;

import int3;
import double3;
import double3x3;
import atom;
import atom_dynamics;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import system;
import simulationbox;
import running_energy;
import connectivity_table;
import intra_molecular_potentials;
import bond_potential;
import bend_potential;
import coulomb_potential;
import integrators;
import integrators_update;
import integrators_compute;
import interactions_pair_kernel;
import spatial_decomposition_settings;
import spatial_decomposition_force_engine;
import spatial_decomposition_device_step;

namespace
{
double largestElement(const double3x3& a)
{
  return std::max({std::abs(a.ax), std::abs(a.ay), std::abs(a.az), std::abs(a.bx), std::abs(a.by), std::abs(a.bz),
                   std::abs(a.cx), std::abs(a.cy), std::abs(a.cz)});
}
}  // namespace

// The pairs of a mobile framework that are taken whatever their distance are taken at their shortest image by the
// host: the excluded charge pairs of its bonds, its scaled 1-4 pairs, the arms of its bond dipoles and the excluded
// pairs of those. The device kernels took them at the image that rounding the fractional coordinates gives, which is
// the shortest one up to half the smallest perpendicular width of the cell only. A hexagonal cell of 30 A (half its
// width 13 A, above the list cutoff of 10 A) with pairs at fractional separations like (0.45, -0.45): the rounded
// image is 23.4 A long and the shortest one 15.2 A. Here that is a bonded pair (0, 1), a 1-4 pair (0, 3), the bond
// dipoles on (0, 1) and (1, 4), and the two dipoles together, which share the atom 1 and are 15 A apart.
TEST(DEVICE_IMAGE_AND_STRAIN_FIXES, framework_pairs_past_half_a_skewed_cell_are_taken_at_the_shortest_image)
{
  bool ran = false;
  for (const PairDevice device : {PairDevice::OpenCL, PairDevice::Metal, PairDevice::CUDA})
  {
    if (!DeviceStep::available(device)) continue;
    ran = true;
    SCOPED_TRACE(pairDeviceName(device));

    ForceField ff = ForceField({PseudoAtom("O", false, 15.9996, -0.84760, 0.0, 8, true),
                                PseudoAtom("H", false, 1.0008, 0.42380, 0.0, 1, true)},
                               {VDWParameters(78.19743111, 3.16555789), VDWParameters(0.0, 1.0)},
                               ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, true);
    ff.automaticEwald = false;
    ff.EwaldAlpha = 0.32;
    ff.numberOfWaveVectors = int3(14, 14, 14);
    ff.reciprocalCutOffSquared = std::numeric_limits<double>::max();
    ff.reciprocalIntegerCutOffSquared = 196;

    const SimulationBox box(30.0, 30.0, 27.0, 0.5 * std::numbers::pi, 0.5 * std::numbers::pi,
                            2.0 * std::numbers::pi / 3.0);
    ASSERT_GT(box.minimumImageRangeSquared(), 10.0 * 10.0);
    const std::vector<Atom> unit = {Atom({0.10, 0.60, 0.50}, 0.37, 1.0, 0, 0, 0, false, true),
                                    Atom({0.55, 0.20, 0.52}, -0.12, 1.0, 0, 1, 0, false, true),
                                    Atom({0.61, 0.25, 0.55}, -0.25, 1.0, 0, 1, 0, false, true),
                                    Atom({0.54, 0.22, 0.60}, 0.15, 1.0, 0, 1, 0, false, true),
                                    Atom({0.02, 0.79, 0.54}, -0.15, 1.0, 0, 1, 0, false, true)};
    Framework host(ff, "live", box, 1, unit, unit, {1, 1, 1});
    host.rigid = false;
    host.intraMolecularPotentials.bonds = {BondPotential({1, 2}, BondType::Harmonic, {2500.0, 1.9})};
    host.intraMolecularPotentials.bends = {BendPotential({1, 2, 3}, BendType::Harmonic, {1000.0, 80.0})};
    host.connectivityTable = ConnectivityTable(unit.size());
    for (std::size_t i = 1; i < 4; ++i)
    {
      host.connectivityTable[i - 1, i] = true;
      host.connectivityTable[i, i - 1] = true;
    }
    host.intra14ChargeChargeScaling = 0.5;
    host.intraMolecularPotentials.coulombs = {
        CoulombPotential({0, 3}, CoulombType::Coulomb, unit[0].charge, unit[3].charge, host.intra14ChargeChargeScaling)};
    host.intraMolecularImageShifts.bonds.resize(1);
    host.intraMolecularImageShifts.bends.resize(1);
    host.intraMolecularImageShifts.coulombs.resize(1);
    const std::vector<Component::BondDipole> dipoles = {{0, 1, -0.31}, {1, 4, 0.16}, {2, 3, -0.09}};
    host.setBondDipoles(dipoles);

    System s(ff, std::nullopt, false, 300.0, 1e5, 1.0, {host}, std::vector<Component>{}, {}, {}, 5);
    s.initializeFrameworkGroupData();
    s.precomputeTotalRigidEnergy();

    // (the pairs this is about: beyond half the smallest width, and another image than the rounded one)
    const std::span<const Atom> atoms = s.spanOfFrameworkAtoms();
    ASSERT_EQ(atoms.size(), unit.size());
    for (const auto& [i, j] : {std::pair{0uz, 1uz}, std::pair{0uz, 3uz}})
    {
      const double3 dr = atoms[i].position - atoms[j].position;
      const double3 rounded = s.simulationBox.applyPeriodicBoundaryConditions(dr);
      const double3 shortest = s.simulationBox.shortestImage(dr, s.simulationBox.minimumImageRangeSquared());
      EXPECT_GT(shortest.length_squared(), s.simulationBox.minimumImageRangeSquared());
      EXPECT_GT(rounded.length(), shortest.length() + 5.0);
    }

    SpatialDecompositionSettings settings;
    settings.numberOfThreads = 2;
    settings.verletSkin = 1.0;
    settings.meshSpacing = 0.45;
    settings.interpolationOrder = 6;
    settings.pairDevice = device;
    settings.deviceMesh = settings.deviceBonded = settings.resident = true;
    SpatialDecompositionForceEngine engine(settings);
    s.timeStep = 1.e-5;
    engine.initialize(s);
    ASSERT_TRUE(engine.usesResident());

    const RunningEnergy energy = engine.computeGradients(s, true);
    const std::vector<AtomDynamics> gradients = s.atomDynamics;
    const RunningEnergy exact = Integrators::updateGradients(
        s.moleculeData, s.spanOfMoleculeAtoms(), s.spanOfMoleculeDynamics(), s.spanOfFrameworkAtoms(), s.forceField,
        s.simulationBox, s.components, s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.trialEik, s.fixedFrameworkStoredEik,
        s.interpolationGrids, s.numberOfMoleculesPerComponent, s.framework, s.spanOfFrameworkDynamics(),
        &s.crossLinks);
    const double3x3 pressure = s.computeMolecularPressure().second;

    const auto near = [](double actual, double expected)
    { EXPECT_NEAR(actual, expected, 3.e-4 * std::max(1.0, std::abs(expected))); };
    near(energy.ewald_fourier, exact.ewald_fourier);
    near(energy.ewald_exclusion, exact.ewald_exclusion);
    near(energy.intraCoul, exact.intraCoul);
    near(energy.intraVDW, exact.intraVDW);
    near(energy.bond, exact.bond);
    near(energy.bend, exact.bend);
    near(energy.potentialEnergy(), exact.potentialEnergy());
    for (std::size_t i = 0; i < unit.size(); ++i)
    {
      EXPECT_LT((gradients[i].gradient - s.atomDynamics[i].gradient).length(),
                5.e-4 * std::max(1.0, s.atomDynamics[i].gradient.length()))
          << i;
    }
    EXPECT_LT(largestElement(engine.molecularPressureTensor() - pressure), 5.e-4 * largestElement(pressure));
  }
  if (!ran) GTEST_SKIP() << "no device";
}

// The strain derivative of a term is the gradient to a vector times that vector, with the letter of an element of
// the tensor for the vector and the suffix for the gradient (as the molecular correction of the pressure and the
// torsions have it). The parameters of the function that adds it were named the other way round.
TEST(DEVICE_IMAGE_AND_STRAIN_FIXES, the_strain_derivative_of_a_term_has_the_letter_of_the_displacement)
{
  double3x3 tensor{};
  const double3 displacement(1.0, 2.0, 3.0);
  const double3 gradient(10.0, 20.0, 30.0);
  Interactions::accumulateStrainDerivative(tensor, displacement, gradient);
  EXPECT_DOUBLE_EQ(tensor.ax, 1.0 * 10.0);
  EXPECT_DOUBLE_EQ(tensor.ay, 1.0 * 20.0);
  EXPECT_DOUBLE_EQ(tensor.az, 1.0 * 30.0);
  EXPECT_DOUBLE_EQ(tensor.bx, 2.0 * 10.0);
  EXPECT_DOUBLE_EQ(tensor.by, 2.0 * 20.0);
  EXPECT_DOUBLE_EQ(tensor.bz, 2.0 * 30.0);
  EXPECT_DOUBLE_EQ(tensor.cx, 3.0 * 10.0);
  EXPECT_DOUBLE_EQ(tensor.cy, 3.0 * 20.0);
  EXPECT_DOUBLE_EQ(tensor.cz, 3.0 * 30.0);
}
