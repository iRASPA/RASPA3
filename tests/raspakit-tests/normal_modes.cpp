#include <gtest/gtest.h>

import std;

import units;
import double3;
import double3x3;
import simd_quatd;
import int3;
import atom;
import molecule;
import component;
import framework;
import bond_potential;
import forcefield;
import system;
import simulationbox;
import minimization_options;
import minimization;
import normal_modes;
import phonon_dynamical_matrix;
import phonon_force_constants;
import cross_links;
import polymer_links;

namespace
{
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
}  // namespace

TEST(normal_modes, harmonic_framework_dimer_matches_analytic_frequency)
{
  const double mass = 12.0;
  const double forceConstantKelvin = 1000.0;
  ForceField forceField({{"C", false, mass, 0.0, 0.0, 6, false}}, {{1.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  const SimulationBox box(10.0, 10.0, 10.0);
  const Atom atomA({0.20, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.40, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "flexible-dimer", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                        std::vector<double>{forceConstantKelvin, 1.5});
  framework.intraMolecularImageShifts.bonds.push_back({int3{}, int3{}});
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 100;
  options.maximumStepLength = 0.2;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1.0e-8;
  options.maxGradientTolerance = 1.0e-7;
  options.printEvery = 100;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());
  ASSERT_TRUE(minimization.results[0].converged);

  const NormalModesResult modes = computeNormalModes(minimization.systems[0]);
  ASSERT_EQ(modes.numberOfModes, 6u);
  ASSERT_EQ(modes.eigenvalues.size(), 6u);
  EXPECT_EQ(modes.negativeModes, 0u);
  EXPECT_EQ(modes.discardedRotationalDofs, 0u);

  // Three translations plus two rotations of the linear dimer are zero modes.
  EXPECT_EQ(modes.zeroModes, 5u);

  // U = (1/2) k (r - r0)^2 gives a single vibration with omega^2 = k / mu, mu = m/2.
  const double forceConstant = forceConstantKelvin * Units::KelvinToEnergy;
  const double expectedEigenvalue = forceConstant * (2.0 / mass);
  EXPECT_NEAR(modes.eigenvalues.back(), expectedEigenvalue, 1.0e-8 * expectedEigenvalue);
}

TEST(normal_modes, rigid_methane_pair_lennard_jones_stretch_frequency)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5);
  system.moleculeData[0].centerOfMassPosition = double3(10.0, 12.5, 12.5);
  system.moleculeData[1].centerOfMassPosition = double3(13.0, 12.5, 12.5);
  setRigidMoleculePositions(system, 0);
  setRigidMoleculePositions(system, 1);

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 500;
  options.maximumStepLength = 0.2;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1e-8;
  options.maxGradientTolerance = 1e-7;
  options.printEvery = 500;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());
  ASSERT_TRUE(minimization.results[0].converged);

  const NormalModesResult modes = computeNormalModes(minimization.systems[0]);
  ASSERT_EQ(modes.numberOfModes, 12u);
  EXPECT_EQ(modes.negativeModes, 0u);

  // Single-bead rigid molecules have zero inertia in all directions.
  EXPECT_EQ(modes.discardedRotationalDofs, 6u);

  // 6 discarded orientation DOFs + 3 translations + 2 transverse modes are zero;
  // one radial Lennard-Jones stretch mode remains.
  EXPECT_EQ(modes.zeroModes, 11u);

  // At the minimum r* = 2^(1/6) sigma: U''(r*) = 72 epsilon / r*^2, omega^2 = U'' (2/m).
  const double epsilon = 158.5 * Units::KelvinToEnergy;
  const double sigma = 3.72;
  const double rStar = std::pow(2.0, 1.0 / 6.0) * sigma;
  const double moleculeMass = minimization.systems[0].moleculeData[0].mass;
  const double expectedEigenvalue = (72.0 * epsilon / (rStar * rStar)) * (2.0 / moleculeMass);
  EXPECT_NEAR(modes.eigenvalues.back(), expectedEigenvalue, 1.0e-6 * expectedEigenvalue);

  const std::vector<double> frequencies = normalModeFrequencies(modes);
  ASSERT_EQ(frequencies.size(), 12u);
  EXPECT_GT(frequencies.back(), 0.0);
}

// A moment of inertia is nought next to the others of the body, and not below a number in units of mass and length: a
// light and small dimer turns about two axes, as its degrees of freedom count. It had lost both.
TEST(normal_modes, a_light_and_small_dimer_keeps_its_two_rotations)
{
  for (const double scale : {1.0, 1.0e-2})
  {
    SCOPED_TRACE(scale);
    ForceField forceField({{"X", false, 10.0 * scale * scale, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                          ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, true, false, false);
    Component dimer(forceField, "dimer", 150.0, 5.0e6, 0.0,
                    {Atom(double3(0.0, 0.0, 0.5 * scale), 0.0, 1.0, 0, 0, 0, false, false),
                     Atom(double3(0.0, 0.0, -0.5 * scale), 0.0, 1.0, 0, 0, 0, false, false)},
                    {}, {}, 5, 21);
    ASSERT_TRUE(dimer.rigid);
    EXPECT_EQ(dimer.rotationalDegreesOfFreedom, 2u);
    System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {dimer}, {}, {2}, 5);
    system.moleculeData[0].centerOfMassPosition = double3(10.0, 12.5, 12.5);
    system.moleculeData[1].centerOfMassPosition = double3(14.0, 12.5, 12.5);
    setRigidMoleculePositions(system, 0);
    setRigidMoleculePositions(system, 1);
    EXPECT_EQ(computeNormalModes(system).discardedRotationalDofs, 2u);
  }
}

TEST(normal_modes, writes_one_pdb_movie_per_mode)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5);
  system.moleculeData[0].centerOfMassPosition = double3(10.0, 12.5, 12.5);
  system.moleculeData[1].centerOfMassPosition = double3(13.0, 12.5, 12.5);
  setRigidMoleculePositions(system, 0);
  setRigidMoleculePositions(system, 1);

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 500;
  options.maximumStepLength = 0.2;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1e-8;
  options.maxGradientTolerance = 1e-7;
  options.printEvery = 500;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());
  ASSERT_TRUE(minimization.results[0].converged);

  const NormalModesResult modes = computeNormalModes(minimization.systems[0]);

  const std::filesystem::path directory = "normal_modes_test_output";
  std::filesystem::remove_all(directory);
  const std::size_t periods = 2;
  const std::size_t pointsPerPeriod = 8;
  ASSERT_NO_THROW(writeNormalModeMovies(minimization.systems[0], modes, 0, periods, pointsPerPeriod, 0.4, directory));

  std::size_t fileCount = 0;
  for (const auto& entry : std::filesystem::directory_iterator(directory))
  {
    if (entry.path().extension() == ".pdb") ++fileCount;
  }
  EXPECT_EQ(fileCount, modes.numberOfModes);

  std::ifstream movie(directory / "mode_0011.s0.pdb");
  ASSERT_TRUE(movie.is_open());
  const std::string contents((std::istreambuf_iterator<char>(movie)), std::istreambuf_iterator<char>());
  // NFS retains an unlinked open file as .nfs*, preventing removal of its directory.
  movie.close();
  EXPECT_TRUE(contents.contains("MODEL"));
  EXPECT_TRUE(contents.contains("ATOM"));
  EXPECT_TRUE(contents.contains("ENDMDL"));
  EXPECT_EQ(std::ranges::count(contents, 'M') > 0, true);
  // One MODEL/ENDMDL pair per frame.
  const std::string endmdl = "ENDMDL";
  std::size_t frames = 0;
  for (std::size_t pos = contents.find(endmdl); pos != std::string::npos; pos = contents.find(endmdl, pos + 1))
  {
    ++frames;
  }
  EXPECT_EQ(frames, periods * pointsPerPeriod);

  std::filesystem::remove_all(directory);
}

// Under 'omitInterInteractions' two molecules do not interact, in the energy, its gradient and its Hessian alike:
// every normal mode is free. The phonon route used to keep the molecule-molecule Van der Waals, real-space Coulomb
// and Ewald reciprocal blocks, so its spectrum at Gamma had the pair's stiffness the Hessian did not.
TEST(normal_modes, phonons_omit_the_intermolecular_blocks_as_the_hessian_does)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.omitInterInteractions = true;
  Component methane = Component::makeMethane(forceField, 0);
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5);
  for (std::size_t i = 0; i < 2; ++i)
  {
    const double3 position(10.0 + 4.0 * static_cast<double>(i), 12.5, 12.5);
    system.moleculeData[i].centerOfMassPosition = position;
    system.spanOfMoleculeAtoms()[i].position = position;
    system.spanOfMoleculeAtoms()[i].charge = i == 0 ? 0.5 : -0.5;
  }

  const NormalModesResult modes = computeNormalModes(system);
  const std::vector<PhononModes> dispersion = computePhononDispersion(system, std::array<double3, 1>{double3(0, 0, 0)});
  ASSERT_EQ(dispersion.size(), 1u);
  ASSERT_EQ(dispersion[0].eigenvalues.size(), modes.eigenvalues.size());
  for (std::size_t mode = 0; mode < modes.eigenvalues.size(); ++mode)
  {
    EXPECT_NEAR(modes.eigenvalues[mode], 0.0, 1e-9) << "mode=" << mode;
    EXPECT_NEAR(dispersion[0].eigenvalues[mode], 0.0, 1e-9) << "mode=" << mode;
  }
}

// The zero modes were counted against the largest eigenvalue alone. Where no mode is a vibration (here two atoms
// held by a bond of next to no stiffness, as molecules that do not interact are), the largest eigenvalue is as
// small as the others and the modes were told apart by their rounding: some negative, some vibrations. Below a
// squared frequency of 1e-9 in internal units a mode is now a zero mode whatever the others are.
TEST(normal_modes, modes_without_a_frequency_are_zero_modes_also_where_there_is_no_vibration)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{1.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  const SimulationBox box(10.0, 10.0, 10.0);
  const Atom atomA({0.20, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.40, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "loose-dimer", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                        std::vector<double>{1.0e-12, 1.5});
  framework.intraMolecularImageShifts.bonds.push_back({int3{}, int3{}});
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);
  system.spanOfFrameworkAtoms()[0].position = {2.0, 5.0, 5.0};
  system.spanOfFrameworkAtoms()[1].position = {4.0, 5.0, 5.0};

  const NormalModesResult modes = computeNormalModes(system);
  ASSERT_EQ(modes.numberOfModes, 6u);
  EXPECT_EQ(modes.negativeModes, 0u);
  EXPECT_EQ(modes.zeroModes, 6u);
}

// The normal modes and the force constants of the phonons are worked out by the derivative evaluation, which has
// no term for an external field. The minimization refuses a system with one; these two took it as it came, and
// gave the modes of the system without its field.
TEST(normal_modes, an_external_field_is_refused_by_the_modes_and_the_force_constants)
{
  const double mass = 12.0;
  ForceField forceField({{"C", false, mass, 0.0, 0.0, 6, false}}, {{1.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  const SimulationBox box(10.0, 10.0, 10.0);
  const Atom atomA({0.20, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.35, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "flexible-dimer", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                        std::vector<double>{1000.0, 1.5});
  framework.intraMolecularImageShifts.bonds.push_back({int3{}, int3{}});
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);

  EXPECT_NO_THROW(computeNormalModes(system));
  EXPECT_NO_THROW(computeRealSpaceForceConstants(system));

  system.hasExternalField = true;
  EXPECT_THROW(computeNormalModes(system), std::runtime_error);
  EXPECT_THROW(computeRealSpaceForceConstants(system), std::runtime_error);
  try
  {
    computeNormalModes(system);
  }
  catch (const std::runtime_error& error)
  {
    EXPECT_NE(std::string(error.what()).find("external field"), std::string::npos) << error.what();
  }
}

// So are bonds between molecules, of either kind: the derivative evaluation has neither their bonded terms nor
// the removal of the non-bonded pairs they exclude.
TEST(normal_modes, bonds_between_molecules_are_refused_by_the_modes_and_the_force_constants)
{
  const double mass = 12.0;
  ForceField forceField({{"C", false, mass, 0.0, 0.0, 6, false}}, {{1.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  const SimulationBox box(10.0, 10.0, 10.0);
  const Atom atomA({0.20, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.35, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "flexible-dimer", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                        std::vector<double>{1000.0, 1.5});
  framework.intraMolecularImageShifts.bonds.push_back({int3{}, int3{}});
  const System plain(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);
  ASSERT_NO_THROW(computeNormalModes(plain));

  const auto refused = [](const System& system)
  {
    EXPECT_THROW(computeNormalModes(system), std::runtime_error);
    EXPECT_THROW(computeRealSpaceForceConstants(system), std::runtime_error);
    try
    {
      computeRealSpaceForceConstants(system);
    }
    catch (const std::runtime_error& error)
    {
      EXPECT_NE(std::string(error.what()).find("bonds between molecules"), std::string::npos) << error.what();
    }
  };

  System crossLinked = plain;
  crossLinked.crossLinks.links.push_back(CrossLink{});
  ASSERT_FALSE(crossLinked.crossLinks.empty());
  refused(crossLinked);

  System polymerized = plain;
  polymerized.polymerLinks.bonds.push_back(PolymerBond{});
  ASSERT_FALSE(polymerized.polymerLinks.empty());
  refused(polymerized);
}

// A framework with fixed atoms or rigid groups has no Cartesian site per atom: the masses and the reciprocal part
// of the dynamical matrix, which are per site, are refused of it, and the dispersion goes by the generalized route.
TEST(normal_modes, a_mixed_framework_is_refused_by_the_cartesian_parts_of_the_phonons)
{
  const double mass = 12.0;
  ForceField forceField({{"C", false, mass, 0.0, 0.0, 6, false}}, {{1.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  const SimulationBox box(10.0, 10.0, 10.0);
  const Atom atomA({0.20, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.35, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "flexible-dimer", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                        std::vector<double>{1000.0, 1.5});
  framework.intraMolecularImageShifts.bonds.push_back({int3{}, int3{}});
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);

  const std::vector<double> weights = phononInverseSqrtMasses(system);
  ASSERT_EQ(weights.size(), 2uz);
  EXPECT_NO_THROW(computeEwaldReciprocalDynamicalMatrix(system, weights, double3(0.1, 0.0, 0.0)));

  system.framework->mixed = true;
  ASSERT_TRUE(system.framework->isMixed());
  EXPECT_THROW(phononInverseSqrtMasses(system), std::runtime_error);
  EXPECT_THROW(computeEwaldReciprocalDynamicalMatrix(system, weights, double3(0.1, 0.0, 0.0)), std::runtime_error);
}
