#include <gtest/gtest.h>

import std;

import double3;
import double3x3;
import simd_quatd;
import atom;
import molecule;
import component;
import framework;
import int3;
import bond_potential;
import bond_dipole_definition;
import forcefield;
import system;
import simulationbox;
import symmetric_eigensolver;
import minimization_options;
import minimization_baker;
import minimization_dof_layout;
import minimization_generalized_coordinates;
import minimization_rigid_body_modes;
import connectivity_table;
import intra_molecular_potentials;
import minimization;
import phonon_dynamical_matrix;
import sample_movies;
import cross_links;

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

TEST(minimization_driver, lapack_symmetric_eigensystem_has_small_residual)
{
  constexpr std::size_t n = 3;
  const std::array<double, n * n> matrix = {4.0, 1.0, -2.0, 1.0, 2.0, 0.5, -2.0, 0.5, 3.0};
  const SymmetricEigenSystem result = diagonalizeSymmetric(matrix, n);

  ASSERT_EQ(result.eigenvalues.size(), n);
  EXPECT_LE(result.eigenvalues[0], result.eigenvalues[1]);
  EXPECT_LE(result.eigenvalues[1], result.eigenvalues[2]);
  for (std::size_t mode = 0; mode < n; ++mode)
  {
    double norm = 0.0;
    for (std::size_t row = 0; row < n; ++row)
    {
      norm += result.eigenvector(row, mode) * result.eigenvector(row, mode);
      double residual = -result.eigenvalues[mode] * result.eigenvector(row, mode);
      for (std::size_t column = 0; column < n; ++column)
      {
        residual += matrix[row * n + column] * result.eigenvector(column, mode);
      }
      EXPECT_NEAR(residual, 0.0, 1e-12);
    }
    EXPECT_NEAR(norm, 1.0, 1e-12);
  }
}

TEST(minimization_driver, baker_step_filters_zero_modes_and_clips)
{
  MinimizationOptions options{};
  options.maximumStepLength = 0.25;
  options.convergenceFactor = 0.0;
  options.minimumEigenvalue = 1e-3;

  // (a mode without curvature and without a gradient along it: one with a gradient is a soft mode to follow)
  const std::array<double, 4> hessian = {0.0, 0.0, 0.0, 2.0};
  const std::array<double, 2> gradient = {1.0e-9, 2.0};
  const BakerStep step = computeBakerStep(hessian, gradient, options);

  EXPECT_EQ(step.zeroModes, 1u);
  EXPECT_EQ(step.negativeModes, 0u);
  EXPECT_NEAR(step.displacement[0], 0.0, 1e-14);
  EXPECT_LT(step.displacement[1], 0.0);
  EXPECT_NEAR(step.stepNorm, 0.25, 1e-12);
}

// Below a negative lowest eigenvalue the secular residual sum_i g_i^2/(lambda - e_i) - lambda falls monotonically,
// with its root arbitrarily close below the eigenvalue for a small gradient along that mode and far below it for a
// large one. The shift has to be the root, not an endpoint of a fixed bracket.
TEST(minimization_driver, baker_shift_solves_the_secular_equation_for_small_and_large_gradients)
{
  MinimizationOptions options{};
  options.maximumStepLength = 1.0e6;
  options.convergenceFactor = 0.0;
  const std::array<double, 4> hessian = {-1.0, 0.0, 0.0, 2.0};
  for (const double gradientAlongTheNegativeMode : {0.01, 1000.0})
  {
    SCOPED_TRACE(gradientAlongTheNegativeMode);
    const std::array<double, 2> gradient = {gradientAlongTheNegativeMode, 1.0};
    const BakerStep step = computeBakerStep(hessian, gradient, options);
    EXPECT_LT(step.shift, -1.0);
    const double residual = gradient[0] * gradient[0] / (step.shift + 1.0) + 1.0 / (step.shift - 2.0) - step.shift;
    EXPECT_NEAR(residual, 0.0, 1e-8 * std::max(1.0, std::abs(step.shift)));
  }
}

TEST(minimization_driver, baker_positive_definite_step_and_convergence_classification)
{
  MinimizationOptions options{};
  options.maximumStepLength = 10.0;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1e-6;
  options.maxGradientTolerance = 1e-6;
  const std::array<double, 4> hessian = {2.0, 0.0, 0.0, 4.0};
  const std::array<double, 2> gradient = {0.2, -0.4};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  EXPECT_FALSE(step.converged);
  EXPECT_EQ(step.negativeModes, 0u);
  EXPECT_LT(step.displacement[0] * gradient[0] + step.displacement[1] * gradient[1], 0.0);

  const std::array<double, 2> convergedGradient = {1e-8, -1e-8};
  const BakerStep converged = computeBakerStep(hessian, convergedGradient, options);
  EXPECT_TRUE(converged.converged);
  EXPECT_EQ(converged.stepNorm, 0.0);
}

TEST(minimization_driver, baker_step_follows_negative_mode_downhill)
{
  MinimizationOptions options{};
  options.maximumStepLength = 0.2;
  options.convergenceFactor = 0.0;
  const std::array<double, 1> hessian = {-1.0};
  const std::array<double, 1> gradient = {0.3};
  const BakerStep step = computeBakerStep(hessian, gradient, options);

  EXPECT_EQ(step.negativeModes, 1u);
  EXPECT_LT(step.shift, -1.0);
  EXPECT_LT(step.displacement[0], 0.0);
  EXPECT_LE(step.stepNorm, options.maximumStepLength);
}

TEST(minimization_driver, generalized_displacement_updates_rigid_quaternion_chart)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component co2 = Component::makeCO2(forceField, 0, false);
  System system = System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {co2}, {}, {1}, 5);
  system.moleculeData[0].centerOfMassPosition = double3(8.0, 9.0, 10.0);
  system.moleculeData[0].orientation = simd_quatd(0.0, 0.0, 0.0, 1.0);
  setRigidMoleculePositions(system, 0);

  const MinimizationDofLayout layout = buildMinimizationDofLayout(system.moleculeData, system.components);
  std::vector<double> displacement(layout.numDofs(), 0.0);
  const std::size_t com = *layout.rigidMoleculeDof(0, RigidDof::ComX);
  const std::size_t orientation = *layout.rigidMoleculeDof(0, RigidDof::OriX);
  displacement[com] = 0.2;
  displacement[orientation + 1] = 0.1;
  applyGeneralizedDisplacement(system, layout, displacement);

  EXPECT_NEAR(system.moleculeData[0].centerOfMassPosition.x, 8.2, 1e-14);
  const double3 oxygenOffset = system.spanOfMoleculeAtoms()[0].position - system.moleculeData[0].centerOfMassPosition;
  EXPECT_NEAR(std::sqrt(double3::dot(oxygenOffset, oxygenOffset)), 1.149, 1e-12);
  EXPECT_GT(std::abs(oxygenOffset.x), 0.05);
}

// Two rigid molecules and one with a rigid group and a free atom: the modes keep every distance between atoms to first
// order, and the projection takes their curvature out of a Hessian and leaves that of the other directions.
TEST(minimization_driver, rigid_body_modes_keep_all_distances_and_are_projected_out)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component co2 = Component::makeCO2(forceField, 0, false);
  ConnectivityTable connectivity(4);
  for (std::size_t i = 0; i < 3; ++i)
  {
    connectivity[i, i + 1] = true;
    connectivity[i + 1, i] = true;
  }
  const std::uint16_t type = static_cast<std::uint16_t>(*forceField.findPseudoAtom("C_co2"));
  const std::array<double3, 4> chain = {double3(-0.6, 0.25, 0.0), double3(0.0, -0.35, 0.0), double3(0.6, 0.25, 0.0),
                                        double3(1.2, -0.25, 0.35)};
  std::vector<Atom> chainAtoms;
  for (const double3& position : chain) chainAtoms.push_back(Atom(position, 0.0, 1.0, 0, type, 1, false, false));
  Potentials::IntraMolecularPotentials potentials;
  potentials.bonds = {BondPotential({2, 3}, BondType::Harmonic, {1500.0, 1.1})};
  Component semiFlexible(forceField, "semi-flexible", 48.0, 1.0e6, 0.02, chainAtoms, connectivity, potentials, 0, 0);
  semiFlexible.buildFragmentGraph({{0, 1, 2}});
  System system(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e4, 1.0, {}, {co2, semiFlexible}, {},
                {2, 1}, 5);
  ASSERT_TRUE(system.components[1].isSemiFlexible());
  system.moleculeData[0].centerOfMassPosition = double3(18.0, 19.0, 20.0);
  system.moleculeData[0].orientation = simd_quatd::fromAxisAngle(0.7, double3(1.0, 0.0, 0.0));
  system.moleculeData[1].centerOfMassPosition = double3(22.0, 21.0, 18.5);
  system.moleculeData[1].orientation = simd_quatd::fromAxisAngle(1.9, double3(0.0, 1.0, 0.0));
  setRigidMoleculePositions(system, 0);
  setRigidMoleculePositions(system, 1);
  for (std::size_t i = 0; i < chain.size(); ++i)
  {
    system.spanOfMoleculeAtoms()[system.moleculeData[2].atomIndex + i].position = chain[i] + double3(19.0, 23.0, 21.0);
  }
  system.initializeGroupData();

  const MinimizationDofLayout layout = buildMinimizationDofLayout(system.moleculeData, system.components);
  const std::size_t n = layout.numDofs();
  ASSERT_EQ(n, 21uz);
  const std::vector<std::vector<double>> modes = rigidBodyModes(system, layout);
  ASSERT_EQ(modes.size(), 6uz);
  const double delta = 1.0e-4;
  for (std::size_t a = 0; a < modes.size(); ++a)
  {
    SCOPED_TRACE(a);
    for (std::size_t b = 0; b < modes.size(); ++b)
    {
      EXPECT_NEAR(std::inner_product(modes[a].begin(), modes[a].end(), modes[b].begin(), 0.0), a == b ? 1.0 : 0.0,
                  1.0e-12);
    }
    System moved = system;
    std::vector<double> displacement(modes[a]);
    for (double& value : displacement) value *= delta;
    applyGeneralizedDisplacement(moved, layout, displacement);
    const std::span<const Atom> before = system.spanOfMoleculeAtoms();
    const std::span<const Atom> after = moved.spanOfMoleculeAtoms();
    double largestShift = 0.0;
    for (std::size_t i = 0; i < before.size(); ++i)
    {
      largestShift = std::max(largestShift, (after[i].position - before[i].position).length());
      for (std::size_t j = 0; j < i; ++j)
      {
        EXPECT_NEAR((after[i].position - after[j].position).length(),
                    (before[i].position - before[j].position).length(), 10.0 * delta * delta);
      }
    }
    EXPECT_GT(largestShift, 0.1 * delta);
  }

  std::vector<double> hessian(n * n);
  for (std::size_t i = 0; i < n; ++i)
  {
    for (std::size_t j = 0; j < n; ++j)
    {
      hessian[i * n + j] = std::cos(static_cast<double>(i * j)) + std::sin(static_cast<double>(i + j));
    }
  }
  const auto curvature = [n](std::span<const double> matrix, std::span<const double> u)
  {
    double sum = 0.0;
    for (std::size_t i = 0; i < n; ++i)
    {
      for (std::size_t j = 0; j < n; ++j) sum += u[i] * matrix[i * n + j] * u[j];
    }
    return sum;
  };
  std::vector<double> other(n);
  for (std::size_t i = 0; i < n; ++i) other[i] = std::cos(1.0 + static_cast<double>(i * i));
  for (const std::vector<double>& mode : modes)
  {
    const double overlap = std::inner_product(mode.begin(), mode.end(), other.begin(), 0.0);
    for (std::size_t i = 0; i < n; ++i) other[i] -= overlap * mode[i];
  }
  const double before = curvature(hessian, other);
  ASSERT_GT(std::abs(before), 1.0e-3);
  projectOutModes(hessian, modes);
  EXPECT_NEAR(curvature(hessian, other), before, 1.0e-11);
  for (const std::vector<double>& mode : modes)
  {
    for (std::size_t i = 0; i < n; ++i)
    {
      EXPECT_NEAR(
          std::inner_product(mode.begin(), mode.end(), hessian.begin() + static_cast<std::ptrdiff_t>(i * n), 0.0), 0.0,
          1.0e-11);
    }
  }
}

TEST(minimization_driver, rigid_methane_pair_reaches_local_minimum)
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
  options.rmsGradientTolerance = 1e-7;
  options.maxGradientTolerance = 1e-6;
  options.printEvery = 500;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());

  ASSERT_EQ(minimization.results.size(), 1u);
  EXPECT_TRUE(minimization.results[0].converged);
  EXPECT_LT(minimization.results[0].finalEnergy, minimization.results[0].initialEnergy);
  EXPECT_EQ(minimization.results[0].negativeModes, 0u);
}

TEST(minimization_driver, writes_pdb_movie_during_minimization)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5);
  system.moleculeData[0].centerOfMassPosition = double3(10.0, 12.5, 12.5);
  system.moleculeData[1].centerOfMassPosition = double3(13.0, 12.5, 12.5);
  setRigidMoleculePositions(system, 0);
  setRigidMoleculePositions(system, 1);
  system.forceField.pseudoAtoms[static_cast<std::size_t>(system.components[0].atoms[0].type)].printToPDB = true;
  system.setSamplePDBMovie(SampleMovie(0, 1, false, std::nullopt));

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 500;
  options.maximumStepLength = 0.2;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1e-7;
  options.maxGradientTolerance = 1e-6;
  options.printEvery = 500;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());

  std::ifstream movie("movies/movie.s0.pdb");
  ASSERT_TRUE(movie.is_open());
  const std::string contents((std::istreambuf_iterator<char>(movie)), std::istreambuf_iterator<char>());
  EXPECT_TRUE(contents.contains("ATOM"));
  EXPECT_TRUE(contents.contains("ENDMDL"));
  EXPECT_GT(std::ranges::count(contents, '\n'), 5u);
}

TEST(minimization_driver, flexible_framework_bond_reaches_local_minimum)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{1.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  const SimulationBox box(10.0, 10.0, 10.0);
  const Atom atomA({0.20, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.40, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "flexible-dimer", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds.emplace_back(std::array<std::size_t, 2>{0, 1}, BondType::Harmonic,
                                                        std::vector<double>{1000.0, 1.5});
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

  ASSERT_EQ(minimization.results.size(), 1u);
  EXPECT_TRUE(minimization.results[0].converged);
  EXPECT_LT(minimization.results[0].finalEnergy, minimization.results[0].initialEnergy);
  const std::span<const Atom> minimizedAtoms = minimization.systems[0].spanOfFrameworkAtoms();
  const double3 dr = minimizedAtoms[0].position - minimizedAtoms[1].position;
  EXPECT_NEAR(std::sqrt(double3::dot(dr, dr)), 1.5, 1.0e-8);
}

TEST(minimization_driver, flexible_methane_pair_reaches_local_minimum)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  methane.rigid = false;
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5);
  system.spanOfMoleculeAtoms()[0].position = double3(10.0, 12.5, 12.5);
  system.spanOfMoleculeAtoms()[1].position = double3(13.0, 12.5, 12.5);

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 500;
  options.maximumStepLength = 0.2;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1e-7;
  options.maxGradientTolerance = 1e-6;
  options.printEvery = 500;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());

  ASSERT_EQ(minimization.results.size(), 1u);
  EXPECT_TRUE(minimization.results[0].converged);
  EXPECT_LT(minimization.results[0].finalEnergy, minimization.results[0].initialEnergy);
  EXPECT_EQ(minimization.results[0].negativeModes, 0u);
}

// The phonon primitive-cell reduction keyed the symmetry species on the pseudo-atom type alone: a CsCl-like cell of one
// type with charges +0.5 and -0.5 reduced to a one-atom cell (the body centre looked like a lattice translation) with
// the charge of the first atom. With (type, charge) species the two atoms stay inequivalent with their own charges.
TEST(minimization_driver, primitive_reduction_keeps_atoms_of_one_type_with_distinct_charges)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  const SimulationBox box(6.0, 6.0, 6.0);
  const Atom atomA({0.0, 0.0, 0.0}, 0.5, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.5, 0.5, 0.5}, -0.5, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "cscl", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.frameworkDefinitionName = "cscl";
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 20;
  options.printEvery = 100;
  options.computePhononDispersion = true;
  options.phononDispersionPointsPerSegment = 2;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());
  ASSERT_TRUE(minimization.results[0].converged);

  const std::span<const Atom> atoms = minimization.systems[0].spanOfFrameworkAtoms();
  ASSERT_EQ(atoms.size(), 2u);
  EXPECT_NEAR(atoms[0].charge + atoms[1].charge, 0.0, 1e-12);
  EXPECT_NEAR(std::abs(atoms[0].charge - atoms[1].charge), 1.0, 1e-12);
}

// The bonded terms of a framework are found per pair of atoms, at the nearest image. A chain of eight equal atoms
// along the cell has eight bonds; its primitive cell holds one atom, bonded to its own images, and has none. The
// phonon reduction took that cell all the same and gave the three bands of an atom on no spring. It is taken only
// when it keeps every bonded term, and the bands here are those of the simulation cell.
TEST(minimization_driver, primitive_reduction_that_would_lose_bonded_terms_is_not_taken)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{0.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0, 10.0, false, false, false);
  const SimulationBox box(12.0, 8.0, 8.0);
  std::vector<Atom> atoms;
  for (std::size_t i = 0; i != 8; ++i)
  {
    atoms.emplace_back(double3(static_cast<double>(i) / 8.0, 0.5, 0.5), 0.0, 1.0, 0, 0, 0, 0, true);
  }
  Framework framework(forceField, "chain", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  framework.frameworkDefinitionName = "chain";
  framework.bondDefinitions = {FrameworkPotentialDefinition<2>{{0, 0}, "HARMONIC", {1000.0, 1.5}}};
  framework.excludeIntra12Interactions = true;
  framework.generateIntraMolecularPotentials(forceField);
  ASSERT_EQ(framework.intraMolecularPotentials.bonds.size(), 8u);
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 20;
  options.printEvery = 100;
  options.computePhononDispersion = true;
  options.phononDispersionPointsPerSegment = 2;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());

  EXPECT_EQ(minimization.systems[0].spanOfFrameworkAtoms().size(), 8u);
  ASSERT_TRUE(minimization.results[0].phononDispersion.has_value());
  for (const PhononModes& modes : minimization.results[0].phononDispersion->modes)
  {
    EXPECT_EQ(modes.eigenvalues.size(), 24u);
  }
}

// A chain A-B-C-A-B-C... along the cell (bonds of 1.5 A) reduces to a primitive cell of three atoms 4.5 A long. Every
// bond survives the reduction, but the 1-3 path A-B-C (3.0 A) is longer than half that cell: it ends at the image of
// C that is not the nearest (the nearest is the bonded C on the other side of A). The exclusions are applied at the
// nearest image of a pair, so the 1-3 partner was a full non-bonded pair in the reduced cell. The reduction is not
// taken and the bands are those of the simulation cell.
TEST(minimization_driver, primitive_reduction_with_bonded_paths_longer_than_half_the_cell_is_not_taken)
{
  ForceField forceField({{"A", false, 12.0, 0.0, 0.0, 6, false},
                         {"B", false, 12.0, 0.0, 0.0, 6, false},
                         {"C", false, 12.0, 0.0, 0.0, 6, false}},
                        {{0.0, 3.0}, {0.0, 3.0}, {0.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 10.0, 10.0,
                        10.0, false, false, false);
  const SimulationBox box(18.0, 8.0, 8.0);
  std::vector<Atom> atoms;
  for (std::size_t i = 0; i != 12; ++i)
  {
    atoms.emplace_back(double3(static_cast<double>(i) / 12.0, 0.5, 0.5), 0.0, 1.0, 0,
                       static_cast<std::uint16_t>(i % 3), 0, 0, true);
  }
  Framework framework(forceField, "abc-chain", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  framework.frameworkDefinitionName = "abc-chain";
  framework.bondDefinitions = {FrameworkPotentialDefinition<2>{{0, 1}, "HARMONIC", {1000.0, 1.5}},
                               FrameworkPotentialDefinition<2>{{1, 2}, "HARMONIC", {1000.0, 1.5}},
                               FrameworkPotentialDefinition<2>{{0, 2}, "HARMONIC", {1000.0, 1.5}}};
  framework.excludeIntra12Interactions = true;
  framework.excludeIntra13Interactions = true;
  framework.generateIntraMolecularPotentials(forceField);
  ASSERT_EQ(framework.intraMolecularPotentials.bonds.size(), 12u);
  System system(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);

  // the three-atom cell itself: every bond fits, the 1-3 paths do not
  {
    std::vector<Atom> primitiveAtoms(atoms.begin(), atoms.begin() + 3);
    for (Atom& atom : primitiveAtoms) atom.position.x *= 4.0;
    const SimulationBox primitiveBox(4.5, 8.0, 8.0);
    Framework primitive(forceField, "abc-primitive", primitiveBox, 1, primitiveAtoms, primitiveAtoms, int3(1, 1, 1));
    primitive.rigid = false;
    primitive.bondDefinitions = framework.bondDefinitions;
    primitive.generateIntraMolecularPotentials(forceField);
    ASSERT_EQ(primitive.intraMolecularPotentials.bonds.size(), 3u);
    EXPECT_FALSE(primitive.bondedPathsAreShorterThanHalfTheCell(primitiveBox));
    EXPECT_TRUE(framework.bondedPathsAreShorterThanHalfTheCell(SimulationBox(18.0, 18.0, 18.0)));
  }

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 20;
  options.printEvery = 100;
  options.computePhononDispersion = true;
  options.phononDispersionPointsPerSegment = 2;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());

  ASSERT_TRUE(minimization.results[0].phononDispersion.has_value());
  for (const PhononModes& modes : minimization.results[0].phononDispersion->modes)
  {
    EXPECT_EQ(modes.eigenvalues.size(), 36u);
  }
}

// In a cell narrower than twice the cutoff a pair of framework atoms meets through more than one image, and the
// list of those images follows the atoms: here the second atom is moved along the narrow axis until a second image
// of the pair is inside the cutoff. At a fixed cell the list stayed that of the starting geometry for the whole
// run, and the pair that came inside was in no energy, gradient or Hessian.
TEST(minimization_driver, the_framework_pair_images_follow_the_atoms_at_a_fixed_cell)
{
  ForceField forceField({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{50.0, 3.0}},
                        ForceField::MixingRule::Lorentz_Berthelot, 5.0, 5.0, 5.0, false, false, false);
  const SimulationBox box(6.0, 20.0, 20.0);
  const auto makeSystem = [&](double x)
  {
    const Atom atomA({0.5 / 6.0, 0.50, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
    const Atom atomB({x / 6.0, 0.65, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
    Framework framework(forceField, "pair", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
    framework.rigid = false;
    framework.frameworkDefinitionName = "pair";
    framework.generateIntraMolecularPotentials(forceField);
    return System(forceField, box, false, 300.0, 1.0e4, 1.0, {framework}, {}, {}, {}, 5);
  };

  // 3.04 A apart, the next image 6.3 A away: one image inside the cutoff of 5 A
  System system = makeSystem(1.0);
  system.framework->regenerateVanDerWaalsImageList(system.forceField, system.simulationBox,
                                                   system.forceField.cutOffFrameworkVDW, system.spanOfFrameworkAtoms());
  ASSERT_EQ(system.framework->intraMolecularPotentials.vanDerWaals.size(), 1u);

  // moved to the middle of the cell: 4.24 A from the atom and from its image on the other side
  const MinimizationDofLayout layout =
      buildMinimizationDofLayout(system.moleculeData, system.components, system.spanOfFrameworkAtoms().size());
  ASSERT_EQ(layout.numberOfCellDofs(), 0u);
  std::vector<double> displacement(layout.numDofs(), 0.0);
  displacement[*layout.frameworkAtomDof(1, MinimizationDofAxis::X)] = 2.5;
  applyGeneralizedDisplacement(system, layout, displacement);
  EXPECT_EQ(system.framework->intraMolecularPotentials.vanDerWaals.size(), 2u);

  // the energy is that of a framework set up there
  System reference = makeSystem(3.5);
  reference.framework->regenerateVanDerWaalsImageList(reference.forceField, reference.simulationBox,
                                                      reference.forceField.cutOffFrameworkVDW,
                                                      reference.spanOfFrameworkAtoms());
  ASSERT_EQ(reference.framework->intraMolecularPotentials.vanDerWaals.size(), 2u);
  const double energy = system.computeTotalEnergies().potentialEnergy();
  EXPECT_LT(energy, -1.0e-3);
  EXPECT_NEAR(energy, reference.computeTotalEnergies().potentialEnergy(), 1.0e-10);
}

// Minimization has no cross-link or polymer-link terms and refuses them instead of pulling linked atoms apart.
TEST(minimization_driver, minimization_refuses_cross_links)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5);
  system.crossLinks.bondTypes.push_back(CrossLinkBondType{});
  system.crossLinks.bondTypes.back().bond = BondPotential({0, 0}, BondType::Harmonic, {1000.0, 3.0});
  system.crossLinks.links.push_back(CrossLink{{0, 0, 0}, {0, 1, 0}, 0});
  system.crossLinks.rebuildIndex();
  MinimizationOptions options{};
  options.printEvery = 100;
  Minimization minimization(options, {system}, false);
  EXPECT_THROW(minimization.run(), std::runtime_error);
}

// Three methanes on a line are a symmetric saddle of a fixed-cell minimization: the gradient lies along the line, the
// bending mode is negative with no gradient along it, and the rational-function step shrinks to zero there. The
// negative-mode escape (before: only for a variable cell) bends the chain off the hilltop into a minimum.
TEST(minimization_driver, fixed_cell_minimization_escapes_a_symmetric_saddle)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {3}, 5);
  for (std::size_t i = 0; i < 3; ++i)
  {
    system.moleculeData[i].centerOfMassPosition = double3(8.3 + 4.2 * static_cast<double>(i), 12.5, 12.5);
    setRigidMoleculePositions(system, i);
  }

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 500;
  options.maximumStepLength = 0.2;
  options.convergenceFactor = 0.0;
  options.rmsGradientTolerance = 1e-7;
  options.maxGradientTolerance = 1e-6;
  options.printEvery = 500;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());

  ASSERT_EQ(minimization.results.size(), 1u);
  EXPECT_TRUE(minimization.results[0].converged);
  EXPECT_EQ(minimization.results[0].negativeModes, 0u);

  // off the line: the middle methane left the axis through the outer two
  const std::span<const Molecule> molecules = minimization.systems[0].moleculeData;
  const double3 axis = molecules[2].centerOfMassPosition - molecules[0].centerOfMassPosition;
  const double3 middle = molecules[1].centerOfMassPosition - molecules[0].centerOfMassPosition;
  const double3 offAxis = middle - (double3::dot(middle, axis) / double3::dot(axis, axis)) * axis;
  EXPECT_GT(std::sqrt(double3::dot(offAxis, offAxis)), 0.5);
}

// The derivative evaluation has no external-field term, so a minimization with an external field is refused for a
// fixed cell as it was for a variable cell.
TEST(minimization_driver, minimization_refuses_an_external_field_for_a_fixed_cell)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5);
  system.moleculeData[0].centerOfMassPosition = double3(10.0, 12.5, 12.5);
  system.moleculeData[1].centerOfMassPosition = double3(13.0, 12.5, 12.5);
  setRigidMoleculePositions(system, 0);
  setRigidMoleculePositions(system, 1);
  system.hasExternalField = true;

  MinimizationOptions options{};
  options.maximumNumberOfSteps = 5;
  options.printEvery = 5;
  Minimization minimization(options, {system}, false);
  try
  {
    minimization.run();
    ADD_FAILURE() << "the minimization ran";
  }
  catch (const std::runtime_error& error)
  {
    EXPECT_NE(std::string(error.what()).find("external field"), std::string::npos) << error.what();
  }
}

// A soft positive mode under a large gradient (|g_1| / e_1 = 10^4): the shift is the root of the secular equation
// below the lowest eigenvalue, as for a negative one. The fixed-point iteration used for positive eigenvalues settled
// into a two-cycle here and returned whichever iterate it stopped on.
TEST(minimization_driver, baker_shift_solves_the_secular_equation_on_a_soft_positive_mode)
{
  MinimizationOptions options{};
  options.maximumStepLength = 1.0e6;
  const std::array<double, 4> hessian = {0.01, 0.0, 0.0, 2.0};
  const std::array<double, 2> gradient = {100.0, 1.0};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  EXPECT_LT(step.shift, 0.01);
  const double residual =
      gradient[0] * gradient[0] / (step.shift - 0.01) + gradient[1] * gradient[1] / (step.shift - 2.0) - step.shift;
  EXPECT_NEAR(residual, 0.0, 1e-8 * std::max(1.0, std::abs(step.shift)));
}

// Near a saddle the shift settles within g^2/|e| of the negative eigenvalue: g = 0.01 along e = -1 puts it 1e-4
// below. That component of the step is the escape from the saddle; it was skipped as a zero mode (the denominator
// under 'minimumEigenvalue') and the step relaxed along the stable mode only, onto the saddle.
TEST(minimization_driver, baker_step_near_a_saddle_moves_along_the_unstable_mode)
{
  MinimizationOptions options{};
  options.maximumStepLength = 0.1;
  options.convergenceFactor = 0.0;
  const std::array<double, 4> hessian = {-1.0, 0.0, 0.0, 2.0};
  const std::array<double, 2> gradient = {0.01, 0.5};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  ASSERT_EQ(step.negativeModes, 1u);
  EXPECT_LT(std::abs(step.shift + 1.0), options.minimumEigenvalue);
  // downhill along the unstable mode (against its gradient), and that is most of the step
  EXPECT_LT(step.displacement[0], 0.0);
  EXPECT_GT(std::abs(step.displacement[0]), std::abs(step.displacement[1]));
}

// With the default 'MinimizationConvergenceFactor' of one the step is held to the rms gradient. Near a saddle the
// gradient along the unstable mode is small, and so is the rms gradient: the hold left a step far below the one the
// rational function gives, while the step before the hold was too long for the escape along the mode to take over.
// With a negative mode left the step is held to the maximum step length only. Where the gradient along the mode is
// rounding (a symmetric saddle) there is no step along it at all, and the escape of the driver takes over.
TEST(minimization_driver, baker_step_at_a_saddle_is_not_held_to_the_rms_gradient)
{
  const MinimizationOptions options{};
  ASSERT_EQ(options.convergenceFactor, 1.0);
  const std::size_t size = 100;
  std::vector<double> hessian(size * size, 0.0);
  for (std::size_t i = 0; i < size; ++i) hessian[i * size + i] = i == 0 ? -1.0 : 1.0;
  std::vector<double> gradient(size, 0.0);
  gradient[0] = 5.0e-7;
  const BakerStep saddle = computeBakerStep(hessian, gradient, options);
  ASSERT_EQ(saddle.negativeModes, 1u);
  EXPECT_FALSE(saddle.converged);
  EXPECT_LT(saddle.rmsGradient, 1.0e-7);
  EXPECT_GT(saddle.unclampedStepNorm, 1.0e-2);
  EXPECT_EQ(saddle.stepNorm, std::min(saddle.unclampedStepNorm, options.maximumStepLength));
  EXPECT_LT(saddle.displacement[0], 0.0);

  // a gradient that is rounding gives no direction: no step, which is what lets the escape of the driver in
  gradient[0] = 2.0e-14;
  const BakerStep symmetric = computeBakerStep(hessian, gradient, options);
  ASSERT_EQ(symmetric.negativeModes, 1u);
  EXPECT_FALSE(symmetric.converged);
  EXPECT_EQ(symmetric.unclampedStepNorm, 0.0);
  EXPECT_EQ(symmetric.displacement[0], 0.0);

  // without a negative mode the hold stands
  hessian[0] = 1.0;
  gradient.assign(size, 1.0e-2);
  const BakerStep convex = computeBakerStep(hessian, gradient, options);
  ASSERT_EQ(convex.negativeModes, 0u);
  EXPECT_GT(convex.unclampedStepNorm, convex.rmsGradient);
  EXPECT_NEAR(convex.stepNorm, convex.rmsGradient, 1.0e-15);
}

// The root mean square of the gradient is |g| / sqrt(N), not |g| / N.
TEST(minimization_driver, baker_rms_gradient_is_the_root_mean_square)
{
  MinimizationOptions options{};
  const std::array<double, 16> hessian = {1.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0,
                                          0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 1.0};
  const std::array<double, 4> gradient = {1.0, -1.0, 1.0, -1.0};
  const BakerStep step = computeBakerStep(hessian, gradient, options);
  EXPECT_NEAR(step.rmsGradient, 1.0, 1e-14);
}

// The two equal sites would be a one-site primitive cell if the basis ignored the dipole.
TEST(minimization_driver, phonons_keep_the_full_basis_for_framework_bond_dipoles)
{
  ForceField ff({{"C", false, 12.0, 0.0, 0.0, 6, false}}, {{0.0, 3.0}},
                ForceField::MixingRule::Lorentz_Berthelot, 5.0, 5.0, 5.0, false, false, true);
  const SimulationBox box(12.0, 12.0, 12.0);
  const Atom a({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom b({0.5, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(ff, "dipole", box, 1, {a, b}, {a, b}, int3(1, 1, 1));
  framework.rigid = false;
  framework.frameworkDefinitionName = "dipole";
  framework.setBondDipoles({{0, 1, 0.1}});
  System system(ff, box, false, 300.0, 1.e4, 1.0, {framework}, {}, {}, {}, 5);
  MinimizationOptions options{};
  options.maximumNumberOfSteps = 20;
  options.computePhononDispersion = true;
  options.phononUsePrimitiveCell = true;
  options.phononDispersionPointsPerSegment = 2;
  Minimization minimization(options, {system}, false);
  ASSERT_NO_THROW(minimization.run());
  const auto& dispersion = minimization.results.front().phononDispersion;
  ASSERT_TRUE(dispersion);
  ASSERT_FALSE(dispersion->modes.empty());
  for (const PhononModes& modes : dispersion->modes) EXPECT_EQ(modes.eigenvalues.size(), 6uz);
}

// The Monte Carlo stages before a minimization print the loadings of the system in their status reports, and never
// set them: every report showed the loadings the system was made with, none. They are set at each report now, as
// MonteCarlo does, whether or not the run writes files.
TEST(minimization_driver, the_monte_carlo_stages_set_the_loadings_of_their_reports)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {3}, 5);

  MinimizationOptions options{};
  Minimization minimization(options, {system}, false);
  minimization.numberOfPreInitializationCycles = 1;
  minimization.printEvery = 1;
  ASSERT_EQ(minimization.systems.size(), 1uz);
  ASSERT_DOUBLE_EQ(minimization.systems[0].loadings.totalNumberOfMolecules, 0.0);

  minimization.setup();
  minimization.preInitialize();

  ASSERT_EQ(minimization.systems[0].loadings.numberOfMolecules.size(), 1uz);
  EXPECT_DOUBLE_EQ(minimization.systems[0].loadings.numberOfMolecules[0], 3.0);
  EXPECT_DOUBLE_EQ(minimization.systems[0].loadings.totalNumberOfMolecules, 3.0);
  EXPECT_EQ(minimization.absoluteCurrentCycle, 1uz);
}
