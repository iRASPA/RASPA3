#include <gtest/gtest.h>

import std;

import atom;
import archive;
import bond_potential;
import cross_links;
import component;
import double3;
import double3x3;
import elastic_constants;
import elastic_tensor;
import thermobarostat;
import forcefield;
import framework;
import generalized_hessian;
import int3;
import minimization;
import minimization_cell_layout;
import minimization_dof_layout;
import minimization_evaluate_derivatives;
import minimization_generalized_coordinates;
import minimization_options;
import property_elastic_constants_fluctuation;
import simulationbox;
import system;
import units;
import vdwparameters;
import potential_correction_vdw;

namespace
{
System makeHarmonicDimer(double pressure = 0.0)
{
  ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  const SimulationBox box(10.0, 10.0, 10.0);
  const Atom atomA({0.44, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  const Atom atomB({0.56, 0.5, 0.5}, 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "harmonic-dimer", box, 1, {atomA, atomB}, {atomA, atomB}, int3(1, 1, 1));
  framework.rigid = false;
  framework.intraMolecularPotentials.bonds = {BondPotential({0, 1}, BondType::Harmonic, {2000.0, 1.2})};
  framework.intraMolecularImageShifts.bonds = {{{int3(0, 0, 0), int3(0, 0, 0)}}};

  System system(forceField, box, false, 300.0, pressure, 1.0, framework, {}, {}, {}, 5);
  system.spanOfFrameworkAtoms()[0].position = {4.4, 5.0, 5.0};
  system.spanOfFrameworkAtoms()[1].position = {5.6, 5.0, 5.0};
  return system;
}

// a rest length other than the edge leaves the tetrahedron under stress
System makeHarmonicTetrahedron(std::optional<double> restLength = std::nullopt)
{
  ForceField forceField = ForceField::makeZeoliteForceField(10.0, true, false, true);
  const SimulationBox box(12.0, 12.0, 12.0);
  constexpr double edge = 1.2;
  const std::vector<double3> positions = {
      {4.0, 4.0, 4.0},
      {4.0 + edge, 4.0, 4.0},
      {4.0 + 0.5 * edge, 4.0 + 0.5 * std::sqrt(3.0) * edge, 4.0},
      {4.0 + 0.5 * edge, 4.0 + std::sqrt(3.0) * edge / 6.0, 4.0 + std::sqrt(2.0 / 3.0) * edge}};
  std::vector<Atom> atoms;
  for (const double3& position : positions)
  {
    atoms.emplace_back(position, 0.0, 1.0, 0, 0, 0, 0, true);
  }
  Framework framework(forceField, "harmonic-tetrahedron", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  constexpr std::array<std::array<std::size_t, 2>, 6> pairs = {
      std::array<std::size_t, 2>{0, 1}, {0, 2}, {0, 3}, {1, 2}, {1, 3}, {2, 3}};
  for (const auto& pair : pairs)
  {
    framework.intraMolecularPotentials.bonds.emplace_back(pair, BondType::Harmonic,
                                                          std::vector<double>{2000.0, restLength.value_or(edge)});
    framework.intraMolecularImageShifts.bonds.push_back({int3(0, 0, 0), int3(0, 0, 0)});
  }

  System system(forceField, box, false, 300.0, 0.0, 1.0, framework, {}, {}, {}, 5);
  for (std::size_t atom = 0; atom < positions.size(); ++atom)
  {
    system.spanOfFrameworkAtoms()[atom].position = positions[atom];
  }
  return system;
}

double energyAtLogarithmicStrain(System system, const std::array<double, 6>& strain)
{
  system.cellMinimizationType = CellMinimizationType::Regular;
  const MinimizationDofLayout layout =
      buildMinimizationDofLayout(system.moleculeData, system.components, system.spanOfFrameworkAtoms().size(), 6,
                                 system.framework ? &*system.framework : nullptr);
  std::vector<double> displacement(layout.numDofs(), 0.0);
  for (std::size_t coordinate = 0; coordinate < strain.size(); ++coordinate)
  {
    displacement[*layout.cellDof(coordinate)] = strain[coordinate];
  }
  applyGeneralizedDisplacement(system, layout, displacement);

  GeneralizedHessian hessian(layout.numDofs(), 0);
  std::vector<double> gradient(layout.numDofs(), 0.0);
  DerivativeCapabilities capabilities{.energy = true, .gradient = true, .hessianPositionPosition = true};
  DerivativeResults derivatives{.gradient = gradient, .hessian = hessian};
  evaluateDerivatives(system, layout, capabilities, derivatives);
  return derivatives.energy;
}
}  // namespace

TEST(elastic_constants, relaxed_harmonic_dimer_removes_clamped_axial_stiffness)
{
  System system = makeHarmonicDimer();
  const ElasticConstantsResult result = computeElasticConstants(system);

  EXPECT_GT(result.born[0], 0.0);
  EXPECT_NEAR(result.born[0], 2000.0 * Units::KelvinToEnergy * 1.2 * 1.2 / 1000.0, 1.0e-12);
  EXPECT_GT(result.relaxation[0], 0.0);
  EXPECT_NEAR(result.stiffness[0], 0.0, 1.0e-9 * result.born[0]);
  EXPECT_FALSE(result.complianceAvailable);
  EXPECT_GE(result.discardedInternalModes, 3u);
  for (std::size_t row = 0; row < 6; ++row)
  {
    for (std::size_t column = 0; column < 6; ++column)
    {
      EXPECT_NEAR(result.stiffness[row * 6 + column], result.stiffness[column * 6 + row], 1.0e-12);
    }
  }
}

// The Barron-Klein stress-strain coefficients from the infinitesimal-strain tensor, at the stress the crystal is
// under. For a hydrostatic stress -P: +P between different normal strains, nothing on the normal diagonal and
// -P/2 on the shear diagonal (the RASPA2 correction put -P on the normal diagonal and nothing off it); from the
// Green-Lagrange tensor of the fluctuation route -P, +P and -P. A stress with a deviatoric part has entries of its
// own, which the scalar form with the mean pressure does not give.
TEST(elastic_constants, prestress_correction_for_a_hydrostatic_and_a_uniaxial_stress)
{
  constexpr double pressure = 0.3;
  const std::array<double, 36> infinitesimal = elasticPrestressCorrection({-pressure, -pressure, -pressure, 0, 0, 0}, 0.25);
  const std::array<double, 36> greenLagrange = elasticPrestressCorrection({-pressure, -pressure, -pressure, 0, 0, 0}, 0.5);
  for (std::size_t row = 0; row < 6; ++row)
  {
    for (std::size_t column = 0; column < 6; ++column)
    {
      const bool normal = row < 3 && column < 3;
      const double expectedInfinitesimal =
          normal ? (row == column ? 0.0 : pressure) : (row == column ? -0.5 * pressure : 0.0);
      const double expectedGreenLagrange = normal ? (row == column ? -pressure : pressure) : (row == column ? -pressure : 0.0);
      EXPECT_NEAR(infinitesimal[row * 6 + column], expectedInfinitesimal, 1.0e-15);
      EXPECT_NEAR(greenLagrange[row * 6 + column], expectedGreenLagrange, 1.0e-15);
    }
  }

  // a tension s along x alone
  constexpr double s = 0.8;
  const std::array<double, 36> uniaxial = elasticPrestressCorrection({s, 0, 0, 0, 0, 0}, 0.25);
  std::array<double, 36> expected{};
  expected[0 * 6 + 1] = expected[1 * 6 + 0] = -0.5 * s;  // (xx, yy)
  expected[0 * 6 + 2] = expected[2 * 6 + 0] = -0.5 * s;  // (xx, zz)
  expected[4 * 6 + 4] = 0.25 * s;                        // (xz, xz)
  expected[5 * 6 + 5] = 0.25 * s;                        // (xy, xy)
  for (std::size_t index = 0; index < 36; ++index) EXPECT_NEAR(uniaxial[index], expected[index], 1.0e-15) << index;
}

// The static route takes the stress from the crystal itself, (1 / V) dU / d(strain): the external pressure of the
// input stood in for it, which is the stress only of a cell relaxed at that pressure. A dimer stretched along x
// in a cell that is not relaxed is under a uniaxial tension, whatever the pressure of the input; the affine
// stress-strain coefficients, Born term plus correction, are the derivatives of its stress with respect to strain.
TEST(elastic_constants, the_static_correction_is_at_the_stress_of_the_cell_and_not_at_the_input_pressure)
{
  const auto stretched = [](double pressure)
  {
    System system = makeHarmonicDimer(pressure);
    system.spanOfFrameworkAtoms()[1].position = {5.7, 5.0, 5.0};
    return system;
  };
  const System system = stretched(0.0);
  const ElasticConstantsResult result = computeElasticConstants(system);
  const ElasticConstantsResult pressured = computeElasticConstants(stretched(2.0e5));
  for (std::size_t index = 0; index < 36; ++index)
  {
    EXPECT_NEAR(pressured.pressureCorrection[index], result.pressureCorrection[index], 1.0e-12);
  }

  constexpr std::array<std::size_t, 6> voigtToRegular = {0, 3, 5, 4, 2, 1};
  constexpr double delta = 1.0e-4;
  // the stress (Voigt) of the cell strained by 'strain' (regular coordinates): the derivative of the energy with
  // respect to a further strain, over the volume
  const auto stressAt = [&](const std::array<double, 6>& strain)
  {
    System strained = system;
    strained.cellMinimizationType = CellMinimizationType::Regular;
    const MinimizationDofLayout layout = buildMinimizationDofLayout(strained.moleculeData, strained.components,
                                                                    strained.spanOfFrameworkAtoms().size(), 6);
    std::vector<double> displacement(layout.numDofs(), 0.0);
    for (std::size_t coordinate = 0; coordinate < 6; ++coordinate)
    {
      displacement[*layout.cellDof(coordinate)] = strain[coordinate];
    }
    applyGeneralizedDisplacement(strained, layout, displacement);
    std::array<double, 6> stress{};
    for (std::size_t index = 0; index < 6; ++index)
    {
      std::array<double, 6> plus{}, minus{};
      plus[voigtToRegular[index]] = delta;
      minus[voigtToRegular[index]] = -delta;
      stress[index] = (energyAtLogarithmicStrain(strained, plus) - energyAtLogarithmicStrain(strained, minus)) /
                      (2.0 * delta * strained.simulationBox.volume);
    }
    return stress;
  };

  const std::array<double, 6> stress = stressAt({});
  ASSERT_GT(stress[0], 1.0e-3);
  for (std::size_t index = 1; index < 6; ++index) EXPECT_NEAR(stress[index], 0.0, 1.0e-8);
  const std::array<double, 36> expected = elasticPrestressCorrection(stress, 0.25);
  for (std::size_t index = 0; index < 36; ++index)
  {
    EXPECT_NEAR(result.pressureCorrection[index], expected[index], 1.0e-7) << index;
  }

  // d(stress_row) / d(strain_column), made symmetric in the two as the correction is
  std::array<std::array<double, 6>, 6> derivative{};
  for (std::size_t column = 0; column < 6; ++column)
  {
    std::array<double, 6> plus{}, minus{};
    plus[voigtToRegular[column]] = delta;
    minus[voigtToRegular[column]] = -delta;
    const std::array<double, 6> stressPlus = stressAt(plus), stressMinus = stressAt(minus);
    for (std::size_t row = 0; row < 6; ++row) derivative[row][column] = (stressPlus[row] - stressMinus[row]) / (2.0 * delta);
  }
  for (std::size_t row = 0; row < 6; ++row)
  {
    for (std::size_t column = 0; column < 6; ++column)
    {
      const double numerical = 0.5 * (derivative[row][column] + derivative[column][row]);
      const double analytic = result.born[row * 6 + column] + result.pressureCorrection[row * 6 + column];
      EXPECT_NEAR(analytic, numerical, 1.0e-5 * std::max(1.0, std::abs(analytic)))
          << "row=" << row << " column=" << column;
    }
  }
}

TEST(elastic_constants, minimization_driver_computes_requested_postprocessing)
{
  MinimizationOptions options{};
  options.maximumNumberOfSteps = 2;
  options.computeElasticConstants = true;
  Minimization minimization(options, {makeHarmonicDimer()}, false);

  minimization.setup();
  minimization.runPhase();

  ASSERT_EQ(minimization.results.size(), 1u);
  EXPECT_TRUE(minimization.results[0].converged);
  ASSERT_TRUE(minimization.results[0].elasticConstants.has_value());
  EXPECT_GT(minimization.results[0].elasticConstants->born[0], 0.0);
}

TEST(elastic_constants, all_six_born_strains_match_energy_finite_differences)
{
  System system = makeHarmonicTetrahedron();
  const ElasticConstantsResult result = computeElasticConstants(system);
  constexpr std::array<std::size_t, 6> voigtToRegular = {0, 3, 5, 4, 2, 1};
  constexpr double delta = 2.0e-5;
  const double referenceEnergy = energyAtLogarithmicStrain(system, {});
  const double volume = system.simulationBox.volume;

  for (std::size_t row = 0; row < 6; ++row)
  {
    for (std::size_t column = row; column < 6; ++column)
    {
      double numerical{};
      if (row == column)
      {
        std::array<double, 6> plus{};
        std::array<double, 6> minus{};
        plus[voigtToRegular[row]] = delta;
        minus[voigtToRegular[row]] = -delta;
        numerical = (energyAtLogarithmicStrain(system, plus) - 2.0 * referenceEnergy +
                     energyAtLogarithmicStrain(system, minus)) /
                    (delta * delta * volume);
      }
      else
      {
        std::array<double, 6> pp{};
        std::array<double, 6> pm{};
        std::array<double, 6> mp{};
        std::array<double, 6> mm{};
        pp[voigtToRegular[row]] = pp[voigtToRegular[column]] = delta;
        pm[voigtToRegular[row]] = delta;
        pm[voigtToRegular[column]] = -delta;
        mp[voigtToRegular[row]] = -delta;
        mp[voigtToRegular[column]] = delta;
        mm[voigtToRegular[row]] = mm[voigtToRegular[column]] = -delta;
        numerical = (energyAtLogarithmicStrain(system, pp) - energyAtLogarithmicStrain(system, pm) -
                     energyAtLogarithmicStrain(system, mp) + energyAtLogarithmicStrain(system, mm)) /
                    (4.0 * delta * delta * volume);
      }
      const double analytic = result.born[row * 6 + column];
      const double scale = std::max({1.0, std::abs(analytic), std::abs(numerical)});
      EXPECT_NEAR(analytic, numerical, 2.0e-5 * scale) << "row=" << row << " column=" << column;
    }
  }
}

TEST(elastic_constants, affine_born_helper_matches_static_born_term)
{
  const System system = makeHarmonicTetrahedron();
  const std::array<double, 36> affine = computeAffineBornTensor(system);
  const ElasticConstantsResult staticResult = computeElasticConstants(system);
  for (std::size_t i = 0; i < affine.size(); ++i)
    EXPECT_NEAR(affine[i], staticResult.born[i], 1.0e-12 * std::max(1.0, std::abs(staticResult.born[i])));
}

TEST(elastic_constants_fluctuation, synthetic_samples_recover_covariance_and_kinetic_terms)
{
  std::array<double, 6> plus{};
  std::array<double, 6> minus{};
  plus[0] = 1.0;
  minus[0] = -1.0;
  std::array<double, 36> born{};
  born[0] = 10.0;

  ElasticFluctuationTerms terms(plus, {}, born, 2.0, 3.0, 4.0);
  terms += ElasticFluctuationTerms(minus, {}, born, 2.0, 3.0, 4.0);
  const ElasticFluctuationData result = (terms / 2.0).compositeProperty();

  EXPECT_DOUBLE_EQ(result.fluctuation[0], -6.0);
  EXPECT_NEAR(result.kinetic[0], 4.0 / 3.0, 1.0e-14);
  EXPECT_NEAR(result.kinetic[3 * 6 + 3], 2.0 / 3.0, 1.0e-14);
  EXPECT_NEAR(result.stiffness[0], 10.0 - 6.0 + 4.0 / 3.0, 1.0e-14);
  EXPECT_DOUBLE_EQ(result.stiffness[1], result.stiffness[6]);
}

TEST(elastic_constants_fluctuation, constant_blocks_retain_between_block_stress_variance)
{
  PropertyElasticConstantsFluctuation property(4);
  for (std::size_t block = 0; block < 3; ++block)
  {
    std::array<double, 6> stress{};
    stress[0] = static_cast<double>(block);
    for (int repeat = 0; repeat < 2; ++repeat)
      property.addSample(block, ElasticFluctuationTerms(stress, {}, {}, 1.0, 1.0, 0.0), 1.0);
  }
  const auto [mean, error] = property.average();
  EXPECT_NEAR(mean.fluctuation[0], -4.0 / 5.0, 1.e-14);
  EXPECT_GT(error.fluctuation[0], 0.0);
  std::array<double, 6> outlier{};
  outlier[0] = 100.0;
  property.addSample(3, ElasticFluctuationTerms(outlier, {}, {}, 1.0, 1.0, 0.0), 1.0);
  const auto [partialMean, partialError] = property.average();
  EXPECT_DOUBLE_EQ(partialMean.fluctuation[0], mean.fluctuation[0]);
  EXPECT_DOUBLE_EQ(partialError.fluctuation[0], error.fluctuation[0]);
  const auto [value, confidence] = property.statistics([](const auto& data) { return data.fluctuation[0]; });
  EXPECT_DOUBLE_EQ(value, mean.fluctuation[0]);
  EXPECT_DOUBLE_EQ(confidence, error.fluctuation[0]);
  EXPECT_NE(property.writeAveragesStatistics().find("Samples: 6; blocks: 3"), std::string::npos);
}

TEST(elastic_constants_fluctuation, harmonic_canonical_quadrature_recovers_known_stiffness)
{
  constexpr double bornStiffness = 10.0;
  constexpr double expectedIsothermalStiffness = 5.0;
  const double stressAmplitude = std::sqrt(bornStiffness - expectedIsothermalStiffness);
  std::array<double, 6> plus{};
  std::array<double, 6> minus{};
  plus[0] = stressAmplitude;
  minus[0] = -stressAmplitude;
  std::array<double, 36> born{};
  born[0] = bornStiffness;

  ElasticFluctuationTerms terms(plus, {}, born, 1.0, 1.0, 0.0);
  terms += ElasticFluctuationTerms(minus, {}, born, 1.0, 1.0, 0.0);
  const ElasticFluctuationData result = (terms / 2.0).compositeProperty();

  EXPECT_NEAR(result.stiffness[0], expectedIsothermalStiffness, 1.0e-14);
}

TEST(elastic_constants_fluctuation, kinetic_virial_uses_flexible_framework_velocities)
{
  System system = makeHarmonicDimer();
  ASSERT_EQ(system.spanOfFrameworkDynamics().size(), 2u);
  system.forceField.pseudoAtoms[0].mass = 1.0;
  system.spanOfFrameworkDynamics()[0].velocity = {1.0, 2.0, 3.0};
  system.spanOfFrameworkDynamics()[1].velocity = {};
  const double3x3 kinetic = computeMolecularKineticVirial(system, BarostatCoupling::Atomic);
  EXPECT_DOUBLE_EQ(kinetic.ax, 1.0);
  EXPECT_DOUBLE_EQ(kinetic.by, 4.0);
  EXPECT_DOUBLE_EQ(kinetic.cz, 9.0);
  EXPECT_DOUBLE_EQ(kinetic.ay, 2.0);
  EXPECT_DOUBLE_EQ(kinetic.bz, 6.0);
}

TEST(elastic_constants_fluctuation, archive_round_trip_preserves_accumulator)
{
  PropertyElasticConstantsFluctuation original(3);
  std::array<double, 6> stress{};
  stress[0] = 2.0;
  std::array<double, 36> born{};
  born[0] = 7.0;
  original.addSample(1, ElasticFluctuationTerms(stress, {}, born, 1.5, 8.0, 3.0), 1.0);
  const std::filesystem::path path =
      std::filesystem::temp_directory_path() / "raspa3_elastic_fluctuation_round_trip.bin";
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << original;
  }
  PropertyElasticConstantsFluctuation restored;
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  std::filesystem::remove(path);
  ASSERT_EQ(restored.numberOfBlocks, 3u);
  EXPECT_DOUBLE_EQ(restored.bookKeeping[1].first.configurationalStress[0], 2.0);
  EXPECT_DOUBLE_EQ(restored.bookKeeping[1].first.born[0], 7.0);
}

namespace
{
System makeMixedFrameworkSystem()
{
  ForceField forceField({{"C", true, 12.0, 0.0, 0.0, 6, true}}, {{0.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot,
                        5.0, 5.0, 5.0, true, false, true);
  const SimulationBox box(14.0, 14.0, 14.0);
  // Two anchors, a mobile midpoint and two springs under equal tension.
  // Unequal stiffnesses give a nonzero internal relaxation under axial strain.
  std::vector<Atom> atoms;
  for (double x : {5.6, 8.4, 7.0}) atoms.emplace_back(double3(x / 14.0, 0.5, 0.5), 0.0, 1.0, 0, 0, 0, 0, true);
  Framework framework(forceField, "mixed-chain", box, 1, atoms, atoms, int3(1, 1, 1));
  framework.rigid = false;
  framework.groups = {{FrameworkGroupType::Fixed, {0, 1}}, {FrameworkGroupType::Flexible, {2}}};
  framework.atomGroupIds = {0, 0, 1};
  framework.finalizeGroupCache();
  framework.intraMolecularPotentials.bonds = {BondPotential({0, 2}, BondType::Harmonic, {1200.0, 1.2}),
                                              BondPotential({1, 2}, BondType::Harmonic, {2400.0, 1.3})};
  framework.intraMolecularImageShifts.bonds.resize(2);
  framework.setBondDipoles({{0, 2, 0.12}, {1, 2, 0.12}});
  return System(forceField, box, false, 300.0, 1.0e4, 1.0, framework, {}, {}, {}, 5);
}

}  // namespace

TEST(BondDipoles, MixedFrameworkElasticConstants)
{
  System system = makeMixedFrameworkSystem();
  system.pressure = 0.0;
  const auto result = computeElasticConstants(system);
  const auto affine = computeAffineBornTensor(system);
  // Limit cancellation in second differences of the longer dipolar Fourier sum.
  constexpr double h = 2.e-4;
  system.cellMinimizationType = CellMinimizationType::Regular;
  const auto layout = buildMinimizationDofLayout(system.moleculeData, system.components, 3, 6, &*system.framework);
  const auto energy = [&](double strain, double dx)
  {
    auto copy = system;
    std::vector<double> delta(layout.numDofs());
    delta[*layout.cellDof(0)] = std::log1p(strain);
    delta[*layout.frameworkAtomDof(2, MinimizationDofAxis::X)] = dx;
    applyGeneralizedDisplacement(copy, layout, delta);
    return copy.computeTotalEnergies().potentialEnergy();
  };
  const double initial = energy(0, 0);
  const auto curvature = [&](double a, double b) { return (a - 2 * initial + b) / (h * h); };
  const double born = curvature(energy(h, 0), energy(-h, 0));
  const double spring = curvature(energy(0, h), energy(0, -h));
  const double coupling = (energy(h, h) + energy(-h, -h) - energy(h, -h) - energy(-h, h)) / (4 * h * h);
  ASSERT_GT(spring, 0.0);
  EXPECT_NEAR(affine[0], born / system.simulationBox.volume, 1.e-6);
  EXPECT_NEAR(result.relaxation[0], coupling * coupling / (spring * system.simulationBox.volume), 1.e-6);
  EXPECT_GT(result.relaxation[0], 0.0);
  for (std::size_t i = 0; i < affine.size(); ++i) EXPECT_NEAR(result.born[i], affine[i], 1.e-10);
}

// The Green-Lagrange Born term of the stress-fluctuation formula is the second derivative of the energy in the strain
// eta = (F^T F - I) / 2 (here F = diag(sqrt(1 + 2 eta))); under stress it differs from the infinitesimal-strain term.
TEST(elastic_constants, green_lagrange_born_matches_energy_finite_differences)
{
  const System system = makeHarmonicTetrahedron(1.35);
  const std::array<double, 36> greenLagrange = computeGreenLagrangeBornTensor(system);
  const std::array<double, 36> infinitesimal = computeAffineBornTensor(system);
  ASSERT_GT(std::abs(greenLagrange[0] - infinitesimal[0]), 1.0e-3 * std::abs(infinitesimal[0]));

  const double volume = system.simulationBox.volume;
  const auto energyAt = [&](double etaX, double etaY)
  {
    std::array<double, 6> logStrain{};
    logStrain[0] = 0.5 * std::log(1.0 + 2.0 * etaX);  // regular coordinate of xx
    logStrain[3] = 0.5 * std::log(1.0 + 2.0 * etaY);  // regular coordinate of yy
    return energyAtLogarithmicStrain(system, logStrain);
  };
  constexpr double delta = 1.0e-4;
  const double xx =
      (energyAt(delta, 0.0) - 2.0 * energyAt(0.0, 0.0) + energyAt(-delta, 0.0)) / (delta * delta * volume);
  const double xy =
      (energyAt(delta, delta) - energyAt(delta, -delta) - energyAt(-delta, delta) + energyAt(-delta, -delta)) /
      (4.0 * delta * delta * volume);
  EXPECT_NEAR(greenLagrange[0], xx, 1.0e-4 * std::max(1.0, std::abs(xx)));
  EXPECT_NEAR(greenLagrange[1], xy, 1.0e-4 * std::max(1.0, std::abs(xy)));
}

// An ideal gas: no Born or fluctuation term, the kinetic Green-Lagrange term 2P on the normal and P on the shear
// diagonal, and the Barron-Klein coefficients P on every normal entry and no shear stiffness -- bulk modulus P,
// shear modulus zero (the former correction gave P/3 and P/2).
TEST(elastic_constants_fluctuation, ideal_gas_has_bulk_modulus_p_and_no_shear_stiffness)
{
  constexpr double beta = 2.0;
  constexpr double volume = 3.0;
  constexpr double entities = 4.0;
  const double pressure = entities / (beta * volume);
  const std::array<double, 6> kineticStress = {pressure, pressure, pressure, 0.0, 0.0, 0.0};
  const ElasticFluctuationTerms terms({}, kineticStress, {}, beta, volume, entities);
  const ElasticFluctuationData result = terms.compositeProperty();
  for (std::size_t row = 0; row < 3; ++row)
  {
    for (std::size_t column = 0; column < 3; ++column)
    {
      EXPECT_NEAR(result.tangentStiffness[row * 6 + column], pressure, 1.0e-14) << row << " " << column;
    }
  }
  for (std::size_t shear = 3; shear < 6; ++shear)
  {
    EXPECT_NEAR(result.tangentStiffness[shear * 6 + shear], 0.0, 1.0e-14) << shear;
  }
}

// The cell derivatives hold neither the terms of a bond between molecules nor the removal of the pair it excludes:
// two linked methanes at the bond length kept their full Lennard-Jones repulsion in the Born term. The static and the
// stress-fluctuation elastic constants refuse such a system rather than report them.
TEST(elastic_constants, bonds_between_molecules_are_refused)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component methane = Component::makeMethane(forceField, 0);
  methane.rigid = false;
  System system =
      System(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5);
  for (std::size_t i = 0; i < 2; ++i)
  {
    const double3 position(12.0 + 1.6 * static_cast<double>(i), 12.5, 12.5);
    system.moleculeData[i].centerOfMassPosition = position;
    system.spanOfMoleculeAtoms()[i].position = position;
  }
  EXPECT_NO_THROW(throwIfElasticConstantsUnsupported(system));
  system.crossLinks.bondTypes.push_back(CrossLinkBondType{});
  system.crossLinks.bondTypes.back().bond = BondPotential({0, 0}, BondType::Harmonic, {1000.0, 1.5});
  system.crossLinks.links.push_back(CrossLink{{0, 0, 0}, {0, 1, 0}, 0});
  system.crossLinks.rebuildIndex();
  EXPECT_THROW(throwIfElasticConstantsUnsupported(system), std::runtime_error);
  EXPECT_THROW(static_cast<void>(computeElasticConstants(system)), std::runtime_error);
  EXPECT_THROW(static_cast<void>(computeAffineBornTensor(system)), std::runtime_error);
}

// The van der Waals tail of the Green-Lagrange Born term is the Squire-Holt-Hoover one, (2 pi / 15 V^2) N^2
// Integrate[r^4 U'' - r^3 U', {r, rc, Infinity}] (delta delta + delta delta + delta delta), which belongs with the
// virial tail of the stress, -(2 pi / 3 V^2) N^2 Integrate[r^3 U']. Both are the derivatives of the tail energy of the
// pairs beyond the cut-off strained affinely, W(eta) = (2 pi N^2 / V0) s^-3 Integrate[r^2 U, {r, s rc, Infinity}] for
// the isotropic strain eta = e I (s = sqrt(1 + 2 e)); the tail C/V gave the Lennard-Jones r^-12 term 11.2 times too
// small and a stress other than the virial tail.
TEST(elastic_constants, green_lagrange_born_tail_matches_the_virial_tail)
{
  constexpr double cutOff = 12.0;
  ForceField forceField = ForceField::makeZeoliteForceField(cutOff, false, true, false);
  Component methane = Component::makeMethane(forceField, 0);
  constexpr std::size_t numberOfMolecules = 4;
  System system = System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {methane}, {},
                         {numberOfMolecules}, 5);
  for (std::size_t i = 0; i < numberOfMolecules; ++i)
  {
    const double3 position(4.0 + 6.0 * static_cast<double>(i), 7.0 + 5.0 * static_cast<double>(i % 2),
                           9.0 + 4.0 * static_cast<double>(i));
    system.moleculeData[i].centerOfMassPosition = position;
    system.spanOfMoleculeAtoms()[i].position = position;
  }
  const std::size_t type = static_cast<std::size_t>(system.spanOfMoleculeAtoms()[0].type);
  const VDWParameters parameters = system.forceField(type, type);
  ASSERT_EQ(parameters.type, VDWParameters::Type::LennardJones);
  ASSERT_NE(parameters.tailCorrectionPressure, 0.0);

  System withoutTail = system;
  for (VDWParameters& pair : withoutTail.forceField.data)
  {
    pair.tailCorrectionEnergy = 0.0;
    pair.tailCorrectionPressure = 0.0;
  }
  const std::array<double, 36> born = computeGreenLagrangeBornTensor(system);
  const std::array<double, 36> bornWithoutTail = computeGreenLagrangeBornTensor(withoutTail);
  std::array<double, 36> tail{};
  for (std::size_t k = 0; k < 36; ++k) tail[k] = born[k] - bornWithoutTail[k];

  // the closed form of Integrate[r^4 U'' - r^3 U'] for U = 4 epsilon ((sigma/r)^12 - (sigma/r)^6)
  const double epsilon = parameters.parameters.x;
  const double sigma = parameters.parameters.y;
  const double sigma6 = std::pow(sigma, 6.0);
  const double integral =
      4.0 * epsilon * ((56.0 / 3.0) * sigma6 * sigma6 / std::pow(cutOff, 9.0) - 16.0 * sigma6 / std::pow(cutOff, 3.0));
  const double volume = system.simulationBox.volume;
  const double pairs = static_cast<double>(numberOfMolecules * numberOfMolecules);
  const double lambda = 2.0 * std::numbers::pi * pairs * integral / (15.0 * volume * volume);
  ASSERT_GT(std::abs(lambda), 0.0);
  for (std::size_t row = 0; row < 6; ++row)
  {
    for (std::size_t column = 0; column < 6; ++column)
    {
      double expected = 0.0;
      if (row < 3 && column < 3) expected = row == column ? 3.0 * lambda : lambda;
      if (row >= 3 && row == column) expected = lambda;
      EXPECT_NEAR(tail[row * 6 + column], expected, 1.0e-8 * std::abs(lambda)) << row << " " << column;
    }
  }

  // the affinely strained tail energy: its first derivative is the virial tail of the stress, its second the trace
  // Sum_ij C_iijj = 15 lambda of the Born tail
  const auto tailEnergy = [&](double e)
  {
    const double s = std::sqrt(1.0 + 2.0 * e);
    return 2.0 * std::numbers::pi * pairs / volume * Potentials::potentialCorrectionVDW(parameters, s * cutOff) /
           (s * s * s);
  };
  constexpr double delta = 1.0e-4;
  const double first = (tailEnergy(delta) - tailEnergy(-delta)) / (2.0 * delta * volume);
  const double second = (tailEnergy(delta) - 2.0 * tailEnergy(0.0) + tailEnergy(-delta)) / (delta * delta * volume);
  const double virialTailPressure =
      -2.0 * std::numbers::pi * pairs * parameters.tailCorrectionPressure / (3.0 * volume * volume);
  EXPECT_NEAR(first, -3.0 * virialTailPressure, 1.0e-5 * std::abs(virialTailPressure));
  double trace = 0.0;
  for (std::size_t row = 0; row < 3; ++row)
    for (std::size_t column = 0; column < 3; ++column) trace += tail[row * 6 + column];
  EXPECT_NEAR(second, trace, 1.0e-4 * std::abs(trace));
}

// The zero modes of the internal Hessian and the invertibility of the stiffness were judged against the largest
// eigenvalue of the matrix alone. A matrix that is zero but for rounding has a largest eigenvalue of rounding as
// well, so that it passed as a proper one: the relaxed stiffness of a free cluster, a difference of a Born and a
// relaxation term that are equal, was inverted into a compliance of 1e13 and moduli made of noise. Both are now
// judged against the size of the terms they come from as well.
TEST(elastic_constants, a_stiffness_of_rounding_is_not_inverted)
{
  std::array<double, 36> rounding{};
  for (std::size_t i = 0; i < 6; ++i)
  {
    rounding[i * 6 + i] = (i % 2 == 0 ? 1.0 : -1.0) * 1.0e-13 * static_cast<double>(i + 1);
  }
  const ElasticDerivedProperties judged = deriveElasticProperties(rounding, 1.0e-8, 100.0);
  EXPECT_FALSE(judged.complianceAvailable);
  for (const double value : judged.compliance) EXPECT_EQ(value, 0.0);
  EXPECT_EQ(judged.bulkModulusReuss, 0.0);
  EXPECT_EQ(judged.shearModulusReuss, 0.0);

  // a proper stiffness of the size of its terms stays invertible: cubic, C11 = 100, C12 = 40, C44 = 30
  std::array<double, 36> cubic{};
  for (std::size_t i = 0; i < 3; ++i)
  {
    for (std::size_t j = 0; j < 3; ++j) cubic[i * 6 + j] = i == j ? 100.0 : 40.0;
    cubic[(i + 3) * 6 + i + 3] = 30.0;
  }
  const ElasticDerivedProperties proper = deriveElasticProperties(cubic, 1.0e-8, 100.0);
  EXPECT_TRUE(proper.complianceAvailable);
  EXPECT_NEAR(proper.bulkModulusReuss, 60.0, 1.0e-9);

  EXPECT_THROW(deriveElasticProperties(cubic, 1.0e-8, -1.0), std::invalid_argument);
}

TEST(elastic_constants, a_free_cluster_has_no_stiffness_and_no_compliance)
{
  const ElasticConstantsResult result = computeElasticConstants(makeHarmonicTetrahedron());
  const double bornScale =
      std::ranges::fold_left(result.born, 0.0, [](double value, double element) { return std::max(value, std::abs(element)); });
  ASSERT_GT(bornScale, 0.0);
  // a cluster that is free in its cell gives way to every strain: the relaxation takes all of the Born term
  for (const double element : result.stiffness) EXPECT_NEAR(element, 0.0, 1.0e-8 * bornScale);
  // three translations and three rotations
  EXPECT_EQ(result.discardedInternalModes, 6u);
  EXPECT_FALSE(result.complianceAvailable);
  for (const double element : result.compliance) EXPECT_EQ(element, 0.0);
  EXPECT_EQ(result.bulkModulusReuss, 0.0);
}
