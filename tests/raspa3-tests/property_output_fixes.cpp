#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import archive;
import json;
import double3;
import double3x3;
import simd_quatd;
import units;
import atom;
import molecule;
import forcefield;
import component;
import connectivity_table;
import intra_molecular_potentials;
import simulationbox;
import system;
import running_energy;
import averages;
import integrators_update;
import lammps_topology;
import property_molecule_properties;
import property_number_of_molecules_evolution;
import property_conserved_energy_evolution;
import property_energy;
import property_temperature;
import property_widom;
import property_loading;
import potential_intra_pair;
import energy_status;
import framework;

namespace
{
class ScopedCurrentPath
{
 public:
  explicit ScopedCurrentPath(const std::filesystem::path& path) : original_(std::filesystem::current_path())
  {
    std::filesystem::current_path(path);
  }
  ~ScopedCurrentPath() { std::filesystem::current_path(original_); }

 private:
  std::filesystem::path original_;
};

std::vector<std::string> linesOf(const std::filesystem::path& path)
{
  std::ifstream stream(path);
  std::vector<std::string> lines;
  for (std::string line; std::getline(stream, line);) lines.push_back(line);
  return lines;
}
}  // namespace

TEST(PROPERTY_OUTPUT_FIXES, lammps_velocities_of_a_rigid_molecule_include_its_rotation)
{
  // The exported atom velocities of a rigid molecule are those of the rigid body, v_com + omega x (r - r_com): the
  // displacement of its atoms over a short free rotation (and translation) of the body.
  ForceField forceField({{"O", false, 16.0, 0.0, 0.0, 8, false}, {"H", false, 1.0, 0.0, 0.0, 1, false}},
                        {{80.0, 3.0}, {10.0, 2.0}}, ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false,
                        false, false);
  Component water(
      forceField, "water", 647.0, 22.064e6, 0.344,
      {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false), Atom({0.8, 0.6, 0.0}, 0.0, 1.0, 0, 1, 0, false, false),
       Atom({-0.8, 0.6, 0.0}, 0.0, 1.0, 0, 1, 0, false, false)},
      ConnectivityTable(3), Potentials::IntraMolecularPotentials{}, 5, 21);
  water.rigid = true;
  System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {water}, {}, {1}, 5);

  Molecule& molecule = system.moleculeData[0];
  molecule.centerOfMassPosition = double3(12.0, 11.0, 13.0);
  molecule.orientation = simd_quatd::fromAxisAngle(0.7, double3(1.0, 2.0, 3.0).normalized());
  molecule.velocity = double3(0.3, -0.2, 0.5);
  // the quaternion momentum of a body-frame angular velocity (as Integrators::initializeVelocities sets it)
  const double3 I = system.components[0].inertiaVector;
  const double3 w(1.3, -0.7, 2.1);
  const simd_quatd q = molecule.orientation;
  molecule.orientationMomentum.ix = 2.0 * (q.r * (I.x * w.x) - q.iz * (I.y * w.y) + q.iy * (I.z * w.z));
  molecule.orientationMomentum.iy = 2.0 * (q.iz * (I.x * w.x) + q.r * (I.y * w.y) - q.ix * (I.z * w.z));
  molecule.orientationMomentum.iz = 2.0 * (-q.iy * (I.x * w.x) + q.ix * (I.y * w.y) + q.r * (I.z * w.z));
  molecule.orientationMomentum.r = 2.0 * (-q.ix * (I.x * w.x) - q.iy * (I.y * w.y) - q.iz * (I.z * w.z));
  Integrators::createCartesianPositions(system.moleculeData, system.spanOfMoleculeAtoms(), system.components);

  const LAMMPS::Topology topology = LAMMPS::buildTopology(
      system.components, system.atomData, system.atomTags, system.atomDynamics, system.moleculeData,
      system.simulationBox, system.forceField, system.numberOfIntegerMoleculesPerComponent, system.framework);
  ASSERT_EQ(topology.atoms.size(), 3uz);

  constexpr double dt = 1.0e-7;
  std::vector<Molecule> moved(system.moleculeData.begin(), system.moleculeData.end());
  Integrators::noSquishFreeRotorOrderTwo(moved, system.components, dt);
  moved[0].centerOfMassPosition += dt * moved[0].velocity;
  std::vector<Atom> movedAtoms(system.spanOfMoleculeAtoms().begin(), system.spanOfMoleculeAtoms().end());
  Integrators::createCartesianPositions(moved, movedAtoms, system.components);

  const double toAngstromPerFemtosecond = Units::VelocityConversionFactor * 1e-5;
  for (std::size_t i = 0; i < 3; ++i)
  {
    const double3 expected =
        (movedAtoms[i].position - system.spanOfMoleculeAtoms()[i].position) / dt * toAngstromPerFemtosecond;
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      EXPECT_NEAR(topology.atoms[i].velocity[axis], expected[axis], 1e-6 * std::max(1.0, std::abs(expected[axis])))
          << "atom " << i << ", axis " << axis;
    }
  }
}

TEST(PROPERTY_OUTPUT_FIXES, molecule_property_errors_use_the_blocks_with_samples)
{
  // Five blocks of which three hold samples: the confidence interval is t(2) s / sqrt(3) of those three blocks.
  PropertyMoleculeProperties property;
  property.numberOfBlocks = 5;
  property.numberOfComponents = 1;
  property.numberOfCounts = {{1.0}, {1.0}, {1.0}, {0.0}, {0.0}};
  const std::vector<std::vector<std::vector<std::vector<double>>>> histogram = {
      {{{1.0}}}, {{{2.0}}}, {{{4.0}}}, {{{0.0}}}, {{{0.0}}}};

  const auto [bins, average, error] = property.result(histogram, 0, 0, 1.0, 0.0);
  ASSERT_EQ(average.size(), 1uz);
  EXPECT_NEAR(average[0], 7.0 / 3.0, 1e-12);
  const double sumOfSquares =
      std::pow(1.0 - 7.0 / 3.0, 2) + std::pow(2.0 - 7.0 / 3.0, 2) + std::pow(4.0 - 7.0 / 3.0, 2);
  EXPECT_NEAR(error[0], studentTCriticalValue(2) * std::sqrt(sumOfSquares / 2.0) / std::sqrt(3.0), 1e-12);
}

TEST(PROPERTY_OUTPUT_FIXES, evolution_files_hold_every_sample_in_kelvin_and_survive_zero_components)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  // ten cycles, sampled every third (cycles 0, 3, 6, 9) and written only at multiples of ten: during the run the
  // file is never complete, the last write holds all four samples
  PropertyNumberOfMoleculesEvolution numberOfMolecules(10, 1, 3, 10);
  PropertyConservedEnergyEvolution conservedEnergy(10, 3, 10);
  RunningEnergy energy;
  energy.moleculeMoleculeVDW = 2.0;
  for (std::size_t cycle = 0; cycle < 10; ++cycle)
  {
    numberOfMolecules.addSample(cycle, {cycle});
    conservedEnergy.addSample(cycle, energy);
  }
  numberOfMolecules.writeOutput(0, 10, true);
  conservedEnergy.writeOutput(0, 10, true);

  const std::vector<std::string> molecules =
      linesOf("number_of_molecules_evolution/number_of_molecules_evolution.s0.txt");
  ASSERT_EQ(molecules.size(), 4uz);
  EXPECT_EQ(molecules[3], "9 ");

  const std::vector<std::string> energies = linesOf("conserved_energy/conserved_energy.s0.txt");
  ASSERT_EQ(energies.size(), 4uz);
  std::istringstream row(energies[0]);
  double index{}, conserved{}, potential{};
  row >> index >> conserved >> potential;
  EXPECT_NEAR(potential, 2.0 * Units::EnergyToKelvin, 1e-9);

  // no components: nothing to write, and no crash
  PropertyNumberOfMoleculesEvolution noComponents(10, 0, 3, 10);
  EXPECT_NO_THROW(noComponents.writeOutput(1, 10, true));
}

TEST(PROPERTY_OUTPUT_FIXES, energy_repr_returns_its_text)
{
  const PropertyEnergy energy(5, 0, 0, 1);
  EXPECT_FALSE(energy.repr().empty());
}

// The error bar of the temperature is a temperature too: it carries the same unit conversion as the mean.
TEST(PROPERTY_OUTPUT_FIXES, temperature_error_bar_is_converted_like_the_mean)
{
  const double previous = Units::TemperatureConversionFactor;
  Units::TemperatureConversionFactor = 2.0;
  PropertyTemperature temperature(3);
  temperature.addSample(0, 300.0, 1.0);
  temperature.addSample(1, 310.0, 1.0);
  temperature.addSample(2, 290.0, 1.0);
  const std::pair<double, double> average = temperature.average();
  const std::string report = temperature.writeAveragesStatistics("Translational");
  Units::TemperatureConversionFactor = previous;

  ASSERT_GT(average.second, 0.0);
  EXPECT_NE(report.find(std::format("{: .6e} +/- {: .6e} [K]", 2.0 * average.first, 2.0 * average.second)),
            std::string::npos)
      << report;
}

// A block without samples has no energy: its block value is zero, not 0/0, and the JSON report stays numeric.
TEST(PROPERTY_OUTPUT_FIXES, energy_blocks_without_samples_are_finite)
{
  PropertyEnergy energy(2, 0, 0, 1);
  EnergyStatus sample(0, 0, 1);
  sample.componentEnergy(0, 0).VanDerWaals.energy = -100.0;
  sample.sumTotal();
  energy.addSample(0, sample, 1.0);

  std::vector<EnergyStatus> blocks = energy.blockEnergy();
  ASSERT_EQ(blocks.size(), 2uz);
  EXPECT_DOUBLE_EQ(blocks[0].componentEnergy(0, 0).VanDerWaals.energy, -100.0);
  // (the NaN of 0/0 prints as "nan"; isnan folds away under the fast-math flags of the project)
  EXPECT_EQ(std::to_string(blocks[1].componentEnergy(0, 0).VanDerWaals.energy).find("nan"), std::string::npos);

  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 1, false}}, {{150.0, 3.7}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  std::vector<Component> components{Component(forceField, "x", 190.0, 4.6e6, 0.0,
                                              {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21)};
  std::optional<Framework> noFramework{};
  const std::string json = energy.jsonAveragesStatistics(false, noFramework, components).dump();
  EXPECT_EQ(json.find("null"), std::string::npos);
}

// The block fugacities of the Widom report are in the pressure unit of the report, as the mean below them is.
TEST(PROPERTY_OUTPUT_FIXES, widom_block_fugacities_are_in_pressure_units)
{
  ASSERT_NE(Units::PressureConversionFactor, 1.0);
  const double beta = 1.0 / (Units::KB * 300.0);
  PropertyWidom widom(2);
  widom.addWidomSample(0, 2.0, 10, 1000.0, 1.0);
  widom.addWidomSample(1, 3.0, 10, 1000.0, 1.0);

  const std::string report = widom.writeAveragesChemicalPotentialStatistics(beta, std::nullopt, std::nullopt);
  // the first block line below the fugacity header
  const std::size_t header = report.find("Widom insertion fugacity statistics");
  ASSERT_NE(header, std::string::npos) << report;
  const std::size_t blockLine = report.find("Block[  0] ", header);
  ASSERT_NE(blockLine, std::string::npos) << report;
  const double printed = std::stod(report.substr(blockLine + std::string("Block[  0] ").size()));
  const double expected = Units::PressureConversionFactor * widom.averagedFugacity(0, beta);
  EXPECT_NEAR(printed, expected, 1e-9 * expected) << report;
}

// Widom samples of an empty system (no molecules, no ideal-gas density) leave the chemical potential finite.
TEST(PROPERTY_OUTPUT_FIXES, widom_statistics_of_an_empty_system_are_finite)
{
  const double beta = 1.0 / (Units::KB * 300.0);
  PropertyWidom widom(2);
  widom.addWidomSample(0, 2.0, 0, 1000.0, 1.0);
  widom.addWidomSample(1, 3.0, 0, 1000.0, 1.0);

  const std::pair<WidomData, WidomData> result = widom.chemicalPotentialResult(beta);
  for (const double value : {result.first.total, result.first.excess, result.first.idealGas, result.second.total})
  {
    EXPECT_EQ(std::to_string(value).find("nan"), std::string::npos);
    EXPECT_EQ(std::to_string(value).find("inf"), std::string::npos);
  }
  EXPECT_EQ(std::to_string(widom.averagedFugacity(beta)).find("nan"), std::string::npos);
}

// Resizing the loading record sets its component count.
TEST(PROPERTY_OUTPUT_FIXES, loading_data_resize_sets_the_component_count)
{
  LoadingData loading;
  loading.resize(3);
  EXPECT_EQ(loading.size, 3uz);
  EXPECT_EQ(loading.numberOfMolecules.size(), 3uz);
}

// The block of a sample is the number of block boundaries at or below it: a resumed run that starts past a boundary,
// and a short run whose boundaries coincide, land in the right block (the bin advanced only on an exact match with
// the next boundary, so both stranded it), and nothing goes past the last block.
TEST(PROPERTY_OUTPUT_FIXES, block_of_a_sample_follows_from_the_sample_alone)
{
  // in order, the same blocks as before: boundaries at 20, 40, 60, 80, 100
  BlockErrorEstimation sequential(5, 100);
  std::vector<std::size_t> blocks;
  for (std::size_t sample = 0; sample < 100; ++sample)
  {
    sequential.setCurrentSample(sample);
    blocks.push_back(sequential.currentBin);
  }
  EXPECT_EQ(blocks[0], 0uz);
  EXPECT_EQ(blocks[19], 0uz);
  EXPECT_EQ(blocks[20], 1uz);
  EXPECT_EQ(blocks[99], 4uz);

  // resumed at sample 45 with a fresh estimator (a restart)
  BlockErrorEstimation resumed(5, 100);
  resumed.setCurrentSample(45);
  EXPECT_EQ(resumed.currentBin, 2uz);
  resumed.setCurrentSample(85);
  EXPECT_EQ(resumed.currentBin, 4uz);
  resumed.setCurrentSample(1000);
  EXPECT_EQ(resumed.currentBin, 4uz);

  // three samples over five blocks: the boundaries 0, 1, 1, 2, 3 put the samples in distinct, increasing blocks
  BlockErrorEstimation shortRun(5, 3);
  std::vector<std::size_t> shortBlocks;
  for (std::size_t sample = 0; sample < 3; ++sample)
  {
    shortRun.setCurrentSample(sample);
    shortBlocks.push_back(shortRun.currentBin);
  }
  EXPECT_LT(shortBlocks[0], shortBlocks[1]);
  EXPECT_LT(shortBlocks[1], shortBlocks[2]);
  EXPECT_LE(shortBlocks[2], 4uz);
}

// Without an insertion weight (every insertion overlapped) there is no fugacity estimate: the excess term left
// at zero made it the ideal-gas pressure. And the total chemical potential needs both of its terms.
TEST(PROPERTY_OUTPUT_FIXES, widom_statistics_without_an_insertion_weight_have_no_fugacity)
{
  const double beta = 1.0 / (Units::KB * 300.0);
  PropertyWidom overlapping(2);
  overlapping.addWidomSample(0, 0.0, 10, 1000.0, 1.0);
  overlapping.addWidomSample(1, 0.0, 10, 1000.0, 1.0);
  EXPECT_DOUBLE_EQ(overlapping.averagedFugacity(beta), 0.0);
  EXPECT_DOUBLE_EQ(overlapping.averagedChemicalPotential(beta).total, 0.0);

  PropertyWidom empty(2);
  empty.addWidomSample(0, 2.0, 0, 1000.0, 1.0);
  empty.addWidomSample(1, 3.0, 0, 1000.0, 1.0);
  EXPECT_NE(empty.averagedChemicalPotential(beta).excess, 0.0);
  EXPECT_DOUBLE_EQ(empty.averagedChemicalPotential(beta).total, 0.0);
}

// The mole fraction of the only component is one, whatever its number of molecules does over the blocks.
TEST(PROPERTY_OUTPUT_FIXES, the_mole_fraction_of_a_single_component_has_no_error)
{
  const SimulationBox box(20.0, 20.0, 20.0);
  PropertyLoading loading(3, 1);
  loading.addSample(0, LoadingData(1, {3}, box), 1.0);
  loading.addSample(1, LoadingData(1, {5}, box), 1.0);
  loading.addSample(2, LoadingData(1, {4}, box), 1.0);
  const std::pair<double, double> moleFraction = loading.averageMoleFraction(0);
  EXPECT_DOUBLE_EQ(moleFraction.first, 1.0);
  EXPECT_NEAR(moleFraction.second, 0.0, 1e-12);

  // two components: the error of the ratio over the blocks
  PropertyLoading mixture(3, 2);
  mixture.addSample(0, LoadingData(2, {2, 6}, box), 1.0);
  mixture.addSample(1, LoadingData(2, {4, 4}, box), 1.0);
  mixture.addSample(2, LoadingData(2, {3, 5}, box), 1.0);
  EXPECT_NEAR(mixture.averageMoleFraction(0).first, 9.0 / 24.0, 1e-12);
  EXPECT_GT(mixture.averageMoleFraction(0).second, 0.0);
}

// Where the volume fluctuates the excess loading of a block scales with the volume of that block: its error is the
// spread of the block excesses, not the error of the absolute loading (zero at a fixed number of molecules).
TEST(PROPERTY_OUTPUT_FIXES, the_excess_loading_error_is_that_of_the_block_excesses)
{
  PropertyLoading loading(3, 1);
  loading.excessReferenceVolume = 8000.0;
  loading.addSample(0, LoadingData(1, {10}, SimulationBox(20.0, 20.0, 20.0)), 1.0);
  loading.addSample(1, LoadingData(1, {10}, SimulationBox(20.0, 20.0, 22.5)), 1.0);
  loading.addSample(2, LoadingData(1, {10}, SimulationBox(20.0, 20.0, 25.0)), 1.0);

  const double amountOfExcessMolecules = 2.0;
  EXPECT_NEAR(loading.averageLoadingNumberOfMolecules(0).second, 0.0, 1e-12);
  const std::pair<double, double> excess = loading.averageExcessLoadingNumberOfMolecules(0, amountOfExcessMolecules);
  // the volumes 8000, 9000 and 10000 A^3: block excesses 8, 7.75 and 7.5, the mean at the mean volume
  EXPECT_NEAR(excess.first, 10.0 - 2.0 * 9000.0 / 8000.0, 1e-9);
  EXPECT_GT(excess.second, 0.0);
  const double expectedError = blockErrorEstimate<double>({8.0, 7.75, 7.5}, excess.first);
  EXPECT_NEAR(excess.second, expectedError, 1e-9);

  // at a fixed volume the excess shares the error of the absolute loading
  PropertyLoading fixed(3, 1);
  fixed.excessReferenceVolume = 8000.0;
  const SimulationBox box(20.0, 20.0, 20.0);
  fixed.addSample(0, LoadingData(1, {3}, box), 1.0);
  fixed.addSample(1, LoadingData(1, {5}, box), 1.0);
  fixed.addSample(2, LoadingData(1, {4}, box), 1.0);
  EXPECT_NEAR(fixed.averageExcessLoadingNumberOfMolecules(0, amountOfExcessMolecules).second,
              fixed.averageLoadingNumberOfMolecules(0).second, 1e-9);
}

// The electrostatic potential at a site is that of the other sites: the exclusion part of a pair carries the scaling
// of the partner, as the Fourier part does, and not the scaling of the site itself as well. Times the scaled charge
// of the site it is the exclusion energy of the pair.
TEST(PROPERTY_OUTPUT_FIXES, the_intramolecular_potential_carries_the_scaling_of_the_partner_only)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  forceField.EwaldAlpha = 0.25;
  const double qA = 0.4;
  const double qB = -0.6;
  const double r = 3.0;
  const double sA = 0.3;
  const double sB = 0.8;
  for (const ForceField::ChargeMethod method : {ForceField::ChargeMethod::Ewald, ForceField::ChargeMethod::Wolf})
  {
    forceField.chargeMethod = method;
    // no bare pair: the exclusion term alone
    const double exclusionEnergy = Potentials::intraMolecularCoulomb<0>(forceField, 0.0, sA, sB, r, qA, qB).energy;
    ASSERT_NE(exclusionEnergy, 0.0);
    EXPECT_NEAR(sA * qA * Potentials::intraMolecularCoulombPotential(forceField, 0.0, sA, sB, r, qB), exclusionEnergy,
                1e-12 * std::abs(exclusionEnergy));
    EXPECT_NEAR(sB * qB * Potentials::intraMolecularCoulombPotential(forceField, 0.0, sB, sA, r, qA), exclusionEnergy,
                1e-12 * std::abs(exclusionEnergy));
    // at full coupling the potential is the pair energy at a unit charge, as it was
    const double full = Potentials::intraMolecularCoulomb<0>(forceField, 0.5, 1.0, 1.0, r, 1.0, qB).energy;
    EXPECT_NEAR(Potentials::intraMolecularCoulombPotential(forceField, 0.5, 1.0, 1.0, r, qB), full,
                1e-12 * std::abs(full));
  }
}

// The JSON of the energy averages held the framework-molecule terms and the total; the molecule-molecule, the
// intramolecular and the kinetic energies of the text report were not in it.
TEST(PROPERTY_OUTPUT_FIXES, energy_json_holds_the_terms_of_the_text_report)
{
  PropertyEnergy energy(2, 0, 0, 2);
  for (std::size_t block = 0; block != 2; ++block)
  {
    EnergyStatus sample(0, 0, 2);
    // (the pair of two components is booked half on each of its two entries)
    sample.componentEnergy(0, 1).VanDerWaals.energy = -50.0 * Units::KelvinToEnergy;
    sample.componentEnergy(1, 0).VanDerWaals.energy = -50.0 * Units::KelvinToEnergy;
    sample.componentEnergy(0, 0).VanDerWaals.energy = -30.0 * Units::KelvinToEnergy;
    sample.intraComponentEnergies[1].bend = 7.0 * Units::KelvinToEnergy;
    sample.intraComponentEnergies[1].cmap = 2.0 * Units::KelvinToEnergy;
    sample.translationalKineticEnergy = 11.0 * Units::KelvinToEnergy;
    sample.sumTotal();
    energy.addSample(block, sample, 1.0);
  }

  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 1, false}}, {{150.0, 3.7}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const std::vector<Atom> atoms{Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)};
  std::vector<Component> components{Component(forceField, "a", 190.0, 4.6e6, 0.0, atoms, {}, {}, 5, 21),
                                    Component(forceField, "b", 190.0, 4.6e6, 0.0, atoms, {}, {}, 5, 21)};
  std::optional<Framework> noFramework{};
  const nlohmann::json json = energy.jsonAveragesStatistics(false, noFramework, components);

  EXPECT_NEAR(json["Molecule-Molecule"]["a-b"]["vanDerWaals"]["mean"].get<double>(), -100.0, 1.0e-9);
  EXPECT_NEAR(json["Molecule-Molecule"]["a-a"]["total"]["mean"].get<double>(), -30.0, 1.0e-9);
  EXPECT_FALSE(json["Molecule-Molecule"].contains("b-a"));
  EXPECT_NEAR(json["Intra-Molecule"]["b"]["bend"]["mean"].get<double>(), 7.0, 1.0e-9);
  EXPECT_NEAR(json["Intra-Molecule"]["b"]["cmap"]["mean"].get<double>(), 2.0, 1.0e-9);
  EXPECT_NEAR(json["Intra-Molecule"]["b"]["total"]["mean"].get<double>(), 9.0, 1.0e-9);
  EXPECT_NEAR(json["translationalKineticEnergy"]["mean"].get<double>(), 11.0, 1.0e-9);
  EXPECT_EQ(json["Molecule-Molecule"]["a-b"]["total"]["block"].size(), 2uz);
  EXPECT_TRUE(json.contains("polarizationEnergy"));
  EXPECT_TRUE(json.contains("frameworkEnergy"));
}

// A PropertyLoading archived on its own came back without the volume its excess loadings scale by.
TEST(PROPERTY_OUTPUT_FIXES, loading_archive_keeps_the_excess_reference_volume)
{
  PropertyLoading original(3, 2);
  original.excessReferenceVolume = 1234.5;
  PropertyLoading restored(3, 2);
  const std::filesystem::path path = std::filesystem::temp_directory_path() /
                                     std::format("raspa3_loading_{}.bin", std::random_device{}());
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << original;
  }
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  std::filesystem::remove(path);
  EXPECT_EQ(restored.excessReferenceVolume, 1234.5);
}
