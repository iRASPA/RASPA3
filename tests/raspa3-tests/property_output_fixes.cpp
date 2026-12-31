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
import equation_of_states;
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
import property_radical_waiting_times;
import property_partial_molar_properties;
import property_pressure;
import property_enthalpy;
import property_energy_histogram;
import property_lambda_probability_histogram;
import average_energy_type;
import finite_value;
import int3;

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

// An equation of state that is evaluated anew computes the excess molecules for the box as it is by then, while the
// loadings of the system were scaled from the volume of its first box: the excess was off by the ratio of the two. A
// component holds the volume with its excess molecules, also in a restart file.
TEST(PROPERTY_OUTPUT_FIXES, the_excess_of_a_component_scales_from_the_volume_it_was_computed_for)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  std::vector<Component> components{Component::makeCO2(forceField, 0, true)};
  components[0].swappable = true;
  EXPECT_EQ(components[0].excessReferenceVolume, 0.0);

  PropertyLoading loading(3, 1);
  loading.excessReferenceVolume = 8000.0;
  const SimulationBox grown(20.0, 20.0, 25.0);
  for (std::size_t block = 0; block != 3; ++block) loading.addSample(block, LoadingData(1, {10}, grown), 1.0);

  const EquationOfState first(EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals, 300.0,
                              1.0e6, SimulationBox(20.0, 20.0, 20.0), 1.0, components);
  const double amount = components[0].amountOfExcessMolecules;
  ASSERT_GT(amount, 0.0);
  EXPECT_EQ(components[0].excessReferenceVolume, 8000.0);
  const double expected = 10.0 - amount * 10000.0 / 8000.0;
  EXPECT_NEAR(loading.averageExcessLoadingNumberOfMolecules(0, components[0]).first, expected, 1e-12);

  // the same fluid, computed for the box that has grown: the same excess loading
  const EquationOfState again(EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals, 300.0,
                              1.0e6, grown, 1.0, components);
  EXPECT_NEAR(components[0].amountOfExcessMolecules, amount * 10000.0 / 8000.0, 1e-12 * amount);
  EXPECT_NEAR(loading.averageExcessLoadingNumberOfMolecules(0, components[0]).first, expected, 1e-12);
  EXPECT_NEAR(loading.excessMolecules(components[0], loading.average().first), 10.0 - expected, 1e-12);

  Component restored;
  const std::filesystem::path path = std::filesystem::temp_directory_path() /
                                     std::format("raspa3_component_{}.bin", std::random_device{}());
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << components[0];
  }
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
  std::filesystem::remove(path);
  EXPECT_EQ(restored.excessReferenceVolume, 10000.0);
  EXPECT_NEAR(loading.averageExcessLoadingNumberOfMolecules(0, restored).first, expected, 1e-12);

  // a component that does not hold the volume (a restart file of an earlier version) takes that of the system
  restored.excessReferenceVolume = 0.0;
  restored.amountOfExcessMolecules = amount;
  EXPECT_NEAR(loading.averageExcessLoadingNumberOfMolecules(0, restored).first, expected, 1e-12);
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

// The terms of a molecule compensate one another. The error of their sum follows from the sum in every block, and is
// not the sum of the errors of the terms.
TEST(PROPERTY_OUTPUT_FIXES, energy_json_gives_the_error_of_the_sum_of_the_intramolecular_terms)
{
  constexpr std::size_t blocks = 5;
  PropertyEnergy energy(blocks, 0, 0, 1);
  for (std::size_t block = 0; block != blocks; ++block)
  {
    const double fluctuation = block % 2 == 0 ? 40.0 : -40.0;
    EnergyStatus sample(0, 0, 1);
    sample.intraComponentEnergies[0].bend = (100.0 + fluctuation) * Units::KelvinToEnergy;
    sample.intraComponentEnergies[0].torsion = (200.0 - fluctuation) * Units::KelvinToEnergy;
    sample.sumTotal();
    energy.addSample(block, sample, 1.0);
  }

  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 1, false}}, {{150.0, 3.7}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  std::vector<Component> components{Component(
      forceField, "a", 190.0, 4.6e6, 0.0, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21)};
  std::optional<Framework> noFramework{};
  const nlohmann::json json = energy.jsonAveragesStatistics(false, noFramework, components);
  const nlohmann::json& terms = json["Intra-Molecule"]["a"];
  EXPECT_NEAR(terms["total"]["mean"].get<double>(), 300.0, 1.0e-9);
  EXPECT_GT(terms["bend"]["confidence"].get<double>(), 10.0);
  EXPECT_GT(terms["torsion"]["confidence"].get<double>(), 10.0);
  EXPECT_NEAR(terms["total"]["confidence"].get<double>(), 0.0, 1.0e-9);
}

// A pressure of which only the trace is known has no tensor: the report had the ideal-gas part of one.
TEST(PROPERTY_OUTPUT_FIXES, a_pressure_without_a_tensor_reports_none)
{
  for (const bool isotropic : {false, true})
  {
    PropertyPressure pressure(2);
    const double3x3 excess(2.0, 4.0, 6.0);
    for (std::size_t block = 0; block != 2; ++block)
    {
      pressure.addSample(block, 3.0, isotropic ? PressureData::unavailableTensor() : excess, 1.0,
                         isotropic ? std::optional<double>(4.0) : std::nullopt);
    }
    const auto [mean, error] = pressure.average();
    EXPECT_NEAR(mean.totalPressure, 7.0, 1.0e-12);
    EXPECT_NEAR(error.totalPressure, 0.0, 1.0e-12);
    EXPECT_NEAR(mean.idealGasPressureTensor.ax, 3.0, 1.0e-12);
    // the tensor that does not exist is marked as such, whatever was computed with the pressure
    EXPECT_EQ(isFiniteValue(mean.totalPressureTensor.ax), !isotropic);
    EXPECT_EQ(isFiniteValue((2.0 * (mean + mean) - mean).excessPressureTensor.cz), !isotropic);
    EXPECT_EQ(pressure.jsonAveragesStatistics(true).contains("averagePressureTensor"), !isotropic);
    EXPECT_FALSE(pressure.jsonAveragesStatistics(false).contains("averagePressureTensor"));
    const std::size_t with = pressure.writeAveragesStatistics(true).size();
    const std::size_t without = pressure.writeAveragesStatistics(false).size();
    if (isotropic)
      EXPECT_EQ(with, without);
    else
      EXPECT_GT(with, without);
  }
}

// A waiting time shorter than the first bin counts as the lower edge of that bin in the geometric mean, as in the
// histogram: a reaction in the step after the last one took the mean down by its logarithm of zero.
TEST(PROPERTY_OUTPUT_FIXES, a_waiting_time_of_zero_is_the_lower_edge_of_the_geometric_mean)
{
  PropertyRadicalWaitingTimes::Histogram histogram(10);
  histogram.add(0.0);
  EXPECT_NEAR(histogram.geometricMean(), 1.0e-3, 1.0e-15);
  histogram.add(10.0);
  EXPECT_NEAR(histogram.geometricMean(), 0.1, 1.0e-13);
  EXPECT_NEAR(histogram.mean(), 5.0, 1.0e-13);
  EXPECT_EQ(histogram.count, 2u);
}

namespace
{
class ReducedUnits
{
 public:
  ReducedUnits() { Units::setUnits(Units::System::ReducedUnits); }
  ~ReducedUnits() { Units::setUnits(Units::System::RASPA); }
};
}  // namespace

// Reduced units have no pascal, kilogram, mole, kelvin or joule: the coefficients were converted with the constants of
// the SI units, and had their labels.
TEST(PROPERTY_OUTPUT_FIXES, widom_reports_in_reduced_units)
{
  const double temperature = 1.5, volume = 1000.0, mass = 250.0, weight = 2.0;
  const auto makeWidom = [&]
  {
    PropertyWidom widom(2);
    for (std::size_t block = 0; block != 2; ++block) widom.addWidomSample(block, weight, 10, volume, 1.0);
    return widom;
  };
  {
    const ReducedUnits units;
    const double beta = 1.0 / (Units::KB * temperature);
    const PropertyWidom widom = makeWidom();

    const std::vector<HenryCoefficientUnit> henry = henryCoefficientUnits(temperature, mass, int3(1, 2, 3));
    ASSERT_EQ(henry.size(), 2uz);
    EXPECT_NEAR(henry[0].factor, beta / mass, 1.0e-14);
    EXPECT_NEAR(henry[1].factor, beta / 6.0, 1.0e-14);

    const std::string report =
        widom.writeAveragesRosenbluthWeightStatistics(temperature, volume, mass, int3(1, 2, 3)) +
        widom.writeAveragesZeroLoadingHeatOfAdsorptionStatistics(beta) +
        widom.jsonAveragesRosenbluthWeightStatistics(temperature, volume, mass, int3(1, 2, 3)).dump() +
        widom.jsonAveragesChemicalPotentialStatistics(beta, 1.0, 1.0).dump();
    for (const std::string_view label : {"mol/kg", "/Pa]", "[K]", "kJ/mol"})
      EXPECT_FALSE(report.contains(label)) << label << "\n" << report;
    EXPECT_TRUE(report.contains(std::format("[{}]", henry[0].unit))) << report;
    EXPECT_TRUE(report.contains(std::format("[{}]", henry[1].unit))) << report;

    const nlohmann::json json = widom.jsonAveragesRosenbluthWeightStatistics(temperature, volume, mass, int3(1, 2, 3));
    const double coefficient =
        json["henryCoefficient"]["mean"][std::format("[{}]", henry[0].unit)].get<double>();
    EXPECT_NEAR(coefficient, widom.henryVolumeWeight(0, volume) * beta / mass, 1.0e-12 * coefficient);
  }

  // the units of RASPA are what they were
  const std::vector<HenryCoefficientUnit> henry = henryCoefficientUnits(300.0, mass, int3(1, 2, 3));
  ASSERT_EQ(henry.size(), 2uz);
  EXPECT_EQ(henry[0].unit, "mol/kg/Pa");
  EXPECT_EQ(henry[1].unit, "molec./uc/Pa");
  // <V W> / (R T M) with the volume in cubic metre and the molar mass in kilogram
  EXPECT_NEAR(henry[0].factor, 1.0e-30 * 6.02214076e23 / (8.31446261815324 * 300.0 * 1.0e-3 * mass),
              1.0e-6 * henry[0].factor);
  EXPECT_NEAR(henry[1].factor, 1.0e-30 * 6.02214076e23 / (8.31446261815324 * 300.0 * 6.0), 1.0e-6 * henry[1].factor);
}

TEST(PROPERTY_OUTPUT_FIXES, partial_molar_properties_in_reduced_units)
{
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 1, false}}, {{150.0, 3.7}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  std::vector<Component> components{Component(
      forceField, "a", 190.0, 4.6e6, 0.0, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21)};
  std::vector<std::size_t> swappable{0};
  const auto report = [&]
  {
    PropertyPartialMolarProperties properties(3, 1);
    properties.variableVolume = true;
    for (std::size_t block = 0; block != 3; ++block)
    {
      for (const std::size_t n : {4uz, 6uz, 9uz})
      {
        const double molecules = static_cast<double>(n);
        properties.addSample(block, PartialMolarPropertiesTerms({0}, {n}, -7.0 * molecules, 30.0 * molecules), 1.0);
      }
    }
    return std::pair{properties.writeAveragesStatistics(swappable, components),
                     properties.jsonAveragesStatistics(swappable, components)};
  };
  {
    const ReducedUnits units;
    const auto [text, json] = report();
    for (const std::string_view label : {"[K]", "kJ/mol", "[A^3]", "cm^3"})
    {
      EXPECT_FALSE(text.contains(label)) << label << "\n" << text;
      EXPECT_FALSE(json.dump().contains(label)) << label << "\n" << json.dump(2);
    }
    const std::string energy = std::format("[{}]", Units::unitOfEnergyString);
    const std::string volume = std::format("[{}]", Units::unitOfVolumeString);
    EXPECT_NEAR(json["a"]["partialMolarEnergy"]["mean"][energy].get<double>(), -7.0, 1.0e-9);
    EXPECT_NEAR(json["a"]["partialMolarVolume"]["mean"][volume].get<double>(), 30.0, 1.0e-9);
  }
  const auto [text, json] = report();
  EXPECT_NEAR(json["a"]["partialMolarEnergy"]["mean"]["[K]"].get<double>(), -7.0 * Units::EnergyToKelvin, 1.0e-7);
  EXPECT_NEAR(json["a"]["partialMolarVolume"]["mean"]["[A^3]"].get<double>(), 30.0, 1.0e-9);
  EXPECT_TRUE(text.contains("cm^3/mol"));
}

// The numbers of these reports were the reduced ones, with the labels of the SI units.
TEST(PROPERTY_OUTPUT_FIXES, enthalpy_lambda_and_energy_histogram_reports_have_the_labels_of_their_units)
{
  const TemporaryDirectory workspace;
  const ScopedCurrentPath currentPath(workspace.path());
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 1, false}}, {{150.0, 3.7}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  std::vector<Component> components;
  for (const std::string name : {"a", "b"})
    components.emplace_back(forceField, name, 190.0, 4.6e6, 0.0,
                            std::vector<Atom>{Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)},
                            ConnectivityTable{}, Potentials::IntraMolecularPotentials{}, 5, 21);
  std::vector<std::size_t> swappable{0, 1};

  struct Reports
  {
    std::string text;
    nlohmann::json enthalpy, lambda, dUdlambda;
  };
  const auto makeReports = [&]
  {
    constexpr std::size_t blocks = 3, bins = 5;
    const double beta = 1.0 / (Units::KB * 2.0);
    PropertyEnthalpy enthalpy(blocks, 2);
    PropertyLambdaProbabilityHistogram lambda(blocks, bins);
    lambda.computeDUdlambda = true;
    PropertyEnergyHistogram energies(blocks, 10, {-10.0, 10.0}, 1, 1);
    for (std::size_t block = 0; block != blocks; ++block)
    {
      for (const auto& [a, b] : {std::pair{4uz, 2uz}, {5uz, 2uz}, {4uz, 3uz}, {7uz, 5uz}})
      {
        const double energy = -3.0 * static_cast<double>(a) - 8.0 * static_cast<double>(b);
        enthalpy.addSample(block, EnthalpyOfAdsorptionTerms({0, 1}, {a, b}, energy, 2.0), 1.0);
      }
      for (std::size_t bin = 0; bin != bins; ++bin)
      {
        lambda.currentBin = bin;
        lambda.sampleHistogram(block, 0.01, -5.0, true, 1.0, 1.0);
      }
      energies.addSample(block, 0, AverageEnergyType{1.0, 1.0, 0.0, 0.0}, 1.0);
    }
    energies.writeOutput(0, 0);
    std::ifstream file("energy_histogram/energy_histogram.s0.txt");
    Reports reports{std::string(std::istreambuf_iterator<char>(file), {}),
                    enthalpy.jsonAveragesStatistics(swappable, components),
                    lambda.jsonAveragesStatistics(beta, 1.5, 2.5), lambda.jsonDUdLambdaStatistics(beta, 1.5, 2.5)};
    EXPECT_TRUE(reports.text.contains("# column 1: energy ["));
    reports.text += enthalpy.writeAveragesStatistics(swappable, components) +
                    lambda.writeAveragesStatistics(beta, 1.5, 2.5) + lambda.writeDUdLambdaStatistics(beta, 1.5, 2.5);
    return reports;
  };

  {
    const ReducedUnits units;
    const Reports reports = makeReports();
    const std::string all =
        reports.text + reports.enthalpy.dump() + reports.lambda.dump() + reports.dUdlambda.dump();
    for (const std::string_view label : {"[K]", "[K/", "kJ/mol", "[Pa]"})
      EXPECT_FALSE(all.contains(label)) << label << all;

    const std::string energy = std::format("[{}]", Units::unitOfEnergyString);
    EXPECT_TRUE(reports.text.contains(std::format("column 1: energy {}", energy)));
    EXPECT_TRUE(reports.text.contains(std::format("[{}]", Units::unitOfPressureString)));
    // one line for the energy of each component and of their total, not the same number twice
    const std::regex line("Enthalpy of adsorption: +[-0-9.e+]+ \\+/- +[-0-9.e+]+ \\[");
    EXPECT_EQ(std::distance(std::sregex_iterator(reports.text.begin(), reports.text.end(), line), {}), 3);
    // <U N> of molecules of -3 and -8 without interactions: the enthalpies are those energies less k_B T
    EXPECT_NEAR(reports.enthalpy["a"]["mean"].at(energy).get<double>(), -5.0, 1.0e-9);
    EXPECT_NEAR(reports.enthalpy["b"]["mean"].at(energy).get<double>(), -10.0, 1.0e-9);
    EXPECT_EQ(reports.enthalpy["total"]["mean"].size(), 1uz);
    EXPECT_NEAR(reports.dUdlambda["excessChemicalPotential"]["mean"].at(energy).get<double>(), -5.0, 1.0e-9);
    EXPECT_NEAR(reports.dUdlambda["bins"][2].at(std::format("dUdlambda{}", energy)).get<double>(), -5.0, 1.0e-9);
    EXPECT_NEAR(reports.lambda["imposedChemicalPotential"].at(energy).get<double>(), 1.5, 1.0e-12);
  }

  // the reports in the units of RASPA are what they were
  const Reports reports = makeReports();
  for (const std::string_view label : {"column 1: energy [K]", "(lambda) <dU/dlambda>", " [K/-]", " [K]", " [kJ/mol]",
                                       " [Pa]", "    Enthalpy of adsorption: -"})
    EXPECT_TRUE(reports.text.contains(label)) << label << "\n" << reports.text;
  const double ratio = Units::EnergyToKJPerMol / Units::EnergyToKelvin;
  for (const nlohmann::json& value :
       {reports.enthalpy["a"]["mean"], reports.enthalpy["total"]["mean"],
        reports.lambda["idealGasChemicalPotential"]["mean"],
        reports.dUdlambda["excessChemicalPotential"]["mean"], reports.dUdlambda["imposedChemicalPotential"]})
  {
    ASSERT_EQ(value.size(), 2uz) << value;
    EXPECT_NEAR(value.at("[kJ/mol]").get<double>(), ratio * value.at("[K]").get<double>(),
                1.0e-12 * std::abs(value.at("[K]").get<double>()));
  }
  EXPECT_NEAR(reports.dUdlambda["bins"][2]["dUdlambda[K]"].get<double>(), -5.0 * Units::EnergyToKelvin, 1.0e-9);
}

// The density of a fluid in reduced units was the number density under the unit of a mass density, half the
// density of a fluid of dimers of beads of mass one. The pressure in the JSON output was labelled Pa and the
// temperature K, whatever the units of the run.
TEST(PROPERTY_OUTPUT_FIXES, density_pressure_and_temperature_carry_the_reduced_units)
{
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 1, false}}, {{150.0, 3.7}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const std::vector<Component> components{
      Component(forceField, "a", 190.0, 4.6e6, 0.0,
                {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false),
                 Atom({1.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)},
                {}, {}, 5, 21)};
  const double mass = components[0].totalMass;
  ASSERT_NEAR(mass, 32.0, 1.0e-12);

  const SimulationBox box(10.0, 10.0, 10.0);
  PropertyLoading loading(3, 1);
  for (std::size_t block = 0; block != 3; ++block) loading.addSample(block, LoadingData(1, {5}, box), 1.0);
  PropertyPressure pressure(2);
  for (std::size_t block = 0; block != 2; ++block)
    pressure.addSample(block, 3.0, PressureData::unavailableTensor(), 1.0, std::optional<double>(4.0));
  PropertyTemperature temperature(2);
  for (std::size_t block = 0; block != 2; ++block) temperature.addSample(block, 1.5, 1.0);

  {
    const ReducedUnits units;
    const std::string densityUnit = std::format("[{}]", Units::unitOfDensityString);
    const nlohmann::json json = loading.jsonAveragesStatistics(components, std::nullopt, std::nullopt);
    EXPECT_NEAR(json["a"]["density"]["mean"][densityUnit].get<double>(), mass * 5.0 / 1000.0, 1.0e-12);
    const std::string text = loading.writeAveragesStatistics(components, std::nullopt, std::nullopt);
    EXPECT_TRUE(text.contains(std::format("Density average  {: .6e} +/-", mass * 5.0 / 1000.0))) << text;
    EXPECT_TRUE(text.contains(densityUnit)) << text;

    const nlohmann::json pressureJson = pressure.jsonAveragesStatistics(false);
    EXPECT_FALSE(pressureJson.dump().contains("[Pa]")) << pressureJson.dump(2);
    EXPECT_TRUE(pressureJson.contains(std::format("isotropicPressure [{}]", Units::unitOfPressureString)));
    EXPECT_TRUE(pressureJson.contains(std::format("isotropicExcessPressure [{}]", Units::unitOfPressureString)));

    const std::string temperatureText = temperature.writeAveragesStatistics("Translational");
    EXPECT_FALSE(temperatureText.contains("[K]")) << temperatureText;
    EXPECT_TRUE(temperatureText.contains(std::format("[{}]", Units::unitOfTemperatureString))) << temperatureText;
  }

  // the units of RASPA are what they were
  const nlohmann::json json = loading.jsonAveragesStatistics(components, std::nullopt, std::nullopt);
  EXPECT_NEAR(json["a"]["density"]["mean"][std::format("[{}]", Units::unitOfDensityString)].get<double>(),
              mass * 5.0 / 1000.0 / (1000.0 * 1.0e-30 * Units::AvogadroConstant), 1.0e-6);
  EXPECT_TRUE(pressure.jsonAveragesStatistics(false).contains("isotropicPressure [Pa]"));
  EXPECT_TRUE(temperature.writeAveragesStatistics("Translational").contains("[K]"));
}
