#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "input_reader_fixtures.hpp"
#include "molecule_fixtures.hpp"

import std;

import int3;
import double3;
import json;
import simulationbox;
import randomnumbers;
import forcefield;
import framework;
import component;
import molecule;
import atom;
import system;
import cbmc;
import input_reader;
import dctst;
import dctst_settings;
import dctst_barrier;
import dctst_free_energy;
import dctst_free_energy_settings;
import cross_links;

// The seam of the box on the barrier top, the committor of an asymmetric profile, the components the trajectories
// hold in place, and the settings the drivers check for themselves.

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

nlohmann::json transmissionInput()
{
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "DynamicallyCorrectedTST";
  input["Components"][0].erase("SwapProbability");
  input["RandomSeed"] = 17;
  input["Systems"][0]["dcTST"] = {{"TaggedComponent", "methane"},
                                  {"BarrierPosition", {0.25, 0.0, 0.0}},
                                  {"BarrierNormal", {1.0, 0.0, 0.0}},
                                  {"LatticeDistance", 30.69253},
                                  {"TrajectoryTime", 0.1}};
  return input;
}

void writeInput(const nlohmann::json& input)
{
  std::ofstream stream("simulation.json");
  stream << input.dump(2);
}

System makeCO2System(std::size_t numberOfMolecules)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
  const Component co2 = Component::makeCO2(forceField, 0, true);
  return System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {co2}, {}, {numberOfMolecules}, 5);
}

DcTSTFreeEnergySettings makeFreeEnergySettings()
{
  DcTSTFreeEnergySettings settings;
  settings.taggedComponentName = "CO2";
  settings.taggedComponent = 0;
  settings.barrierPosition = double3(0.25, 0.0, 0.0);
  settings.barrierNormal = double3(1.0, 0.0, 0.0);
  settings.latticeDistance = 11.8671;
  settings.flatteningBias = false;
  settings.numberOfPilotCycles = 0;
  settings.numberOfReplicas = 1;
  return settings;
}
}  // namespace

// The lattice distance is the whole fraction of the repeat distance of the box, not the number as typed: with
// 12.28 for a period of 49.128 the seam of the box at +-period/2 folded 0.004 A beside the barrier plane, and the
// slab between them had five preimages where every other point of the reduced coordinate has four.
TEST(DCTST_SEAM_AND_COMMITTOR, the_lattice_distance_is_a_whole_fraction_of_the_period)
{
  const double period = 49.128;
  const SimulationBox box(period, period, period);
  for (const double typed : {12.28, 12.284})
  {
    const DcTSTBarrier barrier(box, double3(0.0, 0.0, 0.0), double3(1.0, 0.0, 0.0), typed);
    EXPECT_DOUBLE_EQ(barrier.lambda, period / 4.0);

    // the reduced coordinate is continuous across the seam of the box, which is a barrier plane
    const double below = barrier.reducedCoordinate(barrier.projection(box, double3(0.5 * period - 1e-6, 3.0, 4.0)));
    const double above = barrier.reducedCoordinate(barrier.projection(box, double3(0.5 * period + 1e-6, 3.0, 4.0)));
    EXPECT_NEAR(below, -1e-6, 1e-9);
    EXPECT_NEAR(above, 1e-6, 1e-9);

    // every reduced coordinate has the same number of preimages: a uniform scan of the box fills the bins evenly
    constexpr std::size_t numberOfBins = 3071;  // 0.004 A per bin
    std::vector<std::size_t> histogram(numberOfBins, 0uz);
    constexpr std::size_t numberOfPoints = 3071uz * 4uz * 16uz;
    for (std::size_t i = 0; i < numberOfPoints; ++i)
    {
      const double x = (static_cast<double>(i) + 0.5) * period / static_cast<double>(numberOfPoints);
      ++histogram[barrier.bin(barrier.projection(box, double3(x, 0.0, 0.0)), numberOfBins)];
    }
    const auto [lowest, highest] = std::minmax_element(histogram.begin(), histogram.end());
    EXPECT_LE(*highest - *lowest, 2uz) << "typed lattice distance " << typed;
  }
}

// A profile of 100 points fills every fourth bin of the committor table. The bins between took the mirror image
// across the barrier before the interpolation, so that an asymmetric barrier was symmetrized under the exponential.
TEST(DCTST_SEAM_AND_COMMITTOR, the_committor_of_an_asymmetric_profile_keeps_its_asymmetry)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  ScopedCurrentPath currentPath(workspace.path());
  writeInput(transmissionInput());
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);

  // a barrier of 12 kT that is narrow towards cage A and wide towards cage B
  const double lambda = driver.barrier.lambda;
  const auto betaF = [&](double q)
  {
    const double width = (q < 0.0) ? 0.04 * lambda : 0.16 * lambda;
    return 12.0 * std::exp(-0.5 * q * q / (width * width));
  };
  for (const std::size_t numberOfProfilePoints : {100uz, 200uz, 400uz})
  {
    std::vector<double> q, f;
    for (std::size_t m = 0; m < numberOfProfilePoints; ++m)
    {
      q.push_back(-0.5 * lambda + static_cast<double>(m) * lambda / static_cast<double>(numberOfProfilePoints));
      f.push_back(betaF(q.back()));
    }
    driver.buildCommittorTable(q, f, 0.0);
    ASSERT_EQ(driver.committorTable.size(), 400uz);

    // the committor from the function itself
    constexpr std::size_t fine = 40000;
    std::vector<double> cumulative(fine + 1uz, 0.0);
    for (std::size_t i = 0; i < fine; ++i)
    {
      const double x = -0.5 * lambda + (static_cast<double>(i) + 0.5) * lambda / static_cast<double>(fine);
      cumulative[i + 1uz] = cumulative[i] + std::exp(betaF(x) - 12.0);
    }
    for (std::size_t i = 0; i < 400uz; ++i)
    {
      const double reference = cumulative[(2uz * i + 1uz) * fine / 800uz] / cumulative.back();
      EXPECT_NEAR(driver.committorTable[i], reference, 0.02) << "bin " << i << " of " << numberOfProfilePoints;
    }
    // at the top: the smaller part of the weight lies on the narrow side (1/2 for the symmetrized profile)
    EXPECT_LT(driver.committorTable[200], 0.3);
  }

  // a profile that ends beyond the barrier still takes the missing bins from its mirror image
  {
    std::vector<double> q, f;
    for (std::size_t m = 0; m < 70uz; ++m)
    {
      q.push_back(-0.5 * lambda + static_cast<double>(m) * lambda / 100.0);
      f.push_back(12.0 * std::exp(-0.5 * q.back() * q.back() / (0.01 * lambda * lambda)));
    }
    driver.buildCommittorTable(q, f, 0.0);
    ASSERT_EQ(driver.committorTable.size(), 400uz);
    EXPECT_NEAR(driver.committorTable[200], 0.5, 0.02);
    EXPECT_NEAR(driver.committorTable[399], 1.0, 1e-3);
  }
}

// A component without a Monte Carlo move is part of the fixed environment of the constrained ensemble, and of the
// trajectories: it was given thermal velocities and integrated. The trajectories conserve their energy with such a
// component held in place.
TEST(DCTST_SEAM_AND_COMMITTOR, trajectories_hold_the_components_without_moves_in_place)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  ScopedCurrentPath currentPath(workspace.path());
  writeInput(transmissionInput());
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);

  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
  Component cation = Component::makeMethane(forceField, 0);
  cation.name = "cation";
  cation.type = Component::Type::Cation;
  Component methane = Component::makeMethane(forceField, 1);
  driver.systems[0] =
      System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {cation, methane}, {}, {8, 8}, 5);
  driver.settings.taggedComponent = 1;
  driver.barrier =
      DcTSTBarrier(driver.systems[0].simulationBox, double3(0.25, 0.0, 0.0), double3(1.0, 0.0, 0.0), 11.8671);
  driver.cageLattice =
      DcTSTCageLattice(driver.systems[0].framework->simulationBox, driver.systems[0].framework->numberOfUnitCells,
                       driver.barrier.point + 0.5 * driver.barrier.lambda * driver.barrier.normal);
  driver.setup();
  driver.createConstrainedConfiguration(0);

  System& system = driver.systems[0];
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();
  std::vector<double3> before;
  for (std::size_t m = 0; m < 8uz; ++m) before.push_back(system.spanOfMolecule(0, m).front().position);

  driver.launchTrajectories(0, 0, 0);

  const DcTSTTransmissionAccumulator& accumulator = driver.transmission[0];
  ASSERT_GT(accumulator.numberOfTrajectories, 0uz);
  EXPECT_LT(accumulator.maximumRelativeEnergyDrift, 1e-3);
  // (the trajectories run on copies: the Monte Carlo state is untouched either way)
  for (std::size_t m = 0; m < 8uz; ++m)
  {
    EXPECT_DOUBLE_EQ(system.spanOfMolecule(0, m).front().position.x, before[m].x);
  }
}

// The handover times belong to the event-terminated trajectories: settings filled in by hand kept the default list
// with "FixedTime", which switched the hybrid estimator on with accumulators that are never filled.
TEST(DCTST_SEAM_AND_COMMITTOR, handover_times_are_dropped_for_fixed_time_trajectories)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  ScopedCurrentPath currentPath(workspace.path());
  writeInput(transmissionInput());
  InputReader reader("simulation.json");
  reader.dctstSettings.trajectoryTermination = DcTSTSettings::TrajectoryTermination::FixedTime;
  reader.dctstSettings.handoverTimes = {0.02, 0.05};
  DynamicallyCorrectedTST driver(reader);
  EXPECT_TRUE(driver.settings.handoverTimes.empty());
  EXPECT_TRUE(driver.transmission[0].hybridOccupancySigned.empty());
}

// A grown molecule carries the component it was grown for, and the molecule records the component of their place in
// the system, whatever id the component was constructed with.
TEST(DCTST_SEAM_AND_COMMITTOR, grown_molecules_and_molecule_records_carry_their_component)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
  // both components constructed with id 0
  const Component first = Component::makeMethane(forceField, 0);
  Component second = Component::makeMethane(forceField, 0);
  second.name = "second";
  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {first, second}, {}, {2, 3}, 5);

  for (const Molecule& molecule : system.moleculeData)
  {
    const std::size_t expected = (&molecule - system.moleculeData.data() < 2) ? 0uz : 1uz;
    EXPECT_EQ(molecule.componentId, expected);
  }

  RandomNumber random(3);
  std::optional<CBMC::GrowResult> grown;
  for (std::size_t attempt = 0; attempt < 1000uz && !grown.has_value(); ++attempt)
  {
    grown = CBMC::growNewMolecule(
        random, system.makeGrowContext(CBMC::CutOffMode::Full), system.components[1],
        CBMC::NewMoleculeIdentity{.componentId = 1uz, .moleculeId = system.numberOfMolecules()});
  }
  ASSERT_TRUE(grown.has_value());
  for (const Atom& atom : grown->atoms) EXPECT_EQ(static_cast<std::size_t>(atom.componentId), 1uz);
  EXPECT_EQ(grown->molecule.componentId, 1uz);
}

// The settings the input reader checks, checked by the free-energy driver for a construction by hand: zero blocks
// indexed a histogram that does not exist, zero bins took a modulo by zero.
TEST(DCTST_FREE_ENERGY_CHECKS, programmatic_settings_are_held_to_the_rules_of_the_input_reader)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());

  auto build = [](auto&& change, std::size_t numberOfBlocks = 5uz)
  {
    DcTSTFreeEnergySettings settings = makeFreeEnergySettings();
    change(settings);
    DcTSTFreeEnergyParameters parameters;
    parameters.numberOfBlocks = numberOfBlocks;
    parameters.randomSeed = 17;
    DynamicallyCorrectedTSTFreeEnergy driver(makeCO2System(8), settings, parameters);
  };
  EXPECT_NO_THROW(build([](DcTSTFreeEnergySettings&) {}));
  EXPECT_THROW(build([](DcTSTFreeEnergySettings&) {}, 0uz), std::runtime_error);
  EXPECT_THROW(build([](DcTSTFreeEnergySettings& s) { s.numberOfFreeEnergyBins = 0; }), std::runtime_error);
  EXPECT_THROW(build([](DcTSTFreeEnergySettings& s) { s.whamTolerance = 0.0; }), std::runtime_error);
  EXPECT_THROW(build([](DcTSTFreeEnergySettings& s) { s.whamMaximumIterations = 0; }), std::runtime_error);
  EXPECT_THROW(build([](DcTSTFreeEnergySettings& s) { s.reinsertionTaggedProbability = 1.5; }), std::runtime_error);
  // (with reinsertions alone a bead outside the support of its window is never moved again: the translation is
  // what brings it in)
  EXPECT_THROW(build([](DcTSTFreeEnergySettings& s) { s.reinsertionTaggedProbability = 1.0; }), std::runtime_error);
  EXPECT_NO_THROW(build([](DcTSTFreeEnergySettings& s) { s.reinsertionTaggedProbability = 0.99; }));
  EXPECT_THROW(build([](DcTSTFreeEnergySettings& s) { s.taggedMoveFraction = -0.1; }), std::runtime_error);
  EXPECT_THROW(build([](DcTSTFreeEnergySettings& s)
                     {
                       s.mirrorSymmetry = true;
                       s.cageOccupancies = std::make_pair(1uz, 0uz);
                     }),
               std::runtime_error);
}

// The report of the geometry: the number of cages along the normal is the repeat distance of the box over the lattice
// distance (the projection of the box widths on an oblique normal is longer than that), and the cage center is in
// fractions of the unit cell, as 'CageCenter' is given, also with more than one cage in a cell.
TEST(DCTST_FREE_ENERGY_CHECKS, the_report_counts_the_cages_of_an_oblique_normal_and_the_center_in_the_unit_cell)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  DcTSTFreeEnergyParameters parameters;
  parameters.numberOfBlocks = 5;
  parameters.randomSeed = 17;
  auto reported = [](const std::string& label)
  {
    for (const auto& entry : std::filesystem::directory_iterator("output"))
    {
      std::ifstream file(entry.path());
      for (std::string line; std::getline(file, line);)
      {
        if (!line.starts_with(label)) continue;
        std::istringstream values(line.substr(label.size()));
        std::vector<double> numbers;
        for (double value; values >> value;) numbers.push_back(value);
        return numbers;
      }
    }
    return std::vector<double>{};
  };

  {
    DcTSTFreeEnergySettings settings = makeFreeEnergySettings();
    settings.barrierNormal = double3(1.0, 1.0, 0.0);
    settings.latticeDistance = 2.0 * 11.8671 / std::numbers::sqrt2;  // the period of the two cells along (1 1 0)
    DynamicallyCorrectedTSTFreeEnergy driver(makeCO2System(8), settings, parameters);
    driver.setup();
    const std::vector<double> cages = reported("Cages along the normal in the box:");
    ASSERT_EQ(cages.size(), 1uz);
    EXPECT_NEAR(cages[0], 1.0, 1e-3);
  }
  std::filesystem::remove_all("output");
  {
    DcTSTFreeEnergySettings settings = makeFreeEnergySettings();
    settings.latticeDistance = 0.5 * 11.8671;
    settings.cagesPerUnitCell = int3(2, 2, 2);
    settings.cageCenter = double3(0.25, 0.25, 0.75);
    DynamicallyCorrectedTSTFreeEnergy driver(makeCO2System(8), settings, parameters);
    driver.setup();
    const std::vector<double> center = reported("Cage center (unit-cell fractional):");
    ASSERT_EQ(center.size(), 3uz);
    EXPECT_NEAR(center[0], 0.25, 1e-3);
    EXPECT_NEAR(center[1], 0.25, 1e-3);
    EXPECT_NEAR(center[2], 0.75, 1e-3);
    const std::vector<double> cages = reported("Cages along the normal in the box:");
    ASSERT_EQ(cages.size(), 1uz);
    EXPECT_NEAR(cages[0], 4.0, 1e-3);
  }
}

// The plain reaction coordinate is periodic: explicit window centers are points of a circle (the gap across
// +-lambda/2 counts for the stiffness), and a 'WindowRange' of the whole period is that period, not an interval
// with a window on both of its ends.
TEST(DCTST_FREE_ENERGY_CHECKS, windows_of_the_plain_coordinate_are_laid_out_on_the_period)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  DcTSTFreeEnergyParameters parameters;
  parameters.numberOfBlocks = 5;
  parameters.randomSeed = 17;

  {
    DcTSTFreeEnergySettings settings = makeFreeEnergySettings();
    settings.windowCenters = {-5.5, 5.5};
    DynamicallyCorrectedTSTFreeEnergy driver(makeCO2System(8), settings, parameters);
    driver.setup();
    driver.buildWindows();
    const double gap = driver.barrier.lambda - 11.0;
    ASSERT_EQ(driver.windows.size(), 2uz);
    EXPECT_NEAR(driver.windows[0].stiffness, 4.0 / (gap * gap), 1e-9);
    // two windows next to each other across +-lambda/2, and 11 A of the period without one: an arc that ends at
    // the window at -5.5, not windows that go around the period
    EXPECT_FALSE(driver.windowsClosePeriod);
    ASSERT_TRUE(driver.windowsOpenAfterCenter.has_value());
    EXPECT_NEAR(driver.windowsOpenAfterCenter.value(), -5.5, 1e-9);
  }
  {
    // an arc of windows about the cage center, across +-lambda/2: the part of the period it leaves open is in the
    // middle of the sorted centers
    DcTSTFreeEnergySettings settings = makeFreeEnergySettings();
    settings.windowCenters = {4.9, 5.4, 5.9, 6.4, 6.9};
    DynamicallyCorrectedTSTFreeEnergy driver(makeCO2System(8), settings, parameters);
    driver.setup();
    driver.buildWindows();
    const double lambda = driver.barrier.lambda;
    ASSERT_EQ(driver.windows.size(), 5uz);
    EXPECT_FALSE(driver.windowsClosePeriod);
    ASSERT_TRUE(driver.windowsOpenAfterCenter.has_value());
    EXPECT_NEAR(driver.windowsOpenAfterCenter.value(), 6.9 - lambda, 1e-9);
  }
  {
    // centers outside the period are folded into it
    DcTSTFreeEnergySettings settings = makeFreeEnergySettings();
    settings.windowCenters = {0.0, 7.0, 10.0};
    DynamicallyCorrectedTSTFreeEnergy driver(makeCO2System(8), settings, parameters);
    driver.setup();
    driver.buildWindows();
    const double lambda = driver.barrier.lambda;
    ASSERT_EQ(driver.windows.size(), 3uz);
    EXPECT_NEAR(driver.windows[1].center, 7.0 - lambda, 1e-9);
    EXPECT_NEAR(driver.windows[2].center, 10.0 - lambda, 1e-9);
    EXPECT_NEAR(driver.windows[0].stiffness, 4.0 / ((lambda - 10.0) * (lambda - 10.0)), 1e-9);
  }
  {
    // the whole period as a range: no window twice on the same plane
    DcTSTFreeEnergySettings settings = makeFreeEnergySettings();
    settings.numberOfWindows = 4;
    DynamicallyCorrectedTSTFreeEnergy probe(makeCO2System(8), settings, parameters);
    const double lambda = probe.barrier.lambda;
    settings.windowRange = std::make_pair(0.0, lambda);
    DynamicallyCorrectedTSTFreeEnergy driver(makeCO2System(8), settings, parameters);
    driver.setup();
    driver.buildWindows();
    ASSERT_EQ(driver.windows.size(), 4uz);
    for (std::size_t i = 0; i < 4uz; ++i)
    {
      for (std::size_t j = i + 1uz; j < 4uz; ++j)
      {
        EXPECT_GT(std::abs(driver.barrier.reducedCoordinate(driver.windows[i].center - driver.windows[j].center)),
                  0.2 * lambda);
      }
    }
    EXPECT_TRUE(driver.windowsClosePeriod);
  }
  {
    // windows over a part of the period do not go around it
    DcTSTFreeEnergySettings settings = makeFreeEnergySettings();
    settings.numberOfWindows = 5;
    settings.windowRange = std::make_pair(-1.0, 1.0);
    DynamicallyCorrectedTSTFreeEnergy driver(makeCO2System(8), settings, parameters);
    driver.setup();
    driver.buildWindows();
    ASSERT_EQ(driver.windows.size(), 5uz);
    EXPECT_FALSE(driver.windowsClosePeriod);
    // (the open part is the one across +-lambda/2: the arc ends at its last window)
    ASSERT_TRUE(driver.windowsOpenAfterCenter.has_value());
    EXPECT_NEAR(driver.windowsOpenAfterCenter.value(), 1.0, 1e-9);
  }
}

// The transmission coefficient takes the speed of the tagged bead from its effective mass along the normal: a FIXED
// bond of the molecule (RATTLE) moves its partner along, which that mass of the free bead left out. And bonds between
// molecules tie the tagged molecule to others. Both are refused by the free-energy driver.
TEST(DCTST_FREE_ENERGY_CHECKS, constrained_or_linked_tagged_molecules_are_refused)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  DcTSTFreeEnergyParameters parameters;
  parameters.numberOfBlocks = 5uz;
  parameters.randomSeed = 17;

  System constrained = makeCO2System(8);
  constrained.components[0].distanceConstraints.push_back(Component::DistanceConstraint{0, 1, 1.149});
  EXPECT_THROW(DynamicallyCorrectedTSTFreeEnergy(constrained, makeFreeEnergySettings(), parameters),
               std::runtime_error);

  System linked = makeCO2System(8);
  linked.crossLinks.bondTypes.push_back(CrossLinkBondType{});
  linked.crossLinks.links.push_back(CrossLink{{0, 0, 0}, {0, 1, 0}, 0});
  linked.crossLinks.rebuildIndex();
  EXPECT_THROW(DynamicallyCorrectedTSTFreeEnergy(linked, makeFreeEnergySettings(), parameters), std::runtime_error);
}

// A massless site outside a rigid group can not be integrated: the bath and the velocity initialization of the
// trajectories divide by its mass (as in the molecular-dynamics drivers). The thermal speed of the free-energy
// driver is that of the reaction bead, which then has no inverse effective mass. And the transmission driver refuses
// FIXED bonds of the tagged molecule as the free-energy driver does.
TEST(DCTST_FREE_ENERGY_CHECKS, massless_flexible_sites_and_constrained_tagged_molecules_are_refused)
{
  {
    DcTSTFreeEnergyParameters parameters;
    parameters.numberOfBlocks = 5uz;
    parameters.randomSeed = 17;
    TemporaryDirectory workspace;
    ScopedCurrentPath currentPath(workspace.path());
    System massless = makeCO2System(8);
    Component& co2 = massless.components[0];
    co2.rigid = false;
    co2.fragmentGraph.atomFragmentIds.clear();
    co2.pseudoAtomMasses.assign(co2.pseudoAtomMasses.size(), 0.0);
    for (auto& [atom, mass] : co2.definedAtoms) mass = 0.0;
    EXPECT_THROW(DynamicallyCorrectedTSTFreeEnergy(massless, makeFreeEnergySettings(), parameters),
                 std::runtime_error);
  }

  {
    TemporaryDirectory workspace;
    workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
    workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
    workspace.write("methane.json", molecule_fixtures::kMethaneJson);
    ScopedCurrentPath currentPath(workspace.path());
    writeInput(transmissionInput());
    InputReader reader("simulation.json");
    Component& methane = reader.systems.front().components[0];
    methane.rigid = false;
    methane.fragmentGraph.atomFragmentIds.clear();
    methane.pseudoAtomMasses.assign(methane.pseudoAtomMasses.size(), 0.0);
    for (auto& [atom, mass] : methane.definedAtoms) mass = 0.0;
    EXPECT_THROW(DynamicallyCorrectedTST{reader}, std::runtime_error);
  }
  {
    TemporaryDirectory workspace;
    workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
    workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
    workspace.write("methane.json", molecule_fixtures::kMethaneJson);
    ScopedCurrentPath currentPath(workspace.path());
    writeInput(transmissionInput());
    InputReader reader("simulation.json");
    reader.systems.front().components[0].distanceConstraints.push_back(Component::DistanceConstraint{0, 0, 1.0});
    EXPECT_THROW(DynamicallyCorrectedTST{reader}, std::runtime_error);
  }
}

// The smoothed column displacement of another molecule is the counterpart of Q_local: over a completed sequence of
// hops it adds up to the signed number of windows of the column that were crossed. The smooth coordinate of the
// center of a cage is its column index (A' = -2, A = -1, B = 0, B' = +1) plus one half, clamped to [-3/2, 3/2].
TEST(DCTST_SEAM_AND_COMMITTOR, the_smoothed_column_displacement_counts_what_Q_local_counts)
{
  const auto step = [](std::optional<int> before, double smoothBefore, std::optional<int> now, double smoothNow,
                       std::optional<int> afterAxialHop = std::nullopt)
  { return DynamicallyCorrectedTST::smoothColumnDisplacement(before, smoothBefore, now, smoothNow, afterAxialHop); };

  // inside a cage, and through the window between A and B: the coordinate is continuous
  EXPECT_DOUBLE_EQ(step(-1, -0.7, -1, -0.4), 0.3);
  EXPECT_DOUBLE_EQ(step(-1, -0.05, 0, 0.02, 0), 0.07);
  // from the center of A to the center of B: one crossing
  EXPECT_DOUBLE_EQ(step(-1, -0.5, -1, -0.05) + step(-1, -0.05, 0, 0.02, 0) + step(0, 0.02, 0, 0.5), 1.0);
  // an entry starts from the center of the cage, an exit is taken back to it; outside the column nothing counts
  EXPECT_DOUBLE_EQ(step(std::nullopt, 0.0, 0, 0.8), 0.3);
  EXPECT_DOUBLE_EQ(step(0, 0.8, std::nullopt, 0.0), -0.3);
  EXPECT_DOUBLE_EQ(step(std::nullopt, 0.0, std::nullopt, 0.0), 0.0);
  // The configuration at the start is such an entry for the molecules that are in the column then: one that starts
  // off-center in A and leaves the column from there has crossed nothing. Counted from nought it had moved by its
  // offset.
  EXPECT_NEAR(step(std::nullopt, 0.0, -1, -0.2) + step(-1, -0.2, -1, -0.4) + step(-1, -0.4, std::nullopt, 0.0), 0.0,
              1.0e-15);

  // A ring of four cages: B' and A' are neighbours through the fourth window, which is not a window of the column
  // and does not change Q_local. The clamped coordinates on its two sides differ by three cages.
  EXPECT_DOUBLE_EQ(step(1, 1.5, -2, -1.5), 0.0);
  EXPECT_DOUBLE_EQ(step(-2, -1.5, 1, 1.5), 0.0);
  // (an exit at the center of the old cage and an entry at the center of the new one)
  EXPECT_DOUBLE_EQ(step(1, 1.25, -2, -1.5), 0.25);
  // once around the ring from the center of B: the three windows of the column
  EXPECT_DOUBLE_EQ(
      step(0, 0.5, 1, 1.5, 1) + step(1, 1.5, -2, -1.5) + step(-2, -1.5, -1, -0.5, -1) + step(-1, -0.5, 0, 0.5, 0), 3.0);

  // A diagonal crossing: through the window from A to B and out of the column sideways in one step. Q_local counts
  // the crossing, and the molecule leaves from the center of B.
  EXPECT_DOUBLE_EQ(step(-1, -0.5, std::nullopt, 0.0, 0), 1.0);
  EXPECT_DOUBLE_EQ(step(0, 0.5, std::nullopt, 0.0, -1), -1.0);
  // (through the fourth window of the ring and out: no window of the column was crossed)
  EXPECT_DOUBLE_EQ(step(1, 1.5, std::nullopt, 0.0), 0.0);
}

// The rate of a conditioned run goes into the fit with the number of its trajectory pairs, as a class of the run
// itself does with one member per pair. It had twice that.
TEST(DCTST_SEAM_AND_COMMITTOR, a_conditioned_run_weighs_as_its_trajectory_pairs)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  ScopedCurrentPath currentPath(workspace.path());
  writeInput(transmissionInput());
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);
  const nlohmann::json conditioned = {{"dcTST", {{"cageOccupancies", {2, 1}}}},
                                      {"results", {{"numberOfTrajectoryPairs", 300}, {"umbrella", {{"kSelf", 0.5}}}}}};
  workspace.write("conditioned.json", conditioned.dump());
  driver.settings.occupancyRateInputs = {"conditioned.json"};
  driver.loadOccupancyRates();
  const std::pair<std::size_t, std::size_t> occupancies{2uz, 1uz};
  ASSERT_TRUE(driver.externalRates.contains(occupancies));
  EXPECT_DOUBLE_EQ(driver.externalRates[occupancies].rate, 0.5);
  EXPECT_DOUBLE_EQ(driver.externalRates[occupancies].weight, 300.0);
}

TEST(DCTST_SEAM_AND_COMMITTOR, opposite_commitments_cancel_in_the_markov_tail_but_both_use_the_fit)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  ScopedCurrentPath currentPath(workspace.path());
  writeInput(transmissionInput());
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);
  driver.plateauIndices = {driver.numberOfTimes - 1};
  driver.handoverSteps = {1};
  driver.externalRates[{1, 0}].rate = 1.0;
  driver.externalRates[{1, 1}].rate = 2.0;
  driver.externalRates[{2, 0}].rate = 3.0;
  driver.transmission.assign(1, DcTSTTransmissionAccumulator(1, 2, 1, driver.numberOfTimes, 1, 0));
  auto& accumulator = driver.transmission.front();
  accumulator.numberOfTrajectoryPairs[0] = 2;
  accumulator.numberOfTrajectories = 4;
  accumulator.speed[0] = 2.0;
  accumulator.selfCommitted[0].back() = 1.0;
  DcTSTTransmissionAccumulator::NeighbourhoodState state;
  state.column.nB = 3;
  accumulator.hybridOccupancy[0][state.column] = {2.0, 2};
  accumulator.hybridOccupancySigned[0][state.column] = 0.0;
  for (const bool fullNeighbourhood : {false, true})
  {
    if (fullNeighbourhood)
    {
      accumulator.hybridNeighbourhood[0][state] = {2.0, 2};
      accumulator.hybridNeighbourhoodSigned[0][state] = 0.0;
    }
    const auto result = driver.analyzeTransmission();
    ASSERT_TRUE(result.rates && result.rates->fitValid);
    ASSERT_EQ(result.hybrid.size(), 1uz);
    EXPECT_DOUBLE_EQ(result.hybrid[0].unmeasuredWeight, 0.5);
    EXPECT_DOUBLE_EQ(result.hybrid[0].markovTable, 0.0);
  }
}

// A hop to the next cage along a lattice axis is registered half a cell plus the commit distance from the center of
// the cage the molecule is committed to. The commit distance is a length along the normal: on a lateral axis whose
// cage planes are closer than twice that length the threshold was beyond the center of the next cage (1.75 cells for
// planes 4 A apart and a commit distance of 5 A), and the molecule was counted in the column it had left.
TEST(DCTST_SEAM_AND_COMMITTOR, a_hop_is_registered_at_the_center_of_the_next_cage_at_the_latest)
{
  // along the normal, the default commit distance of half the lattice distance: the center of the next cage
  EXPECT_DOUBLE_EQ(DynamicallyCorrectedTST::hopThresholdAlongAxis(6.0, 12.0), 1.0);
  // a commit distance well inside the cage: half a cell and that distance
  EXPECT_DOUBLE_EQ(DynamicallyCorrectedTST::hopThresholdAlongAxis(1.0, 8.0), 0.625);
  // lateral axes with planes closer than twice the commit distance
  EXPECT_DOUBLE_EQ(DynamicallyCorrectedTST::hopThresholdAlongAxis(5.0, 4.0), 1.0);
  EXPECT_DOUBLE_EQ(DynamicallyCorrectedTST::hopThresholdAlongAxis(5.0, 9.0), 1.0);
  for (const double spacing : {0.5, 3.0, 7.5, 12.0, 40.0})
  {
    const double threshold = DynamicallyCorrectedTST::hopThresholdAlongAxis(6.0, spacing);
    EXPECT_GT(threshold, 0.5);
    EXPECT_LE(threshold, 1.0);
  }
}

// The conditioned kappas of the event-terminated estimator are those of the members that ended by an event, and
// f_cond and epsilon_cond compare them with the committed kappa_S of those same members. They were divided by the
// committed kappa_S of all the pairs.
TEST(DCTST_SEAM_AND_COMMITTOR, the_conditioned_event_ratios_are_those_of_the_event_ended_members)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  ScopedCurrentPath currentPath(workspace.path());
  writeInput(transmissionInput());
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);
  driver.plateauIndices = {driver.numberOfTimes - 1};
  driver.handoverSteps.clear();
  driver.transmission.assign(1, DcTSTTransmissionAccumulator(1, 2, 1, driver.numberOfTimes, 0, 1));
  auto& accumulator = driver.transmission.front();
  // four pairs with |qdot| = 1: the committed kappa_S of all of them is 0.5
  accumulator.numberOfTrajectoryPairs[0] = 4;
  accumulator.numberOfTrajectories = 8;
  accumulator.speed[0] = 4.0;
  accumulator.selfCommitted[0].back() = 2.0;
  // four of the eight members ended by an event: their kappa_S^event is 0.6, their kappa_C^event 0.75 and their
  // committed kappa_S 0.8
  ASSERT_EQ(accumulator.byEvent.size(), 1uz);
  DcTSTTransmissionAccumulator::EventOrderSums& sums = accumulator.byEvent.front();
  sums.numberOfEventTerminatedTrajectories = 4;
  sums.speedTerminated[0] = 4.0;
  sums.selfConditioned[0] = 1.2;
  sums.collectiveConditioned[0] = 1.5;
  ASSERT_EQ(sums.selfCommittedConditioned.size(), 1uz);
  sums.selfCommittedConditioned[0] = 1.6;

  const auto result = driver.analyzeTransmission();
  ASSERT_EQ(result.eventOrders.size(), 1uz);
  const auto& order = result.eventOrders.front();
  EXPECT_NEAR(result.selfCommitted.back(), 0.5, 1e-12);
  EXPECT_NEAR(order.selfEventConditioned, 0.6, 1e-12);
  EXPECT_NEAR(order.collectiveEventConditioned, 0.75, 1e-12);
  EXPECT_NEAR(order.selfCommittedConditioned, 0.8, 1e-12);
  // (0.6 / 0.5 = 1.2 and 0.75 / 0.5 - 1 = 0.5 against the kappa of all the pairs)
  EXPECT_NEAR(order.backCorrelationFactorConditioned, 0.75, 1e-12);
  EXPECT_NEAR(order.collectiveExcessConditioned, 0.75 / 0.8 - 1.0, 1e-12);
}

// With the mirror symmetry a pair is in the class of its forward member and in that of its time-reversed member.
// With as many other molecules in cage A as in cage B the two are one class: the pair enters its sums twice, as the
// flux of both of its members, and is one pair. It was counted as two members.
TEST(DCTST_SEAM_AND_COMMITTOR, a_pair_between_equally_filled_cages_is_one_member_of_its_class)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  workspace.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  ScopedCurrentPath currentPath(workspace.path());
  writeInput(transmissionInput());
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);

  // the tagged molecule alone: no other molecule in either cage
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeITQ29(forceField, int3(2, 2, 2));
  const Component methane = Component::makeMethane(forceField, 0);
  driver.systems[0] = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {methane}, {}, {1}, 5);
  driver.settings.taggedComponent = 0;
  driver.barrier =
      DcTSTBarrier(driver.systems[0].simulationBox, double3(0.25, 0.0, 0.0), double3(1.0, 0.0, 0.0), 11.8671);
  driver.cageLattice =
      DcTSTCageLattice(driver.systems[0].framework->simulationBox, driver.systems[0].framework->numberOfUnitCells,
                       driver.barrier.point + 0.5 * driver.barrier.lambda * driver.barrier.normal);
  driver.setup();
  driver.cageLatticeInconsistency.reset();
  driver.mirroredOccupancyClasses = true;
  driver.createConstrainedConfiguration(0);

  System& system = driver.systems[0];
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();
  driver.launchTrajectories(0, 0, 0);
  driver.launchTrajectories(0, 0, 1);

  const DcTSTTransmissionAccumulator& accumulator = driver.transmission[0];
  ASSERT_GT(accumulator.numberOfTrajectoryPairs[0], 0uz);
  ASSERT_EQ(accumulator.classes.size(), 1uz);
  const auto& [occupancies, sums] = *accumulator.classes.begin();
  EXPECT_EQ(occupancies.first, 1uz);
  EXPECT_EQ(occupancies.second, 0uz);
  EXPECT_EQ(sums.members, accumulator.numberOfTrajectoryPairs[0]);
  // (both members of every pair hop from the cage with the tagged molecule to the empty one)
  EXPECT_NEAR(sums.speed[0], 2.0 * accumulator.speed[0], 1e-9 * accumulator.speed[0]);
}
