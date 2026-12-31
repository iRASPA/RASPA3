#include <gtest/gtest.h>

import std;

import int3;
import double3;
import json;
import finite_value;
import simulationbox;
import forcefield;
import framework;
import component;
import system;
import input_reader;
import dctst;
import dctst_settings;
import dctst_barrier;
import dctst_free_energy;
import dctst_free_energy_settings;
import nldft;
import structure_input;
import crystal;
import pair_interactions;
import energy_shared_ewald;
import energy_shared_electrostatic_potential_grid;

// The transmission driver, the free-energy driver and the density-functional driver of the dynamically corrected
// transition state theory and of the classical density functional: the rate they take from the file of a conditioned
// run, the cage a tagged molecule commits to, when a parabola is a fit of the barrier top, the occupancies on the
// dividing plane, the settings they refuse, and the cut-off that splits the potential of the framework.

namespace
{
// The drivers write below the current directory: every test works in a directory of its own there.
class Workspace
{
 public:
  explicit Workspace(std::string_view name)
      : original_(std::filesystem::current_path()),
        path_(original_ / std::format("dctst_and_nldft_driver_fixes_{}", name))
  {
    std::error_code ignored;
    std::filesystem::remove_all(path_, ignored);
    std::filesystem::create_directories(path_);
    std::filesystem::current_path(path_);
  }
  Workspace(const Workspace&) = delete;
  Workspace& operator=(const Workspace&) = delete;
  ~Workspace()
  {
    std::error_code ignored;
    std::filesystem::current_path(original_, ignored);
    std::filesystem::remove_all(path_, ignored);
  }

 private:
  std::filesystem::path original_;
  std::filesystem::path path_;
};

void writeFile(const std::string& name, std::string_view contents)
{
  std::ofstream stream(name);
  stream << contents;
}

// A framework of one atom in a unit cell of 20 x 4 x 8 A with one cage per cell: channels along a, and the windows
// between the cages on the planes a = const, 20 A apart. The atom is 1.3 A from the center of a window, inside the
// repulsion of a Lennard-Jones pair of size 1.5 A that is cut off at 2.2 A, which is less than the distance of
// every other atom from the line a molecule leaves along. A molecule released at rest on the center of the window
// is pushed away from the atom, along the line from the atom through that center: 'tangent' is its sideways (along
// b) over its forward (along a) displacement. It commits half a cage-to-cage distance from the window, where it has
// moved 10 A * tangent sideways; the cages are 4 A wide there.
// With an angle 'gamma' between a and b other than ninety degrees the windows stay 20 A apart: forward is along the
// normal of the bc plane, a is longer than 20 A and the next cage along a is not straight ahead.
constexpr double cellA = 20.0;
constexpr double cellB = 4.0;
constexpr double cellC = 8.0;
constexpr int cellsAlongNormal = 4;
constexpr int cellsAlongC = 2;
constexpr double launchDistance = 1.3;

constexpr std::string_view channelForceField = R"({
  "PseudoAtoms" :
  [
    {
      "name" : "Si",
      "framework" : true,
      "print_to_output" : true,
      "element" : "Si",
      "print_as" : "Si",
      "mass" : 28.0855,
      "charge" : 0.0
    },
    {
      "name" : "CH4",
      "framework" : false,
      "print_to_output" : true,
      "element" : "C",
      "print_as" : "C",
      "mass" : 16.04246,
      "charge" : 0.0
    }
  ],
  "SelfInteractions" :
  [
    {
      "name" : "Si",
      "type" : "lennard-jones",
      "parameters" : [100.0, 1.5]
    },
    {
      "name" : "CH4",
      "type" : "lennard-jones",
      "parameters" : [100.0, 1.5]
    }
  ],
  "MixingRule" : "Lorentz-Berthelot",
  "TruncationMethod" : "truncated",
  "TailCorrections" : false,
  "CutOffFrameworkVDW" : 2.2,
  "CutOffMoleculeVDW" : 2.2,
  "CutOffCoulomb" : 2.2,
  "ChargeMethod" : "None"
}
)";

constexpr std::string_view methaneDefinition = R"({
  "CriticalTemperature" : 190.564,
  "CriticalPressure" : 4599200.0,
  "AcentricFactor" : 0.01142,
  "pseudoAtoms" :
    [
      ["CH4",[0.0, 0.0, 0.0]]
    ]
}
)";

enum class ChannelDriver
{
  Transmission,
  FreeEnergy
};

void writeChannelInput(int lateralCells, double tangent, ChannelDriver driver = ChannelDriver::Transmission,
                       double gamma = 90.0)
{
  writeFile("force_field.json", channelForceField);
  writeFile("methane.json", methaneDefinition);

  // the center of the window at (1, 1/2, 1/2) of the unit cell, and the atom before it: a displacement of x along the
  // normal and of y along b is x / 20 A along a, and y / 4 A less x / (4 A tan(gamma)) along b, of the unit cell
  const double length = std::sqrt(1.0 + tangent * tangent);
  const double sine = (gamma == 90.0) ? 1.0 : std::sin(gamma * std::numbers::pi / 180.0);
  const double cosine = (gamma == 90.0) ? 0.0 : std::cos(gamma * std::numbers::pi / 180.0);
  const double3 atom(1.0 - launchDistance / (length * cellA),
                     0.5 - launchDistance * (tangent - cosine / sine) / (length * cellB), 0.5);
  writeFile("channel.cif", std::format(R"(data_channel
  _symmetry_space_group_name_H-M    'P1'
  _symmetry_Int_Tables_number       1
  _symmetry_cell_setting            triclinic
  loop_
  _symmetry_equiv_pos_as_xyz
 x,y,z
_cell_length_a {}
_cell_length_b {}
_cell_length_c {}
_cell_angle_alpha 90.0
_cell_angle_beta 90.0
_cell_angle_gamma {:.12f}
loop_
  _atom_site_label
  _atom_site_type_symbol
  _atom_site_fract_x
  _atom_site_fract_y
  _atom_site_fract_z
 Si  Si {:.12f} {:.12f} {:.12f}
)",
                                       cellA / sine, cellB, cellC, gamma, atom.x, atom.y, atom.z));

  nlohmann::json block = {{"TaggedComponent", "methane"},
                          {"BarrierPosition", {0.25, 0.5 / static_cast<double>(lateralCells), 0.25}},
                          {"BarrierNormal", {sine, -cosine, 0.0}},
                          {"CageCenter", {0.5, 0.5, 0.5}},
                          {"LatticeDistance", cellA}};
  if (driver == ChannelDriver::Transmission)
  {
    // trajectories without a bath, which end at an event; the state of the column is recorded after the commitment
    block["TrajectoryTime"] = 2.0;
    block["TrajectoryThermostat"] = "None";
    block["TrajectoryTermination"] = "Event";
    block["HandoverTimes"] = {0.001};
    block["WritePairRecords"] = false;
    block["SnapshotInterval"] = 0.0;
  }
  const nlohmann::json input = {
      {"SimulationType",
       driver == ChannelDriver::Transmission ? "DynamicallyCorrectedTST" : "DynamicallyCorrectedTSTFreeEnergy"},
      {"NumberOfProductionCycles", 100},
      {"NumberOfInitializationCycles", 100},
      {"PrintEvery", 100},
      {"RandomSeed", 17},
      {"Systems",
       {{{"Type", "Framework"},
         {"Name", "channel"},
         {"NumberOfUnitCells", {cellsAlongNormal, lateralCells, cellsAlongC}},
         {"ExternalTemperature", 300.0},
         {"ExternalPressure", 1.0e5},
         {"ChargeMethod", "None"},
         {"TimeStep", 0.0005},
         {"dcTST", block}}}},
      {"Components",
       {{{"Name", "methane"},
         {"MoleculeDefinition", "ExampleDefinitions"},
         {"TranslationProbability", 1.0},
         {"ReinsertionProbability", 1.0},
         {"CreateNumberOfMolecules", 1}}}}};
  writeFile("simulation.json", input.dump(2));
}

// The message a driver refuses the reader with, or nothing when it takes it.
template <typename Driver>
std::string refusalOf(InputReader& reader)
{
  try
  {
    Driver driver(reader);
  }
  catch (const std::runtime_error& error)
  {
    return error.what();
  }
  return {};
}

std::string refusalOfTransmissionDriver(const std::function<void(InputReader&)>& change)
{
  InputReader reader("simulation.json");
  change(reader);
  return refusalOf<DynamicallyCorrectedTST>(reader);
}

using ColumnState = DcTSTTransmissionAccumulator::ColumnState;
using NeighbourhoodState = DcTSTTransmissionAccumulator::NeighbourhoodState;

struct Commitment
{
  std::size_t trajectories{0};
  std::size_t committed{0};
  std::size_t recorded{0};  // the members whose column was recorded one step after their commitment
  std::vector<NeighbourhoodState> states;
};

// One pair of trajectories of a molecule that is pushed off the window center in the given direction, and the
// column A', A, B, B' with the cages beside A and B as it is one step after the commitment of each member.
Commitment commitmentOfPushedMolecule(std::string_view name, int lateralCells, double tangent, double gamma = 90.0)
{
  Workspace workspace(name);
  writeChannelInput(lateralCells, tangent, ChannelDriver::Transmission, gamma);
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);
  driver.setup();

  // the hybrid estimator, which is what records the column: the committor of a barrier of 10 kT, and one step
  const double lambda = driver.barrier.lambda;
  std::vector<double> q, betaF;
  for (std::size_t i = 0; i <= 100uz; ++i)
  {
    const double x = -0.5 + static_cast<double>(i) / 100.0;
    q.push_back(x * lambda);
    betaF.push_back(10.0 * (1.0 - 4.0 * x * x));
  }
  driver.buildCommittorTable(q, betaF, 0.0);
  driver.handoverSteps = {1};

  driver.createConstrainedConfiguration(0);
  System& system = driver.systems[0];
  // at rest: the thermal speed is then 2e-4 A/ps, against the 12 A/ps the atom gives the molecule
  system.temperature = 1.0e-6;
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();
  driver.launchTrajectories(0, 0, 0);

  const DcTSTTransmissionAccumulator& accumulator = driver.transmission[0];
  Commitment result;
  result.trajectories = accumulator.numberOfTrajectories;
  result.committed = accumulator.numberOfCommittedTrajectories;
  for (const auto& [state, entry] : accumulator.hybridNeighbourhood.at(0))
  {
    result.states.push_back(state);
    result.recorded += entry.second;
  }
  return result;
}

// One molecule in an empty box of four periods of 10 A along the normal: the profile over one period, with the
// barrier plane in the middle of the fine grid, from histograms that the tests fill in.
DcTSTFreeEnergySettings profileSettings(double fineBinWidth)
{
  DcTSTFreeEnergySettings settings;
  settings.taggedComponentName = "methane";
  settings.taggedComponent = 0;
  settings.barrierPosition = double3(0.25, 0.0, 0.0);
  settings.barrierNormal = double3(1.0, 0.0, 0.0);
  settings.latticeDistance = 10.0;
  settings.windowCenters = {0.0};
  settings.flatteningBias = false;
  settings.numberOfPilotCycles = 0;
  settings.numberOfReplicas = 1;
  settings.fineBinWidth = fineBinWidth;
  return settings;
}

std::unique_ptr<DynamicallyCorrectedTSTFreeEnergy> makeProfileDriver(const DcTSTFreeEnergySettings& settings)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, false);
  Component methane = Component::makeMethane(forceField, 0);
  methane.name = "methane";
  System box(forceField, SimulationBox(40.0, 40.0, 40.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {1}, 5);
  DcTSTFreeEnergyParameters parameters;
  parameters.numberOfBlocks = 5;
  parameters.randomSeed = 17;
  auto driver = std::make_unique<DynamicallyCorrectedTSTFreeEnergy>(std::move(box), settings, parameters);
  driver->setup();
  driver->buildWindows();
  return driver;
}

// Carbon dioxide, which has charges, in one unit cell of ITQ-29, whose 11.9 A leave an automatic cut-off of 5.9 A.
System makeChargedProbeSystem(int3 numberOfUnitCells)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(5.0, true, false, true);
  const Framework framework = Framework::makeITQ29(forceField, numberOfUnitCells);
  const Component co2 = Component::makeCO2(forceField, 0, true);
  return System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {co2}, {}, {0}, 5);
}

double halfSmallestWidth(const SimulationBox& box)
{
  const double3 widths = box.perpendicularWidths();
  return 0.5 * std::min({widths.x, widths.y, widths.z});
}
}  // namespace

// The rate of a conditioned run that ends its trajectories at events is kappa of the commitment times k^TST. The
// kappa is the one at the end of the trajectories, which that run writes as the final value; the average over its
// plateau window, which has the members before their commitment in it when the window begins early, was taken.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_rate_of_an_event_terminated_run_is_that_of_its_final_commitment)
{
  Workspace workspace("occupancy_rates");
  writeChannelInput(2, 0.0);
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);

  const auto rateOf = [&](const char* termination, const nlohmann::json& results)
  {
    const nlohmann::json conditioned = {
        {"dcTST", {{"cageOccupancies", {2, 1}}, {"trajectoryTermination", termination}}}, {"results", results}};
    writeFile("conditioned.json", conditioned.dump());
    driver.settings.occupancyRateInputs = {"conditioned.json"};
    driver.loadOccupancyRates();
    const std::pair<std::size_t, std::size_t> occupancies{2uz, 1uz};
    return driver.externalRates.contains(occupancies) ? driver.externalRates[occupancies].rate : 0.0;
  };

  // the final value where the file has it
  EXPECT_DOUBLE_EQ(rateOf("Event", {{"numberOfTrajectoryPairs", 300},
                                    {"kappaSelfCommitted", 0.4},
                                    {"eventTerminated", {{"kappaSelfCommittedFinal", 0.5}}},
                                    {"umbrella", {{"kTST", 2.0}, {"kSelf", 0.3}}}}),
                   0.5 * 2.0);
  // a file without it, or with a value that is not a number, reads as before
  EXPECT_DOUBLE_EQ(rateOf("Event", {{"numberOfTrajectoryPairs", 300},
                                    {"kappaSelfCommitted", 0.4},
                                    {"umbrella", {{"kTST", 2.0}, {"kSelf", 0.3}}}}),
                   0.4 * 2.0);
  EXPECT_DOUBLE_EQ(rateOf("Event", {{"numberOfTrajectoryPairs", 300},
                                    {"kappaSelfCommitted", 0.4},
                                    {"eventTerminated", {{"kappaSelfCommittedFinal", nullptr}}},
                                    {"umbrella", {{"kTST", 2.0}, {"kSelf", 0.3}}}}),
                   0.4 * 2.0);
  // and a run of trajectories of a fixed length gives its rate, whatever else the file holds
  EXPECT_DOUBLE_EQ(rateOf("FixedTime", {{"numberOfTrajectoryPairs", 300},
                                        {"kappaSelfCommitted", 0.4},
                                        {"eventTerminated", {{"kappaSelfCommittedFinal", 0.5}}},
                                        {"umbrella", {{"kTST", 2.0}, {"kSelf", 0.3}}}}),
                   0.3);
}

// The cage a tagged molecule commits to is the one it has moved to since its launch. Beside the normal that was
// read off the nearest image of the center of the cage ahead: with two cages across the box a molecule that had
// drifted 1.25 cages was found 0.75 of a cage on the other side, short of a hop, and stayed in the column; with
// four cages one that had drifted 2.5 cages was found 1.5 cages on the other side and put in the column there.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, a_tagged_molecule_commits_to_the_cage_it_has_drifted_to)
{
  {
    // two cages beside the normal: the next column, which is the cage on either side of B
    const Commitment commitment = commitmentOfPushedMolecule("drift_two_cages", 2, 0.5);
    ASSERT_EQ(commitment.trajectories, 2uz);
    ASSERT_EQ(commitment.committed, 2uz);
    ASSERT_EQ(commitment.recorded, 2uz);
    ASSERT_EQ(commitment.states.size(), 1uz);
    const NeighbourhoodState& state = commitment.states.front();
    EXPECT_TRUE(state.column == ColumnState{});
    EXPECT_TRUE(state.lateralA == (std::array<std::uint16_t, 4>{0, 0, 0, 0}));
    EXPECT_TRUE(state.lateralB == (std::array<std::uint16_t, 4>{0, 0, 1, 1}));
  }
  {
    // four cages beside the normal: two columns away, in no cage of the column or beside it
    const Commitment commitment = commitmentOfPushedMolecule("drift_four_cages", 4, 1.0);
    ASSERT_EQ(commitment.trajectories, 2uz);
    ASSERT_EQ(commitment.committed, 2uz);
    ASSERT_EQ(commitment.recorded, 2uz);
    ASSERT_EQ(commitment.states.size(), 1uz);
    EXPECT_TRUE(commitment.states.front() == NeighbourhoodState{});
  }
  {
    // 3.25 cages with four across the box: three columns on, which is the one beside the column on the other side
    const Commitment commitment = commitmentOfPushedMolecule("drift_three_of_four_cages", 4, 1.3);
    ASSERT_EQ(commitment.committed, 2uz);
    ASSERT_EQ(commitment.recorded, 2uz);
    ASSERT_EQ(commitment.states.size(), 1uz);
    const NeighbourhoodState& state = commitment.states.front();
    EXPECT_TRUE(state.column == ColumnState{});
    EXPECT_TRUE(state.lateralA == (std::array<std::uint16_t, 4>{0, 0, 0, 0}));
    EXPECT_TRUE(state.lateralB == (std::array<std::uint16_t, 4>{0, 0, 0, 1}));
  }
}

// Once round the box the molecule is in an image of the cage ahead, which is that cage: at once, and not after the
// steps it would take to go through the columns one by one.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, a_tagged_molecule_that_has_gone_round_the_box_commits_to_its_column)
{
  // 2.25 cages with two across the box and 3.25 with three
  for (const auto& [lateralCells, tangent] : {std::pair{2, 0.9}, std::pair{3, 1.3}})
  {
    const Commitment commitment = commitmentOfPushedMolecule("drift_round_the_box", lateralCells, tangent);
    ASSERT_EQ(commitment.committed, 2uz);
    ASSERT_EQ(commitment.recorded, 2uz);
    ASSERT_EQ(commitment.states.size(), 1uz);
    const NeighbourhoodState& state = commitment.states.front();
    EXPECT_TRUE(state.column == (ColumnState{.nAPrime = 0, .nA = 0, .nB = 1, .nBPrime = 0})) << lateralCells;
    EXPECT_TRUE(state.lateralB == (std::array<std::uint16_t, 4>{0, 0, 0, 0})) << lateralCells;
  }
}

// In an oblique cell the next cage of the column is not straight ahead: with sixty degrees between a and b it lies
// 10 A / tan(60) = 5.77 A, or 1.44 cages, beside the normal through the window. The displacement is counted along the
// axes of the cell all the same.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, a_tagged_molecule_of_an_oblique_cell_commits_to_the_cage_it_has_drifted_to)
{
  const double beside = 10.0 / (cellB * std::numbers::sqrt3);
  const auto stateAfter = [&](int lateralCells, double cages) -> std::optional<NeighbourhoodState>
  {
    const Commitment commitment =
        commitmentOfPushedMolecule("drift_oblique", lateralCells, (cages + beside) * cellB / 10.0, 60.0);
    if (commitment.committed != 2uz || commitment.recorded != 2uz || commitment.states.size() != 1uz) return {};
    return commitment.states.front();
  };
  using Lateral = std::array<std::uint16_t, 4>;

  // along the column (towards the center of the next cage), and 0.6 of a cage beside it: in that cage
  for (const double cages : {0.0, 0.6, -0.6})
  {
    const std::optional<NeighbourhoodState> state = stateAfter(2, cages);
    ASSERT_TRUE(state.has_value()) << cages;
    EXPECT_TRUE(state->column == (ColumnState{.nAPrime = 0, .nA = 0, .nB = 1, .nBPrime = 0})) << cages;
    EXPECT_TRUE(state->lateralB == (Lateral{0, 0, 0, 0})) << cages;
  }
  // 1.25 cages beside the column to either side: the next column, which with two cages is the one on both sides
  for (const double cages : {1.25, -1.25})
  {
    for (const int lateralCells : {2, 4})
    {
      const std::optional<NeighbourhoodState> state = stateAfter(lateralCells, cages);
      ASSERT_TRUE(state.has_value()) << cages << " " << lateralCells;
      EXPECT_TRUE(state->column == ColumnState{}) << cages << " " << lateralCells;
      EXPECT_TRUE(state->lateralA == (Lateral{0, 0, 0, 0})) << cages << " " << lateralCells;
      EXPECT_TRUE(state->lateralB == (lateralCells == 2 ? Lateral{0, 0, 1, 1} : Lateral{0, 0, 0, 1}))
          << cages << " " << lateralCells;
    }
  }
}

// Where the molecule stays within half the box of the center of its cage, the nearest image is the right one: the
// commitment is what it was.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, a_tagged_molecule_near_its_column_commits_as_before)
{
  // straight through the window, and 0.6 of a cage to the side: in cage B
  for (const double tangent : {0.0, 0.24})
  {
    const Commitment commitment = commitmentOfPushedMolecule("no_drift", 2, tangent);
    ASSERT_EQ(commitment.trajectories, 2uz);
    ASSERT_EQ(commitment.committed, 2uz);
    ASSERT_EQ(commitment.recorded, 2uz);
    ASSERT_EQ(commitment.states.size(), 1uz);
    const NeighbourhoodState& state = commitment.states.front();
    EXPECT_TRUE(state.column == (ColumnState{.nAPrime = 0, .nA = 0, .nB = 1, .nBPrime = 0})) << tangent;
    EXPECT_TRUE(state.lateralA == (std::array<std::uint16_t, 4>{0, 0, 0, 0})) << tangent;
    EXPECT_TRUE(state.lateralB == (std::array<std::uint16_t, 4>{0, 0, 0, 0})) << tangent;
  }
  {
    // 1.25 cages to the side with four cages across the box: the cage beside B on that side
    const Commitment commitment = commitmentOfPushedMolecule("drift_within_half_the_box", 4, 0.5);
    ASSERT_EQ(commitment.trajectories, 2uz);
    ASSERT_EQ(commitment.committed, 2uz);
    ASSERT_EQ(commitment.recorded, 2uz);
    ASSERT_EQ(commitment.states.size(), 1uz);
    const NeighbourhoodState& state = commitment.states.front();
    EXPECT_TRUE(state.column == ColumnState{});
    EXPECT_TRUE(state.lateralA == (std::array<std::uint16_t, 4>{0, 0, 0, 0}));
    EXPECT_TRUE(state.lateralB == (std::array<std::uint16_t, 4>{0, 0, 0, 1}));
  }
}

// The rate of an occupancy class of such a run is that of the commitment too. Both members of a pair that is pushed off
// the window to the same side end in the cage there, and the pair counts for nothing; at the launch, before either has
// committed, they are on either side of the plane, and over a plateau window at the launch the pair counted for one.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_classes_of_an_event_terminated_run_take_the_final_commitment)
{
  Workspace workspace("classes_of_the_commitment");
  writeChannelInput(2, 0.0);
  InputReader reader("simulation.json");
  DynamicallyCorrectedTST driver(reader);
  driver.setup();
  driver.plateauIndices = {0};
  driver.createConstrainedConfiguration(0);
  System& system = driver.systems[0];
  system.temperature = 1.0e-6;
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();
  driver.launchTrajectories(0, 0, 0);

  const DcTSTTransmissionAccumulator& accumulator = driver.transmission[0];
  ASSERT_EQ(accumulator.numberOfCommittedTrajectories, 2uz);
  ASSERT_GT(accumulator.speed[0], 0.0);
  ASSERT_DOUBLE_EQ(accumulator.selfCommitted[0].front(), accumulator.speed[0]);
  ASSERT_EQ(accumulator.selfCommitted[0].back(), 0.0);
  ASSERT_EQ(accumulator.classes.size(), 1uz);
  const DcTSTTransmissionAccumulator::ClassSums& sums = accumulator.classes.begin()->second;
  EXPECT_DOUBLE_EQ(sums.speed[0], accumulator.speed[0]);
  EXPECT_EQ(sums.selfCommitted[0], accumulator.selfCommitted[0].back());
  // (the other kappas of a class are those of the plateau window)
  EXPECT_DOUBLE_EQ(sums.self[0], accumulator.self[0].front());
}

// The settings a program can hand the transmission driver past the input reader: no blocks, trajectories that end
// at their zeroth event, and a bath with a rate that is not a positive number.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_transmission_driver_refuses_settings_it_cannot_run_with)
{
  Workspace workspace("refused_settings");
  writeChannelInput(2, 0.0);
  using Thermostat = DcTSTSettings::TrajectoryThermostat;

  EXPECT_EQ(refusalOfTransmissionDriver([](InputReader&) {}), "");

  EXPECT_TRUE(refusalOfTransmissionDriver([](InputReader& reader) { reader.numberOfBlocks = 0; })
                  .contains("number of blocks"));

  EXPECT_TRUE(refusalOfTransmissionDriver([](InputReader& reader) { reader.dctstSettings.terminationEvents = 0; })
                  .contains("'TerminationEvents'"));
  // (trajectories of a fixed length do not count events)
  EXPECT_EQ(refusalOfTransmissionDriver(
                [](InputReader& reader)
                {
                  reader.dctstSettings.trajectoryTermination = DcTSTSettings::TrajectoryTermination::FixedTime;
                  reader.dctstSettings.terminationEvents = 0;
                }),
            "");

  const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
  const double infinite = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
  for (const Thermostat thermostat : {Thermostat::Andersen, Thermostat::Langevin})
  {
    for (const double rate : {0.0, -1.0, notANumber, infinite})
    {
      EXPECT_TRUE(refusalOfTransmissionDriver(
                      [&](InputReader& reader)
                      {
                        reader.dctstSettings.trajectoryThermostat = thermostat;
                        reader.dctstSettings.bathRate = rate;
                      })
                      .contains("'BathRate'"))
          << std::to_underlying(thermostat) << " " << rate;
    }
    EXPECT_EQ(refusalOfTransmissionDriver(
                  [&](InputReader& reader)
                  {
                    reader.dctstSettings.trajectoryThermostat = thermostat;
                    reader.dctstSettings.bathRate = 2.0;
                  }),
              "");
  }
  // (without a bath the rate is not used)
  EXPECT_EQ(refusalOfTransmissionDriver(
                [](InputReader& reader)
                {
                  reader.dctstSettings.trajectoryThermostat = Thermostat::None;
                  reader.dctstSettings.bathRate = 0.0;
                }),
            "");
}

// 'WriteTrajectoryDiagnostics' was read and used by nothing. It is refused, with the name of the option that writes the
// energy drift and the end of every trajectory; so is every other option there is not.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, an_option_of_the_transmission_driver_without_effect_is_refused)
{
  Workspace workspace("refused_option");
  writeChannelInput(2, 0.0);
  nlohmann::json input;
  std::ifstream("simulation.json") >> input;
  const auto messageWith = [&](const char* key) -> std::string
  {
    nlohmann::json changed = input;
    changed["Systems"][0]["dcTST"][key] = true;
    writeFile("simulation.json", changed.dump(2));
    try
    {
      InputReader reader("simulation.json");
    }
    catch (const std::exception& error)
    {
      return error.what();
    }
    return {};
  };
  EXPECT_EQ(messageWith("WritePairRecords"), "");
  for (const char* key : {"WriteTrajectoryDiagnostics", "writetrajectorydiagnostics"})
  {
    EXPECT_TRUE(messageWith(key).contains("'WritePairRecords'")) << messageWith(key);
  }
  EXPECT_TRUE(messageWith("WriteTrajectories").contains("unknown 'dcTST' option"));
}

// The drivers take the one system of the reader. With two they took the first and dropped the other without a word,
// and with none the first element of an empty list.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_transmission_driver_refuses_a_reader_without_exactly_one_system)
{
  Workspace workspace("one_system_transmission");
  writeChannelInput(2, 0.0);
  InputReader reader("simulation.json");
  ASSERT_EQ(reader.systems.size(), 1uz);
  reader.systems.push_back(reader.systems.front());
  ASSERT_TRUE(refusalOf<DynamicallyCorrectedTST>(reader).contains("requires exactly one system"));
  reader.systems.clear();
  EXPECT_TRUE(refusalOf<DynamicallyCorrectedTST>(reader).contains("requires exactly one system"));
}

TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_free_energy_driver_refuses_a_reader_without_exactly_one_system)
{
  Workspace workspace("one_system_free_energy");
  writeChannelInput(2, 0.0, ChannelDriver::FreeEnergy);
  InputReader reader("simulation.json");
  ASSERT_EQ(reader.systems.size(), 1uz);
  reader.systems.push_back(reader.systems.front());
  ASSERT_TRUE(refusalOf<DynamicallyCorrectedTSTFreeEnergy>(reader).contains("requires exactly one system"));
  reader.systems.clear();
  EXPECT_TRUE(refusalOf<DynamicallyCorrectedTSTFreeEnergy>(reader).contains("requires exactly one system"));
}

TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_density_functional_driver_refuses_a_reader_without_exactly_one_system)
{
  Workspace workspace("one_system_density_functional");
  writeChannelInput(2, 0.0);
  InputReader reader("simulation.json");
  ASSERT_EQ(reader.systems.size(), 1uz);
  reader.systems.push_back(reader.systems.front());
  ASSERT_TRUE(refusalOf<NLDFT>(reader).contains("exactly one system is required"));
  reader.systems.clear();
  EXPECT_TRUE(refusalOf<NLDFT>(reader).contains("exactly one system is required"));
}

// A parabola needs three points that carry weight. With one poorly sampled bin on the plane between two well
// sampled ones, the errors of the blocks give the middle bin a weight of 1e-13 of the others, or of 1e-25: the
// determinant of the fit is that fraction of the product of its diagonal, known to a few per cent or not at all,
// and far above the 1e-300 it was compared with. The fit is then no fit, and the estimate of the bins on the plane
// stands.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, a_parabola_that_two_bins_determine_is_not_a_fit_of_the_barrier_top)
{
  Workspace workspace("two_point_fit");
  for (const double wellSampled : {1.0e6, 1.0e12})
  {
    DcTSTFreeEnergySettings settings = profileSettings(10.0 / 101.0);
    settings.barrierFitRange = 1.1 * 10.0 / 101.0;  // the bin on the plane and the one on either side
    const auto driver = makeProfileDriver(settings);
    ASSERT_EQ(driver->grid.numberOfBins, 101uz);
    const std::size_t top = 50;
    ASSERT_NEAR(driver->grid.center(top), 0.0, 1e-9);

    const std::array<double, 5> left{0.0, 2.0, 0.0, 2.0, 0.0};
    const std::array<double, 5> right{0.0, 0.0, 3.0, 0.0, 3.0};
    const std::array<double, 5> middle{10.0, 30.0, 90.0, 270.0, 810.0};
    for (std::size_t block = 0; block < 5uz; ++block)
    {
      std::vector<double>& histogram = driver->pilot[0].histogram[block];
      histogram[top - 1] = wellSampled + left[block];
      histogram[top] = middle[block];
      histogram[top + 1] = wellSampled + right[block];
      // (in the well, and such that every block has the same number of samples: the error of a bin is then that of
      // its own counts)
      histogram[10] = wellSampled - left[block] - right[block] - middle[block];
    }

    const auto profile = driver->analyzeProfile();
    ASSERT_TRUE(profile.available);
    EXPECT_EQ(profile.fitPoints, 3uz);
    EXPECT_FALSE(profile.fitValid) << wellSampled;
    EXPECT_GT(profile.barrierProbabilityBin, 0.0);
    EXPECT_DOUBLE_EQ(profile.barrierProbability, profile.barrierProbabilityBin) << wellSampled;
  }
}

// (and with bins of comparable weight on both sides of the plane it is the fit it was)
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, a_parabola_through_evenly_weighted_bins_is_the_fit_of_the_barrier_top)
{
  Workspace workspace("regular_fit");
  DcTSTFreeEnergySettings settings = profileSettings(10.0 / 101.0);
  settings.barrierFitRange = 3.1 * 10.0 / 101.0;  // three bins on either side of the one on the plane
  const auto driver = makeProfileDriver(settings);
  ASSERT_EQ(driver->grid.numberOfBins, 101uz);
  const std::size_t top = 50;
  const double width = driver->grid.width;

  // ln P = const + 0.2 (t / width)^2 about the plane, with a per cent of scatter between the blocks
  double samples{0.0}, samplesOnThePlane{0.0};
  for (std::size_t block = 0; block < 5uz; ++block)
  {
    std::vector<double>& histogram = driver->pilot[0].histogram[block];
    for (int k = -3; k <= 3; ++k)
    {
      const double scatter = 1.0 + 0.01 * static_cast<double>((block + static_cast<std::size_t>(k + 3)) % 3uz);
      histogram[static_cast<std::size_t>(static_cast<int>(top) + k)] =
          1.0e4 * std::exp(0.2 * static_cast<double>(k * k)) * scatter;
    }
    histogram[10] = 1.0e5;
    samples += std::accumulate(histogram.begin(), histogram.end(), 0.0);
    samplesOnThePlane += histogram[top];
  }

  const auto profile = driver->analyzeProfile();
  ASSERT_TRUE(profile.available);
  EXPECT_EQ(profile.fitPoints, 7uz);
  ASSERT_TRUE(profile.fitValid);
  EXPECT_NEAR(std::log(profile.barrierProbability), std::log(samplesOnThePlane / (samples * width)), 0.02);
  // beta F'' = -(ln P)''
  EXPECT_NEAR(profile.curvature, -0.4 / (width * width), 0.05 * 0.4 / (width * width));
}

// ln P(q*) of the parabola is kept as it is; P(q*) is its exponential held to the range of a double. A parabola
// through bins that a window bias of 6000 kT separates has its top at ln P = 752, and P(q*) was infinite: no number
// to take the mean and the error over the blocks of.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_barrier_probability_of_a_fit_above_the_range_of_a_double_is_finite)
{
  Workspace workspace("fit_above_range");
  DcTSTFreeEnergySettings settings = profileSettings(0.1);
  settings.barrierFitRange = 0.16;  // two bins on either side of the plane
  const auto driver = makeProfileDriver(settings);
  ASSERT_EQ(driver->grid.numberOfBins, 100uz);
  ASSERT_EQ(driver->windows.size(), 1uz);
  constexpr double bias = 6000.0;

  // The pilot sampled the four bins alike. The window is drawn to the outer two by its bias and has its samples in
  // the inner two all the same: the outer bins are then lower by the bias and ln 4.
  std::ranges::fill(driver->windows[0].bias, 0.0);
  driver->windows[0].bias[48] = -bias;
  driver->windows[0].bias[51] = -bias;
  for (const std::size_t bin : {48uz, 49uz, 50uz, 51uz}) driver->pilot[0].histogram[0][bin] = 1000.0;
  driver->windowData[0].histogram[0][49] = 5000.0;
  driver->windowData[0].histogram[0][50] = 5000.0;

  const auto profile = driver->analyzeProfile();
  ASSERT_TRUE(profile.available);
  ASSERT_TRUE(profile.converged);
  ASSERT_TRUE(profile.fitValid);
  EXPECT_EQ(profile.fitPoints, 4uz);
  // the parabola through (+-0.05, y) and (+-0.15, y - bias - ln 4) is at y + (bias + ln 4) / 8 on the plane, and the
  // lowest free energy is that of the inner bins
  EXPECT_NEAR(profile.barrierFreeEnergy, -(bias + std::log(4.0)) / 8.0, 1e-6);
  ASSERT_TRUE(isFiniteValue(profile.barrierProbability));
  EXPECT_GT(profile.barrierProbability, 1.0e300);
  EXPECT_TRUE(isFiniteValue(profile.barrierProbabilityError));
}

// The pilot is compared with the reweighted profile in ln P. A window bias that is off by 2000 kT puts a bin that
// the pilot sampled well at ln P = -2000, where the density is zero in a double: the logarithm of that density made
// the mismatch minus infinity, and its root mean square no number, in place of the thousand kT it is.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_mismatch_of_pilot_and_profile_is_finite_below_the_range_of_a_double)
{
  Workspace workspace("pilot_consistency");
  const auto driver = makeProfileDriver(profileSettings(0.1));
  ASSERT_EQ(driver->grid.numberOfBins, 100uz);
  ASSERT_EQ(driver->windows.size(), 1uz);
  constexpr double bias = 2000.0;

  // two bins in the well that the pilot sampled alike; the window is drawn to the one and has its samples in the
  // other, which puts the first lower by the bias and ln 4
  std::ranges::fill(driver->windows[0].bias, 0.0);
  driver->windows[0].bias[20] = -bias;
  driver->pilot[0].histogram[0][10] = 1000.0;
  driver->pilot[0].histogram[0][20] = 1000.0;
  driver->windowData[0].histogram[0][10] = 5000.0;

  const auto profile = driver->analyzeProfile();
  ASSERT_TRUE(profile.available);
  ASSERT_TRUE(profile.converged);
  EXPECT_EQ(profile.pilotConsistencyBins, 2uz);
  ASSERT_TRUE(isFiniteValue(profile.pilotConsistencyRms));
  EXPECT_NEAR(profile.pilotConsistencyRms, 0.5 * (bias + std::log(4.0)), 1e-6);
}

// P(n_A, n_B | q*) is the mean of the distributions on the two sides of the plane, each from the samples of its side:
// it has a slope at a plane that is no mirror plane, and the windows do not sample the two sides alike. The counts
// of the whole slab were added up, which is the distribution at the mean position of the samples.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_occupancies_on_the_plane_are_the_mean_of_its_two_sides)
{
  Workspace workspace("occupancies_on_the_plane");
  const std::size_t pairs = DcTSTWindowAccumulator::numberOfOccupancyPairs;
  const std::size_t one = DcTSTPilotAccumulator::occupancyIndex(1, 0);
  const std::size_t two = DcTSTPilotAccumulator::occupancyIndex(2, 0);
  const DynamicallyCorrectedTSTFreeEnergy::ProfileResult profile{};

  {
    // an even number of bins, three on either side of the plane: 900 samples behind it, 100 ahead of it
    const auto driver = makeProfileDriver(profileSettings(0.1));
    ASSERT_EQ(driver->grid.numberOfBins, 100uz);
    const std::size_t slabBegin = driver->barrierSlabBegin();
    const std::size_t slabBins = driver->barrierSlabEnd() - slabBegin;
    ASSERT_EQ(slabBins, 6uz);
    ASSERT_LT(driver->grid.center(slabBegin + 1), 0.0);
    ASSERT_GT(driver->grid.center(slabBegin + 4), 0.0);
    driver->pilot[0].occupancyPairs[0][one] = 1.0;
    std::vector<double>& counts = driver->windowData[0].barrierOccupancyPairs;
    counts.assign(slabBins * pairs, 0.0);
    counts[1 * pairs + one] = 600.0;
    counts[1 * pairs + two] = 300.0;
    counts[4 * pairs + one] = 20.0;
    counts[4 * pairs + two] = 80.0;
    driver->windowData[0].barrierOccupancySamples = 1000.0;

    const auto occupancies = driver->analyzeOccupancies(profile);
    ASSERT_TRUE(occupancies.availableAtBarrier);
    EXPECT_DOUBLE_EQ(occupancies.jointAtBarrier[one], 0.5 * (600.0 / 900.0 + 20.0 / 100.0));
    EXPECT_DOUBLE_EQ(occupancies.jointAtBarrier[two], 0.5 * (300.0 / 900.0 + 80.0 / 100.0));
    EXPECT_NEAR(std::accumulate(occupancies.jointAtBarrier.begin(), occupancies.jointAtBarrier.end(), 0.0), 1.0,
                1e-12);
    EXPECT_DOUBLE_EQ(occupancies.totalAtBarrier, 1000.0);
  }
  {
    // an odd number of bins: the bin with the plane in its middle counts for both sides, half each
    const auto driver = makeProfileDriver(profileSettings(10.0 / 101.0));
    ASSERT_EQ(driver->grid.numberOfBins, 101uz);
    const std::size_t slabBegin = driver->barrierSlabBegin();
    const std::size_t slabBins = driver->barrierSlabEnd() - slabBegin;
    ASSERT_EQ(slabBegin + 3, 50uz);
    ASSERT_EQ(slabBins, 7uz);
    driver->pilot[0].occupancyPairs[0][one] = 1.0;
    std::vector<double>& counts = driver->windowData[0].barrierOccupancyPairs;
    counts.assign(slabBins * pairs, 0.0);
    counts[2 * pairs + two] = 100.0;
    counts[3 * pairs + one] = 100.0;

    const auto occupancies = driver->analyzeOccupancies(profile);
    ASSERT_TRUE(occupancies.availableAtBarrier);
    EXPECT_DOUBLE_EQ(occupancies.jointAtBarrier[one], 0.5 * (50.0 / 150.0 + 50.0 / 50.0));
    EXPECT_DOUBLE_EQ(occupancies.jointAtBarrier[two], 0.5 * (100.0 / 150.0));
  }
}

// (as before with samples on one side only, and with the mirror symmetry, where the counts of a bin are those of
// its mirror image too)
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_occupancies_on_a_mirror_plane_are_those_of_the_whole_slab)
{
  Workspace workspace("occupancies_on_a_mirror_plane");
  const std::size_t pairs = DcTSTWindowAccumulator::numberOfOccupancyPairs;
  const std::size_t one = DcTSTPilotAccumulator::occupancyIndex(1, 0);
  const std::size_t two = DcTSTPilotAccumulator::occupancyIndex(2, 0);
  const DynamicallyCorrectedTSTFreeEnergy::ProfileResult profile{};

  for (const bool mirrorSymmetry : {true, false})
  {
    DcTSTFreeEnergySettings settings = profileSettings(0.1);
    settings.mirrorSymmetry = mirrorSymmetry;
    const auto driver = makeProfileDriver(settings);
    const std::size_t slabBins = driver->barrierSlabEnd() - driver->barrierSlabBegin();
    ASSERT_EQ(slabBins, 6uz);
    driver->pilot[0].occupancyPairs[0][one] = 1.0;
    std::vector<double>& counts = driver->windowData[0].barrierOccupancyPairs;
    counts.assign(slabBins * pairs, 0.0);
    counts[1 * pairs + one] = 600.0;
    counts[1 * pairs + two] = 300.0;
    if (mirrorSymmetry)
    {
      counts[4 * pairs + one] = 20.0;
      counts[4 * pairs + two] = 80.0;
    }

    const auto occupancies = driver->analyzeOccupancies(profile);
    ASSERT_TRUE(occupancies.availableAtBarrier);
    const double samples = mirrorSymmetry ? 1000.0 : 900.0;
    EXPECT_DOUBLE_EQ(occupancies.jointAtBarrier[one], (mirrorSymmetry ? 620.0 : 600.0) / samples);
    EXPECT_DOUBLE_EQ(occupancies.jointAtBarrier[two], (mirrorSymmetry ? 380.0 : 300.0) / samples);
  }
}

// A cut-off that the force field leaves to be chosen is half the smallest width of the box, the bound of the
// minimum-image convention, which the energy grid of this driver does not use. The van der Waals cut-off was put
// back at the default of the force field and the Coulomb cut-off was not: the Ewald sum of the potential of the
// framework was split at half a unit cell.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, an_automatic_coulomb_cut_off_of_the_density_functional_is_the_default)
{
  {
    System system = makeChargedProbeSystem(int3(1, 1, 1));
    ASSERT_LT(halfSmallestWidth(system.simulationBox), 6.0);
    system.forceField.cutOffFrameworkVDWAutomatic = true;
    system.forceField.cutOffMoleculeVDWAutomatic = true;
    system.forceField.cutOffCoulombAutomatic = true;
    NLDFT driver(std::move(system));
    driver.outputToFiles = false;
    driver.setup();
    const ForceField& forceField = driver.system.forceField;
    EXPECT_DOUBLE_EQ(forceField.cutOffFrameworkVDW, 12.0);
    EXPECT_DOUBLE_EQ(forceField.cutOffCoulomb, 12.0);
    // (and the Ewald parameters of the force field are those of that cut-off)
    ForceField reference = forceField;
    reference.cutOffCoulombAutomatic = false;
    reference.cutOffCoulomb = 12.0;
    reference.initializeEwaldParameters(driver.system.simulationBox);
    EXPECT_GT(forceField.EwaldAlpha, 0.0);
    EXPECT_DOUBLE_EQ(forceField.EwaldAlpha, reference.EwaldAlpha);
  }
  {
    // a cut-off that was given is kept
    System system = makeChargedProbeSystem(int3(1, 1, 1));
    ASSERT_FALSE(system.forceField.cutOffCoulombAutomatic);
    NLDFT driver(std::move(system));
    driver.outputToFiles = false;
    driver.setup();
    EXPECT_DOUBLE_EQ(driver.system.forceField.cutOffCoulomb, 5.0);
    EXPECT_DOUBLE_EQ(driver.system.forceField.cutOffFrameworkVDW, 5.0);
  }
  {
    // and so is an automatic one above the default
    System system = makeChargedProbeSystem(int3(3, 3, 3));
    const double automatic = halfSmallestWidth(system.simulationBox);
    ASSERT_GT(automatic, 12.0);
    system.forceField.cutOffFrameworkVDWAutomatic = true;
    system.forceField.cutOffMoleculeVDWAutomatic = true;
    system.forceField.cutOffCoulombAutomatic = true;
    NLDFT driver(std::move(system));
    driver.outputToFiles = false;
    driver.setup();
    EXPECT_NEAR(driver.system.forceField.cutOffCoulomb, automatic, 1e-9);
    EXPECT_NEAR(driver.system.forceField.cutOffFrameworkVDW, automatic, 1e-9);
  }
}

// The potential of the framework does not depend on where the Ewald sum is split: at the automatic cut-off of half a
// unit cell and at the default it is the same to the precision each half is cut at, and the first takes eight times
// the wave vectors on this cell.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_potential_of_the_framework_is_the_same_at_either_coulomb_cut_off)
{
  const System system = makeChargedProbeSystem(int3(1, 1, 1));
  const Crystal crystal = StructureInput::makeCrystal(system.framework.value());
  const double precision = system.forceField.EwaldPrecision;
  const auto splitAt = [&](double cutOff)
  {
    ElectrostaticPotentialGrid grid;
    const EwaldSplit split = ewaldSplit(cutOff, precision);
    grid.cutOff = cutOff;
    grid.alpha = split.alpha;
    grid.largestWaveVector = split.largestWaveVector;
    for (const CrystalAtom& atom : crystal.atoms) grid.netCharge += atom.charge;
    return grid;
  };
  const double automatic = halfSmallestWidth(system.framework->simulationBox);
  const ElectrostaticPotentialGrid narrow = splitAt(automatic);
  const ElectrostaticPotentialGrid wide = splitAt(12.0);

  const std::vector<double3> positions = crystal.fractionalPositionsOfAtoms();
  const std::size_t narrowWaves = waveVectors(crystal, positions, narrow.alpha, narrow.largestWaveVector).size();
  const std::size_t wideWaves = waveVectors(crystal, positions, wide.alpha, wide.largestWaveVector).size();
  EXPECT_GT(narrowWaves, 6uz * wideWaves);

  double largest{0.0}, difference{0.0};
  for (const double3& point : {double3(0.1234, 0.2345, 0.3456), double3(0.5, 0.5, 0.5), double3(0.7777, 0.1111, 0.9999),
                               double3(0.3333, 0.6667, 0.25), double3(0.05, 0.95, 0.55)})
  {
    const double atNarrow = narrow.exactPotentialAt(crystal, point);
    const double atWide = wide.exactPotentialAt(crystal, point);
    largest = std::max(largest, std::abs(atWide));
    difference = std::max(difference, std::abs(atNarrow - atWide));
  }
  EXPECT_GT(largest, 0.0);
  EXPECT_LT(difference, 1.0e-4 * largest) << difference << " of " << largest << ", " << narrowWaves << " and "
                                          << wideWaves << " wave vectors";
}

// The external potential has the van der Waals energy and the full Ewald sum of the framework and nothing else: what the
// force field asks for beyond that was read, printed, and left out of the isotherm.
TEST(DCTST_AND_NLDFT_DRIVER_FIXES, the_density_functional_refuses_what_its_potential_does_not_have)
{
  const auto refused = [](auto change, NLDFTParameters parameters = {})
  {
    System system = makeChargedProbeSystem(int3(1, 1, 1));
    change(system);
    NLDFT driver(std::move(system), parameters);
    driver.outputToFiles = false;
    try
    {
      driver.setup();
    }
    catch (const std::runtime_error&)
    {
      return true;
    }
    return false;
  };
  const auto wolf = [](System& system) { system.forceField.chargeMethod = ForceField::ChargeMethod::Wolf; };
  EXPECT_FALSE(refused([](System&) {}));
  EXPECT_TRUE(refused(wolf));
  EXPECT_TRUE(refused([](System& system) { system.forceField.omitEwaldFourier = true; }));
  EXPECT_TRUE(refused([](System& system) { system.forceField.computePolarization = true; }));
  EXPECT_TRUE(refused([](System& system) { system.hasExternalField = true; }));
  // without charges in the potential the way they are summed does not matter
  EXPECT_FALSE(refused(wolf, NLDFTParameters{.useElectrostatics = false}));
  EXPECT_FALSE(refused(
      [&](System& system)
      {
        wolf(system);
        system.forceField.useCharge = false;
      }));
}
