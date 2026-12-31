#include <gtest/gtest.h>

#include "../raspa3-tests/input_reader_fixtures.hpp"
#include "../raspa3-tests/molecule_fixtures.hpp"
#include "../test_support.hpp"

import std;

import int3;
import double3;
import json;
import units;
import atom;
import pseudo_atom;
import vdwparameters;
import forcefield;
import framework;
import component;
import system;
import simulationbox;
import running_energy;
import input_reader;
import monte_carlo;
import monte_carlo_transition_matrix;
import simulation_schedule;
import energy_evaluation;
import archive;
import randomnumbers;
import property_widom;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves;
import mc_moves_widom;
import mbx_engine;
import mbx_input;

namespace
{
class ScopedCurrentPath
{
 public:
  explicit ScopedCurrentPath(const std::filesystem::path& path) : originalPath(std::filesystem::current_path())
  {
    std::filesystem::current_path(path);
  }

  ~ScopedCurrentPath() { std::filesystem::current_path(originalPath); }

 private:
  std::filesystem::path originalPath;
};

TemporaryDirectory makeInputReaderWorkspace()
{
  TemporaryDirectory directory;
  directory.write("force_field.json", input_reader_fixtures::kBoxForceFieldJson);
  directory.write("methane.json", molecule_fixtures::kMethaneJson);
  return directory;
}

nlohmann::json energyTermsInput()
{
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["SimulationType"] = "MonteCarlo";
  // MC reinsertion generates a new position; the shared MD fixture requests a trajectory MSD.
  input["Systems"][0]["ComputeMSD"] = false;
  input["Components"][0]["CreateNumberOfMolecules"] = 1;
  return input;
}

const nlohmann::json mbxSettings = {{"Note", "This is an MBX v1.0 configuration file"},
                                    {"MBX",
                                     {{"box", nlohmann::json::array()},
                                      {"twobody_cutoff", 9.0},
                                      {"threebody_cutoff", 5.0},
                                      {"dipole_tolerance", 1E-9},
                                      {"dipole_method", "cg"},
                                      {"alpha_ewald_elec", 0.6},
                                      {"grid_density_elec", 2.5},
                                      {"spline_order_elec", 6},
                                      {"alpha_ewald_disp", 0.60},
                                      {"grid_density_disp", 2.5},
                                      {"spline_order_disp", 6},
                                      {"ignore_2b_poly", nlohmann::json::array()},
                                      {"ignore_3b_poly", nlohmann::json::array()}}}};

void setTwoCO2MFIPositions(std::span<Atom> atomData)
{
  atomData[0].position = double3(10.011, 4.97475 + 2.0, 0.0);
  atomData[1].position = double3(10.011, 4.97475 + 2.0, 1.149);
  atomData[2].position = double3(10.011, 4.97475 + 2.0, -1.149);

  atomData[3].position = double3(10.011, 4.97475 - 2.0, 0.0);
  atomData[4].position = double3(10.011, 4.97475 - 2.0, 1.149);
  atomData[5].position = double3(10.011, 4.97475 - 2.0, -1.149);
}

std::filesystem::path makeTemporaryMbxSettingsFilePath()
{
  std::random_device randomDevice;
  const auto timeStamp = std::chrono::high_resolution_clock::now().time_since_epoch().count();
  const std::uint64_t randomSuffix =
      (static_cast<std::uint64_t>(randomDevice()) << 32U) ^ static_cast<std::uint64_t>(randomDevice());

  return std::filesystem::temp_directory_path() /
         ("_json_" + std::to_string(timeStamp) + "_" + std::to_string(randomSuffix) + ".mbx");
}

class TemporaryMbxSettingsFile
{
 public:
  TemporaryMbxSettingsFile() : filePath(makeTemporaryMbxSettingsFilePath())
  {
    std::ofstream file(filePath);
    if (!file)
    {
      throw std::runtime_error("Could not write MBX settings file: " + filePath.string());
    }

    file << mbxSettings.dump(3) << '\n';
  }

  ~TemporaryMbxSettingsFile()
  {
    std::error_code errorCode;
    std::filesystem::remove(filePath, errorCode);
  }

  const std::filesystem::path& path() const noexcept { return filePath; }

 private:
  std::filesystem::path filePath;
};

const TemporaryMbxSettingsFile& mbxSettingsFile()
{
  static const TemporaryMbxSettingsFile settingsFile;
  return settingsFile;
}

}  // namespace

TEST(mbx_static_energy, Test_2_CO2_in_MFI_2x2x2_matches_stored_reference_and_selected_adapter)
{
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component c = Component::makeCO2(forceField, 0, true);

  // mbx defines component names in lower case and takes COO type order
  c.name = "co2";
  std::swap(c.definedAtoms[0], c.definedAtoms[1]);
  std::vector<Component> components{c};

  Framework f = Framework::makeMFI(forceField, int3(2, 2, 2));

  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {f}, components, {}, {2}, 5);
  system.configureMBX(mbxSettingsFile().path().string());
  // The reuse of state energies is on by default. This test sets it to off.
  // The selected-molecule call below is then an independent MBX evaluation.
  system.mbx.reuseStateEnergy = false;
  setTwoCO2MFIPositions(system.spanOfMoleculeAtoms());
  std::array<double, 7> reportedTerms{};
  const auto energy = system.computeTotalEnergies(reportedTerms);
  EXPECT_NEAR(444.5797675540443, energy.mbxEnergy, 1e-6);
  EXPECT_NEAR(energy.mbxEnergy * Units::EnergyToKCalPerMol,
              std::accumulate(reportedTerms.begin() + 1, reportedTerms.end(), 0.0), 1e-6);
  auto selected = system.spanOfMolecule(0, 1);
  EXPECT_NEAR(energy.mbxEnergy, system.mbxEnergy(0, 1, selected), 1e-6);
}

TEST(mbx_energy_log, Test_print_energy_terms_input_and_legacy_alias)
{
  EXPECT_FALSE(System{}.writeEnergyLog);

  TemporaryDirectory workspace = makeInputReaderWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json input = energyTermsInput();
  input["Systems"][0]["PrintEnergyTerms"] = false;
  workspace.write("simulation.json", input.dump(2));
  InputReader disabledReader("simulation.json");
  ASSERT_EQ(disabledReader.systems.size(), 1uz);
  EXPECT_FALSE(disabledReader.systems[0].writeEnergyLog);

  input["Systems"][0]["PrintEnergyTerms"] = true;
  workspace.write("simulation.json", input.dump(2));
  InputReader enabledReader("simulation.json");
  EXPECT_TRUE(enabledReader.systems[0].writeEnergyLog);

  input["Systems"][0].erase("PrintEnergyTerms");
  input["Systems"][0]["WriteEnergyLog"] = false;
  workspace.write("simulation.json", input.dump(2));
  InputReader legacyReader("simulation.json");
  EXPECT_FALSE(legacyReader.systems[0].writeEnergyLog);

  input["Systems"][0]["WriteEnergyLog"] = true;
  workspace.write("simulation.json", input.dump(2));
  InputReader enabledLegacyReader("simulation.json");
  EXPECT_TRUE(enabledLegacyReader.systems[0].writeEnergyLog);

  input["Systems"][0]["WriteEnergyLog"] = false;
  input["Systems"][0]["PrintEnergyTerms"] = false;
  workspace.write("simulation.json", input.dump(2));
  InputReader matchingAliasesReader("simulation.json");
  EXPECT_FALSE(matchingAliasesReader.systems[0].writeEnergyLog);

  input["Systems"][0]["PrintEnergyTerms"] = true;
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader conflictingAliasesReader("simulation.json"), std::runtime_error);

  input["Systems"][0].erase("WriteEnergyLog");
  input["Systems"][0]["PrintEnergyTerms"] = "yes";
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader invalidTypeReader("simulation.json"), std::runtime_error);

  input["Systems"][0].erase("PrintEnergyTerms");
  workspace.write("simulation.json", input.dump(2));
  InputReader defaultReader("simulation.json");
  EXPECT_FALSE(defaultReader.systems[0].writeEnergyLog);
}

TEST(widom_heat, Test_zero_loading_heat_input_validation)
{
  TemporaryDirectory workspace = makeInputReaderWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json input = energyTermsInput();
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Components"][0]["WidomProbability"] = 1.0;
  input["Systems"][0]["ComputeZeroLoadingHeatOfAdsorption"] = true;
  workspace.write("simulation.json", input.dump(2));
  InputReader enabledReader("simulation.json");
  ASSERT_EQ(1uz, enabledReader.systems.size());
  EXPECT_TRUE(enabledReader.systems[0].computeZeroLoadingHeatOfAdsorption);

  input["Systems"][0]["ComputeZeroLoadingHeatOfAdsorption"] = "yes";
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader invalidTypeReader("simulation.json"), std::runtime_error);

  input["Systems"][0]["ComputeZeroLoadingHeatOfAdsorption"] = true;
  input["Components"][0]["CreateNumberOfMolecules"] = 1;
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader nonzeroLoadingReader("simulation.json"), std::runtime_error);

  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Components"][0].erase("WidomProbability");
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader noWidomReader("simulation.json"), std::runtime_error);
}

TEST(widom_heat, Test_energy_weighted_zero_loading_estimator)
{
  PropertyWidom widom(2);
  constexpr double beta = 0.01;

  for (std::size_t block = 0; block < 2; ++block)
  {
    widom.addZeroLoadingHeatSample(block, 2.0, -100.0, 1.0);
    widom.addZeroLoadingHeatSample(block, 1.0, -40.0, 1.0);
    widom.addZeroLoadingHeatSample(block, 0.0, std::nullopt, 1.0);
  }

  // <W DeltaU>/<W> = (-200 - 40)/(2 + 1) = -80; kBT = 1/beta = 100.
  const auto [average, error] = widom.zeroLoadingHeatOfAdsorptionResult(beta);
  EXPECT_DOUBLE_EQ(180.0, average);
  EXPECT_DOUBLE_EQ(0.0, error);
  EXPECT_NE(std::string::npos,
            widom.writeAveragesZeroLoadingHeatOfAdsorptionStatistics(beta).find("Average Qst^0"));
}

TEST(run_control, Test_write_restart_every_parser_and_driver_propagation)
{
  TemporaryDirectory workspace = makeInputReaderWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json input = energyTermsInput();
  input["WriteRestartEvery"] = 17;
  workspace.write("simulation.json", input.dump(2));
  InputReader configuredReader("simulation.json");
  EXPECT_EQ(17uz, configuredReader.writeRestartEvery);
  MonteCarlo configuredMonteCarlo(configuredReader);
  EXPECT_EQ(17uz, configuredMonteCarlo.writeRestartEvery);

  SimulationSchedule schedule;
  schedule.writeRestartEvery = 23;
  MonteCarlo scheduledMonteCarlo(schedule, configuredMonteCarlo.systems, 42uz, configuredReader.numberOfBlocks, false);
  EXPECT_EQ(23uz, scheduledMonteCarlo.writeRestartEvery);

  TemporaryDirectory archiveWorkspace;
  const std::filesystem::path archivePath = archiveWorkspace.path() / "restart_data.bin";
  writeBinaryRestartFile(scheduledMonteCarlo, archivePath.string());
  MonteCarlo restoredMonteCarlo;
  readBinaryRestartFile(restoredMonteCarlo, archivePath.string());
  EXPECT_EQ(23uz, restoredMonteCarlo.writeRestartEvery);

  input["WriteRestartEvery"] = 0;
  workspace.write("simulation.json", input.dump(2));
  InputReader disabledReader("simulation.json");
  EXPECT_EQ(0uz, disabledReader.writeRestartEvery);

  input["WriteRestartEvery"] = -1;
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader negativeReader("simulation.json"), std::runtime_error);

  input["WriteRestartEvery"] = "often";
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader invalidTypeReader("simulation.json"), std::runtime_error);

  for (const nlohmann::json& invalidValue : {nlohmann::json(1.5), nlohmann::json(true), nlohmann::json(nullptr)})
  {
    input["WriteRestartEvery"] = invalidValue;
    workspace.write("simulation.json", input.dump(2));
    EXPECT_THROW(InputReader invalidReader("simulation.json"), std::runtime_error);
  }

  input.erase("WriteRestartEvery");
  workspace.write("simulation.json", input.dump(2));
  InputReader defaultReader("simulation.json");
  EXPECT_EQ(5000uz, defaultReader.writeRestartEvery);
}

TEST(energy_evaluation, Test_restart_json_is_evaluated_once_without_monte_carlo_moves)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  workspace.write("force_field.json", input_reader_fixtures::kBoxForceFieldJson);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);

  nlohmann::json input = energyTermsInput();
  input["SimulationType"] = "EnergyEvaluation";
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Systems"][0]["BoxLengths"] = {25.0, 25.0, 25.0};
  input["Systems"][0]["RestartFileName"] = "snapshot";
  workspace.write("case/simulation.json", input.dump(2));

  const nlohmann::json snapshot{
      {"SimulationBox",
       {{"length-a", 30.0},
        {"length-b", 30.0},
        {"length-c", 30.0},
        {"angle-alpha", 90.0},
        {"angle-beta", 90.0},
        {"angle-gamma", 90.0}}},
      {"methane", {{5.0, 5.0, 5.0}, {9.0, 5.0, 5.0}}},
  };
  workspace.write("case/snapshot.json", snapshot.dump(2));

  InputReader reader((workspace.path() / "case/simulation.json").string());
  ASSERT_EQ(InputReader::SimulationType::EnergyEvaluation, reader.simulationType);
  ASSERT_EQ(1uz, reader.systems.size());
  ASSERT_EQ(2uz, reader.systems[0].numberOfIntegerMoleculesPerComponent.at(0));
  ASSERT_EQ(2uz, reader.systems[0].spanOfMoleculeAtoms().size());
  EXPECT_DOUBLE_EQ(30.0, reader.systems[0].simulationBox.lengthA);
  const std::vector<double3> positionsBefore =
      reader.systems[0].spanOfMoleculeAtoms() | std::views::transform(&Atom::position) | std::ranges::to<std::vector>();

  testing::internal::CaptureStdout();
  EnergyEvaluation evaluation(reader);
  evaluation.run();
  const std::string standardOutput = testing::internal::GetCapturedStdout();
  EXPECT_NE(std::string::npos, standardOutput.find("Total potential energy"));

  const std::vector<double3> positionsAfter =
      reader.systems[0].spanOfMoleculeAtoms() | std::views::transform(&Atom::position) | std::ranges::to<std::vector>();
  EXPECT_EQ(positionsBefore, positionsAfter);

  const std::filesystem::path outputPath = workspace.path() / "output/energy_evaluation.json";
  ASSERT_TRUE(std::filesystem::is_regular_file(outputPath));
  std::ifstream outputFile(outputPath);
  const nlohmann::json output = nlohmann::json::parse(outputFile);
  ASSERT_EQ(1uz, output["systems"].size());
  EXPECT_EQ("Classical", output["systems"][0]["model"]);
  EXPECT_DOUBLE_EQ(30.0, output["systems"][0]["simulationBox"]["boxLengths"][0].get<double>());
  EXPECT_NEAR(-144.239545749195855, output["systems"][0]["energy"]["Total potential energy [K]"].get<double>(), 1.0e-9);
  EXPECT_NEAR(-144.239545749195855, output["systems"][0]["energy"]["molecule-molecule VDW [K]"].get<double>(), 1.0e-9);
  EXPECT_FALSE(std::filesystem::exists(workspace.path() / "output/energy_terms.s0.csv"));

  // The evaluator owns its System copies, so constructing it from a temporary reader is safe.
  testing::internal::CaptureStdout();
  EnergyEvaluation temporaryReaderEvaluation{InputReader((workspace.path() / "case/simulation.json").string())};
  EXPECT_NO_THROW(temporaryReaderEvaluation.run());
  testing::internal::GetCapturedStdout();
}

TEST(energy_evaluation, Test_restart_snapshot_rejects_generated_extra_molecules_and_malformed_json)
{
  TemporaryDirectory workspace = makeInputReaderWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json input = energyTermsInput();
  input["SimulationType"] = "EnergyEvaluation";
  input["Systems"][0]["RestartFileName"] = "snapshot.json";
  workspace.write("snapshot.json", R"({"methane": [[5.0, 5.0, 5.0]]})");
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader generatedMoleculeReader("simulation.json"), std::runtime_error);

  input["Components"][0]["CreateNumberOfMolecules"] = 0;

  workspace.write("snapshot.json", R"({"methnae": [[5.0, 5.0, 5.0]]})");
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader unknownComponentReader("simulation.json"), std::runtime_error);

  nlohmann::json duplicateComponentInput = input;
  duplicateComponentInput["Components"].push_back(duplicateComponentInput["Components"][0]);
  duplicateComponentInput["Components"][1]["Name"] = "METHANE";
  workspace.write("snapshot.json", R"({"methane": [[5.0, 5.0, 5.0]]})");
  workspace.write("simulation.json", duplicateComponentInput.dump(2));
  EXPECT_THROW(InputReader duplicateComponentReader("simulation.json"), std::runtime_error);

  workspace.write("snapshot.json", "{not valid json");
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader malformedReader("simulation.json"), std::runtime_error);

  workspace.write("snapshot.json", R"({"methane": [[5.0, 5.0, 5.0]]})");
  InputReader fractionalReader("simulation.json");
  fractionalReader.systems[0].components[0].hasFractionalMolecule = true;
  fractionalReader.systems[0].numberOfFractionalMoleculesPerComponent[0] = 1;
  EnergyEvaluation fractionalEvaluation(fractionalReader);
  EXPECT_THROW(fractionalEvaluation.run(), std::runtime_error);

  input["RestartFromBinaryFile"] = true;
  workspace.write("simulation.json", input.dump(2));
  InputReader binaryReader("simulation.json");
  EnergyEvaluation binaryEvaluation(binaryReader);
  EXPECT_THROW(binaryEvaluation.run(), std::runtime_error);

  input["RestartFromBinaryFile"] = "true";
  workspace.write("simulation.json", input.dump(2));
  EXPECT_THROW(InputReader invalidBinaryFlagReader("simulation.json"), std::runtime_error);
}

TEST(energy_evaluation, Test_fractional_configuration_is_rejected_before_system_construction)
{
  TemporaryDirectory workspace = makeInputReaderWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json input = energyTermsInput();
  input["SimulationType"] = "EnergyEvaluation";
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Systems"][0]["RestartFileName"] = "snapshot.json";
  workspace.write("snapshot.json", R"({"methane": [[5.0, 5.0, 5.0]]})");

  const std::array componentKeywords{"CFCMC_SwapProbability",
                                     "CFCMC_CBMC_SwapProbability",
                                     "CFCMC_WidomProbability",
                                     "CFCMC_CBMC_WidomProbability",
                                     "GibbsSwapCFCMCProbability",
                                     "GibbsSwapCBCFCMCProbability",
                                     "GibbsConventionalCFCMCProbability",
                                     "GibbsConventionalCBCFCMCProbability",
                                     "CFCMC_PairSwapProbability",
                                     "CFCMC_CBMC_PairSwapProbability",
                                     "CFCMC_GroupSwapProbability",
                                     "CFCMC_CBMC_GroupSwapProbability"};
  for (const std::string_view keyword : componentKeywords)
  {
    SCOPED_TRACE(keyword);
    nlohmann::json fractionalInput = input;
    fractionalInput["Components"][0][keyword] = 1.0;
    workspace.write("simulation.json", fractionalInput.dump(2));
    EXPECT_THROW(InputReader fractionalMoveReader("simulation.json"), std::runtime_error);
  }

  nlohmann::json fixedLambdaInput = input;
  fixedLambdaInput["Components"][0]["LambdaBinIndex"] = 0;
  workspace.write("simulation.json", fixedLambdaInput.dump(2));
  EXPECT_THROW(InputReader fixedLambdaReader("simulation.json"), std::runtime_error);

  const std::array reactionKeywords{"ReactionConventionalCFCMCProbability", "ReactionConventionalCBCFCMCProbability",
                                    "ReactionCFCMCProbability", "ReactionCBCFCMCProbability"};
  for (const std::string_view keyword : reactionKeywords)
  {
    SCOPED_TRACE(keyword);
    nlohmann::json fractionalInput = input;
    fractionalInput["Systems"][0][keyword] = 1.0;
    workspace.write("simulation.json", fractionalInput.dump(2));
    EXPECT_THROW(InputReader fractionalReactionReader("simulation.json"), std::runtime_error);
  }
}

TEST(mbx_energy_log, Test_component_rows_use_component_loading_and_volume_rows_use_total_loading)
{
  TemporaryDirectory temporaryDirectory;
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component firstComponent = Component::makeCO2(forceField, 0, true);
  Component secondComponent = Component::makeCO2(forceField, 1, true);
  std::vector<Component> components{firstComponent, secondComponent};
  Framework framework = Framework::makeMFI(forceField, int3(1, 1, 1));

  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, components, {}, {1, 1}, 5);
  system.configureMBX(mbxSettingsFile().path().string());
  system.writeEnergyLog = true;
  const std::filesystem::path logPath = temporaryDirectory.path() / "output" / "energy_terms.s0.csv";
  system.configureEnergyTermsLog(logPath.string(), false);

  const RunningEnergy totalEnergy;
  const std::array<double, 7> mbxTerms{};

  testing::internal::CaptureStderr();
  system.writeAcceptedEnergyLog("translation", 1, totalEnergy, mbxTerms, 0.0, 1.0);
  system.writeAcceptedEnergyLog("volume", std::numeric_limits<std::size_t>::max(), totalEnergy, mbxTerms, 0.0, 1.0);
  EXPECT_TRUE(testing::internal::GetCapturedStderr().empty());

  std::ifstream input(logPath);
  const std::string contents{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
  const std::string header =
      "type,component,N,total,hg_VDW,hg_tail,mbx_tot,E2b,E3b,E4b,Edisp,Eelec_perm,Eelec_ind,E_diff,Pacc\n";
  EXPECT_TRUE(contents.starts_with(header));
  EXPECT_NE(std::string::npos, contents.find("\ntranslation,1,1,"));
  EXPECT_NE(std::string::npos, contents.find("\nvolume,all,2,"));

  // A binary-restart resume appends to the existing file and must not duplicate its CSV header.
  system.configureEnergyTermsLog(logPath.string(), true);
  system.writeAcceptedEnergyLog("rotation", 0, totalEnergy, mbxTerms, 0.0, 1.0);
  std::ifstream appendedInput(logPath);
  const std::string appended{std::istreambuf_iterator<char>(appendedInput), std::istreambuf_iterator<char>()};
  EXPECT_EQ(appended.find(header), appended.rfind(header));
  EXPECT_NE(std::string::npos, appended.find("\nrotation,0,1,"));
}

TEST(mbx_energy_log, Test_validation_log_opens_without_energy_log_and_keeps_one_header)
{
  TemporaryDirectory temporaryDirectory;
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component component = Component::makeCO2(forceField, 0, true);
  Framework framework = Framework::makeMFI(forceField, int3(1, 1, 1));
  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {component}, {}, {1}, 5);
  system.configureMBX(mbxSettingsFile().path().string());
  system.mbx.acceleration.pcgLogEvery = 1;
  EXPECT_FALSE(system.writeEnergyLog);

  const std::filesystem::path logPath = temporaryDirectory.path() / "output" / "energy_terms.s0.csv";
  const std::filesystem::path validationPath = logPath.parent_path() / "mbx_validation.energy_terms.s0.csv";
  const auto contents = [&]
  {
    std::ifstream input(validationPath);
    return std::string{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
  };

  system.configureEnergyTermsLog(logPath.string(), false);
  EXPECT_EQ(validationPath.string(), system.energyTermsLogSink.numericalPath);
  EXPECT_FALSE(std::filesystem::exists(logPath));
  system.flushEnergyTermsLog();
  const std::string header = contents();
  EXPECT_TRUE(header.starts_with("phase,cycle,step,component,esp_evaluation,checked,"));
  EXPECT_TRUE(header.ends_with(",reference_stage2_probability,reference_stage2_accept,changed\n"));

  // A continued run appends and does not repeat the header; a new run starts the file again.
  *system.energyTermsLogSink.numerical << "row\n";
  system.flushEnergyTermsLog();
  system.configureEnergyTermsLog(logPath.string(), true);
  system.flushEnergyTermsLog();
  EXPECT_EQ(header + "row\n", contents());
  system.configureEnergyTermsLog(logPath.string(), false);
  system.flushEnergyTermsLog();
  EXPECT_EQ(header, contents());
}

TEST(mbx_energy_log, Test_disabled_energy_terms_create_no_file_or_stderr_output)
{
  TemporaryDirectory temporaryDirectory;
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component component = Component::makeCO2(forceField, 0, true);
  Framework framework = Framework::makeMFI(forceField, int3(1, 1, 1));
  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {component}, {}, {1}, 5);
  system.configureMBX(mbxSettingsFile().path().string());
  EXPECT_FALSE(system.writeEnergyLog);

  const std::filesystem::path logPath = temporaryDirectory.path() / "output" / "energy_terms.s0.csv";
  system.configureEnergyTermsLog(logPath.string(), false);

  testing::internal::CaptureStderr();
  system.writeAcceptedEnergyLog("translation", 0, RunningEnergy{}, {}, 0.0, 1.0);
  EXPECT_TRUE(testing::internal::GetCapturedStderr().empty());
  EXPECT_FALSE(std::filesystem::exists(logPath));
}

TEST(mbx_energy_log, Test_widom_trial_has_dedicated_log_and_does_not_mutate_system)
{
  TemporaryDirectory temporaryDirectory;
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component component = Component::makeCO2(forceField, 0, true);
  component.name = "co2";
  std::swap(component.definedAtoms[0], component.definedAtoms[1]);
  component.mc_moves_probabilities.setProbability(Move::Types::Widom, 1.0);
  Framework framework = Framework::makeMFI(forceField, int3(2, 2, 2));

  System system(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {component}, {}, {0}, 5,
                MCMoveProbabilities{}, true, true,
                {.enabled = true, .settingsPath = mbxSettingsFile().path().string()});
  std::array<double, 7> initialTerms{};
  system.runningEnergies = system.computeTotalEnergies(initialTerms);

  const std::filesystem::path acceptedPath = temporaryDirectory.path() / "output" / "energy_terms.s0.csv";
  const std::filesystem::path widomPath = temporaryDirectory.path() / "output" / "widom_energy_terms.s0.csv";
  system.configureEnergyTermsLog(acceptedPath.string(), false);

  const std::vector<double3> positionsBefore =
      system.spanOfMoleculeAtoms() | std::views::transform(&Atom::position) | std::ranges::to<std::vector>();
  const RunningEnergy energyBefore = system.runningEnergies;
  RandomNumber random(std::optional<std::size_t>{42uz});
  MC_Moves::WidomTrialResult result;
  for (std::size_t attempt = 0; attempt < 100 && !result.insertionEnergy.has_value(); ++attempt)
  {
    result = MC_Moves::WidomMove(random, system, 0);
  }
  ASSERT_TRUE(result.insertionEnergy.has_value());
  EXPECT_TRUE(std::isfinite(result.weight));
  EXPECT_GT(result.weight, 0.0);

  EXPECT_EQ(0uz, system.numberOfMolecules());
  const std::vector<double3> positionsAfter =
      system.spanOfMoleculeAtoms() | std::views::transform(&Atom::position) | std::ranges::to<std::vector>();
  EXPECT_EQ(positionsBefore, positionsAfter);
  EXPECT_DOUBLE_EQ(energyBefore.potentialEnergy(), system.runningEnergies.potentialEnergy());

  std::ifstream acceptedInput(acceptedPath);
  std::string acceptedHeader;
  std::string acceptedRow;
  ASSERT_TRUE(std::getline(acceptedInput, acceptedHeader));
  EXPECT_FALSE(std::getline(acceptedInput, acceptedRow));

  std::ifstream widomInput(widomPath);
  std::string widomHeader;
  std::string widomRow;
  ASSERT_TRUE(std::getline(widomInput, widomHeader));
  ASSERT_TRUE(std::getline(widomInput, widomRow));
  EXPECT_TRUE(widomHeader.starts_with("component,N,trial_N,current_total,trial_total"));

  std::vector<std::string> columns;
  std::stringstream rowStream(widomRow);
  for (std::string value; std::getline(rowStream, value, ',');) columns.push_back(std::move(value));
  ASSERT_EQ(17uz, columns.size());
  EXPECT_EQ("0", columns[0]);
  EXPECT_EQ("0", columns[1]);
  EXPECT_EQ("1", columns[2]);
  EXPECT_NEAR(std::stod(columns[4]) - std::stod(columns[3]), std::stod(columns[14]), 1.0e-8);
  EXPECT_NEAR(result.weight, std::stod(columns[15]), std::abs(result.weight) * 1.0e-12);
  EXPECT_NEAR(result.weight * *result.insertionEnergy, std::stod(columns[16]),
              std::abs(result.weight * *result.insertionEnergy) * 1.0e-12);

  system.flushEnergyTermsLog();
  const std::uintmax_t enabledLogSize = std::filesystem::file_size(widomPath);
  system.writeEnergyLog = false;
  std::size_t fractionalMoleculeSystem = 0;
  double sampledHeat = std::numeric_limits<double>::quiet_NaN();
  testing::internal::CaptureStderr();
  for (std::size_t attempt = 0; attempt < 100 && !std::isfinite(sampledHeat); ++attempt)
  {
    EXPECT_EQ(Move::Types::Widom,
              MC_Moves::performRandomMoveProduction(random, system, system, 0, fractionalMoleculeSystem, 0));
    sampledHeat = system.components[0].averageRosenbluthWeights.averagedZeroLoadingHeatOfAdsorption(system.beta);
  }
  EXPECT_TRUE(testing::internal::GetCapturedStderr().empty());
  EXPECT_TRUE(std::isfinite(sampledHeat));
  EXPECT_NE(std::string::npos, system.writeMCMoveStatistics().find("Average Qst^0"));
  system.flushEnergyTermsLog();
  EXPECT_EQ(enabledLogSize, std::filesystem::file_size(widomPath));
}

TEST(mbx_energy_log, Test_transition_matrix_fresh_truncates_and_resume_appends_energy_log)
{
  TemporaryDirectory temporaryDirectory;
  ScopedCurrentPath currentPath(temporaryDirectory.path());
  ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component component = Component::makeCO2(forceField, 0, true);
  Framework framework = Framework::makeMFI(forceField, int3(1, 1, 1));
  System system = System(forceField, std::nullopt, false, 300.0, 1e4, 1.0, {framework}, {component}, {}, {1}, 5);
  system.writeEnergyLog = true;

  temporaryDirectory.write("output/energy_terms.s0.csv", "stale-row\n");
  SimulationSchedule schedule;
  {
    std::vector<System> systems{system};
    RandomNumber random(std::optional<std::size_t>{42uz});
    MonteCarloTransitionMatrix transitionMatrix(schedule, systems, random, 5);
    transitionMatrix.createOutputFiles();
  }

  const std::filesystem::path logPath = temporaryDirectory.path() / "output/energy_terms.s0.csv";
  {
    std::ifstream input(logPath);
    const std::string contents{std::istreambuf_iterator<char>(input), std::istreambuf_iterator<char>()};
    EXPECT_EQ(std::string::npos, contents.find("stale-row"));
    EXPECT_TRUE(contents.starts_with("type,component,N,total,"));
  }

  {
    std::ofstream marker(logPath, std::ios::app);
    marker << "resume-tail\n";
  }
  {
    std::vector<System> systems{system};
    RandomNumber random(std::optional<std::size_t>{42uz});
    MonteCarloTransitionMatrix transitionMatrix(schedule, systems, random, 5);
    transitionMatrix.createOutputFiles(true);
  }

  std::ifstream resumedInput(logPath);
  const std::string resumedContents{std::istreambuf_iterator<char>(resumedInput), std::istreambuf_iterator<char>()};
  EXPECT_NE(std::string::npos, resumedContents.find("resume-tail"));
}

TEST(mbx_input, ExecutionOptionsReportExplicitFalseAndRejectGPUWithoutPME)
{
  TemporaryDirectory workspace = makeInputReaderWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  nlohmann::json input = energyTermsInput();
  auto& box = input["Systems"][0];
  box["MBXLocalWaterClusters"] = false;
  box["MBXParallelCO2CBMC"] = false;
  box["MBXGPUCBMCTrialEnergies"] = false;
  box["MBXGPUCO2SplineReuse"] = false;
  workspace.write("simulation.json", input.dump());
  InputReader reader("simulation.json");
  const auto settings = reader.systems.front().jsonMBXMCExecution();
  for (const char* key :
       {"MBXLocalWaterClusters", "MBXParallelCO2CBMC", "MBXGPUCBMCTrialEnergies", "MBXGPUCO2SplineReuse"})
  {
    EXPECT_EQ(settings.at(key), false);
    EXPECT_EQ(settings.at("MBXMCInputOverrides").at(key), false);
  }
  for (const char* key : {"MBXGPUCBMCTrialEnergies", "MBXGPUCO2SplineReuse"})
  {
    box[key] = true;
    workspace.write("simulation.json", input.dump());
    EXPECT_THROW((InputReader("simulation.json")), std::invalid_argument);
    box[key] = false;
  }
}

// The number of unit cells of a run is chosen such that the cell is at least twice this value wide, and MBX asks for
// a cell of more than twice its largest cut-off. The value is therefore the first double above that cut-off: also
// for a cut-off of 12 A, where the step once went down.
TEST(mbx_input, the_minimum_image_cut_off_is_the_first_double_above_the_largest_cut_off)
{
  nlohmann::json settings = mbxSettings;
  settings["MBX"]["twobody_cutoff"] = 12.0;
  TemporaryDirectory workspace;
  workspace.write("mbx.json", settings.dump());
  MBXEngine engine{};
  const double largest = engine.largestCutOff(settings.dump());
  ASSERT_GE(largest, 12.0);

  MBXSystemInput input;
  input.enabled = true;
  input.settingsPath = (workspace.path() / "mbx.json").string();
  const double cutOff = input.minimumImageCutOff();
  EXPECT_GT(cutOff, largest);
  EXPECT_EQ(cutOff, std::nextafter(largest, 2.0 * largest));

  input.enabled = false;
  EXPECT_EQ(input.minimumImageCutOff(), 0.0);
}
