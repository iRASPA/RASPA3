#include <stdlib.h>

#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "input_reader_fixtures.hpp"
#include "molecule_fixtures.hpp"

import std;

import averages;
import input_reader;
import energy_evaluation;
import minimization;
import dctst_moves;
import cross_links;
import isotherm_bet;
import mc_moves_move_types;
import mc_moves_probabilities;
import transition_matrix;
import component;
import system;
import forcefield;
import vdwparameters;
import int3;
import json;
import thermobarostat;
import units;
import parallel_tempering;
import parallel_thermodynamic_integration;
import thermodynamic_integration;
import property_lambda_probability_histogram;
import simulationbox;
import parallel_tmmc;
import reweighted_histogram;
import double3;
import archive;
import parallel_tempering_molecular_dynamics;
import atom;
import atom_dynamics;
import ewald_structure_factor;
import framework;
import isotherm_bet;
import mc_moves_parallel_tempering_swap;
import randomnumbers;
import running_energy;
import scaling;

namespace
{

void setBETProbeProperties(nlohmann::json& component)
{
  component["CrossSection"] = 16.2;
  component["LiquidVolume"] = 57.7;
  component["SaturationPressure"] = 101325.0;
}

class TemporaryInput
{
 public:
  TemporaryInput(nlohmann::json input, std::string_view suffix, const std::filesystem::path& directory)
      : path_(directory / std::format("simulation_tmmc_{}_{}.json", suffix,
                                      std::chrono::steady_clock::now().time_since_epoch().count()))
  {
    std::ofstream stream(path_);
    stream << input.dump(2);
  }

  ~TemporaryInput()
  {
    std::error_code error;
    std::filesystem::remove(path_, error);
  }

  const std::filesystem::path& path() const { return path_; }

 private:
  std::filesystem::path path_;
};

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

TemporaryDirectory makeTmmcWorkspace()
{
  TemporaryDirectory dir;
  dir.write("force_field.json", input_reader_fixtures::kTmmcForceFieldJson);
  dir.write("tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  dir.write("methane.json", molecule_fixtures::kMethaneJson);
  return dir;
}

TemporaryDirectory makeBoxMdWorkspace()
{
  TemporaryDirectory dir;
  dir.write("force_field.json", input_reader_fixtures::kBoxForceFieldJson);
  dir.write("methane.json", molecule_fixtures::kMethaneJson);
  return dir;
}

nlohmann::json readTMMCExample() { return nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson); }

nlohmann::json readNVTExample() { return nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson); }

// The transition-matrix example run as 'ParallelTMMC' instead: the same framework, component and macrostate
// range, two windows, and nothing created (the walkers are grown into their windows).
nlohmann::json readParallelTMMCExample()
{
  nlohmann::json input = readTMMCExample();
  input["SimulationType"] = "ParallelTMMC";
  input["NumberOfWindows"] = 2;
  input["Components"][0].erase("CreateNuMberofmolecules");
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  return input;
}

// What reading the input says when it refuses it, or nothing when it does not.
std::string refusalOf(nlohmann::json input, std::string_view suffix, const std::filesystem::path& directory)
{
  TemporaryInput temporary(std::move(input), suffix, directory);
  try
  {
    InputReader reader(temporary.path().filename().string());
    static_cast<void>(reader);
  }
  catch (const std::exception& error)
  {
    return error.what();
  }
  return {};
}

}  // namespace

TEST(INPUT_READER, rejects_component_name_with_directory_separator)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  workspace.write("top/methane.json", molecule_fixtures::kMethaneJson);
  nlohmann::json input = readTMMCExample();
  input["Components"][0]["Name"] = "top/methane";
  TemporaryInput temporary(std::move(input), "component_path", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  try
  {
    InputReader reader(temporary.path().filename().string());
    FAIL() << "expected InputReader to reject a component Name that is a path";
  }
  catch (const std::runtime_error& error)
  {
    const std::string message = error.what();
    EXPECT_NE(message.find("directory separator"), std::string::npos);
  }
}

TEST(INPUT_READER, rejects_framework_name_with_directory_separator)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = readTMMCExample();
  input["Systems"][0]["Name"] = "top/tobacco-667";
  TemporaryInput temporary(std::move(input), "framework_path", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  try
  {
    InputReader reader(temporary.path().filename().string());
    FAIL() << "expected InputReader to reject a framework Name that is a path";
  }
  catch (const std::runtime_error& error)
  {
    const std::string message = error.what();
    EXPECT_NE(message.find("directory separator"), std::string::npos);
  }
}

TEST(INPUT_READER, component_file_name_loads_path_and_derives_name_from_stem)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  workspace.write("top/methane.json", molecule_fixtures::kMethaneJson);
  nlohmann::json input = readTMMCExample();
  input["Components"][0].erase("Name");
  input["Components"][0]["FileName"] = "top/methane";
  TemporaryInput temporary(std::move(input), "component_filename", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_EQ(reader.systems[0].components.size(), 1uz);
  EXPECT_EQ(reader.systems[0].components[0].name, "methane");
}

TEST(INPUT_READER, component_name_overrides_stem_of_file_name)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  workspace.write("top/methane.json", molecule_fixtures::kMethaneJson);
  nlohmann::json input = readTMMCExample();
  input["Components"][0]["Name"] = "CH4-alias";
  input["Components"][0]["FileName"] = "top/methane.json";
  TemporaryInput temporary(std::move(input), "component_name_override", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_EQ(reader.systems[0].components.size(), 1uz);
  EXPECT_EQ(reader.systems[0].components[0].name, "CH4-alias");
}

TEST(INPUT_READER, framework_file_name_loads_path_and_derives_name_from_stem)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  workspace.write("top/tobacco-667.cif", input_reader_fixtures::kTobacco667Cif);
  nlohmann::json input = readTMMCExample();
  input["Systems"][0].erase("Name");
  input["Systems"][0]["FileName"] = "top/tobacco-667";
  TemporaryInput temporary(std::move(input), "framework_filename", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_TRUE(reader.systems[0].framework.has_value());
  EXPECT_EQ(reader.systems[0].framework->name, "tobacco-667");
}

// Without a definition a framework has no potentials to move on: made flexible all the same, its atoms had no
// real-space interaction with each other, next to an Ewald sum that did count them.
TEST(INPUT_READER, a_flexible_framework_needs_a_definition)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  nlohmann::json input = readTMMCExample();
  input["Systems"][0]["FrameworkType"] = "Rigid";
  EXPECT_EQ(refusalOf(input, "framework_type_rigid", workspace.path()), "");
  input["Systems"][0]["FrameworkType"] = "Flexible";
  const std::string refusal = refusalOf(input, "framework_type_flexible", workspace.path());
  EXPECT_TRUE(refusal.contains("requires a 'FrameworkDefinition'")) << refusal;
}

TEST(INPUT_READER, rejects_duplicate_component_names)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = readTMMCExample();
  input["Components"].push_back(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "duplicate_names", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  try
  {
    InputReader reader(temporary.path().filename().string());
    FAIL() << "expected InputReader to reject duplicate component names";
  }
  catch (const std::runtime_error& error)
  {
    const std::string message = error.what();
    EXPECT_NE(message.find("duplicate component name"), std::string::npos);
  }
}

TEST(INPUT_READER_TMMC, joint_counts_support_multi_trial_but_exclude_coupled_fractional_states)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  workspace.write("second.json", molecule_fixtures::kMethaneJson);
  auto input = readTMMCExample();
  auto second = input["Components"][0];
  second["Name"] = "second";
  second.erase("SwapProbability");
  input["Components"].push_back(second);
  for (const char* move : {"CFCMC_SwapProbability", "CFCMC_CBMC_SwapProbability", "SwapMultiTrialProbability"})
  {
    auto trial = input;
    trial["Components"][1][move] = 1.0;
    const auto message = refusalOf(trial, move, workspace.path());
    if (std::string_view(move) == "SwapMultiTrialProbability")
      EXPECT_TRUE(message.empty()) << message;
    else
      EXPECT_NE(message.find("incompatible joint macrostate move"), std::string::npos) << message;
  }
  for (const int bin : {0, 1})
  {
    input["Components"][1]["LambdaBinIndex"] = bin;
    const auto message = refusalOf(input, "joint_fixed_lambda", workspace.path());
    EXPECT_NE(message.find("joint macrostates cannot use LambdaBinIndex"), std::string::npos) << message;
  }
}

TEST(INPUT_READER_TMMC, rejects_multidimensional_component_moves)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = readTMMCExample();
  input["Components"][0]["IdentityChangeProbability"] = 1.0;
  TemporaryInput temporary(std::move(input), "identity", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(
      {
        InputReader reader(temporary.path().filename().string());
        static_cast<void>(reader);
      },
      std::runtime_error);
}

TEST(INPUT_READER_TMMC, rejects_non_nearest_neighbor_system_moves)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = readTMMCExample();
  input["Systems"][0]["ParallelTemperingSwapProbability"] = 1.0;
  TemporaryInput temporary(std::move(input), "parallel_tempering", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(
      {
        InputReader reader(temporary.path().filename().string());
        static_cast<void>(reader);
      },
      std::runtime_error);
}

// 'ParallelTMMC' samples the same nearest-neighbour transition matrix, and the moves that do not fit it are
// refused for it as they are for 'MonteCarloTransitionMatrix'. It turns the transition matrix on after the
// moves are looked at, and they used to go through unlooked at.
TEST(INPUT_READER_TMMC, parallel_tmmc_rejects_the_moves_the_transition_matrix_cannot_hold)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_EQ(refusalOf(readParallelTMMCExample(), "ptmmc_plain", workspace.path()), "");

  nlohmann::json identity = readParallelTMMCExample();
  identity["Components"][0]["IdentityChangeProbability"] = 1.0;
  const std::string identityRefusal = refusalOf(std::move(identity), "ptmmc_identity", workspace.path());
  EXPECT_NE(identityRefusal.find("IdentityChangeProbability"), std::string::npos) << identityRefusal;
  EXPECT_NE(identityRefusal.find("must be zero"), std::string::npos) << identityRefusal;

  nlohmann::json tempering = readParallelTMMCExample();
  tempering["Systems"][0]["ParallelTemperingSwapProbability"] = 1.0;
  const std::string temperingRefusal = refusalOf(std::move(tempering), "ptmmc_tempering", workspace.path());
  EXPECT_NE(temperingRefusal.find("ParallelTemperingSwapProbability"), std::string::npos) << temperingRefusal;
  EXPECT_NE(temperingRefusal.find("must be zero"), std::string::npos) << temperingRefusal;
}

// The parallel driver runs one scheme (Wang-Landau, then the transition-matrix bias, the statistics restarted at
// production): a macrostate switch that asks for another was read and overwritten without a word.
TEST(INPUT_READER_TMMC, parallel_tmmc_rejects_macrostate_switches_it_overrides)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json imposed = readParallelTMMCExample();
  imposed["Systems"][0]["MacroStateUseBias"] = true;
  imposed["Systems"][0]["MacroStateUseWangLandau"] = true;
  imposed["Systems"][0]["MacroStateRezeroAfterInitialization"] = false;
  EXPECT_EQ(refusalOf(std::move(imposed), "ptmmc_flags_imposed", workspace.path()), "");

  for (const auto& [keyword, value] : {std::pair{"MacroStateUseBias", false},
                                       std::pair{"MacroStateUseWangLandau", false},
                                       std::pair{"MacroStateRezeroAfterInitialization", true}})
  {
    nlohmann::json input = readParallelTMMCExample();
    input["Systems"][0][keyword] = value;
    const std::string refusal = refusalOf(std::move(input), "ptmmc_flags", workspace.path());
    EXPECT_NE(refusal.find(keyword), std::string::npos) << keyword << ": " << refusal;
  }
}

// A macrostate key of the wrong type was skipped without a word: "MacroStateUseBias": 1 left the bias of a
// transition-matrix run off (the key being there kept the driver from switching it on), and a minimum or a
// number of windows that is not an unsigned integer kept the default.
TEST(INPUT_READER_TMMC, rejects_macrostate_keys_of_the_wrong_type)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_EQ(refusalOf(readTMMCExample(), "tmmc_types_reference", workspace.path()), "");

  for (const nlohmann::json& value : {nlohmann::json(1), nlohmann::json("true")})
  {
    nlohmann::json input = readTMMCExample();
    input["Systems"][0]["MacroStateUseBias"] = value;
    const std::string refusal = refusalOf(std::move(input), "tmmc_bias_type", workspace.path());
    EXPECT_NE(refusal.find("MacroStateUseBias"), std::string::npos) << value.dump() << ": " << refusal;
  }

  for (const nlohmann::json& value : {nlohmann::json(-1), nlohmann::json(2.5), nlohmann::json("0")})
  {
    nlohmann::json input = readTMMCExample();
    input["Systems"][0]["MacroStateMinimumNumberOfMolecules"] = value;
    const std::string refusal = refusalOf(std::move(input), "tmmc_minimum_type", workspace.path());
    EXPECT_NE(refusal.find("MacroStateMinimumNumberOfMolecules"), std::string::npos)
        << value.dump() << ": " << refusal;
  }

  // (a count written as a floating-point number, 2.0 or 2e0, is the integer it is: JSON has one number type, and
  // "NumberOfProductionCycles": 1e5 was skipped without a word)
  {
    nlohmann::json input = readParallelTMMCExample();
    input["NumberOfWindows"] = 2.0;
    EXPECT_EQ(refusalOf(std::move(input), "ptmmc_windows_float", workspace.path()), "");
  }

  for (const nlohmann::json& value : {nlohmann::json(-2), nlohmann::json(2.5), nlohmann::json("2")})
  {
    nlohmann::json input = readParallelTMMCExample();
    input["NumberOfWindows"] = value;
    const std::string refusal = refusalOf(std::move(input), "ptmmc_windows_type", workspace.path());
    EXPECT_NE(refusal.find("NumberOfWindows"), std::string::npos) << value.dump() << ": " << refusal;
  }
}

// Its walkers are grown into their windows, so what is created may lie below the macrostate range, which
// for a single transition-matrix run it may not.
TEST(INPUT_READER_TMMC, parallel_tmmc_may_create_fewer_molecules_than_the_range_starts_at)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json parallel = readParallelTMMCExample();
  parallel["Systems"][0]["MacroStateMinimumNumberOfMolecules"] = 5;
  EXPECT_EQ(refusalOf(std::move(parallel), "ptmmc_below_range", workspace.path()), "");

  nlohmann::json single = readTMMCExample();
  single["Systems"][0]["MacroStateMinimumNumberOfMolecules"] = 5;
  single["Components"][0].erase("CreateNuMberofmolecules");
  single["Components"][0]["CreateNumberOfMolecules"] = 0;
  EXPECT_NE(refusalOf(std::move(single), "tmmc_below_range", workspace.path()).find("macrostate"),
            std::string::npos);
}

TEST(INPUT_READER_TMMC, enables_lambda_chain_for_cfcmc_swap)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = readTMMCExample();
  input["NumberOfLambdaBins"] = 7;
  input["Components"][0]["SwapProbability"] = 0.0;
  input["Components"][0]["CFCMC_CBMC_SwapProbability"] = 1.0;
  TemporaryInput temporary(std::move(input), "lambda_chain", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_EQ(reader.systems.size(), 1uz);
  EXPECT_EQ(reader.systems[0].components[0].lambdaGC.numberOfSamplePoints, 7uz);
  EXPECT_EQ(reader.systems[0].tmmc.numberOfLambdaBins, 7uz);
}

// An integer swap beside the CFCMC swap on a lambda chain jumps (N, k) -> (N +/- 1, k), which the (N, lambda)
// matrix cannot hold; the mix is refused. With a single lambda bin the chain is plain N and the mix is fine.
TEST(INPUT_READER_TMMC, rejects_integer_swaps_beside_a_cfcmc_swap_on_a_lambda_chain)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  {
    nlohmann::json input = readTMMCExample();
    input["NumberOfLambdaBins"] = 7;
    input["Components"][0]["SwapProbability"] = 1.0;
    input["Components"][0]["CFCMC_CBMC_SwapProbability"] = 1.0;
    TemporaryInput temporary(std::move(input), "lambda_chain_mix", workspace.path());
    ScopedCurrentPath currentPath(workspace.path());

    EXPECT_THROW(
        {
          InputReader reader(temporary.path().filename().string());
          static_cast<void>(reader);
        },
        std::runtime_error);
  }
  {
    nlohmann::json input = readTMMCExample();
    input["NumberOfLambdaBins"] = 1;
    input["Components"][0]["SwapProbability"] = 1.0;
    input["Components"][0]["CFCMC_CBMC_SwapProbability"] = 1.0;
    TemporaryInput temporary(std::move(input), "plain_chain_mix", workspace.path());
    ScopedCurrentPath currentPath(workspace.path());

    InputReader reader(temporary.path().filename().string());
    ASSERT_EQ(reader.systems.size(), 1uz);
    EXPECT_FALSE(reader.systems[0].tmmc.lambdaChain());
  }
}

// A CFCMC pair swap under TMMC walks its lambda inside one macrostate of the N chain: refused on several bins,
// accepted as a direct crossing on a single bin.
TEST(INPUT_READER_TMMC, rejects_cfcmc_pair_and_group_swaps_on_several_lambda_bins)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  {
    nlohmann::json input = readTMMCExample();
    input["NumberOfLambdaBins"] = 7;
    input["Components"][0]["CFCMC_PairSwapProbability"] = 1.0;
    TemporaryInput temporary(std::move(input), "cfcmc_pair_bins", workspace.path());
    ScopedCurrentPath currentPath(workspace.path());

    EXPECT_THROW(
        {
          InputReader reader(temporary.path().filename().string());
          static_cast<void>(reader);
        },
        std::runtime_error);
  }
  {
    nlohmann::json input = readTMMCExample();
    input["NumberOfLambdaBins"] = 1;
    input["Components"][0]["CFCMC_PairSwapProbability"] = 1.0;
    TemporaryInput temporary(std::move(input), "cfcmc_pair_crossing", workspace.path());
    ScopedCurrentPath currentPath(workspace.path());

    InputReader reader(temporary.path().filename().string());
    ASSERT_EQ(reader.systems.size(), 1uz);
    EXPECT_FALSE(reader.systems[0].tmmc.lambdaChain());
  }
}

TEST(INPUT_READER_TMMC, accepts_elastic_constant_minimization_options)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = readTMMCExample();
  input["ComputeElasticConstants"] = true;
  input["ElasticEigenvalueTolerance"] = 2.5e-9;
  TemporaryInput temporary(std::move(input), "elastic_constants", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.minimizationOptions.computeElasticConstants);
  EXPECT_DOUBLE_EQ(reader.minimizationOptions.elasticEigenvalueTolerance, 2.5e-9);
}

// The swap move of a Monte Carlo run exchanges the configurations of two neighbouring systems. With one system
// the pair is that system twice (it was exchanged with itself, and its molecules came out twice over), and two
// boxes of different size are exchanged only between systems that sample their volume (at constant volume the
// boxes wandered over the systems, weighted with a pressure that plays no part in them).
TEST(INPUT_READER, a_tempering_swap_needs_a_second_system_and_boxes_that_may_be_exchanged)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json one = readNVTExample();
  one["SimulationType"] = "MonteCarlo";
  for (const char* key : {"Ensemble", "ComputeMSD", "SampleMSDEvery", "WriteMSDEvery"}) one["Systems"][0].erase(key);
  one["Components"][0]["CreateNumberOfMolecules"] = 4;
  EXPECT_EQ(refusalOf(one, "swap_none", workspace.path()), "");

  one["Systems"][0]["ParallelTemperingSwapProbability"] = 1.0;
  const std::string alone = refusalOf(one, "swap_alone", workspace.path());
  EXPECT_NE(alone.find("needs a second system"), std::string::npos) << alone;

  nlohmann::json two = one;
  two["Systems"].push_back(one["Systems"][0]);
  two["Systems"][1]["ExternalTemperature"] = 350.0;
  two["Components"][0]["CreateNumberOfMolecules"] = {4, 4};
  EXPECT_EQ(refusalOf(two, "swap_same_box", workspace.path()), "");

  two["Systems"][1]["BoxLengths"] = {32.0, 32.0, 32.0};
  const std::string differentBoxes = refusalOf(two, "swap_other_box", workspace.path());
  EXPECT_NE(differentBoxes.find("boxes of different size"), std::string::npos) << differentBoxes;

  // one of the two samples its volume: still refused; both: exchanged
  two["Systems"][0]["ExternalPressure"] = 1.0e5;
  two["Systems"][1]["ExternalPressure"] = 1.0e5;
  two["Systems"][0]["VolumeMoveProbability"] = 0.1;
  EXPECT_NE(refusalOf(two, "swap_one_volume", workspace.path()).find("boxes of different size"), std::string::npos);
  two["Systems"][1]["VolumeMoveProbability"] = 0.1;
  EXPECT_EQ(refusalOf(two, "swap_both_volume", workspace.path()), "");
}

TEST(INPUT_READER_MD, accepts_nvt_stress_fluctuation_elastic_constants)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = readNVTExample();
  input["NumberOfBlocks"] = 7;
  input["Systems"][0]["ComputeElasticConstantsFromFluctuations"] = true;
  input["Systems"][0]["ElasticConstantsSampleEvery"] = 25;
  TemporaryInput temporary(std::move(input), "elastic_fluctuation", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_TRUE(reader.systems[0].propertyElasticConstantsFluctuation.has_value());
  EXPECT_EQ(reader.numberOfBlocks, 7u);
  EXPECT_EQ(reader.systems[0].propertyElasticConstantsFluctuation->numberOfBlocks, 7u);
  EXPECT_EQ(reader.systems[0].elasticConstantsSampleEvery, 25u);
}

TEST(INPUT_READER_MD, rejects_non_nvt_stress_fluctuation_elastic_constants)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = readNVTExample();
  input["Systems"][0]["Ensemble"] = "NVE";
  input["Systems"][0]["ComputeElasticConstantsFromFluctuations"] = true;
  TemporaryInput temporary(std::move(input), "elastic_fluctuation_nve", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(
      {
        InputReader reader(temporary.path().filename().string());
        static_cast<void>(reader);
      },
      std::runtime_error);
}

TEST(INPUT_READER_MD, accepts_grand_canonical_molecular_dynamics_ensembles)
{
  struct Case
  {
    std::string name;
    MolecularDynamicsEnsemble ensemble;
    bool hasBarostat;
  };
  const std::array cases{
      Case{"MuVT", MolecularDynamicsEnsemble::MuVT, false},
      Case{"MuPT", MolecularDynamicsEnsemble::MuPT, true},
      Case{"MuPTPR", MolecularDynamicsEnsemble::MuPTPR, true},
  };

  for (const Case& test : cases)
  {
    TemporaryDirectory workspace = makeBoxMdWorkspace();
    nlohmann::json input = readNVTExample();
    input["Systems"][0]["Ensemble"] = test.name;
    input["Systems"][0]["ExternalPressure"] = 1.0e5;
    // (the example samples the MSD, which follows the molecules by index: not with an insertion move)
    input["Systems"][0].erase("ComputeMSD");
    if (test.ensemble == MolecularDynamicsEnsemble::MuPTPR)
      input["Systems"][0]["CellType"] = "RegularUpperTriangle";
    input["Components"][0]["SwapProbability"] = 1.0;
    TemporaryInput temporary(std::move(input), test.name, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());

    InputReader reader(temporary.path().filename().string());
    EXPECT_EQ(reader.systems[0].molecularDynamicsEnsemble, test.ensemble);
    EXPECT_TRUE(reader.systems[0].thermostat.has_value());
    EXPECT_EQ(reader.systems[0].thermobarostat.has_value(), test.hasBarostat);
  }
}

TEST(INPUT_READER_MD, rejects_grand_canonical_md_without_reservoir_or_swap)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();

  nlohmann::json missingPressure = readNVTExample();
  missingPressure["Systems"][0]["Ensemble"] = "MuVT";
  missingPressure["Components"][0]["SwapProbability"] = 1.0;
  TemporaryInput pressureInput(std::move(missingPressure), "muvt_pressure", workspace.path());

  nlohmann::json missingSwap = readNVTExample();
  missingSwap["Systems"][0]["Ensemble"] = "MuVT";
  missingSwap["Systems"][0]["ExternalPressure"] = 1.0e5;
  TemporaryInput swapInput(std::move(missingSwap), "muvt_swap", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader pressureReader(pressureInput.path().filename().string()), std::runtime_error);
  EXPECT_THROW(InputReader swapReader(swapInput.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER_MD, reads_grand_canonical_md_examples)
{
  const std::array simulations{
      input_reader_fixtures::kMuvtSimulationJson,
      input_reader_fixtures::kMuptSimulationJson,
      input_reader_fixtures::kMuptprSimulationJson,
  };
  for (std::string_view simulation : simulations)
  {
    TemporaryDirectory workspace = makeBoxMdWorkspace();
    workspace.write("simulation.json", simulation);
    ScopedCurrentPath currentPath(workspace.path());
    InputReader reader("simulation.json");
    EXPECT_TRUE(molecularDynamicsHasParticleExchange(reader.systems[0].molecularDynamicsEnsemble));
  }
}

TEST(INPUT_READER, compute_bet_is_accepted_for_parallel_tmmc)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["SimulationType"] = "ParallelTMMC";
  input["ComputeBET"] = true;
  input["NumberOfWindows"] = 2;
  input["NumberOfInitializationCycles"] = 10;
  input["NumberOfEquilibrationCycles"] = 10;
  input["NumberOfProductionCycles"] = 10;
  input["Systems"][0].erase("Ensemble");
  input["Systems"][0].erase("ComputeMSD");
  input["Systems"][0].erase("SampleMSDEvery");
  input["Systems"][0].erase("WriteMSDEvery");
  input["Systems"][0]["ExternalPressure"] = 1.0e5;
  input["Systems"][0]["MacroStateMinimumNumberOfMolecules"] = 0;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 10;
  input["Components"][0]["SwapProbability"] = 1.0;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "compute_bet", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.computeBET);
  EXPECT_EQ(reader.simulationType, InputReader::SimulationType::ParallelTMMC);
}

TEST(INPUT_READER, compute_bte_alias_sets_compute_bet)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["SimulationType"] = "ParallelTMMC";
  input["ComputeBTE"] = true;
  input["NumberOfWindows"] = 2;
  input["Systems"][0].erase("Ensemble");
  input["Systems"][0].erase("ComputeMSD");
  input["Systems"][0].erase("SampleMSDEvery");
  input["Systems"][0].erase("WriteMSDEvery");
  input["Systems"][0]["ExternalPressure"] = 1.0e5;
  input["Systems"][0]["MacroStateMinimumNumberOfMolecules"] = 0;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 10;
  input["Components"][0]["SwapProbability"] = 1.0;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "compute_bte", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.computeBET);
}

TEST(INPUT_READER, compute_bet_rejected_for_molecular_dynamics)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["ComputeBET"] = true;
  TemporaryInput temporary(std::move(input), "compute_bet_md", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER, compute_bet_accepts_auto_pressures_for_wham)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ComputeBET"] = true;
  input["ReweightingPressureRange"] = "auto";
  input["NumberOfThreads"] = 16;
  input["Systems"][0]["ExternalPressures"] = "auto";
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "wham_auto", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.computeBET);
  EXPECT_TRUE(reader.autoExternalPressures);
  EXPECT_TRUE(reader.autoReweightingPressureRange);
  EXPECT_TRUE(reader.parallelTemperingPressures.empty());
  EXPECT_EQ(reader.simulationType, InputReader::SimulationType::ReweightedHistogram);
}

TEST(INPUT_READER, compute_bet_omitted_pressures_imply_auto_for_wham)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ComputeBET"] = true;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "wham_omit", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.autoExternalPressures);
  EXPECT_TRUE(reader.autoReweightingPressureRange);
  EXPECT_EQ(reader.parallelTemperingTemperatures.size(), 1uz);
}

// The ideal-gas Rosenbluth weight depends on the temperature: for a driver that replicates the one declared system
// over 'ExternalTemperatures' a list is one value per temperature of that ladder (it was one per declared system,
// of which there is one: the first value went to every replica).
TEST(INPUT_READER, ideal_gas_rosenbluth_weights_of_a_ladder_are_kept_per_temperature)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["Systems"][0]["ExternalTemperatures"] = nlohmann::json::array({111.58, 120.0});
  input["Systems"][0]["ExternalPressures"] = nlohmann::json::array({1e4, 1e5});
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Components"][0]["IdealGasRosenbluthWeight"] = nlohmann::json::array({0.5, 0.25});
  TemporaryInput temporary(std::move(input), "weight_ladder", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  const Component& component = reader.systems.front().components[0];
  EXPECT_EQ(component.idealGasRosenbluthWeightLadder, (std::vector<double>{0.5, 0.25}));
  EXPECT_FALSE(component.idealGasRosenbluthWeight.has_value());
}

// So does the ideal-gas energy of a flexible molecule: for a driver that replicates the one declared system over
// 'ExternalTemperatures' a list is one value per temperature of that ladder (a list was refused there, as one value
// per declared system, of which there is one).
TEST(INPUT_READER, ideal_gas_energies_of_a_ladder_are_kept_per_temperature)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["Systems"][0]["ExternalTemperatures"] = nlohmann::json::array({111.58, 120.0});
  input["Systems"][0]["ExternalPressures"] = nlohmann::json::array({1e4, 1e5});
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Components"][0]["IdealGasEnergy"] = nlohmann::json::array({100.0, 200.0});
  TemporaryInput temporary(std::move(input), "energy_ladder", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  const Component& component = reader.systems.front().components[0];
  ASSERT_EQ(component.idealGasEnergyLadder.size(), 2uz);
  EXPECT_DOUBLE_EQ(component.idealGasEnergyLadder[0], 100.0 * Units::KelvinToEnergy);
  EXPECT_DOUBLE_EQ(component.idealGasEnergyLadder[1], 200.0 * Units::KelvinToEnergy);
  EXPECT_FALSE(component.idealGasEnergy.has_value());
}

// The tolerance to which a weight that is not given is computed is a key of the component; it is a positive number.
TEST(INPUT_READER, ideal_gas_rosenbluth_weight_tolerance_is_read)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  {
    nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
    input["Components"][0]["IdealGasRosenbluthWeightTolerance"] = 0.001;
    TemporaryInput temporary(std::move(input), "weight_tolerance", workspace.path());
    InputReader reader(temporary.path().filename().string());
    const Component& component = reader.systems.front().components[0];
    ASSERT_TRUE(component.idealGasRosenbluthWeightTolerance.has_value());
    EXPECT_EQ(component.idealGasRosenbluthWeightTolerance.value(), 0.001);
  }
  {
    nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
    input["Components"][0]["IdealGasRosenbluthWeightTolerance"] = 0.0;
    TemporaryInput temporary(std::move(input), "weight_tolerance_zero", workspace.path());
    EXPECT_THROW(InputReader(temporary.path().filename().string()), std::runtime_error);
  }
}

TEST(INPUT_READER, auto_pressures_rejected_without_compute_bet)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ReweightingPressureRange"] = "auto";
  input["Systems"][0]["ExternalTemperatures"] = nlohmann::json::array({111.58, 120.0});
  input["Systems"][0]["ExternalPressures"] = "auto";
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  TemporaryInput temporary(std::move(input), "auto_no_bet", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER, compute_bet_omitted_range_implies_auto_for_tmmc)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ParallelTMMC";
  input["ComputeBET"] = true;
  input["NumberOfWindows"] = 2;
  input["Components"][0].erase("CreateNuMberofmolecules");
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "tmmc_omit_range", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.computeBET);
  EXPECT_TRUE(reader.autoReweightingPressureRange);
  EXPECT_FALSE(reader.reweightingPressureRange.has_value());
}

// With 'ComputeBET' on a framework a macrostate maximum that is left out is automatic, placed by a scout
// once the system exists. The checks of the range have to know that when they run: they used to run first,
// against the transition matrix's default maximum of a hundred, and refused more than a hundred windows, or
// a minimum of a hundred or more, in an input that had given no maximum to hold them to.
TEST(INPUT_READER, compute_bet_omitted_maximum_is_automatic_before_the_range_is_checked)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  auto withoutMaximum = []()
  {
    nlohmann::json input = readParallelTMMCExample();
    input["ComputeBET"] = true;
    input["Systems"][0].erase("MacroStateMaximumNumberOfMolecules");
    setBETProbeProperties(input["Components"][0]);
    return input;
  };

  {
    nlohmann::json input = withoutMaximum();
    input["NumberOfWindows"] = 150;
    TemporaryInput temporary(std::move(input), "ptmmc_many_windows", workspace.path());
    InputReader reader(temporary.path().filename().string());
    EXPECT_TRUE(reader.autoMacroStateMaximum);
    EXPECT_EQ(reader.tmmcNumberOfWindows, 150uz);
  }
  {
    nlohmann::json input = withoutMaximum();
    input["Systems"][0]["MacroStateMinimumNumberOfMolecules"] = 120;
    TemporaryInput temporary(std::move(input), "ptmmc_high_minimum", workspace.path());
    InputReader reader(temporary.path().filename().string());
    EXPECT_TRUE(reader.autoMacroStateMaximum);
  }

  // A maximum that is given is still held to: more windows than it has macrostates for are refused.
  nlohmann::json given = readParallelTMMCExample();
  given["ComputeBET"] = true;
  setBETProbeProperties(given["Components"][0]);
  given["NumberOfWindows"] = 150;
  EXPECT_NE(refusalOf(std::move(given), "ptmmc_given_maximum", workspace.path()).find("NumberOfWindows"),
            std::string::npos);
}

TEST(INPUT_READER, auto_reweighting_range_rejected_without_compute_bet)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["SimulationType"] = "ParallelTMMC";
  input["ReweightingPressureRange"] = "auto";
  input["NumberOfWindows"] = 2;
  input["Systems"][0].erase("Ensemble");
  input["Systems"][0].erase("ComputeMSD");
  input["Systems"][0].erase("SampleMSDEvery");
  input["Systems"][0].erase("WriteMSDEvery");
  input["Systems"][0]["ExternalPressure"] = 1.0e5;
  input["Systems"][0]["MacroStateMinimumNumberOfMolecules"] = 0;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 10;
  input["Components"][0]["SwapProbability"] = 1.0;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  TemporaryInput temporary(std::move(input), "tmmc_auto_no_bet", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER, compute_bet_accepts_auto_macrostate_for_wham)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ComputeBET"] = true;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = "auto";
  TemporaryInput temporary(std::move(input), "wham_auto_nmax", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.autoMacroStateMaximum);
}

TEST(INPUT_READER, wham_tolerance_defaults_and_accepts_override)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ComputeBET"] = true;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporaryDefault(input, "wham_tol_default", workspace.path());
  {
    ScopedCurrentPath currentPath(workspace.path());
    InputReader reader(temporaryDefault.path().filename().string());
    EXPECT_TRUE(reader.wham.adaptiveLadder);
    EXPECT_TRUE(reader.wham.optimizeLambda);
    EXPECT_FALSE(reader.wham.automaticProduction);
    EXPECT_FALSE(reader.wham.vaporRoot);
    EXPECT_DOUBLE_EQ(reader.whamTolerance, 1.0e-6);
    EXPECT_EQ(reader.whamMaximumIterations, 1000000uz);
    EXPECT_EQ(reader.betScoutMaximumCycles, 15000uz);
  }

  input["WHAMTolerance"] = 1.0e-5;
  input["WHAMIterations"] = 500000;
  input["BETScoutMaximumCycles"] = 30000;
  input["NumberOfThreads"] = 2;
  input["NumberOfEquilibrationCycles"] = "auto";
  input["NumberOfProductionCycles"] = "auto";
  input["WHAMMaximumProductionCycles"] = 40000;
  input["WHAMTargetRelativeLoadingError"] = 0.02;
  input["WHAMAdaptivePressureLadder"] = false;
  input["WHAMOptimizeLambda"] = false;
  input["WHAMEOSRoot"] = "Vapor";
  input["WHAMLambdaBiasMethod"] = "WangLandau";
  TemporaryInput temporaryOverride(std::move(input), "wham_tol_override", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());
  InputReader reader(temporaryOverride.path().filename().string());
  EXPECT_TRUE(reader.automaticEquilibration);
  EXPECT_TRUE(reader.wham.automaticProduction);
  EXPECT_EQ(reader.numberOfProductionCycles, 40000uz);
  EXPECT_DOUBLE_EQ(reader.wham.targetRelativeLoadingError.value(), 0.02);
  EXPECT_EQ(reader.wham.threads, 2uz);
  EXPECT_TRUE(reader.wham.vaporRoot);
  EXPECT_FALSE(reader.wham.optimizeLambda);
  EXPECT_FALSE(reader.wham.transitionMatrixLambda);
  EXPECT_FALSE(reader.wham.adaptiveLadder);
  EXPECT_DOUBLE_EQ(reader.whamTolerance, 1.0e-5);
  EXPECT_EQ(reader.whamMaximumIterations, 500000uz);
  EXPECT_EQ(reader.betScoutMaximumCycles, 30000uz);
}

TEST(INPUT_READER, wham_tolerance_rejects_non_positive)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ComputeBET"] = true;
  input["WHAMTolerance"] = 0.0;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "wham_tol_bad", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER, wham_iterations_rejects_zero)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ComputeBET"] = true;
  input["WHAMIterations"] = 0;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "wham_iters_bad", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER, bet_scout_maximum_cycles_rejects_zero)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ComputeBET"] = true;
  input["BETScoutMaximumCycles"] = 0;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  TemporaryInput temporary(std::move(input), "bet_scout_bad", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER, compute_bet_accepts_auto_macrostate_for_tmmc)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ParallelTMMC";
  input["ComputeBET"] = true;
  input["NumberOfWindows"] = 2;
  input["Components"][0].erase("CreateNuMberofmolecules");
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = "auto";
  TemporaryInput temporary(std::move(input), "tmmc_auto_nmax", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.autoMacroStateMaximum);
}

TEST(INPUT_READER, compute_bet_omitted_macrostate_implies_auto)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ParallelTMMC";
  input["ComputeBET"] = true;
  input["NumberOfWindows"] = 2;
  input["Components"][0].erase("CreateNuMberofmolecules");
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  input["Systems"][0].erase("MacroStateMaximumNumberOfMolecules");
  TemporaryInput temporary(std::move(input), "tmmc_omit_nmax", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.autoMacroStateMaximum);
}

TEST(INPUT_READER, auto_macrostate_rejected_without_compute_bet)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ParallelTMMC";
  input["NumberOfWindows"] = 2;
  input["Components"][0].erase("CreateNuMberofmolecules");
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = "auto";
  TemporaryInput temporary(std::move(input), "auto_nmax_no_bet", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER, number_of_unit_cells_auto_satisfies_minimum_image_convention)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  // Unit cell ~30.6 Å; CutOff 20 Å → need ceil(40 / 30.6) = 2 replicas per axis.
  // The cut-off is a force-field option, so it is set in force_field.json.
  nlohmann::json forceField = nlohmann::json::parse(input_reader_fixtures::kTmmcForceFieldJson);
  forceField["CutOffVDW"] = 20.0;
  workspace.write("force_field.json", forceField.dump(2));
  nlohmann::json input = readTMMCExample();
  input["Systems"][0]["NumberOfUnitCells"] = "auto";
  TemporaryInput temporary(std::move(input), "unit_cells_auto", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_TRUE(reader.systems[0].framework.has_value());
  const int3 cells = reader.systems[0].framework->numberOfUnitCells;
  EXPECT_EQ(cells.x, 2);
  EXPECT_EQ(cells.y, 2);
  EXPECT_EQ(cells.z, 2);
}

TEST(INPUT_READER, number_of_unit_cells_rejects_invalid_string)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json input = readTMMCExample();
  input["Systems"][0]["NumberOfUnitCells"] = "automatic";
  TemporaryInput temporary(std::move(input), "unit_cells_bad", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

// Unit cell ~30.6 Å with a 20 Å cut-off: one unit cell breaks the minimum-image convention for the molecules, which
// the run refused to notice (RASPA2 warned "INAPPROPRIATE NUMBER OF UNIT CELLS USED"); it names the cells it needs.
TEST(INPUT_READER, number_of_unit_cells_too_small_for_the_cut_off_is_refused)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json forceField = nlohmann::json::parse(input_reader_fixtures::kTmmcForceFieldJson);
  forceField["CutOffVDW"] = 20.0;
  workspace.write("force_field.json", forceField.dump(2));
  nlohmann::json input = readTMMCExample();
  input["Systems"][0]["NumberOfUnitCells"] = nlohmann::json::array({1, 1, 1});
  ScopedCurrentPath currentPath(workspace.path());

  const std::string message = refusalOf(input, "unit_cells_too_few", workspace.path());
  EXPECT_NE(message.find("minimum-image convention"), std::string::npos) << message;
  EXPECT_NE(message.find("[2, 2, 2]"), std::string::npos) << message;

  input["Systems"][0]["NumberOfUnitCells"] = nlohmann::json::array({2, 2, 2});
  EXPECT_EQ(refusalOf(input, "unit_cells_enough", workspace.path()), "");
}

// Without molecules only the framework interacts with itself, over the periodic images in a narrow cell, so a single
// unit cell narrower than twice the cut-off is accepted (a flexible framework minimized in its unit cell).
TEST(INPUT_READER, number_of_unit_cells_too_small_for_the_cut_off_is_accepted_without_components)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  nlohmann::json forceField = nlohmann::json::parse(input_reader_fixtures::kTmmcForceFieldJson);
  forceField["CutOffVDW"] = 20.0;
  workspace.write("force_field.json", forceField.dump(2));
  nlohmann::json input = readTMMCExample();
  input["SimulationType"] = "Minimization";
  for (const char* key : {"MacroStateUseBias", "MacroStateMinimumNumberOfMolecules", "MacroStateMaximumNumberOfMolecules"})
  {
    input["Systems"][0].erase(key);
  }
  input.erase("Components");
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_EQ(refusalOf(input, "unit_cells_no_components", workspace.path()), "");
}

TEST(INPUT_READER, box_narrower_than_twice_the_cut_off_is_refused)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = readNVTExample();
  input["Systems"][0]["BoxLengths"] = nlohmann::json::array({20.0, 30.0, 30.0});
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  ScopedCurrentPath currentPath(workspace.path());

  const std::string message = refusalOf(input, "box_too_small", workspace.path());
  EXPECT_NE(message.find("use a larger box"), std::string::npos) << message;
}

namespace
{
std::string dcTSTInputError(bool crossLinked)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kBoxForceFieldJson);
  nlohmann::json molecule = nlohmann::json::parse(molecule_fixtures::kMethaneJson);
  molecule["ReactiveSites"] = nlohmann::json::array({nlohmann::json::array({0, "X"})});
  workspace.write("methane.json", molecule.dump());

  nlohmann::json input = readNVTExample();
  input["SimulationType"] = "DynamicallyCorrectedTST";
  nlohmann::json& system = input["Systems"][0];
  system.erase("Ensemble");
  system.erase("ComputeMSD");
  system.erase("SampleMSDEvery");
  system.erase("WriteMSDEvery");
  system["dcTST"] = {{"TaggedComponent", "methane"},
                     {"BarrierPosition", {0.0, 0.5, 0.5}},
                     {"BarrierNormal", {1.0, 0.0, 0.0}},
                     {"LatticeDistance", 30.0}};
  input["Components"][0]["CreateNumberOfMolecules"] = 4;
  if (crossLinked)
  {
    system["CrossLinkBonds"] = nlohmann::json::array(
        {{{"Sites", {"X", "X"}}, {"Bond", nlohmann::json::array({"HARMONIC", {100.0, 3.8}})}}});
    system["InitialCrossLinks"] = nlohmann::json::array({{{0, 0, 0}, {0, 1, 0}}});
  }
  TemporaryInput temporary(std::move(input), "dctst_cross_links", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());
  try
  {
    InputReader reader(temporary.path().filename().string());
  }
  catch (const std::exception& error)
  {
    return error.what();
  }
  return {};
}
}  // namespace

// The tagged-molecule moves of dcTST leave the link energy out, while the trajectories include the link forces.
TEST(INPUT_READER, dctst_rejects_cross_links)
{
  EXPECT_EQ(dcTSTInputError(false).find("cross-link"), std::string::npos) << dcTSTInputError(false);
  EXPECT_NE(dcTSTInputError(true).find("cross-link"), std::string::npos) << dcTSTInputError(true);
}

namespace
{
constexpr std::string_view kCrossLinkMonomerJson = R"({
  "CriticalTemperature" : 190.6,
  "CriticalPressure" : 4599200.0,
  "AcentricFactor" : 0.011,
  "pseudoAtoms" : [["CH4", [0.0, 0.0, 0.0]]],
  "ReactiveSites" : [{"Atom": 0, "Type": "X", "Valence": 2}]
}
)";

constexpr std::string_view kCrossLinkMonomerWithBendJson = R"({
  "CriticalTemperature" : 190.6,
  "CriticalPressure" : 4599200.0,
  "AcentricFactor" : 0.011,
  "pseudoAtoms" : [["CH4", [0.0, 0.0, 0.0]]],
  "ReactiveSites" : [{"Atom": 0, "Type": "X", "Valence": 2, "LinkBend": ["HARMONIC", [0.0, 120.0]]}]
}
)";

nlohmann::json crossLinkInput()
{
  nlohmann::json input = readNVTExample();
  input["SimulationType"] = "MonteCarlo";
  // (the example samples the MSD, which a Monte Carlo reinsertion makes jump)
  input["Systems"][0].erase("ComputeMSD");
  input["Systems"][0]["CrossLinkBonds"] = {{{"Sites", {"X", "X"}}, {"Bond", {"HARMONIC", {1000.0, 1.5}}}}};
  input["Components"][0]["Name"] = "monomer";
  input["Components"][0]["CreateNumberOfMolecules"] = 4;
  input["Systems"][0]["CrossLinkFormationProbability"] = 0.5;
  return input;
}
}  // namespace

// A reactive site that can carry two links forms the bend between its partners: the bend has to be given.
TEST(INPUT_READER, cross_link_site_with_valence_above_one_needs_a_link_bend)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  workspace.write("monomer.json", kCrossLinkMonomerJson);
  TemporaryInput temporary(crossLinkInput(), "cross_link_valence", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  try
  {
    InputReader reader(temporary.path().filename().string());
    FAIL() << "expected InputReader to reject a valence-2 site without a 'LinkBend'";
  }
  catch (const std::runtime_error& error)
  {
    const std::string message = error.what();
    EXPECT_NE(message.find("LinkBend"), std::string::npos) << message;
    EXPECT_NE(message.find("valence 2"), std::string::npos) << message;
  }
}

TEST(INPUT_READER, cross_link_site_with_valence_above_one_and_a_link_bend_is_accepted)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  workspace.write("monomer.json", kCrossLinkMonomerWithBendJson);
  TemporaryInput temporary(crossLinkInput(), "cross_link_valence_bend", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_EQ(reader.systems.size(), 1uz);
  ASSERT_EQ(reader.systems[0].components.size(), 1uz);
  ASSERT_EQ(reader.systems[0].components[0].reactiveSites.size(), 1uz);
  EXPECT_EQ(reader.systems[0].components[0].reactiveSites[0].valence, 2uz);
  EXPECT_TRUE(reader.systems[0].components[0].reactiveSites[0].linkBend.has_value());
}

// The electric field of the induced-dipole model does not exclude the pairs a bond between molecules excludes.
TEST(INPUT_READER, cross_links_and_polymerization_reject_polarization)
{
  for (const bool polymerization : {false, true})
  {
    TemporaryDirectory workspace = makeBoxMdWorkspace();
    workspace.write("monomer.json", kCrossLinkMonomerWithBendJson);
    nlohmann::json input = crossLinkInput();
    input["Systems"][0]["ComputePolarization"] = true;
    if (polymerization)
    {
      input["Systems"][0].erase("CrossLinkBonds");
      input["Systems"][0].erase("CrossLinkFormationProbability");
      input["Systems"][0]["Polymerization"] = {{"StartCycle", 0}};
    }
    TemporaryInput temporary(std::move(input), polymerization ? "polymerization_polarization" : "cross_link_polarization",
                             workspace.path());
    ScopedCurrentPath currentPath(workspace.path());

    try
    {
      InputReader reader(temporary.path().filename().string());
      FAIL() << "expected InputReader to reject polarization with bonds between molecules (polymerization: "
             << polymerization << ")";
    }
    catch (const std::runtime_error& error)
    {
      const std::string message = error.what();
      EXPECT_NE(message.find("polarization is not supported for bonds between molecules"), std::string::npos)
          << message;
      EXPECT_NE(message.find(polymerization ? "'Polymerization'" : "'CrossLinkBonds'"), std::string::npos) << message;
    }
  }
}

TEST(INPUT_READER, gibbs_transfers_and_reactions_require_full_ewald_with_polarization)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  for (const bool systemMove : {false, true})
  {
    nlohmann::json input = readTMMCExample();
    input["Systems"][0]["ChargeMethod"] = "None";
    input["Systems"][0]["ComputePolarization"] = true;
    if (systemMove)
    {
      input["Systems"][0]["ReactionCBMCProbability"] = 1.0;
    }
    else
    {
      input["Components"][0]["GibbsSwapCBMCProbability"] = 1.0;
    }
    TemporaryInput temporary(std::move(input), systemMove ? "reaction_polarization" : "gibbs_polarization",
                             workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    try
    {
      InputReader reader(temporary.path().filename().string());
      FAIL() << "expected the reader to refuse the move with polarization";
    }
    catch (const std::runtime_error& error)
    {
      const std::string message = error.what();
      EXPECT_NE(message.find("does not support polarization"), std::string::npos) << message;
      EXPECT_NE(message.find(systemMove ? "Reaction" : "Gibbs"), std::string::npos) << message;
    }
  }
}

TEST(INPUT_READER, rejects_an_unknown_or_non_string_use_charges_from)
{
  // a 'UseChargesFrom' that matched none of the three values, or was not a string, fell back to the pseudo-atom
  // charges without a word, which in a charge-equilibration set-up are all zero
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json misspelt = readTMMCExample();
  misspelt["Systems"][0]["UseChargesFrom"] = "Charge_Equilibration";
  const std::string misspeltMessage = refusalOf(std::move(misspelt), "charges_from_misspelt", workspace.path());
  EXPECT_NE(misspeltMessage.find("unknown 'UseChargesFrom' 'Charge_Equilibration'"), std::string::npos)
      << misspeltMessage;

  nlohmann::json number = readTMMCExample();
  number["Systems"][0]["UseChargesFrom"] = 2;
  const std::string numberMessage = refusalOf(std::move(number), "charges_from_number", workspace.path());
  EXPECT_NE(numberMessage.find("'UseChargesFrom' must be a string"), std::string::npos) << numberMessage;

  // the accepted values, in any case, including all PACMAN models and the legacy misspelling
  for (const std::string_view accepted :
       {"CIF_File", "cif_file", "PseudoAtoms", "PsuedoAtoms", "PACMAN", "pacman", "PACMAN_DDEC6", "PACMAN-DDEC6",
        "PACMAN_Bader", "PACMAN-Bader", "PACMAN_CM5", "PACMAN-CM5", "PACMAN_REPEAT", "PACMAN-REPEAT"})
  {
    nlohmann::json input = readTMMCExample();
    input["Systems"][0]["UseChargesFrom"] = accepted;
    EXPECT_EQ(refusalOf(std::move(input), "charges_from_accepted", workspace.path()), "") << accepted;
  }

  for (const std::string_view model : {"DDEC6", "Bader", "CM5", "REPEAT", "bader", "repeat"})
  {
    nlohmann::json input = readTMMCExample();
    input["Systems"][0]["UseChargesFrom"] = "PACMAN";
    input["Systems"][0]["PACMANChargeType"] = model;
    EXPECT_EQ(refusalOf(std::move(input), "pacman_charge_type_accepted", workspace.path()), "") << model;
  }

  nlohmann::json orphanModel = readTMMCExample();
  orphanModel["Systems"][0]["UseChargesFrom"] = "CIF_File";
  orphanModel["Systems"][0]["PACMANChargeType"] = "DDEC6";
  const std::string orphanMessage = refusalOf(std::move(orphanModel), "pacman_orphan", workspace.path());
  EXPECT_NE(orphanMessage.find("requires 'UseChargesFrom' to select PACMAN"), std::string::npos) << orphanMessage;

  nlohmann::json conflictingModel = readTMMCExample();
  conflictingModel["Systems"][0]["UseChargesFrom"] = "PACMAN_Bader";
  conflictingModel["Systems"][0]["PACMANChargeType"] = "CM5";
  const std::string conflictMessage = refusalOf(std::move(conflictingModel), "pacman_conflict", workspace.path());
  EXPECT_NE(conflictMessage.find("conflicting 'UseChargesFrom'"), std::string::npos) << conflictMessage;

  nlohmann::json unknownModel = readTMMCExample();
  unknownModel["Systems"][0]["UseChargesFrom"] = "PACMAN";
  unknownModel["Systems"][0]["PACMANChargeType"] = "Mulliken";
  const std::string unknownModelMessage = refusalOf(std::move(unknownModel), "pacman_unknown", workspace.path());
  EXPECT_NE(unknownModelMessage.find("unknown 'PACMANChargeType' 'Mulliken'"), std::string::npos)
      << unknownModelMessage;
}

// A per-system 'ForceField' names the directory of that system's force field (there need not be a top-level one),
// and the components are built with the force field of their system: a per-system 'ChargeMethod' of 'None' leaves
// them without intramolecular Coulomb pairs.
TEST(INPUT_READER, per_system_force_field_and_charge_method_reach_the_components)
{
  TemporaryDirectory workspace;
  std::filesystem::create_directories(workspace.path() / "ff");
  {
    std::ofstream stream(workspace.path() / "ff" / "force_field.json");
    stream << input_reader_fixtures::kBoxForceFieldJson;
  }
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["Systems"][0]["ForceField"] = "ff";
  input["Systems"][0]["ChargeMethod"] = "None";
  TemporaryInput temporary(std::move(input), "per_system_force_field", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_EQ(reader.systems.size(), 1uz);
  EXPECT_FALSE(reader.systems[0].forceField.useCharge);
  ASSERT_EQ(reader.systems[0].components.size(), 1uz);
  EXPECT_FALSE(reader.systems[0].components[0].intraMolecularPotentials.implicitParameters.useCharge);
}

namespace
{
// Points RASPA_DIR at a directory for the lifetime of the object, and puts the previous value back.
class ScopedRaspaDirectory
{
 public:
  explicit ScopedRaspaDirectory(const std::filesystem::path& path)
  {
    if (const char* value = std::getenv("RASPA_DIR")) original_ = value;
    set(path.string().c_str());
  }

  ~ScopedRaspaDirectory() { set(original_.has_value() ? original_->c_str() : nullptr); }

 private:
  static void set(const char* value)
  {
#if defined(_WIN32)
    _putenv_s("RASPA_DIR", value == nullptr ? "" : value);
#else
    if (value == nullptr)
      unsetenv("RASPA_DIR");
    else
      setenv("RASPA_DIR", value, 1);
#endif
  }

  std::optional<std::string> original_;
};

// The NVT box example without the molecule file and the force field in the working directory: they are installed
// under 'install/share/raspa3' of the workspace, which RASPA_DIR points at.
TemporaryDirectory makeInstalledDefinitionsWorkspace()
{
  TemporaryDirectory dir;
  dir.write("install/share/raspa3/molecules/example_definitions/methane.json", molecule_fixtures::kMethaneJson);
  dir.write("install/share/raspa3/forcefields/example_molecule_forcefield/force_field.json",
            input_reader_fixtures::kBoxForceFieldJson);
  return dir;
}
}  // namespace

// 'MoleculeDefinition' and 'ForceField' find the installed definitions in RASPA_DIR/share/raspa3 (the molecule was
// looked up as RASPA_DIR/methane.json, 'MoleculeDefinition' was ignored).
TEST(INPUT_READER, molecule_definition_and_force_field_are_found_in_the_installed_share_directory)
{
  TemporaryDirectory workspace = makeInstalledDefinitionsWorkspace();
  nlohmann::json input = readNVTExample();
  input["ForceField"] = "example_molecule_forcefield";
  input["Components"][0]["MoleculeDefinition"] = "example_definitions";
  TemporaryInput temporary(std::move(input), "installed_definitions", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());
  ScopedRaspaDirectory raspaDirectory(workspace.path() / "install");

  InputReader reader(temporary.path().filename().string());
  ASSERT_EQ(reader.systems[0].components.size(), 1uz);
  EXPECT_EQ(reader.systems[0].components[0].name, "methane");
  EXPECT_FALSE(reader.systems[0].components[0].definedAtoms.empty());
}

// A 'MoleculeDefinition' directory in the working directory is looked in before the installed one.
TEST(INPUT_READER, molecule_definition_is_a_directory_in_the_working_directory)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", input_reader_fixtures::kBoxForceFieldJson);
  workspace.write("my_molecules/methane.json", molecule_fixtures::kMethaneJson);
  nlohmann::json input = readNVTExample();
  input["Components"][0]["MoleculeDefinition"] = "my_molecules";
  TemporaryInput temporary(std::move(input), "local_definitions", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_EQ(reader.systems[0].components.size(), 1uz);
  EXPECT_FALSE(reader.systems[0].components[0].definedAtoms.empty());
}

TEST(INPUT_READER, missing_molecule_definition_and_force_field_name_the_paths_that_were_tried)
{
  TemporaryDirectory workspace = makeInstalledDefinitionsWorkspace();
  workspace.write("force_field.json", input_reader_fixtures::kBoxForceFieldJson);
  ScopedCurrentPath currentPath(workspace.path());
  ScopedRaspaDirectory raspaDirectory(workspace.path() / "install");

  nlohmann::json input = readNVTExample();
  input["Components"][0]["MoleculeDefinition"] = "other_definitions";
  std::string message = refusalOf(input, "missing_definition", workspace.path());
  EXPECT_NE(message.find("'MoleculeDefinition' 'other_definitions'"), std::string::npos) << message;
  EXPECT_NE(message.find("share/raspa3/molecules/other_definitions/methane.json"), std::string::npos) << message;

  input = readNVTExample();
  input["ForceField"] = "other_forcefield";
  message = refusalOf(input, "missing_force_field", workspace.path());
  EXPECT_NE(message.find("force field 'other_forcefield' not found"), std::string::npos) << message;
  EXPECT_NE(message.find("share/raspa3/forcefields/other_forcefield/force_field.json"), std::string::npos) << message;
}

// 'NumberOfTrialMolecules' survives the construction of the component, and an integer JSON number is a valid value
// for a floating-point option such as 'TimeStep'.
TEST(INPUT_READER, number_of_trial_molecules_and_integer_valued_floats_are_read)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["Systems"][0]["TimeStep"] = 1;
  input["Components"][0]["NumberOfTrialMolecules"] = 7;
  TemporaryInput temporary(std::move(input), "trial_molecules", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_EQ(reader.systems[0].components[0].numberOfTrialMolecules, 7uz);
  EXPECT_DOUBLE_EQ(reader.systems[0].timeStep, 1.0);
}

// A 'StartingBead' given in the input reroots the growth graph of the component at that bead.
TEST(INPUT_READER, starting_bead_override_reroots_the_fragment_graph)
{
  TemporaryDirectory workspace;
  nlohmann::json forceField = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
  forceField["PseudoAtoms"][0]["name"] = "CH3";
  forceField["PseudoAtoms"].push_back(forceField["PseudoAtoms"][0]);
  forceField["PseudoAtoms"][1]["name"] = "CH2";
  forceField["SelfInteractions"][0]["name"] = "CH3";
  forceField["SelfInteractions"].push_back(forceField["SelfInteractions"][0]);
  forceField["SelfInteractions"][1]["name"] = "CH2";
  workspace.write("force_field.json", forceField.dump(2));
  workspace.write("propane.json", molecule_fixtures::kPropaneJson);
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["Components"][0]["Name"] = "propane";
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Components"][0]["StartingBead"] = 2;
  TemporaryInput temporary(std::move(input), "starting_bead", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  const Component& propane = reader.systems[0].components[0];
  EXPECT_EQ(propane.startingBead, 2uz);
  ASSERT_EQ(propane.fragmentGraph.atomFragmentIds.size(), 3uz);
  EXPECT_EQ(propane.fragmentGraph.rootFragment, propane.fragmentGraph.atomFragmentIds[2]);
}

// The evolution and binary-restart options are known options, and 'WriteVolumeEvolutionEvery' is read.
TEST(INPUT_READER, evolution_and_binary_restart_options_pass_validation)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["BinaryRestartFileName"] = "restart_data.bin";
  input["Systems"][0]["ComputeNumberOfMoleculesEvolution"] = true;
  input["Systems"][0]["SampleNumberOfMoleculesEvolutionEvery"] = 7;
  input["Systems"][0]["WriteNumberOfMoleculesEvolutionEvery"] = 9;
  input["Systems"][0]["ComputeVolumeEvolution"] = true;
  input["Systems"][0]["SampleVolumeEvolutionEvery"] = 3;
  input["Systems"][0]["WriteVolumeEvolutionEvery"] = 11;
  TemporaryInput temporary(std::move(input), "evolution_options", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_TRUE(reader.systems[0].propertyVolumeEvolution.has_value());
  EXPECT_EQ(reader.systems[0].propertyVolumeEvolution->sampleEvery, 3uz);
  ASSERT_TRUE(reader.systems[0].propertyVolumeEvolution->writeEvery.has_value());
  EXPECT_EQ(*reader.systems[0].propertyVolumeEvolution->writeEvery, 11uz);
}

// An empty list where a per-system list is expected is an input error, not an out-of-bounds read.
TEST(INPUT_READER, an_empty_per_system_list_is_rejected)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["Components"][0]["MolFraction"] = nlohmann::json::array();
  TemporaryInput temporary(std::move(input), "empty_list", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(InputReader reader(temporary.path().filename().string()), std::runtime_error);
}

TEST(INPUT_READER, charge_only_guest_polarization_requires_full_ewald)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  for (const auto* driver : {"MonteCarlo", "MolecularDynamics", "MolecularDynamicsSpatialDecomposition"})
  {
    SCOPED_TRACE(driver);
    auto input = readNVTExample();
    input["SimulationType"] = driver;
    auto& box = input["Systems"][0];
    box.erase("ComputeMSD");
    box["ComputeRDF"] = true;
    box["ComputePolarization"] = true;
    box["UseEwaldGuestPolarization"] = true;
    box["OmitInterPolarization"] = false;
    box["ChargeMethod"] = "Ewald";
    TemporaryInput valid(input, "charges", workspace.path());
    InputReader reader(valid.path().filename().string());
    ASSERT_FALSE(reader.systems.front().hasBondDipoles());
    EXPECT_TRUE(reader.systems.front().forceField.useEwaldGuestPolarization);
    box["ChargeMethod"] = "None";
    TemporaryInput invalid(input, "no_ewald", workspace.path());
    EXPECT_THROW(InputReader(invalid.path().filename().string()), std::runtime_error);
  }
}

TEST(INPUT_READER, molecular_dynamics_refuses_external_fields)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  struct Case
  {
    std::string simulationType;
    std::string key;
    std::string feature;
  };
  for (const Case& testCase : {Case{"MolecularDynamics", "ExternalField", "external field"},
                               Case{"ParallelTemperingMolecularDynamics", "ExternalField", "external field"}})
  {
    SCOPED_TRACE(testCase.simulationType + " " + testCase.key);
    nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
    input["SimulationType"] = testCase.simulationType;
    input["Systems"][0][testCase.key] = true;
    if (testCase.simulationType == "ParallelTemperingMolecularDynamics")
    {
      input["Systems"][0]["ExternalTemperatures"] = {300.0, 330.0};
    }
    TemporaryInput temporary(std::move(input), "md_refuses_" + testCase.key, workspace.path());
    try
    {
      InputReader reader(temporary.path().filename().string());
      ADD_FAILURE() << "the input was accepted";
    }
    catch (const std::runtime_error& error)
    {
      EXPECT_NE(std::string(error.what()).find(testCase.feature), std::string::npos) << error.what();
    }
  }
}

// A Monte Carlo box with two swappable methane components (the second loaded under another name) at 250 K.
nlohmann::json chemicalPotentialMixtureInput()
{
  nlohmann::json input = readNVTExample();
  input["SimulationType"] = "MonteCarlo";
  input["Systems"][0].erase("Ensemble");
  // (the example samples the MSD, which follows the molecules by index: not with an insertion move)
  input["Systems"][0].erase("ComputeMSD");
  input["Systems"][0]["ExternalTemperature"] = 250.0;
  input["Components"][0]["SwapProbability"] = 1.0;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  input["Components"][1] = input["Components"][0];
  input["Components"][1]["Name"] = "methane-b";
  input["Components"][1]["FileName"] = "methane.json";
  return input;
}

// A component 'ChemicalPotential' mu_i imposes beta*f_i = exp(beta*mu_i) on the swap acceptance of that component:
// the reservoir becomes the ideal-gas mixture P = sum_i f_i, y_i = f_i / P, with fugacity coefficients of 1 rather
// than the Peng-Robinson value or a given 'MolFraction'.
TEST(INPUT_READER, component_chemical_potentials_set_each_fugacity_to_exp_beta_mu)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = chemicalPotentialMixtureInput();
  const double temperature = 250.0;
  const std::array<double, 2> betaMu{-15.0, -12.5};
  input["Components"][0]["ChemicalPotential"] = betaMu[0] * Units::KB * temperature;
  input["Components"][0]["MolFraction"] = 0.9;
  input["Components"][1]["ChemicalPotential"] = nlohmann::json::array({betaMu[1] * Units::KB * temperature});
  TemporaryInput temporary(std::move(input), "chemical_potential", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  const System& system = reader.systems[0];
  ASSERT_EQ(system.components.size(), 2uz);
  for (std::size_t i = 0; i != 2; ++i)
  {
    const Component& component = system.components[i];
    ASSERT_TRUE(component.fugacityCoefficient.has_value());
    EXPECT_DOUBLE_EQ(component.fugacityCoefficient.value(), 1.0);
    const double betaFugacity =
        system.beta * component.fugacityCoefficient.value() * component.molFraction * system.pressure;
    EXPECT_NEAR(std::log(betaFugacity), betaMu[i], 1e-10) << "component " << i;
  }
  EXPECT_NEAR(system.beta * system.pressure, std::exp(betaMu[0]) + std::exp(betaMu[1]),
              1e-12 * std::exp(betaMu[1]));
}

TEST(INPUT_READER, component_chemical_potential_refuses_an_external_pressure)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = chemicalPotentialMixtureInput();
  input["Systems"][0]["ExternalPressure"] = 1.0e5;
  input["Components"][0]["ChemicalPotential"] = -3000.0;
  input["Components"][1]["ChemicalPotential"] = -3000.0;
  TemporaryInput temporary(std::move(input), "chemical_potential_pressure", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(
      {
        InputReader reader(temporary.path().filename().string());
        static_cast<void>(reader);
      },
      std::runtime_error);
}

// the system renormalizes the mole fractions over all swappable components, so a swappable component without a
// chemical potential would pull the others away from theirs
TEST(INPUT_READER, component_chemical_potential_is_required_on_every_swappable_component)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = chemicalPotentialMixtureInput();
  input["Components"][0]["ChemicalPotential"] = -3000.0;
  TemporaryInput temporary(std::move(input), "chemical_potential_partial", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(
      {
        InputReader reader(temporary.path().filename().string());
        static_cast<void>(reader);
      },
      std::runtime_error);
}

TEST(INPUT_READER, chemical_potential_is_not_a_system_option)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = chemicalPotentialMixtureInput();
  input["Systems"][0]["ChemicalPotential"] = -3000.0;
  TemporaryInput temporary(std::move(input), "chemical_potential_system", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  EXPECT_THROW(
      {
        InputReader reader(temporary.path().filename().string());
        static_cast<void>(reader);
      },
      std::runtime_error);
}

// The Gibbs moves pair a box with a neighbouring box: a single system has none (the volume exchange then scaled the
// one box twice and a rejection restored the trial box), the two boxes share one temperature, and the volume
// exchange scales molecules and not a framework.
TEST(INPUT_READER, gibbs_moves_need_a_second_box_at_the_same_temperature)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  auto gibbsInput = [](std::size_t numberOfSystems, double secondTemperature)
  {
    nlohmann::json input = readNVTExample();
    input["SimulationType"] = "MonteCarlo";
    input["Systems"][0].erase("Ensemble");
    // (the example samples the MSD, which a Monte Carlo reinsertion makes jump)
    input["Systems"][0].erase("ComputeMSD");
    input["Systems"][0]["GibbsVolumeMoveProbability"] = 0.1;
    if (numberOfSystems == 2)
    {
      input["Systems"][1] = input["Systems"][0];
      input["Systems"][1]["ExternalTemperature"] = secondTemperature;
      input["Components"][0]["CreateNumberOfMolecules"] = nlohmann::json::array({10, 10});
    }
    return input;
  };
  auto read = [&](nlohmann::json input, std::string_view suffix)
  {
    TemporaryInput temporary(std::move(input), suffix, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    InputReader reader(temporary.path().filename().string());
    return reader.systems.size();
  };

  auto expectRefusal = [&](nlohmann::json input, std::string_view suffix, std::string_view message)
  {
    try
    {
      static_cast<void>(read(std::move(input), suffix));
      ADD_FAILURE() << "accepted, expected '" << message << "'";
    }
    catch (const std::runtime_error& error)
    {
      EXPECT_NE(std::string(error.what()).find(message), std::string::npos) << error.what();
    }
  };
  expectRefusal(gibbsInput(1, 300.0), "gibbs_single", "needs a second system");
  expectRefusal(gibbsInput(2, 350.0), "gibbs_temperatures", "different temperatures");
  EXPECT_EQ(read(gibbsInput(2, 300.0), "gibbs_pair"), 2uz);
}

// The conventional Gibbs CFCMC moves keep a fractional molecule in each box on one shared lambda, which pairs two
// boxes only: among three, a box crossed a boundary of the lambda grid while its partner did not, and a molecule
// was created or destroyed.
TEST(INPUT_READER, conventional_gibbs_cfcmc_needs_exactly_two_boxes)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  auto gibbsInput = [](std::size_t numberOfSystems, std::size_t numberOfLambdaBins, std::string_view keyword)
  {
    nlohmann::json input = readNVTExample();
    input["SimulationType"] = "MonteCarlo";
    input["NumberOfLambdaBins"] = numberOfLambdaBins;
    input["Systems"][0].erase("Ensemble");
    // (the example samples the MSD, which follows the molecules by index: not with an insertion move)
    input["Systems"][0].erase("ComputeMSD");
    std::vector<std::size_t> created;
    for (std::size_t i = 0; i != numberOfSystems; ++i)
    {
      input["Systems"][i] = input["Systems"][0];
      created.push_back(10);
    }
    input["Components"][0]["CreateNumberOfMolecules"] = created;
    input["Components"][0][std::string(keyword)] = 1.0;
    return input;
  };
  auto refusal = [&](nlohmann::json input, std::string_view suffix) -> std::string
  {
    TemporaryInput temporary(std::move(input), suffix, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    try
    {
      InputReader reader(temporary.path().filename().string());
    }
    catch (const std::runtime_error& error)
    {
      return error.what();
    }
    return {};
  };
  for (std::string_view keyword : {"GibbsConventionalCFCMCProbability", "GibbsConventionalCBCFCMCProbability"})
  {
    SCOPED_TRACE(std::string(keyword));
    EXPECT_NE(refusal(gibbsInput(3, 21, keyword), "gibbs_conventional_three").find("needs exactly two systems"),
              std::string::npos);
    EXPECT_EQ(refusal(gibbsInput(2, 1, keyword), "gibbs_conventional_one_bin"), std::string{});
    EXPECT_EQ(refusal(gibbsInput(2, 21, keyword), "gibbs_conventional_pair"), std::string{});
  }
}

// The Gibbs volume move of a system scales its neighbour as well. Given on the first box only, the refusal of an
// automatic Coulomb cut-off under a finite-cutoff charge method (the self energy of the transferred charged
// molecules then follows the box) looked at the second box's own probability and let the pair through.
TEST(INPUT_READER, gibbs_volume_of_the_partner_box_is_refused_with_an_automatic_coulomb_cut_off)
{
  TemporaryDirectory workspace;
  std::string forceField(input_reader_fixtures::kBoxForceFieldJson);
  const std::string uncharged = "\"charge\" :  0.0";
  ASSERT_NE(forceField.find(uncharged), std::string::npos);
  forceField.replace(forceField.find(uncharged), uncharged.size(), "\"charge\" :  0.5");
  const std::string mixingRule = "\"MixingRule\"";
  ASSERT_NE(forceField.find(mixingRule), std::string::npos);
  forceField.insert(forceField.find(mixingRule), "\"CutOffCoulomb\" : \"auto\",\n  ");
  workspace.write("force_field.json", forceField);
  workspace.write("methane.json", molecule_fixtures::kMethaneJson);
  ScopedCurrentPath currentPath(workspace.path());

  auto gibbsInput = [](std::string_view secondChargeMethod)
  {
    nlohmann::json input = readNVTExample();
    input["SimulationType"] = "MonteCarlo";
    input["Systems"][0].erase("Ensemble");
    input["Systems"][0].erase("ComputeMSD");
    input["Systems"][1] = input["Systems"][0];
    input["Systems"][0]["GibbsVolumeMoveProbability"] = 0.1;
    input["Systems"][1]["ChargeMethod"] = std::string(secondChargeMethod);
    input["Components"][0]["GibbsSwapCBMCProbability"] = 0.5;
    input["Components"][0]["CreateNumberOfMolecules"] = nlohmann::json::array({10, 10});
    return input;
  };
  EXPECT_NE(refusalOf(gibbsInput("Wolf"), "gibbs_volume_partner_wolf", workspace.path()).find("automatic Coulomb"),
            std::string::npos);
}

// The swap of replica-exchange molecular dynamics is the canonical one: a replica without a thermostat keeps the
// energy it started with between the swaps and is at no temperature of the ladder.
TEST(INPUT_READER, replica_exchange_molecular_dynamics_needs_a_thermostat)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  for (std::string_view ensemble : {"NVE", "NVT"})
  {
    SCOPED_TRACE(std::string(ensemble));
    nlohmann::json input = readNVTExample();
    input["SimulationType"] = "ParallelTemperingMolecularDynamics";
    input["Systems"][0]["Ensemble"] = std::string(ensemble);
    input["Systems"][0]["ExternalTemperatures"] = {300.0, 330.0};
    TemporaryInput temporary(std::move(input), "remd_" + std::string(ensemble), workspace.path());
    std::string message;
    try
    {
      InputReader reader(temporary.path().filename().string());
    }
    catch (const std::runtime_error& error)
    {
      message = error.what();
    }
    if (ensemble == "NVE")
    {
      EXPECT_NE(message.find("needs the 'Ensemble' value 'NVT'"), std::string::npos) << message;
    }
    else
    {
      EXPECT_EQ(message, std::string{});
    }
  }
}

// The Monte Carlo moves are drawn per component, with the system moves merged into the component tables: a system
// without components ran zero steps per cycle, so its volume moves never happened. It is refused instead.
TEST(INPUT_READER, system_moves_without_components_are_refused)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = readNVTExample();
  input["SimulationType"] = "MonteCarlo";
  input["Systems"][0].erase("Ensemble");
  input["Systems"][0]["ExternalPressure"] = 1.0e5;
  input["Systems"][0]["VolumeMoveProbability"] = 1.0;
  input["Components"] = nlohmann::json::array();
  TemporaryInput temporary(std::move(input), "no_components", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  try
  {
    InputReader reader(temporary.path().filename().string());
    ADD_FAILURE() << "a system with volume moves and no components was accepted";
  }
  catch (const std::runtime_error& error)
  {
    EXPECT_NE(std::string(error.what()).find("no components"), std::string::npos) << error.what();
  }
}

// A negative count no longer wraps to a huge unsigned value, an unknown unit system no longer silently keeps the
// default, and an unknown force-field mixing rule no longer falls back to Lorentz-Berthelot: each is refused.
TEST(INPUT_READER_MD, rejects_negative_counts_unknown_units_and_unknown_mixing_rules)
{
  const auto expectRejected = [](nlohmann::json input, std::string_view forceField, std::string_view suffix)
  {
    TemporaryDirectory workspace = makeBoxMdWorkspace();
    workspace.write("force_field.json", forceField);
    TemporaryInput temporary(std::move(input), suffix, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    EXPECT_THROW(
        {
          InputReader reader(temporary.path().filename().string());
          static_cast<void>(reader);
        },
        std::runtime_error)
        << suffix;
  };

  nlohmann::json negativeCount = readNVTExample();
  negativeCount["Components"][0]["CreateNumberOfMolecules"] = -1;
  expectRejected(std::move(negativeCount), input_reader_fixtures::kBoxForceFieldJson, "negative_count");

  nlohmann::json unknownUnits = readNVTExample();
  unknownUnits["Units"] = "SI";
  expectRejected(std::move(unknownUnits), input_reader_fixtures::kBoxForceFieldJson, "unknown_units");

  nlohmann::json forceField = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
  forceField["MixingRule"] = "Geometric-Average";
  expectRejected(readNVTExample(), forceField.dump(2), "unknown_mixing_rule");
}

// Every family of CFCMC moves has a lambda, a bias and a bias file of its own. 'LambdaBiasFileName' was read into the
// one of the grand-canonical swap whatever the moves of the component, relative to the working directory, and a value
// that is no name was passed over.
TEST(INPUT_READER, a_lambda_bias_file_goes_to_the_lambda_that_the_moves_follow)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  workspace.write("bias.json", R"({"bias" : [0.0, 1.0, 2.0, 3.0, 4.0]})");
  workspace.write("other.json", R"({"bias" : [4.0, 3.0, 2.0, 1.0, 0.0]})");
  workspace.write("nothing.json", R"({"loading" : [4.0, 3.0]})");
  ScopedCurrentPath currentPath(workspace.path());

  const auto boxInput = [](std::size_t numberOfSystems, std::size_t numberOfComponents)
  {
    nlohmann::json input = readNVTExample();
    input["SimulationType"] = "MonteCarlo";
    input["NumberOfLambdaBins"] = 5;
    for (const char* key : {"Ensemble", "ComputeMSD", "SampleMSDEvery", "WriteMSDEvery"})
      input["Systems"][0].erase(key);
    input["Systems"][0]["ExternalPressure"] = 1.0e6;
    std::vector<std::size_t> created(numberOfSystems, 4);
    for (std::size_t i = 1; i < numberOfSystems; ++i) input["Systems"][i] = input["Systems"][0];
    input["Components"][0]["CreateNumberOfMolecules"] = created;
    if (numberOfComponents == 2)
    {
      input["Components"][0]["PairComponent"] = 1;
      input["Components"][0]["MaximumPairDistance"] = 5.0;
      input["Components"][1] = input["Components"][0];
      input["Components"][1]["PairComponent"] = 0;
      input["Components"][1]["Name"] = "partner";
      input["Components"][1]["FileName"] = "methane.json";
    }
    return input;
  };
  const auto read = [&](const nlohmann::json& input)
  {
    TemporaryInput temporary(input, "lambda_bias", workspace.path());
    return InputReader(temporary.path().filename().string()).systems;
  };
  const auto refusal = [&](const nlohmann::json& input) { return refusalOf(input, "lambda_bias", workspace.path()); };
  const std::vector<double> zero(5, 0.0), bias{0.0, 1.0, 2.0, 3.0, 4.0}, other{4.0, 3.0, 2.0, 1.0, 0.0};

  {
    nlohmann::json input = boxInput(1, 1);
    input["Components"][0]["CFCMC_SwapProbability"] = 1.0;
    input["Components"][0]["LambdaBiasFileName"] = "bias.json";
    EXPECT_EQ(read(input)[0].components[0].lambdaGC.biasFactor, bias);
    // (no file, a file without a bias, and no name)
    input["Components"][0]["LambdaBiasFileName"] = "missing.json";
    EXPECT_NE(refusal(input).find("missing.json"), std::string::npos);
    input["Components"][0]["LambdaBiasFileName"] = "nothing.json";
    EXPECT_NE(refusal(input).find("nothing.json"), std::string::npos);
    for (const nlohmann::json& value :
         {nlohmann::json(5), nlohmann::json(true), nlohmann::json::array(), nlohmann::json::object()})
    {
      input["Components"][0]["LambdaBiasFileName"] = value;
      EXPECT_NE(refusal(input).find("LambdaBiasFileName"), std::string::npos) << value.dump();
    }
  }
  {
    nlohmann::json input = boxInput(2, 1);
    input["Components"][0]["GibbsConventionalCFCMCProbability"] = 1.0;
    input["Components"][0]["LambdaBiasFileName"] = nlohmann::json::array({"bias.json", "other.json"});
    const std::vector<System> systems = read(input);
    EXPECT_EQ(systems[0].components[0].lambdaGibbs.biasFactor, bias);
    EXPECT_EQ(systems[1].components[0].lambdaGibbs.biasFactor, other);
    EXPECT_EQ(systems[0].components[0].lambdaGC.biasFactor, zero);

    // two lambdas: the file is for one of them by name
    input["Components"][0]["CFCMC_SwapProbability"] = 1.0;
    EXPECT_NE(refusal(input).find("more than one lambda"), std::string::npos) << refusal(input);
    input["Components"][0]["LambdaBiasFileName"] = {{"CFCMC_Gibbs", "bias.json"}, {"cfcmc", "other.json"}};
    const std::vector<System> named = read(input);
    EXPECT_EQ(named[1].components[0].lambdaGibbs.biasFactor, bias);
    EXPECT_EQ(named[1].components[0].lambdaGC.biasFactor, other);
    input["Components"][0]["LambdaBiasFileName"] = {{"CFCMC_PairSwap", "bias.json"}};
    EXPECT_NE(refusal(input).find("CFCMC_PairSwap"), std::string::npos);
  }
  {
    nlohmann::json input = boxInput(1, 2);
    input["Components"][0]["CFCMC_PairSwapProbability"] = 1.0;
    input["Components"][0]["LambdaBiasFileName"] = "bias.json";
    const std::vector<System> systems = read(input);
    EXPECT_EQ(systems[0].components[0].lambdaPairSwap.biasFactor, bias);
    EXPECT_EQ(systems[0].components[0].lambdaGC.biasFactor, zero);
    // the second ion follows the lambda of the first
    input["Components"][0].erase("LambdaBiasFileName");
    input["Components"][1]["LambdaBiasFileName"] = "bias.json";
    EXPECT_NE(refusal(input).find("partner"), std::string::npos) << refusal(input);
  }
  for (const char* move : {"ReactionConventionalCFCMCProbability", "ReactionCFCMCProbability"})
  {
    // the fractional molecules of a reaction follow the lambda of the reaction
    nlohmann::json input = boxInput(1, 2);
    for (std::size_t i : {0, 1})
    {
      input["Components"][i].erase("PairComponent");
      input["Components"][i].erase("MaximumPairDistance");
      input["Components"][i]["LnPartitionFunction"] = 1.0;
    }
    input["Systems"][0][move] = 1.0;
    nlohmann::json reaction;
    reaction["Reactants"] = std::vector<std::size_t>{1, 0};
    reaction["Products"] = std::vector<std::size_t>{0, 1};
    input["Systems"][0]["Reactions"] = nlohmann::json::array({reaction});
    EXPECT_NO_THROW(read(input)) << move;
    input["Components"][1]["LambdaBiasFileName"] = "bias.json";
    EXPECT_NE(refusal(input).find("lambda of a reaction"), std::string::npos) << move << ": " << refusal(input);
  }

  // a name is taken from the directory of the input file
  std::filesystem::create_directory(workspace.path() / "elsewhere");
  nlohmann::json input = boxInput(1, 1);
  input["Components"][0]["CFCMC_SwapProbability"] = 1.0;
  input["Components"][0]["LambdaBiasFileName"] = "bias.json";
  input["Components"][0]["FileName"] = (workspace.path() / "methane.json").string();
  TemporaryInput temporary(input, "lambda_bias", workspace.path());
  std::filesystem::copy_file("force_field.json", workspace.path() / "elsewhere" / "force_field.json");
  ScopedCurrentPath elsewhere(workspace.path() / "elsewhere");
  EXPECT_EQ(InputReader(temporary.path().string()).systems[0].components[0].lambdaGC.biasFactor, bias);
}

// 'PairComponent' is a zero-based index into 'Components': an index past the last component is refused (the pair
// deletion moves indexed the partner unchecked).
TEST(INPUT_READER_MD, rejects_a_pair_component_out_of_range)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = readNVTExample();
  input["Components"][0]["PairComponent"] = 1;
  input["Components"][0]["MaximumPairDistance"] = 5.0;
  TemporaryInput temporary(std::move(input), "pair_component_range", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());
  EXPECT_THROW(
      {
        InputReader reader(temporary.path().filename().string());
        static_cast<void>(reader);
      },
      std::runtime_error);
}

// The volume moves scale the molecules only: with a framework they are refused, as the barostats of molecular
// dynamics and the Gibbs volume move are.
TEST(INPUT_READER, rejects_volume_moves_on_a_framework)
{
  for (const char* key : {"VolumeMoveProbability", "AnisotropicVolumeMoveProbability"})
  {
    SCOPED_TRACE(key);
    TemporaryDirectory workspace = makeTmmcWorkspace();
    nlohmann::json input = readTMMCExample();
    input["Systems"][0][key] = 0.1;
    TemporaryInput temporary(std::move(input), std::string("framework_volume_") + key, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    EXPECT_THROW(
        {
          InputReader reader(temporary.path().filename().string());
          static_cast<void>(reader);
        },
        std::runtime_error);
  }
}

namespace
{
nlohmann::json methaneMonteCarloInput(double temperature)
{
  nlohmann::json input = readNVTExample();
  input["SimulationType"] = "MonteCarlo";
  for (const char* key : {"Ensemble", "ComputeMSD", "SampleMSDEvery", "WriteMSDEvery"}) input["Systems"][0].erase(key);
  input["Systems"][0]["ExternalTemperature"] = temperature;
  input["Systems"][0]["ExternalPressure"] = 1.0e6;
  input["Components"][0]["CreateNumberOfMolecules"] = 5;
  // a swappable component: its fugacity coefficient is taken from the equation of state
  input["Components"][0]["SwapProbability"] = 1.0;
  return input;
}
}  // namespace

// The replicas of a parallel-tempering run each run at their own temperature: their Peng-Robinson fugacity
// coefficients are those of that temperature (the reader derived them at the first one, and every other replica
// kept them), and a 'ChemicalPotential' imposes the fugacity kT exp(mu / kT) of each replica's temperature.
TEST(INPUT_READER_MD, parallel_tempering_replicas_take_the_state_point_of_their_temperature)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json pt = methaneMonteCarloInput(250.0);
  pt["SimulationType"] = "ParallelTempering";
  pt["Systems"][0].erase("ExternalTemperature");
  pt["Systems"][0]["ExternalTemperatures"] = {250.0, 350.0};
  TemporaryInput ptInput(pt, "pt_state_point", workspace.path());
  InputReader ptReader(ptInput.path().filename().string());
  ParallelTempering simulation(ptReader);
  ASSERT_EQ(simulation.systems.size(), 2uz);

  TemporaryInput hotInput(methaneMonteCarloInput(350.0), "pt_reference_350", workspace.path());
  InputReader hotReader(hotInput.path().filename().string());
  const double expected = hotReader.systems[0].components[0].fugacityCoefficient.value();
  const double cold = simulation.systems[0].components[0].fugacityCoefficient.value();
  const double hot = simulation.systems[1].components[0].fugacityCoefficient.value();
  EXPECT_GT(std::abs(hot - cold), 1.0e-6);
  EXPECT_NEAR(hot, expected, 1.0e-12);

  nlohmann::json mu = pt;
  mu["Systems"][0].erase("ExternalPressure");
  mu["Components"][0]["ChemicalPotential"] = -2500.0;
  TemporaryInput muInput(mu, "pt_chemical_potential", workspace.path());
  InputReader muReader(muInput.path().filename().string());
  ParallelTempering muSimulation(muReader);
  const System& coldReplica = muSimulation.systems[0];
  const System& hotReplica = muSimulation.systems[1];
  // the chemical potential in internal units, from the first replica's fugacity
  const double kT0 = Units::KB * coldReplica.temperature;
  const double kT1 = Units::KB * hotReplica.temperature;
  const double muInternal = kT0 * std::log(coldReplica.pressure / kT0);
  EXPECT_NEAR(hotReplica.pressure, kT1 * std::exp(muInternal / kT1), 1.0e-9 * hotReplica.pressure);
  EXPECT_GT(std::abs(hotReplica.pressure - coldReplica.pressure), 1.0e-6 * coldReplica.pressure);
}

TEST(MD_PARALLEL_TEMPERING, dipoles_and_direct_polarization_survive_exchanges_and_integration)
{
  for (const int mode : {0, 1, 2})
  {
    SCOPED_TRACE(mode);
    auto workspace = makeBoxMdWorkspace();
    auto ff = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
    ff["PseudoAtoms"][0]["polarizability"] = 0.8;
    workspace.write("force_field.json", ff.dump());
    auto probe = nlohmann::json::parse(molecule_fixtures::kMethaneJson);
    probe["pseudoAtoms"] = nlohmann::json::array({{"CH4", {0.0, 0.0, -0.6}}, {"CH4", {0.0, 0.0, 0.6}}});
    probe["BondDipoles"] = {{0, 1, 0.3}};
    workspace.write("methane.json", probe.dump());
    ScopedCurrentPath currentPath(workspace.path());
    auto input = readNVTExample();
    input["SimulationType"] = "ParallelTemperingMolecularDynamics";
    input["NumberOfInitializationCycles"] = 0;
    input["NumberOfEquilibrationCycles"] = 0;
    input["NumberOfProductionCycles"] = 12;
    input["ParallelTemperingSwapEvery"] = 2;
    input["RandomSeed"] = 53;
    auto& box = input["Systems"][0];
    for (const char* key : {"ExternalTemperature", "ComputeMSD", "SampleMSDEvery", "WriteMSDEvery"}) box.erase(key);
    box["ExternalTemperatures"] = {295.0, 305.0};
    box["ChargeMethod"] = "Ewald";
    box["ComputePolarization"] = mode != 0;
    box["OmitInterPolarization"] = false;
    box["UseEwaldGuestPolarization"] = mode == 2;
    input["Components"][0]["CreateNumberOfMolecules"] = 12;
    TemporaryInput file(input, "remd_dipoles", workspace.path());
    InputReader reader(file.path().filename().string());
    ParallelTemperingMolecularDynamics driver(reader);
    ASSERT_EQ(driver.systems.size(), 2uz);
    ASSERT_NO_THROW(driver.run());
    EXPECT_GT(driver.swapAccepted, 0uz);
    for (const auto& system : driver.systems)
    {
      ASSERT_TRUE(system.hasBondDipoles());
      auto reference = system;
      const auto full = reference.computeTotalEnergies();
      EXPECT_NEAR(system.runningEnergies.potentialEnergy(), full.potentialEnergy(), 1.e-7);
      EXPECT_NEAR(system.runningEnergies.polarization, full.polarization, 1.e-7);
      if (mode) EXPECT_LT(full.polarization, 0.0);
    }
    // Check an accepted exchange directly, before any subsequent step or
    // output can refresh stale forces, fields or structure factors.
    RandomNumber random(83);
    auto& a = driver.systems[0];
    auto& b = driver.systems[1];
    bool accepted = false;
    for (int attempt = 0; attempt < 32 && !accepted; ++attempt)
      accepted = MC_Moves::ParallelTemperingSwapMolecularDynamics(random, a, b).has_value();
    ASSERT_TRUE(accepted);
    for (auto& system : driver.systems)
    {
      auto reference = system;
      reference.computeTotalEnergies();
      EXPECT_EQ(system.storedEik, reference.storedEik);
      const auto fields = system.spanOfMoleculeElectricField();
      const auto expected = reference.spanOfMoleculeElectricField();
      ASSERT_EQ(fields.size(), expected.size());
      for (std::size_t i = 0; i < fields.size(); ++i)
        EXPECT_NEAR((fields[i] - expected[i]).length(), 0.0, 1.e-8);
      reference.precomputeTotalGradients();
      const auto gradients = system.spanOfMoleculeDynamics();
      for (std::size_t i = 0; i < gradients.size(); ++i)
        EXPECT_NEAR((gradients[i].gradient - reference.spanOfMoleculeDynamics()[i].gradient).length(), 0.0, 1.e-8);
    }
  }
}

// The replicas of replica-exchange molecular dynamics are canonical at one (N, V): a Monte Carlo move of the
// initialization that inserts molecules or changes the box leaves every temperature with another state point, which
// the dynamics does not sample and the exchange then passes around. Such a move is refused when the run starts.
TEST(MD_PARALLEL_TEMPERING, initialization_moves_that_change_the_count_or_the_volume_are_refused)
{
  auto workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  const auto ladder = []
  {
    auto input = readNVTExample();
    input["SimulationType"] = "ParallelTemperingMolecularDynamics";
    auto& box = input["Systems"][0];
    for (const char* key : {"ExternalTemperature", "ComputeMSD", "SampleMSDEvery", "WriteMSDEvery"}) box.erase(key);
    box["ExternalTemperatures"] = {295.0, 305.0};
    input["Components"][0]["CreateNumberOfMolecules"] = 12;
    return input;
  };
  const auto refusal = [&](nlohmann::json input, const std::string& name) -> std::string
  {
    TemporaryInput file(std::move(input), name, workspace.path());
    InputReader reader(file.path().filename().string());
    ParallelTemperingMolecularDynamics driver(reader);
    try
    {
      driver.setup();
    }
    catch (const std::runtime_error& error)
    {
      return error.what();
    }
    return {};
  };

  EXPECT_EQ(refusal(ladder(), "remd_fixed_state_point"), std::string{});

  auto swap = ladder();
  swap["Systems"][0]["ExternalPressure"] = 1.0e5;
  swap["Components"][0]["SwapProbability"] = 1.0;
  EXPECT_NE(refusal(swap, "remd_swap").find("changes the number of molecules or the volume"), std::string::npos);

  auto volume = ladder();
  volume["Systems"][0]["ExternalPressure"] = 1.0e5;
  volume["Systems"][0]["VolumeMoveProbability"] = 1.0;
  EXPECT_NE(refusal(volume, "remd_volume").find("changes the number of molecules or the volume"), std::string::npos);
}

TEST(INPUT_READER_MD, mutual_polarization_options_and_restart)
{
  auto workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = readNVTExample();
  input["NumberOfInitializationCycles"] = 0;
  input["Components"][0]["CreateNumberOfMolecules"] = 2;
  auto& box = input["Systems"][0];
  box["ChargeMethod"] = "Ewald";
  box["ComputePolarization"] = true;
  box["PolarizationModel"] = "Mutual";
  box["PolarizationTolerance"] = 1.e-10;
  box["PolarizationMaximumIterations"] = 37;
  box["PolarizationSolver"] = "PCG";
  EXPECT_NE(refusalOf(input, "missing_thole", workspace.path()).find("TholeDamping"), std::string::npos);
  auto ff = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
  ff["TholeDamping"] = 0.39;
  workspace.write("force_field.json", ff.dump());

  box["PolarizationDamping"] = "TholeFull";
  TemporaryInput file(input, "mutual", workspace.path());
  InputReader reader(file.path().filename().string());
  const auto& original = reader.systems.front().forceField;
  ASSERT_TRUE(original.mutualPolarization());
  EXPECT_TRUE(original.dampPermanentField());
  EXPECT_TRUE(original.useEwaldGuestPolarization);
  EXPECT_FALSE(original.omitInterPolarization);
  EXPECT_EQ(original.settings.polarization.tolerance, 1.e-10);
  EXPECT_EQ(original.settings.polarization.maximumIterations, 37uz);
  EXPECT_EQ(original.settings.polarization.thole, 0.39);
  {
    std::ofstream out("mutual.bin", std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << original;
  }
  {
    ForceField restored;
    std::ifstream in("mutual.bin", std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restored;
    EXPECT_EQ(restored.settings.polarization, original.settings.polarization);
    EXPECT_NO_THROW(restored.validatePolarization());
  }

  for (const auto* key : {"PolarizationModel", "PolarizationSolver", "PolarizationDamping"})
  {
    auto invalid = input;
    invalid["Systems"][0][key] = 17;
    EXPECT_EQ(refusalOf(invalid, "invalid_type", workspace.path()), std::string(key) + " must be a string");
  }
  const nlohmann::json invalidOptions{{"PolarizationSolver", "unknown"},     {"PolarizationModel", "Direct"},
                                      {"PolarizationDamping", "unknown"},    {"PolarizationTolerance", 0.0},
                                      {"PolarizationMaximumIterations", -1}, {"UseEwaldGuestPolarization", false},
                                      {"OmitInterPolarization", true}};
  for (const auto& [key, value] : invalidOptions.items())
  {
    auto invalid = input;
    invalid["Systems"][0][key] = value;
    EXPECT_FALSE(refusalOf(invalid, "invalid_mutual", workspace.path()).empty()) << key;
  }
}

TEST(INPUT_READER_MD, programmatic_polarization_uses_the_same_driver_and_move_rules)
{
  auto workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = readNVTExample();
  input["Components"][0]["CreateNumberOfMolecules"] = 5;
  TemporaryInput file(input, "polarization_validation", workspace.path());
  InputReader reader(file.path().filename().string());
  auto& system = reader.systems.front();
  using enum InputReader::SimulationType;
  system.forceField.computePolarization = true;
  EXPECT_NO_THROW(InputReader::validateElectrostatics(system, MonteCarlo));
  for (const auto driver : {MolecularDynamics, ParallelTemperingMolecularDynamics, MolecularDynamicsSpatialDecomposition,
                            DynamicallyCorrectedTST, Polymerization})
    EXPECT_THROW(InputReader::validateElectrostatics(system, driver), std::runtime_error);
  EXPECT_NO_THROW(DcTSTMoves::validateSystem(system, 0, "DynamicallyCorrectedTSTFreeEnergy", false));
  // (a reaction bead that the molecule does not have, in a system that did not come through the reader)
  {
    const std::size_t bead = system.components.front().startingBead;
    system.components.front().startingBead = system.components.front().atoms.size();
    EXPECT_THROW(DcTSTMoves::validateSystem(system, 0, "DynamicallyCorrectedTSTFreeEnergy", false),
                 std::runtime_error);
    system.components.front().startingBead = bead;
    EXPECT_NO_THROW(DcTSTMoves::validateSystem(system, 0, "DynamicallyCorrectedTSTFreeEnergy", false));
  }
  system.components.front().mc_moves_probabilities.setProbability(Move::Types::Pivot, 1.0);
  EXPECT_THROW(InputReader::validateElectrostatics(system, MonteCarlo), std::runtime_error);
  EXPECT_THROW(DcTSTMoves::validateSystem(system, 0, "DynamicallyCorrectedTSTFreeEnergy", false), std::runtime_error);
  system.components.front().mc_moves_probabilities.setProbability(Move::Types::Pivot, 0.0);
  system.crossLinks.bondTypes.emplace_back();
  ASSERT_TRUE(system.crossLinks.empty());
  EXPECT_THROW(DcTSTMoves::validateSystem(system, 0, "DynamicallyCorrectedTSTFreeEnergy", false), std::runtime_error);
  system.crossLinks.bondTypes.clear();
  system.forceField.computePolarization = false;
  system.forceField.useEwaldGuestPolarization = true;
  EXPECT_THROW(InputReader::validateElectrostatics(system, MonteCarlo), std::runtime_error);
  ::Minimization minimizer;
  minimizer.systems.push_back(system);
  minimizer.simulationStage = ::Minimization::SimulationStage::Run;
  EXPECT_THROW(minimizer.setup(), std::runtime_error);
  ::EnergyEvaluation evaluation(reader);
  EXPECT_THROW(evaluation.run(), std::runtime_error);
}

// The same for the replicas of replica-exchange molecular dynamics (the reservoir quantities its properties, such as
// the Widom fugacity, are measured against): the driver set the temperatures and the heat baths of the replicas, but
// kept the fugacity coefficients and the pressure from a chemical potential of the first temperature of the ladder.
TEST(INPUT_READER_MD, molecular_dynamics_replicas_take_the_state_point_of_their_temperature)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json remd = readNVTExample();
  remd["SimulationType"] = "ParallelTemperingMolecularDynamics";
  for (const char* key : {"ExternalTemperature", "ComputeMSD", "SampleMSDEvery", "WriteMSDEvery"})
  {
    remd["Systems"][0].erase(key);
  }
  remd["Systems"][0]["Ensemble"] = "NVT";
  remd["Systems"][0]["ExternalTemperatures"] = {250.0, 350.0};
  remd["Systems"][0]["ExternalPressure"] = 1.0e6;
  remd["Components"][0]["SwapProbability"] = 1.0;
  TemporaryInput remdInput(remd, "remd_state_point", workspace.path());
  InputReader remdReader(remdInput.path().filename().string());
  ParallelTemperingMolecularDynamics simulation(remdReader);
  ASSERT_EQ(simulation.systems.size(), 2uz);

  TemporaryInput hotInput(methaneMonteCarloInput(350.0), "remd_reference_350", workspace.path());
  InputReader hotReader(hotInput.path().filename().string());
  const double expected = hotReader.systems[0].components[0].fugacityCoefficient.value();
  const double cold = simulation.systems[0].components[0].fugacityCoefficient.value();
  const double hot = simulation.systems[1].components[0].fugacityCoefficient.value();
  EXPECT_GT(std::abs(hot - cold), 1.0e-6);
  EXPECT_NEAR(hot, expected, 1.0e-12);

  nlohmann::json mu = remd;
  mu["Systems"][0].erase("ExternalPressure");
  mu["Components"][0]["ChemicalPotential"] = -2500.0;
  TemporaryInput muInput(mu, "remd_chemical_potential", workspace.path());
  InputReader muReader(muInput.path().filename().string());
  ParallelTemperingMolecularDynamics muSimulation(muReader);
  const System& coldReplica = muSimulation.systems[0];
  const System& hotReplica = muSimulation.systems[1];
  const double kT0 = Units::KB * coldReplica.temperature;
  const double kT1 = Units::KB * hotReplica.temperature;
  const double muInternal = kT0 * std::log(coldReplica.pressure / kT0);
  EXPECT_NEAR(hotReplica.pressure, kT1 * std::exp(muInternal / kT1), 1.0e-9 * hotReplica.pressure);
}

// "FugacityCoefficient" : 0 asks for the Peng-Robinson value, as documented; it used to be taken as a given
// coefficient of zero, which sets the reservoir fugacity to zero.
TEST(INPUT_READER, zero_fugacity_coefficient_asks_for_peng_robinson)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  nlohmann::json input = readNVTExample();
  input["Components"][0]["FugacityCoefficient"] = 0.0;
  TemporaryInput temporary(std::move(input), "zero_fugacity_coefficient", workspace.path());
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader(temporary.path().filename().string());
  const Component& component = reader.systems[0].components[0];
  EXPECT_FALSE(component.fugacityCoefficientGiven);
  if (component.fugacityCoefficient.has_value()) EXPECT_NE(*component.fugacityCoefficient, 0.0);
}

// 'TMMCUpdateEvery' reached only ParallelTMMC: MonteCarloTransitionMatrix read it and kept rebuilding the bias every
// million steps. A value of another type was skipped without a word.
TEST(INPUT_READER_TMMC, tmmc_update_every_reaches_the_serial_driver)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  {
    nlohmann::json input = readTMMCExample();
    input["TMMCUpdateEvery"] = 2500;
    TemporaryInput temporary(std::move(input), "update_every", workspace.path());
    InputReader reader(temporary.path().filename().string());
    ASSERT_EQ(reader.systems.size(), 1uz);
    EXPECT_EQ(reader.systems[0].tmmc.updateTMEvery, 2500uz);
  }
  {
    // not given: the default of the transition matrix stays
    TemporaryInput temporary(readTMMCExample(), "update_every_default", workspace.path());
    InputReader reader(temporary.path().filename().string());
    EXPECT_EQ(reader.systems[0].tmmc.updateTMEvery, TransitionMatrix{}.updateTMEvery);
  }
  for (const nlohmann::json& value : {nlohmann::json(-5), nlohmann::json(2500.5), nlohmann::json("often")})
  {
    nlohmann::json input = readTMMCExample();
    input["TMMCUpdateEvery"] = value;
    EXPECT_NE(refusalOf(std::move(input), "update_every_type", workspace.path()).find("TMMCUpdateEvery"),
              std::string::npos)
        << value.dump();
  }
}

// The serial Gibbs CFCMC swap of the TMMC component is refused at a single lambda bin as well (it was the
// recommended setting): which box holds the shared fractional molecule is a biased coordinate the matrix cannot see.
TEST(INPUT_READER_TMMC, rejects_the_serial_gibbs_cfcmc_swap_at_any_number_of_lambda_bins)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  for (const char* keyword : {"GibbsSwapCFCMCProbability", "GibbsSwapCBCFCMCProbability"})
  {
    for (const std::size_t bins : {1uz, 7uz})
    {
      nlohmann::json input = readTMMCExample();
      input["Systems"][1] = input["Systems"][0];
      input["NumberOfLambdaBins"] = bins;
      input["Components"][0].erase("CreateNuMberofmolecules");
      input["Components"][0]["CreateNumberOfMolecules"] = nlohmann::json::array({10, 10});
      input["Components"][0]["SwapProbability"] = 0.0;
      input["Components"][0][keyword] = 1.0;
      const std::string refusal = refusalOf(std::move(input), "gibbs_cfcmc", workspace.path());
      EXPECT_NE(refusal.find("at any 'NumberOfLambdaBins'"), std::string::npos)
          << keyword << ", " << bins << " bins: " << refusal;
    }
  }
}

// An interval '...Every' is the divisor of 'cycle % interval'; zero passed the unsigned-integer check of every such
// key and was a division by zero at the first cycle. Zero is refused, except where it switches the interval off.
TEST(INPUT_READER, rejects_an_interval_of_zero_cycles)
{
  auto read = [](auto&& change, std::string_view label)
  {
    TemporaryDirectory workspace = makeTmmcWorkspace();
    nlohmann::json input = readTMMCExample();
    change(input);
    TemporaryInput temporary(std::move(input), label, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    InputReader reader(temporary.path().filename().string());
  };
  EXPECT_NO_THROW(read([](nlohmann::json&) {}, "interval_base"));
  for (const char* key : {"PrintEvery", "OptimizeMCMovesEvery", "RescaleWangLandauEvery", "TMMCUpdateEvery",
                          "printevery"})
  {
    EXPECT_THROW(read([&](nlohmann::json& input) { input[key] = 0; }, "interval_zero"), std::runtime_error) << key;
    EXPECT_NO_THROW(read([&](nlohmann::json& input) { input[key] = 7; }, "interval_seven")) << key;
  }
  // inside a system block too
  EXPECT_THROW(read([](nlohmann::json& input) { input["Systems"][0]["SampleEnergyHistogramEvery"] = 0; },
                    "interval_system"),
               std::runtime_error);
  // zero switches the binary restart off
  EXPECT_NO_THROW(read([](nlohmann::json& input) { input["WriteBinaryRestartEvery"] = 0; }, "interval_restart"));
}

// The MSD, VACF and end-to-end ACF follow the molecules by their index within a component. An insertion, a CFCMC
// swap or a reaction changes the molecules of a component, also at the same total number of molecules, which the
// samplers do not notice: such a combination is refused when the input is read.
TEST(INPUT_READER, time_correlation_properties_refuse_the_moves_that_change_the_molecules_of_a_component)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  // (the double bridging exchanges the chain ends of two molecules at the same number of molecules)
  for (const char* keyword : {"SwapProbability", "CFCMC_CBMC_SwapProbability", "DoubleBridgingProbability"})
  {
    SCOPED_TRACE(keyword);
    nlohmann::json input = readNVTExample();
    input["SimulationType"] = "MonteCarlo";
    input["Systems"][0].erase("Ensemble");
    ASSERT_TRUE(input["Systems"][0].contains("ComputeMSD"));
    input["Components"][0][keyword] = 1.0;
    TemporaryInput temporary(std::move(input), "msd_with_swap", workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    try
    {
      InputReader reader(temporary.path().filename().string());
      ADD_FAILURE() << "accepted";
    }
    catch (const std::runtime_error& error)
    {
      EXPECT_NE(std::string(error.what()).find("track molecules by their index"), std::string::npos) << error.what();
    }
  }
}

// A fractional molecule the chain does not walk has no place on a transition matrix over N alone: the energy
// differences of the N steps were collected next to a molecule at whatever coupling it had.
TEST(INPUT_READER_TMMC, rejects_a_widom_cfcmc_move_on_a_chain_over_n_alone)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  {
    nlohmann::json input = readTMMCExample();
    input["Components"][0]["WidomProbability"] = 1.0;
    TemporaryInput temporary(std::move(input), "widom_on_n_chain", workspace.path());
    EXPECT_NO_THROW(InputReader(temporary.path().filename().string()));
  }
  for (const char* key : {"CFCMC_WidomProbability", "CFCMC_CBMC_WidomProbability"})
  {
    nlohmann::json input = readTMMCExample();
    input["Components"][0][key] = 1.0;
    TemporaryInput temporary(std::move(input), "widom_cfcmc_on_n_chain", workspace.path());
    EXPECT_THROW(InputReader(temporary.path().filename().string()), std::runtime_error) << key;
  }
}

// The molecular-dynamics drivers make no lambda move: a CFCMC move left its fractional molecule partly coupled
// for the whole run.
TEST(INPUT_READER_MD, rejects_cfcmc_moves_whose_lambda_the_dynamics_does_not_walk)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  {
    nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
    TemporaryInput temporary(std::move(input), "md_plain", workspace.path());
    EXPECT_NO_THROW(InputReader(temporary.path().filename().string()));
  }
  for (const char* key : {"CFCMC_SwapProbability", "CFCMC_CBMC_SwapProbability", "CFCMC_WidomProbability"})
  {
    nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
    input["Components"][0][key] = 1.0;
    TemporaryInput temporary(std::move(input), "md_cfcmc", workspace.path());
    EXPECT_THROW(InputReader(temporary.path().filename().string()), std::runtime_error) << key;
  }
}

// The polarizability of a pseudo atom is read from "polarizability" (the key read was the misspelt
// "polarizibility" alone, which is still taken), and written to the JSON status.
TEST(INPUT_READER, the_polarizability_of_a_pseudo_atom_is_read_under_its_own_name)
{
  TemporaryDirectory workspace;
  nlohmann::json forceField = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
  forceField["PseudoAtoms"].push_back(forceField["PseudoAtoms"][0]);
  forceField["PseudoAtoms"][1]["name"] = "second";
  forceField["SelfInteractions"].push_back(forceField["SelfInteractions"][0]);
  forceField["SelfInteractions"][1]["name"] = "second";
  forceField["PseudoAtoms"][0]["polarizability"] = 1.5;
  forceField["PseudoAtoms"][1]["polarizibility"] = 0.5;
  workspace.write("force_field.json", forceField.dump(2));

  const ForceField read = ForceField::readForceField(workspace.path().string(), "force_field.json").value();
  ASSERT_EQ(read.pseudoAtoms.size(), 2uz);
  EXPECT_GT(read.pseudoAtoms[0].polarizability, 0.0);
  EXPECT_NEAR(read.pseudoAtoms[0].polarizability / read.pseudoAtoms[1].polarizability, 3.0, 1.0e-12);
  const nlohmann::json status = read.jsonPseudoAtomStatus();
  EXPECT_TRUE(status.dump().contains("polarizability"));
}

TEST(INPUT_READER_TMMC, automatic_production_targets)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = readParallelTMMCExample();
  input["NumberOfProductionCycles"] = "auto";
  input["ReweightingPressureRange"] = {1.0, 40000.0};
  setBETProbeProperties(input["Components"][0]);
  auto read = [&](const auto& data)
  {
    TemporaryInput file(data, "targets", workspace.path());
    return InputReader(file.path().filename().string());
  };
  EXPECT_DOUBLE_EQ(read(input).tmmcTargetRelativeLoadingError.value(), 0.01);
  input["TMMCTargetRelativeBETAreaError"] = 0.01;
  EXPECT_THROW(read(input), std::runtime_error);
  input["ComputeBET"] = true;
  auto bet = read(input);
  EXPECT_FALSE(bet.tmmcTargetRelativeLoadingError);
  EXPECT_DOUBLE_EQ(bet.tmmcTargetRelativeBETAreaError.value(), 0.01);
  for (const auto& value : nlohmann::json::array({-0.1, 0, 1, 1.1, true, "0.01", nullptr}))
  {
    auto bad = input;
    bad["TMMCTargetRelativeBETAreaError"] = value;
    EXPECT_THROW(read(bad), std::runtime_error);
  }
  auto fixed = input;
  fixed["NumberOfProductionCycles"] = 10000;
  EXPECT_THROW(read(fixed), std::runtime_error);
  input["TMMCMaximumProductionCycles"] = 2uz * bet.numberOfBlocks - 1uz;
  EXPECT_THROW(read(input), std::runtime_error);
  input["TMMCMaximumProductionCycles"] = 2uz * bet.numberOfBlocks;
  input["Systems"][0].erase("ExternalTemperature");
  input["Systems"][0]["ExternalTemperatures"] = {111.58, 120.0};
  EXPECT_THROW(read(input), std::runtime_error);
  input["TMMCTargetRelativeLoadingError"] = 0.05;
  auto both = read(input);
  EXPECT_DOUBLE_EQ(both.tmmcTargetRelativeLoadingError.value(), 0.05);
  EXPECT_DOUBLE_EQ(both.tmmcTargetRelativeBETAreaError.value(), 0.01);
}

static nlohmann::json betStoppingInput()
{
  auto input = readParallelTMMCExample();
  input["NumberOfProductionCycles"] = "auto";
  input["TMMCTargetRelativeBETAreaError"] = 0.01;
  input["ComputeBET"] = true;
  input["ReweightingPressureRange"] = {1.0, 40000.0};
  input["ReweightingNumberOfPressures"] = 101;
  input["Systems"][0]["ExternalPressure"] = 101325.0;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 32;
  input["NumberOfWindows"] = 1;
  input["Components"][0]["FugacityCoefficient"] = 1.0;
  setBETProbeProperties(input["Components"][0]);
  return input;
}

TEST(PARALLEL_TMMC_BET, invalid_window_stops_only_after_three_connected_checks_and_crossings)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  TemporaryInput file(input, "inconsistent", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  driver.productionTravel.resize(1);
  auto& rows = driver.systems[0].tmmc.cmatrix;
  driver.productionStartCollectionMatrices.push_back(rows);
  // A positive exact line on four points cannot qualify for a five-point fit.
  driver.reweightingNumberOfPressures = 4;
  for (std::size_t k = 1; k <= 4; ++k)
  {
    for (std::size_t b = 0; b < driver.numberOfBlocks; ++b)
    {
      for (std::size_t n = 0; n < rows.size(); ++n) rows[n] += n ? double3(1, 198, 1) : double3(0, 100, 100);
      driver.blockCollectionMatrices[0].push_back(rows);
    }
    if (k == 4) driver.productionTravel[0].crossings = driver.requiredWindowCrossings;
    EXPECT_FALSE(driver.checkProduction(10000 * k));
    const auto& output = driver.outputJson.at("output").at("tmmc");
    const auto& check = output.at("productionChecks")[0];
    ASSERT_EQ(check.at("betStatus"), "Inconsistent") << check.dump();
    EXPECT_EQ(check.at("invalidBETChecks"), k);
    EXPECT_EQ(check.at("betValid"), false);
    EXPECT_TRUE(check.at("betAreaError").is_null());
    EXPECT_GT(check.at("diagnosticBETArea").get<double>(), 0.0);
    EXPECT_EQ(output.contains("terminationReason"), k == 4);
    if (k == 4) EXPECT_EQ(output.at("terminationReason"), "NoValidBETWindow");
  }
}

// Three checks in a row say that there is no window, and the last walker still has to cross its own. Every walker went
// on until it had, and none of their threads was free for a helper of it.
TEST(PARALLEL_TMMC_BET, only_windows_that_fail_a_check_continue_after_three_checks_without_a_bet_window)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  input["NumberOfWindows"] = 4;
  TemporaryInput file(input, "inconsistent_windows", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  ASSERT_EQ(driver.systems.size(), 4uz);
  // (the neighbours of a window continue for its replica exchanges)
  driver.swapEvery = 0uz;
  driver.hybridTM = true;
  driver.productionTravel.resize(4);
  for (std::size_t id = 0; id < 3uz; ++id) driver.productionTravel[id].crossings = driver.requiredWindowCrossings;
  for (const auto& system : driver.systems) driver.productionStartCollectionMatrices.push_back(system.tmmc.cmatrix);
  // A positive exact line on four points cannot qualify for a five-point fit.
  driver.reweightingNumberOfPressures = 4;
  for (std::size_t k = 1; k <= 5; ++k)
  {
    for (std::size_t id = 0; id < 4uz; ++id)
    {
      auto& matrix = driver.systems[id].tmmc;
      for (std::size_t b = 0; b < driver.numberOfBlocks; ++b)
      {
        for (std::size_t i = 0; i < matrix.cmatrix.size(); ++i)
          matrix.cmatrix[i] += matrix.minMacrostate + i ? double3(1, 198, 1) : double3(0, 100, 100);
        driver.blockCollectionMatrices[id].push_back(matrix.cmatrix);
      }
    }
    if (k == 5) driver.productionTravel[3].crossings = driver.requiredWindowCrossings;
    std::vector<double> priority(4);
    EXPECT_FALSE(driver.checkProduction(10000 * k, priority));
    const auto& output = driver.outputJson.at("output").at("tmmc");
    const auto& check = output.at("productionChecks")[0];
    ASSERT_EQ(check.at("betStatus"), "Inconsistent") << check.dump();
    EXPECT_EQ(check.at("invalidBETChecks"), k);
    EXPECT_EQ(output.contains("terminationReason"), k == 5);
    const auto expected = k < 3   ? std::vector<std::size_t>{1, 1, 1, 1}
                          : k < 5 ? std::vector<std::size_t>{0, 0, 0, 1}
                                  : std::vector<std::size_t>{0, 0, 0, 0};
    EXPECT_EQ(driver.activeWalkers, expected) << k;
    if (k < 5) EXPECT_EQ(priority, (std::vector<double>{0.0, 0.0, 0.0, 1.0})) << k;
  }
}

TEST(PARALLEL_TMMC_BET, precise_first_fit_keeps_sampling_until_confirmed_across_restart)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  TemporaryInput file(input, "confirmation", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  driver.productionTravel.resize(1);
  driver.productionTravel[0].crossings = driver.requiredWindowCrossings;
  auto& rows = driver.systems[0].tmmc.cmatrix;
  driver.productionStartCollectionMatrices.push_back(rows);
  // Z = 1 + C (x + x^2 + ...), C = 100. Identical blocks leave no
  // individual contribution above threshold to trigger the second check.
  auto batch = [&](ParallelTMMC& run)
  {
    auto& matrix = run.systems[0].tmmc.cmatrix;
    for (std::size_t b = 0; b < run.numberOfBlocks; ++b)
    {
      for (std::size_t n = 0; n < matrix.size(); ++n) matrix[n] += n ? double3(1, 198, 1) : double3(0, 100, 100);
      run.blockCollectionMatrices[0].push_back(matrix);
    }
  };
  batch(driver);
  EXPECT_FALSE(driver.checkProduction(10000));
  const auto& first = driver.outputJson["output"]["tmmc"]["productionChecks"][0];
  ASSERT_EQ(first.at("betConsecutivePasses"), 1) << first.dump();
  EXPECT_TRUE(first.at("betErrorIncrements").empty());
  EXPECT_TRUE(first.at("loadingConverged").is_null());
  EXPECT_EQ(driver.activeWalkers, std::vector<std::size_t>{1});
  {
    std::ofstream out("checkpoint.bin", std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << driver;
  }
  InputReader second(file.path().filename().string());
  ParallelTMMC resumed(second);
  resumed.targetRelativeBETAreaError.reset();
  resumed.targetRelativeLoadingError = 0.1;
  {
    std::ifstream in("checkpoint.bin", std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> resumed;
  }
  EXPECT_FALSE(resumed.targetRelativeLoadingError);
  ASSERT_EQ(resumed.targetRelativeBETAreaError, 0.01);
  batch(resumed);
  // The first regrouped block missed the last link in both directions.
  // Move both weights into the next block, holding row totals and every
  // leave-one-out ratio fixed to isolate the connectivity check.
  for (std::size_t i = 0; i < 2; ++i)
  {
    auto& snapshot = resumed.blockCollectionMatrices[0][i];
    snapshot[31].y += snapshot[31].z;
    snapshot[31].z = 0.0;
    snapshot[32].y += snapshot[32].x;
    snapshot[32].x = 0.0;
  }
  EXPECT_TRUE(resumed.checkProduction(20000));
  auto& history = resumed.outputJson["output"]["tmmc"]["productionCheckHistory"][0];
  ASSERT_EQ(history.size(), 2uz);
  EXPECT_EQ(history.back()["connected"], true);
  EXPECT_EQ(history.back()["allBlocksConnected"], false);
  EXPECT_TRUE(history.back()["unsupportedIncrements"].empty());
  EXPECT_EQ(history.back()["betConsecutivePasses"], 2);
  EXPECT_EQ(history.back()["betConverged"], true);
  history.back()["estimator"] = "local";
  batch(resumed);
  EXPECT_FALSE(resumed.checkProduction(30000));
  EXPECT_EQ(history.back()["betConsecutivePasses"], 1);
  EXPECT_TRUE(history.back()["betRelativeChange"].is_null());
  history.back()["betArea"] = 2.0 * first.at("betArea").get<double>();
  batch(resumed);
  EXPECT_FALSE(resumed.checkProduction(40000));
  EXPECT_EQ(history.back()["betConsecutivePasses"], 1);
  EXPECT_NEAR(history.back()["betRelativeChange"].get<double>(), 0.5, 1e-10);
  resumed.reweightingNumberOfPressures = 2;
  EXPECT_FALSE(resumed.checkProduction(50000));
  EXPECT_EQ(history.back()["betValid"], false);
  EXPECT_EQ(history.back()["betConsecutivePasses"], 0);
}

// Without one of its increments the chain gives no BET area, and the BET target alone would keep all windows running.
// The finished ones would then occupy the threads for helpers of the window that misses the increment.
TEST(PARALLEL_TMMC_BET, a_lasting_gap_does_not_keep_the_finished_windows_running)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  input["NumberOfWindows"] = 3;
  input["NumberOfThreads"] = 3;
  TemporaryInput file(input, "lasting_gap", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  ASSERT_EQ(driver.systems.size(), 3uz);
  driver.productionTravel.resize(3);
  for (auto& travel : driver.productionTravel) travel.crossings = driver.requiredWindowCrossings;
  for (const auto& system : driver.systems) driver.productionStartCollectionMatrices.push_back(system.tmmc.cmatrix);
  auto batch = [&](bool gap)
  {
    for (std::size_t id = 0; id < 3; ++id)
    {
      auto& m = driver.systems[id].tmmc;
      for (std::size_t b = 0; b < driver.numberOfBlocks; ++b)
      {
        for (std::size_t i = 0; i < m.cmatrix.size(); ++i)
        {
          const auto n = m.minMacrostate + i;
          m.cmatrix[i] += n ? double3(1, 198, gap && n == 31 ? 0.0 : 1.0) : double3(0, 100, 100);
        }
        driver.blockCollectionMatrices[id].push_back(m.cmatrix);
      }
    }
  };
  const std::vector<std::size_t> all{1, 1, 1}, last{0, 0, 1};
  std::vector<double> priority(3);
  batch(true);
  EXPECT_FALSE(driver.checkProduction(10000, priority));
  const auto& check = driver.outputJson["output"]["tmmc"]["productionChecks"][0];
  ASSERT_EQ(check.at("unsupportedIncrements"), std::vector<std::size_t>{31}) << check.dump();
  // It can close in the next batch. Do not interrupt the others for that.
  EXPECT_EQ(driver.activeWalkers, all);
  for (std::size_t k = 2; k <= 3; ++k)
  {
    batch(true);
    EXPECT_FALSE(driver.checkProduction(10000 * k, priority));
    EXPECT_EQ(driver.activeWalkers, last);
    EXPECT_GT(priority[2], 0.0);
  }
  driver.scheduleHelpers(30000, true, priority);
  ASSERT_EQ(driver.helpers.size(), 2uz);
  for (const auto& helper : driver.helpers) EXPECT_EQ(helper.target, 2uz);

  // With the increment there is a BET area again, which needs its usual confirmation by all windows.
  for (int i = 0; i < 3; ++i) batch(false);
  EXPECT_FALSE(driver.checkProduction(60000, priority));
  EXPECT_TRUE(check.at("unsupportedIncrements").empty());
  EXPECT_EQ(check.at("betConsecutivePasses"), 1) << check.dump();
  EXPECT_EQ(driver.activeWalkers, all);
  batch(false);
  EXPECT_TRUE(driver.checkProduction(70000, priority)) << check.dump();
}

// Production holds its range. A step at the top that the walkers do not take left the results without an estimate
// there, and production waited for it. The attempts at such a step bound what lies above it, and where that is less
// than a range may miss anyway, the results end at the loading below the step.
TEST(PARALLEL_TMMC_BET, the_results_end_below_a_top_step_that_the_walkers_do_not_take)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  input["NumberOfWindows"] = 3;
  input["NumberOfThreads"] = 3;
  TemporaryInput file(input, "unsampled_top", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  ASSERT_EQ(driver.systems.size(), 3uz);
  ASSERT_EQ(driver.maxMacrostate, 32uz);
  ASSERT_LT(driver.systems[2].tmmc.minMacrostate, 30uz);
  ASSERT_GE(driver.systems[1].tmmc.minMacrostate, 1uz);
  ASSERT_LT(driver.systems[1].tmmc.maxMacrostate, 30uz);
  driver.productionTravel.resize(3);
  for (auto& travel : driver.productionTravel) travel.crossings = driver.requiredWindowCrossings;
  for (const auto& system : driver.systems) driver.productionStartCollectionMatrices.push_back(system.tmmc.cmatrix);
  // In every block the loadings up to 26 molecules are equally probable and each further one is a hundred times less
  // so. The insertion at 30 molecules is tried a hundred times without an acceptance, and 31 and 32 molecules are not
  // visited, unless the walkers reach them: every insertion at 30 molecules is accepted then, and few of the
  // deletions above.
  auto batch = [&](ParallelTMMC& run, bool reached)
  {
    for (std::size_t id = 0; id < 3; ++id)
    {
      auto& m = run.systems[id].tmmc;
      for (std::size_t b = 0; b < run.numberOfBlocks; ++b)
      {
        for (std::size_t i = 0; i < m.cmatrix.size(); ++i)
        {
          const auto n = m.minMacrostate + i;
          if (n == 0)
            m.cmatrix[i] += double3(0, 100, 100);
          else if (n <= 26)
            m.cmatrix[i] += double3(1, 198, 1);
          else if (n < 30)
            m.cmatrix[i] += double3(100, 99, 1);
          else if (n == 30)
            m.cmatrix[i] += reached ? double3(100, 0, 100) : double3(100, 100, 0);
          else if (reached)
            m.cmatrix[i] += n == 31 ? double3(4, 96, 100) : double3(4, 196, 0);
        }
        run.blockCollectionMatrices[id].push_back(m.cmatrix);
      }
    }
  };
  auto& stats = driver.outputJson["output"]["tmmc"];
  const auto& check = stats["productionChecks"][0];
  std::vector<double> priority(3);

  // A scout that reached a higher loading from the empty pores keeps the range, whatever the walkers find.
  driver.outputJson["initialization"]["ceilingScouts"]["highestScoutPeak"] = 31;
  for (std::size_t k = 1; k <= 2; ++k)
  {
    batch(driver, false);
    EXPECT_FALSE(driver.checkProduction(10000 * k, priority));
    EXPECT_EQ(check.at("unsupportedIncrements"), (std::vector<std::size_t>{30, 31})) << check.dump();
    EXPECT_EQ(check.at("connected"), false);
    EXPECT_FALSE(stats.contains("productionEndChecks"));
  }
  EXPECT_EQ(driver.productionTop(0), 32uz);

  // Without it the attempts decide, at two checks in a row.
  driver.outputJson["initialization"]["ceilingScouts"]["highestScoutPeak"] = 28;
  EXPECT_FALSE(driver.checkProduction(30000, priority));
  ASSERT_EQ(stats.at("productionEndChecks")[0].size(), 1uz) << stats.at("productionEndChecks").dump();
  EXPECT_EQ(stats["productionEndChecks"][0][0].at("loading"), 30);
  EXPECT_EQ(stats["productionEndChecks"][0][0].at("confirmed"), false);
  EXPECT_EQ(stats["productionEndChecks"][0][0].at("up"), 0.0);
  EXPECT_EQ(stats["productionEndChecks"][0][0].at("trials"), 2000.0);
  EXPECT_EQ(driver.productionTop(0), 32uz);
  driver.outputJson["initialization"]["ceilingScouts"]["highestScoutPeak"] = 31;
  EXPECT_FALSE(driver.checkProduction(40000, priority));
  EXPECT_EQ(stats["productionEndChecks"][0].size(), 1uz);
  driver.outputJson["initialization"]["ceilingScouts"]["highestScoutPeak"] = 28;
  EXPECT_FALSE(driver.checkProduction(50000, priority));
  EXPECT_EQ(stats["productionEndChecks"][0].size(), 2uz);
  EXPECT_EQ(driver.productionTop(0), 32uz) << "the check before this one found no end";
  EXPECT_EQ(check.at("unsupportedIncrements"), (std::vector<std::size_t>{30, 31}));
  EXPECT_FALSE(check.contains("resultsEnd"));

  batch(driver, false);
  (void)driver.checkProduction(60000, priority);
  ASSERT_EQ(driver.productionTop(0), 30uz) << stats.at("productionEndChecks").dump();
  const auto& end = stats.at("productionEnd")[0];
  EXPECT_EQ(end.at("loading"), 30);
  EXPECT_EQ(end.at("maximum"), 32);
  EXPECT_EQ(end.at("since"), 60000);
  EXPECT_EQ(end.at("trials"), 3000.0);
  // (16 counts that the attempts can have missed on top of none, over 1500 accepted deletions)
  EXPECT_NEAR(end.at("logRatioLimit").get<double>(), std::log(16.0 / 1500.0), 1e-12);
  EXPECT_LE(end.at("missingLoading").get<double>(), check.at("missingLoadingLimit").get<double>());
  EXPECT_GT(end.at("missingLoading").get<double>(), 0.0);
  // The estimates are those of a range that ends there.
  EXPECT_EQ(check.at("resultsEnd"), 30);
  EXPECT_EQ(check.at("connected"), true) << check.dump();
  EXPECT_TRUE(check.at("unsupportedIncrements").empty());
  EXPECT_EQ(check.at("maxMissingLoading"), end.at("missingLoading"));
  EXPECT_TRUE(check.at("betValid").get<bool>()) << check.dump();
  const auto ended = driver.pooledLogPi(0, std::nullopt, false);
  ASSERT_EQ(ended.size(), 31uz);
  EXPECT_NEAR(ended[30] - ended[26], 4.0 * std::log(0.01), 1e-9);
  for (std::size_t b = 0; b < driver.numberOfBlocks; ++b) EXPECT_EQ(driver.pooledLogPi(0, b, true).size(), 31uz);

  // A restart reads the end back from the output, and production finishes on this range.
  {
    std::ofstream out("checkpoint.bin", std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << driver;
  }
  InputReader second(file.path().filename().string());
  ParallelTMMC resumed(second);
  {
    std::ifstream in("checkpoint.bin", std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> resumed;
  }
  ASSERT_EQ(resumed.productionTop(0), 30uz);
  EXPECT_EQ(resumed.pooledLogPi(0, std::nullopt, false).size(), 31uz);
  batch(resumed, false);
  const auto& later = resumed.outputJson["output"]["tmmc"]["productionChecks"][0];
  EXPECT_TRUE(resumed.checkProduction(70000, priority)) << later.dump();
  EXPECT_EQ(later.at("resultsEnd"), 30);
  EXPECT_EQ(later.at("betConsecutivePasses"), 2) << later.dump();
  EXPECT_EQ(resumed.outputJson["output"]["tmmc"]["productionEnd"][0].at("since"), 60000);
  // The final analysis ends there as well: the isotherm has its loadings and errors, and nothing is reported missing.
  std::filesystem::create_directories("tmmc");
  std::filesystem::create_directories("output");
  resumed.performTransitionMatrixAnalysis();
  const auto& support = resumed.outputJson["output"]["tmmc"]["isothermSupport"][0];
  EXPECT_EQ(support.at("connected"), true) << support.dump();
  EXPECT_EQ(support.at("errorsAvailable"), true) << support.dump();
  EXPECT_EQ(support.at("resultsEnd"), 30);
  EXPECT_EQ(support.at("maxMissingLoading"),
            resumed.outputJson["output"]["tmmc"]["productionEnd"][0].at("missingLoading"));
  EXPECT_FALSE(support.contains("ceilingPressuresPa"));
  ASSERT_EQ(resumed.reweightedIsotherms.size(), 1uz);
  ASSERT_EQ(resumed.reweightedIsotherms.front().equilibrium.size(), 101uz);
  for (const auto& point : resumed.reweightedIsotherms.front().equilibrium)
  {
    EXPECT_GT(point.moleculesPerCell, 0.0);
    EXPECT_LE(point.moleculesPerCell, 30.0);
    EXPECT_GE(point.moleculesPerCellError, 0.0);
    EXPECT_LT(point.moleculesPerCellError, 1.0e-6);
  }

  // An end that is lowered: the window that held it lies above the new one, and has been crossed to the old one only.
  // Its crossings start anew, for its walker and for a helper that had passed its test in it.
  {
    InputReader third(file.path().filename().string());
    ParallelTMMC lowered(third);
    std::ifstream in("checkpoint.bin", std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> lowered;
    auto& results = lowered.outputJson["output"]["tmmc"];
    const auto bottom = lowered.systems[2].tmmc.minMacrostate;
    ASSERT_LT(bottom, 30uz);
    ASSERT_GT(bottom, lowered.systems[1].tmmc.minMacrostate);
    lowered.outputJson["initialization"]["ceilingScouts"]["highestScoutPeak"] = 1;
    lowered.productionTravel[2].crossings = lowered.requiredWindowCrossings;
    lowered.productionEnds.assign(1, 30uz);
    auto& helper = lowered.helpers.emplace_back();
    helper.target = 2;
    helper.travel.crossings = lowered.requiredWindowCrossings;
    helper.travel.passed = true;
    helper.series = 1;
    // no insertion at the bottom of the third window is accepted any more, and next to nothing lies above it
    for (std::size_t id = 0; id < 3; ++id)
    {
      auto& m = lowered.systems[id].tmmc;
      for (std::size_t i = 0; i < m.cmatrix.size(); ++i)
      {
        const auto n = m.minMacrostate + i;
        if (n + 4uz > bottom && n <= bottom) m.cmatrix[i] = double3(1000, 1000, n == bottom ? 0 : 1);
      }
      for (std::size_t b = 0; b < lowered.numberOfBlocks; ++b) lowered.blockCollectionMatrices[id].push_back(m.cmatrix);
    }
    (void)lowered.checkProduction(70000, priority);
    (void)lowered.checkProduction(80000, priority);
    ASSERT_LE(lowered.productionTop(0), bottom) << results.at("productionEndChecks").dump();
    EXPECT_EQ(lowered.productionTravel[2].crossings, 0uz);
    EXPECT_EQ(helper.travel.crossings, 0uz);
    EXPECT_FALSE(helper.travel.passed);
    EXPECT_EQ(helper.series, 0uz);
    EXPECT_EQ(lowered.productionTravel[0].crossings, lowered.requiredWindowCrossings);
    EXPECT_EQ(lowered.productionTravel[1].crossings, lowered.requiredWindowCrossings);
  }

  // A limit that no longer holds keeps production going, and the end stays.
  const auto target = driver.targetRelativeLoadingError;
  driver.targetRelativeLoadingError = 1.0e-30;
  EXPECT_FALSE(driver.checkProduction(70000, priority));
  EXPECT_EQ(driver.productionTop(0), 30uz);
  EXPECT_GT(check.at("maxMissingLoading").get<double>(), check.at("missingLoadingLimit").get<double>());
  EXPECT_EQ(check.at("walkersToExtend"), 3);
  driver.targetRelativeLoadingError = target;

  // Walkers that take the step after all: the results are those of the whole range again, and the window that held
  // the end starts its crossings anew.
  batch(driver, true);
  (void)driver.checkProduction(80000, priority);
  EXPECT_EQ(driver.productionTop(0), 32uz);
  EXPECT_TRUE(stats.at("productionEnd")[0].is_null());
  EXPECT_EQ(stats.at("productionEndChecks")[0].back().at("lifted"), 30);
  EXPECT_FALSE(check.contains("resultsEnd"));
  EXPECT_EQ(driver.productionTravel[2].crossings, 0uz);
  EXPECT_EQ(driver.productionTravel[1].crossings, driver.requiredWindowCrossings);
  EXPECT_EQ(driver.pooledLogPi(0, std::nullopt, false).size(), 33uz);
  EXPECT_EQ(check.at("walkersWithoutCrossings"), std::vector<std::size_t>{2});
  // That loading is no end again, whatever the next attempts find.
  for (std::size_t k = 9; k <= 11; ++k)
  {
    batch(driver, false);
    (void)driver.checkProduction(10000 * k, priority);
    EXPECT_EQ(driver.productionTop(0), 32uz);
  }
}

// The walker of the last window can stay below the top of its window for a whole production, while its helpers cross
// the window and take the step that it does not take. Their counts measure that step in the full sample and without
// each block, and production waited for the walker all the same.
TEST(PARALLEL_TMMC_BET, a_step_that_only_the_helpers_of_a_window_take_is_not_waited_for)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  input["NumberOfWindows"] = 3;
  input["NumberOfThreads"] = 3;
  TemporaryInput file(input, "helper_step", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  ASSERT_EQ(driver.systems.size(), 3uz);
  ASSERT_EQ(driver.maxMacrostate, 32uz);
  ASSERT_LT(driver.systems[2].tmmc.minMacrostate, 31uz);
  ASSERT_LT(driver.systems[1].tmmc.maxMacrostate, 31uz);
  // The walker of the last window has not crossed it. The two others have.
  driver.productionTravel.resize(3);
  for (auto id : {0uz, 1uz}) driver.productionTravel[id].crossings = driver.requiredWindowCrossings;
  for (const auto& system : driver.systems) driver.productionStartCollectionMatrices.push_back(system.tmmc.cmatrix);
  // Two helpers of the last window whose samples count. All loadings are equally probable. The walker of the last
  // window tries the insertion at 31 molecules without an acceptance and is never at 32 molecules. Its helpers are.
  driver.helperTargets = {2, 2};
  driver.helperBlocks.resize(2);
  auto batch = [&]
  {
    for (std::size_t id = 0; id < 3; ++id)
    {
      auto& m = driver.systems[id].tmmc;
      const auto local = m.cmatrix.size() + m.directCBMC.size() + m.lambdaAttempts.size();
      for (std::size_t b = 0; b < driver.numberOfBlocks; ++b)
      {
        std::vector<double3> helped(local + m.localCMatrix.size() + m.localDirectCBMC.size());
        for (std::size_t i = 0; i < m.cmatrix.size(); ++i)
        {
          const auto n = m.minMacrostate + i;
          helped[i] = n == 32 ? double3(1, 199, 0) : double3(1, 198, 1);
          if (!m.localCMatrix.empty()) helped[local + i] = helped[i];
          if (id == 2 && n >= 31)
          {
            if (n == 31) m.cmatrix[i] += double3(1, 199, 0);
            continue;
          }
          m.cmatrix[i] += n ? double3(1, 198, 1) : double3(0, 100, 100);
        }
        driver.blockCollectionMatrices[id].push_back(m.cmatrix);
        if (id == 2)
          for (auto& blocks : driver.helperBlocks) blocks.push_back(helped);
      }
    }
  };
  auto crossed = [&](std::size_t slot)
  {
    driver.outputJson["output"]["tmmc"]["helperAssignments"].push_back(
        {{"event", "ready"}, {"target", 2}, {"slot", slot}, {"crossings", driver.requiredWindowCrossings}});
  };
  const auto& check = driver.outputJson["output"]["tmmc"]["productionChecks"][0];
  const std::vector<std::size_t> all{1, 1, 1}, last{0, 0, 1};
  std::vector<double> priority(3);

  // One helper that crossed the window does not show that it can be travelled. The window goes on.
  crossed(0);
  batch();
  EXPECT_FALSE(driver.checkProduction(10000, priority));
  EXPECT_TRUE(check.at("unsupportedIncrements").empty()) << check.dump();
  EXPECT_EQ(check.at("connected"), true);
  EXPECT_EQ(check.at("betConsecutivePasses"), 1) << check.dump();
  EXPECT_EQ(driver.activeWalkers, all);
  batch();
  EXPECT_FALSE(driver.checkProduction(20000, priority));
  EXPECT_EQ(check.at("betConsecutivePasses"), 2) << check.dump();
  EXPECT_EQ(check.at("walkersWithoutCrossings"), std::vector<std::size_t>{2});
  EXPECT_EQ(driver.activeWalkers, last);

  // Two of them do, and with them every step of the window is measured: nothing is waited for.
  crossed(1);
  batch();
  EXPECT_TRUE(driver.checkProduction(30000, priority)) << check.dump();
  EXPECT_TRUE(check.at("walkersWithoutCrossings").empty());
  EXPECT_TRUE(check.at("walkerIds").empty()) << check.dump();
  EXPECT_EQ(check.at("betConsecutivePasses"), 2);
  EXPECT_EQ(driver.productionTop(0), 32uz);
}

// A production that only had to reach a precise BET area can end with poorly converged increments. The warning named
// their molecule counts, and whether the loadings that depend on them are those of the BET window had to be worked out
// from the isotherm. The report gives the pressures, and the BET section where they lie to the window.
TEST(PARALLEL_TMMC_BET, the_report_places_poorly_converged_increments_to_the_BET_window)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  input["NumberOfWindows"] = 3;
  input["NumberOfThreads"] = 3;
  TemporaryInput file(input, "poor_increment", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  ASSERT_EQ(driver.systems.size(), 3uz);
  driver.productionTravel.resize(3);
  for (auto& travel : driver.productionTravel) travel.crossings = driver.requiredWindowCrossings;
  for (const auto& system : driver.systems) driver.productionStartCollectionMatrices.push_back(system.tmmc.cmatrix);
  // All loadings are equally probable. The insertion at 5 molecules is not accepted in the first block.
  for (std::size_t id = 0; id < 3; ++id)
  {
    auto& m = driver.systems[id].tmmc;
    for (std::size_t b = 0; b < driver.numberOfBlocks; ++b)
    {
      for (std::size_t i = 0; i < m.cmatrix.size(); ++i)
      {
        const auto n = m.minMacrostate + i;
        m.cmatrix[i] += n == 0 ? double3(0, 100, 100) : n == 5 && b == 0 ? double3(1, 199, 0) : double3(1, 198, 1);
      }
      driver.blockCollectionMatrices[id].push_back(m.cmatrix);
    }
  }
  driver.productionConverged = true;
  driver.performTransitionMatrixAnalysis();
  driver.stream.flush();
  std::ifstream written("output/output.parallel_tmmc.txt");
  const std::string text{std::istreambuf_iterator<char>(written), std::istreambuf_iterator<char>()};

  const auto& support = driver.outputJson["output"]["tmmc"]["isothermSupport"][0];
  ASSERT_TRUE(support.contains("poorlyConvergedIncrements")) << support.dump();
  EXPECT_EQ(support.at("poorlyConvergedIncrements"), std::vector<std::size_t>{5});
  EXPECT_EQ(support.at("poorlyConvergedLoadingLimit"), 0.01);
  EXPECT_GT(support.at("poorlyConvergedLoadingChange").get<double>(), 0.01);
  const auto bands = support.at("poorlyConvergedPressuresPa").get<std::vector<std::pair<double, double>>>();
  // The loading reaches these molecule counts least at the low pressures: one stretch, up to the highest pressure.
  ASSERT_EQ(bands.size(), 1uz) << support.dump();
  EXPECT_GT(bands[0].first, 1.0);
  EXPECT_LT(bands[0].first, bands[0].second);
  EXPECT_DOUBLE_EQ(bands[0].second, 40000.0);
  const auto stretch = std::format("{:.4g} -- {:.4g} Pa\n", bands[0].first, bands[0].second);
  EXPECT_TRUE(text.contains("WARNING: poorly converged increments out of N = 5:")) << text;
  EXPECT_TRUE(text.contains("The BET area reached its target, but the\n"
                            "             loadings that depend on these increments are not reliable: they can "
                            "change the\n"
                            "             loading by more than 1% at\n"
                            "                 " + stretch +
                            "             The BET section tells whether that is below, in or above the BET window, "
                            "and\n"
                            "             lists the loading errors inside and outside it.\n"))
      << text;

  // The BET section places that stretch to the window of the fit.
  const auto& errors = driver.outputJson["output"]["tmmc"]["bet"][0].at("loadingErrors");
  const auto window = errors.at("windowPa").get<std::pair<double, double>>();
  ASSERT_EQ(errors.at("poorlyConvergedIncrements").size(), 1uz) << errors.dump();
  const auto& placed = errors["poorlyConvergedIncrements"][0];
  EXPECT_EQ((placed.at("pressuresPa").get<std::pair<double, double>>()), bands[0]);
  const std::string position = bands[0].second < window.first    ? "below"
                               : bands[0].first > window.second ? "above"
                                                                : "in";
  EXPECT_EQ(placed.at("position"), position == "in" ? "insideWindow" : position + "Window") << errors.dump();
  // (after the largest errors of the loading, which it does not interrupt)
  EXPECT_TRUE(text.contains("well for the loadings at every pressure.\n"
                            "    Pressures at which the poorly converged increments can change the loading by more "
                            "than 1%\n" +
                            std::format("        {:<44} {}", position + " the BET window:", stretch)))
      << text;
}

// The windows that the BET area is read from stopped as soon as the area had passed its test, also when the run went
// on for other windows. The area and its error were then those of that check until the end, and the error of five
// blocks that happens to be low at one check stayed the error of the result.
TEST(PARALLEL_TMMC_BET, the_windows_of_a_passed_area_go_on_while_another_window_holds_the_run)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  input["NumberOfWindows"] = 3;
  input["NumberOfThreads"] = 3;
  TemporaryInput file(input, "area_goes_on", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  ASSERT_EQ(driver.systems.size(), 3uz);
  driver.productionTravel.resize(3);
  // The last window is not crossed, and holds the run.
  for (std::size_t id = 0; id < 2; ++id) driver.productionTravel[id].crossings = driver.requiredWindowCrossings;
  for (const auto& system : driver.systems) driver.productionStartCollectionMatrices.push_back(system.tmmc.cmatrix);
  // One block of every batch differs in the increments of the first window, by too little to fail the area.
  auto batch = [&](double variation)
  {
    for (std::size_t id = 0; id < 3; ++id)
    {
      auto& m = driver.systems[id].tmmc;
      for (std::size_t b = 0; b < driver.numberOfBlocks; ++b)
      {
        for (std::size_t i = 0; i < m.cmatrix.size(); ++i)
        {
          const auto n = m.minMacrostate + i;
          m.cmatrix[i] += n ? double3(1, 198, 1) : double3(0, 100, 100);
          if (id == 0uz && b == 0uz && n) m.cmatrix[i] += double3(0, -variation, variation);
        }
        driver.blockCollectionMatrices[id].push_back(m.cmatrix);
      }
    }
  };
  std::vector<double> priority(3);
  batch(0.02);
  EXPECT_FALSE(driver.checkProduction(10000, priority));
  const auto& check = driver.outputJson["output"]["tmmc"]["productionChecks"][0];
  ASSERT_EQ(check.at("betConsecutivePasses"), 1) << check.dump();
  // The first pass is confirmed by the windows of the area, and nothing goes on besides what is waited for.
  EXPECT_TRUE(check.at("continuedWalkerIds").empty()) << check.dump();
  EXPECT_FALSE(check.at("betErrorIncrements").empty()) << check.dump();

  batch(0.02);
  EXPECT_FALSE(driver.checkProduction(20000, priority));
  ASSERT_EQ(check.at("betConsecutivePasses"), 2) << check.dump();
  EXPECT_EQ(check.at("walkerIds"), std::vector<std::size_t>{2}) << check.dump();
  EXPECT_TRUE(check.at("betErrorIncrements").empty());
  ASSERT_FALSE(check.at("betContinuedIncrements").empty()) << check.dump();
  // The first window has the increments that add more than their share. It goes on, and is not waited for.
  EXPECT_EQ(check.at("continuedWalkerIds"), std::vector<std::size_t>{0}) << check.dump();
  EXPECT_EQ(driver.activeWalkers, (std::vector<std::size_t>{2, 0, 1}));
  const auto& history = driver.outputJson["output"]["tmmc"]["productionCheckHistory"][0];
  EXPECT_EQ(history.back().at("continuedWalkerIds"), std::vector<std::size_t>{0});
  // The thread that is left runs a helper of the window in need, in the slot of the paused walker.
  priority = {0.0, 0.0, 1.0};
  driver.scheduleHelpers(20000, true, priority);
  ASSERT_EQ(driver.helpers.size(), 1uz);
  EXPECT_EQ(driver.helpers.front().slot, 1uz);
  EXPECT_EQ(driver.helpers.front().target, 2uz);

  // With the last window crossed the run ends, whatever still went on.
  driver.productionTravel[2].crossings = driver.requiredWindowCrossings;
  batch(0.02);
  EXPECT_TRUE(driver.checkProduction(30000, priority)) << check.dump();
  EXPECT_TRUE(check.at("continuedWalkerIds").empty());
  EXPECT_EQ(driver.activeWalkers, (std::vector<std::size_t>{0, 0, 0}));
}

// A walker that goes on takes the thread of a helper. Both are counted on one scale: a window in need by its score
// over the trajectories that it has, a paused one by its part of the error of the area over the target.
TEST(PARALLEL_TMMC_BET, walkers_that_go_on_share_the_spare_threads_with_the_helpers)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  input["NumberOfWindows"] = 6;
  input["NumberOfThreads"] = 6;
  TemporaryInput file(input, "shared_threads", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  ASSERT_EQ(driver.systems.size(), 6uz);
  ASSERT_TRUE(driver.adaptiveWalkers);
  const std::vector<std::size_t> needed{0, 0, 0, 0, 1, 1};
  const std::vector<double> claims{0.01, 0.4, 1.5, 0.5, 0.0, 0.0};
  const std::vector<double> priority{0.0, 0.0, 0.0, 0.0, 1.0, 1.0};

  // Four threads are left: 1.5 and 0.5 go before the first helpers (1/2 each, the walker first at equal value),
  // and those before 0.4.
  driver.activeWalkers = needed;
  EXPECT_EQ(driver.continueWalkers(claims, priority), (std::vector<std::size_t>{2, 3}));
  EXPECT_EQ(driver.activeWalkers, (std::vector<std::size_t>{0, 0, 2, 2, 1, 1}));
  driver.scheduleHelpers(10000, true, priority);
  ASSERT_EQ(driver.helpers.size(), 2uz);
  EXPECT_EQ(driver.helpers[0].slot, 0uz);
  EXPECT_EQ(driver.helpers[0].target, 4uz);
  EXPECT_EQ(driver.helpers[1].slot, 1uz);
  EXPECT_EQ(driver.helpers[1].target, 5uz);
  driver.helpers.clear();

  // Without helpers to schedule, every thread that is left goes to a walker, the largest claims first.
  driver.activeWalkers = needed;
  EXPECT_EQ(driver.continueWalkers(claims, {}), (std::vector<std::size_t>{0, 1, 2, 3}));
  driver.adaptiveWalkers = false;
  driver.activeWalkers = needed;
  EXPECT_EQ(driver.continueWalkers(claims, priority), (std::vector<std::size_t>{0, 1, 2, 3}));
  driver.adaptiveWalkers = true;

  // No more walkers run than there are threads.
  driver.numberOfThreads = 4;
  driver.activeWalkers = needed;
  EXPECT_EQ(driver.continueWalkers(claims, {}), (std::vector<std::size_t>{2, 3}));
  driver.numberOfThreads = 2;
  driver.activeWalkers = needed;
  EXPECT_TRUE(driver.continueWalkers(claims, {}).empty());
  EXPECT_EQ(driver.activeWalkers, needed);
  driver.numberOfThreads = 6;

  // A window without a part in the area stays paused, and so does every window of a run that ends.
  driver.activeWalkers = needed;
  EXPECT_EQ(driver.continueWalkers(std::vector<double>{0.0, 0.0, 0.3, 0.0, 0.0, 0.0}, {}),
            std::vector<std::size_t>{2});
  EXPECT_EQ(driver.activeWalkers, (std::vector<std::size_t>{0, 0, 2, 0, 1, 1}));
}

// Changing just C changes the dilute loading but leaves the fitted monolayer
// capacity unchanged. The two precision criteria should disagree.
TEST(PARALLEL_TMMC_BET, combined_targets_keep_sampling_for_dilute_loading)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = betStoppingInput();
  input["TMMCTargetRelativeLoadingError"] = 0.05;
  TemporaryInput file(input, "combined", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  driver.productionTravel.resize(1);
  driver.productionTravel[0].crossings = driver.requiredWindowCrossings;
  auto& rows = driver.systems[0].tmmc.cmatrix;
  driver.productionStartCollectionMatrices.push_back(rows);
  auto collect = [&](double variation)
  {
    for (std::size_t b = 0; b < driver.numberOfBlocks; ++b)
    {
      const double c = b == 0 ? 120.0 : b + 1uz == driver.numberOfBlocks ? 80.0 : 100.0;
      rows[0] += double3(0, 200 - c, c);
      for (std::size_t n = 1; n < rows.size(); ++n) rows[n] += double3(1, 198, 1);
      if (b == 0) rows[1] += double3(0, -variation, variation);
      driver.blockCollectionMatrices[0].push_back(rows);
    }
  };
  collect(0.0);
  EXPECT_FALSE(driver.checkProduction(10000));
  collect(0.0);
  EXPECT_FALSE(driver.checkProduction(20000));
  const auto& check = driver.outputJson["output"]["tmmc"]["productionChecks"][0];
  EXPECT_EQ(check.at("betConverged"), true) << check.dump();
  EXPECT_EQ(check.at("loadingConverged"), false);
  EXPECT_GT(check.at("maxRelativeLoadingError").get<double>(), 0.05);
  driver.targetRelativeLoadingError.reset();
  collect(0.0);
  EXPECT_TRUE(driver.checkProduction(30000));
  EXPECT_GT(check.at("maxRelativeLoadingError").get<double>(), 0.05);
  // A noisy second increment changes the area itself and should be targeted.
  collect(1.0);
  std::array<double, 1> priority{};
  EXPECT_FALSE(driver.checkProduction(40000, priority));
  EXPECT_EQ(check.at("betConsecutivePasses"), 0) << check.dump();
  EXPECT_GT(check.at("betRelativeAreaError").get<double>(), 0.01);
  EXPECT_EQ(check.at("dominantBETIncrement").at("N"), 1);
  EXPECT_GT(priority[0], 0.0);
}

// An automatic equilibration ends at the latest after 2,000,000 cycles, or after 'TMMCMaximumEquilibrationCycles'.
// The limit was a constant of 1,000,000 cycles, which the slowest runs of CBMC of argon in FAU came close to.
TEST(INPUT_READER_TMMC, the_limit_of_an_automatic_equilibration_is_an_input_option)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = readParallelTMMCExample();
  input["NumberOfWindows"] = "auto";
  input["NumberOfThreads"] = 2;
  input["NumberOfEquilibrationCycles"] = "auto";
  input["TMMCNumberOfWalkers"] = "auto";
  input["Components"][0]["CFCMC_CBMC_SwapProbability"] = 2.0;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 150;
  {
    TemporaryInput file(input, "default_limit", workspace.path());
    InputReader reader(file.path().filename().string());
    EXPECT_TRUE(reader.automaticEquilibration);
    EXPECT_EQ(reader.numberOfEquilibrationCycles, 2000000uz);
  }
  input["TMMCMaximumEquilibrationCycles"] = 350000;
  {
    TemporaryInput file(input, "given_limit", workspace.path());
    InputReader reader(file.path().filename().string());
    EXPECT_TRUE(reader.automaticEquilibration);
    EXPECT_EQ(reader.numberOfEquilibrationCycles, 350000uz);
    ParallelTMMC driver(reader);
    EXPECT_TRUE(driver.automaticEquilibration);
    EXPECT_EQ(driver.numberOfEquilibrationCycles, 350000uz);
  }
  for (const nlohmann::json& value : {nlohmann::json(0), nlohmann::json(-5), nlohmann::json("auto")})
  {
    auto bad = input;
    bad["TMMCMaximumEquilibrationCycles"] = value;
    EXPECT_FALSE(refusalOf(bad, "bad_limit", workspace.path()).empty()) << value.dump();
  }
  // A number of cycles is the limit itself, and a run without equilibration has none.
  auto fixed = input;
  fixed["TMMCNumberOfWalkers"] = 2;
  fixed["NumberOfEquilibrationCycles"] = 20000;
  EXPECT_NE(refusalOf(fixed, "fixed_length", workspace.path()).find("'TMMCMaximumEquilibrationCycles' requires"),
            std::string::npos);
  fixed.erase("TMMCMaximumEquilibrationCycles");
  EXPECT_EQ(refusalOf(fixed, "fixed_length_alone", workspace.path()).find("TMMCMaximumEquilibrationCycles"),
            std::string::npos);
  // Only ParallelTMMC has this limit.
  auto other = input;
  other["SimulationType"] = "MonteCarlo";
  EXPECT_FALSE(refusalOf(other, "other_driver", workspace.path()).empty());
}

TEST(INPUT_READER_TMMC, automatic_walker_and_lambda_sizes_respect_overrides)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = readParallelTMMCExample();
  input["NumberOfWindows"] = "auto";
  input["NumberOfThreads"] = 2;
  input["NumberOfEquilibrationCycles"] = "auto";
  input["TMMCNumberOfWalkers"] = "auto";
  input["NumberOfLambdaBins"] = "auto";
  input["Components"][0]["CFCMC_CBMC_SwapProbability"] = 2.0;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 150;
  auto check = [&](std::size_t bins, std::size_t walkers)
  {
    TemporaryInput file(input, "automatic_grid", workspace.path());
    InputReader reader(file.path().filename().string());
    EXPECT_EQ(reader.numberOfLambdaBins, bins);
    EXPECT_EQ(reader.systems.front().components.front().lambdaGC.numberOfSamplePoints, bins);
    ParallelTMMC driver(reader);
    EXPECT_TRUE(driver.hybridTM);
    EXPECT_TRUE(driver.sharedBias);
    EXPECT_EQ(driver.workerCount(), 2uz);
    ASSERT_EQ(driver.systems.size(), walkers);
    EXPECT_EQ(driver.randoms.size(), walkers);
    EXPECT_EQ(driver.windowBoundaries.size(), walkers + 1uz);
    EXPECT_EQ(driver.systems.back().tmmc.maxMacrostate, 150uz);
    for (const auto& system : driver.systems)
      EXPECT_EQ(system.tmmc.lambdaBinCount(), bins);
  };
  check(8, 19);
  input["NumberOfLambdaBins"] = 6;
  check(6, 13);
  input["NumberOfLambdaBins"] = "auto";
  input["TMMCOptimizeLambda"] = false;
  check(10, 25);
  input["NumberOfLambdaBins"] = 8;
  input["TMMCNumberOfWalkers"] = 4;
  check(8, 4);
  input.erase("TMMCNumberOfWalkers");
  check(8, 2);
  input["NumberOfLambdaBins"] = "six";
  EXPECT_NE(refusalOf(input, "invalid_bins", workspace.path()).find("NumberOfLambdaBins"), std::string::npos);
}

TEST(INPUT_READER_TMMC, parallel_adaptive_controls_and_decoupled_cbmc)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = readParallelTMMCExample();
  input["NumberOfWindows"] = "auto";
  input["NumberOfThreads"] = 8;
  input["TMMCMinimumWalkersPerWindow"] = 2;
  input["NumberOfProductionCycles"] = "auto";
  input["TMMCMaximumProductionCycles"] = 30000;
  input["TMMCTargetRelativeLoadingError"] = 0.02;
  input["ParallelTemperingSwapEvery"] = 50;
  input["NumberOfLambdaBins"] = 7;
  input["Components"][0]["SwapProbability"] = 1.0;
  input["Components"][0]["CFCMC_CBMC_SwapProbability"] = 2.0;
  TemporaryInput temporary(input, "automatic", workspace.path());
  InputReader reader(temporary.path().filename().string());
  EXPECT_TRUE(reader.tmmcAutomaticWindows);
  EXPECT_EQ(reader.tmmcNumberOfWindows, 4uz);
  EXPECT_EQ(reader.tmmcMinimumWalkersPerWindow, 2uz);
  EXPECT_FALSE(reader.tmmcCombinePathways);
  auto combined = input;
  combined["TMMCCombinePathways"] = true;
  TemporaryInput mixedInput(combined, "combined", workspace.path());
  InputReader mixedReader(mixedInput.path().filename().string());
  EXPECT_TRUE(mixedReader.tmmcCombinePathways);
  auto pure = combined;
  pure["Components"][0].erase("SwapProbability");
  EXPECT_NE(refusalOf(pure, "pure_fractional", workspace.path()).find("TMMCCombinePathways"), std::string::npos);
  combined["TMMCCombinePathways"] = 1;
  EXPECT_NE(refusalOf(combined, "bad_combination", workspace.path()).find("TMMCCombinePathways"), std::string::npos);
  EXPECT_TRUE(reader.tmmcAdaptiveWalkers);
  EXPECT_FALSE(reader.tmmcTraceFractionalMolecule);
  EXPECT_DOUBLE_EQ(reader.tmmcFractionalIdentityExchangeFraction, 0.0);
  constexpr auto exchange = Move::Types::FractionalIdentityExchange;
  EXPECT_EQ(reader.systems[0].components[0].mc_moves_probabilities.getProbability(exchange), 0.0);
  auto independent = input;
  independent["Components"][0]["FractionalIdentityExchangeProbability"] = 2.5;
  TemporaryInput exchangeInput(independent, "independent", workspace.path());
  InputReader exchangeReader(exchangeInput.path().filename().string());
  EXPECT_EQ(exchangeReader.systems[0].components[0].mc_moves_probabilities.getProbability(exchange), 2.5);
  independent["TMMCFractionalIdentityExchangeFraction"] = 0.5;
  EXPECT_FALSE(refusalOf(independent, "conflicting_exchange", workspace.path()).empty());
  independent.erase("TMMCFractionalIdentityExchangeFraction");
  independent["Components"][0]["FractionalIdentityExchangeProbability"] = -0.5;
  EXPECT_FALSE(refusalOf(independent, "negative_exchange", workspace.path()).empty());
  independent["Components"][0]["FractionalIdentityExchangeProbability"] = true;
  EXPECT_FALSE(refusalOf(independent, "boolean_exchange", workspace.path()).empty());
  auto pooled = input;
  pooled["NumberOfThreads"] = 2;
  pooled["TMMCNumberOfWalkers"] = 8;
  EXPECT_TRUE(reader.tmmcAdaptiveCeiling);
  EXPECT_FALSE(reader.tmmcSharedBias);
  auto cooperative = pooled;
  cooperative["TMMCSharedBias"] = true;
  cooperative["NumberOfEquilibrationCycles"] = "auto";
  TemporaryInput sharedInput(cooperative, "shared_bias", workspace.path());
  InputReader sharedReader(sharedInput.path().filename().string());
  EXPECT_TRUE(sharedReader.tmmcSharedBias);
  EXPECT_TRUE(sharedReader.tmmcHybridTM);
  EXPECT_FALSE(sharedReader.tmmcVaporRoot);
  EXPECT_FALSE(reader.tmmcHybridTM);  // Fixed equilibration length.
  auto noSharing = cooperative;
  noSharing["TMMCSharedBias"] = false;
  TemporaryInput unsharedInput(noSharing, "unshared", workspace.path());
  InputReader unsharedReader(unsharedInput.path().filename().string());
  EXPECT_FALSE(unsharedReader.tmmcHybridTM);
  EXPECT_FALSE(unsharedReader.tmmcSharedBias);
  cooperative["TMMCBiasMethod"] = "WangLandau";
  TemporaryInput wangLandauInput(cooperative, "shared_wl", workspace.path());
  InputReader wangLandauReader(wangLandauInput.path().filename().string());
  EXPECT_FALSE(wangLandauReader.tmmcHybridTM);
  EXPECT_TRUE(wangLandauReader.tmmcSharedBias);
  auto hybrid = cooperative;
  hybrid.erase("TMMCSharedBias");
  hybrid["TMMCBiasMethod"] = "HybridTM";
  hybrid["TMMCEOSRoot"] = "Vapor";
  TemporaryInput hybridInput(hybrid, "hybrid", workspace.path());
  InputReader hybridReader(hybridInput.path().filename().string());
  EXPECT_TRUE(hybridReader.tmmcHybridTM);
  EXPECT_TRUE(hybridReader.tmmcSharedBias);
  EXPECT_TRUE(hybridReader.tmmcVaporRoot);
  EXPECT_DOUBLE_EQ(hybridReader.tmmcRefinementTolerances.linkDrift, 1.0);
  EXPECT_DOUBLE_EQ(hybridReader.tmmcRefinementTolerances.windowDrift, 1.0);
  EXPECT_DOUBLE_EQ(hybridReader.tmmcRefinementTolerances.biasChange, 0.5);
  auto tuned = hybrid;
  tuned.erase("TMMCBiasMethod");
  tuned["TMMCLocalFugacityRefinement"] = true;
  tuned["TMMCEquilibrationWindowDrift"] = 0.8;
  TemporaryInput windowInput(tuned, "window_drift", workspace.path());
  InputReader windowReader(windowInput.path().filename().string());
  EXPECT_DOUBLE_EQ(windowReader.tmmcRefinementTolerances.linkDrift, 0.8);
  EXPECT_DOUBLE_EQ(windowReader.tmmcRefinementTolerances.biasChange, 0.5);
  tuned["TMMCEquilibrationLinkDrift"] = 0.23;
  tuned["TMMCEquilibrationBiasChange"] = 0.37;
  TemporaryInput tunedInput(tuned, "tuned_hybrid", workspace.path());
  InputReader tunedReader(tunedInput.path().filename().string());
  EXPECT_DOUBLE_EQ(tunedReader.tmmcRefinementTolerances.linkDrift, 0.23);
  EXPECT_DOUBLE_EQ(tunedReader.tmmcRefinementTolerances.windowDrift, 0.8);
  EXPECT_DOUBLE_EQ(tunedReader.tmmcRefinementTolerances.biasChange, 0.37);
  for (const char* key : {"TMMCEquilibrationWindowDrift", "TMMCEquilibrationLinkDrift", "TMMCEquilibrationBiasChange"})
  {
    auto invalid = cooperative;
    invalid[key] = 0.5;
    EXPECT_NE(refusalOf(invalid, "wl_tolerance", workspace.path()).find(key), std::string::npos);
    invalid = hybrid;
    for (const auto& value : nlohmann::json::array({0, -0.5, true, "0.5"}))
    {
      invalid[key] = value;
      EXPECT_NE(refusalOf(invalid, "invalid_tolerance", workspace.path()).find(key), std::string::npos);
    }
  }
  hybrid["TMMCSharedBias"] = false;
  EXPECT_FALSE(refusalOf(hybrid, "no_pool", workspace.path()).empty());
  hybrid["TMMCBiasMethod"] = "Unknown";
  EXPECT_FALSE(refusalOf(hybrid, "unknown_bias", workspace.path()).empty());
  hybrid["TMMCBiasMethod"] = "WangLandau";
  hybrid["TMMCEOSRoot"] = "Unknown";
  EXPECT_FALSE(refusalOf(hybrid, "unknown_root", workspace.path()).empty());
  cooperative["TMMCSharedBias"] = 1;
  EXPECT_FALSE(refusalOf(cooperative, "shared_type", workspace.path()).empty());
  cooperative["TMMCSharedBias"] = true;
  cooperative["NumberOfEquilibrationCycles"] = 5000;
  EXPECT_FALSE(refusalOf(cooperative, "shared_fixed", workspace.path()).empty());
  pooled["TMMCAdaptiveCeiling"] = false;
  pooled["TMMCAdaptiveWalkers"] = false;
  pooled["TMMCTraceFractionalMolecule"] = true;
  pooled["TMMCFractionalIdentityExchangeFraction"] = 0.5;
  TemporaryInput poolInput(pooled, "pooled", workspace.path());
  InputReader poolReader(poolInput.path().filename().string());
  EXPECT_EQ(poolReader.numberOfThreads, 2uz);
  EXPECT_EQ(poolReader.tmmcNumberOfWindows, 4uz);
  EXPECT_FALSE(poolReader.tmmcAdaptiveWalkers);
  EXPECT_FALSE(poolReader.tmmcAdaptiveCeiling);
  auto badCeiling = pooled;
  badCeiling["TMMCAdaptiveCeiling"] = 1;
  EXPECT_FALSE(refusalOf(badCeiling, "ceiling_type", workspace.path()).empty());
  EXPECT_TRUE(poolReader.tmmcTraceFractionalMolecule);
  EXPECT_DOUBLE_EQ(poolReader.tmmcFractionalIdentityExchangeFraction, 0.5);
  for (double fraction : {-0.1, 1.1})
  {
    auto bad = pooled;
    bad["TMMCFractionalIdentityExchangeFraction"] = fraction;
    EXPECT_FALSE(refusalOf(bad, std::format("fraction_{}", fraction), workspace.path()).empty());
  }
  auto badTrace = pooled;
  badTrace["TMMCTraceFractionalMolecule"] = 1;
  EXPECT_FALSE(refusalOf(badTrace, "trace_type", workspace.path()).empty());
  for (int count : {0, 7})
  {
    auto bad = pooled;
    bad["TMMCNumberOfWalkers"] = count;
    EXPECT_FALSE(refusalOf(bad, std::format("walkers_{}", count), workspace.path()).empty());
  }
  auto numeric = pooled;
  numeric["NumberOfWindows"] = 4;
  EXPECT_FALSE(refusalOf(numeric, "numeric_windows", workspace.path()).empty());
  pooled["TMMCAdaptiveWalkers"] = 1;
  EXPECT_FALSE(refusalOf(pooled, "adaptive_type", workspace.path()).empty());
  EXPECT_EQ(reader.tmmcSwapEvery, 50uz);
  EXPECT_TRUE(reader.tmmcAutomaticProduction);
  EXPECT_EQ(reader.numberOfProductionCycles, 30000uz);
  EXPECT_DOUBLE_EQ(reader.tmmcTargetRelativeLoadingError.value(), 0.02);
  for (const char* key : {"TMMCMinimumWalkersPerWindow", "TMMCMaximumProductionCycles", "TMMCTargetRelativeLoadingError"})
  {
    auto bad = input;
    bad[key] = 0;
    EXPECT_FALSE(refusalOf(bad, key, workspace.path()).empty());
  }
  input["Components"][0]["SwapConventionalProbability"] = 1.0;
  EXPECT_FALSE(refusalOf(input, "unsupported_mix", workspace.path()).empty());
}

static nlohmann::json whamStoppingInput()
{
  auto input = betStoppingInput();
  input.erase("TMMCTargetRelativeBETAreaError");
  input.erase("NumberOfWindows");
  input["SimulationType"] = "ReweightedHistogram";
  auto& system = input["Systems"][0];
  system.erase("ExternalTemperature");
  system.erase("ExternalPressure");
  system["ExternalTemperatures"] = {111.58};
  system["ExternalPressures"] = {40530.0, 50662.5};
  return input;
}

// The Henry coefficient and the filling scouts place the pressures, the range and the first bias. They had fixed seeds:
// runs that differed only in 'RandomSeed' all started from the same estimates. One test for each driver: the Widom
// insertions take most of the time.
template <typename Driver>
static void expectScoutsToFollowTheSeed(nlohmann::json input, const std::filesystem::path& directory)
{
  input["ReweightingPressureRange"] = "auto";
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = "auto";
  input["BETScoutMaximumCycles"] = 1000;
  const auto estimates = [&](std::size_t seed)
  {
    input["RandomSeed"] = seed;
    TemporaryInput file(input, "scout_seed", directory);
    InputReader reader(file.path().filename().string());
    const Driver driver(reader);
    return std::array{driver.nitrogenBETPressurePlan.value().henryCoefficientPerCell,
                      driver.nitrogenBETFillingCeiling.value().meanOccupancy};
  };
  const auto first = estimates(12), other = estimates(13);
  EXPECT_NE(first[0], other[0]);
  EXPECT_NE(first[1], other[1]);
  EXPECT_NEAR(other[0] / first[0], 1.0, 0.1);
}

TEST(INPUT_READER, the_seed_of_the_run_reaches_the_scouts_of_parallel_tmmc)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  expectScoutsToFollowTheSeed<ParallelTMMC>(betStoppingInput(), workspace.path());
}

TEST(INPUT_READER, the_seed_of_the_run_reaches_the_scouts_of_wham)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = whamStoppingInput();
  input["Systems"][0]["ExternalPressures"] = "auto";
  expectScoutsToFollowTheSeed<ReweightedHistogram>(input, workspace.path());
}

TEST(INPUT_READER, wham_sampling_pressure_count_requires_an_automatic_ladder)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = whamStoppingInput();
  auto read = [&]()
  {
    TemporaryInput file(input, "wham_count", workspace.path());
    return InputReader(file.path().filename().string());
  };
  EXPECT_FALSE(read().whamNumberOfPressures);
  input["WHAMNumberOfPressures"] = "auto";
  EXPECT_THROW(read(), std::runtime_error);
  input["Systems"][0]["ExternalPressures"] = "auto";
  input["NumberOfThreads"] = 4;
  EXPECT_EQ(read().whamNumberOfPressures, 0uz);
  input["WHAMNumberOfPressures"] = 51;
  auto reader = read();
  EXPECT_EQ(reader.whamNumberOfPressures, 51uz);
  EXPECT_EQ(reader.wham.threads, 4uz);
  for (const auto& value : nlohmann::json::array({-1, 0, 1, 1.5, true, "51", nullptr}))
  {
    input["WHAMNumberOfPressures"] = value;
    EXPECT_THROW(read(), std::runtime_error);
  }
}

TEST(INPUT_READER, wham_independent_production_targets)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = whamStoppingInput();
  auto read = [&](const auto& data)
  {
    TemporaryInput file(data, "wham_targets", workspace.path());
    return InputReader(file.path().filename().string());
  };
  auto defaults = read(input);
  EXPECT_EQ(defaults.wham.targetRelativeLoadingError, 0.01);
  EXPECT_FALSE(defaults.wham.targetRelativeBETAreaError);
  input["WHAMTargetRelativeBETAreaError"] = 0.01;
  auto area = read(input);
  EXPECT_FALSE(area.wham.targetRelativeLoadingError);
  EXPECT_EQ(area.wham.targetRelativeBETAreaError, 0.01);
  auto invalid = input;
  invalid["ComputeBET"] = false;
  EXPECT_THROW(read(invalid), std::runtime_error);
  invalid = input;
  invalid["ReweightingTemperatures"] = {120.0};
  EXPECT_THROW(read(invalid), std::runtime_error);
  input["Systems"][0]["ExternalTemperatures"] = {111.58, 120.0};
  EXPECT_THROW(read(input), std::runtime_error);
  input["WHAMTargetRelativeLoadingError"] = 0.05;
  auto both = read(input);
  EXPECT_EQ(both.wham.targetRelativeLoadingError, 0.05);
  EXPECT_EQ(both.wham.targetRelativeBETAreaError, 0.01);
}

// For Z = 1 + C(x + x^2 + ...), changing C across blocks changes the
// Henry slope but leaves the BET area fixed. Squaring Z doubles the area.
static void whamBETSamples(ReweightedHistogram& simulation, bool doubled = false)
{
  simulation.reweightingSamples.assign(simulation.numberOfReplicas, {});
  for (std::size_t i = 0; i < simulation.numberOfReplicas; ++i)
    for (std::uint32_t block = 0; block < 5; ++block)
    {
      const double c = doubled ? 100.0 : 80.0 + 10.0 * block;
      double power = 1.0;
      for (std::uint32_t n = 0; n <= 32; ++n)
      {
        const double coefficient = n == 0 ? 1.0 : doubled ? 2 * c + (n - 1) * c * c : c;
        simulation.reweightingSamples[i].push_back({0.0, n, block, 1000.0 * coefficient * power});
        power *= simulation.pressures[i] / 101325.0;
      }
    }
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, a_persistent_fallback_is_not_precision_convergence)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = whamStoppingInput();
  input["WHAMTargetRelativeBETAreaError"] = 0.01;
  TemporaryInput file(input, "wham_fallback", workspace.path());
  InputReader reader(file.path().filename().string());
  ReweightedHistogram driver(reader);
  driver.setup();
  driver.reweightingNumberOfPressures = 4;
  whamBETSamples(driver, true);
  auto& output = driver.outputJson["output"];
  for (std::size_t k = 1; k <= 3; ++k)
  {
    EXPECT_FALSE(driver.checkProductionPrecision(k * 10000));
    const auto& check = output.at("productionChecks").back();
    ASSERT_EQ(check.at("betStatus"), "Inconsistent") << check.dump();
    EXPECT_EQ(check.at("invalidBETChecks"), k);
    EXPECT_EQ(check.at("betValid"), false);
    EXPECT_EQ(check.at("betConverged"), false);
    EXPECT_FALSE(check.contains("betAreaError"));
    EXPECT_EQ(output.at("productionConverged"), false);
    EXPECT_EQ(output.contains("terminationReason"), k == 3);
  }
  EXPECT_EQ(output.at("terminationReason"), "NoValidBETWindow");
  driver.wham.targetRelativeLoadingError = 0.001;
  whamBETSamples(driver);
  EXPECT_FALSE(driver.checkProductionPrecision(40000));
  EXPECT_FALSE(output.contains("terminationReason"));
  EXPECT_EQ(output.at("productionChecks").back().at("loadingConverged"), false);
}

// An isotherm of 750 molecules in a cell with attraction between them, which turns into a step at a tenth of the
// saturation pressure: ln(P / P0) = ln(occupancy / (1 - occupancy)) - attraction (occupancy - 1/2) + ln(0.1).
static std::vector<SimulatedIsothermPoint> steppedIsotherm(double attraction)
{
  std::vector<SimulatedIsothermPoint> points;
  for (std::size_t i = 0; i < 400; ++i)
  {
    const double logPressure = std::log(1.0e-5) * (1.0 - static_cast<double>(i) / 399.0);
    double low = 0.0, high = 1.0;
    while (high - low > 1e-14)
    {
      const double middle = 0.5 * (low + high);
      const double value = std::log(middle / (1.0 - middle)) - attraction * (middle - 0.5) + std::log(0.1);
      (value < logPressure ? low : high) = middle;
    }
    points.push_back({101325.0 * std::exp(logPressure), 750.0 * low});
  }
  return points;
}

// A run may only say that there is no BET window if its errors leave no room for one. Here the isotherm loses its valid
// windows at a certain attraction, and the blocks of the run differ in it.
TEST(REWEIGHTED_HISTOGRAM_WHAM, a_missing_bet_window_has_to_be_missing_within_the_error)
{
  const BETProbeProperties probe{.crossSection = 14.2, .liquidVolume = 47.5, .saturationPressure = 101325.0};
  const auto fitOf = [&](const auto& points) { return fitNitrogenBET(points, 10000.0, 60000.0, probe); };
  double valid = 0.0, missing = 3.8;
  ASSERT_TRUE(fitOf(steppedIsotherm(valid)).monolayerPressureConsistent);
  ASSERT_FALSE(fitOf(steppedIsotherm(missing)).monolayerPressureConsistent);
  while (missing - valid > 1e-4)
  {
    const double middle = 0.5 * (valid + missing);
    (fitOf(steppedIsotherm(middle)).monolayerPressureConsistent ? valid : missing) = middle;
  }

  const double distance = 0.2;
  const auto points = steppedIsotherm(missing + distance);
  const auto fit = fitOf(points);
  ASSERT_FALSE(fit.monolayerPressureConsistent);
  const auto excluded = [&](double error, double noise)
  {
    // five leave-one-out isotherms, for an attraction with this 95 % interval
    const double step = error / (studentTCriticalValue(4) * std::sqrt(0.8 * 10.0));
    std::vector<std::vector<SimulatedIsothermPoint>> isotherms;
    for (const double k : {-2.0, -1.0, 0.0, 1.0, 2.0})
    {
      auto& isotherm = isotherms.emplace_back(steppedIsotherm(missing + distance + k * step));
      for (auto& point : isotherm)
        if (point.pressure < 10.0) point.moleculesPerCell *= 1.0 + k * noise;
    }
    return noBETWindowWithinError(fit, points, isotherms, 10000.0, 60000.0, probe);
  };
  EXPECT_TRUE(excluded(0.25 * distance, 0.0));
  EXPECT_FALSE(excluded(2.0 * distance, 0.0));
  // An error of 20 % where there is less than one molecule in a cell is no reason to go on.
  EXPECT_TRUE(excluded(0.25 * distance, 0.2 / (studentTCriticalValue(4) * std::sqrt(0.8 * 10.0))));
  // no error, no conclusion
  EXPECT_FALSE(noBETWindowWithinError(fit, points, {}, 10000.0, 60000.0, probe));
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, a_missing_bet_window_counts_in_consecutive_checks_with_the_same_status)
{
  nlohmann::json prior = {{"cycles", 10}, {"estimator", "local"}, {"betStatus", "CondensationLimited"},
                          {"invalidBETChecks", 2}};
  nlohmann::json check = {{"cycles", 20}, {"estimator", "local"}, {"betStatus", "CondensationLimited"},
                          {"noBETWindowWithinError", true}};
  EXPECT_TRUE(persistentInvalidBET(check, &prior, true));
  EXPECT_FALSE(persistentInvalidBET(check, &prior, false));
  EXPECT_EQ(check.at("invalidBETChecks"), 0);
  prior["estimator"] = "global";
  EXPECT_FALSE(persistentInvalidBET(check, &prior, true));
  EXPECT_EQ(check.at("invalidBETChecks"), 1);
  prior["estimator"] = "local";
  prior["cycles"] = 20;
  EXPECT_FALSE(persistentInvalidBET(check, &prior, true));
  prior["cycles"] = 10;
  prior["betStatus"] = "PlateauFallback";
  EXPECT_FALSE(persistentInvalidBET(check, &prior, true));
  prior["betStatus"] = "CondensationLimited";
  check["noBETWindowWithinError"] = false;
  EXPECT_FALSE(persistentInvalidBET(check, &prior, true));
  EXPECT_EQ(check.at("invalidBETChecks"), 0);
  check["noBETWindowWithinError"] = true;
  check["betStatus"] = prior["betStatus"] = "Valid";
  EXPECT_FALSE(persistentInvalidBET(check, &prior, true));
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, the_reason_to_end_without_a_bet_area_follows_the_status_of_the_fit)
{
  nlohmann::json check = {{"betStatus", "NoMonolayerPoint"}, {"invalidBETChecks", 3}};
  EXPECT_EQ(noBETAreaReason(check), "NoMonolayerPoint");
  auto report = noBETAreaConclusion("TMMC", 50000uz, check);
  EXPECT_TRUE(report.starts_with("TMMC finished after 50000 cycles: the isotherm has no BET area (NoMonolayerPoint).\n"))
      << report;
  EXPECT_TRUE(report.contains("none of them contains a maximum of n(1-x)^2")) << report;
  EXPECT_TRUE(report.contains("3 consecutive checks")) << report;
  // (every other status means that no window meets the criteria)
  for (const std::string status : {"CondensationLimited", "PlateauFallback", "Inconsistent", "Unavailable"})
  {
    check["betStatus"] = status;
    EXPECT_EQ(noBETAreaReason(check), "NoValidBETWindow");
    report = noBETAreaConclusion("WHAM", 30000uz, check);
    EXPECT_TRUE(report.contains("no BET area (NoValidBETWindow)")) << report;
    EXPECT_TRUE(report.contains("No pressure window meets the BET criteria (BET status " + status + ")")) << report;
    EXPECT_FALSE(report.contains("WARNING")) << report;
  }
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, bet_only_confirms_across_restart_and_requires_stable_area)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = whamStoppingInput();
  input["WHAMTargetRelativeBETAreaError"] = 0.01;
  TemporaryInput file(input, "wham_bet", workspace.path());
  InputReader reader(file.path().filename().string());
  ReweightedHistogram driver(reader);
  driver.setup();
  whamBETSamples(driver);
  EXPECT_FALSE(driver.checkProductionPrecision(10000));
  const auto& first = driver.outputJson["output"]["productionChecks"][0];
  ASSERT_EQ(first.at("betConsecutivePasses"), 1) << first.dump();
  EXPECT_TRUE(first.at("loadingConverged").is_null());
  EXPECT_GT(first.at("maxRelativeLoadingError").get<double>(), 0.05);
  {
    std::ofstream out("restart.bin", std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << driver;
  }
  InputReader other(file.path().filename().string());
  ReweightedHistogram resumed(other);
  resumed.wham.targetRelativeLoadingError = 0.1;
  resumed.wham.targetRelativeBETAreaError.reset();
  {
    std::ifstream in("restart.bin", std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> resumed;
  }
  EXPECT_FALSE(resumed.wham.targetRelativeLoadingError);
  EXPECT_EQ(resumed.wham.targetRelativeBETAreaError, 0.01);
  EXPECT_TRUE(resumed.checkProductionPrecision(20000));
  auto& checks = resumed.outputJson["output"]["productionChecks"];
  EXPECT_EQ(checks.back().at("betConverged"), true);
  whamBETSamples(resumed, true);
  EXPECT_FALSE(resumed.checkProductionPrecision(30000));
  EXPECT_EQ(checks.back().at("betConsecutivePasses"), 1) << checks.back().dump();
  EXPECT_NEAR(checks.back().at("betRelativeChange").get<double>(), 1.0, 0.001);
  EXPECT_TRUE(resumed.checkProductionPrecision(40000));
  resumed.reweightingNumberOfPressures = 2;
  EXPECT_FALSE(resumed.checkProductionPrecision(50000));
  EXPECT_EQ(checks.back().at("betValid"), false);
  EXPECT_EQ(resumed.successfulChecks, 0uz);
}

// One check with a low error does not end the production where the checks before it had a larger one: the error that is
// compared with the target is that of all checks together, each brought to the present length of the production.
TEST(REWEIGHTED_HISTOGRAM_WHAM, the_bet_error_that_stops_a_run_is_that_of_all_checks)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = whamStoppingInput();
  input["WHAMTargetRelativeBETAreaError"] = 0.01;
  TemporaryInput file(input, "wham_pooled_error", workspace.path());
  InputReader reader(file.path().filename().string());
  ReweightedHistogram driver(reader);
  driver.setup();
  whamBETSamples(driver);
  auto& checks = driver.outputJson["output"]["productionChecks"];

  // the first check on its own is compared with its own error
  EXPECT_FALSE(driver.checkProductionPrecision(10000));
  ASSERT_EQ(checks.back().at("betStatus"), "Valid") << checks.back().dump();
  EXPECT_NEAR(checks.back().at("betPooledRelativeAreaError").get<double>(),
              checks.back().at("betRelativeAreaError").get<double>(), 1.0e-12);

  // the same samples have next to no error of their own at every later check
  const double first = 0.028;
  checks.back()["betRelativeAreaError"] = first;
  for (std::size_t k = 2; k <= 4; ++k)
  {
    const bool converged = driver.checkProductionPrecision(k * 10000);
    const auto& check = checks.back();
    EXPECT_LT(check.at("betRelativeAreaError").get<double>(), 1.0e-3);
    EXPECT_EQ(check.at("betErrorEstimates"), k);
    // k estimates of variance times length with the weights 1 ... k, of which the first is not nought, at k times the
    // length of the first
    const double expected = first * std::sqrt(2.0 / static_cast<double>(k * k * (k + 1)));
    EXPECT_NEAR(check.at("betPooledRelativeAreaError").get<double>(), expected, 1.0e-3 * expected);
    EXPECT_EQ(check.at("precise"), expected <= 0.01) << k;
    EXPECT_EQ(converged, k == 4);
  }
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, combined_targets_require_dilute_loading_precision)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = whamStoppingInput();
  input["WHAMTargetRelativeBETAreaError"] = 0.01;
  input["WHAMTargetRelativeLoadingError"] = 0.05;
  TemporaryInput file(input, "wham_both", workspace.path());
  InputReader reader(file.path().filename().string());
  ReweightedHistogram driver(reader);
  driver.setup();
  whamBETSamples(driver);
  EXPECT_FALSE(driver.checkProductionPrecision(10000));
  EXPECT_FALSE(driver.checkProductionPrecision(20000));
  const auto& last = driver.outputJson["output"]["productionChecks"].back();
  EXPECT_EQ(last.at("betConverged"), true) << last.dump();
  EXPECT_EQ(last.at("loadingConverged"), false);
  EXPECT_EQ(driver.successfulChecks, 0uz);
  whamBETSamples(driver, true);
  EXPECT_FALSE(driver.checkProductionPrecision(30000));
  EXPECT_TRUE(driver.checkProductionPrecision(40000));

  // The same precise samples cannot certify either target after unsuccessful equilibration.
  driver.automaticEquilibration = true;
  driver.stationaryChecks = 0uz;
  EXPECT_FALSE(driver.checkProductionPrecision(50000));
  const auto& ineligible = driver.outputJson["output"]["productionChecks"].back();
  EXPECT_EQ(ineligible.at("complete"), true);
  EXPECT_EQ(ineligible.at("betValid"), true);
  EXPECT_EQ(ineligible.at("loadingConverged"), false);
  EXPECT_EQ(ineligible.at("betConverged"), false);
  EXPECT_EQ(ineligible.at("consecutive"), 0);
}

TEST(REWEIGHTED_HISTOGRAM_WHAM, incomplete_temperature_grid_omits_partial_bet_estimates)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = whamStoppingInput();
  input["WHAMTargetRelativeBETAreaError"] = 0.01;
  input["WHAMTargetRelativeLoadingError"] = 0.05;
  TemporaryInput file(input, "wham_incomplete_grid", workspace.path());
  InputReader reader(file.path().filename().string());
  ReweightedHistogram driver(reader);
  driver.setup();
  whamBETSamples(driver);
  EXPECT_FALSE(driver.checkProductionPrecision(10000));
  const auto& checks = driver.outputJson["output"]["productionChecks"];
  ASSERT_EQ(checks.back().at("betValid"), true);

  // The colder target puts almost all the weight on sparsely sampled high loadings.
  driver.reweightingTemperatures.push_back(10.0);
  EXPECT_FALSE(driver.checkProductionPrecision(20000));
  const auto& incomplete = checks.back();
  EXPECT_EQ(incomplete.at("cycles"), 20000);
  EXPECT_EQ(incomplete.at("complete"), false);
  EXPECT_EQ(incomplete.at("betValid"), false);
  EXPECT_EQ(incomplete.at("betConsecutivePasses"), 0);
  for (const auto* key : {"betArea", "betAreaError", "betRelativeAreaError", "betWindow", "maxRelativeLoadingError"})
    EXPECT_FALSE(incomplete.contains(key)) << key;
}

TEST(INPUT_READER, wham_rejects_invalid_ladder_and_stopping_options)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  auto input = nlohmann::json::parse(input_reader_fixtures::kTmmcSimulationJson);
  input["SimulationType"] = "ReweightedHistogram";
  input["ComputeBET"] = true;
  input["Components"][0]["CreateNumberOfMolecules"] = 0;
  setBETProbeProperties(input["Components"][0]);
  auto reject = [&](std::string key, nlohmann::json value)
  {
    auto invalid = input;
    invalid[key] = value;
    TemporaryInput file(std::move(invalid), key, workspace.path());
    EXPECT_THROW(InputReader reader(file.path().filename().string()), std::runtime_error) << key;
  };
  input["NumberOfProductionCycles"] = 10000;
  reject("WHAMMaximumProductionCycles", 20000);
  reject("WHAMTargetRelativeLoadingError", 0.02);
  reject("WHAMTargetRelativeBETAreaError", 0.02);
  input["NumberOfProductionCycles"] = "auto";
  reject("WHAMTargetRelativeLoadingError", 0.0);
  reject("WHAMTargetRelativeLoadingError", 1.0);
  for (const auto& value : nlohmann::json::array({-0.1, 0, 1.0, 1.1, true, "0.01", nullptr}))
    reject("WHAMTargetRelativeBETAreaError", value);
  reject("WHAMMaximumProductionCycles", 0);
  input["NumberOfBlocks"] = 5;
  reject("WHAMMaximumProductionCycles", 9);
  reject("WHAMAdaptivePressureLadder", "true");
  reject("WHAMOptimizeLambda", 0);
  reject("WHAMEOSRoot", "Liquid");
  reject("WHAMLambdaBiasMethod", "invalid");
  reject("NumberOfThreads", 0);
}

namespace
{
// Two neutral sites on each side of the host-guest interaction. Only the
// permanent bond moments can produce a field on the polarizable probe.
void writeDipoleAdsorbent(const TemporaryDirectory& workspace)
{
  auto ff = nlohmann::json::parse(input_reader_fixtures::kTmmcForceFieldJson);
  ff["CutOff"] = ff["CutOffCoulomb"] = 6.0;
  ff["EwaldPrecision"] = 1.e-4;
  for (auto& site : ff["PseudoAtoms"])
    if (site["name"] == "CH4") site["polarizability"] = 0.35;
  for (auto& pair : ff["SelfInteractions"])
    if (pair["name"] == "CH4") pair["parameters"] = {12.0, 3.45};
  workspace.write("force_field.json", ff.dump());
  workspace.write("host.cif", R"(data_host
_symmetry_space_group_name_H-M 'P1'
_symmetry_Int_Tables_number 1
_cell_length_a 14
_cell_length_b 14
_cell_length_c 14
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0.45 0.5 0.5
C2 C 0.55 0.5 0.5
)");
  workspace.write("host.json", R"({"Type":"Rigid","BondDipoles":[[0,1,-0.4]]})");
  auto probe = nlohmann::json::parse(molecule_fixtures::kMethaneJson);
  probe["pseudoAtoms"] = nlohmann::json::array({{"CH4", {0.0, 0.0, -0.6}}, {"CH4", {0.0, 0.0, 0.6}}});
  probe["BondDipoles"] = {{0, 1, 0.3}};
  workspace.write("probe.json", probe.dump());
}

nlohmann::json dipoleAdsorptionInput(bool tmmc, std::string_view move)
{
  auto input = tmmc ? betStoppingInput() : whamStoppingInput();
  input.erase("TMMCTargetRelativeBETAreaError");
  input["NumberOfInitializationCycles"] = 0;
  input["NumberOfEquilibrationCycles"] = tmmc ? 0 : 30;
  input["NumberOfProductionCycles"] = 1100;
  input["RandomSeed"] = 108;
  input["NumberOfThreads"] = 2;
  input["ParallelTemperingSwapEvery"] = 2;
  input["NumberOfLambdaBins"] = 5;
  input["ReweightingPressureRange"] = {20000.0, 14000000.0};
  input["ReweightingNumberOfPressures"] = 100;
  auto& host = input["Systems"][0];
  host["Name"] = "host";
  host["FrameworkDefinition"] = "host.json";
  host["HeliumVoidFraction"] = 1.0;
  host["ChargeMethod"] = "Ewald";
  host["ComputePolarization"] = true;
  host["UseEwaldGuestPolarization"] = true;
  host["MacroStateMaximumNumberOfMolecules"] = 5;
  if (tmmc)
  {
    host["ExternalTemperature"] = 300.0;
    host["ExternalPressure"] = 5.e6;
  }
  else
  {
    host["ExternalTemperatures"] = {300.0};
    host["ExternalPressures"] = {2.e6, 4.e6};
  }
  auto& probe = input["Components"][0];
  probe.erase("SwapProbability");
  probe.erase("ReinsertionProbability");
  probe["Name"] = "probe";
  probe["RotationProbability"] = 1.0;
  probe["SaturationPressure"] = 4.e7;
  probe[std::string(move)] = 6.0;
  return input;
}

void checkDipoleWalker(const System& system)
{
  ASSERT_TRUE(system.hasBondDipoles());
  ASSERT_EQ(system.components.front().bondDipoles.size(), 1uz);
  ASSERT_TRUE(system.framework);
  ASSERT_EQ(system.framework->bondDipoleDefinitions.size(), 1uz);
  System reference = system;
  reference.rebuildConfigurationDerivedState();
  EXPECT_NEAR(system.runningEnergies.potentialEnergy(), reference.runningEnergies.potentialEnergy(), 1.e-7);
  EXPECT_NEAR(system.runningEnergies.polarization, reference.runningEnergies.polarization, 1.e-9);
  ASSERT_FALSE(reference.storedEik.empty());
  ASSERT_EQ(system.storedEik.size(), reference.storedEik.size());
  for (std::size_t k = 0; k < reference.storedEik.size(); ++k)
  {
    ASSERT_NEAR(std::abs(system.storedEik.sum[k] - reference.storedEik.sum[k]), 0.0, 1.e-10) << k;
    const auto& groups = reference.storedEik.groups(k);
    for (std::size_t g = 0; g < groups.size(); ++g)
      ASSERT_NEAR(std::abs(system.storedEik.groups(k)[g] - groups[g]), 0.0, 1.e-10) << k << " group " << g;
  }
  const auto actual = system.spanOfMoleculeElectricField();
  const auto expected = reference.spanOfMoleculeElectricField();
  ASSERT_EQ(actual.size(), expected.size());
  for (std::size_t i = 0; i < actual.size(); ++i)
    ASSERT_NEAR((actual[i] - expected[i]).length(), 0.0, 1.e-7) << i;
}

void checkDipoleBET(const nlohmann::json& fit, const auto& points)
{
  // Refit y = x / (n (1-x)) directly from the reported isotherm.
  ASSERT_FALSE(fit.at("plateauReading").get<bool>());
  const auto low = fit.at("windowLow").get<double>();
  const auto high = fit.at("windowHigh").get<double>();
  double count = 0.0, sx = 0.0, sy = 0.0, sxx = 0.0, sxy = 0.0;
  for (const auto& point : points)
  {
    const double x = point.pressure / 4.e7;
    if (x < low - 1.e-12 || x > high + 1.e-12) continue;
    const double y = x / (point.moleculesPerCell * (1.0 - x));
    ++count;
    sx += x;
    sy += y;
    sxx += x * x;
    sxy += x * y;
  }
  ASSERT_GE(count, 5.0);
  const double slope = (count * sxy - sx * sy) / (count * sxx - sx * sx);
  const double line = 1.0 / (slope + (sy - slope * sx) / count);
  ASSERT_GT(line, 0.0);
  // The capacity is the loading at the monolayer point, where n (1-x)² is largest, and the line through the window
  // is reported next to it. Without such a point the line is all there is.
  double capacity = line;
  if (const auto& monolayer = fit.at("monolayerPoint"); !monolayer.is_null())
  {
    EXPECT_NEAR(monolayer.at("windowLineCapacity").get<double>(), line, 1.e-9);
    const auto at = monolayer.at("relativePressure").get<double>();
    EXPECT_GE(at, low);
    EXPECT_LE(at, high);
    const double ratio = 1.0 / at - 1.0;
    EXPECT_NEAR(fit.at("cConstant").get<double>(), ratio * ratio, 1.e-9 * ratio * ratio);
    // It lies between three pressures of the isotherm, and its loading between theirs.
    double lowest = std::numeric_limits<double>::infinity(), highest = 0.0;
    for (std::size_t i = 0; i < points.size(); ++i)
    {
      const bool below = i + 1 < points.size() && points[i + 1].pressure / 4.e7 >= at - 1.e-12;
      const bool above = i > 0 && points[i - 1].pressure / 4.e7 <= at + 1.e-12;
      if (!below || !above) continue;
      lowest = std::min(lowest, points[i].moleculesPerCell);
      highest = std::max(highest, points[i].moleculesPerCell);
    }
    capacity = fit.at("monolayerCapacity").get<double>();
    EXPECT_GE(capacity, lowest - 1.e-9);
    EXPECT_LE(capacity, highest + 1.e-9);
  }
  EXPECT_NEAR(fit.at("monolayerCapacity").get<double>(), capacity, 1.e-9);
  // One unit cell contains two carbon atoms of mass 12 each.
  EXPECT_NEAR(fit.at("gravimetricArea").get<double>(), capacity * 16.2 * 6.0221419947e3 / 24.0, 1.e-6);
  EXPECT_TRUE(std::filesystem::exists(fit.at("file").get<std::string>()));
}
}  // namespace

TEST(BondDipoles, adsorption_and_bet_with_integer_and_fractional_swaps)
{
  for (auto move : {"SwapConventionalProbability", "SwapProbability", "CFCMC_SwapProbability",
                    "CFCMC_CBMC_SwapProbability"})
  {
    SCOPED_TRACE(move);
    TemporaryDirectory workspace;
    ScopedCurrentPath currentPath(workspace.path());
    writeDipoleAdsorbent(workspace);
    TemporaryInput file(dipoleAdsorptionInput(true, move), "dipole_tmmc", workspace.path());
    InputReader reader(file.path().filename().string());
    ParallelTMMC tm(reader);
    tm.run();
    ASSERT_NO_FATAL_FAILURE(checkDipoleWalker(tm.systems.front()));
    const auto& output = tm.outputJson.at("output").at("tmmc");
    ASSERT_TRUE(output.at("isothermSupport").at(0).at("connected").get<bool>());

    TemporaryInput other(dipoleAdsorptionInput(false, move), "dipole_wham", workspace.path());
    InputReader second(other.path().filename().string());
    ReweightedHistogram wham(second);
    wham.run();
    EXPECT_GT(wham.swapAccepted, 0uz);
    EXPECT_TRUE(wham.whamConverged);
    for (const auto& system : wham.systems) ASSERT_NO_FATAL_FAILURE(checkDipoleWalker(system));

    // Compare the dilute part, below the onset of clipping by the five-molecule wall.
    const auto& a = tm.reweightedIsotherms.at(0).equilibrium;
    const auto& b = wham.reweightedIsotherms.at(0).points;
    ASSERT_EQ(a.size(), 100uz);
    ASSERT_EQ(a.size(), b.size());
    checkDipoleBET(output.at("bet").at(0).at("equilibrium"), a);
    checkDipoleBET(wham.outputJson.at("output").at("reweighting").at("bet").at(0), b);
    EXPECT_GT(a.front().moleculesPerCell, 0.0);
    EXPECT_GT(b.front().moleculesPerCell, 0.0);
    for (std::size_t i = 1; i < a.size(); ++i)
    {
      EXPECT_GT(a[i].moleculesPerCell, a[i - 1].moleculesPerCell);
      EXPECT_GT(b[i].moleculesPerCell, b[i - 1].moleculesPerCell);
      EXPECT_NEAR(a[i].pressure, b[i].pressure, 1.e-6);
      if (a[i].pressure <= 2.e6) ASSERT_NEAR(a[i].moleculesPerCell, b[i].moleculesPerCell, 0.4);
    }
  }
}

TEST(BondDipoles, neutral_dipolar_probe_keeps_the_coulomb_interval)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  writeDipoleAdsorbent(workspace);
  for (bool tmmc : {true, false})
  {
    auto input = dipoleAdsorptionInput(tmmc, "CFCMC_CBMC_SwapProbability");
    auto& host = input["Systems"][0];
    host["ComputePolarization"] = host["UseEwaldGuestPolarization"] = false;
    host.erase("FrameworkDefinition");
    input[tmmc ? "TMMCOptimizeLambda" : "WHAMOptimizeLambda"] = true;
    TemporaryInput file(input, "neutral", workspace.path());
    InputReader reader(file.path().filename().string());
    auto& system = reader.systems.front();
    EXPECT_FALSE(vdwOnlyProbe(system));
    if (tmmc)
      EXPECT_TRUE(ParallelTMMC(reader).systems.front().tmmc.lambdaGrid.empty());
    else
      EXPECT_TRUE(ReweightedHistogram(reader).systems.front().tmmc.lambdaGrid.empty());

    input["Systems"][0]["ChargeMethod"] = "None";
    EXPECT_NE(refusalOf(input, "no_ewald", workspace.path()).find("Ewald"), std::string::npos);
  }

  // Five sites put the electrostatic increment above the twelve-bin minimum.
  auto probe = nlohmann::json::parse(molecule_fixtures::kMethaneJson);
  for (int i = 2; i <= 5; ++i) probe["pseudoAtoms"].push_back({"CH4", {0.0, 0.0, i}});
  probe["BondDipoles"] = {{0, 1, 0.3}};
  workspace.write("probe.json", probe.dump());
  auto input = dipoleAdsorptionInput(true, "CFCMC_SwapProbability");
  input["NumberOfLambdaBins"] = "auto";
  input["Systems"][0]["ComputePolarization"] = input["Systems"][0]["UseEwaldGuestPolarization"] = false;
  TemporaryInput file(input, "auto_bins", workspace.path());
  InputReader withMoment(file.path().filename().string());
  EXPECT_EQ(withMoment.numberOfLambdaBins, 13uz);
  probe.erase("BondDipoles");
  workspace.write("probe.json", probe.dump());
  InputReader hostOnly(file.path().filename().string());
  EXPECT_EQ(hostOnly.numberOfLambdaBins, 12uz);
  EXPECT_TRUE(vdwOnlyProbe(hostOnly.systems.front()));
}

TEST(BondDipoles, dipolar_lambda_refinement_and_ceiling_contraction)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  writeDipoleAdsorbent(workspace);
  auto input = dipoleAdsorptionInput(true, "CFCMC_SwapProbability");
  input["NumberOfWindows"] = 2;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 18;
  TemporaryInput file(input, "refine", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Equilibration;
  driver.windowTravelTests.resize(2);
  driver.nitrogenBETPressurePlan.emplace().samplingPressures = {5.e6};
  driver.nitrogenBETFillingCeiling.emplace().maxMacrostate = 18;
  driver.adaptiveCeiling = true;
  driver.ceilingLimit = 18;
  driver.ceilingFloor = 5;
  for (auto& s : driver.systems)
  {
    auto& matrix = s.tmmc;
    ASSERT_EQ(matrix.lambdaBinCount(), 5uz);
    auto& lambda = s.components.front().lambdaGC;
    lambda.currentBin = 3;
    for (auto& atom : s.spanOfMolecule(0, 0)) atom.setScaling(0.75);
    s.rebuildConfigurationDerivedState();
    // Make the last electrostatic hop expensive in both directions.
    std::ranges::fill(matrix.cmatrix, double3(500, 0, 500));
    for (std::size_t k = 3; k + 1 < matrix.cmatrix.size(); k += 5)
    {
      matrix.cmatrix[k] = double3(500, 500, 0);
      matrix.cmatrix[k + 1] = double3(0, 500, 500);
    }
  }
  driver.refineLambdaGrid(5000);
  const auto grid = driver.systems.front().tmmc.lambdaGrid;
  ASSERT_EQ(grid.size(), 5uz);
  EXPECT_GT(grid[3], 0.75);
  EXPECT_LT(grid[3], 1.0);
  ASSERT_GE(driver.systems.back().numberOfIntegerMoleculesPerComponent.front(), 5uz);
  driver.resizeCeiling(5, 6000);
  EXPECT_EQ(driver.systems.back().numberOfIntegerMoleculesPerComponent.front(), 4uz);
  for (const auto& s : driver.systems)
  {
    ASSERT_EQ(s.tmmc.lambdaGrid, grid);
    EXPECT_EQ(s.tmmc.currentLambdaBin, 3uz);
    for (const auto& atom : s.spanOfMolecule(0, 0))
      EXPECT_NEAR(atom.scalingCoulomb, Scaling::scalingCoulomb(grid[3]), 1.e-12);
    EXPECT_LT(s.runningEnergies.polarization, 0.0);
    ASSERT_NO_FATAL_FAILURE(checkDipoleWalker(s));
  }

  // Restore after the shrink removed molecules, then grow the last window on the new grid.
  driver.writeBinaryRestartFile(6000);
  InputReader fresh(file.path().filename().string());
  ParallelTMMC resumed(fresh);
  readBinaryRestartFile(resumed);
  ASSERT_EQ(resumed.cyclesCompletedThisStage, 6000uz);
  ASSERT_EQ(resumed.maxMacrostate, 5uz);
  ASSERT_EQ(resumed.systems.size(), driver.systems.size());
  resumed.numberOfThreads = 1;
  for (const auto upper : {5uz, 6uz, 12uz})
  {
    SCOPED_TRACE(upper);
    resumed.resizeCeiling(upper, 7000);
    ASSERT_EQ(resumed.systems.back().tmmc.maxMacrostate, upper);
    for (const auto& s : resumed.systems)
    {
      ASSERT_EQ(s.tmmc.lambdaGrid, grid);
      EXPECT_EQ(s.tmmc.currentLambdaBin, 3uz);
      EXPECT_LT(s.numberOfIntegerMoleculesPerComponent.front(), s.tmmc.maxMacrostate);
      ASSERT_NO_FATAL_FAILURE(checkDipoleWalker(s));
    }
  }
}

TEST(BondDipoles, checkpoint_after_assigning_a_production_helper)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  writeDipoleAdsorbent(workspace);
  auto input = dipoleAdsorptionInput(true, "CFCMC_SwapProbability");
  input["NumberOfWindows"] = 2;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 10;
  TemporaryInput file(input, "helper", workspace.path());
  InputReader reader(file.path().filename().string());
  ParallelTMMC driver(reader);
  driver.setup();
  driver.simulationStage = ParallelTMMC::SimulationStage::Production;
  driver.automaticProduction = driver.adaptiveWalkers = true;
  driver.productionTravel.resize(2);
  driver.activeWalkers = {0, 1};
  for (auto& s : driver.systems) s.tmmc.fixWangLandauBias();
  driver.scheduleHelpers(100, true, std::array{0.0, 1.0});
  ASSERT_EQ(driver.helpers.size(), 1uz);
  // The new helper rebuilt the parent's configuration outside a worker scope.
  driver.writeBinaryRestartFile(100);
  InputReader fresh(file.path().filename().string());
  ParallelTMMC resumed(fresh);
  readBinaryRestartFile(resumed);
  ASSERT_EQ(resumed.helpers.size(), 1uz);
  const auto& helper = resumed.helpers.front();
  EXPECT_EQ(helper.target, 1uz);
  EXPECT_EQ(helper.slot, 0uz);
  EXPECT_EQ(helper.rng, driver.helpers.front().rng);
  EXPECT_TRUE(helper.system.trialEik.empty());
  EXPECT_TRUE(helper.system.eik_x.empty());
  ASSERT_NO_FATAL_FAILURE(checkDipoleWalker(helper.system));
}

TEST(BondDipoles, wham_exchanges_matching_dipoles_and_fractional_couplings_only)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  writeDipoleAdsorbent(workspace);
  auto input = dipoleAdsorptionInput(false, "CFCMC_CBMC_SwapProbability");
  input["Components"][0]["CreateNumberOfMolecules"] = 2;
  TemporaryInput file(input, "exchange", workspace.path());
  InputReader reader(file.path().filename().string());
  ReweightedHistogram driver(reader);
  auto& a = driver.systems.at(0);
  auto& b = driver.systems.at(1);
  a.components.front().lambdaGC.currentBin = 3;
  for (auto& atom : a.spanOfMolecule(0, 0)) atom.setScaling(0.75);
  a.rebuildConfigurationDerivedState();
  b.rebuildConfigurationDerivedState();
  ASSERT_NE(a.components.front().lambdaGC.currentBin, b.components.front().lambdaGC.currentBin);
  auto incompatible = b;
  incompatible.components.front().bondDipoles.front().magnitude *= -1.0;
  EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(a, incompatible));
  incompatible = b;
  incompatible.framework->bondDipoleDefinitions.front().magnitude *= -1.0;
  EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(a, incompatible));
  incompatible = b;
  incompatible.tmmc.lambdaGrid = {0.0, 0.25, 0.5, 0.8, 1.0};
  EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(a, incompatible));

  // At equal loading with flat biases only the Boltzmann term remains.
  auto warmer = b;
  pinSystemTemperature(warmer, 320.0);
  const auto logRatio = MC_Moves::ParallelTemperingLogAcceptance(a, warmer);
  ASSERT_TRUE(logRatio);
  auto cold = a;
  const double difference = warmer.computeTotalEnergies().potentialEnergy() - cold.computeTotalEnergies().potentialEnergy();
  EXPECT_NEAR(*logRatio, (warmer.beta - a.beta) * difference, 1.e-10);

  const auto energy = a.runningEnergies.potentialEnergy();
  const auto bin = b.components.front().lambdaGC.currentBin;
  RandomNumber random(148);
  ASSERT_TRUE(MC_Moves::ParallelTemperingSwap(random, a, b));
  EXPECT_EQ(a.components.front().lambdaGC.currentBin, bin);
  EXPECT_EQ(b.components.front().lambdaGC.currentBin, 3uz);
  EXPECT_NEAR(b.runningEnergies.potentialEnergy(), energy, 1.e-8);
  EXPECT_LT(b.runningEnergies.polarization, 0.0);
  checkDipoleWalker(a);
  checkDipoleWalker(b);
}

namespace
{
template <typename Driver>
void checkAdsorptionRestart(const TemporaryDirectory& workspace, nlohmann::json input)
{
  input["NumberOfProductionCycles"] = 200;
  input["WriteBinaryRestartEvery"] = 100;
  TemporaryInput file(input, "checkpoint", workspace.path());
  InputReader reader(file.path().filename().string());
  Driver original(reader);
  original.run();
  InputReader second(file.path().filename().string());
  Driver resumed(second);
  // The penultimate checkpoint is halfway through production, after exchanges.
  // Force recovery through the fallback path, including validation of the previous file.
  std::filesystem::resize_file("restart_data.bin", 16);
  readBinaryRestartFile(resumed);
  ASSERT_EQ(resumed.cyclesCompletedThisStage, 100uz);
  for (const auto& s : resumed.systems)
  {
    EXPECT_TRUE(s.trialEik.empty());
    EXPECT_TRUE(s.eik_x.empty());
    EXPECT_TRUE(s.eik_y.empty());
    EXPECT_TRUE(s.eik_z.empty());
    EXPECT_TRUE(s.eik_xy.empty());
    ASSERT_NO_FATAL_FAILURE(checkDipoleWalker(s));
  }
  // Redistribute the walkers, including an incomplete row of WHAM replicas.
  std::vector<std::size_t> populations;
  for (const auto& s : resumed.systems) populations.push_back(s.numberOfIntegerMolecules());
  ASSERT_EQ(original.workerCount(), 2uz);
  if constexpr (std::is_same_v<Driver, ParallelTMMC>)
    resumed.numberOfThreads = 1;
  else
    resumed.wham.threads = 3;
  ASSERT_EQ(resumed.workerCount(), (std::is_same_v<Driver, ParallelTMMC> ? 1uz : 3uz));
  resumed.run();
  ASSERT_EQ(resumed.systems.size(), original.systems.size());
  EXPECT_EQ(resumed.randoms, original.randoms);
  EXPECT_EQ(resumed.random, original.random);
  bool changedPopulation = false;
  for (std::size_t i = 0; i < resumed.systems.size(); ++i)
  {
    const auto& a = original.systems[i];
    const auto& b = resumed.systems[i];
    SCOPED_TRACE(i);
    changedPopulation |= populations[i] != b.numberOfIntegerMolecules();
    const auto expected = a.spanOfMoleculeAtoms();
    const auto actual = b.spanOfMoleculeAtoms();
    ASSERT_EQ(expected.size(), actual.size());
    for (std::size_t j = 0; j < actual.size(); ++j)
      ASSERT_NEAR((expected[j].position - actual[j].position).length(), 0.0, 1.e-10) << j;
    if constexpr (std::is_same_v<Driver, ParallelTMMC>)
    {
      EXPECT_EQ(a.tmmc.histogram, b.tmmc.histogram);
      ASSERT_EQ(a.tmmc.cmatrix.size(), b.tmmc.cmatrix.size());
      for (std::size_t j = 0; j < a.tmmc.cmatrix.size(); ++j)
        ASSERT_NEAR((a.tmmc.cmatrix[j] - b.tmmc.cmatrix[j]).length(), 0.0, 1.e-8) << j;
    }
    EXPECT_EQ(a.numberOfIntegerMoleculesPerComponent, b.numberOfIntegerMoleculesPerComponent);
    EXPECT_EQ(a.components.front().lambdaGC.currentBin, b.components.front().lambdaGC.currentBin);
    EXPECT_NEAR(a.runningEnergies.potentialEnergy(), b.runningEnergies.potentialEnergy(), 1.e-7);
    EXPECT_EQ(b.fixedFrameworkStoredEik.values().data(),
              resumed.systems.front().fixedFrameworkStoredEik.values().data());
    EXPECT_EQ(a.fixedFrameworkStoredEik.values().data(),
              original.systems.front().fixedFrameworkStoredEik.values().data());
    ASSERT_NO_FATAL_FAILURE(checkDipoleWalker(b));
  }
  EXPECT_TRUE(changedPopulation);
  if constexpr (std::is_same_v<Driver, ParallelTMMC>)
  {
    EXPECT_GT(original.exchangeAccepted, 0uz);
    EXPECT_EQ(resumed.exchangeAccepted, original.exchangeAccepted);
  }
  else
  {
    EXPECT_GT(original.swapAccepted, 0uz);
    EXPECT_EQ(resumed.swapAccepted, original.swapAccepted);
    const auto& a = original.reweightedIsotherms.at(0).points;
    const auto& b = resumed.reweightedIsotherms.at(0).points;
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t i = 0; i < a.size(); ++i) EXPECT_NEAR(a[i].moleculesPerCell, b[i].moleculesPerCell, 1.e-8);
  }
}
}  // namespace

TEST(BondDipoles, adsorption_exchanges_resume_from_binary_checkpoint)
{
  TemporaryDirectory workspace;
  ScopedCurrentPath currentPath(workspace.path());
  writeDipoleAdsorbent(workspace);
  auto input = dipoleAdsorptionInput(true, "CFCMC_SwapProbability");
  input["NumberOfWindows"] = 4;
  input["Systems"][0]["MacroStateMaximumNumberOfMolecules"] = 10;
  ASSERT_NO_FATAL_FAILURE(checkAdsorptionRestart<ParallelTMMC>(workspace, input));
  auto wham = dipoleAdsorptionInput(false, "CFCMC_CBMC_SwapProbability");
  wham["Systems"][0]["ExternalPressures"] = {1.e6, 1.5e6, 2.e6, 3.e6, 4.e6};
  checkAdsorptionRestart<ReweightedHistogram>(workspace, wham);
}

TEST(PARALLEL_TI, stitched_ion_paths_use_all_isolated_energies_and_retain_block_errors)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  TemporaryInput input(readTMMCExample(), "ti", workspace.path());
  InputReader reader(input.path().filename().string());
  reader.numberOfLambdaBins = 3;
  reader.numberOfBlocks = 5;
  for (const bool group : {false, true})
  {
    ForceField ff({{"cation", false, 23.0, 1.0, 0.0, 11, false}, {"anion", false, 35.0, -1.0, 0.0, 17, false}},
                  {{15.0, 2.6}, {140.0, 3.5}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0,
                  true, false, true);
    ff.chargeMethod = ForceField::ChargeMethod::Wolf;
    auto cation = Component::makeIon(ff, 0, "cation", 0, group ? 2.0 : 1.0);
    auto anion = Component::makeIon(ff, 1, "anion", 1, -1.0);
    cation.fixedLambdaBin = 0;
    if (group)
    {
      cation.fixedLambdaCoordinate = Component::FixedLambdaCoordinate::GroupSwap;
      cation.groupComponentIds = {1, 1};
      cation.maximumGroupDistance = 8.0;
    }
    else
    {
      cation.fixedLambdaCoordinate = Component::FixedLambdaCoordinate::PairSwap;
      cation.pairComponentId = 1;
      cation.maximumPairDistance = anion.maximumPairDistance = 8.0;
    }
    cation.fixedLambdaHistogram() = PropertyLambdaProbabilityHistogram(5, 3);
    cation.fixedLambdaHistogram().computeDUdlambda = true;
    reader.systems = {System(ff, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1.e5, 1.0, {}, {cation, anion}, {},
                             {0, 0}, 5)};
    ParallelThermodynamicIntegration driver(reader);
    const auto& system = driver.systems.front();
    EXPECT_EQ(system.numberOfPinnedFractionalMolecules(), group ? 3uz : 2uz);
    const auto id = system.components[0].fixedLambdaHistogram().dUdlambdaGroupId;
    ASSERT_NE(id, 0);
    for (const auto& atom : system.spanOfMoleculeAtoms()) EXPECT_EQ(atom.groupId, id);
    EXPECT_NEAR(system.sampledIdealPressure() * system.beta * system.simulationBox.volume, group ? 3.0 : 2.0, 1.e-12);
    const double partner = -system.logIsolatedChargeWeightOfRigidComponent(1) / system.beta;
    ASSERT_NE(partner, 0.0);
    const double isolated = -system.logIsolatedChargeWeightOfRigidComponent(0) / system.beta +
                            (group ? 2.0 : 1.0) * partner;
    auto sampled = system;
    sampled.sampleProperties(0, 0, 1);
    EXPECT_NEAR(sampled.components[0].fixedLambdaHistogram().isolatedMoleculeEnergy, isolated, 1.e-8);
    for (auto& replica : driver.systems)
    {
      auto& histogram = replica.components[0].fixedLambdaHistogram();
      for (std::size_t block = 0; block < 5; ++block)
        histogram.sampleHistogram(block, 0.0, isolated + static_cast<double>(block) - 2.0, true, 1.0, 1.0);
    }
    // At cycle 61 the fourth block has started but does not yet carry a replicate.
    driver.dudlambdaFileName = "partial_ti_snapshot.txt";
    driver.writeDUdlambdaSnapshot(61, 100);
    std::ifstream snapshot(driver.dudlambdaFileName);
    ASSERT_TRUE(snapshot);
    std::string contents{std::istreambuf_iterator<char>(snapshot), std::istreambuf_iterator<char>()};
    EXPECT_NE(contents.find("blocks filled: 3 of 5"), std::string::npos);

    const auto result = driver.jsonStitchedThermodynamicIntegration().at("cation");
    for (const auto& error : result.at("confidenceDUdlambda[K]")) EXPECT_GT(error.get<double>(), 0.0);
    for (const auto rule : {"Spline", "Simpson", "Trapezoid"})
      EXPECT_NEAR(result.at(std::format("excessChemicalPotential{}[K]", rule)).get<double>(), 0.0, 1.e-7);
  }
}

// The replica at lambda = 0 measures the free energy of keeping the molecule out of the blocking pockets, and every
// quadrature rule, the blocks and the output have it.
TEST(PARALLEL_TI, the_free_energy_of_the_blocking_pockets_is_in_every_integral)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  TemporaryInput input(readTMMCExample(), "ti", workspace.path());
  InputReader reader(input.path().filename().string());
  reader.numberOfLambdaBins = 3;
  reader.numberOfBlocks = 5;
  ForceField ff({{"cation", false, 23.0, 0.0, 0.0, 11, false}}, {{15.0, 2.6}},
                ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  auto bead = Component::makeIon(ff, 0, "bead", 0, 0.0);
  bead.fixedLambdaBin = 0;
  bead.fixedLambdaHistogram() = PropertyLambdaProbabilityHistogram(5, 3);
  bead.fixedLambdaHistogram().computeDUdlambda = true;
  reader.systems = {System(ff, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1.e5, 1.0, {}, {bead}, {}, {0}, 5)};
  ParallelThermodynamicIntegration driver(reader);
  const double beta = driver.systems.front().beta;
  const std::array<std::size_t, 5> open{40, 50, 60, 50, 50};
  for (auto& replica : driver.systems)
  {
    auto& histogram = replica.components[0].fixedLambdaHistogram();
    for (std::size_t block = 0; block < 5; ++block)
      for (std::size_t sample = 0; sample < 100; ++sample)
      {
        const bool outside = histogram.currentBin != 0 || sample < open[block];
        histogram.sampleHistogram(block, 0.0, outside ? 7.0 : 1.e6, true, 1.0, 1.0, outside);
      }
  }
  const double exact = Units::EnergyToKelvin * (7.0 - std::log(0.5) / beta);
  const auto result = driver.jsonStitchedThermodynamicIntegration().at("bead");
  for (const auto rule : {"Spline", "Simpson", "Trapezoid"})
    EXPECT_NEAR(result.at(std::format("excessChemicalPotential{}[K]", rule)).get<double>(), exact, 1.e-7);
  EXPECT_NEAR(result.at("blockingPockets").at("fractionOutside").get<double>(), 0.5, 1.e-12);
  EXPECT_NEAR(result.at("blockingPockets").at("freeEnergy[K]").get<double>(),
              Units::EnergyToKelvin * -std::log(0.5) / beta, 1.e-7);
  EXPECT_NE(driver.writeStitchedThermodynamicIntegration().find("free energy of the blocking pockets"),
            std::string::npos);
}

// The confidence interval of an integral is that of the blocks about their own mean. About the integral of the whole run
// it held the samples of the block that is left out for not having been at every lambda: blocks that agree had an error.
TEST(PARALLEL_TI, blocks_that_agree_have_no_error_whatever_a_block_that_is_left_out_holds)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());
  TemporaryInput input(readTMMCExample(), "ti", workspace.path());
  InputReader reader(input.path().filename().string());
  reader.numberOfLambdaBins = 3;
  reader.numberOfBlocks = 5;
  ForceField ff({{"bead", false, 23.0, 0.0, 0.0, 11, false}}, {{15.0, 2.6}},
                ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  auto bead = Component::makeIon(ff, 0, "bead", 0, 0.0);
  bead.fixedLambdaBin = 0;
  bead.fixedLambdaHistogram() = PropertyLambdaProbabilityHistogram(5, 3);
  bead.fixedLambdaHistogram().computeDUdlambda = true;
  reader.systems = {System(ff, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1.e5, 1.0, {}, {bead}, {}, {0}, 5)};
  ParallelThermodynamicIntegration driver(reader);
  for (auto& replica : driver.systems)
  {
    auto& histogram = replica.components[0].fixedLambdaHistogram();
    for (std::size_t block = 0; block < 4; ++block) histogram.sampleHistogram(block, 0.0, 7.0, true, 1.0, 1.0);
    // the last block has only been at lambda = 1, with another value
    if (histogram.currentBin == 2) histogram.sampleHistogram(4, 0.0, 700.0, true, 1.0, 1.0);
  }
  const auto result = driver.jsonStitchedThermodynamicIntegration().at("bead");
  for (const auto rule : {"Spline", "Simpson", "Trapezoid"})
  {
    EXPECT_GT(result.at(std::format("excessChemicalPotential{}[K]", rule)).get<double>(), Units::EnergyToKelvin * 7.1);
    EXPECT_NEAR(result.at(std::format("confidenceExcessChemicalPotential{}[K]", rule)).get<double>(), 0.0, 1.e-9) << rule;
  }
}

namespace
{
// Eight molecules of methane in a box that breathes, with a pinned molecule of a second methane.
nlohmann::json integrationInput(const std::string& type)
{
  nlohmann::json input = {{"SimulationType", type},
                          {"NumberOfLambdaBins", 3},
                          {"NumberOfInitializationCycles", 4},
                          {"NumberOfEquilibrationCycles", 5},
                          {"NumberOfProductionCycles", 6},
                          {"PrintEvery", 100},
                          {"Systems",
                           {{{"Type", "Box"},
                             {"BoxLengths", {26.0, 26.0, 26.0}},
                             {"ExternalTemperature", 300.0},
                             {"ExternalPressure", 1.0e6},
                             {"ChargeMethod", "None"},
                             {"VolumeMoveProbability", 0.5},
                             {"ComputeNumberOfMoleculesEvolution", true},
                             {"WriteNumberOfMoleculesEvolutionEvery", 1000},
                             {"ComputeVolumeEvolution", true},
                             {"WriteVolumeEvolutionEvery", 1000}}}},
                          {"Components",
                           {{{"Name", "methane"},
                             {"FugacityCoefficient", 1.0},
                             {"TranslationProbability", 1.0},
                             {"CreateNumberOfMolecules", 8}},
                            {{"Name", "tagged"},
                             {"FugacityCoefficient", 1.0},
                             {"TranslationProbability", 1.0},
                             {"CreateNumberOfMolecules", 0}}}}};
  if (type == "ParallelThermodynamicIntegration")
  {
    input["LambdaExchangeEvery"] = 2;
    input["Components"][1]["ThermodynamicIntegration"] = true;
  }
  else
  {
    input["Components"][1]["LambdaBinIndex"] = 1;
  }
  return input;
}

std::size_t linesOf(const std::filesystem::path& file)
{
  std::ifstream stream(file);
  std::size_t lines = 0;
  for (std::string line; std::getline(stream, line);) lines += line.empty() ? 0uz : 1uz;
  return lines;
}
}  // namespace

// The drivers of a pinned lambda have no biasing, and the lambda of a bath molecule that is walked has no bias built and
// is sampled at every coupling: a move that does so is refused, by the input reader and by the drivers.
TEST(THERMODYNAMIC_INTEGRATION, a_bath_with_a_lambda_of_its_own_is_refused)
{
  for (const std::string type : {"ThermodynamicIntegration", "ParallelThermodynamicIntegration"})
  {
    TemporaryDirectory workspace = makeBoxMdWorkspace();
    workspace.write("tagged.json", molecule_fixtures::kMethaneJson);
    ScopedCurrentPath currentPath(workspace.path());
    EXPECT_EQ(refusalOf(integrationInput(type), "ti_plain", workspace.path()), "") << type;
    for (const char* key : {"CFCMC_SwapProbability", "CFCMC_CBMC_SwapProbability", "CFCMC_WidomProbability"})
    {
      nlohmann::json input = integrationInput(type);
      input["Components"][0][key] = 1.0;
      EXPECT_NE(refusalOf(input, "ti_bath", workspace.path()).find("changes the lambda"), std::string::npos)
          << type << " " << key;
    }
    // (a move that inserts whole molecules is not)
    nlohmann::json input = integrationInput(type);
    input["Components"][0]["SwapProbability"] = 1.0;
    EXPECT_EQ(refusalOf(input, "ti_swap", workspace.path()), "") << type;

    TemporaryInput file(integrationInput(type), "ti_driver", workspace.path());
    InputReader reader(file.path().filename().string());
    reader.systems.front().components[0].mc_moves_probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
    EXPECT_THROW(System::requireWithoutLambdaMoves(reader.systems, "test"), std::runtime_error);
    if (type == "ThermodynamicIntegration")
    {
      ThermodynamicIntegration driver(reader);
      EXPECT_THROW(driver.setup(), std::runtime_error);
    }
    else
    {
      ParallelThermodynamicIntegration driver(reader);
      EXPECT_THROW(driver.setup(), std::runtime_error);
    }
  }
}

// The evolution of the number of molecules and of the volume has a sample of every cycle of all stages, and is written:
// it was set up by the input reader and left alone by these two drivers. In the parallel one it is that of a lambda.
TEST(THERMODYNAMIC_INTEGRATION, the_evolutions_that_are_asked_for_are_written)
{
  for (const std::string type : {"ThermodynamicIntegration", "ParallelThermodynamicIntegration"})
  {
    TemporaryDirectory workspace = makeBoxMdWorkspace();
    workspace.write("tagged.json", molecule_fixtures::kMethaneJson);
    ScopedCurrentPath currentPath(workspace.path());
    TemporaryInput file(integrationInput(type), "ti_evolution", workspace.path());
    InputReader reader(file.path().filename().string());
    std::size_t files = 1;
    if (type == "ThermodynamicIntegration")
    {
      ThermodynamicIntegration driver(reader);
      driver.run();
    }
    else
    {
      ParallelThermodynamicIntegration driver(reader);
      driver.run();
      files = 3;
    }
    for (std::size_t i = 0; i < files; ++i)
    {
      const std::string molecules =
          std::format("number_of_molecules_evolution/number_of_molecules_evolution.s{}.txt", i);
      const std::string volume = std::format("volume_evolution/volume_evolution.s{}.txt", i);
      EXPECT_EQ(linesOf(molecules), 15uz) << type << " " << molecules;
      EXPECT_EQ(linesOf(volume), 15uz) << type << " " << volume;
      std::ifstream stream(molecules);
      std::size_t bath = 0, tagged = 9;
      ASSERT_TRUE(stream >> bath >> tagged);
      EXPECT_EQ(bath, 8uz);
      EXPECT_EQ(tagged, 0uz);
    }
  }
}

TEST(INPUT_READER, explicit_switched_and_disabled_pairs_survive_global_truncation)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  auto json = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
  json["PseudoAtoms"].push_back(json["PseudoAtoms"][0]);
  json["PseudoAtoms"][1]["name"] = "other";
  json["SelfInteractions"].push_back(json["SelfInteractions"][0]);
  json["SelfInteractions"][1]["name"] = "other";
  json["SelfInteractions"][0]["type"] = "lennard-jones-force-switched";
  json["BinaryInteractions"] = {{{"names", {"CH4", "other"}}, {"type", "none"}}};
  workspace.write("force_field.json", json.dump());
  const auto path = (workspace.path() / "force_field.json").string();
  const ForceField ff(path);
  EXPECT_EQ(ff(0, 0).type, VDWParameters::Type::LennardJonesForceSwitched);
  EXPECT_EQ(ff(0, 0).shift, 0.0);
  EXPECT_EQ(ff(0, 1).type, VDWParameters::Type::None);
  EXPECT_EQ(ff(1, 0).type, VDWParameters::Type::None);
  json["BinaryInteractions"][0]["type"] = "lennard-jones";
  workspace.write("force_field.json", json.dump());
  EXPECT_THROW((void)ForceField(path), std::runtime_error);
}

// The keys of the input are matched without regard to case. A count written as a floating-point number is taken as
// the integer it is under every spelling of its key (the list of such keys was matched by case: under another
// spelling the count stayed a floating-point number and was skipped, here nothing was created), and under the
// keys that were read as counts but were missing from the list.
TEST(INPUT_READER, integer_valued_floats_are_read_whatever_the_case_of_the_key)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json input = readTMMCExample();
  input.erase("NumberOfProductionCycles");
  input["numberofproductioncycles"] = 2.0e3;
  input["Components"][0].erase("CreateNuMberofmolecules");
  input["Components"][0]["createNUMBERofmolecules"] = 10.0;
  input["SampleTMMCEvery"] = 1.0e2;
  input["WriteRestartEvery"] = 5.0e3;
  TemporaryInput temporary(std::move(input), "integer_keys", workspace.path());

  InputReader reader(temporary.path().filename().string());
  EXPECT_EQ(reader.numberOfProductionCycles, 2000uz);
  ASSERT_EQ(reader.systems.size(), 1uz);
  EXPECT_EQ(reader.systems[0].initialNumberOfMolecules[0], 10uz);

  // (a count that is no integer is still refused)
  nlohmann::json fractional = readTMMCExample();
  fractional["SampleTMMCEvery"] = 2.5;
  EXPECT_NE(refusalOf(std::move(fractional), "integer_keys_fraction", workspace.path()), "");
}

// A list of numbers of molecules, one per system: a negative element was converted to an unsigned integer by the
// JSON library and asked for 18446744073709551615 molecules.
TEST(INPUT_READER, a_list_of_numbers_of_molecules_holds_non_negative_integers_only)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  const auto withList = [](nlohmann::json list)
  {
    nlohmann::json input = readTMMCExample();
    input["Components"][0].erase("CreateNuMberofmolecules");
    input["Components"][0]["CreateNumberOfMolecules"] = std::move(list);
    return input;
  };
  EXPECT_NE(refusalOf(withList(nlohmann::json::array({-1})), "count_list_negative", workspace.path()), "");
  EXPECT_NE(refusalOf(withList(nlohmann::json::array({1.5})), "count_list_fraction", workspace.path()), "");
  EXPECT_NE(refusalOf(withList(nlohmann::json::array({"ten"})), "count_list_string", workspace.path()), "");
  EXPECT_NE(refusalOf(withList(nlohmann::json::array()), "count_list_empty", workspace.path()), "");

  for (nlohmann::json list : {nlohmann::json::array({10}), nlohmann::json::array({10.0})})
  {
    TemporaryInput temporary(withList(std::move(list)), "count_list", workspace.path());
    InputReader reader(temporary.path().filename().string());
    ASSERT_EQ(reader.systems.size(), 1uz);
    EXPECT_EQ(reader.systems[0].initialNumberOfMolecules[0], 10uz);
  }
}

// 'ParallelTMMC' takes the ceiling of the range as 'MaxMacrostate' too, of the system or of the adsorbate. With
// 'ComputeBET' only 'MacroStateMaximumNumberOfMolecules' was looked for: a ceiling given by the short key was
// taken as left out, and replaced by the automatic one.
TEST(INPUT_READER, compute_bet_keeps_the_ceiling_given_as_max_macrostate)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  for (const bool onComponent : {false, true})
  {
    nlohmann::json input = readParallelTMMCExample();
    input["ComputeBET"] = true;
    setBETProbeProperties(input["Components"][0]);
    input["Systems"][0].erase("MacroStateMaximumNumberOfMolecules");
    (onComponent ? input["Components"][0] : input["Systems"][0])["MaxMacrostate"] = 40;
    TemporaryInput temporary(std::move(input), "bet_short_ceiling", workspace.path());

    InputReader reader(temporary.path().filename().string());
    EXPECT_FALSE(reader.autoMacroStateMaximum) << onComponent;
    EXPECT_EQ(reader.systems[0].tmmc.maxMacrostate, 40uz) << onComponent;
  }
}

// The lists of counts: every element is tested as an unsigned integer, so a list written with floating-point
// numbers, [2.0, 2.0, 2.0], was refused although each of its elements is a whole number.
TEST(INPUT_READER, lists_of_integer_valued_floats_are_read)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json input = readNVTExample();
  input["NumberOfThreads"] = 8;
  input["DomainGrid"] = nlohmann::json::array({2.0, 2.0, 2.0});
  input["PhononDOSMesh"] = nlohmann::json::array({4.0, 3.0, 2.0});
  TemporaryInput temporary(std::move(input), "integer_lists", workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_TRUE(reader.spatialDecompositionSettings.domainGrid.has_value());
  EXPECT_EQ(reader.spatialDecompositionSettings.domainGrid->x, 2);
  EXPECT_EQ(reader.spatialDecompositionSettings.domainGrid->y, 2);
  EXPECT_EQ(reader.spatialDecompositionSettings.domainGrid->z, 2);
  EXPECT_EQ(reader.minimizationOptions.phononDOSMesh.x, 4);
  EXPECT_EQ(reader.minimizationOptions.phononDOSMesh.y, 3);
  EXPECT_EQ(reader.minimizationOptions.phononDOSMesh.z, 2);

  // (a list with an element that is no whole number is still refused)
  nlohmann::json fractional = readNVTExample();
  fractional["PhononDOSMesh"] = nlohmann::json::array({4.0, 3.5, 2.0});
  EXPECT_NE(refusalOf(std::move(fractional), "integer_lists_fraction", workspace.path()), "");
}

// A binary interaction of a zero epsilon or sigma is no interaction for every form written with an epsilon and a
// sigma, as a pseudo-atom of one is. Only the Lennard-Jones forms were taken: an MM3 or class-2 pair switched off
// with [0.0, 0.0] kept its type and its sigma of zero, which the kernels divide by.
TEST(INPUT_READER, a_binary_interaction_of_zero_parameters_is_no_interaction_whatever_the_form)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  auto json = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
  json["PseudoAtoms"].push_back(json["PseudoAtoms"][0]);
  json["PseudoAtoms"][1]["name"] = "other";
  json["SelfInteractions"].push_back(json["SelfInteractions"][0]);
  json["SelfInteractions"][1]["name"] = "other";
  const auto path = (workspace.path() / "force_field.json").string();
  for (const std::string type : {"lennard-jones", "mm3", "cff-eps-sigma"})
  {
    SCOPED_TRACE(type);
    json["SelfInteractions"][0]["type"] = type;
    json["SelfInteractions"][1]["type"] = type;
    for (const std::vector<double>& parameters :
         {std::vector<double>{0.0, 0.0}, std::vector<double>{0.0, 3.5}, std::vector<double>{120.0, 0.0}})
    {
      json["BinaryInteractions"] = {{{"names", {"CH4", "other"}}, {"type", type}, {"parameters", parameters}}};
      workspace.write("force_field.json", json.dump());
      const ForceField ff(path);
      EXPECT_NE(ff(0, 0).type, VDWParameters::Type::None);
      EXPECT_EQ(ff(0, 1).type, VDWParameters::Type::None);
      EXPECT_EQ(ff(1, 0).type, VDWParameters::Type::None);
      EXPECT_EQ(ff(0, 1).parameters.x, 0.0);
      EXPECT_EQ(ff(0, 1).parameters.y, 1.0);
    }
    // and a pair with parameters is the pair of that form
    json["BinaryInteractions"] = {{{"names", {"CH4", "other"}}, {"type", type}, {"parameters", {120.0, 3.5}}}};
    workspace.write("force_field.json", json.dump());
    const ForceField ff(path);
    EXPECT_EQ(ff(0, 1).type, ff(0, 0).type);
    EXPECT_EQ(ff(0, 1).parameters.y, 3.5);
  }
}

// A binary interaction without 'parameters14' is the 1-4 pair as well, unless the mixing of explicit 1-4 parameters
// gave the 1-4 pair an interaction of its own. With 1-4 parameters for A and a B of no interaction, the mixed 1-4
// pair is none: it was kept, and the 1-4 pairs of A and B had no van der Waals interaction although the item gives
// one.
TEST(INPUT_READER, a_binary_interaction_is_the_one_four_pair_where_the_mixing_gave_none)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  auto json = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
  json["PseudoAtoms"].push_back(json["PseudoAtoms"][0]);
  json["PseudoAtoms"][1]["name"] = "other";
  json["SelfInteractions"].push_back(json["SelfInteractions"][0]);
  json["SelfInteractions"][1]["name"] = "other";
  json["SelfInteractions"][0]["parameters14"] = {79.0, 3.72};
  json["BinaryInteractions"] = {{{"names", {"CH4", "other"}}, {"type", "lennard-jones"}, {"parameters", {120.0, 3.5}}}};
  const auto path = (workspace.path() / "force_field.json").string();

  // B without an interaction: the item is the 1-4 pair
  json["SelfInteractions"][1]["parameters"] = {0.0, 0.0};
  workspace.write("force_field.json", json.dump());
  {
    const ForceField ff(path);
    ASSERT_TRUE(ff.hasPair14Parameters());
    EXPECT_EQ(ff(0, 1).type, VDWParameters::Type::LennardJones);
    EXPECT_EQ(ff.pair14(0, 1).type, VDWParameters::Type::LennardJones);
    EXPECT_EQ(ff.pair14(0, 1).parameters.x, ff(0, 1).parameters.x);
    EXPECT_EQ(ff.pair14(0, 1).parameters.y, 3.5);
    EXPECT_EQ(ff.pair14(1, 0).parameters.y, 3.5);
  }

  // B with an interaction: the 1-4 pair mixed from the 1-4 parameters of A is kept, as it was
  json["SelfInteractions"][1]["parameters"] = {50.0, 3.0};
  workspace.write("force_field.json", json.dump());
  {
    const ForceField ff(path);
    ASSERT_TRUE(ff.hasPair14Parameters());
    EXPECT_EQ(ff(0, 1).parameters.y, 3.5);
    EXPECT_EQ(ff.pair14(0, 1).type, VDWParameters::Type::LennardJones);
    EXPECT_NEAR(ff.pair14(0, 1).parameters.y, 0.5 * (3.72 + 3.0), 1.0e-12);
  }
}

// With 'ComputeBET' the ceiling of the range may be "auto", on the system or on the adsorbate that is counted. The
// key of the system was skipped for the automatic maximum, the one of the adsorbate was still read as a number:
// '"MaxMacrostate" : "auto"' on the component, which is what asks for the automatic maximum, was refused.
TEST(INPUT_READER, compute_bet_takes_an_automatic_maximum_given_on_the_adsorbate)
{
  TemporaryDirectory workspace = makeTmmcWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  for (const bool onComponent : {false, true})
  {
    nlohmann::json input = readParallelTMMCExample();
    input["ComputeBET"] = true;
    setBETProbeProperties(input["Components"][0]);
    input["Systems"][0].erase("MacroStateMaximumNumberOfMolecules");
    (onComponent ? input["Components"][0] : input["Systems"][0])["MaxMacrostate"] = "auto";
    TemporaryInput temporary(std::move(input), "bet_automatic_ceiling", workspace.path());

    InputReader reader(temporary.path().filename().string());
    EXPECT_TRUE(reader.autoMacroStateMaximum) << onComponent;
  }

  // without 'ComputeBET' there is no automatic maximum, and "auto" is no number
  nlohmann::json input = readParallelTMMCExample();
  input["Systems"][0].erase("MacroStateMaximumNumberOfMolecules");
  input["Components"][0]["MaxMacrostate"] = "auto";
  EXPECT_FALSE(refusalOf(std::move(input), "automatic_ceiling_without_bet", workspace.path()).empty());
}

// A fugacity coefficient is positive (0 or left out for the equation of state) and an ideal-gas Rosenbluth weight
// is positive: a negative value or one that is no number went into the acceptance rules as it was.
TEST(INPUT_READER, fugacity_coefficients_and_rosenbluth_weights_have_to_be_positive)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  const auto refusal = [&](const char* key, nlohmann::json value)
  {
    nlohmann::json input = readNVTExample();
    input["Components"][0][key] = std::move(value);
    return refusalOf(std::move(input), "positive_values", workspace.path());
  };

  EXPECT_NE(refusal("FugacityCoefficient", -1.0).find("FugacityCoefficient"), std::string::npos);
  EXPECT_NE(refusal("FugacityCoefficient", nlohmann::json::array({-0.5})).find("FugacityCoefficient"),
            std::string::npos);
  EXPECT_NE(refusal("IdealGasRosenbluthWeight", 0.0).find("IdealGasRosenbluthWeight"), std::string::npos);
  EXPECT_NE(refusal("IdealGasRosenbluthWeight", -2.0).find("IdealGasRosenbluthWeight"), std::string::npos);
  EXPECT_NE(refusal("IdealGasRosenbluthWeight", nlohmann::json::array({0.0})).find("IdealGasRosenbluthWeight"),
            std::string::npos);

  // what is right is still read
  EXPECT_TRUE(refusal("FugacityCoefficient", 0.9).empty());
  EXPECT_TRUE(refusal("FugacityCoefficient", nlohmann::json::array({0.0})).empty());
  EXPECT_TRUE(refusal("IdealGasRosenbluthWeight", 1.0).empty());
  EXPECT_TRUE(refusal("IdealGasRosenbluthWeight", nlohmann::json::array({0.5})).empty());
}

// Only a lambda histogram that drives a fractional molecule takes a dU/dlambda group. The count that guards the
// number of groups took every component with 'ThermodynamicIntegration': five of them without a
// fractional-molecule move were refused as too many, although none of them takes a group.
TEST(INPUT_READER, thermodynamic_integration_without_a_fractional_molecule_takes_no_group)
{
  TemporaryDirectory workspace = makeBoxMdWorkspace();
  ScopedCurrentPath currentPath(workspace.path());

  nlohmann::json input = readNVTExample();
  input["SimulationType"] = "MonteCarlo";
  input["Systems"][0].erase("Ensemble");
  input["Systems"][0].erase("ComputeMSD");
  nlohmann::json component = input["Components"][0];
  component["FileName"] = "methane.json";
  component["CreateNumberOfMolecules"] = 1;
  component["ThermodynamicIntegration"] = true;
  input["Components"] = nlohmann::json::array();
  for (std::size_t i = 0; i < 5; ++i)
  {
    component["Name"] = std::format("methane-{}", i);
    input["Components"].push_back(component);
  }
  TemporaryInput temporary(std::move(input), "integration_without_groups", workspace.path());

  InputReader reader(temporary.path().filename().string());
  ASSERT_EQ(reader.systems.size(), 1uz);
  ASSERT_EQ(reader.systems[0].components.size(), 5uz);
  for (const Component& methane : reader.systems[0].components)
  {
    EXPECT_EQ(methane.lambdaGC.dUdlambdaGroupId, 0);
  }
}

// Zero is what the code that reads these intervals takes for 'off': an energy-bias grid that is made once and not
// rebuilt (the default is every 25 cycles, so that zero is the only way to say it), properties that are written at
// the end of the run only, the MBX logs. The check on intervals of zero allowed it for four keys and refused these
// before they were read.
TEST(INPUT_READER, an_interval_of_zero_is_read_where_zero_switches_it_off)
{
  auto read = [](auto&& change, std::string_view label)
  {
    TemporaryDirectory workspace = makeTmmcWorkspace();
    nlohmann::json input = readTMMCExample();
    change(input);
    TemporaryInput temporary(std::move(input), label, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    InputReader reader(temporary.path().filename().string());
  };
  EXPECT_NO_THROW(read([](nlohmann::json& input) { input["Systems"][0]["EnergyBiasRebuildEvery"] = 0; },
                       "interval_bias_rebuild"));
  for (const char* key : {"WriteMoleculePropertiesEvery", "WriteMoleculeShapeEvery", "WriteMoleculeBackboneEvery",
                          "WriteEndToEndACFEvery", "writemoleculepropertiesevery"})
  {
    EXPECT_NO_THROW(read([&](nlohmann::json& input) { input["Components"][0][key] = 0; }, "interval_write_zero"))
        << key;
  }
  // (an interval that divides the cycle is refused at zero, as before)
  EXPECT_THROW(read([](nlohmann::json& input) { input["Systems"][0]["SampleEnergyHistogramEvery"] = 0; },
                    "interval_sample_zero"),
               std::runtime_error);
}

// A reaction takes molecules and gives molecules, and its lambda settings are in the range of a lambda. A reaction
// with molecules on one side only was read (only the one with none on both sides was refused), and the three
// lambda settings were taken as they came, a value that is not a number passed over.
TEST(INPUT_READER, a_reaction_has_two_sides_and_lambda_settings_in_the_range_of_a_lambda)
{
  // what the reader says of the input, nothing where it reads it
  auto errorOf = [](auto&& change, std::string_view label) -> std::string
  {
    TemporaryDirectory workspace = makeTmmcWorkspace();
    nlohmann::json input = readTMMCExample();
    change(input);
    TemporaryInput temporary(std::move(input), label, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    try
    {
      InputReader reader(temporary.path().filename().string());
    }
    catch (const std::exception& error)
    {
      return error.what();
    }
    return {};
  };
  const std::size_t numberOfComponents = readTMMCExample()["Components"].size();
  ASSERT_GE(numberOfComponents, 1uz);
  const std::vector<std::size_t> one(numberOfComponents, 1uz);
  const std::vector<std::size_t> none(numberOfComponents, 0uz);
  auto reaction = [&](const std::vector<std::size_t>& reactants, const std::vector<std::size_t>& products)
  {
    nlohmann::json item;
    item["Reactants"] = reactants;
    item["Products"] = products;
    return item;
  };

  const std::string oneSided = "takes at least one molecule and gives at least one";
  EXPECT_NE(errorOf([&](nlohmann::json& input) { input["Systems"][0]["Reactions"] = {reaction(one, none)}; },
                    "reaction_no_products")
                .find(oneSided),
            std::string::npos);
  EXPECT_NE(errorOf([&](nlohmann::json& input) { input["Systems"][0]["Reactions"] = {reaction(none, one)}; },
                    "reaction_no_reactants")
                .find(oneSided),
            std::string::npos);
  EXPECT_NE(errorOf([&](nlohmann::json& input) { input["Systems"][0]["Reactions"] = {reaction(none, none)}; },
                    "reaction_nothing")
                .find(oneSided),
            std::string::npos);
  // (a reaction with both sides is not refused for its sides)
  const std::string twoSided =
      errorOf([&](nlohmann::json& input) { input["Systems"][0]["Reactions"] = {reaction(one, one)}; }, "reaction_two");
  EXPECT_EQ(twoSided.find(oneSided), std::string::npos) << twoSided;

  struct Case
  {
    const char* key;
    nlohmann::json value;
    bool refused;
  };
  const std::vector<Case> cases = {
      {"MaximumReactionLambdaChange", 0.0, true},          {"MaximumReactionLambdaChange", -0.1, true},
      {"MaximumReactionLambdaChange", 1.5, true},          {"MaximumReactionLambdaChange", 1.0e300, true},
      {"MaximumReactionLambdaChange", "0.3", true},        {"MaximumReactionLambdaChange", 1.0, false},
      {"MaximumReactionLambdaChange", 0.25, false},        {"MaximumReactionLambdaChangeProducts", 0.0, true},
      {"MaximumReactionLambdaChangeProducts", 2.0, true},  {"MaximumReactionLambdaChangeProducts", 0.5, false},
      {"LambdaSwitchPoint", -0.01, true},                  {"LambdaSwitchPoint", 1.01, true},
      {"LambdaSwitchPoint", true, true},                   {"LambdaSwitchPoint", 0.0, false},
      {"LambdaSwitchPoint", 1.0, false},
  };
  for (const Case& entry : cases)
  {
    const std::string name = std::format("'{}' must be", entry.key);
    // for all reactions of the system, and for one of them
    const std::string ofTheSystem = errorOf(
        [&](nlohmann::json& input)
        {
          input["Systems"][0]["Reactions"] = {reaction(one, one)};
          input["Systems"][0][entry.key] = entry.value;
        },
        "reaction_lambda_system");
    EXPECT_EQ(ofTheSystem.find(name) != std::string::npos, entry.refused)
        << entry.key << " " << entry.value.dump() << ": " << ofTheSystem;
    const std::string ofTheReaction = errorOf(
        [&](nlohmann::json& input)
        {
          nlohmann::json item = reaction(one, one);
          item[entry.key] = entry.value;
          input["Systems"][0]["Reactions"] = {item};
        },
        "reaction_lambda_reaction");
    EXPECT_EQ(ofTheReaction.find(std::format("reaction 0: {}", name)) != std::string::npos, entry.refused)
        << entry.key << " " << entry.value.dump() << ": " << ofTheReaction;
  }
}

// The 'Type' of a component is "Adsorbate" or "Cation". Anything else was read as an adsorbate without a word: a
// "cation" in another spelling, a number, a list.
TEST(INPUT_READER, the_type_of_a_component_is_adsorbate_or_cation)
{
  auto read = [](auto&& change, std::string_view label)
  {
    TemporaryDirectory workspace = makeTmmcWorkspace();
    nlohmann::json input = readTMMCExample();
    change(input);
    TemporaryInput temporary(std::move(input), label, workspace.path());
    ScopedCurrentPath currentPath(workspace.path());
    InputReader reader(temporary.path().filename().string());
  };
  EXPECT_NO_THROW(read([](nlohmann::json& input) { input["Components"][0]["Type"] = "Adsorbate"; }, "type_adsorbate"));
  EXPECT_NO_THROW(read([](nlohmann::json& input) { input["Components"][0]["Type"] = "cation"; }, "type_cation"));
  EXPECT_THROW(read([](nlohmann::json& input) { input["Components"][0]["Type"] = "Kation"; }, "type_unknown"),
               std::runtime_error);
  EXPECT_THROW(read([](nlohmann::json& input) { input["Components"][0]["Type"] = 1; }, "type_number"),
               std::runtime_error);
  EXPECT_THROW(read([](nlohmann::json& input) { input["Components"][0]["Type"] = nlohmann::json::array({"Cation"}); },
                    "type_list"),
               std::runtime_error);
}

// The counts of the force-field settings are whole numbers that are not negative. They were converted from
// whatever number the key held: -1 became the largest unsigned integer, which passed the test for "at least 1".
TEST(INPUT_READER, the_counts_of_the_force_field_settings_are_not_negative)
{
  auto read = [](const char* key, const nlohmann::json& value)
  {
    TemporaryDirectory workspace;
    nlohmann::json forceField = nlohmann::json::parse(input_reader_fixtures::kBoxForceFieldJson);
    forceField[key] = value;
    workspace.write("force_field.json", forceField.dump(2));
    return ForceField::readForceField(workspace.path().string(), "force_field.json").value();
  };
  for (const char* key : {"NumberOfTrialDirections", "NumberOfTorsionTrialDirections", "NumberOfFirstBeadPositions",
                          "NumberOfTrialMovesPerOpenBead", "RecoilGrowthMaximumRecoilLength",
                          "RecoilGrowthNumberOfTrialDirections", "NumberOfGridTestPoints"})
  {
    EXPECT_THROW(read(key, -1), std::runtime_error) << key;
    EXPECT_THROW(read(key, 2.5), std::runtime_error) << key;
    EXPECT_THROW(read(key, "2"), std::runtime_error) << key;
    EXPECT_NO_THROW(read(key, 2)) << key;
  }
  EXPECT_EQ(read("NumberOfTrialDirections", 7).settings.numberOfTrialDirections, 7uz);
  EXPECT_EQ(read("RecoilGrowthMaximumRecoilLength", 2).settings.recoilGrowthMaximumRecoilLength, 2uz);
  EXPECT_EQ(read("NumberOfGridTestPoints", 500).settings.numberOfGridTestPoints, 500uz);
  for (const char* key : {"NumberOfVDWGridPoints", "NumberOfCoulombGridPoints", "NumberOfExternalFieldGridPoints"})
  {
    EXPECT_THROW(read(key, nlohmann::json::array({8, -8, 8})), std::runtime_error) << key;
    EXPECT_THROW(read(key, nlohmann::json::array({8, 8.5, 8})), std::runtime_error) << key;
    EXPECT_NO_THROW(read(key, nlohmann::json::array({8, 9, 10}))) << key;
  }
  EXPECT_EQ(read("NumberOfExternalFieldGridPoints", nlohmann::json::array({8, 9, 10})).settings.numberOfExternalFieldGridPoints.y, 9uz);
  // (the interpolation scheme is one of three numbers, and not a negative one)
  EXPECT_THROW(read("InterpolationScheme", -3), std::runtime_error);
  EXPECT_NO_THROW(read("InterpolationScheme", 3));
}
