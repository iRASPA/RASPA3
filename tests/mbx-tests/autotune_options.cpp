#include <gtest/gtest.h>

#include <cstdlib>

#include "../test_support.hpp"

import std;
import archive;
import json;
import input_reader;
import system;
import forcefield;
import component;
import simulationbox;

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

class ScopedEnvVar
{
 public:
  ScopedEnvVar(const char* name, const char* value) : key(name)
  {
    if (const char* cur = std::getenv(name)) previous = std::string(cur);
    set(value);
  }
  ~ScopedEnvVar() { set(previous ? previous->c_str() : nullptr); }

 private:
  void set(const char* val)
  {
#ifdef _WIN32
    _putenv_s(key.c_str(), val ? val : "");
#else
    if (val)
      setenv(key.c_str(), val, 1);
    else
      unsetenv(key.c_str());
#endif
  }
  std::string key;
  std::optional<std::string> previous;
};

void writeRigidWaterFixture(TemporaryDirectory& dir, double dipoleTolerance = 1.0e-22)
{
  const nlohmann::json ff = {{"PseudoAtoms",
                              {{{"name", "Ow"},
                                {"framework", false},
                                {"print_to_output", true},
                                {"element", "O"},
                                {"print_as", "O"},
                                {"mass", 15.9994},
                                {"charge", -0.8476},
                                {"selfInteraction", {{"type", "lennard-jones"}, {"parameters", {78.197, 3.1655}}}}},
                               {{"name", "Hw"},
                                {"framework", false},
                                {"print_to_output", true},
                                {"element", "H"},
                                {"print_as", "H"},
                                {"mass", 1.00794},
                                {"charge", 0.4238},
                                {"selfInteraction", {{"type", "none"}, {"parameters", nlohmann::json::array()}}}}}},
                             {"MixingRule", "Lorentz-Berthelot"},
                             {"TruncationMethod", "truncated"}};
  const nlohmann::json h2o = {
      {"CriticalTemperature", 647.096},
      {"CriticalPressure", 22064000.0},
      {"AcentricFactor", 0.344},
      {"Type", "rigid"},
      {"pseudoAtoms", nlohmann::json::array({nlohmann::json::array({"Ow", {0.0, 0.0, 0.0}}),
                                             nlohmann::json::array({"Hw", {0.75695, 0.58588, 0.0}}),
                                             nlohmann::json::array({"Hw", {-0.75695, 0.58588, 0.0}})})}};
  const nlohmann::json mbx = {{"MBX",
                               {{"box", nlohmann::json::array()},
                                {"twobody_cutoff", 9.0},
                                {"threebody_cutoff", 4.5},
                                {"max_n_eval_1b", 500},
                                {"max_n_eval_2b", 500},
                                {"max_n_eval_3b", 500},
                                {"dipole_tolerance", dipoleTolerance},
                                {"dipole_max_it", 100},
                                {"dipole_method", "cg"},
                                {"alpha_ewald_elec", 0.6},
                                {"grid_density_elec", 2.5},
                                {"spline_order_elec", 6},
                                {"alpha_ewald_disp", 0.6},
                                {"grid_density_disp", 2.5},
                                {"spline_order_disp", 6},
                                {"realspace_cutoff", 9.0},
                                {"monomers_file", ""},
                                {"connectivity_file", ""},
                                {"nonbonded_file", ""},
                                {"grid_fftdim_elec", nlohmann::json::array()},
                                {"grid_fftdim_disp", nlohmann::json::array()},
                                {"ignore_1b_poly", nlohmann::json::array()},
                                {"ignore_2b_poly", nlohmann::json::array()},
                                {"ignore_3b_poly", nlohmann::json::array()},
                                {"ignore_4b_poly", {"h2o", "h2o", "h2o", "h2o"}}}}};
  dir.write("force_field.json", ff.dump(2));
  dir.write("h2o.json", h2o.dump(2));
  dir.write("mbx.json", mbx.dump(2));
}

nlohmann::json baseSimulationJson()
{
  return {{"SimulationType", "MonteCarlo"},
          {"NumberOfProductionCycles", 1},
          {"NumberOfInitializationCycles", 0},
          {"NumberOfEquilibrationCycles", 0},
          {"PrintEvery", 1},
          {"Systems",
           {{{"Type", "Box"},
             {"BoxLengths", {25.0, 25.0, 25.0}},
             {"ExternalTemperature", 298.15},
             {"UseMBX", true},
             {"MBXSettingsFile", "mbx.json"},
             {"MBXAcceleration", "AutoTune"},
             {"MBXDevice", "CPU"}}}},
          {"Components",
           {{{"Name", "h2o"},
             {"TranslationProbability", 0.5},
             {"RotationProbability", 0.5},
             {"CreateNumberOfMolecules", 2}}}}};
}
}  // namespace

TEST(mbx_autotune_options, explicit_false_and_zero_are_locked_and_preserved)
{
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir, 1.0e-22);
  nlohmann::json sim = baseSimulationJson();
  auto& sysJson = sim["Systems"][0];
  sysJson["MBXGPUInductionWarmStart"] = false;
  sysJson["MBXGPURigidWaterDispersionRebuilds"] = false;
  sysJson["MBXGPUInductionDeviceConvergence"] = false;
  sysJson["MBXGPUInductionPollInterval"] = 0;
  sysJson["MBXAutoTunePressure"] = false;
  dir.write("simulation.json", sim.dump(2));

  ScopedCurrentPath cwd(dir.path());
  InputReader reader("simulation.json");
  ASSERT_EQ(reader.systems.size(), 1u);
  auto& sys = reader.systems.front();
  auto& mc = sys.mbxMCAcceleration;

  EXPECT_FALSE(mc.gpuInductionWarmStart);
  EXPECT_FALSE(mc.gpuRigidWaterDispersionRebuilds);
  EXPECT_FALSE(mc.gpuInductionDeviceConvergence);
  EXPECT_EQ(mc.gpuInductionPollInterval, 0);
  EXPECT_FALSE(mc.autoTunePressure);

  EXPECT_TRUE(mc.locked("MBXGPUInductionWarmStart"));
  EXPECT_TRUE(mc.locked("MBXGPURigidWaterDispersionRebuilds"));
  EXPECT_TRUE(mc.locked("MBXGPUInductionDeviceConvergence"));
  EXPECT_TRUE(mc.locked("MBXGPUInductionPollInterval"));
  EXPECT_TRUE(mc.locked("MBXAutoTunePressure"));

  const auto execJson = sys.jsonMBXMCExecution();
  ASSERT_TRUE(execJson.contains("MBXMCInputOverrides"));
  const auto& overrides = execJson.at("MBXMCInputOverrides");
  EXPECT_EQ(overrides.at("MBXGPUInductionWarmStart"), nlohmann::json(false));
  EXPECT_EQ(overrides.at("MBXGPURigidWaterDispersionRebuilds"), nlohmann::json(false));
  EXPECT_EQ(overrides.at("MBXGPUInductionDeviceConvergence"), nlohmann::json(false));
  ASSERT_TRUE(overrides.at("MBXGPUInductionPollInterval").is_number_integer());
  EXPECT_FALSE(overrides.at("MBXGPUInductionPollInterval").is_boolean());
  EXPECT_EQ(overrides.at("MBXGPUInductionPollInterval").get<int>(), 0);

  // Bundled candidates attempting to change any locked false or 0 must be rejected as locked conflicts.
  std::string reason;
  bool lockedConflict = false;
  EXPECT_FALSE(mc.applyTunedOverrides({{"MBXGPUInductionWarmStart", true}}, true, false, false, true, true, true,
                                      &reason, &lockedConflict));
  EXPECT_TRUE(lockedConflict);

  lockedConflict = false;
  EXPECT_FALSE(mc.applyTunedOverrides({{"MBXGPUInductionDeviceConvergence", false}, {"MBXGPUInductionPollInterval", 2}},
                                      true, false, false, true, true, true, &reason, &lockedConflict));
  EXPECT_TRUE(lockedConflict);
  EXPECT_EQ(mc.gpuInductionPollInterval, 0);
}

TEST(mbx_autotune_options, published_v24_and_v30_archive_boundaries)
{
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir);
  dir.write("simulation.json", baseSimulationJson().dump(2));
  ScopedCurrentPath cwd(dir.path());
  InputReader reader("simulation.json");
  ASSERT_EQ(reader.systems.size(), 1u);
  System original = reader.systems.front();
  auto& mc = original.mbxMCAcceleration;
  mc = {};
  constexpr std::uint64_t sentinel = 0xC5DA71B94F6308E2ULL;
  const auto path = dir.path() / "checkpoint.bin";
  std::uintmax_t v24Size = 0;
  for (const std::uint64_t version : {24u, 30u})
  {
    SCOPED_TRACE(version);
    const bool mixed = version == 30;
    mc.mixedMolecularPCG = mc.gpuMixedDipoleField = mc.genericElectrostatics = mixed;
    {
      std::ofstream out(path, std::ios::binary);
      Archive<std::ofstream> archive(out);
      archive << original << sentinel;
    }
    if (!mixed)
      v24Size = std::filesystem::file_size(path);
    else
      ASSERT_EQ(std::filesystem::file_size(path), v24Size + 6 * sizeof(std::uint8_t));

    std::ifstream in(path, std::ios::binary);
    Archive<std::ifstream> archive(in);
    std::uint64_t header = 0;
    archive >> header;
    ASSERT_EQ(header, version);
    in.seekg(0);
    System restored;
    std::uint64_t next = 0;
    archive >> restored >> next;
    EXPECT_EQ(next, sentinel);
    const auto& saved = restored.mbxMCAcceleration;
    EXPECT_EQ(saved.mixedMolecularPCG, mixed);
    EXPECT_EQ(saved.gpuMixedDipoleField, mixed);
    EXPECT_FALSE(saved.generatedPIPs);
    EXPECT_FALSE(saved.generatedPIPGradients);
    EXPECT_FALSE(saved.genericLocalClusters);
    EXPECT_EQ(saved.genericElectrostatics, mixed);
    EXPECT_FALSE(saved.gpuWaterESP);
    EXPECT_FALSE(saved.gpuBulkCO2Electrostatics);
    EXPECT_TRUE(saved.tuneSnapshot.empty());
  }
}

TEST(mbx_autotune_options, reject_incompatible_system_versions_before_reading_payload)
{
  TemporaryDirectory dir;
  const auto path = dir.path() / "unsupported.bin";
  for (const std::uint64_t version : {18u, 25u, 26u, 27u, 28u, 29u, 36u})
  {
    SCOPED_TRACE(version);
    {
      std::ofstream out(path, std::ios::binary);
      Archive<std::ofstream> archive(out);
      archive << version << 298.15;
    }
    std::ifstream in(path, std::ios::binary);
    Archive<std::ifstream> archive(in);
    System restored;
    EXPECT_THROW(archive >> restored, std::runtime_error);
    EXPECT_EQ(in.tellg(), std::streampos(sizeof(version)));
  }
}

TEST(mbx_autotune_options, v31_boolean_checkpoint_and_typed_v33_round_trip)
{
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir, 1.0e-22);
  nlohmann::json sim = baseSimulationJson();
  dir.write("simulation.json", sim.dump(2));

  ScopedCurrentPath cwd(dir.path());
  InputReader reader("simulation.json");
  ASSERT_EQ(reader.systems.size(), 1u);
  System original = reader.systems.front();

  // A saved AutoTune decision requires at least v31.
  original.mbxMCAcceleration.tuneSnapshot =
      nlohmann::json{{"selected", "Single stream"},
                     {"overrides", {{"MBXGPUInductionStreamOverlap", false}, {"MBXGPUWaterPMEFirst", false}}}}
          .dump();

  const auto v31Path = dir.path() / "v31_checkpoint.bin";
  {
    std::ofstream out(v31Path, std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << original;
  }
  {
    std::ifstream raw(v31Path, std::ios::binary);
    Archive<std::ifstream> headerReader(raw);
    std::uint64_t writtenVersion = 0;
    headerReader >> writtenVersion;
    EXPECT_EQ(writtenVersion, 31u);
  }

  System restoredV31;
  {
    std::ifstream in(v31Path, std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restoredV31;
  }
  EXPECT_EQ(restoredV31.mbxMCAcceleration.tuneSnapshot, original.mbxMCAcceleration.tuneSnapshot);
  EXPECT_FALSE(restoredV31.mbxMCAcceleration.gpuRigidWaterDispersionRebuilds);
  EXPECT_FALSE(restoredV31.mbxMCAcceleration.autoTunePressure);

  // Verify strict JSON type parsing for both legacy boolean keys and integer 0/1/2 poll intervals.
  auto slots = restoredV31.mbxMCAcceleration.schedulingOptions();
  EXPECT_FALSE(
      System::MBXMCAcceleration::parseTunedJsonValue(slots.at("MBXGPUInductionPollInterval"), nlohmann::json(false))
          .has_value());
  EXPECT_FALSE(
      System::MBXMCAcceleration::parseTunedJsonValue(slots.at("MBXGPUInductionPollInterval"), nlohmann::json(3))
          .has_value());
  EXPECT_FALSE(System::MBXMCAcceleration::parseTunedJsonValue(slots.at("MBXGPUInductionWarmStart"), nlohmann::json(1))
                   .has_value());
  const auto poll2 =
      System::MBXMCAcceleration::parseTunedJsonValue(slots.at("MBXGPUInductionPollInterval"), nlohmann::json(2));
  ASSERT_TRUE(poll2.has_value());
  EXPECT_EQ(std::get<int>(*poll2), 2);

  // Now enable v33 fields and verify binary round-trip preservation.
  System v33System = original;
  v33System.mbxMCAcceleration.gpuRigidWaterDispersionRebuilds = true;
  v33System.mbxMCAcceleration.autoTunePressure = true;
  v33System.mbxMCAcceleration.tuneSnapshot = nlohmann::json{
      {"selected", "Core(Cold,HostPoll2,DispBaseCPU)"},
      {"overrides",
       {{"MBXGPUInductionDeviceConvergence", false},
        {"MBXGPUInductionPollInterval", 2},
        {"MBXGPURigidWaterDispersionRebuilds",
         false}}}}.dump();

  const auto v33Path = dir.path() / "v33_checkpoint.bin";
  {
    std::ofstream out(v33Path, std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << v33System;
  }
  System restoredV33;
  {
    std::ifstream in(v33Path, std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restoredV33;
  }
  EXPECT_TRUE(restoredV33.mbxMCAcceleration.gpuRigidWaterDispersionRebuilds);
  EXPECT_TRUE(restoredV33.mbxMCAcceleration.autoTunePressure);
  EXPECT_EQ(restoredV33.mbxMCAcceleration.tuneSnapshot, v33System.mbxMCAcceleration.tuneSnapshot);
  EXPECT_FALSE(restoredV33.mbxMCAcceleration.gpuInductionBatchedChecks);

  // A batched host schedule must survive a restart, including a locked poll interval of zero.
  System v34System = original;
  v34System.mbxMCAcceleration.gpuInductionBatchedChecks = true;
  v34System.mbxMCAcceleration.gpuInductionPollInterval = 0;
  const auto v34Path = dir.path() / "v34_checkpoint.bin";
  {
    std::ofstream out(v34Path, std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << v34System;
  }
  System restoredV34;
  {
    std::ifstream in(v34Path, std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restoredV34;
  }
  EXPECT_TRUE(restoredV34.mbxMCAcceleration.gpuInductionBatchedChecks);
  EXPECT_EQ(restoredV34.mbxMCAcceleration.gpuInductionPollInterval, 0);
}

TEST(mbx_autotune_options, polarization_defaults_and_restart_model)
{
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir);
  ScopedCurrentPath cwd(dir.path());
  auto sim = baseSimulationJson();
  dir.write("default.json", sim.dump());
  InputReader reader("default.json");
  System original = reader.systems.at(0);
  EXPECT_TRUE(original.mbxPolarizationEnabled());
  auto& input = sim["Systems"][0];
  input["MBXPolarization"] = true;
  dir.write("on.json", sim.dump());
  InputReader enabled("on.json");
  EXPECT_TRUE(enabled.systems.at(0).mbxPolarizationEnabled());
  input["MBXPolarization"] = false;
  dir.write("water_off.json", sim.dump());
  EXPECT_THROW({ InputReader invalid("water_off.json"); }, std::exception);
  input.erase("MBXPolarization");
  auto settings = nlohmann::json::parse(original.mbxSettings);
  settings["MBX"]["raspa_permanent_only"] = true;
  dir.write("reserved.json", settings.dump());
  input["MBXSettingsFile"] = "reserved.json";
  dir.write("injected.json", sim.dump());
  EXPECT_THROW({ InputReader invalid("injected.json"); }, std::exception);

  // Exercise only the archive header, without evaluating a GPU configuration.
  original.mbxSettings = settings.dump();
  EXPECT_FALSE(original.mbxPolarizationEnabled());
  const auto path = dir.path() / "off.bin";
  {
    std::ofstream out(path, std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << original;
  }
  std::ifstream in(path, std::ios::binary);
  Archive<std::ifstream> archive(in);
  std::uint64_t header = 0;
  archive >> header;
  EXPECT_EQ(header, 35u);
}

TEST(mbx_autotune_options, unsupported_device_and_loose_tolerance_fallbacks)
{
  ScopedEnvVar disableFullCUDA("MBX_GPU_ELECTROSTATICS", "0");
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir, 1.0e-9);  // Loose tolerance (> 1e-22) must never auto-enable warm start.

  // 1. Flexible water with MBXDevice: Auto and MBX_GPU_ELECTROSTATICS=0 falls back cleanly to CPU Native MBX.
  nlohmann::json flexAuto = baseSimulationJson();
  dir.write("h2o.json", R"json({
      "Type":"flexible",
      "PseudoAtoms":[["Ow",[0.0,0.0,0.0]], ["Hw",[0.958,0.0,0.0]], ["Hw",[-0.2401945,0.9274001,0.0]]],
      "Connectivity":[[0,1],[0,2]],
      "Bonds":[[["Ow","Hw"],"HARMONIC",[0.0,0.958]]],
      "Bends":[[[1,0,2],"HARMONIC",[0.0,104.52]]]
    })json");
  flexAuto["Components"][0]["BeadDisplacementProbability"] = 1.0;
  auto& flexSys = flexAuto["Systems"][0];
  flexSys["MBXAcceleration"] = "Auto";
  flexSys["MBXDevice"] = "Auto";
  flexSys["MBXFlexibleWater"] = true;
  dir.write("simulation_flex_auto.json", flexAuto.dump(2));

  ScopedCurrentPath cwd(dir.path());
  {
    InputReader reader("simulation_flex_auto.json");
    ASSERT_EQ(reader.systems.size(), 1u);
    const auto& sys = reader.systems.front();
    EXPECT_FALSE(sys.mbxUseGPUPME);
    EXPECT_FALSE(sys.mbxGPUFlexibleWaterElectrostatics);
    EXPECT_FALSE(sys.mbxMCAcceleration.gpuInductionWarmStart);
    EXPECT_EQ(sys.mbxMCAcceleration.accelerationPlan, "Native MBX");
  }

  // 2. Explicit ESP without full CUDA electrostatics is rejected rather than silently downgraded.
  writeRigidWaterFixture(dir, 1.0e-9);
  nlohmann::json invalidESP = baseSimulationJson();
  invalidESP["Systems"][0]["MBXAcceleration"] = "Auto";
  invalidESP["Systems"][0]["MBXDevice"] = "Auto";
  invalidESP["Systems"][0]["MBXElectrostatics"] = "ESP";
  dir.write("simulation_invalid_esp.json", invalidESP.dump(2));
  EXPECT_THROW({ InputReader bad("simulation_invalid_esp.json"); }, std::exception);

  // 3. MBXAutoTunePressure: true without MBXAcceleration: AutoTune is rejected.
  nlohmann::json invalidTunePressure = baseSimulationJson();
  invalidTunePressure["Systems"][0]["MBXAcceleration"] = "Auto";
  invalidTunePressure["Systems"][0]["MBXAutoTunePressure"] = true;
  dir.write("simulation_invalid_pressure_tune.json", invalidTunePressure.dump(2));
  EXPECT_THROW({ InputReader bad("simulation_invalid_pressure_tune.json"); }, std::exception);
}
