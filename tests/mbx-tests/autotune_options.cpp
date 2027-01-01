#include <gtest/gtest.h>

#include <cstdlib>

#include "../test_support.hpp"

import std;
import archive;
import json;
import input_reader;
import system;
import mbx_state;
import mbx_restart;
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
  auto& mc = sys.mbx.acceleration;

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

TEST(mbx_autotune_options, one_archive_layout_for_the_mbx_options)
{
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir);
  dir.write("simulation.json", baseSimulationJson().dump(2));
  ScopedCurrentPath cwd(dir.path());
  InputReader reader("simulation.json");
  ASSERT_EQ(reader.systems.size(), 1u);
  System original = reader.systems.front();
  auto& mc = original.mbx.acceleration;
  mc = {};
  constexpr std::uint64_t sentinel = 0xC5DA71B94F6308E2ULL;
  const auto path = dir.path() / "checkpoint.bin";
  std::uintmax_t size = 0;
  for (const bool mixed : {false, true})
  {
    SCOPED_TRACE(mixed);
    mc.mixedMolecularPCG = mc.gpuMixedDipoleField = mc.genericElectrostatics = mixed;
    {
      std::ofstream out(path, std::ios::binary);
      Archive<std::ofstream> archive(out);
      archive << original << sentinel;
    }
    if (!mixed)
      size = std::filesystem::file_size(path);
    else
      ASSERT_EQ(std::filesystem::file_size(path), size);

    std::ifstream in(path, std::ios::binary);
    Archive<std::ifstream> archive(in);
    std::uint64_t header = 0;
    archive >> header;
    ASSERT_EQ(header, original.versionNumber);
    in.seekg(0);
    System restored;
    std::uint64_t next = 0;
    archive >> restored >> next;
    EXPECT_EQ(next, sentinel);
    const auto& saved = restored.mbx.acceleration;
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

TEST(mbx_autotune_options, reject_later_system_versions_before_reading_payload)
{
  TemporaryDirectory dir;
  const auto path = dir.path() / "unsupported.bin";
  for (const std::uint64_t version : {System{}.versionNumber + 1, std::uint64_t{35}})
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

TEST(mbx_autotune_options, tuned_schedules_survive_a_checkpoint)
{
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir, 1.0e-22);
  nlohmann::json sim = baseSimulationJson();
  dir.write("simulation.json", sim.dump(2));

  ScopedCurrentPath cwd(dir.path());
  InputReader reader("simulation.json");
  ASSERT_EQ(reader.systems.size(), 1u);
  System original = reader.systems.front();

  original.mbx.acceleration.tuneSnapshot =
      nlohmann::json{{"selected", "Single stream"},
                     {"overrides", {{"MBXGPUInductionStreamOverlap", false}, {"MBXGPUWaterPMEFirst", false}}}}
          .dump();

  const auto tunedPath = dir.path() / "tuned_checkpoint.bin";
  {
    std::ofstream out(tunedPath, std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << original;
  }

  System restoredTuned;
  {
    std::ifstream in(tunedPath, std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restoredTuned;
  }
  EXPECT_EQ(restoredTuned.mbx.acceleration.tuneSnapshot, original.mbx.acceleration.tuneSnapshot);
  EXPECT_FALSE(restoredTuned.mbx.acceleration.gpuRigidWaterDispersionRebuilds);
  EXPECT_FALSE(restoredTuned.mbx.acceleration.autoTunePressure);

  // Verify strict JSON type parsing for both legacy boolean keys and integer 0/1/2 poll intervals.
  auto slots = restoredTuned.mbx.acceleration.schedulingOptions();
  EXPECT_FALSE(MBXMCAcceleration::parseTunedJsonValue(slots.at("MBXGPUInductionPollInterval"), nlohmann::json(false))
                   .has_value());
  EXPECT_FALSE(
      MBXMCAcceleration::parseTunedJsonValue(slots.at("MBXGPUInductionPollInterval"), nlohmann::json(3)).has_value());
  EXPECT_FALSE(
      MBXMCAcceleration::parseTunedJsonValue(slots.at("MBXGPUInductionWarmStart"), nlohmann::json(1)).has_value());
  const auto poll2 = MBXMCAcceleration::parseTunedJsonValue(slots.at("MBXGPUInductionPollInterval"), nlohmann::json(2));
  ASSERT_TRUE(poll2.has_value());
  EXPECT_EQ(std::get<int>(*poll2), 2);

  // Now enable the dispersion rebuilds and the pressure tuning, and verify binary round-trip preservation.
  System pressureSystem = original;
  pressureSystem.mbx.acceleration.gpuRigidWaterDispersionRebuilds = true;
  pressureSystem.mbx.acceleration.autoTunePressure = true;
  pressureSystem.mbx.acceleration.tuneSnapshot = nlohmann::json{
      {"selected", "Core(Cold,HostPoll2,DispBaseCPU)"},
      {"overrides",
       {{"MBXGPUInductionDeviceConvergence", false},
        {"MBXGPUInductionPollInterval", 2},
        {"MBXGPURigidWaterDispersionRebuilds",
         false}}}}.dump();

  const auto pressurePath = dir.path() / "pressure_checkpoint.bin";
  {
    std::ofstream out(pressurePath, std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << pressureSystem;
  }
  System restoredPressure;
  {
    std::ifstream in(pressurePath, std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restoredPressure;
  }
  EXPECT_TRUE(restoredPressure.mbx.acceleration.gpuRigidWaterDispersionRebuilds);
  EXPECT_TRUE(restoredPressure.mbx.acceleration.autoTunePressure);
  EXPECT_EQ(restoredPressure.mbx.acceleration.tuneSnapshot, pressureSystem.mbx.acceleration.tuneSnapshot);
  EXPECT_FALSE(restoredPressure.mbx.acceleration.gpuInductionBatchedChecks);

  // A batched host schedule must survive a restart, including a locked poll interval of zero.
  System batchedSystem = original;
  batchedSystem.mbx.acceleration.gpuInductionBatchedChecks = true;
  batchedSystem.mbx.acceleration.gpuInductionPollInterval = 0;
  const auto batchedPath = dir.path() / "batched_checkpoint.bin";
  {
    std::ofstream out(batchedPath, std::ios::binary);
    Archive<std::ofstream> archive(out);
    archive << batchedSystem;
  }
  System restoredBatched;
  {
    std::ifstream in(batchedPath, std::ios::binary);
    Archive<std::ifstream> archive(in);
    archive >> restoredBatched;
  }
  EXPECT_TRUE(restoredBatched.mbx.acceleration.gpuInductionBatchedChecks);
  EXPECT_EQ(restoredBatched.mbx.acceleration.gpuInductionPollInterval, 0);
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
  auto settings = nlohmann::json::parse(original.mbx.settings);
  settings["MBX"]["raspa_permanent_only"] = true;
  dir.write("reserved.json", settings.dump());
  input["MBXSettingsFile"] = "reserved.json";
  dir.write("injected.json", sim.dump());
  EXPECT_THROW({ InputReader invalid("injected.json"); }, std::exception);

  // Exercise only the archive header, without evaluating a GPU configuration: RASPA 3.1.0 refuses the file.
  original.mbx.settings = settings.dump();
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
  EXPECT_EQ(header, original.versionNumber);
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
    EXPECT_FALSE(sys.mbx.useGPUPME);
    EXPECT_FALSE(sys.mbx.gpuFlexibleWaterElectrostatics);
    EXPECT_FALSE(sys.mbx.acceleration.gpuInductionWarmStart);
    EXPECT_EQ(sys.mbx.acceleration.accelerationPlan, "Native MBX");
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

// What Auto adds for bulk water with a tight solve depends on the solver modes and on the moves of the run. The warm
// start of flexible water was also added in strict mode and to the FP32 and Hylleraas solvers, and a block length of
// the environment was not seen. The generic solver was accepted next to the full CUDA solve of flexible water.
TEST(mbx_autotune_options, automatic_water_schedules_leave_solver_modes_and_blocks_alone)
{
  ScopedEnvVar fullCUDA("MBX_GPU_ELECTROSTATICS", "1");
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir, 1.0e-22);
  ScopedCurrentPath cwd(dir.path());
  const auto read = [&](const nlohmann::json& options, bool flexible)
  {
    nlohmann::json sim = baseSimulationJson();
    auto& sys = sim["Systems"][0];
    sys.erase("MBXAcceleration");
    sys.erase("MBXDevice");
    if (flexible)
    {
      sys["MBXFlexibleWater"] = true;
      sim["Components"][0]["BeadDisplacementProbability"] = 1.0;
    }
    sys.update(options);
    dir.write("simulation.json", sim.dump(2));
    return std::move(InputReader("simulation.json").systems.front());
  };
  const nlohmann::json automatic = {{"MBXAcceleration", "Auto"}};
  const auto with = [&](const char* key, const nlohmann::json& value)
  {
    nlohmann::json options = automatic;
    options[key] = value;
    return options;
  };

  {
    const System rigid = read(automatic, false);
    if (rigid.mbx.acceleration.accelerationPlan != "Water CUDA PME")
      GTEST_SKIP() << "needs a device with the full water electrostatics";
    EXPECT_TRUE(rigid.mbx.acceleration.gpuInductionWarmStart);
    EXPECT_TRUE(rigid.mbx.gpuRigidWaterPressureVirial);
  }
  const System option = read(with("MBXCBMCBlockLength", 20), false);
  EXPECT_FALSE(option.mbx.acceleration.gpuInductionWarmStart);
  EXPECT_FALSE(option.mbx.gpuRigidWaterPressureVirial);
  {
    ScopedEnvVar blocks("RASPA_MBX_CBMC_BLOCK", "20");
    const System environment = read(automatic, false);
    EXPECT_FALSE(environment.mbx.acceleration.gpuInductionWarmStart);
    EXPECT_FALSE(environment.mbx.gpuRigidWaterPressureVirial);
    EXPECT_EQ(environment.mbx.acceleration.gpuInductionPollInterval, option.mbx.acceleration.gpuInductionPollInterval);
  }

  dir.write("h2o.json", R"json({
      "Type":"flexible",
      "PseudoAtoms":[["Ow",[0.0,0.0,0.0]], ["Hw",[0.958,0.0,0.0]], ["Hw",[-0.2401945,0.9274001,0.0]]],
      "Connectivity":[[0,1],[0,2]],
      "Bonds":[[["Ow","Hw"],"HARMONIC",[0.0,0.958]]],
      "Bends":[[[1,0,2],"HARMONIC",[0.0,104.52]]]
    })json");
  EXPECT_TRUE(read(automatic, true).mbx.acceleration.gpuInductionWarmStart);
  EXPECT_FALSE(read(with("MBXAcceleration", "Strict"), true).mbx.acceleration.gpuInductionWarmStart);
  EXPECT_FALSE(read(with("MBXGPUFP32DefectCorrection", true), true).mbx.acceleration.gpuInductionWarmStart);
  EXPECT_FALSE(read(with("MBXGPUHylleraasEnergy", true), true).mbx.acceleration.gpuInductionWarmStart);

  const nlohmann::json device = {{"MBXUseGPUPME", true}, {"MBXGPUFlexibleWaterElectrostatics", true}};
  EXPECT_NO_THROW((void)read(device, true));
  nlohmann::json both = device;
  both["MBXMolecularPCG"] = true;
  EXPECT_THROW((void)read(both, true), std::invalid_argument);
}

TEST(mbx_autotune_options, archived_pcg_schedule_precedes_automatic_convergence_defaults)
{
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir);
  dir.write("simulation.json", baseSimulationJson().dump());
  ScopedCurrentPath cwd(dir.path());
  InputReader reader("simulation.json");
  for (bool device : {true, false})
  {
    auto input = reader.systems;
    auto archived = reader.systems;
    auto& saved = archived.front().mbx;
    saved.useGPUPME = true;
    saved.mutualInduction = true;
    saved.acceleration.gpuInductionMolecularPCG = true;
    saved.acceleration.gpuInductionDeviceConvergence = device;
    saved.acceleration.gpuInductionPollInterval = device ? 0 : 2;
    auto& options = input.front().mbx.acceleration;
    options.requested["MBXUseGPUPME"] = true;
    options.requested["MBXGPUInductionMolecularPCG"] = true;
    options.gpuInductionMolecularPCG = true;
    options.gpuInductionPollInterval = device ? 2 : 0;
    options.gpuInductionDeviceConvergence = !device;
    options.requested["MBXGPUInductionDeviceConvergence"] = !device;
    options.requested["MBXGPUInductionPollInterval"] = device;
    options.automaticOptions = {"MBXGPUInductionDeviceConvergence", "MBXGPUInductionPollInterval"};
    MBXRestart(input, true).apply(archived);
    EXPECT_EQ(saved.acceleration.gpuInductionDeviceConvergence, device);
    EXPECT_EQ(saved.acceleration.gpuInductionPollInterval, device ? 0 : 2);
  }
}

TEST(mbx_autotune_options, cpu_continuation_drops_buffered_gpu_cbmc_trials)
{
  TemporaryDirectory dir;
  writeRigidWaterFixture(dir);
  dir.write("simulation.json", baseSimulationJson().dump());
  ScopedCurrentPath cwd(dir.path());
  InputReader reader("simulation.json");
  auto archived = reader.systems;
  auto& saved = archived.front();
  saved.mbx.useGPUPME = true;
  saved.forceField.mbxCBMC.gpuBufferedTransfers = true;
  saved.forceField.mbxCBMC.gpuTrialEnergies = true;
  MBXRestart(reader.systems, true).apply(archived);
  EXPECT_FALSE(saved.mbx.useGPUPME);
  EXPECT_FALSE(saved.forceField.mbxCBMC.gpuTrialEnergies);
  EXPECT_FALSE(saved.forceField.mbxCBMC.gpuBufferedTransfers);
}
