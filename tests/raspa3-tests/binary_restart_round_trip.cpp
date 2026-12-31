#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "molecule_fixtures.hpp"

import std;

import int3;
import archive;
import atom;
import forcefield;
import pseudo_atom;
import framework;
import component;
import system;
import mbx_state;
import mbx_restart;
import simulationbox;
import write_lammps_data;
import sample_movies;
import mc_moves_move_types;
import mc_moves_random_translation;
import double3;
import running_energy;
import energy_status;
import energy_dudlambda;
import ewald_structure_factor;
import mc_moves_probabilities;
import json;
import monte_carlo;
import transition_matrix;
import molecular_dynamics;
import property_partial_molar_properties;

// Binary restart round trips of the state that a restart read used to lose: the unit-cell data of a framework,
// the mixing rule of a force field, the source of a pseudo-atom, the file and frame bookkeeping of the movie and
// LAMMPS writers, and the conformation reservoirs a System rebuilds on read (they are not stored).

namespace
{

template <typename T>
void roundTrip(const T& original, T& restored, std::string_view name)
{
  TemporaryFile file(std::format("{}.bin", name), "");
  {
    std::ofstream stream(file.path(), std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << original;
  }
  {
    std::ifstream stream(file.path(), std::ios::binary);
    Archive<std::ifstream> archive(stream);
    archive >> restored;
  }
}

}  // namespace

TEST(BINARY_RESTART_ROUND_TRIP, mbx_schedules_are_kept_independently_of_device_availability)
{
  const auto ff = ForceField::makeZeoliteForceField(12.0, true, false, true);
  System original(ff, SimulationBox(26.0, 28.0, 30.0), false, 300.0, 1.e4, 1.0, {},
                  {Component::makeMethane(ff, 0)}, {}, {1}, 5);
  // Exercise the binary layout without initializing an MBX engine.
  constexpr bool MBXMCAcceleration::* flags[] = {
      &MBXMCAcceleration::gpuCO2PCGFusion,
      &MBXMCAcceleration::gpuCO2DampingTable,
      &MBXMCAcceleration::gpuCO2SplineReuse,
      &MBXMCAcceleration::gpuWaterPairTensorReuse,
      &MBXMCAcceleration::gpuWaterPermanentPairReuse,
      &MBXMCAcceleration::waterOneBodyDA,
      &MBXMCAcceleration::waterCBMCSharedNeighbors,
      &MBXMCAcceleration::gpuInductionBlockCache,
      &MBXMCAcceleration::gpuWaterElectrostaticNeighborList,
      &MBXMCAcceleration::gpuOptimizedPMEInterpolation,
      &MBXMCAcceleration::gpuWaterPMEFirst,
      &MBXMCAcceleration::gpuWaterPolarizableSitesOnly,
      &MBXMCAcceleration::gpuWaterPCGFusion,
      &MBXMCAcceleration::gpuWaterIncrementalField,
  };
  for (auto flag : flags) original.mbx.acceleration.*flag = true;
  System restored;
  roundTrip(original, restored, "mbx_schedules");
  for (auto flag : flags) EXPECT_TRUE(restored.mbx.acceleration.*flag);

  // (the system has one version after RASPA 3.1.0, and the schedules are part of it)
  EXPECT_EQ(original.versionNumber, 3uz);
  EXPECT_EQ(restored.versionNumber, 3uz);
}

// The energies have one version after RASPA 3.1.0, with every term that was added since at the end; a file of the
// release is the same without those terms. (The writer used to choose the number by which of the terms were not
// zero, 1 to 4, and the reader took each number of the development for a layout.)
TEST(BINARY_RESTART_ROUND_TRIP, the_energies_have_the_version_of_the_release_and_one_more)
{
  const auto bytesOf = [](const auto& object)
  {
    TemporaryFile file("energies_written.bin", "");
    {
      std::ofstream stream(file.path(), std::ios::binary);
      Archive<std::ofstream> archive(stream);
      archive << object;
    }
    std::ifstream stream(file.path(), std::ios::binary);
    return std::string(std::istreambuf_iterator<char>(stream), {});
  };
  // reads the bytes, which must be used up to the last one; false where the reader refuses them
  const auto readInto = [](const std::string& bytes, auto& object)
  {
    TemporaryFile file("energies_read.bin", "");
    {
      std::ofstream stream(file.path(), std::ios::binary);
      stream.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
    }
    std::ifstream stream(file.path(), std::ios::binary);
    Archive<std::ifstream> archive(stream);
    try
    {
      archive >> object;
    }
    catch (const std::runtime_error&)
    {
      return false;
    }
    EXPECT_TRUE(stream.good());
    EXPECT_EQ(stream.peek(), std::char_traits<char>::eof());
    return true;
  };
  const auto withVersion = [](std::string bytes, std::uint64_t version)
  {
    std::memcpy(bytes.data(), &version, sizeof(version));
    return bytes;
  };

  {
    RunningEnergy original{};
    original.moleculeMoleculeVDW = -12.5;
    original.cmap = 0.75;
    original.mbxEnergy = 1.5;
    original.frameworkInternal = 2.5;
    original.phastMBD = 3.5;
    ASSERT_EQ(original.versionNumber, 2u);
    const std::string bytes = bytesOf(original);
    std::uint64_t written{};
    std::memcpy(&written, bytes.data(), sizeof(written));
    EXPECT_EQ(written, 2u);
    // (also with nothing in the terms that were added: the number is that of the build, not of the values)
    std::memcpy(&written, bytesOf(RunningEnergy{}).data(), sizeof(written));
    EXPECT_EQ(written, 2u);

    RunningEnergy restored{};
    ASSERT_TRUE(readInto(bytes, restored));
    EXPECT_DOUBLE_EQ(restored.moleculeMoleculeVDW, -12.5);
    EXPECT_DOUBLE_EQ(restored.mbxEnergy, 1.5);
    EXPECT_DOUBLE_EQ(restored.frameworkInternal, 2.5);
    EXPECT_DOUBLE_EQ(restored.phastMBD, 3.5);

    // RASPA 3.1.0: the same without the three terms at the end
    const std::string released = withVersion(bytes.substr(0, bytes.size() - 3 * sizeof(double)), 1);
    ASSERT_TRUE(readInto(released, restored));
    EXPECT_DOUBLE_EQ(restored.moleculeMoleculeVDW, -12.5);
    EXPECT_DOUBLE_EQ(restored.cmap, 0.75);
    EXPECT_DOUBLE_EQ(restored.mbxEnergy, 0.0);
    EXPECT_DOUBLE_EQ(restored.frameworkInternal, 0.0);
    EXPECT_DOUBLE_EQ(restored.phastMBD, 0.0);

    for (const std::uint64_t version : {3u, 4u}) EXPECT_FALSE(readInto(withVersion(bytes, version), restored));
  }
  {
    EnergyStatus original(1, 1, 2);
    original.polarizationEnergy = EnergyDuDlambda(-4.0, 0.25);
    original.mbxEnergy = EnergyDuDlambda(1.5, 0.5);
    original.phastMBD = EnergyDuDlambda(3.5, 0.0);
    ASSERT_EQ(original.versionNumber, 2u);
    const std::string bytes = bytesOf(original);
    std::uint64_t written{};
    std::memcpy(&written, bytes.data(), sizeof(written));
    EXPECT_EQ(written, 2u);
    std::memcpy(&written, bytesOf(EnergyStatus(1, 1, 2)).data(), sizeof(written));
    EXPECT_EQ(written, 2u);

    EnergyStatus restored{};
    ASSERT_TRUE(readInto(bytes, restored));
    EXPECT_DOUBLE_EQ(restored.polarizationEnergy.energy, -4.0);
    EXPECT_DOUBLE_EQ(restored.mbxEnergy.energy, 1.5);
    EXPECT_DOUBLE_EQ(restored.mbxEnergy.dUdlambda, 0.5);
    EXPECT_DOUBLE_EQ(restored.phastMBD.energy, 3.5);

    const std::size_t term = bytesOf(EnergyDuDlambda(0.0, 0.0)).size();
    const std::string released = withVersion(bytes.substr(0, bytes.size() - 2 * term), 1);
    ASSERT_TRUE(readInto(released, restored));
    EXPECT_DOUBLE_EQ(restored.polarizationEnergy.energy, -4.0);
    EXPECT_DOUBLE_EQ(restored.mbxEnergy.energy, 0.0);
    EXPECT_DOUBLE_EQ(restored.phastMBD.energy, 0.0);

    EXPECT_FALSE(readInto(withVersion(bytes, 3), restored));
  }
}

TEST(BINARY_RESTART_ROUND_TRIP, co2_spline_reuse_follows_the_restart_device)
{
  System input{};
  System checkpoint{};
  input.mbx.settings = checkpoint.mbx.settings = "{}";
  checkpoint.mbx.useGPUPME = true;
  checkpoint.mbx.acceleration.gpuCO2SplineReuse = true;
  const auto resume = [&] { MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1)); };

  resume();
  EXPECT_TRUE(checkpoint.mbx.useGPUPME);
  EXPECT_TRUE(checkpoint.mbx.acceleration.gpuCO2SplineReuse);

  input.mbx.acceleration.requested["MBXUseGPUPME"] = false;
  resume();
  EXPECT_FALSE(checkpoint.mbx.useGPUPME);
  EXPECT_FALSE(checkpoint.mbx.acceleration.gpuCO2SplineReuse);

  input.mbx.acceleration.requested["MBXGPUCO2SplineReuse"] = true;
  input.mbx.acceleration.gpuCO2SplineReuse = true;
  EXPECT_THROW(resume(), std::runtime_error);
}

// A continuation that does not name the device stays on the device of the checkpoint where an option of the device
// was active. The batched convergence checks stand on their own (the native CG of co2cm590 in a framework, rigid
// bulk water) and were not in the list: a checkpoint with only that option was continued on the CPU.
TEST(BINARY_RESTART_ROUND_TRIP, batched_convergence_checks_keep_the_continuation_on_the_device)
{
  System input{};
  System checkpoint{};
  input.mbx.settings = checkpoint.mbx.settings = "{}";
  checkpoint.mbx.useGPUPME = true;
  checkpoint.mbx.acceleration.gpuInductionBatchedChecks = true;
  MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1));
  EXPECT_TRUE(checkpoint.mbx.useGPUPME);

  // without an option of the device the continuation follows the input, which names none
  System plain{};
  plain.mbx.settings = "{}";
  plain.mbx.useGPUPME = true;
  MBXRestart(std::span(&input, 1), true).apply(std::span(&plain, 1));
  EXPECT_FALSE(plain.mbx.useGPUPME);
}

// A run that stays on the device keeps the electrostatics it had there. A checkpoint of the dedicated kernels went on
// with the generic ones where the plan of the input chose those, with other remembered energies and without a word.
TEST(BINARY_RESTART_ROUND_TRIP, a_continuation_on_the_device_keeps_its_electrostatics)
{
  const auto resumed = [](bool stored, bool planned, std::optional<bool> device)
  {
    System input{};
    System checkpoint{};
    input.mbx.settings = checkpoint.mbx.settings = "{}";
    checkpoint.mbx.useGPUPME = true;
    // (an option of the device, for which a continuation that does not name the device stays on it)
    checkpoint.mbx.acceleration.gpuInductionBatchedChecks = true;
    checkpoint.mbx.acceleration.genericElectrostatics = stored;
    input.mbx.acceleration.genericElectrostatics = planned;
    if (device) input.mbx.acceleration.requested["MBXUseGPUPME"] = input.mbx.useGPUPME = *device;
    MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1));
    return checkpoint;
  };
  for (const bool stored : {false, true})
  {
    for (const bool planned : {false, true})
    {
      SCOPED_TRACE(std::format("stored {}, planned {}", stored, planned));
      const System kept = resumed(stored, planned, std::nullopt);
      ASSERT_TRUE(kept.mbx.useGPUPME);
      EXPECT_EQ(kept.mbx.acceleration.genericElectrostatics, stored);
      // it is said where the plan of the input is not followed
      EXPECT_EQ(std::ranges::any_of(kept.mbx.acceleration.planNotes, [](const std::string& note)
                                    { return note.contains("dedicated CUDA electrostatics"); }),
                planned && !stored);
    }
  }
  // Taken to the CPU by its input there are no kernels to keep, and the plan of the input decides.
  EXPECT_TRUE(resumed(false, true, false).mbx.acceleration.genericElectrostatics);
}

// What is not in a restart file starts from its default, also in a system that was in use: the requests of the old
// input, the statistics of the old run and its choices for the minimization were left as they were.
TEST(BINARY_RESTART_ROUND_TRIP, a_system_that_is_read_keeps_nothing_of_the_mbx_run_before)
{
  const std::filesystem::path path = std::filesystem::temp_directory_path() / "raspa3_mbx_state.bin";
  // (without settings: a file with them can be read only where MBX is there)
  System written{};
  written.mbx.frameworkPermanentEnergy = -12.5;
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    written.writeMBXArchive(archive);
  }
  for (const bool inArchive : {true, false})
  {
    SCOPED_TRACE(inArchive);
    System read{};
    read.mbx.settings = "{\"old\": 1}";
    read.mbx.frameworkPermanentEnergy = 3.0;
    read.mbx.acceleration.requested["MBXUseGPUPME"] = true;
    read.mbx.minimizationLBFGS = read.mbx.numericalShear = read.mbx.minimizationGPUWater = true;
    read.mbx.mutualInductionInput = read.mbx.delayedAcceptanceInput = false;
    read.mbx.lastFlexiblePressureBackend = "old";
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    read.readMBXArchive(archive, inArchive, false);
    EXPECT_EQ(read.mbx.frameworkPermanentEnergy, inArchive ? -12.5 : 0.0);
    EXPECT_TRUE(read.mbx.settings.empty());
    EXPECT_TRUE(read.mbx.acceleration.requested.empty());
    EXPECT_FALSE(read.mbx.minimizationLBFGS || read.mbx.numericalShear || read.mbx.minimizationGPUWater);
    EXPECT_FALSE(read.mbx.mutualInductionInput.has_value());
    EXPECT_FALSE(read.mbx.delayedAcceptanceInput.has_value());
    EXPECT_TRUE(read.mbx.lastFlexiblePressureBackend.empty());
    EXPECT_TRUE(read.mbx.mutualInduction);
    EXPECT_TRUE(read.mbx.delayedAcceptance);
  }
  std::filesystem::remove(path);
}

// Resident guests of the GPU CBMC need the trial energies on the device. The input checks that where it names both;
// a continuation that leaves the trial energies to the checkpoint is checked once they are known.
TEST(BINARY_RESTART_ROUND_TRIP, resident_gpu_cbmc_guests_of_a_continuation_need_the_trial_energies)
{
  System input{};
  System checkpoint{};
  input.mbx.settings = checkpoint.mbx.settings = "{}";
  input.forceField.mbxCBMC.gpuResidentGuests = true;
  EXPECT_THROW(MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1)), std::runtime_error);
}

// 'MBXUseGPUPME' false in the input of a continuation takes the run to the CPU. What the restart had the device do goes
// with it: the options that need the device ended the continuation, one after the other.
TEST(BINARY_RESTART_ROUND_TRIP, a_cpu_continuation_drops_the_device_options_of_the_restart)
{
  constexpr bool MBXMCAcceleration::* deviceOptions[] = {
      &MBXMCAcceleration::gpuAcceptedDimerCache,         &MBXMCAcceleration::gpuLocalRealDispersion,
      &MBXMCAcceleration::gpuReciprocalDispersion,       &MBXMCAcceleration::gpuCO2Trimers,
      &MBXMCAcceleration::gpuInductionDeviceConvergence, &MBXMCAcceleration::gpuInductionStreamOverlap,
      &MBXMCAcceleration::gpuInductionWarmStart,         &MBXMCAcceleration::gpuWaterDampingTable,
      &MBXMCAcceleration::gpuPrelayoutInfluence,         &MBXMCAcceleration::gpuInductionBlockCache,
      &MBXMCAcceleration::gpuWaterPairTensorReuse,       &MBXMCAcceleration::gpuCO2PairTensorReuse,
      &MBXMCAcceleration::gpuFrameworkPairDifference,    &MBXMCAcceleration::gpuCBMCReusePacking,
      &MBXMCAcceleration::gpuPackedTermResults,          &MBXMCAcceleration::gpuInductionGraph,
      &MBXMCAcceleration::dimerSkipHostPairRecords,
  };
  System input{};
  System checkpoint{};
  input.mbx.settings = checkpoint.mbx.settings = "{}";
  checkpoint.mbx.useGPUPME = true;
  for (const auto option : deviceOptions) checkpoint.mbx.acceleration.*option = true;
  checkpoint.mbx.acceleration.localMonomerEnergy = true;
  input.mbx.acceleration.requested["MBXUseGPUPME"] = false;
  const auto resume = [&] { MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1)); };

  ASSERT_NO_THROW(resume());
  EXPECT_FALSE(checkpoint.mbx.useGPUPME);
  for (std::size_t i = 0; i != std::size(deviceOptions); ++i)
    EXPECT_FALSE(checkpoint.mbx.acceleration.*deviceOptions[i]) << i;
  // what the CPU does as well stays
  EXPECT_TRUE(checkpoint.mbx.acceleration.localMonomerEnergy);

  // asked for by the input of the continuation, a device option is refused as in the input of a new run
  input.mbx.acceleration.requested["MBXGPUAcceptedDimerCache"] = true;
  input.mbx.acceleration.gpuAcceptedDimerCache = true;
  EXPECT_THROW(resume(), std::runtime_error);
}

// Whether the trials of CBMC are scored on the device is archived by itself. It was not written, and a continuation
// that does not name it took it from the buffered transfers, which need it: a run with the scoring and without the
// buffered transfers was continued without the scoring, and on the CPU where no other option held it on the device.
TEST(BINARY_RESTART_ROUND_TRIP, gpu_cbmc_trial_energies_are_archived_and_kept_by_a_continuation)
{
  const std::filesystem::path path = std::filesystem::temp_directory_path() / "raspa3_mbx_trial_energies.bin";
  System written{};
  written.forceField.mbxCBMC.gpuTrialEnergies = true;
  {
    std::ofstream stream(path, std::ios::binary);
    Archive<std::ofstream> archive(stream);
    written.writeMBXArchive(archive);
  }
  System read{};
  {
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    read.readMBXArchive(archive, true, false);
  }
  EXPECT_TRUE(read.forceField.mbxCBMC.gpuTrialEnergies);
  EXPECT_FALSE(read.forceField.mbxCBMC.gpuBufferedTransfers);
  {
    // a file without the MBX state: off, also in a system that had it on
    std::ifstream stream(path, std::ios::binary);
    Archive<std::ifstream> archive(stream);
    read.readMBXArchive(archive, false, false);
  }
  EXPECT_FALSE(read.forceField.mbxCBMC.gpuTrialEnergies);
  std::filesystem::remove(path);

  System input{};
  System checkpoint{};
  input.mbx.settings = checkpoint.mbx.settings = "{}";
  checkpoint.mbx.useGPUPME = true;
  checkpoint.forceField.mbxCBMC.gpuTrialEnergies = true;
  MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1));
  EXPECT_TRUE(checkpoint.mbx.useGPUPME);
  EXPECT_TRUE(checkpoint.forceField.mbxCBMC.gpuTrialEnergies);
  EXPECT_FALSE(checkpoint.forceField.mbxCBMC.gpuBufferedTransfers);

  // taken to the CPU by the input, the scoring on the device goes with it
  input.mbx.acceleration.requested["MBXUseGPUPME"] = false;
  checkpoint.mbx.useGPUPME = true;
  checkpoint.forceField.mbxCBMC.gpuTrialEnergies = true;
  MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1));
  EXPECT_FALSE(checkpoint.mbx.useGPUPME);
  EXPECT_FALSE(checkpoint.forceField.mbxCBMC.gpuTrialEnergies);
}

// The pressure virial of rigid water on the device needs the device, as the virial of flexible water on rigid water
// does: a continuation that the input takes to the CPU is refused. The option named for rigid water was not asked,
// and the continuation was left with the virial of the device and no device.
TEST(BINARY_RESTART_ROUND_TRIP, the_rigid_water_pressure_virial_of_the_device_needs_the_device)
{
  const auto resume = [](bool MBXState::* option, bool takenToTheCPU)
  {
    System input{};
    System checkpoint{};
    input.mbx.settings = checkpoint.mbx.settings = "{}";
    checkpoint.mbx.useGPUPME = true;
    checkpoint.mbx.flexibleWater = false;
    checkpoint.mbx.*option = true;
    if (takenToTheCPU) input.mbx.acceleration.requested["MBXUseGPUPME"] = false;
    MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1));
    return checkpoint.mbx.useGPUPME;
  };
  for (const auto option : {&MBXState::gpuRigidWaterPressureVirial, &MBXState::gpuFlexibleWaterPressureVirial})
  {
    // not named by the input: the continuation stays on the device
    EXPECT_TRUE(resume(option, false));
    EXPECT_THROW(resume(option, true), std::runtime_error);
  }
}

// The classical reference of the blocks needs blocks, and the length of a block is the option of the input or,
// without it, RASPA_MBX_CBMC_BLOCK. The continuation asked the option alone: a run with its blocks set through the
// environment could not be continued from its own checkpoint.
TEST(BINARY_RESTART_ROUND_TRIP, the_block_reference_of_a_continuation_takes_the_block_length_of_the_environment)
{
  const char* variable = "RASPA_MBX_CBMC_BLOCK";
  const char* before = std::getenv(variable);
  const std::optional<std::string> saved = before ? std::optional<std::string>(before) : std::nullopt;
  const auto resume = []
  {
    System input{};
    System checkpoint{};
    input.mbx.settings = checkpoint.mbx.settings = "{}";
    checkpoint.mbx.blockClassicalReference = true;
    MBXRestart(std::span(&input, 1), true).apply(std::span(&checkpoint, 1));
  };
  unsetenv(variable);
  EXPECT_THROW(resume(), std::runtime_error);
  setenv(variable, "8", 1);
  EXPECT_NO_THROW(resume());
  setenv(variable, "0", 1);
  EXPECT_THROW(resume(), std::runtime_error);
  if (saved)
    setenv(variable, saved->c_str(), 1);
  else
    unsetenv(variable);
}

TEST(BondDipoles, RestartRejectsInvalidDefinitionsAndEndpointMaps)
{
  const auto ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  auto guest = Component::makeCO2(ff, 0, true);
  auto restored = guest;
  guest.bondDipoles = {{0, guest.definedAtoms.size(), 0.2}};
  EXPECT_THROW(roundTrip(guest, restored, "guest_index"), std::runtime_error);
  guest.bondDipoles = {{0, 1, 1.e300}};
  EXPECT_THROW(roundTrip(guest, restored, "guest_magnitude"), std::runtime_error);

  auto host = Framework::makeFAU(ff, int3(1, 1, 1));
  Framework copy;
  host.setBondDipoles({{0, 1, 0.2}});
  host.dipoleAtomMap.resize(host.atoms.size());
  std::iota(host.dipoleAtomMap.begin(), host.dipoleAtomMap.end(), 0uz);
  host.dipoleAtomMap.front() = host.atoms.size();
  EXPECT_THROW(roundTrip(host, copy, "host_index"), std::runtime_error);
  host.dipoleAtomMap.front() = 1;
  EXPECT_THROW(roundTrip(host, copy, "host_alias"), std::runtime_error);
}

static void checkPolarizedMCRestart(bool mutual)
{
  auto ff = ForceField::makeZeoliteForceField(10.0, true, false, true);
  ff.computePolarization = ff.useEwaldGuestPolarization = true;
  ff.omitInterPolarization = false;
  if (mutual)
  {
    ff.settings.polarization.model = ForceFieldSettings::Polarization::Model::Mutual;
    ff.settings.polarization.thole = 0.39;
  }
  for (auto& type : ff.pseudoAtoms) type.polarizability = 0.8;
  auto guest = Component::makeCO2(ff, 0, true);
  guest.bondDipoles = {{0, 1, 0.2}, {1, 2, -0.1}};
  System box(ff, SimulationBox(26.0, 28.0, 30.0), false, 300.0, 1e4, 1.0, {}, {guest}, {}, {25}, 5);
  MonteCarlo run({0, 0, 0, 0, 1000, 10000, 5000, 5000}, {box}, 42uz, 5, false);
  auto& original = run.systems.front();
  original.runningEnergies = original.computeTotalEnergies();
  const auto step = [](MonteCarlo& driver, std::size_t i)
  {
    auto& s = driver.systems.front();
    auto change = MC_Moves::randomTranslationMove(driver.random, s, 0, i % 25);
    if (change) s.runningEnergies += *change;
    return change.has_value();
  };
  for (std::size_t i = 0; i < 80; ++i) step(run, i);
  MonteCarlo restarted;
  roundTrip(run, restarted, mutual ? "mutual_dipoles" : "polarized_dipoles");
  ASSERT_EQ(restarted.systems.size(), 1uz);
  auto& restored = restarted.systems.front();
  ASSERT_TRUE(restored.forceField.useEwaldGuestPolarization);
  ASSERT_EQ(restored.forceField.mutualPolarization(), mutual);
  ASSERT_EQ(restored.components.front().bondDipoles.size(), 2uz);
  ASSERT_EQ(restored.electricField, original.electricField);
  ASSERT_EQ(restored.storedEik, original.storedEik);
  std::size_t accepted = 0;
  for (std::size_t i = 80; i < 336; ++i)
  {
    const bool moved = step(run, i);
    ASSERT_EQ(step(restarted, i), moved) << i;
    accepted += moved;
  }
  EXPECT_GT(accepted, 0uz);
  EXPECT_LT(accepted, 256uz);
  EXPECT_EQ(restored.storedEik, original.storedEik);
  // Restart rebuilds the cell list. Its real-space sums can visit neighbors in a different order.
  ASSERT_EQ(restored.electricField.size(), original.electricField.size());
  for (std::size_t i = 0; i < restored.electricField.size(); ++i)
    EXPECT_NEAR((restored.electricField[i] - original.electricField[i]).length(), 0.0, 1.e-10) << i;
  const auto running = restored.runningEnergies;
  const auto full = restored.computeTotalEnergies();
  EXPECT_NEAR(running.polarization, full.polarization, 1.e-8);
  EXPECT_NEAR(running.potentialEnergy(), full.potentialEnergy(), 1.e-7);
}

TEST(BondDipoles, PolarizedMCRestartContinuesSameTrajectory)
{
  checkPolarizedMCRestart(false);
}

TEST(MutualPolarization, MCRestartContinuesSameTrajectory)
{
  checkPolarizedMCRestart(true);
}

TEST(BINARY_RESTART_ROUND_TRIP, framework_keeps_its_unit_cell_data)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework original = Framework::makeFAU(forceField, int3(1, 1, 1));
  ASSERT_GT(original.unitCellMass, 0.0);
  Framework restored;
  roundTrip(original, restored, "framework");
  EXPECT_DOUBLE_EQ(restored.unitCellMass, original.unitCellMass);
  EXPECT_EQ(restored.fractionalUnitCellAtoms.size(), original.fractionalUnitCellAtoms.size());
  EXPECT_EQ(restored.uniqueAtomTypes, original.uniqueAtomTypes);
}

TEST(BINARY_RESTART_ROUND_TRIP, force_field_keeps_its_mixing_rule_and_pseudo_atoms_their_source)
{
  ForceField original = ForceField::makeZeoliteForceField(12.0, true, false, true);
  original.mixingRule = ForceField::MixingRule::Jorgensen;
  original.pseudoAtoms.front().source = "a reference";
  ForceField restored;
  roundTrip(original, restored, "force_field");
  EXPECT_EQ(restored.mixingRule, ForceField::MixingRule::Jorgensen);
  EXPECT_EQ(restored.pseudoAtoms.front().source, "a reference");
  EXPECT_TRUE(restored.pseudoAtoms.front() == original.pseudoAtoms.front());

  // equality compares the polarizability and the oxidation state as well
  PseudoAtom other = original.pseudoAtoms.front();
  other.polarizability += 1.0;
  EXPECT_FALSE(other == original.pseudoAtoms.front());
}

TEST(BINARY_RESTART_ROUND_TRIP, movie_and_lammps_writers_keep_their_bookkeeping)
{
  SampleMovie movie(3, 25, true, std::string("run-a"));
  movie.modelNumber = 17;
  SampleMovie restoredMovie;
  roundTrip(movie, restoredMovie, "movie");
  EXPECT_EQ(restoredMovie.sampleEvery, 25uz);
  EXPECT_TRUE(restoredMovie.restrictToBox);
  EXPECT_EQ(restoredMovie.tag, std::optional<std::string>("run-a"));
  EXPECT_EQ(restoredMovie.modelNumber, 17);

  WriteLammpsData lammps(4, 50);
  lammps.modelNumber = 9;
  WriteLammpsData restoredLammps;
  roundTrip(lammps, restoredLammps, "lammps");
  EXPECT_EQ(restoredLammps.sampleEvery, 50uz);
  EXPECT_EQ(restoredLammps.systemId, 4uz);
  EXPECT_EQ(restoredLammps.modelNumber, 9);
}

TEST(BINARY_RESTART_ROUND_TRIP, system_rebuilds_its_conformation_reservoirs)
{
  const ForceField forceField({{"CH2_c", false, 14.02658, 0.0, 0.0, 6, false}}, {{52.5, 3.91}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, true, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::ReinsertionCBMC, 1.0);
  TemporaryFile file("cyclohexane.json", molecule_fixtures::kCyclohexaneJson);
  const Component cyclohexane(Component::Type::Adsorbate, 0, forceField, "cyclohexane", file.stemPath().string(), 5, 21,
                              probabilities, std::nullopt, false);
  const System original(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {cyclohexane}, {}, {2},
                        5);
  const std::vector<std::vector<Atom>>& reservoir = original.components[0].conformationReservoir;
  ASSERT_FALSE(reservoir.empty());

  System restored;
  roundTrip(original, restored, "system");
  const std::vector<std::vector<Atom>>& restoredReservoir = restored.components[0].conformationReservoir;
  ASSERT_EQ(restoredReservoir.size(), reservoir.size());
  for (std::size_t atom = 0; atom < reservoir.front().size(); ++atom)
  {
    EXPECT_EQ(restoredReservoir.front()[atom].position, reservoir.front()[atom].position) << "atom " << atom;
  }
}

// The options a flexible framework regenerates its van der Waals pair list and intramolecular topology from: they
// were not stored, so a restart regenerated the pair list with the default exclusions and 1-4 scalings.
TEST(BINARY_RESTART_ROUND_TRIP, framework_keeps_its_intramolecular_generation_options)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Framework original = Framework::makeFAU(forceField, int3(1, 1, 1));
  original.excludeIntra12Interactions = false;
  original.excludeIntra13Interactions = false;
  original.excludeIntraBondInteractions = true;
  original.excludeIntraBendInteractions = true;
  original.intra14VanDerWaalsScaling = 0.5;
  original.intra14ChargeChargeScaling = 0.8333;
  original.frameworkDefinitionName = "fau_flexible";
  original.bondDefinitions = {FrameworkPotentialDefinition<2>{{0, 1}, "HARMONIC", {1000.0, 1.6}}};
  original.bendDefinitions = {FrameworkPotentialDefinition<3>{{1, 0, 1}, "HARMONIC", {500.0, 109.5}}};
  original.torsionDefinitions = {FrameworkPotentialDefinition<4>{{1, 0, 1, 0}, "SIX_TERM_DIHEDRAL", {1.0, 2.0}}};
  original.improperTorsionDefinitions = {};

  Framework restored;
  roundTrip(original, restored, "framework_generation_options");
  EXPECT_FALSE(restored.excludeIntra12Interactions);
  EXPECT_FALSE(restored.excludeIntra13Interactions);
  EXPECT_TRUE(restored.excludeIntraBondInteractions);
  EXPECT_TRUE(restored.excludeIntraBendInteractions);
  EXPECT_EQ(restored.intra14VanDerWaalsScaling, 0.5);
  EXPECT_EQ(restored.intra14ChargeChargeScaling, 0.8333);
  EXPECT_EQ(restored.frameworkDefinitionName, "fau_flexible");
  ASSERT_EQ(restored.bondDefinitions.size(), 1uz);
  EXPECT_EQ(restored.bondDefinitions[0].atomTypes, (std::array<std::size_t, 2>{0, 1}));
  EXPECT_EQ(restored.bondDefinitions[0].potentialType, "HARMONIC");
  EXPECT_EQ(restored.bondDefinitions[0].parameters, (std::vector<double>{1000.0, 1.6}));
  ASSERT_EQ(restored.bendDefinitions.size(), 1uz);
  EXPECT_EQ(restored.bendDefinitions[0].atomTypes, (std::array<std::size_t, 3>{1, 0, 1}));
  ASSERT_EQ(restored.torsionDefinitions.size(), 1uz);
  EXPECT_EQ(restored.torsionDefinitions[0].parameters, (std::vector<double>{1.0, 2.0}));
  EXPECT_TRUE(restored.improperTorsionDefinitions.empty());
}

// The JSON output of a run: its header (version, seed, initial conditions) is written by setup(), which a resumed run
// skips, so the final output of a restarted MonteCarlo or MolecularDynamics run had lost it.
TEST(BINARY_RESTART_ROUND_TRIP, drivers_keep_the_header_of_their_json_output)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Component methane = Component::makeMethane(forceField, 0);
  const std::vector<System> systems{
      System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e4, 1.0, {}, {methane}, {}, {2}, 5)};

  MonteCarlo mc({0, 0, 0, 0, 1000, 10000, 5000, 5000}, systems, 42uz, 5, false);
  mc.outputJsons[0]["version"] = "3.1.0";
  mc.outputJsons[0]["seed"] = 42;
  MonteCarlo restoredMC;
  roundTrip(mc, restoredMC, "mc_json");
  ASSERT_EQ(restoredMC.outputJsons.size(), 1uz);
  EXPECT_EQ(restoredMC.outputJsons[0]["version"], "3.1.0");
  EXPECT_EQ(restoredMC.outputJsons[0]["seed"], 42);

  MolecularDynamics md({0, 0, 0, 0, 1000, 10000, 5000, 5000}, systems, 42uz, 5, false);
  md.outputJsons[0]["initialization"]["units"] = "K";
  MolecularDynamics restoredMD;
  roundTrip(md, restoredMD, "md_json");
  ASSERT_EQ(restoredMD.outputJsons.size(), 1uz);
  EXPECT_EQ(restoredMD.outputJsons[0]["initialization"]["units"], "K");
}

// The state-point fields a parallel-tempering refresh reads (an imposed chemical potential, the partition-function
// species and its source, and whether the fugacity coefficient was given) are part of the component restart.
TEST(BINARY_RESTART_ROUND_TRIP, component_keeps_its_state_point_fields)
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  Component original = Component::makeMethane(forceField, 0);
  original.chemicalPotential = -1234.5;
  original.lnPartitionFunctionSpecies = "CH4";
  original.lnPartitionFunctionFromJANAF = true;
  original.fugacityCoefficientGiven = true;
  Component restored;
  roundTrip(original, restored, "component");
  EXPECT_EQ(restored.chemicalPotential, std::optional<double>(-1234.5));
  EXPECT_EQ(restored.lnPartitionFunctionSpecies, std::optional<std::string>("CH4"));
  EXPECT_TRUE(restored.lnPartitionFunctionFromJANAF);
  EXPECT_TRUE(restored.fugacityCoefficientGiven);
}

// The lambda bin of a joint (N, lambda) transition matrix is restored with it; it came back as bin 0, and the restored
// matrix was not equal to the one written.
TEST(BINARY_RESTART_ROUND_TRIP, transition_matrix_keeps_its_lambda_bin)
{
  TransitionMatrix original;
  original.numberOfLambdaBins = 5;
  original.currentLambdaBin = 3;
  TransitionMatrix restored;
  roundTrip(original, restored, "transition_matrix");
  EXPECT_EQ(restored.currentLambdaBin, 3uz);
  EXPECT_TRUE(restored == original);
}

// The partial molar properties keep whether the volume fluctuates: archived as a plain block average, a restart of
// an isobaric run reported its partial molar energy at constant volume and its partial molar volume as undefined.
TEST(BINARY_RESTART_ROUND_TRIP, partial_molar_properties_keep_their_variable_volume)
{
  PropertyPartialMolarProperties original(5, 2);
  original.variableVolume = true;
  original.addSample(0, PartialMolarPropertiesTerms({0, 1}, {3, 4}, -120.0, 8000.0), 1.0);

  PropertyPartialMolarProperties restored;
  roundTrip(original, restored, "partial_molar_properties");
  EXPECT_TRUE(restored.variableVolume);
  EXPECT_TRUE(restored == original);
}
