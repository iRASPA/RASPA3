module;

module mbx_block_clock;

import std;

import archive;
import system;

void writeMBXBlockClock(Archive<std::ofstream>& archive, const MBXGrandBlockClock& clock,
                        const MBXInductionFraction& fraction, std::span<const System> systems)
{
  archive << clock.completed << clock.length << clock.attempted;
  if (clock.candidate)
  {
    archive << clock.insertions << clock.deletions << clock.oldInduction << clock.oldDirect;
    archive << clock.guestEwaldReference << clock.classicalReference << clock.oldGap;
    archive << clock.pendingGPUPME.value_or(systems.front().mbx.useGPUPME)
            << clock.pendingHostField.value_or(systems.front().mbxBlockUsesHostField());
    std::apply([&](const auto&... fields) { ((archive << fields), ...); }, *clock.candidate);
  }

  archive << clock.volumeAttempts;
  archive << clock.wasteRecycling.enabled << clock.wasteRecycling.samples << clock.wasteRecycling.meanLoading
          << clock.wasteRecycling.meanPotentialEnergy << clock.wasteRecycling.meanComponentLoadings;

  archive << fraction.enabled << fraction.samples << fraction.firstCycle << fraction.lastCycle;
  archive << fraction.sumInductionKelvin << fraction.sumInteractionKelvin;
}

void readMBXBlockClock(Archive<std::ifstream>& archive, MBXGrandBlockClock& clock,
                       MBXInductionFraction& fraction, std::span<const System> systems)
{
  clock = {};
  archive >> clock.completed >> clock.length >> clock.attempted;
  if (clock.attempted)
  {
    if (clock.attempted >= clock.length) throw std::runtime_error("Invalid pending MBX block in restart");
    archive >> clock.insertions >> clock.deletions >> clock.oldInduction >> clock.oldDirect;
    archive >> clock.guestEwaldReference >> clock.classicalReference >> clock.oldGap;
    if (clock.guestEwaldReference && clock.classicalReference)
      throw std::runtime_error("Ambiguous MBX block reference in restart");
    clock.restoredGuestEwaldCandidate = clock.guestEwaldReference;
    bool gpu{}, host{};
    archive >> gpu >> host;
    clock.pendingGPUPME = gpu;
    clock.pendingHostField = host;
    clock.candidate.emplace();
    std::apply([&](auto&... fields) { ((archive >> fields), ...); }, *clock.candidate);
  }
  else if (clock.length)
    throw std::runtime_error("Invalid empty MBX block in restart");

  archive >> clock.volumeAttempts;
  archive >> clock.wasteRecycling.enabled >> clock.wasteRecycling.samples >> clock.wasteRecycling.meanLoading >>
      clock.wasteRecycling.meanPotentialEnergy >> clock.wasteRecycling.meanComponentLoadings;
  if (clock.wasteRecycling.samples &&
      (systems.size() != 1 || clock.wasteRecycling.meanComponentLoadings.size() != systems.front().components.size()))
    throw std::runtime_error("Inconsistent MBX waste-recycling component counts in checkpoint");

  archive >> fraction.enabled >> fraction.samples >> fraction.firstCycle >> fraction.lastCycle;
  archive >> fraction.sumInductionKelvin >> fraction.sumInteractionKelvin;
}
