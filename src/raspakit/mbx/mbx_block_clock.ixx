module;

export module mbx_block_clock;

import std;

import archive;
import system;

// The state of the induction blocks of a grand-canonical MBX run, and its part of the binary restart.

// Restore these quantities to their pre-block values if the block proposal is rejected.
// Move statistics and timers intentionally count all inner trials, including rejected blocks.
// The caller samples histograms and thermodynamic observables at the retained configuration.
export inline auto grandBlockState(System& s)
{
  return std::tie(s.atomData, s.atomDynamics, s.atomTags, s.atomIndexOfTag, s.lowestFreeTagBound, s.moleculeData,
                  s.groupData, s.electricPotential, s.electricField, s.electricFieldNew,
                  s.numberOfMoleculesPerComponent, s.numberOfIntegerMoleculesPerComponent, s.numberOfPseudoAtoms,
                  s.totalNumberOfPseudoAtoms, s.effectiveNumberOfPseudoAtomsVDW, s.fractionalPseudoAtomCountsPerGroup,
                  s.netCharge, s.netChargeAdsorbates, s.netChargePerComponent, s.translationalDegreesOfFreedom,
                  s.rotationalDegreesOfFreedom, s.storedEik, s.trialEik, s.eik_x, s.eik_y, s.eik_z, s.eik_xy,
                  s.runningEnergies);
}

// Only the candidate's physical fields are kept between cycle boundaries. Force fields,
// statistics and timers remain in the single, public System.
export struct MBXGrandBlockClock
{
  using PhysicalState = decltype(std::apply([](const auto&... fields) { return std::make_tuple(fields...); },
                                            grandBlockState(std::declval<System&>())));
  std::optional<PhysicalState> candidate;
  std::size_t completed{}, length{}, attempted{}, insertions{}, deletions{};
  std::size_t volumeAttempts{};  ///< Full-target one-step transitions between molecular blocks.
  double oldInduction{};
  /// The direct polarization at the start of the pending block: the part of the induction its reference potential
  /// has.
  double oldDirect{};
  // Derived from a full endpoint calculation. Rebuilt on demand after a checkpoint.
  std::optional<double> retainedInduction;
  // A pending proposal must finish with the reference potential used for its first move.
  bool guestEwaldReference{};
  bool classicalReference{};
  std::optional<bool> pendingGPUPME, pendingHostField;  // Actual numerical modes of the unfinished proposal.
  double oldGap{};                    // Target minus reference at the block start, in internal energy units.
  std::optional<double> retainedGap;  // Derived again after a restart or a volume move.
  bool restoredGuestEwaldCandidate{};
  double restoredCorrection{};

  struct WasteRecycling
  {
    bool enabled{};
    std::size_t samples{};
    double meanLoading{}, meanPotentialEnergy{};

    std::vector<double> meanComponentLoadings;

    void observe(double alpha, std::span<const std::size_t> oldCounts, std::span<const std::size_t> trialCounts,
                 double oldEnergy, double trialEnergy)
    {
      if (meanComponentLoadings.empty()) meanComponentLoadings.resize(oldCounts.size());
      const double weight = 1.0 / static_cast<double>(++samples);
      double loading{};
      for (std::size_t i = 0; i < oldCounts.size(); ++i)
      {
        const double n = std::lerp(static_cast<double>(oldCounts[i]), static_cast<double>(trialCounts[i]), alpha);
        meanComponentLoadings[i] = std::lerp(meanComponentLoadings[i], n, weight);
        loading += n;
      }
      meanLoading = std::lerp(meanLoading, loading, weight);
      meanPotentialEnergy = std::lerp(meanPotentialEnergy, std::lerp(oldEnergy, trialEnergy, alpha), weight);
    }
  } wasteRecycling;

  /// Forgets the blocks of the equilibration.
  void startProduction() { *this = {.wasteRecycling = {.enabled = wasteRecycling.enabled}}; }
};

/// The share of the induction in the interaction energy, sampled at the status reports of the production.
export struct MBXInductionFraction
{
  std::optional<bool> enabled;  ///< By default, collect when MBX block correction supplies the endpoint energies.
  std::size_t samples{}, firstCycle{}, lastCycle{};
  double sumInductionKelvin{}, sumInteractionKelvin{};
  std::optional<double> percent() const
  {
    if (sumInteractionKelvin == 0.0) return std::nullopt;
    return 100.0 * (sumInductionKelvin / sumInteractionKelvin);
  }
  void startProduction() { *this = {.enabled = enabled}; }
};

/// The binary restart of the clock and the induction fraction. 'systems' are those of the run: a pending block records
/// the numerical modes (device and framework field) its first energies were taken with.
export void writeMBXBlockClock(Archive<std::ofstream>& archive, const MBXGrandBlockClock& clock,
                               const MBXInductionFraction& fraction, std::span<const System> systems);
export void readMBXBlockClock(Archive<std::ifstream>& archive, MBXGrandBlockClock& clock,
                              MBXInductionFraction& fraction, std::span<const System> systems);
