module;

export module mbx_restart;

import std;

import mbx_block_clock;
import system;
import mbx_state;

/**
 * \brief The MBX options of the input of a run that continues from a binary restart.
 *
 * The drivers take over the systems of the input, and reading the restart replaces them. This keeps the MBX options
 * of the input, and merges them with those of the restart: an option that the input names is used, the others stay
 * as they were, and an option that would change the energy function of the run is refused.
 */
export class MBXRestart
{
 public:
  /// 'inputSystems' are the systems of the input, before a driver takes them.
  MBXRestart(std::span<const System> inputSystems, bool monteCarlo, bool singleBoxTMMC = false);

  /// Merge the options of the input into the systems of the restart.
  void apply(std::span<System> systems) const;

  /// The same for a Monte Carlo run, which can have an induction block pending in the restart.
  void apply(std::span<System> systems, MBXGrandBlockClock& clock, std::optional<bool> blockWasteRecycling) const;

 private:
  struct InputOptions
  {
    bool usesMBX;
    std::optional<bool> cacheHost;
    std::optional<bool> reuseEnergy;
    std::optional<std::size_t> blockLength;
    std::optional<bool> reuseSites;
    std::optional<bool> blockDuringEquilibration;
    bool useGPUPME;
    bool flexibleWater;
    std::optional<bool> delayedAcceptance;
    std::optional<bool> volumeDelayedAcceptance;
    bool polarizationEnabled;
    std::optional<bool> mutualInduction;
    MBXSettingOverrides settingOverrides;
    std::optional<bool> blockGuestEwald;
    std::optional<bool> blockClassical;
    MBXMCAcceleration mc;
    std::optional<bool> parallelCO2CBMC;
    bool gpuCBMCTrialEnergies;
    bool gpuCBMCResidentGuests;
    bool gpuCBMCBufferedTransfers;
    std::optional<bool> minimizationCluster;
    bool minimizationGPUWaterTrimer;
    bool minimizationGPUWater;
    unsigned minimizationWaterTerms;
    bool minimizationLBFGS;
  };

  void merge(System& system, const InputOptions& options, std::size_t numberOfSystems) const;

  std::vector<InputOptions> inputs{};
  bool monteCarlo{};
  bool allowDedicatedCO2MC{};
};

/// One record of what the MBX engines of the systems did (RASPA_MBX_CACHE_STATS=1), for the scripts that count the
/// evaluations.
export void reportMBXStatistics(std::span<const System> systems);
