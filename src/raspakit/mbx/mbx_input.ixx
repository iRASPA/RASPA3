module;

export module mbx_input;

import std;

import json;
import cif_reader;
import system;
import mbx_state;

/// The JSON of the input file (its keys are compared without case).
export using MBXInputJSON = nlohmann::basic_json<nlohmann::raspa_map>;

/// What the MBX options of a system have to know about the run.
export struct MBXRunDescription
{
  bool monteCarlo{};
  bool transitionMatrix{};
  bool energyEvaluation{};
  bool minimization{};
  bool restartFromBinary{};
  std::size_t writeBinaryRestartEvery{};
  std::size_t numberOfSystems{};
};

/// The names of the MBX options of a system in simulation.json.
export std::span<const std::string_view> mbxSystemOptions();

struct MBXPlan;

/**
 * \brief The MBX options of one system in simulation.json.
 *
 * The input reader calls 'parse' before it makes the system, which takes the base class (MBXSystemOptions) in its
 * constructor, and 'configure' on the system it made. Both refuse options that do not go together. The automatic
 * acceleration settings ("MBXAcceleration") are written into the JSON of the system, as if the input had them.
 */
export class MBXSystemInput : public MBXSystemOptions
{
 public:
  void parse(MBXInputJSON& value, const MBXRunDescription& run, const std::filesystem::path& inputDirectory);
  void configure(MBXInputJSON& value, System& current, const MBXRunDescription& run, bool hasExternalField,
                 CIFReader::UseChargesFrom useChargesFrom);
  [[nodiscard]] double minimumImageCutOff() const;

  // the options of the run that are given with its system
  std::optional<bool> trackInductionFraction{};
  std::optional<bool> blockWasteRecycling{};

 private:
  std::shared_ptr<MBXPlan> plan{};
  std::filesystem::path inputDirectory{};
  bool ordinaryMC{false};
  bool mbxTMMC{false};
  std::optional<bool> isolatedMBXCluster{};
  std::optional<bool> flexibleElectrostatics{};
  std::optional<bool> requestedGPUPME{};
  bool useGPUPME{false};
  bool inheritFlexibleDevice{false};
  bool useLBFGS{false};
  bool gpuPeriodicWater{false};
  unsigned gpuWaterTerms{0};
  bool gpuMinimizationWaterTrimer{false};
  std::optional<bool> blockGuestEwald{};
  std::optional<bool> blockClassical{};
  std::optional<bool> delayedAcceptance{};
  std::optional<bool> volumeDelayedAcceptance{};
  std::optional<bool> polarization{};
  std::optional<bool> mutualInduction{};
  std::size_t effectiveBlockLength{0};
  bool hasFrameworkTopology{false};
};
