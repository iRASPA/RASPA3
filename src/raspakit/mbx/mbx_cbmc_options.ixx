module;

export module mbx_cbmc_options;

import std;

/// How the CBMC trials of an MBX system are evaluated. ForceField holds these options, because the growth sees the
/// force field and not the system. They are execution policies from the current input, also when a run continues from
/// a binary restart.
export struct MBXCBMCOptions
{
  std::optional<bool> parallelCO2;
  bool gpuTrialEnergies{false};
  bool gpuResidentGuests{false};
  bool gpuBufferedTransfers{false};
  bool gpuFrameworkPairDifference{false};
  bool gpuReusePacking{false};
  bool gpuTrialGeometry{false};
  bool gpuInlineRotations{false};
  bool profile{false};
};
