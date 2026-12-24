// Binary-count settings for the input_reader module. Keep the scalar parser unchanged.
namespace
{
using SimulationInput = nlohmann::basic_json<nlohmann::raspa_map>;
std::size_t validateJointOptions(const SimulationInput& input, const std::string& simulation)
{
  const bool grid = input.contains("JointTMMCWalkers");
  if (grid && !caseInSensStringCompare(simulation, "ParallelTMMC"))
    throw std::invalid_argument("JointTMMCWalkers requires ParallelTMMC");
  if (!grid && (input.contains("JointTMMCOverlap") || input.contains("JointTMMCMaxWorkers") ||
                input.contains("JointTMMCFugacityScales") || input.contains("JointTMMCAdaptiveWalkers") ||
                input.contains("JointTMMCReplicaExchange")))
    throw std::invalid_argument("Joint grid settings require JointTMMCWalkers");
  if (!grid && !caseInSensStringCompare(simulation, "MonteCarloTransitionMatrix") &&
      (input.contains("JointTMMCCenterBias") || input.contains("JointTMMCTrackCrossings") ||
       input.contains("JointTMMCAxisBias") || input.contains("JointTMMCStepsPerCycle")))
    throw std::invalid_argument(
        "Joint TMMC options require MonteCarloTransitionMatrix or ParallelTMMC with JointTMMCWalkers");
  for (const auto field : {"JointTMMCCenterBias", "JointTMMCTrackCrossings"})
    if (input.contains(field) && !input.at(field).is_boolean())
      throw std::invalid_argument(std::format("{} must be a boolean", field));
  if (!input.contains("JointTMMCStepsPerCycle")) return 0;
  const auto& steps = input.at("JointTMMCStepsPerCycle");
  if (!steps.is_number_unsigned() || !steps.get<std::size_t>())
    throw std::invalid_argument("JointTMMCStepsPerCycle needs a positive integer");
  return steps.get<std::size_t>();
}

std::size_t parseJointGridOptions(SimulationInput& parsed_data)
{
  const auto& count = parsed_data.at("JointTMMCWalkers");
  if (!count.is_number_unsigned() || count.get<std::size_t>() < 1 || count.get<std::size_t>() > 64)
    throw std::invalid_argument("JointTMMCWalkers must be an integer from 1 to 64");
  const auto walkers = count.get<std::size_t>();
  for (const auto key : {"ExternalTemperatures",
                         "TMMCSharedBias",
                         "TMMCSwapEvery",
                         "TMMCUpdateEvery",
                         "TMMCWangLandauTarget",
                         "BinaryRestartFileName",
                         "ComputeBET",
                         "ComputeBTE",
                         "TMMCBiasMethod",
                         "TMMCAutomaticProduction",
                         "TMMCMaximumProductionCycles",
                         "TMMCTargetRelativeLoadingError",
                         "TMMCTargetRelativeBETAreaError",
                         "TMMCLocalFugacity",
                         "TMMCLocalFugacityRefinement",
                         "TMMCCombinePathways",
                         "TMMCNumberOfWalkers",
                         "TMMCMinimumWalkersPerWindow",
                         "TMMCAdaptiveCeiling",
                         "TMMCAdaptiveWalkers",
                         "TMMCOptimizeLambda",
                         "TMMCEOSRoot",
                         "TMMCTraceFractionalMolecule",
                         "TMMCFractionalIdentityExchangeFraction",
                         "ReweightingPressureRange",
                         "ReweightingTemperatures"})
    if (parsed_data.contains(key))
      throw std::invalid_argument(std::format("Joint ParallelTMMC does not implement {}", key));
  if (parsed_data.contains("Components") && parsed_data.at("Components").is_array())
    for (const auto& component : parsed_data.at("Components"))
      if (component.is_object() && component.contains("ChemicalPotential"))
        throw std::invalid_argument("Joint ParallelTMMC does not implement ChemicalPotential");
  if (parsed_data.contains("WriteBinaryRestartEvery") && parsed_data.at("WriteBinaryRestartEvery") != 0)
    throw std::invalid_argument("Joint ParallelTMMC cannot write binary restarts. Set WriteBinaryRestartEvery to 0");
  if (parsed_data.contains("Systems"))
    for (const auto& system : parsed_data.at("Systems"))
      if (system.contains("RestartFileName") || system.contains("ExternalTemperatures"))
        throw std::invalid_argument("Joint ParallelTMMC requires fresh coordinates and a single temperature");
  // The joint coordinator reads both window counts from simulation.json. Never feed a
  // rectangular grid to the scalar automatic-window parser.
  if (parsed_data.contains("NumberOfWindows"))
  {
    const auto& shape = parsed_data.at("NumberOfWindows");
    if (!shape.is_array() || shape.size() != 2 || !shape[0].is_number_unsigned() || !shape[1].is_number_unsigned() ||
        shape[0] == 0 || shape[1] == 0)
      throw std::invalid_argument("Joint NumberOfWindows requires two positive integer counts");
    parsed_data.erase("NumberOfWindows");
  }
  if (!parsed_data.contains("JointTMMCCenterBias")) parsed_data["JointTMMCCenterBias"] = true;
  return walkers;
}

void configureJointDiagnostics(const InputReader& reader, System& system, const SimulationInput& parsed_data)
{
  if (reader.jointTMMCStepsPerCycle && (reader.restartFromBinary || reader.systems.size() != 1 || !system.tmmc.joint ||
                                        reader.writeBinaryRestartEvery != 0))
    throw std::invalid_argument(
        "JointTMMCStepsPerCycle requires a fresh joint matrix with one system and WriteBinaryRestartEvery 0");
  if (parsed_data.contains("JointTMMCCenterBias") || parsed_data.contains("JointTMMCTrackCrossings") ||
      parsed_data.contains("JointTMMCAxisBias"))
  {
    if (reader.restartFromBinary || reader.systems.size() != 1 || !system.tmmc.joint ||
        system.tmmc.joint->numberOfComponents != 2 || system.components.size() != 2 ||
        !reader.numberOfProductionCycles || reader.automaticEquilibration || reader.writeBinaryRestartEvery != 0)
      throw std::invalid_argument("Joint diagnostics require a fresh binary run and WriteBinaryRestartEvery 0");
    auto& m = *system.tmmc.joint;
    m.centerBias = parsed_data.value("JointTMMCCenterBias", false);
    m.trackCrossings = parsed_data.value("JointTMMCTrackCrossings", false);
    if (parsed_data.contains("JointTMMCAxisBias"))
    {
      const auto& options = parsed_data.at("JointTMMCAxisBias");
      if (!m.useBias || !reader.jointTMMCStepsPerCycle || !m.sampleTMMCEvery || !options.is_object() ||
          options.size() != 4 || !options.contains("HoldCycles") || !options.at("HoldCycles").is_number_unsigned())
        throw std::invalid_argument("JointTMMCAxisBias requires biased fixed-step sampling and four settings");
      const auto hold = options.at("HoldCycles").get<std::size_t>();
      if (!hold || hold >= reader.numberOfEquilibrationCycles || hold % m.sampleTMMCEvery ||
          reader.numberOfEquilibrationCycles % m.sampleTMMCEvery)
        throw std::invalid_argument(
            "HoldCycles must leave nonempty adaptive and fixed stages aligned with SampleTMMCEvery");
      m.learningRounds = (reader.numberOfEquilibrationCycles - hold) / m.sampleTMMCEvery;
      m.frozenRounds = hold / m.sampleTMMCEvery;
      auto readPair = [&](const char* key, std::array<double, 2>& pair)
      {
        if (!options.contains(key) || !options.at(key).is_array() || options.at(key).size() != 2)
          throw std::invalid_argument(std::format("{} needs two axis values", key));
        for (std::size_t j = 0; j < 2; ++j)
        {
          const auto& x = options.at(key).at(j);
          if (!x.is_number()) throw std::invalid_argument("Expected numeric axis parameter");
          pair[j] = x.get<double>();
          if (!(isFiniteValue(pair[j]) && pair[j] >= 1.e-8 && pair[j] <= 30.))
            throw std::invalid_argument("Axis parameters must be finite and in [1e-8, 30]");
        }
      };
      readPair("InitialGain", m.initialGain);
      readPair("FinalGain", m.finalGain);
      readPair("SlopeLimit", m.slopeLimit);
      for (std::size_t j = 0; j < 2; ++j)
        if (m.finalGain[j] > m.initialGain[j]) throw std::invalid_argument("Axis gains may not increase");
    }
  }
}
}  // namespace
