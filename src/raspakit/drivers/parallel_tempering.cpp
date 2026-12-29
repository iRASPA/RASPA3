module;

module parallel_tempering;

import std;

import finite_value;

import stringutils;
import hardware_info;
import archive;
import simulation_schedule;
import graceful_shutdown;
import system;
import framework;
import randomnumbers;
import input_reader;
import component;
import averages;
import property_loading;
import units;
import simulationbox;
import forcefield;
import energy_status;
import running_energy;
import atom;
import double3;
import double3x3;
import property_lambda_probability_histogram;
import mc_moves;
import mc_moves_cputime;
import mc_moves_statistics;
import mc_moves_parallel_tempering_swap;
import system_preparation;
import json;
import equation_of_states;

// The analysis-property writers (RDFs, density grid, histograms, molecule properties) gate
// themselves on their own 'writeEvery'; a cycle argument of 0 forces the write (used for the
// final flush at the end of the run). The replica id keys the output filenames, so every replica
// writes its own set of files.
static void writeReplicaAnalysisOutputs(System& system, std::size_t replicaId, std::size_t cycle)
{
  if (system.propertyConventionalRadialDistributionFunction.has_value())
  {
    system.propertyConventionalRadialDistributionFunction->writeOutput(
        system.forceField, replicaId, system.simulationBox.volume, system.totalNumberOfPseudoAtoms, cycle);
  }
  if (system.propertyRadialDistributionFunction.has_value())
  {
    system.propertyRadialDistributionFunction->writeOutput(system.forceField, replicaId, system.simulationBox.volume,
                                                           system.totalNumberOfPseudoAtoms, cycle);
  }
  if (system.propertyDensityGrid.has_value())
  {
    system.propertyDensityGrid->writeOutput(replicaId, system.simulationBox, system.forceField, system.framework,
                                            system.components, cycle,
                                            system.spanOfFrameworkAtoms());
  }
  if (system.averageEnergyHistogram.has_value())
  {
    system.averageEnergyHistogram->writeOutput(replicaId, cycle);
  }
  if (system.averageNumberOfMoleculesHistogram.has_value())
  {
    system.averageNumberOfMoleculesHistogram->writeOutput(replicaId, system.components, cycle);
  }
  if (system.propertyMoleculeProperties.has_value())
  {
    system.propertyMoleculeProperties->writeOutput(replicaId, system.components, cycle);
  }
  if (system.propertyEndToEndACF.has_value())
  {
    system.propertyEndToEndACF->writeOutput(replicaId, system.components, cycle);
  }
  if (system.propertyMoleculeShape.has_value())
  {
    system.propertyMoleculeShape->writeOutput(replicaId, system.components, cycle);
  }
  if (system.propertyMoleculeBackbone.has_value())
  {
    system.propertyMoleculeBackbone->writeOutput(replicaId, system.components, cycle);
  }
  // sampled every cycle (System::sampleProperties) as in MonteCarlo, which writes it in writeSampledPropertiesMC
  if (system.propertyMSD.has_value())
  {
    system.propertyMSD->writeOutput(replicaId, system.components, cycle);
  }
}

// The state-point quantities of 'system' at temperature T (its pressure is kept): fugacities from the components'
// 'ChemicalPotential' (f = kT exp(mu / kT), the reservoir an ideal-gas mixture of them), otherwise the Peng-Robinson
// fugacity coefficients of the components that were not given one; the equation of state (bulk density, excess
// amounts); and the log partition functions given as thermochemical species.
void refreshStatePoint(System& system, double T)
{
  const bool hasChemicalPotentials = std::ranges::any_of(
      system.components, [](const Component& component) { return component.chemicalPotential.has_value(); });
  if (hasChemicalPotentials)
  {
    // as the input reader does (System::imposeChemicalPotentials): relative to the largest chemical potential, and
    // a pair-swap salt counted once with its partner ion at the fraction of the driver (the partner kept the
    // fraction of the first replica's temperature)
    const double totalFugacity = System::imposeChemicalPotentials(system.components, T);
    if (!(totalFugacity > 0.0) || !isFiniteValue(totalFugacity))
    {
      throw std::runtime_error(std::format(
          "[ParallelTempering]: the chemical potentials give a reservoir fugacity of {} at T = {} K (exp(mu/kT) "
          "under- or overflows)\n",
          totalFugacity, T));
    }
    system.pressure = totalFugacity;
    system.input_pressure = totalFugacity * Units::PressureConversionFactor;
    system.pressureTensorDiagonal = double3(system.pressure, system.pressure, system.pressure);
    system.input_pressureTensorDiagonal = double3(system.input_pressure, system.input_pressure, system.input_pressure);
  }
  else
  {
    for (Component& component : system.components)
    {
      if (!component.fugacityCoefficientGiven) component.fugacityCoefficient = std::nullopt;
    }
  }
  system.equationOfState =
      EquationOfState(EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals, T,
                      system.input_pressure, system.simulationBox, system.heliumVoidFraction, system.components);

  for (Component& component : system.components) component.updateLnPartitionFunction(T);
}

ParallelTempering::ParallelTempering(InputReader& reader)
    : random(reader.randomSeed),
      numberOfProductionCycles(reader.numberOfProductionCycles),
      numberOfPreInitializationCycles(reader.numberOfPreInitializationCycles),
      numberOfInitializationCycles(reader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(reader.numberOfEquilibrationCycles),
      printEvery(std::max(1uz, reader.printEvery)),
      optimizeMCMovesEvery(std::max(1uz, reader.optimizeMCMovesEvery)),
      rescaleWangLandauEvery(std::max(1uz, reader.rescaleWangLandauEvery)),
      writeBinaryRestartEvery(reader.writeBinaryRestartEvery),
      numberOfBlocks(reader.numberOfBlocks),
      parallelTemperingSwapEvery(reader.parallelTemperingSwapEvery),
      temperatures(reader.parallelTemperingTemperatures),
      soluteTemperingComponent(reader.soluteTemperingComponent),
      soluteTemperatures(reader.soluteTemperingTemperatures),
      numberOfReplicas(std::max(temperatures.size(), soluteTemperatures.size()))
{
  // the single declared system is replicated into one replica per temperature of the ladder
  System templateSystem = std::move(reader.systems.front());
  reader.systems.clear();
  if (const std::optional<std::string> reason =
          MC_Moves::parallelTemperingUnsupportedReason(templateSystem, !soluteTemperingComponent.empty()))
  {
    throw std::runtime_error(std::format("[ParallelTempering]: {}\n", reason.value()));
  }

  // solute tempering without a temperature ladder: all replicas share the thermostat temperature,
  // only the solute Hamiltonian differs between them
  if (temperatures.empty())
  {
    temperatures.assign(numberOfReplicas, templateSystem.temperature);
  }

  std::optional<std::size_t> soluteComponentId{};
  if (!soluteTemperingComponent.empty())
  {
    auto it = std::ranges::find_if(templateSystem.components, [this](const Component& component)
                                   { return component.name == soluteTemperingComponent; });
    if (it == templateSystem.components.end())
    {
      throw std::runtime_error(std::format("[ParallelTempering]: solute-tempering component '{}' not found\n",
                                           soluteTemperingComponent));
    }
    soluteComponentId = static_cast<std::size_t>(std::distance(templateSystem.components.begin(), it));

    // the per-replica Hamiltonians are realized by scaling the pair parameters of the solute pseudo-atom
    // types. The replicas cannot share framework interpolation grids for those types.
    const std::vector<bool> soluteTypes = templateSystem.pseudoAtomTypesOfComponent(soluteComponentId.value());
    for (std::size_t type : templateSystem.forceField.settings.gridPseudoAtomIndices)
    {
      if (type < soluteTypes.size() && soluteTypes[type])
      {
        throw std::runtime_error(
            std::format("[ParallelTempering]: solute tempering is incompatible with framework interpolation grids "
                        "for the solute pseudo-atom type '{}'; remove it from 'UseInterpolationGrids'\n",
                        templateSystem.forceField.pseudoAtoms[type].name));
      }
    }
  }

  systems.reserve(numberOfReplicas);
  for (std::size_t replicaId = 0; replicaId + 1 < numberOfReplicas; ++replicaId)
  {
    systems.push_back(templateSystem);
  }
  systems.push_back(std::move(templateSystem));

  // replica k is pinned at temperature T_k, with its own random-number stream
  randoms.reserve(numberOfReplicas);
  for (std::size_t replicaId = 0; replicaId < numberOfReplicas; ++replicaId)
  {
    System& system = systems[replicaId];
    const double T = temperatures[replicaId];

    system.temperature = T;
    system.beta = 1.0 / (Units::KB * T);

    // temperature-dependent potentials (Feynman-Hibbs) derive pair coefficients, shifts and
    // tail-corrections from the temperature
    if (system.forceField.temperature != T)
    {
      system.forceField.temperature = T;
      system.forceField.preComputeDerivedParameters();
      system.forceField.preComputePotentialShift();
      system.forceField.preComputeTailCorrection();
    }

    // The reservoir and the reaction constants of the replica at its own temperature: the reader derived them at the
    // first temperature of the ladder, and every other replica sampled the wrong fugacities, excess amounts and
    // equilibrium constants.
    refreshStatePoint(system, T);

    // solute tempering: scale the solute Hamiltonian of this replica, lambda_k = T_k / T_eff,k
    // (before the conformation reservoirs are built, these sample the scaled intramolecular potentials)
    if (soluteComponentId.has_value())
    {
      const double lambda = T / soluteTemperatures[replicaId];
      system.scaleSoluteHamiltonian(soluteComponentId.value(), lambda);
    }

    randoms.emplace_back(random.seed + replicaId + 1);
  }

  // What belongs to the state point of each replica: the conformations of the isolated molecules (Boltzmann
  // samples at its temperature, of its scaled Hamiltonian under solute tempering), the ideal-gas Rosenbluth weight
  // of a flexible molecule and the normalization that lets configurations with different molecule counts be
  // exchanged between temperatures (not for the scaled Hamiltonians of solute tempering, where such a molecule is
  // refused).
  Preparation::prepareReplicas(
      systems, {.ladderTemperatures = temperatures, .acrossTemperatures = !soluteComponentId.has_value()});

  stepsPerReplica.assign(numberOfReplicas, 0uz);
  swapAttemptsPerPair.assign(numberOfReplicas - 1uz, 0uz);
  swapAcceptedPerPair.assign(numberOfReplicas - 1uz, 0uz);
  roundTrips.initialize(numberOfReplicas);
}

void ParallelTempering::run()
{
  setup();
  runStage(SimulationStage::PreInitialization, numberOfPreInitializationCycles);
  runStage(SimulationStage::Initialization, numberOfInitializationCycles);
  runStage(SimulationStage::Equilibration, numberOfEquilibrationCycles);
  runStage(SimulationStage::Production, numberOfProductionCycles);
  output();
}

void ParallelTempering::setup()
{
  System::requireWithoutMBX(systems, "ParallelTempering");
  for (System& system : systems)
  {
    InputReader::validateElectrostatics(system, InputReader::SimulationType::ParallelTempering);
    if (const std::optional<std::string> reason = system.timeCorrelationReplicaExchangeReason(systems.size() > 1))
      throw std::runtime_error(std::format("ParallelTempering: {}\n", reason.value()));
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);
  }

  std::filesystem::create_directories("output");

  // on a binary-restart resume append to the existing output files (and skip re-printing the
  // headers) so each log continues where the interrupted run left off
  const bool resumedFromBinaryRestart = simulationStage != SimulationStage::Uninitialized;
  stream.open("output/output.parallel_tempering.txt", resumedFromBinaryRestart ? std::ios::app : std::ios::out);
  outputJsonFileName = "output/output.parallel_tempering.json";

  const System& front = systems.front();
  if (!resumedFromBinaryRestart)
  {
    std::print(stream, "{}", front.writeOutputHeader());
    std::print(stream, "Random seed: {}\n\n", random.seed);
    std::print(stream, "{}\n", HardwareInfo::writeInfo());
    std::print(stream, "{}", Units::printStatus());

    std::print(stream, "Parallel tempering\n");
    std::print(stream, "========================================================================================================================\n\n");
    std::print(stream, "Number of temperatures / replicas / threads: {}\n", numberOfReplicas);
    std::string temperatureLadder;
    for (double T : temperatures) temperatureLadder += std::format("{} ", T);
    std::print(stream, "{}",
               wrapText(temperatureLadder + "[K]", "Temperature ladder:                          ",
                        std::string(45, ' ')));
    if (!soluteTemperatures.empty())
    {
      std::print(stream, "Solute tempering (REST2) component:          {}\n", soluteTemperingComponent);
      std::string soluteLadder;
      for (double T : soluteTemperatures) soluteLadder += std::format("{} ", T);
      std::print(stream, "{}",
                 wrapText(soluteLadder + "[K]", "Effective solute temperatures:               ",
                          std::string(45, ' ')));
      std::string lambdaLadder;
      for (std::size_t replicaId = 0; replicaId < numberOfReplicas; ++replicaId)
      {
        lambdaLadder += std::format("{:.5f} ", temperatures[replicaId] / soluteTemperatures[replicaId]);
      }
      std::print(stream, "{}",
                 wrapText(lambdaLadder, "Solute scaling lambda = T / T_eff:           ", std::string(45, ' ')));
      std::print(stream, "  Solute pair and intramolecular energies scale by lambda. "
                         "Solute-solvent and solute-framework pairs scale by sqrt(lambda).\n");
      if (systems.front().hasBondDipoles())
        std::print(stream, "  Solute charges and permanent bond moments scale by sqrt(lambda).\n");
      if (systems.front().forceField.computePolarization)
        std::print(stream, "  Direct polarization uses rescaled guest fields and fixed polarizabilities.\n");
    }
    if (parallelTemperingSwapEvery == 0uz)
    {
      std::print(stream, "Configuration swaps:                         disabled\n\n");
    }
    else
    {
      std::print(stream, "Configuration-swap sweep every:              {} cycles\n\n", parallelTemperingSwapEvery);
    }
  }

#ifdef VERSION
#define QUOTE(str) #str
#define EXPAND_AND_QUOTE(str) QUOTE(str)
  outputJson["version"] = EXPAND_AND_QUOTE(VERSION);
#endif
  outputJson["seed"] = random.seed;
  outputJson["initialization"]["hardwareInfo"] = HardwareInfo::jsonInfo();
  outputJson["initialization"]["units"] = Units::jsonStatus();
  outputJson["initialization"]["temperatures"] = temperatures;
  if (!soluteTemperatures.empty())
  {
    outputJson["initialization"]["soluteTemperingComponent"] = soluteTemperingComponent;
    outputJson["initialization"]["soluteTemperatures"] = soluteTemperatures;
  }
  outputJson["initialization"]["parallelTemperingSwapEvery"] = parallelTemperingSwapEvery;

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);

  // per-replica output files: each worker thread writes exclusively to its own stream
  replicaStreams.reserve(numberOfReplicas);
  replicaJsonFileNames.reserve(numberOfReplicas);
  replicaJsons.resize(numberOfReplicas);
  for (std::size_t replicaId = 0; replicaId < numberOfReplicas; ++replicaId)
  {
    const System& system = systems[replicaId];
    replicaStreams.emplace_back(std::format("output/output_{}_{}.parallel_tempering.r{}.txt", system.temperature,
                                            system.input_pressure, replicaId),
                                resumedFromBinaryRestart ? std::ios::app : std::ios::out);
    replicaJsonFileNames.emplace_back(std::format("output/output_{}_{}.parallel_tempering.r{}.json",
                                                  system.temperature, system.input_pressure, replicaId));

    if (!resumedFromBinaryRestart)
    {
      std::ostream replicaStream(replicaStreams[replicaId].rdbuf());
      std::print(replicaStream, "{}", system.writeOutputHeader());
      std::print(replicaStream, "Parallel tempering: replica {} of {} (temperature {} [K])\n", replicaId,
                 numberOfReplicas, system.temperature);
      std::print(replicaStream, "Random seed of this replica: {}\n\n", randoms[replicaId].seed);
      std::print(replicaStream, "{}\n", HardwareInfo::writeInfo());
      std::print(replicaStream, "{}", Units::printStatus());
      std::print(replicaStream, "{}", system.writeSystemStatus());
      std::print(replicaStream, "{}", system.forceField.printPseudoAtomStatus());
      std::print(replicaStream, "{}", system.forceField.printForceFieldStatus());
      std::print(replicaStream, "{}", system.writeComponentStatus());
      std::print(replicaStream, "{}", system.writeNumberOfPseudoAtoms());
    }

    // a resume keeps the JSON of the start of the run (restored from the checkpoint)
    if (!resumedFromBinaryRestart)
    {
#ifdef VERSION
      replicaJsons[replicaId]["version"] = EXPAND_AND_QUOTE(VERSION);
#endif
      replicaJsons[replicaId]["seed"] = randoms[replicaId].seed;
      replicaJsons[replicaId]["replicaId"] = replicaId;
      replicaJsons[replicaId]["temperature"] = system.temperature;
      replicaJsons[replicaId]["initialization"]["initialConditions"] = system.jsonSystemStatus();
      replicaJsons[replicaId]["initialization"]["components"] = system.jsonComponentStatus();
    }

    std::ofstream replicaJson(replicaJsonFileNames[replicaId]);
    replicaJson << replicaJsons[replicaId].dump(4);
  }

  // interpolation grids are computed once and shared (copied) between the replicas; under solute tempering the
  // solute-type grids are rescaled to the lambda of each replica
  // (with gradients when a gradient-based move is on: the default polynomial scheme has none, and the hybrid
  // and smart Monte Carlo moves ran without the forces of the framework)
  for (System& system : systems) system.upgradeInterpolationSchemeForGradientMoves();
  systems.front().createExternalFieldInterpolationGrid(stream, 0);
  systems.front().createFrameworkInterpolationGrids(stream);
  for (std::size_t replicaId = 1; replicaId < systems.size(); ++replicaId)
  {
    // (a replica whose temperature-dependent potential differs from that of the first builds its own)
    systems[replicaId].shareOrCreateInterpolationGrids(systems.front(), stream);
  }
}

void ParallelTempering::performReplicaCycle(std::size_t replicaId, SimulationStage stage, std::size_t currentBlock)
{
  System& system = systems[replicaId];
  RandomNumber& rng = randoms[replicaId];

  // every replica is self-contained; the Gibbs-style moves that need a partner system are not
  // supported by this driver
  std::size_t fractionalMoleculeSystem = 0uz;

  // a production cycle has a fixed number of steps: a length that follows the live molecule count
  // biases the cycle-sampled averages of an open ensemble, and the configuration swaps at the cycle
  // boundaries then no longer leave the joint distribution of the ladder invariant (see
  // 'ProductionCycleLength'). The length belongs to the replica (the thermodynamic state), not to the
  // configuration that a swap moves through it. A restart file that predates the fixed length fixes it
  // here, from the count it resumes with.
  std::size_t numberOfStepsPerCycle =
      ProductionCycleLength::adaptive(system.numberOfMolecules(), system.numerOfAdsorbateComponents());
  if (stage == SimulationStage::Production)
  {
    ProductionCycleLength& cycleLength = productionCycleLengths[replicaId];
    if (!cycleLength.fixed) cycleLength.fix(system.numberOfMolecules(), system.numerOfAdsorbateComponents());
    numberOfStepsPerCycle = cycleLength.stepsPerCycle;
  }

  for (std::size_t j = 0uz; j != numberOfStepsPerCycle; ++j)
  {
    std::size_t selectedComponent = system.randomComponent(rng);

    switch (stage)
    {
      case SimulationStage::Uninitialized:
        break;
      case SimulationStage::PreInitialization:
        MC_Moves::performRandomMovePreInitialization(rng, system, system, selectedComponent, fractionalMoleculeSystem);
        break;
      case SimulationStage::Initialization:
        MC_Moves::performRandomMoveInitialization(rng, system, system, selectedComponent, fractionalMoleculeSystem);
        break;
      case SimulationStage::Equilibration:
        MC_Moves::performRandomMoveEquilibration(rng, system, system, selectedComponent, fractionalMoleculeSystem);

        // Wang-Landau biasing of the CFCMC lambda moves (all state is owned by this replica)
        system.components[selectedComponent].lambdaGC.WangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
            system.lambdaWangLandauIsActive(selectedComponent));
        system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        system.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        break;
      case SimulationStage::Production:
        MC_Moves::performRandomMoveProduction(rng, system, system, selectedComponent, fractionalMoleculeSystem,
                                              currentBlock);
        ++stepsPerReplica[replicaId];
        break;
    }

    system.components[selectedComponent].lambdaGC.sampleOccupancy(system.gcFractionalMoleculeIsActive(selectedComponent));
    system.pairSwapLambdaSampleOccupancy();
    system.reactionLambdaSampleOccupancy();
  }
}

void ParallelTempering::performSwapSweep(SimulationStage stage, std::size_t numberOfCycles) noexcept
{
  // the replicas keep their temperatures; the configurations migrate through the ladder.
  // alternate the pairing offset between sweeps so configurations can traverse the whole ladder
  // (a ladder of two has one pair, at offset zero: with the offset alternating every second sweep paired nothing,
  // so that half the swaps were not attempted and a round trip took twice the sweeps)
  const std::size_t offset = numberOfReplicas > 2uz ? swapSweeps % 2uz : 0uz;
  for (std::size_t replicaId = offset; replicaId + 1 < numberOfReplicas; replicaId += 2uz)
  {
    ++swapAttempts;
    ++swapAttemptsPerPair[replicaId];
    if (MC_Moves::ParallelTemperingSwap(random, systems[replicaId], systems[replicaId + 1]).has_value())
    {
      excessPressureIsStale[replicaId] = 1u;
      excessPressureIsStale[replicaId + 1] = 1u;
      ++swapAccepted;
      ++swapAcceptedPerPair[replicaId];
      roundTrips.recordAcceptedSwap(replicaId, replicaId + 1);
    }
  }
  roundTrips.endOfSweep();
  ++swapSweeps;
  ++sweepsThisStage;

  // progress report: all worker threads are parked on the barrier, so this is race-free
  const std::size_t printSweeps = std::max(1uz, printEvery / std::max(1uz, parallelTemperingSwapEvery));
  if (sweepsThisStage % printSweeps == 0uz)
  {
    const std::string_view stageName = (stage == SimulationStage::PreInitialization)  ? "pre-initialization"
                                       : (stage == SimulationStage::Initialization)   ? "initialization"
                                       : (stage == SimulationStage::Equilibration)    ? "equilibration"
                                                                                      : "production";
    const std::size_t cycle = std::min(sweepsThisStage * parallelTemperingSwapEvery, numberOfCycles);
    std::scoped_lock lock(outputMutex);
    std::print(stream, "Parallel-tempering sweep {} ({}, cycle {} of {}): accepted {}/{} ({:.2f}%), round trips {}\n",
               swapSweeps, stageName, cycle, numberOfCycles, swapAccepted, swapAttempts,
               100.0 * static_cast<double>(swapAccepted) / static_cast<double>(std::max(1uz, swapAttempts)),
               roundTrips.roundTrips);
    std::flush(stream);
  }
}

void ParallelTempering::runStage(SimulationStage stage, std::size_t numberOfCycles)
{
  std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();

  // binary restart: stages the restart file was written after are skipped entirely; the stage it
  // was written in resumes from the checkpointed cycle (its per-stage preparation already ran
  // before the checkpoint and must not be repeated)
  if (stage < simulationStage)
  {
    return;
  }
  const std::size_t startCycle = (stage == simulationStage) ? cyclesCompletedThisStage : 0uz;

  simulationStage = stage;

  productionCycleLengths.resize(numberOfReplicas);
  // not part of the restart file: a resumed run recomputes every stored excess-pressure tensor before it samples it
  if (excessPressureIsStale.size() != numberOfReplicas) excessPressureIsStale.assign(numberOfReplicas, 1u);

  if (startCycle == 0uz)
  {
    // serial per-stage preparation
    if (stage == SimulationStage::Equilibration)
    {
      for (ProductionCycleLength& cycleLength : productionCycleLengths) cycleLength.clear();
      for (System& system : systems)
      {
        for (Component& component : system.components)
        {
          component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
          component.lambdaGC.clear();
        }
        system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
        system.pairSwapLambdaClearBookkeeping();
        system.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
        system.reactionLambdaClearBookkeeping();
      }
    }
    if (stage == SimulationStage::Production)
    {
      for (System& system : systems)
      {
        system.mc_moves_statistics.clearMoveStatistics();
        system.mc_moves_cputime.clearTimingStatistics();

        for (Component& component : system.components)
        {
          component.mc_moves_statistics.clearMoveStatistics();
          component.mc_moves_cputime.clearTimingStatistics();

          component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
          component.lambdaGC.clear();
        }
        system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
        system.pairSwapLambdaClearBookkeeping();
        system.reactionLambdaFinalize();
        system.reactionLambdaClearBookkeeping();
        // Wang-Landau only lowers the bias: left as it ended, exp(-bias) in System::weight() overflows and
        // every weighted average of the production run becomes inf / inf
        system.normalizeLambdaBiasFactors();
      }
      std::fill(stepsPerReplica.begin(), stepsPerReplica.end(), 0uz);

      // the number of steps of a production cycle is fixed here, replica by replica
      for (std::size_t replicaId = 0; replicaId < numberOfReplicas; ++replicaId)
      {
        productionCycleLengths[replicaId].fix(systems[replicaId].numberOfMolecules(),
                                              systems[replicaId].numerOfAdsorbateComponents());
      }
      {
        // the worker threads of this stage have not started yet
        std::scoped_lock lock(outputMutex);
        std::print(stream, "\nMonte Carlo steps per production cycle (fixed for the whole production stage)\n");
        for (std::size_t replicaId = 0; replicaId < numberOfReplicas; ++replicaId)
        {
          std::print(stream, "    replica {:3d}: {}\n", replicaId, productionCycleLengths[replicaId].stepsPerCycle);
        }
      }
    }
    sweepsThisStage = 0uz;
  }

  {
    std::scoped_lock lock(outputMutex);
    const std::string_view stageName = (stage == SimulationStage::PreInitialization)  ? "Pre-initialization"
                                       : (stage == SimulationStage::Initialization)   ? "Initialization"
                                       : (stage == SimulationStage::Equilibration)    ? "Equilibration"
                                                                                      : "Production";
    if (startCycle == 0uz)
    {
      std::print(stream, "\n{} stage: {} cycles on {} replicas/threads\n", stageName, numberOfCycles,
                 numberOfReplicas);
    }
    else
    {
      std::print(stream, "\n{} stage: resumed from binary restart at cycle {} of {} on {} replicas/threads\n",
                 stageName, startCycle, numberOfCycles, numberOfReplicas);
    }
    std::flush(stream);
  }

  // the stage wall time is added up to every checkpoint the barrier completion writes, so that a mid-stage or
  // shutdown restart file holds the time spent so far (it was only added once the stage loop had returned)
  std::chrono::steady_clock::time_point stageTimeMark = t1;
  auto accumulateStageTime = [this, stage, &stageTimeMark]() noexcept
  {
    const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
    switch (stage)
    {
      case SimulationStage::PreInitialization:
        totalPreInitializationSimulationTime += (now - stageTimeMark);
        break;
      case SimulationStage::Initialization:
        totalInitializationSimulationTime += (now - stageTimeMark);
        break;
      case SimulationStage::Equilibration:
        totalEquilibrationSimulationTime += (now - stageTimeMark);
        break;
      case SimulationStage::Production:
        totalProductionSimulationTime += (now - stageTimeMark);
        break;
      default:
        break;
    }
    totalSimulationTime += (now - stageTimeMark);
    stageTimeMark = now;
  };

  // one worker thread per replica; the barrier completion performs the swap sweeps and writes the
  // periodic binary restart file (all worker threads are parked, so the state is consistent)
  auto onAllArrived = [this, &accumulateStageTime, stage, numberOfCycles]() noexcept
  {
    const std::size_t completedCycles = checkpointCycle.load(std::memory_order_relaxed);
    if (parallelTemperingSwapEvery != 0uz && completedCycles % parallelTemperingSwapEvery == 0uz)
    {
      performSwapSweep(stage, numberOfCycles);
    }
    const bool stopRequested = GracefulShutdown::requested();
    const bool binaryRestartDue =
        writeBinaryRestartEvery != 0uz &&
        (completedCycles % writeBinaryRestartEvery == 0uz || completedCycles == numberOfCycles);
    if (binaryRestartDue || stopRequested)
    {
      accumulateStageTime();
      writeBinaryRestartFile(completedCycles);
    }
    // all worker threads are parked on this barrier, so the checkpoint just written is a
    // consistent snapshot: safe to exit here on a shutdown signal
    if (stopRequested)
    {
      // std::exit skips stack unwinding: flush the text output streams explicitly
      std::flush(stream);
      for (std::ofstream& replicaStream : replicaStreams) std::flush(replicaStream);
      GracefulShutdown::exitAfterCheckpoint();
    }
  };
  std::barrier synchronizationPoint(static_cast<std::ptrdiff_t>(numberOfReplicas), onAllArrived);

  const std::size_t stageCycleOffset = absoluteCycleOffset;

  {
    std::vector<std::jthread> threads;
    threads.reserve(numberOfReplicas);
    for (std::size_t replicaId = 0; replicaId < numberOfReplicas; ++replicaId)
    {
      threads.emplace_back(
          [this, replicaId, stage, numberOfCycles, stageCycleOffset, startCycle, &synchronizationPoint]()
          {
            System& system = systems[replicaId];

            // each thread computes the total energies of its own replica
            if (stage == SimulationStage::PreInitialization || stage == SimulationStage::Initialization)
            {
              system.precomputeTotalRigidEnergy();
            }
            system.runningEnergies = system.computeTotalEnergies();

            BlockErrorEstimation estimation(numberOfBlocks, std::max(1uz, numberOfProductionCycles));

            for (std::size_t cycle = startCycle; cycle != numberOfCycles; ++cycle)
            {
              if (stage == SimulationStage::Production)
              {
                estimation.setCurrentSample(cycle);
              }

              performReplicaCycle(replicaId, stage, estimation.currentBin);

              // the molecule count of the second half of the equilibration sets the length of a
              // production cycle of this replica
              if (stage == SimulationStage::Equilibration && cycle >= numberOfCycles / 2uz)
              {
                productionCycleLengths[replicaId].sample(system.numberOfMolecules());
              }

              // time-evolution properties (number of molecules, volume): sampled over all stages,
              // indexed by the absolute cycle number; the writers gate on their own 'writeEvery'
              const std::size_t absoluteCycle = stageCycleOffset + cycle;
              system.samplePropertiesEvolution(absoluteCycle);
              if (system.propertyNumberOfMoleculesEvolution.has_value())
              {
                system.propertyNumberOfMoleculesEvolution->writeOutput(replicaId, absoluteCycle);
              }
              if (system.propertyVolumeEvolution.has_value())
              {
                system.propertyVolumeEvolution->writeOutput(replicaId, absoluteCycle);
              }

              if (stage == SimulationStage::Production)
              {
                // the virial of this configuration before it is sampled: sampleProperties adds the current excess
                // pressure to the pressure averages, and computed after it the first cycle sampled no virial and the
                // others an earlier one
                std::optional<std::pair<EnergyStatus, double3x3>> freshPressure{};
                std::chrono::steady_clock::duration freshPressureTime{};
                // An accepted configuration swap leaves the replica with the tensor of the configuration it gave
                // away (the stored tensor does not travel with the configuration), so the first cycle after the
                // swap recomputes it as well: sampled as it was, both replicas of the pair accumulated the
                // virial of the departed configuration until their next scheduled recomputation.
                if (cycle % 10uz == 0uz || cycle % printEvery == 0uz || excessPressureIsStale[replicaId] != 0u)
                {
                  excessPressureIsStale[replicaId] = 0u;
                  const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
                  freshPressure = system.computeMolecularPressure();
                  system.currentEnergyStatus = freshPressure->first;
                  system.currentExcessPressureTensor = freshPressure->second / system.simulationBox.volume;
                  freshPressureTime = std::chrono::steady_clock::now() - start;
                }
                system.mc_moves_cputime.energyPressureComputation += freshPressureTime;
                // The pressure is sampled on the schedule, whose cycles the tensor is computed for. The tensor
                // recomputed after an accepted swap is not a sample: taken as one, the pressure average held an
                // extra sample for every accepted swap and none for a rejected one, a selection of the
                // configurations by the outcome of the swap.
                const bool scheduledPressureSample = cycle % 10uz == 0uz || cycle % printEvery == 0uz;
                system.sampleProperties(replicaId, estimation.currentBin, cycle, false, scheduledPressureSample);
                // the force-based RDF needs the full gradients, which the moves leave out: sampled as in MonteCarlo
                if (system.forceBasedRDFSampleDue(cycle)) system.sampleForceBasedRDFWithFullGradients(cycle, estimation.currentBin);

                // analysis-property files (RDFs, density grid, histograms, molecule properties);
                // the writers gate on their own 'writeEvery'
                writeReplicaAnalysisOutputs(system, replicaId, cycle);

                // energy/pressure averages for the per-replica final report
                if (cycle % 10uz == 0uz || cycle % printEvery == 0uz)
                {
                  const std::pair<EnergyStatus, double3x3> molecularPressure = *freshPressure;
                  system.averageEnergies.addSample(estimation.currentBin, molecularPressure.first, system.weight());
                }
              }

              // the step sizes are tuned while the system equilibrates only: an adaptive kernel during production
              // makes the chain depend on its history and breaks detailed balance
              if (stage != SimulationStage::Production && (cycle + 1uz) % optimizeMCMovesEvery == 0uz)
              {
                system.optimizeMCMoves();
              }

              // Wang-Landau biasing-factor adjustment (all state is owned by this replica)
              if (stage == SimulationStage::Equilibration && (cycle + 1uz) % rescaleWangLandauEvery == 0uz)
              {
                for (Component& component : system.components)
                {
                  component.lambdaGC.WangLandauIteration(
                      PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
                }
                system.pairSwapLambdaWangLandauIteration(
                    PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
                system.reactionLambdaWangLandauIteration(
                    PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
              }

              if (cycle % printEvery == 0uz)
              {
                // each thread writes exclusively to its own replica stream: no locking needed
                system.loadings = LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent,
                                              system.simulationBox);

                std::ostream replicaStream(replicaStreams[replicaId].rdbuf());
                switch (stage)
                {
                  case SimulationStage::PreInitialization:
                    std::print(replicaStream, "{}", system.writePreInitializationStatusReport(cycle, numberOfCycles));
                    break;
                  case SimulationStage::Initialization:
                    std::print(replicaStream, "{}", system.writeInitializationStatusReport(cycle, numberOfCycles));
                    break;
                  case SimulationStage::Equilibration:
                    std::print(replicaStream, "{}", system.writeEquilibrationStatusReportMC(cycle, numberOfCycles));
                    break;
                  case SimulationStage::Production:
                  {
                    std::string status_line = std::format("Current cycle: {} out of {}\n", cycle, numberOfCycles);
                    std::print(
                        replicaStream, "{}",
                        system.writeProductionStatusReportMC(status_line, std::make_pair(cycle, numberOfCycles)));
                    break;
                  }
                  default:
                    break;
                }
                std::flush(replicaStream);
              }

              // the only synchronization point between the threads: the configuration-swap sweep
              // and the periodic binary-restart checkpoint, both performed by the barrier completion
              const bool swapDue =
                  parallelTemperingSwapEvery != 0uz && (cycle + 1uz) % parallelTemperingSwapEvery == 0uz;
              const bool binaryRestartDue =
                  writeBinaryRestartEvery != 0uz &&
                  ((cycle + 1uz) % writeBinaryRestartEvery == 0uz || cycle + 1uz == numberOfCycles);
              // and a fixed poll of a shutdown signal, the same cycles for every thread (a thread that went by the
              // signal itself could reach the barrier alone): without swaps and restart files there was no
              // synchronization in the whole stage, and SIGINT / SIGTERM went unanswered until its end
              constexpr std::size_t shutdownPollEvery = 100uz;
              const bool shutdownPollDue = (cycle + 1uz) % shutdownPollEvery == 0uz;
              if (swapDue || binaryRestartDue || shutdownPollDue)
              {
                if (replicaId == 0uz)
                {
                  checkpointCycle.store(cycle + 1uz, std::memory_order_relaxed);
                }
                synchronizationPoint.arrive_and_wait();
              }
            }
          });
    }
    // jthreads join on scope exit
  }

  absoluteCycleOffset += numberOfCycles;

  accumulateStageTime();
}

void ParallelTempering::output()
{
  std::size_t numberOfSteps = std::accumulate(stepsPerReplica.begin(), stepsPerReplica.end(), 0uz);

  MCMoveCpuTime total;
  MCMoveStatistics countTotal;
  for (const System& system : systems)
  {
    total += system.mc_moves_cputime;
    countTotal += system.mc_moves_statistics;
    for (const Component& component : system.components)
    {
      countTotal += component.mc_moves_statistics;
    }
  }

  std::print(stream, "\n");
  std::print(stream, "========================================================================================================================\n");
  std::print(stream, "                             Simulation finished!\n");
  std::print(stream, "========================================================================================================================\n");
  std::print(stream, "\n");

  // energy drift check of every replica (energies recomputed in parallel, one thread per replica);
  // the final state used by the per-replica reports is refreshed in the same pass
  std::vector<RunningEnergy> recomputed(systems.size());
  {
    std::vector<std::jthread> threads;
    threads.reserve(systems.size());
    for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
    {
      threads.emplace_back(
          [this, replicaId, &recomputed]()
          {
            System& system = systems[replicaId];
            recomputed[replicaId] = system.computeTotalEnergies();

            std::pair<EnergyStatus, double3x3> molecularPressure = system.computeMolecularPressure();
            system.currentEnergyStatus = molecularPressure.first;
            system.currentExcessPressureTensor = molecularPressure.second / system.simulationBox.volume;
            system.loadings = LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent,
                                          system.simulationBox);
          });
    }
  }

  writeReplicaFinalReports(recomputed);

  std::print(stream, "Energy drift per replica\n");
  std::print(stream, "========================================================================================================================\n\n");
  for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
  {
    const RunningEnergy drift = systems[replicaId].runningEnergies - recomputed[replicaId];
    std::print(stream, "    replica {:4d} (temperature {:10.4f} [K]): drift {: .6e} [K]\n", replicaId,
               systems[replicaId].temperature, Units::EnergyToKelvin * drift.potentialEnergy());
  }
  std::print(stream, "\n\n");

  std::print(stream, "Production run counting of the MC moves summed over replicas and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", countTotal.writeMCMoveStatistics(numberOfSteps));
  std::print(stream, "\n\n");

  std::print(stream, "Parallel-tempering swap statistics\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "    sweeps:    {}\n", swapSweeps);
  std::print(stream, "    attempts:  {}\n", swapAttempts);
  std::print(stream, "    accepted:  {} ({:.4f} %)\n\n", swapAccepted,
             100.0 * static_cast<double>(swapAccepted) / static_cast<double>(std::max(1uz, swapAttempts)));

  // low acceptance for a particular pair marks a bottleneck in the temperature ladder
  // (configurations cannot migrate past it); consider a denser ladder around such a pair
  if (soluteTemperatures.empty())
  {
    std::print(stream, "    pair (replicas)    temperature [K]           attempts    accepted    acceptance\n");
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t replicaId = 0; replicaId + 1 < numberOfReplicas; ++replicaId)
    {
      std::print(stream, "    {:4d} - {:<4d}   {:10.4f} - {:<10.4f}   {:9d}   {:9d}    {:8.4f} %\n", replicaId,
                 replicaId + 1, temperatures[replicaId], temperatures[replicaId + 1], swapAttemptsPerPair[replicaId],
                 swapAcceptedPerPair[replicaId],
                 100.0 * static_cast<double>(swapAcceptedPerPair[replicaId]) /
                     static_cast<double>(std::max(1uz, swapAttemptsPerPair[replicaId])));
    }
  }
  else
  {
    std::print(stream, "    pair (replicas)    temperature [K]           effective solute T [K]    attempts    accepted    acceptance\n");
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t replicaId = 0; replicaId + 1 < numberOfReplicas; ++replicaId)
    {
      std::print(stream, "    {:4d} - {:<4d}   {:10.4f} - {:<10.4f}   {:10.4f} - {:<10.4f}   {:9d}   {:9d}    {:8.4f} %\n",
                 replicaId, replicaId + 1, temperatures[replicaId], temperatures[replicaId + 1],
                 soluteTemperatures[replicaId], soluteTemperatures[replicaId + 1], swapAttemptsPerPair[replicaId],
                 swapAcceptedPerPair[replicaId],
                 100.0 * static_cast<double>(swapAcceptedPerPair[replicaId]) /
                     static_cast<double>(std::max(1uz, swapAttemptsPerPair[replicaId])));
    }
  }
  std::print(stream, "\n\n");

  std::print(stream, "{}", roundTrips.writeStatistics(soluteTemperatures.empty() ? temperatures : soluteTemperatures,
                                                      parallelTemperingSwapEvery));

  std::print(stream, "Production run CPU timings of the MC moves summed over replicas and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", total.writeMCMoveCPUTimeStatistics(totalProductionSimulationTime));
  std::print(stream, "Pre-initialization simulation time: {:14f} [s]\n", totalPreInitializationSimulationTime.count());
  std::print(stream, "Initalization simulation time:  {:14f} [s]\n", totalInitializationSimulationTime.count());
  std::print(stream, "Equilibration simulation time:  {:14f} [s]\n", totalEquilibrationSimulationTime.count());
  std::print(stream, "Production simulation time:     {:14f} [s]\n", totalProductionSimulationTime.count());
  std::print(stream, "Total simulation time:          {:14f} [s]\n", totalSimulationTime.count());
  std::print(stream, "\n\n");
  std::flush(stream);

  outputJson["output"]["numberOfSteps"] = numberOfSteps;
  outputJson["output"]["parallelTempering"]["sweeps"] = swapSweeps;
  outputJson["output"]["parallelTempering"]["attempts"] = swapAttempts;
  outputJson["output"]["parallelTempering"]["accepted"] = swapAccepted;
  outputJson["output"]["parallelTempering"]["attemptsPerPair"] = swapAttemptsPerPair;
  outputJson["output"]["parallelTempering"]["acceptedPerPair"] = swapAcceptedPerPair;
  outputJson["output"]["parallelTempering"]["roundTrips"] = roundTrips.jsonStatistics();
  outputJson["output"]["cpuTimings"]["preInitialization"] = totalPreInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["initialization"] = totalInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["equilibration"] = totalEquilibrationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["production"] = totalProductionSimulationTime.count();
  outputJson["output"]["cpuTimings"]["total"] = totalSimulationTime.count();

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);
}

void ParallelTempering::writeReplicaFinalReports(std::vector<RunningEnergy>& recomputed)
{
  for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
  {
    System& system = systems[replicaId];
    std::ostream replicaStream(replicaStreams[replicaId].rdbuf());

    std::print(replicaStream, "\n");
    std::print(replicaStream, "========================================================================================================================\n");
    std::print(replicaStream, "                             Simulation finished!\n");
    std::print(replicaStream, "========================================================================================================================\n");
    std::print(replicaStream, "\n");

    std::string status_line = std::format("Final state after {} cycles\n", numberOfProductionCycles);
    std::print(replicaStream, "{}", system.writeProductionStatusReportMC(status_line));

    const RunningEnergy drift = system.runningEnergies - recomputed[replicaId];
    replicaStream << system.runningEnergies.printMCDiff(recomputed[replicaId]);
    std::print(replicaStream, "\n\n");

    std::print(replicaStream, "Monte-Carlo moves statistics\n");
    std::print(replicaStream, "========================================================================================================================\n\n");
    std::print(replicaStream, "{}", system.writeMCMoveStatistics());

    std::print(replicaStream, "Production run CPU timings of the MC moves of this replica\n");
    std::print(replicaStream, "========================================================================================================================\n\n");
    for (std::size_t componentId{0}; const Component& component : system.components)
    {
      std::print(replicaStream, "{}",
                 component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));
      ++componentId;
    }
    std::print(replicaStream, "{}", system.mc_moves_cputime.writeMCMoveCPUTimeStatistics());
    std::print(replicaStream, "\n\n");

    std::print(replicaStream, "{}",
               system.averageEnergies.writeAveragesStatistics(system.hasExternalField, system.framework,
                                                              system.components, system.usesMBX()));
    if (!(system.framework.has_value() && !system.framework->hasMobileAtoms()))
    {
      std::print(replicaStream, "{}", system.averagePressure.writeAveragesStatistics());
    }
    // (sampled every cycle like the other averages, and written by the Monte Carlo driver: they were left out here)
    std::print(
        replicaStream, "{}",
        system.averageEnthalpiesOfAdsorption.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(
        replicaStream, "{}",
        system.averagePartialMolarProperties.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(replicaStream, "{}",
               system.averageLoadings.writeAveragesStatistics(
                   system.components, system.frameworkMass(),
                   system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));
    std::flush(replicaStream);

    // final flush of the analysis-property files (cycle 0 bypasses the 'writeEvery' gate)
    writeReplicaAnalysisOutputs(system, replicaId, 0uz);

    // final flush of the time-evolution files: the total cycle count is rounded up to a multiple
    // of the writer's own 'writeEvery' so its gate passes and all collected samples are written
    if (system.propertyNumberOfMoleculesEvolution.has_value() &&
        system.propertyNumberOfMoleculesEvolution->writeEvery.value_or(0uz) > 0uz)
    {
      const std::size_t writeEvery = system.propertyNumberOfMoleculesEvolution->writeEvery.value();
      system.propertyNumberOfMoleculesEvolution->writeOutput(
          replicaId, ((absoluteCycleOffset + writeEvery - 1uz) / writeEvery) * writeEvery);
    }
    if (system.propertyVolumeEvolution.has_value() && system.propertyVolumeEvolution->writeEvery.value_or(0uz) > 0uz)
    {
      const std::size_t writeEvery = system.propertyVolumeEvolution->writeEvery.value();
      system.propertyVolumeEvolution->writeOutput(
          replicaId, ((absoluteCycleOffset + writeEvery - 1uz) / writeEvery) * writeEvery);
    }

    // per-replica json statistics
    replicaJsons[replicaId]["output"]["runningEnergies"] = system.runningEnergies.jsonMC();
    replicaJsons[replicaId]["output"]["recomputedEnergies"] = recomputed[replicaId].jsonMC();
    replicaJsons[replicaId]["output"]["drift"] = drift.jsonMC();
    replicaJsons[replicaId]["output"]["MCMoveStatistics"]["system"] = system.jsonMCMoveStatistics();
    replicaJsons[replicaId]["output"]["cpuTimings"]["system"] =
        system.mc_moves_cputime.jsonSystemMCMoveCPUTimeStatistics();
    for (const Component& component : system.components)
    {
      replicaJsons[replicaId]["output"]["cpuTimings"][component.name] =
          component.mc_moves_cputime.jsonComponentMCMoveCPUTimeStatistics();
    }
    replicaJsons[replicaId]["properties"]["averageEnergies"] =
        system.averageEnergies.jsonAveragesStatistics(system.hasExternalField, system.framework, system.components);
    replicaJsons[replicaId]["properties"]["averagePressure"] = system.averagePressure.jsonAveragesStatistics();
    replicaJsons[replicaId]["properties"]["averageLoadings"] = system.averageLoadings.jsonAveragesStatistics(
        system.components, system.frameworkMass(),
        system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; }));
    // (as the text report of the driver and the JSON of the Monte Carlo driver)
    replicaJsons[replicaId]["properties"]["averageEnthalpy"] =
        system.averageEnthalpiesOfAdsorption.jsonAveragesStatistics(system.swappableComponents, system.components);
    replicaJsons[replicaId]["properties"]["averagePartialMolarProperties"] =
        system.averagePartialMolarProperties.jsonAveragesStatistics(system.swappableComponents, system.components);

    std::ofstream json(replicaJsonFileNames[replicaId]);
    json << replicaJsons[replicaId].dump(4);
  }
}

void ParallelTempering::writeBinaryRestartFile(std::size_t cyclesCompleted) noexcept
{
  cyclesCompletedThisStage = cyclesCompleted;

  ::writeBinaryRestartFile(*this);
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ParallelTempering& pt)
{
  archive << pt.versionNumber;

  archive << pt.random;

  archive << pt.numberOfProductionCycles;
  archive << pt.numberOfPreInitializationCycles;
  archive << pt.numberOfInitializationCycles;
  archive << pt.numberOfEquilibrationCycles;

  archive << pt.printEvery;
  archive << pt.optimizeMCMovesEvery;
  archive << pt.rescaleWangLandauEvery;
  archive << pt.writeBinaryRestartEvery;

  archive << pt.numberOfBlocks;
  archive << pt.parallelTemperingSwapEvery;

  archive << pt.simulationStage;
  archive << pt.cyclesCompletedThisStage;

  archive << pt.temperatures;
  archive << pt.numberOfReplicas;
  archive << pt.systems;
  archive << pt.randoms;

  archive << pt.stepsPerReplica;
  archive << pt.absoluteCycleOffset;

  archive << pt.swapSweeps;
  archive << pt.sweepsThisStage;
  archive << pt.swapAttempts;
  archive << pt.swapAccepted;
  archive << pt.swapAttemptsPerPair;
  archive << pt.swapAcceptedPerPair;
  archive << pt.roundTrips;
  archive << pt.soluteTemperingComponent;
  archive << pt.soluteTemperatures;

  // the fixed number of steps of a production cycle, per replica
  archive << static_cast<std::uint64_t>(pt.productionCycleLengths.size());
  for (const ProductionCycleLength& cycleLength : pt.productionCycleLengths)
  {
    archive << cycleLength.moleculeCountSum;
    archive << cycleLength.numberOfSamples;
    archive << cycleLength.stepsPerCycle;
    archive << cycleLength.fixed;
  }

  archive << pt.totalPreInitializationSimulationTime;
  archive << pt.totalInitializationSimulationTime;
  archive << pt.totalEquilibrationSimulationTime;
  archive << pt.totalProductionSimulationTime;
  archive << pt.totalSimulationTime;
  // the output JSON of every replica, with the initial conditions of the start of the run: rebuilt on a resume, it
  // held the state of the checkpoint under 'initialConditions'
  std::vector<std::string> jsons;
  for (const nlohmann::json& json : pt.replicaJsons) jsons.push_back(json.dump());
  archive << jsons;

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ParallelTempering& pt)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > pt.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'ParallelTempering' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> pt.random;

  archive >> pt.numberOfProductionCycles;
  archive >> pt.numberOfPreInitializationCycles;
  archive >> pt.numberOfInitializationCycles;
  archive >> pt.numberOfEquilibrationCycles;

  archive >> pt.printEvery;
  archive >> pt.optimizeMCMovesEvery;
  archive >> pt.rescaleWangLandauEvery;
  archive >> pt.writeBinaryRestartEvery;

  archive >> pt.numberOfBlocks;
  archive >> pt.parallelTemperingSwapEvery;

  archive >> pt.simulationStage;
  archive >> pt.cyclesCompletedThisStage;

  archive >> pt.temperatures;
  archive >> pt.numberOfReplicas;
  archive >> pt.systems;
  archive >> pt.randoms;

  archive >> pt.stepsPerReplica;
  archive >> pt.absoluteCycleOffset;

  archive >> pt.swapSweeps;
  archive >> pt.sweepsThisStage;
  archive >> pt.swapAttempts;
  archive >> pt.swapAccepted;
  archive >> pt.swapAttemptsPerPair;
  archive >> pt.swapAcceptedPerPair;
  archive >> pt.roundTrips;
  archive >> pt.soluteTemperingComponent;
  archive >> pt.soluteTemperatures;

  std::uint64_t numberOfCycleLengths{0};
  archive >> numberOfCycleLengths;
  pt.productionCycleLengths.clear();
  pt.productionCycleLengths.resize(numberOfCycleLengths);
  for (ProductionCycleLength& cycleLength : pt.productionCycleLengths)
  {
    archive >> cycleLength.moleculeCountSum;
    archive >> cycleLength.numberOfSamples;
    archive >> cycleLength.stepsPerCycle;
    archive >> cycleLength.fixed;
  }

  archive >> pt.totalPreInitializationSimulationTime;
  archive >> pt.totalInitializationSimulationTime;
  archive >> pt.totalEquilibrationSimulationTime;
  archive >> pt.totalProductionSimulationTime;
  archive >> pt.totalSimulationTime;
  std::vector<std::string> jsons;
  archive >> jsons;
  pt.replicaJsons.clear();
  for (const std::string& json : jsons) pt.replicaJsons.push_back(nlohmann::json::parse(json));


  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error("ParallelTempering: error in binary restart\n");
  }

  return archive;
}
