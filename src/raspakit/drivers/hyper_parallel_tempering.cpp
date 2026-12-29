module;

module hyper_parallel_tempering;

import std;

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
import equation_of_states;
import energy_status;
import running_energy;
import atom;
import int3;
import double3;
import double3x3;
import property_lambda_probability_histogram;
import mc_moves;
import mc_moves_cputime;
import mc_moves_statistics;
import mc_moves_parallel_tempering_swap;
import system_preparation;
import json;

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
  // (sampled with the other properties of the replica, and written by the parallel-tempering driver only)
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

HyperParallelTempering::HyperParallelTempering(InputReader& reader)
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
      pressures(reader.parallelTemperingPressures),
      numberOfTemperatures(temperatures.size()),
      numberOfPressures(pressures.size()),
      numberOfReplicas(numberOfTemperatures * numberOfPressures)
{
  // the single declared system is replicated into one replica per (temperature, pressure) grid point
  System templateSystem = std::move(reader.systems.front());
  reader.systems.clear();
  if (const std::optional<std::string> reason = MC_Moves::parallelTemperingUnsupportedReason(templateSystem, false))
  {
    throw std::runtime_error(std::format("[HyperParallelTempering]: {}\n", reason.value()));
  }

  systems.reserve(numberOfReplicas);
  for (std::size_t replicaId = 0; replicaId + 1 < numberOfReplicas; ++replicaId)
  {
    systems.push_back(templateSystem);
  }
  systems.push_back(std::move(templateSystem));

  // replica (t, p) is pinned at temperature T_t and pressure P_p, with its own random-number stream
  randoms.reserve(numberOfReplicas);
  for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
  {
    for (std::size_t pressureIndex = 0; pressureIndex < numberOfPressures; ++pressureIndex)
    {
      const std::size_t replicaId = replicaIndex(temperatureIndex, pressureIndex);
      System& system = systems[replicaId];
      const double T = temperatures[temperatureIndex];
      const double P = pressures[pressureIndex];

      system.temperature = T;
      system.beta = 1.0 / (Units::KB * T);

      system.input_pressure = P;
      system.pressure = P / Units::PressureConversionFactor;
      system.input_pressureTensorDiagonal = double3(system.input_pressure, system.input_pressure,
                                                    system.input_pressure);
      system.pressureTensorDiagonal = double3(system.pressure, system.pressure, system.pressure);

      // temperature-dependent potentials (Feynman-Hibbs) derive pair coefficients, shifts and
      // tail-corrections from the temperature
      if (system.forceField.temperature != T)
      {
        system.forceField.temperature = T;
        system.forceField.preComputeDerivedParameters();
        system.forceField.preComputePotentialShift();
        system.forceField.preComputeTailCorrection();
      }

      // convert the pressure to per-component fugacities at this grid point: the fugacity
      // coefficients are recomputed with the Peng-Robinson equation of state at (T_t, P_p)
      // (an explicitly given 'FugacityCoefficient' would only be valid at one state point)
      for (Component& component : system.components)
      {
        // A given coefficient is kept on a single state point, where it is unambiguous (as ParallelTMMC does on
        // a single temperature), and for a component without critical constants, which has no Peng-Robinson
        // of its own to take another one from: the given one is then the same at every state point.
        // A coefficient that was not given is always computed again. A component without critical constants
        // used to keep the one it had, which is not the ideal gas's one when another component of the mixture
        // has critical constants: the mixture rule gives it a coefficient that depends on the temperature and
        // the pressure, and the one of the state point of the input was used on the whole grid.
        const bool hasCriticalConstants =
            EquationOfState::hasCriticalConstants(component.criticalTemperature, component.criticalPressure);
        if (component.fugacityCoefficientGiven && (numberOfReplicas == 1uz || !hasCriticalConstants))
        {
          continue;
        }
        component.fugacityCoefficient = std::nullopt;
      }
      system.equationOfState = EquationOfState(EquationOfState::Type::PengRobinson,
                                               EquationOfState::MixingRules::VanDerWaals, T, P, system.simulationBox,
                                               system.heliumVoidFraction, system.components);
      // the log partition functions given as species, at the replica temperature
      for (Component& component : system.components) component.updateLnPartitionFunction(T);

      randoms.emplace_back(random.seed + replicaId + 1);
    }
  }

  // what belongs to the temperature of each replica: the conformations of the isolated molecules, the ideal-gas
  // Rosenbluth weight of a flexible molecule and the normalization that lets configurations with different molecule
  // counts be exchanged between temperatures
  Preparation::prepareReplicas(systems, {.ladderTemperatures = temperatures});

  stepsPerReplica.assign(numberOfReplicas, 0uz);
  swapAttemptsPerTemperaturePair.assign(numberOfTemperatures > 0uz ? numberOfTemperatures - 1uz : 0uz, 0uz);
  swapAcceptedPerTemperaturePair.assign(numberOfTemperatures > 0uz ? numberOfTemperatures - 1uz : 0uz, 0uz);
  swapAttemptsPerPressurePair.assign(numberOfPressures > 0uz ? numberOfPressures - 1uz : 0uz, 0uz);
  swapAcceptedPerPressurePair.assign(numberOfPressures > 0uz ? numberOfPressures - 1uz : 0uz, 0uz);
}

void HyperParallelTempering::run()
{
  setup();
  runStage(SimulationStage::PreInitialization, numberOfPreInitializationCycles);
  runStage(SimulationStage::Initialization, numberOfInitializationCycles);
  runStage(SimulationStage::Equilibration, numberOfEquilibrationCycles);
  runStage(SimulationStage::Production, numberOfProductionCycles);
  output();
}

void HyperParallelTempering::setup()
{
  System::requireWithoutMBX(systems, "HyperParallelTempering");
  for (System& system : systems)
  {
    InputReader::validateElectrostatics(system, InputReader::SimulationType::HyperParallelTempering);
    if (const std::optional<std::string> reason = system.timeCorrelationReplicaExchangeReason(systems.size() > 1))
      throw std::runtime_error(std::format("HyperParallelTempering: {}\n", reason.value()));
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);
  }

  std::filesystem::create_directories("output");

  // on a binary-restart resume append to the existing output files (and skip re-printing the
  // headers) so each log continues where the interrupted run left off
  const bool resumedFromBinaryRestart = simulationStage != SimulationStage::Uninitialized;
  stream.open("output/output.hyper_parallel_tempering.txt", resumedFromBinaryRestart ? std::ios::app : std::ios::out);
  outputJsonFileName = "output/output.hyper_parallel_tempering.json";

  const System& front = systems.front();
  if (!resumedFromBinaryRestart)
  {
    std::print(stream, "{}", front.writeOutputHeader());
    std::print(stream, "Random seed: {}\n\n", random.seed);
    std::print(stream, "{}\n", HardwareInfo::writeInfo());
    std::print(stream, "{}", Units::printStatus());

    std::print(stream, "Hyper-parallel tempering\n");
    std::print(stream, "========================================================================================================================\n\n");
    std::print(stream, "Number of temperatures:                      {}\n", numberOfTemperatures);
    std::print(stream, "Number of pressures:                         {}\n", numberOfPressures);
    std::print(stream, "Number of replicas / threads:                {}\n", numberOfReplicas);
    std::string temperatureLadder;
    for (double T : temperatures) temperatureLadder += std::format("{} ", T);
    std::print(stream, "{}",
               wrapText(temperatureLadder + "[K]", "Temperature ladder:                          ",
                        std::string(45, ' ')));
    std::string pressureLadder;
    for (double P : pressures) pressureLadder += std::format("{} ", P);
    std::print(stream, "{}",
               wrapText(pressureLadder + "[Pa]", "Pressure ladder:                             ",
                        std::string(45, ' ')));
    if (parallelTemperingSwapEvery == 0uz)
    {
      std::print(stream, "Configuration swaps:                         disabled\n\n");
    }
    else
    {
      std::print(stream, "Configuration-swap sweep every:              {} cycles\n", parallelTemperingSwapEvery);
      std::print(stream, "  (sweeps alternate between the temperature and the pressure direction of the grid)\n\n");
    }

    std::print(stream, "Replica grid: replica (t, p) = t * {} + p, fugacity coefficients from Peng-Robinson\n",
               numberOfPressures);
    std::print(stream, "    replica    temperature [K]    pressure [Pa]\n");
    std::print(stream, "    ------------------------------------------------\n");
    for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
    {
      for (std::size_t pressureIndex = 0; pressureIndex < numberOfPressures; ++pressureIndex)
      {
        const std::size_t replicaId = replicaIndex(temperatureIndex, pressureIndex);
        std::print(stream, "    {:7d}    {:15.4f}    {:13.5e}\n", replicaId, temperatures[temperatureIndex],
                   pressures[pressureIndex]);
      }
    }
    std::print(stream, "\n");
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
  outputJson["initialization"]["pressures"] = pressures;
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
    replicaStreams.emplace_back(std::format("output/output_{}_{}.hyper_parallel_tempering.r{}.txt", system.temperature,
                                            system.input_pressure, replicaId),
                                resumedFromBinaryRestart ? std::ios::app : std::ios::out);
    replicaJsonFileNames.emplace_back(std::format("output/output_{}_{}.hyper_parallel_tempering.r{}.json",
                                                  system.temperature, system.input_pressure, replicaId));

    if (!resumedFromBinaryRestart)
    {
      std::ostream replicaStream(replicaStreams[replicaId].rdbuf());
      std::print(replicaStream, "{}", system.writeOutputHeader());
      std::print(replicaStream, "Hyper-parallel tempering: replica {} of {} (temperature {} [K], pressure {} [Pa])\n",
                 replicaId, numberOfReplicas, system.temperature, system.input_pressure);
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
      replicaJsons[replicaId]["pressure"] = system.input_pressure;
      replicaJsons[replicaId]["initialization"]["initialConditions"] = system.jsonSystemStatus();
      replicaJsons[replicaId]["initialization"]["components"] = system.jsonComponentStatus();
    }

    std::ofstream replicaJson(replicaJsonFileNames[replicaId]);
    replicaJson << replicaJsons[replicaId].dump(4);
  }

  // interpolation grids are computed once and shared (copied) between the replicas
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

void HyperParallelTempering::performReplicaCycle(std::size_t replicaId, SimulationStage stage,
                                                 std::size_t currentBlock)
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

void HyperParallelTempering::performSwapSweep(SimulationStage stage, std::size_t numberOfCycles) noexcept
{
  // the replicas keep their (temperature, pressure) state points; the configurations migrate
  // through the grid. Sweeps alternate between the temperature direction and the pressure
  // direction; within a direction the pairing offset alternates between visits, so a configuration
  // can traverse the whole grid.
  bool temperatureDirection = (swapSweeps % 2uz == 0uz);
  if (temperatureDirection && numberOfTemperatures < 2uz) temperatureDirection = false;
  if (!temperatureDirection && numberOfPressures < 2uz) temperatureDirection = true;
  // A direction of the grid is visited every other sweep, the only direction of a ladder (one temperature or one
  // pressure) at every sweep: there the offset changes with every sweep, as in ParallelTempering. Halved as on the
  // grid, each pairing was used twice in a row, and a configuration moved along the ladder half as often.
  const bool grid = numberOfTemperatures >= 2uz && numberOfPressures >= 2uz;
  // (two state points in the direction of this sweep are one pair, at offset zero: with the offset alternating
  // every second visit of the direction paired nothing)
  const std::size_t offset = (temperatureDirection ? numberOfTemperatures : numberOfPressures) > 2uz
                                 ? (grid ? swapSweeps / 2uz : swapSweeps) % 2uz
                                 : 0uz;

  if (temperatureDirection)
  {
    for (std::size_t pressureIndex = 0; pressureIndex < numberOfPressures; ++pressureIndex)
    {
      for (std::size_t temperatureIndex = offset; temperatureIndex + 1 < numberOfTemperatures; temperatureIndex += 2uz)
      {
        ++swapAttempts;
        ++swapAttemptsPerTemperaturePair[temperatureIndex];
        if (MC_Moves::ParallelTemperingSwap(random, systems[replicaIndex(temperatureIndex, pressureIndex)],
                                            systems[replicaIndex(temperatureIndex + 1, pressureIndex)])
                .has_value())
        {
          excessPressureIsStale[replicaIndex(temperatureIndex, pressureIndex)] = 1u;
          excessPressureIsStale[replicaIndex(temperatureIndex + 1, pressureIndex)] = 1u;
          ++swapAccepted;
          ++swapAcceptedPerTemperaturePair[temperatureIndex];
        }
      }
    }
  }
  else
  {
    for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
    {
      for (std::size_t pressureIndex = offset; pressureIndex + 1 < numberOfPressures; pressureIndex += 2uz)
      {
        ++swapAttempts;
        ++swapAttemptsPerPressurePair[pressureIndex];
        if (MC_Moves::ParallelTemperingSwap(random, systems[replicaIndex(temperatureIndex, pressureIndex)],
                                            systems[replicaIndex(temperatureIndex, pressureIndex + 1)])
                .has_value())
        {
          excessPressureIsStale[replicaIndex(temperatureIndex, pressureIndex)] = 1u;
          excessPressureIsStale[replicaIndex(temperatureIndex, pressureIndex + 1)] = 1u;
          ++swapAccepted;
          ++swapAcceptedPerPressurePair[pressureIndex];
        }
      }
    }
  }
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
    {
      std::scoped_lock lock(outputMutex);
      std::print(stream, "Hyper-parallel-tempering sweep {} ({}, cycle {} of {}): accepted {}/{} ({:.2f}%)\n",
                 swapSweeps, stageName, cycle, numberOfCycles, swapAccepted, swapAttempts,
                 100.0 * static_cast<double>(swapAccepted) / static_cast<double>(std::max(1uz, swapAttempts)));
      std::flush(stream);
    }

    // running snapshot of the assembled adsorption isotherms: all worker threads are parked on
    // the barrier, so reading the per-replica loading averages is race-free
    if (stage == SimulationStage::Production)
    {
      writeIsothermSnapshot();
    }
  }
}

void HyperParallelTempering::runStage(SimulationStage stage, std::size_t numberOfCycles)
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

void HyperParallelTempering::output()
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

  // final assembled adsorption isotherms (also covers runs with the swaps disabled)
  writeIsothermSnapshot();

  std::print(stream, "Energy drift per replica\n");
  std::print(stream, "========================================================================================================================\n\n");
  for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
  {
    const RunningEnergy drift = systems[replicaId].runningEnergies - recomputed[replicaId];
    std::print(stream, "    replica {:4d} (temperature {:10.4f} [K], pressure {:13.5e} [Pa]): drift {: .6e} [K]\n",
               replicaId, systems[replicaId].temperature, systems[replicaId].input_pressure,
               Units::EnergyToKelvin * drift.potentialEnergy());
  }
  std::print(stream, "\n\n");

  std::print(stream, "Production run counting of the MC moves summed over replicas and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", countTotal.writeMCMoveStatistics(numberOfSteps));
  std::print(stream, "\n\n");

  std::print(stream, "Hyper-parallel-tempering swap statistics\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "    sweeps:    {}\n", swapSweeps);
  std::print(stream, "    attempts:  {}\n", swapAttempts);
  std::print(stream, "    accepted:  {} ({:.4f} %)\n\n", swapAccepted,
             100.0 * static_cast<double>(swapAccepted) / static_cast<double>(std::max(1uz, swapAttempts)));

  // low acceptance for a particular pair marks a bottleneck in the grid (configurations cannot
  // migrate past it); consider a denser ladder around such a pair
  if (numberOfTemperatures > 1uz)
  {
    std::print(stream, "    temperature direction (aggregated over the pressures)\n");
    std::print(stream, "    pair (indices)     temperature [K]           attempts    accepted    acceptance\n");
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t temperatureIndex = 0; temperatureIndex + 1 < numberOfTemperatures; ++temperatureIndex)
    {
      std::print(stream, "    {:4d} - {:<4d}   {:10.4f} - {:<10.4f}   {:9d}   {:9d}    {:8.4f} %\n", temperatureIndex,
                 temperatureIndex + 1, temperatures[temperatureIndex], temperatures[temperatureIndex + 1],
                 swapAttemptsPerTemperaturePair[temperatureIndex], swapAcceptedPerTemperaturePair[temperatureIndex],
                 100.0 * static_cast<double>(swapAcceptedPerTemperaturePair[temperatureIndex]) /
                     static_cast<double>(std::max(1uz, swapAttemptsPerTemperaturePair[temperatureIndex])));
    }
    std::print(stream, "\n");
  }
  if (numberOfPressures > 1uz)
  {
    std::print(stream, "    pressure direction (aggregated over the temperatures)\n");
    std::print(stream, "    pair (indices)     pressure [Pa]                 attempts    accepted    acceptance\n");
    std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t pressureIndex = 0; pressureIndex + 1 < numberOfPressures; ++pressureIndex)
    {
      std::print(stream, "    {:4d} - {:<4d}   {:12.5e} - {:<12.5e}   {:9d}   {:9d}    {:8.4f} %\n", pressureIndex,
                 pressureIndex + 1, pressures[pressureIndex], pressures[pressureIndex + 1],
                 swapAttemptsPerPressurePair[pressureIndex], swapAcceptedPerPressurePair[pressureIndex],
                 100.0 * static_cast<double>(swapAcceptedPerPressurePair[pressureIndex]) /
                     static_cast<double>(std::max(1uz, swapAttemptsPerPressurePair[pressureIndex])));
    }
    std::print(stream, "\n");
  }
  std::print(stream, "\n");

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
  outputJson["output"]["hyperParallelTempering"]["sweeps"] = swapSweeps;
  outputJson["output"]["hyperParallelTempering"]["attempts"] = swapAttempts;
  outputJson["output"]["hyperParallelTempering"]["accepted"] = swapAccepted;
  outputJson["output"]["hyperParallelTempering"]["attemptsPerTemperaturePair"] = swapAttemptsPerTemperaturePair;
  outputJson["output"]["hyperParallelTempering"]["acceptedPerTemperaturePair"] = swapAcceptedPerTemperaturePair;
  outputJson["output"]["hyperParallelTempering"]["attemptsPerPressurePair"] = swapAttemptsPerPressurePair;
  outputJson["output"]["hyperParallelTempering"]["acceptedPerPressurePair"] = swapAcceptedPerPressurePair;
  outputJson["output"]["cpuTimings"]["preInitialization"] = totalPreInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["initialization"] = totalInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["equilibration"] = totalEquilibrationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["production"] = totalProductionSimulationTime.count();
  outputJson["output"]["cpuTimings"]["total"] = totalSimulationTime.count();

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);
}

void HyperParallelTempering::writeIsothermSnapshot() const
{
  // one isotherm file per temperature: every replica along the pressure ladder contributes one
  // point, so the whole isotherm is assembled from the per-replica block averages
  for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
  {
    std::ofstream isotherm(std::format("output/isotherm_{}.hyper_parallel_tempering.txt",
                                       temperatures[temperatureIndex]),
                           std::ios::trunc);

    std::print(isotherm, "# Hyper-parallel tempering: adsorption isotherm at {} [K]\n",
               temperatures[temperatureIndex]);
    std::print(isotherm, "# one block per component (gnuplot 'index'), rows ordered by increasing pressure\n");
    std::print(isotherm, "# errors are the block confidence-interval errors (zero until three blocks are filled)\n");
    std::print(isotherm, "# column 1: fugacity [Pa]\n");
    std::print(isotherm, "# column 2, 3: absolute loading, error [molecules/cell]\n");
    std::print(isotherm, "# column 4, 5: absolute loading, error [molecules/unit-cell]\n");
    std::print(isotherm, "# column 6, 7: absolute loading, error [mol/kg-framework]\n");
    std::print(isotherm, "# column 8, 9: absolute loading, error [mg/g-framework]\n");
    std::print(isotherm, "# column 10: pressure [Pa]\n");

    const System& front = systems[replicaIndex(temperatureIndex, 0)];
    for (std::size_t componentId = 0; componentId < front.components.size(); ++componentId)
    {
      std::print(isotherm, "\n\n# component {} ({})\n", componentId, front.components[componentId].name);

      for (std::size_t pressureIndex = 0; pressureIndex < numberOfPressures; ++pressureIndex)
      {
        const System& system = systems[replicaIndex(temperatureIndex, pressureIndex)];
        const Component& component = system.components[componentId];

        const double fugacity =
            component.molFraction * component.fugacityCoefficient.value_or(1.0) * system.input_pressure;

        const auto [loadingAverage, loadingError] = system.averageLoadings.average();
        const double moleculesPerCell = loadingAverage.numberOfMolecules[componentId];
        const double moleculesPerCellError = loadingError.numberOfMolecules[componentId];

        // without a framework the per-unit-cell and per-framework-mass units are not defined
        double toMoleculesPerUnitCell = 1.0;
        double toMolePerKg = 0.0;
        double toMgPerG = 0.0;
        if (system.framework.has_value())
        {
          const int3 numberOfUnitCells = system.framework->numberOfUnitCells;
          toMoleculesPerUnitCell =
              1.0 / static_cast<double>(numberOfUnitCells.x * numberOfUnitCells.y * numberOfUnitCells.z);
          // (a framework without mass has no loading per kg, see System::frameworkMass)
          if (const std::optional<double> frameworkMass = system.frameworkMass(); frameworkMass.has_value())
          {
            toMolePerKg = 1000.0 / frameworkMass.value();
            toMgPerG = 1000.0 * component.totalMass / frameworkMass.value();
          }
        }

        std::print(isotherm,
                   "{: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e}\n",
                   fugacity, moleculesPerCell, moleculesPerCellError, toMoleculesPerUnitCell * moleculesPerCell,
                   toMoleculesPerUnitCell * moleculesPerCellError, toMolePerKg * moleculesPerCell,
                   toMolePerKg * moleculesPerCellError, toMgPerG * moleculesPerCell,
                   toMgPerG * moleculesPerCellError, system.input_pressure);
      }
    }
  }
}

void HyperParallelTempering::writeReplicaFinalReports(std::vector<RunningEnergy>& recomputed)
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

void HyperParallelTempering::writeBinaryRestartFile(std::size_t cyclesCompleted) noexcept
{
  cyclesCompletedThisStage = cyclesCompleted;

  ::writeBinaryRestartFile(*this);
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const HyperParallelTempering& hpt)
{
  archive << hpt.versionNumber;

  archive << hpt.random;

  archive << hpt.numberOfProductionCycles;
  archive << hpt.numberOfPreInitializationCycles;
  archive << hpt.numberOfInitializationCycles;
  archive << hpt.numberOfEquilibrationCycles;

  archive << hpt.printEvery;
  archive << hpt.optimizeMCMovesEvery;
  archive << hpt.rescaleWangLandauEvery;
  archive << hpt.writeBinaryRestartEvery;

  archive << hpt.numberOfBlocks;
  archive << hpt.parallelTemperingSwapEvery;

  archive << hpt.simulationStage;
  archive << hpt.cyclesCompletedThisStage;

  archive << hpt.temperatures;
  archive << hpt.pressures;
  archive << hpt.numberOfTemperatures;
  archive << hpt.numberOfPressures;
  archive << hpt.numberOfReplicas;
  archive << hpt.systems;
  archive << hpt.randoms;

  archive << hpt.stepsPerReplica;
  archive << hpt.absoluteCycleOffset;

  archive << hpt.swapSweeps;
  archive << hpt.sweepsThisStage;
  archive << hpt.swapAttempts;
  archive << hpt.swapAccepted;
  archive << hpt.swapAttemptsPerTemperaturePair;
  archive << hpt.swapAcceptedPerTemperaturePair;
  archive << hpt.swapAttemptsPerPressurePair;
  archive << hpt.swapAcceptedPerPressurePair;

  // the fixed number of steps of a production cycle, per replica
  archive << static_cast<std::uint64_t>(hpt.productionCycleLengths.size());
  for (const ProductionCycleLength& cycleLength : hpt.productionCycleLengths)
  {
    archive << cycleLength.moleculeCountSum;
    archive << cycleLength.numberOfSamples;
    archive << cycleLength.stepsPerCycle;
    archive << cycleLength.fixed;
  }

  archive << hpt.totalPreInitializationSimulationTime;
  archive << hpt.totalInitializationSimulationTime;
  archive << hpt.totalEquilibrationSimulationTime;
  archive << hpt.totalProductionSimulationTime;
  archive << hpt.totalSimulationTime;
  // the output JSON of every replica, with the initial conditions of the start of the run: rebuilt on a resume, it
  // held the state of the checkpoint under 'initialConditions'
  std::vector<std::string> jsons;
  for (const nlohmann::json& json : hpt.replicaJsons) jsons.push_back(json.dump());
  archive << jsons;

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, HyperParallelTempering& hpt)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > hpt.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'HyperParallelTempering' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> hpt.random;

  archive >> hpt.numberOfProductionCycles;
  archive >> hpt.numberOfPreInitializationCycles;
  archive >> hpt.numberOfInitializationCycles;
  archive >> hpt.numberOfEquilibrationCycles;

  archive >> hpt.printEvery;
  archive >> hpt.optimizeMCMovesEvery;
  archive >> hpt.rescaleWangLandauEvery;
  archive >> hpt.writeBinaryRestartEvery;

  archive >> hpt.numberOfBlocks;
  archive >> hpt.parallelTemperingSwapEvery;

  archive >> hpt.simulationStage;
  archive >> hpt.cyclesCompletedThisStage;

  archive >> hpt.temperatures;
  archive >> hpt.pressures;
  archive >> hpt.numberOfTemperatures;
  archive >> hpt.numberOfPressures;
  archive >> hpt.numberOfReplicas;
  archive >> hpt.systems;
  archive >> hpt.randoms;

  archive >> hpt.stepsPerReplica;
  archive >> hpt.absoluteCycleOffset;

  archive >> hpt.swapSweeps;
  archive >> hpt.sweepsThisStage;
  archive >> hpt.swapAttempts;
  archive >> hpt.swapAccepted;
  archive >> hpt.swapAttemptsPerTemperaturePair;
  archive >> hpt.swapAcceptedPerTemperaturePair;
  archive >> hpt.swapAttemptsPerPressurePair;
  archive >> hpt.swapAcceptedPerPressurePair;

  std::uint64_t numberOfCycleLengths{0};
  archive >> numberOfCycleLengths;
  hpt.productionCycleLengths.clear();
  hpt.productionCycleLengths.resize(numberOfCycleLengths);
  for (ProductionCycleLength& cycleLength : hpt.productionCycleLengths)
  {
    archive >> cycleLength.moleculeCountSum;
    archive >> cycleLength.numberOfSamples;
    archive >> cycleLength.stepsPerCycle;
    archive >> cycleLength.fixed;
  }

  archive >> hpt.totalPreInitializationSimulationTime;
  archive >> hpt.totalInitializationSimulationTime;
  archive >> hpt.totalEquilibrationSimulationTime;
  archive >> hpt.totalProductionSimulationTime;
  archive >> hpt.totalSimulationTime;
  std::vector<std::string> jsons;
  archive >> jsons;
  hpt.replicaJsons.clear();
  for (const std::string& json : jsons) hpt.replicaJsons.push_back(nlohmann::json::parse(json));


  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error("HyperParallelTempering: error in binary restart\n");
  }

  return archive;
}
