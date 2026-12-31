module;

module parallel_thermodynamic_integration;

import std;

import stringutils;
import hardware_info;
import archive;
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
import mc_moves_move_types;
import mc_moves;
import system_preparation;
import mc_moves_cputime;
import mc_moves_statistics;
import mc_moves_lambda_exchange;
import json;

ParallelThermodynamicIntegration::ParallelThermodynamicIntegration(InputReader& reader)
    : random(reader.randomSeed),
      numberOfProductionCycles(reader.numberOfProductionCycles),
      numberOfInitializationCycles(reader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(reader.numberOfEquilibrationCycles),
      printEvery(std::max(1uz, reader.printEvery)),
      optimizeMCMovesEvery(std::max(1uz, reader.optimizeMCMovesEvery)),
      writeBinaryRestartEvery(reader.writeBinaryRestartEvery),
      numberOfBlocks(reader.numberOfBlocks),
      numberOfLambdaBins(reader.numberOfLambdaBins),
      lambdaExchangeEvery(reader.lambdaExchangeEvery)
{
  if (numberOfLambdaBins < 2)
  {
    throw std::runtime_error("[ParallelThermodynamicIntegration]: 'NumberOfLambdaBins' must be at least 2\n");
  }

  // the single declared system is replicated into one replica per lambda-bin
  System templateSystem = std::move(reader.systems.front());
  reader.systems.clear();

  for (std::size_t componentId = 0; componentId < templateSystem.components.size(); ++componentId)
  {
    if (templateSystem.components[componentId].fixedLambdaBin.has_value())
    {
      tiComponentId = componentId;
    }
  }

  systems.reserve(numberOfLambdaBins);
  for (std::size_t replicaId = 0; replicaId + 1 < numberOfLambdaBins; ++replicaId)
  {
    systems.push_back(templateSystem);
  }
  systems.push_back(std::move(templateSystem));

  // replica k starts pinned at lambda-bin k, with its own random-number stream
  randoms.reserve(numberOfLambdaBins);
  for (std::size_t replicaId = 0; replicaId < numberOfLambdaBins; ++replicaId)
  {
    systems[replicaId].components[tiComponentId].fixedLambdaBin = replicaId;
    systems[replicaId].initializeFixedLambdaFractionalMolecules();
    // re-pinning changed the scaling of the fractional molecule(s); refresh the effective
    // pseudo-atom counts used by the aggregated tail-correction accounting
    systems[replicaId].computeTailCorrectionCounts();

    randoms.emplace_back(random.seed + replicaId + 1);
  }

  stepsPerReplica.assign(numberOfLambdaBins, 0uz);
  exchangeAttemptsPerPair.assign(numberOfLambdaBins - 1uz, 0uz);
  exchangeAcceptedPerPair.assign(numberOfLambdaBins - 1uz, 0uz);
}

void ParallelThermodynamicIntegration::run()
{
  setup();
  runStage(SimulationStage::Initialization, numberOfInitializationCycles);
  runStage(SimulationStage::Equilibration, numberOfEquilibrationCycles);
  runStage(SimulationStage::Production, numberOfProductionCycles);
  output();
}

void ParallelThermodynamicIntegration::setup()
{
  System::requireWithoutMBX(systems, "ParallelThermodynamicIntegration");
  System::requireWithoutLambdaMoves(systems, "ParallelThermodynamicIntegration");
  for (System& system : systems)
  {
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);
    InputReader::validateElectrostatics(system, InputReader::SimulationType::ParallelThermodynamicIntegration);

    // every replica carries its own fractional molecule(s), pinned at its lambda
    system.setContainsTheFractionalMolecules(true);

    // The time-correlation properties stay with the replica while the lambda exchange moves its trajectory on,
    // and each replica follows its pinned fractional molecule as a molecule of the ensemble (the input reader
    // refuses them; systems built in code are held here).
    if (const std::optional<std::string> reason = system.timeCorrelationUnsupportedReason(true))
    {
      throw std::runtime_error(std::format("[Parallel thermodynamic integration]: {}\n", *reason));
    }
  }

  // what the moves need worked out before the first cycle: the ideal-gas Rosenbluth weight of the flexible molecules
  // that are inserted, deleted or probed with configurational bias and were given none
  // (a resumed run has them in its restart file)
  if (simulationStage == SimulationStage::Uninitialized) Preparation::prepareSystems(systems);

  std::filesystem::create_directories("output");

  // on a binary-restart resume append to the existing output files (and skip re-printing the
  // headers) so each log continues where the interrupted run left off
  const bool resumedFromBinaryRestart = simulationStage != SimulationStage::Uninitialized;
  const System& front = systems.front();
  std::string fileNameString =
      std::format("output/output_{}_{}.parallel_ti.txt", front.temperature, front.input_pressure);
  stream.open(fileNameString, resumedFromBinaryRestart ? std::ios::app : std::ios::out);
  outputJsonFileName = std::format("output/output_{}_{}.parallel_ti.json", front.temperature, front.input_pressure);
  dudlambdaFileName = std::format("output/dudlambda_{}_{}.parallel_ti.txt", front.temperature, front.input_pressure);

  if (!resumedFromBinaryRestart)
  {
    std::print(stream, "{}", front.writeOutputHeader());
    std::print(stream, "Random seed: {}\n\n", random.seed);
    std::print(stream, "{}\n", HardwareInfo::writeInfo());
    std::print(stream, "{}", Units::printStatus());

    std::print(stream, "Parallel thermodynamic integration\n");
    std::print(stream, "========================================================================================================================\n\n");
    std::print(stream, "Number of lambda-bins / replicas / threads: {}\n", numberOfLambdaBins);
    std::print(stream, "Pinned component:                           {} ({})\n", tiComponentId,
               front.components[tiComponentId].name);
    if (lambdaExchangeEvery == 0uz)
    {
      std::print(stream, "Lambda-exchange:                            disabled\n\n");
    }
    else
    {
      std::print(stream, "Lambda-exchange sweep every:                {} cycles\n\n", lambdaExchangeEvery);
    }

    std::print(stream, "{}", front.writeSystemStatus());
    std::print(stream, "{}", front.forceField.printPseudoAtomStatus());
    std::print(stream, "{}", front.forceField.printForceFieldStatus());
    std::print(stream, "{}", front.writeComponentStatus());
    std::print(stream, "{}", front.writeNumberOfPseudoAtoms());
  }

#ifdef VERSION
#define QUOTE(str) #str
#define EXPAND_AND_QUOTE(str) QUOTE(str)
#endif
  // the header and the initial conditions of the run are those of its start: a resumed run has them from the
  // binary restart (they used to be written again from the state the restart was taken in)
  if (!resumedFromBinaryRestart)
  {
#ifdef VERSION
    outputJson["version"] = EXPAND_AND_QUOTE(VERSION);
#endif
    outputJson["seed"] = random.seed;
    outputJson["initialization"]["hardwareInfo"] = HardwareInfo::jsonInfo();
    outputJson["initialization"]["units"] = Units::jsonStatus();
    outputJson["initialization"]["initialConditions"] = front.jsonSystemStatus();
    outputJson["initialization"]["forceField"] = front.forceField.jsonForceFieldStatus();
    outputJson["initialization"]["forceField"]["pseudoAtoms"] = front.forceField.jsonPseudoAtomStatus();
    outputJson["initialization"]["components"] = front.jsonComponentStatus();
    outputJson["initialization"]["numberOfLambdaBins"] = numberOfLambdaBins;
    outputJson["initialization"]["lambdaExchangeEvery"] = lambdaExchangeEvery;
  }

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);

  // per-replica output files: each worker thread writes exclusively to its own stream
  replicaStreams.reserve(numberOfLambdaBins);
  replicaJsonFileNames.reserve(numberOfLambdaBins);
  replicaJsons.resize(numberOfLambdaBins);
  for (std::size_t replicaId = 0; replicaId < numberOfLambdaBins; ++replicaId)
  {
    const System& system = systems[replicaId];
    replicaStreams.emplace_back(
        std::format("output/output_{}_{}.parallel_ti.r{}.txt", system.temperature, system.input_pressure, replicaId),
        resumedFromBinaryRestart ? std::ios::app : std::ios::out);
    replicaJsonFileNames.emplace_back(
        std::format("output/output_{}_{}.parallel_ti.r{}.json", system.temperature, system.input_pressure, replicaId));

    if (!resumedFromBinaryRestart)
    {
      std::ostream replicaStream(replicaStreams[replicaId].rdbuf());
      std::print(replicaStream, "{}", system.writeOutputHeader());
      std::print(replicaStream, "Parallel thermodynamic integration: replica {} of {} (starting at lambda-bin {})\n",
                 replicaId, numberOfLambdaBins, replicaId);
      std::print(replicaStream, "Random seed of this replica: {}\n\n", randoms[replicaId].seed);
      std::print(replicaStream, "{}\n", HardwareInfo::writeInfo());
      std::print(replicaStream, "{}", Units::printStatus());
      std::print(replicaStream, "{}", system.writeSystemStatus());
      std::print(replicaStream, "{}", system.forceField.printPseudoAtomStatus());
      std::print(replicaStream, "{}", system.forceField.printForceFieldStatus());
      std::print(replicaStream, "{}", system.writeComponentStatus());
      std::print(replicaStream, "{}", system.writeNumberOfPseudoAtoms());
    }

    if (!resumedFromBinaryRestart)
    {
#ifdef VERSION
      replicaJsons[replicaId]["version"] = EXPAND_AND_QUOTE(VERSION);
#endif
      replicaJsons[replicaId]["seed"] = randoms[replicaId].seed;
      replicaJsons[replicaId]["replicaId"] = replicaId;
      replicaJsons[replicaId]["startingLambdaBin"] = replicaId;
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
    // The two kinds of interpolation grid were copied here by hand, and the maps of the energy-biased insertion,
    // which the first replica builds with its framework grids, were not: the other replicas proposed their
    // insertions uniformly, without a word, where 'UseEnergyBias' was asked for. (The replicas are one system at
    // one temperature, at different coupling strengths of a component: everything is shared.)
    systems[replicaId].shareOrCreateInterpolationGrids(systems.front(), stream);
  }
}

void ParallelThermodynamicIntegration::performReplicaCycle(std::size_t replicaId, SimulationStage stage,
                                                           std::size_t currentBlock)
{
  System& system = systems[replicaId];
  RandomNumber& rng = randoms[replicaId];

  // every replica owns its own fractional molecule(s); the Gibbs-style moves that could relocate
  // the fractional molecule between systems are not enabled in this driver
  std::size_t fractionalMoleculeSystem = 0uz;

  // A production cycle has a fixed number of steps: a length that follows the live molecule count of the replica
  // biases the cycle-sampled averages when a bath exchanges molecules, and the lambda exchanges at the cycle
  // boundaries then no longer leave the joint distribution of the replicas invariant (see
  // 'ProductionCycleLength'). The length is fixed before the worker threads of the production stage start.
  const std::size_t numberOfStepsPerCycle =
      (stage == SimulationStage::Production && productionCycleLength.fixed)
          ? productionCycleLength.stepsPerCycle
          : ProductionCycleLength::adaptive(system.numberOfMolecules(), system.numerOfAdsorbateComponents());

  for (std::size_t j = 0uz; j != numberOfStepsPerCycle; ++j)
  {
    std::size_t selectedComponent = system.randomComponent(rng);

    // the pinned lambda-bin only changes through the lambda-exchange between replicas: no
    // lambda-changing moves are enabled and no Wang-Landau biasing is needed
    switch (stage)
    {
      case SimulationStage::Uninitialized:
        break;
      case SimulationStage::Initialization:
        MC_Moves::performRandomMoveInitialization(rng, system, system, selectedComponent, fractionalMoleculeSystem);
        break;
      case SimulationStage::Equilibration:
        MC_Moves::performRandomMoveEquilibration(rng, system, system, selectedComponent, fractionalMoleculeSystem);
        break;
      case SimulationStage::Production:
        MC_Moves::performRandomMoveProduction(rng, system, system, selectedComponent, fractionalMoleculeSystem,
                                              currentBlock);
        ++stepsPerReplica[replicaId];
        break;
    }

    system.components[selectedComponent].lambdaGC.sampleOccupancy(system.gcFractionalMoleculeIsActive(selectedComponent));
    // pinned pair- and group-swap lambda histograms
    system.pairSwapLambdaSampleOccupancy();
  }
}

void ParallelThermodynamicIntegration::performLambdaExchangeSweep(SimulationStage stage,
                                                                  std::size_t numberOfCycles) noexcept
{
  // exchanges migrate the lambda values over the replicas: pair the replicas that currently hold
  // neighboring lambda-bins, alternating the pairing offset between sweeps
  std::vector<std::size_t> replicaAtBin(numberOfLambdaBins);
  for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
  {
    replicaAtBin[systems[replicaId].components[tiComponentId].fixedLambdaBin.value()] = replicaId;
  }

  // (two lambda-bins are one pair, at offset zero: with the offset alternating every second sweep paired nothing)
  const std::size_t offset = numberOfLambdaBins > 2uz ? exchangeSweeps % 2uz : 0uz;
  for (std::size_t bin = offset; bin + 1 < numberOfLambdaBins; bin += 2uz)
  {
    ++exchangeAttempts;
    ++exchangeAttemptsPerPair[bin];
    if (MC_Moves::LambdaExchange(random, systems[replicaAtBin[bin]], systems[replicaAtBin[bin + 1]]).has_value())
    {
      ++exchangeAccepted;
      ++exchangeAcceptedPerPair[bin];
      // The exchange moved the lambdas between the two replicas and left the configurations where they were. The
      // ensemble averages are those of a lambda, not of the walk of a replica through the lambdas: they go with
      // the lambda, so that the averages a replica reports are the averages of the lambda-bin it holds.
      systems[replicaAtBin[bin]].swapEnsembleAverages(systems[replicaAtBin[bin + 1]]);
    }
  }
  ++exchangeSweeps;
  ++sweepsThisStage;

  // progress report: all worker threads are parked on the barrier, so this is race-free
  const std::size_t printSweeps = std::max(1uz, printEvery / std::max(1uz, lambdaExchangeEvery));
  if (sweepsThisStage % printSweeps == 0uz)
  {
    const std::string_view stageName = (stage == SimulationStage::Initialization) ? "initialization"
                                       : (stage == SimulationStage::Equilibration) ? "equilibration"
                                                                                   : "production";
    const std::size_t cycle = std::min(sweepsThisStage * lambdaExchangeEvery, numberOfCycles);
    {
      std::scoped_lock lock(outputMutex);
      std::print(stream, "Lambda-exchange sweep {} ({}, cycle {} of {}): accepted {}/{} ({:.2f}%)\n", exchangeSweeps,
                 stageName, cycle, numberOfCycles, exchangeAccepted, exchangeAttempts,
                 100.0 * static_cast<double>(exchangeAccepted) / static_cast<double>(std::max(1uz, exchangeAttempts)));
      std::flush(stream);
    }

    if (stage == SimulationStage::Production)
    {
      writeDUdlambdaSnapshot(cycle, numberOfCycles);
    }
  }
}

void ParallelThermodynamicIntegration::runStage(SimulationStage stage, std::size_t numberOfCycles)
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

  if (startCycle == 0uz)
  {
    // serial per-stage preparation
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

          // start production with fresh dU/dlambda accumulators; the occupied bin is kept
          component.lambdaGC.clear();
        }
        // pinned pair- and group-swap lambda histograms
        system.pairSwapLambdaClearBookkeeping();
      }
      std::fill(stepsPerReplica.begin(), stepsPerReplica.end(), 0uz);

      // the number of steps of a production cycle is fixed here, from the mean molecule count of the replicas over
      // the second half of the equilibration (see the barrier completion), or from the current one without it
      const std::size_t totalNumberOfMolecules =
          std::transform_reduce(systems.begin(), systems.end(), 0uz, std::plus<>{},
                                [](const System& system) { return system.numberOfMolecules(); });
      productionCycleLength.fix((totalNumberOfMolecules + systems.size() / 2uz) / systems.size(),
                                systems.front().numerOfAdsorbateComponents());
    }
    if (stage == SimulationStage::Equilibration) productionCycleLength.clear();
    sweepsThisStage = 0uz;
  }
  // a production resumed from a restart file that predates the fixed length fixes it from the counts it resumes with
  if (stage == SimulationStage::Production && !productionCycleLength.fixed)
  {
    const std::size_t totalNumberOfMolecules =
        std::transform_reduce(systems.begin(), systems.end(), 0uz, std::plus<>{},
                              [](const System& system) { return system.numberOfMolecules(); });
    productionCycleLength.fix((totalNumberOfMolecules + systems.size() / 2uz) / systems.size(),
                              systems.front().numerOfAdsorbateComponents());
  }

  {
    std::scoped_lock lock(outputMutex);
    const std::string_view stageName = (stage == SimulationStage::Initialization) ? "Initialization"
                                       : (stage == SimulationStage::Equilibration) ? "Equilibration"
                                                                                   : "Production";
    if (startCycle == 0uz)
    {
      std::print(stream, "\n{} stage: {} cycles on {} replicas/threads\n", stageName, numberOfCycles,
                 numberOfLambdaBins);
    }
    else
    {
      std::print(stream, "\n{} stage: resumed from binary restart at cycle {} of {} on {} replicas/threads\n",
                 stageName, startCycle, numberOfCycles, numberOfLambdaBins);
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

  // one worker thread per replica; the barrier completion performs the lambda-exchange sweeps and
  // writes the periodic binary restart file (all worker threads are parked, so the state is consistent)
  auto onAllArrived = [this, &accumulateStageTime, stage, numberOfCycles]() noexcept
  {
    const std::size_t completedCycles = checkpointCycle.load(std::memory_order_relaxed);
    if (lambdaExchangeEvery != 0uz && completedCycles % lambdaExchangeEvery == 0uz)
    {
      performLambdaExchangeSweep(stage, numberOfCycles);
    }
    // The molecule count of the second half of the equilibration sets the length of a production cycle, as in the
    // other drivers. It was never sampled here: the length came from the count at the single instant the
    // production started. (The replicas are parked, and the samples are in the restart file written below.)
    if (stage == SimulationStage::Equilibration && completedCycles >= numberOfCycles / 2uz)
    {
      const std::size_t totalNumberOfMolecules =
          std::transform_reduce(systems.begin(), systems.end(), 0uz, std::plus<>{},
                                [](const System& system) { return system.numberOfMolecules(); });
      productionCycleLength.sample((totalNumberOfMolecules + systems.size() / 2uz) / systems.size());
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
  std::barrier synchronizationPoint(static_cast<std::ptrdiff_t>(numberOfLambdaBins), onAllArrived);

  // the cycles of the stages before this one, for what is recorded over the cycles of all stages
  const std::size_t firstCycle =
      (stage == SimulationStage::Initialization ? 0uz : numberOfInitializationCycles) +
      (stage == SimulationStage::Production ? numberOfEquilibrationCycles : 0uz);

  {
    std::vector<std::jthread> threads;
    threads.reserve(numberOfLambdaBins);
    for (std::size_t replicaId = 0; replicaId < numberOfLambdaBins; ++replicaId)
    {
      threads.emplace_back(
          [this, replicaId, stage, numberOfCycles, startCycle, firstCycle, &synchronizationPoint]()
          {
            System& system = systems[replicaId];

            // each thread computes the total energies of its own replica
            if (stage == SimulationStage::Initialization)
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

              // The evolution of the number of molecules and of the volume over the cycles of all stages. It was set up
              // by the input reader and never sampled here. It is that of a lambda, as the other sampled properties:
              // the files are named by the lambda-bin the replica holds.
              system.samplePropertiesEvolution(firstCycle + cycle);
              system.writePropertiesEvolution(system.components[tiComponentId].fixedLambdaBin.value(),
                                              firstCycle + cycle);

              if (stage == SimulationStage::Production)
              {
                // the virial of this configuration before it is sampled: sampleProperties adds the current excess
                // pressure to the pressure averages, and computed after it the first cycle sampled no virial and the
                // others an earlier one
                std::optional<std::pair<EnergyStatus, double3x3>> freshPressure{};
                std::chrono::steady_clock::duration freshPressureTime{};
                if (cycle % 10uz == 0uz || cycle % printEvery == 0uz)
                {
                  const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
                  freshPressure = system.computeMolecularPressure();
                  system.currentEnergyStatus = freshPressure->first;
                  system.currentExcessPressureTensor = freshPressure->second / system.simulationBox.volume;
                  freshPressureTime = std::chrono::steady_clock::now() - start;
                }
                // (the pressure is sampled in the cycles its tensor was computed for)
                // (the movie and LAMMPS frames are named by the lambda-bin the replica holds, as the sampled
                // properties below: named by the replica, one file mixed the frames of every lambda it visited)
                system.sampleProperties(system.components[tiComponentId].fixedLambdaBin.value(), estimation.currentBin,
                                        cycle, false, freshPressure.has_value());
                // the force-based RDF needs the full gradients, which the moves leave out: sampled as in MonteCarlo
                if (system.forceBasedRDFSampleDue(cycle)) system.sampleForceBasedRDFWithFullGradients(cycle, estimation.currentBin);

                // energy/pressure averages for the per-replica final report
                if (cycle % 10uz == 0uz || cycle % printEvery == 0uz)
                {
                  const std::pair<EnergyStatus, double3x3> molecularPressure = *freshPressure;

                  system.mc_moves_cputime.energyPressureComputation += freshPressureTime;
                  system.averageEnergies.addSample(estimation.currentBin, molecularPressure.first, system.weight());
                }

                // the sampled properties are those of a lambda (they follow it through the exchanges, see
                // 'performLambdaExchangeSweep'): the files are named by the lambda-bin the replica holds, which
                // one replica holds at a time
                system.writeSampledPropertiesMC(system.components[tiComponentId].fixedLambdaBin.value(), cycle);
              }

              // the step sizes are tuned while the system equilibrates only: an adaptive kernel during production
              // makes the chain depend on its history and breaks detailed balance
              if (stage != SimulationStage::Production && (cycle + 1uz) % optimizeMCMovesEvery == 0uz)
              {
                system.optimizeMCMoves();
              }

              if (cycle % printEvery == 0uz)
              {
                // each thread writes exclusively to its own replica stream: no locking needed
                system.loadings = LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent,
                                              system.simulationBox);

                std::ostream replicaStream(replicaStreams[replicaId].rdbuf());
                switch (stage)
                {
                  case SimulationStage::Initialization:
                    std::print(replicaStream, "{}", system.writeInitializationStatusReport(cycle, numberOfCycles));
                    break;
                  case SimulationStage::Equilibration:
                    std::print(replicaStream, "{}", system.writeEquilibrationStatusReportMC(cycle, numberOfCycles));
                    break;
                  case SimulationStage::Production:
                  {
                    std::string status_line =
                        std::format("Current cycle: {} out of {} (currently at lambda-bin {})\n", cycle,
                                    numberOfCycles, system.components[tiComponentId].fixedLambdaBin.value());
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

              // the only synchronization point between the threads: the lambda-exchange sweep
              // and the periodic binary-restart checkpoint, both performed by the barrier completion
              const bool exchangeDue = lambdaExchangeEvery != 0uz && (cycle + 1uz) % lambdaExchangeEvery == 0uz;
              const bool binaryRestartDue =
                  writeBinaryRestartEvery != 0uz &&
                  ((cycle + 1uz) % writeBinaryRestartEvery == 0uz || cycle + 1uz == numberOfCycles);
              // and a regular check for a shutdown signal (without it a run without exchanges and binary
              // restarts ignored the signal for the whole stage)
              const bool shutdownCheckDue = (cycle + 1uz) % GracefulShutdown::checkEvery == 0uz;
              if (exchangeDue || binaryRestartDue || shutdownCheckDue)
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

  accumulateStageTime();
}

// The unit that the energies of the text output are in: K, and in reduced units the unit of energy itself, where
// "[K]" stood on values in units of epsilon and the lines in kJ/mol repeated them (those are left out there).
// The keys of the JSON output keep their names for the programs that read them, in either unit system.
static std::string energyLabel()
{
  return Units::unitSystem == Units::System::ReducedUnits ? Units::displayedUnitOfEnergyString : std::string("K");
}

// All slots on this path contribute the free energy of their isolated finite-cutoff charges to the integral.
static double isolatedPathEnergy(const System& system, std::size_t driver)
{
  double energy{};
  system.forEachFixedLambdaMolecule(driver, [&](std::size_t member, std::size_t)
                                    { energy += system.isolatedChargeFreeEnergy(member); });
  return energy;
}

// The confidence interval of an integral from those of the blocks, whose spread is about their own mean. About the
// integral of the whole run it was too wide: that one also holds the samples of a block that is left out because it
// has not been at every lambda, and is no linear function of the samples where the path is restricted by blocking
// pockets, so that blocks that agree to the last digit had an error.
static double errorOfBlocks(const std::vector<double>& integrals)
{
  if (integrals.empty()) return 0.0;
  const double mean =
      std::accumulate(integrals.begin(), integrals.end(), 0.0) / static_cast<double>(integrals.size());
  return blockErrorEstimate<double>(integrals, mean);
}

void ParallelThermodynamicIntegration::writeDUdlambdaSnapshot(std::size_t cycle, std::size_t numberOfCycles) const
{
  const PropertyLambdaProbabilityHistogram stitched = stitchedHistogram();
  if (!stitched.sampledAtEveryLambda()) return;
  // The energy a finite-cutoff charge method gives the molecule in isolation is in the integral of dU/dlambda (the
  // path couples it with the charges) and is not excess: the ideal-gas molecule has it. Taken off every integral
  // below, as the swap moves, the Widom insertions and the enthalpy take it off (zero for the Ewald summation).
  const double isolatedMoleculeEnergy = isolatedPathEnergy(systems.front(), tiComponentId);
  // Added is the free energy of keeping the molecule out of the blocking pockets, which is not in dU/dlambda.
  const double beta = systems.front().beta;
  const double offset = stitched.averagedPocketFreeEnergy(beta) - isolatedMoleculeEnergy;
  const auto blockOffset = [&](std::size_t blockIndex)
  { return stitched.averagedPocketFreeEnergy(blockIndex, beta) - isolatedMoleculeEnergy; };
  const std::vector<double> average = stitched.averagedDUdlambda();

  // The mean uses all observations. Only complete blocks are replicates for the confidence interval.
  const BlockErrorEstimation blocks(numberOfBlocks, numberOfCycles);
  // With fewer than three filled blocks the error estimate is not yet defined and reported as zero.
  std::vector<std::vector<double>> filledBlockAverages;
  std::vector<double> filledBlockIntegrals;
  for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    if (cycle < numberOfCycles && cycle < blocks.nextBin[blockIndex]) break;
    if (stitched.blockSampledAtEveryLambda(blockIndex))
    {
      filledBlockAverages.push_back(stitched.averagedDUdlambda(blockIndex));
      filledBlockIntegrals.push_back(cubicSplineIntegral(filledBlockAverages.back(), stitched.delta) +
                                     blockOffset(blockIndex));
    }
  }

  // Centre the deviations on the same completed blocks. A partial block can
  // otherwise widen the interval even when all complete blocks agree.
  std::vector<double> centre(average.size(), 0.0);
  if (!filledBlockAverages.empty())
  {
    const double n = static_cast<double>(filledBlockAverages.size());
    for (const auto& block : filledBlockAverages)
      for (std::size_t bin = 0; bin < centre.size(); ++bin) centre[bin] += block[bin] / n;
  }
  const std::vector<double> errors = blockErrorEstimate(filledBlockAverages, centre);
  const double splineIntegral = cubicSplineIntegral(average, stitched.delta) + offset;
  const double splineError = errorOfBlocks(filledBlockIntegrals);
  const double simpsonIntegral = stitched.simpsonIntegral(average) + offset;
  const double trapezoidalIntegral = trapezoidIntegral(average, stitched.delta) + offset;

  std::ofstream snapshot(dudlambdaFileName, std::ios::trunc);
  std::print(snapshot, "# Parallel thermodynamic integration: stitched <dU/dlambda>(lambda) curve\n");
  std::print(snapshot, "# component {} ({})\n", tiComponentId, systems.front().components[tiComponentId].name);
  std::print(snapshot, "# production cycle {} of {}\n", cycle, numberOfCycles);
  std::print(snapshot, "# blocks filled: {} of {} (confidence intervals use the filled blocks only)\n",
             filledBlockAverages.size(), numberOfBlocks);
  std::print(snapshot, "# excess chemical potential (spline):    {: .6e} +/- {: .6e} [{}]\n",
             Units::EnergyToKelvin * splineIntegral, Units::EnergyToKelvin * splineError, energyLabel());
  if (Units::unitSystem != Units::System::ReducedUnits)
    std::print(snapshot, "# excess chemical potential (spline):    {: .6e} +/- {: .6e} [kJ/mol]\n",
               Units::EnergyToKJPerMol * splineIntegral, Units::EnergyToKJPerMol * splineError);
  std::print(snapshot, "# excess chemical potential (Simpson):   {: .6e} [{}]\n",
             Units::EnergyToKelvin * simpsonIntegral, energyLabel());
  std::print(snapshot, "# excess chemical potential (trapezoid): {: .6e} [{}]\n",
             Units::EnergyToKelvin * trapezoidalIntegral, energyLabel());
  std::print(snapshot, "# column 1: lambda\n");
  std::print(snapshot, "# column 2: <dU/dlambda> [{}]\n", energyLabel());
  std::print(snapshot, "# column 3: confidence-interval error [{}]\n", energyLabel());
  for (std::size_t bin = 0; bin < numberOfLambdaBins; ++bin)
  {
    std::print(snapshot, "{:.6f} {: .8e} {: .8e}\n", static_cast<double>(bin) * stitched.delta,
               Units::EnergyToKelvin * average[bin], Units::EnergyToKelvin * errors[bin]);
  }
}

void ParallelThermodynamicIntegration::output()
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
  // (booked on both of its systems, and so in these sums twice)
  total.countPairedMovesOnce({Move::Types::ParallelTempering});
  countTotal.countPairedMovesOnce({Move::Types::ParallelTempering});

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

  stream << systems.front().runningEnergies.printMCDiff(recomputed.front());
  std::print(stream, "\n");
  std::print(stream, "Energy drift per replica\n");
  std::print(stream, "========================================================================================================================\n\n");
  for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
  {
    const RunningEnergy drift = systems[replicaId].runningEnergies - recomputed[replicaId];
    std::print(stream, "    replica {:4d} (lambda-bin {:4d}): drift {: .6e} [{}]\n", replicaId,
               systems[replicaId].components[tiComponentId].fixedLambdaBin.value(),
               Units::EnergyToKelvin * drift.potentialEnergy(), energyLabel());
  }
  std::print(stream, "\n\n");

  std::print(stream, "Production run counting of the MC moves summed over replicas and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", countTotal.writeMCMoveStatistics(numberOfSteps));
  std::print(stream, "\n\n");

  std::print(stream, "Lambda-exchange statistics\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "    sweeps:    {}\n", exchangeSweeps);
  std::print(stream, "    attempts:  {}\n", exchangeAttempts);
  std::print(stream, "    accepted:  {} ({:.4f} %)\n\n", exchangeAccepted,
             100.0 * static_cast<double>(exchangeAccepted) / static_cast<double>(std::max(1uz, exchangeAttempts)));

  // low acceptance for a particular pair marks a bottleneck in the lambda ladder (replicas cannot
  // migrate past it); consider more lambda-bins if a pair falls well below its neighbors
  const double deltaLambda = 1.0 / static_cast<double>(numberOfLambdaBins - 1);
  std::print(stream, "    pair (bins)      lambda            attempts    accepted    acceptance\n");
  std::print(stream, "    --------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t bin = 0; bin + 1 < numberOfLambdaBins; ++bin)
  {
    std::print(stream, "    {:4d} - {:<4d}   {:.5f} - {:.5f}   {:9d}   {:9d}    {:8.4f} %\n", bin, bin + 1,
               static_cast<double>(bin) * deltaLambda, static_cast<double>(bin + 1) * deltaLambda,
               exchangeAttemptsPerPair[bin], exchangeAcceptedPerPair[bin],
               100.0 * static_cast<double>(exchangeAcceptedPerPair[bin]) /
                   static_cast<double>(std::max(1uz, exchangeAttemptsPerPair[bin])));
  }
  std::print(stream, "\n\n");

  std::print(stream, "Production run CPU timings of the MC moves summed over replicas and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", total.writeMCMoveCPUTimeStatistics(totalProductionSimulationTime));
  std::print(stream, "Initalization simulation time:  {:14f} [s]\n", totalInitializationSimulationTime.count());
  std::print(stream, "Equilibration simulation time:  {:14f} [s]\n", totalEquilibrationSimulationTime.count());
  std::print(stream, "Production simulation time:     {:14f} [s]\n", totalProductionSimulationTime.count());
  std::print(stream, "Total simulation time:          {:14f} [s]\n", totalSimulationTime.count());
  std::print(stream, "\n\n");

  std::print(stream, "{}", writeStitchedThermodynamicIntegration());
  std::flush(stream);

  // final snapshot of the curve (also covers runs with the lambda-exchange disabled)
  writeDUdlambdaSnapshot(numberOfProductionCycles, numberOfProductionCycles);

  outputJson["output"]["numberOfSteps"] = numberOfSteps;
  outputJson["output"]["lambdaExchange"]["sweeps"] = exchangeSweeps;
  outputJson["output"]["lambdaExchange"]["attempts"] = exchangeAttempts;
  outputJson["output"]["lambdaExchange"]["accepted"] = exchangeAccepted;
  outputJson["output"]["lambdaExchange"]["attemptsPerPair"] = exchangeAttemptsPerPair;
  outputJson["output"]["lambdaExchange"]["acceptedPerPair"] = exchangeAcceptedPerPair;
  outputJson["output"]["cpuTimings"]["initialization"] = totalInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["equilibration"] = totalEquilibrationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["production"] = totalProductionSimulationTime.count();
  outputJson["output"]["cpuTimings"]["total"] = totalSimulationTime.count();
  outputJson["properties"]["thermodynamicIntegration"] = jsonStitchedThermodynamicIntegration();

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);
}

void ParallelThermodynamicIntegration::writeReplicaFinalReports(std::vector<RunningEnergy>& recomputed)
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

    const std::size_t finalLambdaBin = system.components[tiComponentId].fixedLambdaBin.value();
    std::string status_line = std::format("Final state after {} cycles (ended at lambda-bin {})\n",
                                          numberOfProductionCycles, finalLambdaBin);
    std::print(replicaStream, "{}", system.writeProductionStatusReportMC(status_line));
    // cycle zero writes whatever the interval: the number of production cycles wrote only when it is a multiple
    // of the interval, and the samples since the last write (all of them in a run shorter than it) were lost
    system.writeSampledPropertiesMC(finalLambdaBin, 0uz);
    system.writePropertiesEvolution(
        finalLambdaBin, numberOfInitializationCycles + numberOfEquilibrationCycles + numberOfProductionCycles, true);
    std::print(replicaStream,
               "The averages below (energies, pressure, loadings) and the sampled property files with index {} are "
               "those of lambda-bin {}:\nthey follow the lambda through the exchanges, not the configuration of "
               "this replica.\n\n",
               finalLambdaBin, finalLambdaBin);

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

    std::print(replicaStream, "{}", writeReplicaThermodynamicIntegration(replicaId));
    std::flush(replicaStream);

    // per-replica json statistics
    replicaJsons[replicaId]["output"]["runningEnergies"] = system.runningEnergies.jsonMC();
    replicaJsons[replicaId]["output"]["recomputedEnergies"] = recomputed[replicaId].jsonMC();
    replicaJsons[replicaId]["output"]["drift"] = drift.jsonMC();
    replicaJsons[replicaId]["output"]["finalLambdaBin"] = system.components[tiComponentId].fixedLambdaBin.value();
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

    // the replica's own per-bin dU/dlambda book-keeping (samples over the bins it visited)
    const PropertyLambdaProbabilityHistogram& histogram = system.components[tiComponentId].fixedLambdaHistogram();
    std::pair<std::vector<double>, std::vector<double>> dudlambda = histogram.averageDuDlambda();
    std::vector<double> sampleCounts(numberOfLambdaBins, 0.0);
    for (std::size_t bin = 0; bin < numberOfLambdaBins; ++bin)
    {
      for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
      {
        sampleCounts[bin] += histogram.bookKeepingDUdlambda[blockIndex][bin].second;
      }
    }
    std::vector<double> averagesInKelvin(numberOfLambdaBins);
    for (std::size_t bin = 0; bin < numberOfLambdaBins; ++bin)
    {
      averagesInKelvin[bin] = Units::EnergyToKelvin * dudlambda.first[bin];
    }
    replicaJsons[replicaId]["properties"]["thermodynamicIntegration"]["samplesPerLambdaBin"] = sampleCounts;
    replicaJsons[replicaId]["properties"]["thermodynamicIntegration"]["averageDUdlambda[K]"] = averagesInKelvin;

    std::ofstream json(replicaJsonFileNames[replicaId]);
    json << replicaJsons[replicaId].dump(4);
  }
}

std::string ParallelThermodynamicIntegration::writeReplicaThermodynamicIntegration(std::size_t replicaId) const
{
  std::ostringstream outStream;

  const System& system = systems[replicaId];
  const Component& component = system.components[tiComponentId];
  const PropertyLambdaProbabilityHistogram& histogram = component.fixedLambdaHistogram();

  std::pair<std::vector<double>, std::vector<double>> dudlambda = histogram.averageDuDlambda();

  std::print(outStream, "Thermodynamic-integration book-keeping of this replica\n");
  std::print(outStream, "========================================================================================================================\n\n");
  std::print(outStream, "component {} ({})\n", tiComponentId, component.name);
  std::print(outStream, "current lambda-bin: {}\n\n", component.fixedLambdaBin.value());
  std::print(outStream, "    bin   lambda     samples        <dU/dlambda> [{}]\n", energyLabel());
  std::print(outStream, "    --------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t bin = 0; bin < numberOfLambdaBins; ++bin)
  {
    double sampleCount = 0.0;
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      sampleCount += histogram.bookKeepingDUdlambda[blockIndex][bin].second;
    }
    if (sampleCount > 0.0)
    {
      std::print(outStream, "    {:3d}   {:.5f}   {:12.0f}   {: .8e}\n", bin,
                 static_cast<double>(bin) * histogram.delta, sampleCount,
                 Units::EnergyToKelvin * dudlambda.first[bin]);
    }
  }
  std::print(outStream, "\n");
  std::print(outStream,
             "(samples in bins other than the starting bin {} were collected after accepted lambda-exchanges;\n"
             " the stitched curve over all replicas is reported in the combined output file)\n\n\n",
             replicaId);

  return outStream.str();
}

PropertyLambdaProbabilityHistogram ParallelThermodynamicIntegration::stitchedHistogram() const
{
  PropertyLambdaProbabilityHistogram stitched(numberOfBlocks, numberOfLambdaBins);

  for (const System& system : systems)
  {
    const PropertyLambdaProbabilityHistogram& histogram =
        system.components[tiComponentId].fixedLambdaHistogram();
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      for (std::size_t bin = 0; bin < numberOfLambdaBins; ++bin)
      {
        stitched.bookKeepingLambda[blockIndex][bin] += histogram.bookKeepingLambda[blockIndex][bin];
        stitched.bookKeepingDUdlambda[blockIndex][bin].first +=
            histogram.bookKeepingDUdlambda[blockIndex][bin].first;
        stitched.bookKeepingDUdlambda[blockIndex][bin].second +=
            histogram.bookKeepingDUdlambda[blockIndex][bin].second;
      }
      for (std::size_t end = 0; end < 2uz; ++end)
      {
        stitched.bookKeepingEnds[blockIndex][end] += histogram.bookKeepingEnds[blockIndex][end];
        stitched.bookKeepingOpenEnds[blockIndex][end] =
            pairSum(stitched.bookKeepingOpenEnds[blockIndex][end], histogram.bookKeepingOpenEnds[blockIndex][end]);
      }
    }
  }

  return stitched;
}

// Integral over the full data range of the natural cubic spline through equidistant points with
// spacing 'delta'. The spline second derivatives follow from the standard tridiagonal system
// (natural boundary conditions), solved with the Thomas algorithm; per interval the exact integral
// is delta/2 (y_i + y_{i+1}) - delta^3/24 (M_i + M_{i+1}).
double ParallelThermodynamicIntegration::cubicSplineIntegral(const std::vector<double>& data, double delta)
{
  const std::size_t n = data.size();
  if (n < 2uz) return 0.0;
  if (n == 2uz) return 0.5 * delta * (data[0] + data[1]);

  std::vector<double> secondDerivative(n, 0.0);
  {
    // interior equations: (1/6) M[i-1] + (2/3) M[i] + (1/6) M[i+1] = (y[i+1] - 2 y[i] + y[i-1]) / delta^2
    const std::size_t interior = n - 2uz;
    std::vector<double> superDiagonal(interior, 0.0);
    std::vector<double> rhs(interior, 0.0);

    double pivot = 2.0 / 3.0;
    rhs[0] = (data[2] - 2.0 * data[1] + data[0]) / (delta * delta) / pivot;
    for (std::size_t i = 1; i < interior; ++i)
    {
      superDiagonal[i - 1] = (1.0 / 6.0) / pivot;
      pivot = 2.0 / 3.0 - (1.0 / 6.0) * superDiagonal[i - 1];
      rhs[i] = ((data[i + 2] - 2.0 * data[i + 1] + data[i]) / (delta * delta) - (1.0 / 6.0) * rhs[i - 1]) / pivot;
    }
    secondDerivative[interior] = rhs[interior - 1];
    for (std::size_t i = interior - 1; i > 0; --i)
    {
      secondDerivative[i] = rhs[i - 1] - superDiagonal[i - 1] * secondDerivative[i + 1];
    }
  }

  double integral = 0.0;
  for (std::size_t i = 0; i + 1 < n; ++i)
  {
    integral += 0.5 * delta * (data[i] + data[i + 1]) -
                (delta * delta * delta / 24.0) * (secondDerivative[i] + secondDerivative[i + 1]);
  }
  return integral;
}

double ParallelThermodynamicIntegration::trapezoidIntegral(const std::vector<double>& data, double delta)
{
  const std::size_t n = data.size();
  if (n < 2uz) return 0.0;

  double integral = 0.0;
  for (std::size_t i = 0; i + 1 < n; ++i)
  {
    integral += 0.5 * delta * (data[i] + data[i + 1]);
  }
  return integral;
}

std::string ParallelThermodynamicIntegration::writeStitchedThermodynamicIntegration() const
{
  std::ostringstream outStream;

  const PropertyLambdaProbabilityHistogram stitched = stitchedHistogram();
  // The energy a finite-cutoff charge method gives the molecule in isolation is in the integral of dU/dlambda (the
  // path couples it with the charges) and is not excess: the ideal-gas molecule has it. Taken off every integral
  // below, as the swap moves, the Widom insertions and the enthalpy take it off (zero for the Ewald summation).
  const double isolatedMoleculeEnergy = isolatedPathEnergy(systems.front(), tiComponentId);
  // Added is the free energy of keeping the molecule out of the blocking pockets, which is not in dU/dlambda.
  const double beta = systems.front().beta;
  const double offset = stitched.averagedPocketFreeEnergy(beta) - isolatedMoleculeEnergy;
  const auto blockOffset = [&](std::size_t blockIndex)
  { return stitched.averagedPocketFreeEnergy(blockIndex, beta) - isolatedMoleculeEnergy; };
  const Component& component = systems.front().components[tiComponentId];

  std::print(outStream, "Parallel thermodynamic integration: stitched <dU/dlambda>(lambda) curve\n");
  std::print(outStream, "========================================================================================================================\n\n");

  std::print(outStream, "component {} ({})\n\n", tiComponentId, component.name);

  std::pair<std::vector<double>, std::vector<double>> dudlambda = stitched.averageDuDlambda();

  std::print(outStream, "    bin   lambda     <dU/dlambda> [{}]       +/-    [{}]\n", energyLabel(), energyLabel());
  std::print(outStream, "    --------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t bin = 0; bin < numberOfLambdaBins; ++bin)
  {
    std::print(outStream, "    {:3d}   {:.5f}   {: .8e}   {: .8e}\n", bin,
               static_cast<double>(bin) * stitched.delta, Units::EnergyToKelvin * dudlambda.first[bin],
               Units::EnergyToKelvin * dudlambda.second[bin]);
  }
  std::print(outStream, "\n");

  if (!stitched.sampledAtEveryLambda()) return outStream.str() + "Incomplete lambda coverage. Integral unavailable.\n";
  // block-wise integrals give the confidence interval of each quadrature rule. The data live on
  // fixed equidistant lambda-bins, so the applicable rules are the natural-spline integral and the
  // Newton-Cotes rules (Gaussian quadrature would require samples at the non-equidistant Gauss
  // nodes). The three estimates agreeing within their error bars signals that the grid resolves
  // the curvature of the curve; the spline value is the recommended one.
  std::vector<double> blockSplineIntegrals(numberOfBlocks);
  std::vector<double> blockSimpsonIntegrals(numberOfBlocks);
  std::vector<double> blockTrapezoidIntegrals(numberOfBlocks);
  for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    if (!stitched.blockSampledAtEveryLambda(blockIndex)) continue;
    const std::vector<double> blockAverage = stitched.averagedDUdlambda(blockIndex);
    blockSplineIntegrals[blockIndex] = cubicSplineIntegral(blockAverage, stitched.delta) + blockOffset(blockIndex);
    blockSimpsonIntegrals[blockIndex] = stitched.simpsonIntegral(blockAverage) + blockOffset(blockIndex);
    blockTrapezoidIntegrals[blockIndex] = trapezoidIntegral(blockAverage, stitched.delta) + blockOffset(blockIndex);
    std::print(outStream, "        Block[ {:2d}] integral (spline): {: .6e} [{}]\n", blockIndex,
               Units::EnergyToKelvin * blockSplineIntegrals[blockIndex], energyLabel());
  }
  // (the blocks that hold samples: an empty one is an integral of zero, not an estimate, and a run shorter than
  // its number of blocks had them in the error of every rule, as 'writeDUdlambdaSnapshot' does not)
  const auto filled = [&](const std::vector<double>& values)
  {
    std::vector<double> kept;
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      if (stitched.blockSampledAtEveryLambda(blockIndex)) kept.push_back(values[blockIndex]);
    }
    return kept;
  };
  const double splineIntegral = cubicSplineIntegral(dudlambda.first, stitched.delta) + offset;
  const double splineError = errorOfBlocks(filled(blockSplineIntegrals));
  const double simpsonIntegral = stitched.simpsonIntegral(dudlambda.first) + offset;
  const double simpsonError = errorOfBlocks(filled(blockSimpsonIntegrals));
  const double trapezoidalIntegral = trapezoidIntegral(dudlambda.first, stitched.delta) + offset;
  const double trapezoidError = errorOfBlocks(filled(blockTrapezoidIntegrals));

  std::print(outStream, "    --------------------------------------------------------------------------------------------------------------------\n");
  if (stitched.pathIsRestricted())
  {
    std::print(outStream, "    fraction of the decoupled molecules outside the blocking pockets: {: .6e} [-]\n",
               stitched.endSamples(0uz).openFraction());
    std::print(outStream, "    free energy of the blocking pockets (in all values):              {: .6e} [{}]\n",
               Units::EnergyToKelvin * stitched.averagedPocketFreeEnergy(beta), energyLabel());
  }
  std::print(outStream, "    excess chemical potential\n");
  std::print(outStream, "        spline:     {: .6e} +/- {: .6e} [{}]\n", Units::EnergyToKelvin * splineIntegral,
             Units::EnergyToKelvin * splineError, energyLabel());
  std::print(outStream, "        Simpson:    {: .6e} +/- {: .6e} [{}]\n", Units::EnergyToKelvin * simpsonIntegral,
             Units::EnergyToKelvin * simpsonError, energyLabel());
  std::print(outStream, "        trapezoid:  {: .6e} +/- {: .6e} [{}]\n", Units::EnergyToKelvin * trapezoidalIntegral,
             Units::EnergyToKelvin * trapezoidError, energyLabel());
  if (Units::unitSystem != Units::System::ReducedUnits)
    std::print(outStream, "        spline:     {: .6e} +/- {: .6e} [kJ/mol]\n", Units::EnergyToKJPerMol * splineIntegral,
               Units::EnergyToKJPerMol * splineError);
  if (Units::unitSystem != Units::System::ReducedUnits)
    std::print(outStream, "        Simpson:    {: .6e} +/- {: .6e} [kJ/mol]\n",
               Units::EnergyToKJPerMol * simpsonIntegral, Units::EnergyToKJPerMol * simpsonError);
  if (Units::unitSystem != Units::System::ReducedUnits)
    std::print(outStream, "        trapezoid:  {: .6e} +/- {: .6e} [kJ/mol]\n",
               Units::EnergyToKJPerMol * trapezoidalIntegral, Units::EnergyToKJPerMol * trapezoidError);
  std::print(outStream,
             "    (quadrature spread far below the sampling error confirms the lambda-grid is fine enough)\n");
  std::print(outStream, "\n\n");

  return outStream.str();
}

nlohmann::json ParallelThermodynamicIntegration::jsonStitchedThermodynamicIntegration() const
{
  nlohmann::json status;

  const PropertyLambdaProbabilityHistogram stitched = stitchedHistogram();
  // The energy a finite-cutoff charge method gives the molecule in isolation is in the integral of dU/dlambda (the
  // path couples it with the charges) and is not excess: the ideal-gas molecule has it. Taken off every integral
  // below, as the swap moves, the Widom insertions and the enthalpy take it off (zero for the Ewald summation).
  const double isolatedMoleculeEnergy = isolatedPathEnergy(systems.front(), tiComponentId);
  // Added is the free energy of keeping the molecule out of the blocking pockets, which is not in dU/dlambda.
  const double beta = systems.front().beta;
  const double offset = stitched.averagedPocketFreeEnergy(beta) - isolatedMoleculeEnergy;
  const auto blockOffset = [&](std::size_t blockIndex)
  { return stitched.averagedPocketFreeEnergy(blockIndex, beta) - isolatedMoleculeEnergy; };
  const Component& component = systems.front().components[tiComponentId];

  std::pair<std::vector<double>, std::vector<double>> dudlambda = stitched.averageDuDlambda();

  std::vector<double> lambdas(numberOfLambdaBins);
  std::vector<double> averagesInKelvin(numberOfLambdaBins);
  std::vector<double> errorsInKelvin(numberOfLambdaBins);
  for (std::size_t bin = 0; bin < numberOfLambdaBins; ++bin)
  {
    lambdas[bin] = static_cast<double>(bin) * stitched.delta;
    averagesInKelvin[bin] = Units::EnergyToKelvin * dudlambda.first[bin];
    errorsInKelvin[bin] = Units::EnergyToKelvin * dudlambda.second[bin];
  }

  std::vector<double> blockSplineIntegrals(numberOfBlocks);
  std::vector<double> blockSimpsonIntegrals(numberOfBlocks);
  std::vector<double> blockTrapezoidIntegrals(numberOfBlocks);
  nlohmann::json blockSplineIntegralsInKelvin = nlohmann::json::array();
  for (std::size_t i = 0; i < numberOfBlocks; ++i) blockSplineIntegralsInKelvin.push_back(nullptr);
  for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
  {
    if (!stitched.blockSampledAtEveryLambda(blockIndex)) continue;
    const std::vector<double> blockAverage = stitched.averagedDUdlambda(blockIndex);
    blockSplineIntegrals[blockIndex] = cubicSplineIntegral(blockAverage, stitched.delta) + blockOffset(blockIndex);
    blockSimpsonIntegrals[blockIndex] = stitched.simpsonIntegral(blockAverage) + blockOffset(blockIndex);
    blockTrapezoidIntegrals[blockIndex] = trapezoidIntegral(blockAverage, stitched.delta) + blockOffset(blockIndex);
    blockSplineIntegralsInKelvin[blockIndex] = Units::EnergyToKelvin * blockSplineIntegrals[blockIndex];
  }
  // (the blocks that hold samples: an empty one is an integral of zero, not an estimate, and a run shorter than
  // its number of blocks had them in the error of every rule, as 'writeDUdlambdaSnapshot' does not)
  const auto filled = [&](const std::vector<double>& values)
  {
    std::vector<double> kept;
    for (std::size_t blockIndex = 0; blockIndex < numberOfBlocks; ++blockIndex)
    {
      if (stitched.blockSampledAtEveryLambda(blockIndex)) kept.push_back(values[blockIndex]);
    }
    return kept;
  };
  status[component.name]["numberOfLambdaBins"] = numberOfLambdaBins;
  status[component.name]["lambda"] = lambdas;
  status[component.name]["averageDUdlambda[K]"] = averagesInKelvin;
  status[component.name]["confidenceDUdlambda[K]"] = errorsInKelvin;
  status[component.name]["blockIntegralsSpline[K]"] = blockSplineIntegralsInKelvin;
  if (!stitched.sampledAtEveryLambda()) return status;

  const double splineIntegral = cubicSplineIntegral(dudlambda.first, stitched.delta) + offset;
  const double splineError = errorOfBlocks(filled(blockSplineIntegrals));
  const double simpsonIntegral = stitched.simpsonIntegral(dudlambda.first) + offset;
  const double simpsonError = errorOfBlocks(filled(blockSimpsonIntegrals));
  const double trapezoidalIntegral = trapezoidIntegral(dudlambda.first, stitched.delta) + offset;
  const double trapezoidError = errorOfBlocks(filled(blockTrapezoidIntegrals));
  if (stitched.pathIsRestricted())
  {
    status[component.name]["blockingPockets"]["fractionOutside"] = stitched.endSamples(0uz).openFraction();
    status[component.name]["blockingPockets"]["freeEnergy[K]"] =
        Units::EnergyToKelvin * stitched.averagedPocketFreeEnergy(beta);
  }
  status[component.name]["excessChemicalPotentialSpline[K]"] = Units::EnergyToKelvin * splineIntegral;
  status[component.name]["confidenceExcessChemicalPotentialSpline[K]"] = Units::EnergyToKelvin * splineError;
  status[component.name]["excessChemicalPotentialSpline[kJ/mol]"] = Units::EnergyToKJPerMol * splineIntegral;
  status[component.name]["confidenceExcessChemicalPotentialSpline[kJ/mol]"] = Units::EnergyToKJPerMol * splineError;
  status[component.name]["excessChemicalPotentialSimpson[K]"] = Units::EnergyToKelvin * simpsonIntegral;
  status[component.name]["confidenceExcessChemicalPotentialSimpson[K]"] = Units::EnergyToKelvin * simpsonError;
  status[component.name]["excessChemicalPotentialSimpson[kJ/mol]"] = Units::EnergyToKJPerMol * simpsonIntegral;
  status[component.name]["confidenceExcessChemicalPotentialSimpson[kJ/mol]"] = Units::EnergyToKJPerMol * simpsonError;
  status[component.name]["excessChemicalPotentialTrapezoid[K]"] = Units::EnergyToKelvin * trapezoidalIntegral;
  status[component.name]["confidenceExcessChemicalPotentialTrapezoid[K]"] = Units::EnergyToKelvin * trapezoidError;
  status[component.name]["excessChemicalPotentialTrapezoid[kJ/mol]"] = Units::EnergyToKJPerMol * trapezoidalIntegral;
  status[component.name]["confidenceExcessChemicalPotentialTrapezoid[kJ/mol]"] =
      Units::EnergyToKJPerMol * trapezoidError;

  return status;
}

void ParallelThermodynamicIntegration::writeBinaryRestartFile(std::size_t cyclesCompleted) noexcept
{
  cyclesCompletedThisStage = cyclesCompleted;

  ::writeBinaryRestartFile(*this);
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ParallelThermodynamicIntegration& pti)
{
  archive << pti.versionNumber;

  archive << pti.random;

  archive << pti.numberOfProductionCycles;
  archive << pti.numberOfInitializationCycles;
  archive << pti.numberOfEquilibrationCycles;

  archive << pti.printEvery;
  archive << pti.optimizeMCMovesEvery;
  archive << pti.writeBinaryRestartEvery;

  archive << pti.numberOfBlocks;
  archive << pti.numberOfLambdaBins;
  archive << pti.lambdaExchangeEvery;

  archive << pti.simulationStage;
  archive << pti.cyclesCompletedThisStage;

  archive << pti.systems;
  archive << pti.randoms;
  archive << pti.tiComponentId;

  archive << pti.stepsPerReplica;

  archive << pti.exchangeSweeps;
  archive << pti.sweepsThisStage;
  archive << pti.exchangeAttempts;
  archive << pti.exchangeAccepted;
  archive << pti.exchangeAttemptsPerPair;
  archive << pti.exchangeAcceptedPerPair;

  archive << pti.totalInitializationSimulationTime;
  archive << pti.totalEquilibrationSimulationTime;
  archive << pti.totalProductionSimulationTime;
  archive << pti.totalSimulationTime;
  // the JSON output of the run (its header and initial conditions)
  archive << pti.outputJson.dump();
  {
    std::vector<std::string> jsons;
    for (const nlohmann::json& json : pti.replicaJsons) jsons.push_back(json.dump());
    archive << jsons;
  }

  // the fixed number of steps of a production cycle
  archive << pti.productionCycleLength.moleculeCountSum;
  archive << pti.productionCycleLength.numberOfSamples;
  archive << pti.productionCycleLength.stepsPerCycle;
  archive << pti.productionCycleLength.fixed;

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ParallelThermodynamicIntegration& pti)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > pti.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(
        std::format("Invalid version reading 'ParallelThermodynamicIntegration' at line {} in file {}\n",
                    location.line(), location.file_name()));
  }

  archive >> pti.random;

  archive >> pti.numberOfProductionCycles;
  archive >> pti.numberOfInitializationCycles;
  archive >> pti.numberOfEquilibrationCycles;

  archive >> pti.printEvery;
  archive >> pti.optimizeMCMovesEvery;
  archive >> pti.writeBinaryRestartEvery;

  archive >> pti.numberOfBlocks;
  archive >> pti.numberOfLambdaBins;
  archive >> pti.lambdaExchangeEvery;

  archive >> pti.simulationStage;
  archive >> pti.cyclesCompletedThisStage;

  archive >> pti.systems;
  archive >> pti.randoms;
  archive >> pti.tiComponentId;

  archive >> pti.stepsPerReplica;

  archive >> pti.exchangeSweeps;
  archive >> pti.sweepsThisStage;
  archive >> pti.exchangeAttempts;
  archive >> pti.exchangeAccepted;
  archive >> pti.exchangeAttemptsPerPair;
  archive >> pti.exchangeAcceptedPerPair;

  archive >> pti.totalInitializationSimulationTime;
  archive >> pti.totalEquilibrationSimulationTime;
  archive >> pti.totalProductionSimulationTime;
  archive >> pti.totalSimulationTime;
  {
    std::string json;
    archive >> json;
    pti.outputJson = nlohmann::json::parse(json);
    std::vector<std::string> jsons;
    archive >> jsons;
    pti.replicaJsons.clear();
    for (const std::string& replicaJson : jsons) pti.replicaJsons.push_back(nlohmann::json::parse(replicaJson));
  }

  archive >> pti.productionCycleLength.moleculeCountSum;
  archive >> pti.productionCycleLength.numberOfSamples;
  archive >> pti.productionCycleLength.stepsPerCycle;
  archive >> pti.productionCycleLength.fixed;

  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error("ParallelThermodynamicIntegration: error in binary restart\n");
  }

  return archive;
}
