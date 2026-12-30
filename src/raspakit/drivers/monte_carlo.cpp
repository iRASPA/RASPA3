module;
#include "../raspa27_profile.hpp"

module monte_carlo;

import std;
import json;
import move_statistics;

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
import property_enthalpy;
import simulationbox;
import forcefield;
import sample_movies;
import energy_status;
import energy_status_intra;
import energy_status_inter;
import running_energy;
import atom;
import double3;
import double3x3;
import property_lambda_probability_histogram;
import reaction;
import property_widom;
import property_simulationbox;
import property_energy;
import mc_moves;
import mc_moves_volume;
import mc_moves_acceptance;
import system_preparation;
import ideal_gas_reference;
import mc_moves_hybridmc;
import mc_moves_probabilities;
import mc_moves_cputime;
import mc_moves_statistics;
import mc_moves_move_types;
import molecule;
import property_pressure;
import transition_matrix;
import interactions_ewald;
import interactions_intermolecular;
import equation_of_states;
import interpolation_energy_grid;
import simulation_schedule;
import atom_dynamics;
import finite_double;
import mbx_autotune;
import mbx_monte_carlo;
import mbx_production_performance;
import mbx_scope_diagnostics;
import ewald_structure_factor;

MonteCarlo::MonteCarlo() : outputToFiles(false), random(std::nullopt) {};

MonteCarlo::MonteCarlo(InputReader& reader) noexcept
    : outputToFiles(true),
      random(reader.randomSeed),
      numberOfProductionCycles(reader.numberOfProductionCycles),
      numberOfPreInitializationCycles(reader.numberOfPreInitializationCycles),
      numberOfInitializationCycles(reader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(reader.numberOfEquilibrationCycles),
      automaticEquilibration(reader.automaticEquilibration),
      printEvery(std::max(1uz, reader.printEvery)),
      writeRestartEvery(reader.writeRestartEvery),
      writeBinaryRestartEvery(reader.writeBinaryRestartEvery),
      rescaleWangLandauEvery(std::max(1uz, reader.rescaleWangLandauEvery)),
      optimizeMCMovesEvery(std::max(1uz, reader.optimizeMCMovesEvery)),
      systems(std::move(reader.systems)),
      outputJsons(systems.size()),
      estimation(reader.numberOfBlocks, reader.numberOfProductionCycles)
{
  inductionFraction.enabled = reader.trackMBXInductionFraction;
  mbxBlockClock.wasteRecycling.enabled = reader.mbxBlockWasteRecycling.value_or(false);
}

MonteCarlo::MonteCarlo(const SimulationSchedule &schedule, const std::vector<System> &systems,
                       std::optional<std::size_t> randomSeed, std::size_t numberOfBlocks, bool outputToFiles)
    : outputToFiles(outputToFiles),
      random(RandomNumber(randomSeed)),
      numberOfProductionCycles(schedule.numberOfProductionCycles),
      numberOfPreInitializationCycles(schedule.numberOfPreInitializationCycles),
      numberOfInitializationCycles(schedule.numberOfInitializationCycles),
      numberOfEquilibrationCycles(schedule.numberOfEquilibrationCycles),
      automaticEquilibration(schedule.automaticEquilibration),
      printEvery(std::max(1uz, schedule.printEvery)),
      writeRestartEvery(schedule.writeRestartEvery),
      writeBinaryRestartEvery(schedule.writeBinaryRestartEvery),
      rescaleWangLandauEvery(std::max(1uz, schedule.rescaleWangLandauEvery)),
      optimizeMCMovesEvery(std::max(1uz, schedule.optimizeMCMovesEvery)),
      systems(systems),
      outputJsons(systems.size()),
      estimation(numberOfBlocks, schedule.numberOfProductionCycles)
{
  // every stage reads the components of the first system
  if (this->systems.empty()) throw std::invalid_argument("MonteCarlo: no systems given\n");
  // the block of a sample comes from 'estimation': the systems must hold as many blocks of averages
  for (const System& system : this->systems)
  {
    if (system.averageEnergies.numberOfBlocks != numberOfBlocks)
    {
      throw std::invalid_argument(
          std::format("MonteCarlo: number_of_blocks {} differs from the {} blocks of a system\n", numberOfBlocks,
                      system.averageEnergies.numberOfBlocks));
    }
  }
}

// the phases write to the streams that 'setup' opens: called before it they indexed an empty vector
static void requireOpenedOutput(bool outputToFiles, std::size_t numberOfStreams, std::size_t numberOfSystems)
{
  if (outputToFiles && numberOfStreams < numberOfSystems)
  {
    throw std::runtime_error("[Monte Carlo]: output not opened, did you forget to call 'setup'?\n");
  }
}

System& MonteCarlo::randomSystem()
{
  return systems[std::size_t(random.uniform() * static_cast<double>(systems.size()))];
}

void MonteCarlo::run()
{
  Interactions::ElectrostaticScratchScope scratchScope;
  MBXDiagnostics::Window runWindow;
  runWindow.open(systems);
  mbxRunCounters = {.active = runWindow.active()};
  mbxRunTotalPerformance = nullptr;
  const bool resumedRun = simulationStage != SimulationStage::Uninitialized;
  if (resumedRun)
    for (const System& system : systems)
      if (system.forceField.mutualPolarization())
        InputReader::validateElectrostatics(system, InputReader::SimulationType::MonteCarlo);
  const auto runStart = std::chrono::steady_clock::now();
  validateMBXMonteCarloRun(systems, mbxBlockClock);
  // (initialization and equilibration are not sampled and production fixes the maps: they may adapt until then)
  for (System& system : systems) system.energyBiasAdaptationAllowed = true;
  switch (simulationStage)
  {
    case SimulationStage::Uninitialized:
      setup();
      break;
    case SimulationStage::PreInitialization:
      goto continuePreInitializationStage;
    case SimulationStage::Initialization:
      goto continueInitializationStage;
    case SimulationStage::Equilibration:
      goto continueEquilibrationStage;
    case SimulationStage::Production:
      goto continueProductionStage;
    default:
      // an unlisted stage (e.g. a newly added stage without resume dispatch) must fail loudly
      // instead of silently rerunning the simulation from the beginning
      throw std::runtime_error("MonteCarlo::run(): no resume dispatch for the checkpointed simulation stage");
  }

continuePreInitializationStage:
  preInitialize();
continueInitializationStage:
  initialize();
continueEquilibrationStage:
  equilibrate();
continueProductionStage:
  production();

  tearDown();
  if (runWindow.active())
  {
    const auto runEnd = std::chrono::steady_clock::now();
    const auto id = runWindow.firstSystem();
    const double elapsed = std::chrono::duration<double>(runEnd - runStart).count();
    mbxRunTotalPerformance = MBXDiagnostics::finishRun(runWindow, mbxRunCounters, resumedRun, elapsed);
    if (outputToFiles)
    {
      outputJsons.at(id)["output"]["MBXRunTotalPerformanceSummary"] = mbxRunTotalPerformance;
      std::print(streams.at(id), "{}", MBXDiagnostics::format(mbxRunTotalPerformance, "[% of run wall]"));
      std::flush(streams.at(id));
      std::ofstream json(outputJsonFileNames.at(id));
      json << outputJsons.at(id).dump(4);
      json.close();
      if (!json) throw std::runtime_error("Unable to write final MBX run diagnostics");
    }
  }
  mbxRunCounters.active = false;
}

void MonteCarlo::setup()
{
  // The input reader refuses these; a set of systems put together in code reaches the driver without the checks.
  // The Gibbs moves pair a system with a neighbour in the list (see randomPairAdjacentIntegers): with one system
  // the pair is that system twice. The volume moves scale the molecules and leave every framework atom in place.
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    const System& system = systems[i];
    const bool volumeExchange = system.mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0;
    const bool transfer = std::ranges::any_of(
        system.components,
        [](const Component& component)
        {
          return std::ranges::any_of(
              std::array{Move::Types::GibbsSwapCBMC, Move::Types::GibbsSwapMultiTrialCBMC, Move::Types::GibbsSwapCFCMC,
                         Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsConventionalCFCMC,
                         Move::Types::GibbsConventionalCBCFCMC, Move::Types::GibbsIdentityChangeCBMC},
              [&](Move::Types move) { return component.mc_moves_probabilities.getProbability(move) > 0.0; });
        });
    if ((volumeExchange || transfer) && systems.size() < 2uz)
    {
      throw std::runtime_error(
          std::format("[Monte Carlo]: system {} enables a Gibbs move, which needs a second system\n", i));
    }
    if (system.framework.has_value() &&
        (system.mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
         system.mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0))
    {
      throw std::runtime_error(
          std::format("[Monte Carlo]: system {} has a framework, which the volume move would not scale\n", i));
    }
    // the MSD, VACF and end-to-end ACF follow the molecules by their index within a component (as the input reader)
    if (const std::optional<std::string> reason = system.timeCorrelationUnsupportedReason(true))
    {
      throw std::runtime_error(std::format("[Monte Carlo]: system {}: {}\n", i, reason.value()));
    }
    if (volumeExchange)
    {
      for (std::size_t j : {i - 1uz, i + 1uz})
      {
        if (j >= systems.size()) continue;
        if (system.framework.has_value() || systems[j].framework.has_value())
        {
          throw std::runtime_error(std::format(
              "[Monte Carlo]: the Gibbs volume move of system {} would scale a framework (systems {} and {})\n", i, i,
              j));
        }
      }
    }
  }
  // The Gibbs CFCMC moves index the fractional molecule of a component in both boxes of a pair, and every system is
  // paired with its neighbours: a box without the slot (the move not enabled on that component there) was indexed
  // out of bounds, and without the slot in the first box, where the serial swap starts its active fractional
  // molecule, no box held it.
  for (const auto& [slots, name] :
       {std::pair{&System::numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC, "serial Gibbs CFCMC swap"},
        std::pair{&System::numberOfGibbsFractionalMoleculesPerComponent_CFCMC, "conventional Gibbs CFCMC move"}})
  {
    for (std::size_t i = 0uz; i < systems.size(); ++i)
    {
      const std::vector<std::size_t>& slotsOfSystem = systems[i].*slots;
      for (std::size_t componentId = 0uz; componentId < slotsOfSystem.size(); ++componentId)
      {
        if (slotsOfSystem[componentId] == 0uz) continue;
        for (std::size_t j = 0uz; j < systems.size(); ++j)
        {
          const std::vector<std::size_t>& slotsOfOther = systems[j].*slots;
          if (componentId < slotsOfOther.size() && slotsOfOther[componentId] > 0uz) continue;
          throw std::runtime_error(std::format(
              "[Monte Carlo]: component {} is transferred by the {} in system {} but not in system {}; the move "
              "needs its fractional molecule in every box it pairs\n",
              componentId, name, i, j));
        }
      }
    }
  }

  // this case only happens at first run, not when using a binary-restart file
  for (std::size_t system_id{0}; System& system : systems)
  {
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);

    // Bond-dipole trials use the current fixed and mobile framework sources.
    InputReader::validateElectrostatics(system, InputReader::SimulationType::MonteCarlo);
    if (system.forceField.phastMBD || system.forceField.phastMutualPolarization)
    {
      if (systems.size() != 1uz) throw std::runtime_error("[Monte Carlo]: PHAST requires one fixed-cell system");
      system.validatePHASTConfiguration(true, "[Monte Carlo]");
      system.checkMinimumImageCutOffs();
    }

    // The serial Gibbs swap shares one active fractional molecule between its boxes: on in the first box, off in
    // the others. Every other system (independent boxes with their own CFCMC moves, the conventional Gibbs swap
    // with a fractional molecule in each box) owns its fractional molecules and keeps them active.
    system.setContainsTheFractionalMolecules(!(system.usesGibbsSwapCFCMC() && system_id != 0uz));

    // inactive fractional molecules must not contribute dUdlambda: set their groupId to zero
    system.initializeGibbsSwapFractionalMoleculeGroupIds();

    if (system.usesGibbsConventionalCFCMC())
    {
      // one shared lambda pairs two boxes only (see the input reader): among three a box would cross a boundary
      // of the lambda grid without its partner, and a molecule would be created or destroyed
      if (systems.size() != 2uz)
      {
        throw std::runtime_error(std::format(
            "Monte Carlo: the conventional Gibbs CFCMC moves need exactly two systems, {} were given\n",
            systems.size()));
      }
      // the second box holds the complementary lambda (lambda_A + lambda_B = 1)
      system.initializeGibbsConventionalFractionalMolecules(system_id != 0uz);
      system.precomputeTotalRigidEnergy();
      system.runningEnergies = system.computeTotalEnergies();
    }

    // a gradient-based move (MC/MD hybrid, smart MC) needs an interpolation method with gradients
    system.upgradeInterpolationSchemeForGradientMoves();

    ++system_id;
  }

  // What the boxes of a Gibbs ensemble know of each other, before anything reads a weight of them and after the
  // loop above has said which box holds the fractional molecule of the serial swaps: taken before it, every box
  // still held one, and each had the factor 1 / V of the other on top of its own.
  System::shareGibbsState(systems);

  // what the moves need worked out before the first cycle: the ideal-gas Rosenbluth weight of the flexible molecules
  // that are inserted, deleted or probed with configurational bias and were given none
  // Systems that exchange their configurations by the parallel-tempering move are replicas of one system: across
  // temperatures the swap of a flexible molecule that is inserted and deleted needs the ratio of its configuration
  // integrals, which the replica drivers prepare and this one did not. Without it the swap refuses every such pair,
  // and the move was a silent no-op (nothing constructed, nothing accepted).
  const bool temperingSwaps =
      systems.size() > 1uz &&
      std::ranges::any_of(systems,
                          [](const System& system)
                          { return system.mc_moves_probabilities.getProbability(Move::Types::ParallelTempering) > 0.0; }) &&
      std::ranges::all_of(systems, [&](const System& system)
                          { return system.components.size() == systems.front().components.size(); });
  if (temperingSwaps)
  {
    Preparation::prepareIdealGasReferences(systems);
  }
  else
  {
    Preparation::prepareSystems(systems);
  }

  if (outputToFiles)
  {
    createOutputFiles();
    writeOutputHeader();
  }

  createInterpolationGrids();
  for (std::size_t i = 0; i < systems.size(); ++i)
  {
    System& system = systems[i];
    if (system.mbx.acceleration.autoTune)
    {
      MBXTuning::tune(system, random.seed, systems.size() == 1, printEvery, numberOfProductionCycles);
      if (outputToFiles && system.mbx.acceleration.tuneReport)
        streams.at(i) << "MBX AutoTune " << system.mbx.acceleration.tuneReport->dump() << '\n';
    }
    if (outputToFiles)
    {
      const bool surrogateBlocks = mbxBlockClock.candidate ? !mbxBlockClock.classicalReference
                                                           : configuredMBXBlockLength(system) > 0 &&
                                                                 !system.mbx.blockClassicalReference.value_or(false);
      system.validateHostGuestLog(surrogateBlocks);
    }
  }
}

void MonteCarlo::tearDown()
{
  if (outputToFiles)
  {
    requireOpenedOutput(outputToFiles, streams.size(), systems.size());
    output();
    for (const System& system : systems) system.flushEnergyTermsLog();
  }
}

void MonteCarlo::createOutputFiles()
{
  // on a binary-restart resume append to the existing output files instead of truncating them,
  // so each log continues where the interrupted run left off
  const std::ios::openmode mode =
      (simulationStage != SimulationStage::Uninitialized) ? std::ios::app : std::ios::out;

  // a second call (a restart after setup) replaces the streams: appended ones were never indexed
  streams.clear();
  outputJsonFileNames.clear();
  std::filesystem::create_directories("output");
  for (std::size_t system_id{0}; System& system : systems)
  {
    std::string fileNameString =
        std::format("output/output_{}_{}.s{}.txt", system.temperature, system.input_pressure, system_id);
    streams.emplace_back(fileNameString, mode);
    fileNameString =
        std::format("output/output_{}_{}.s{}.json", system.temperature, system.input_pressure, system_id);
    outputJsonFileNames.emplace_back(fileNameString);
    system.configureEnergyTermsLog(std::format("output/energy_terms.s{}.csv", system_id),
                                   simulationStage != SimulationStage::Uninitialized);

    ++system_id;
  }
}

void MonteCarlo::checkpointIfDue(std::size_t currentCycle)
{
  const bool finalPendingBlock = simulationStage == SimulationStage::Production &&
                                 currentCycle + 1 == numberOfProductionCycles && mbxBlockClock.candidate.has_value();
  if (outputToFiles && writeBinaryRestartEvery && ((currentCycle + 1uz) % writeBinaryRestartEvery == 0uz || finalPendingBlock))
  {
    writeBinaryRestartFile(*this);
  }

  // graceful shutdown: checkpoint at this cycle boundary and exit cleanly
  if (GracefulShutdown::requested())
  {
    writeBinaryRestartFile(*this);
    // std::exit skips stack unwinding: flush the text output streams explicitly
    for (std::ofstream& outputStream : streams) std::flush(outputStream);
    for (const System& system : systems) system.flushEnergyTermsLog();
    GracefulShutdown::exitAfterCheckpoint();
  }
}

void MonteCarlo::writeOutputHeader()
{
  if (outputToFiles)
  {
    for (std::size_t system_id{0}; const System& system : systems)
    {
      std::ostream stream(streams[system_id].rdbuf());

      std::print(stream, "{}", system.writeOutputHeader());
      std::print(stream, "Random seed: {}\n\n", random.seed);
      std::print(stream, "{}\n", HardwareInfo::writeInfo());
      std::print(stream, "{}", Units::printStatus());
      std::print(stream, "{}", system.writeSystemStatus());
      std::print(stream, "{}", system.forceField.printPseudoAtomStatus());
      std::print(stream, "{}", system.forceField.printForceFieldStatus());
      std::print(stream, "{}", system.writeComponentStatus());
      std::print(stream, "{}", system.writeNumberOfPseudoAtoms());
      std::print(stream, "{}", system.reactions.printStatus());
      std::print(stream, "{}", system.crossLinks.printStatus());

#ifdef VERSION
#define QUOTE(str) #str
#define EXPAND_AND_QUOTE(str) QUOTE(str)
      outputJsons[system_id]["version"] = EXPAND_AND_QUOTE(VERSION);
#endif

      outputJsons[system_id]["seed"] = random.seed;
      outputJsons[system_id]["initialization"]["hardwareInfo"] = HardwareInfo::jsonInfo();
      outputJsons[system_id]["initialization"]["units"] = Units::jsonStatus();
      outputJsons[system_id]["initialization"]["initialConditions"] = system.jsonSystemStatus();
      outputJsons[system_id]["initialization"]["forceField"] = system.forceField.jsonForceFieldStatus();
      outputJsons[system_id]["initialization"]["forceField"]["pseudoAtoms"] =
          system.forceField.jsonPseudoAtomStatus();
      outputJsons[system_id]["initialization"]["components"] = system.jsonComponentStatus();
      outputJsons[system_id]["initialization"]["reactions"] = system.reactions.jsonStatus();
      outputJsons[system_id]["initialization"]["crossLinks"] = system.crossLinks.jsonStatus();

      std::ofstream json(outputJsonFileNames[system_id]);
      json << outputJsons[system_id].dump(4);

      ++system_id;
    }
  }
}

void MonteCarlo::createInterpolationGrids()
{
  // (the time that the output reports as 'Grid creation time' and under 'gridCreation': it was declared and
  // written, and nothing ever added to it)
  const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
  for (std::size_t system_id{0}; System& system : systems)
  {
    if (outputToFiles)
    {
      std::ostream stream(streams[system_id].rdbuf());
      system.createExternalFieldInterpolationGrid(stream, system_id);
      system.createFrameworkInterpolationGrids(stream);
    }
    else
    {
      std::ostringstream local;
      system.createExternalFieldInterpolationGrid(local, system_id);
      system.createFrameworkInterpolationGrids(local);
    }

    ++system_id;
  }
  totalGridCreationTime += std::chrono::steady_clock::now() - begin;
}

void MonteCarlo::performCycle()
{
  Raspa27Scope p27_move_loop("move_loop");
  std::size_t totalNumberOfMolecules{0uz};
  std::size_t totalNumberOfComponents{0uz};
  std::size_t numberOfStepsPerCycle{0uz};

  totalNumberOfMolecules = std::transform_reduce(
      systems.begin(), systems.end(), 0uz, [](const std::size_t& acc, const std::size_t& b) { return acc + b; },
      [](const System& system) { return system.numberOfMolecules(); });
  totalNumberOfComponents = systems.front().numerOfAdsorbateComponents();

  // a step picks a component and draws its move from the table of that component, the moves of the system
  // included: without a component there is nothing to pick (the input reader refuses it as well)
  if (systems.front().components.empty())
  {
    throw std::runtime_error(
        "a Monte Carlo simulation needs at least one component: the moves, those of the system included, are "
        "drawn through the components\n");
  }
  // a step addresses the component of the two paired systems by one index: they must hold the same components
  if (std::ranges::any_of(
          systems, [&](const System& system) { return system.components.size() != systems.front().components.size(); }))
  {
    throw std::runtime_error(
        "the systems of a Monte Carlo simulation must have the same components: a step pairs two systems and "
        "addresses the component of both by one index\n");
  }
  numberOfStepsPerCycle = ProductionCycleLength::adaptive(totalNumberOfMolecules, totalNumberOfComponents);
  if (simulationStage == SimulationStage::Production)
  {
    // a production cycle has a fixed number of steps: a length that follows the live molecule count
    // biases the cycle-sampled averages of an open ensemble (see 'ProductionCycleLength'). A restart
    // file that predates the fixed length fixes it here, from the count it resumes with.
    if (!productionCycleLength.fixed)
    {
      productionCycleLength.fix(totalNumberOfMolecules, totalNumberOfComponents);
    }
    numberOfStepsPerCycle = productionCycleLength.stepsPerCycle;
  }

  const bool production = simulationStage == SimulationStage::Production;
  const bool equilibration = simulationStage == SimulationStage::Equilibration;

  // One joint-state host update *before* acquiring any pinned guest configuration.
  if ((equilibration || production) && systems.front().uffHost)
  {
    systems.front().sampleUFFHost(random, currentCycle + 1, production);
    systems.front().maybeRebuildEnergyBiasGridsAfterFrameworkMove();
  }

  // The induction blocks of MBX take the first steps of the cycle. The proposal parameters are fixed until the block
  // acceptance test: a block is completed before the move sizes are adjusted or the production starts.
  MBXCycle mbxCycle(systems, mbxBlockClock, random, currentCycle, production, equilibration);
  const bool finishBeforeBoundary =
      equilibration && ((currentCycle + 1uz) % optimizeMCMovesEvery == 0 || currentCycle + 1 == numberOfEquilibrationCycles ||
                        // (an automatic equilibration can end here)
                        (automaticEquilibration && (currentCycle + 1) % rescaleWangLandauEvery == 0));
  const auto sampleProduction = [this](std::size_t sampleIndex) { sampleProductionProperties(sampleIndex); };
  const std::size_t stepsInBlocks =
      mbxCycle.performBlocks(numberOfStepsPerCycle, numberOfSteps, fractionalMoleculeSystem, estimation,
                             finishBeforeBoundary, sampleProduction);
  mbxCycle.beginMoves();
  for (std::size_t j = stepsInBlocks; j != numberOfStepsPerCycle; j++)
  {
    // move to 'slide' when implemented in llvm
    // [[maybe_unused]] auto s = std::ranges::views::iota(0uz, systems.size());
    // std::ranges::views::slide(s, 2uz);

    std::pair<std::size_t, std::size_t> selectedSystemPair = random.randomPairAdjacentIntegers(systems.size());
    System& selectedSystem = systems[selectedSystemPair.first];
    System& selectedSecondSystem = systems[selectedSystemPair.second];
    // with a single system both references alias the same system: sample it once, not twice
    const bool hasSecondSystem = &selectedSecondSystem != &selectedSystem;
    // (the weight of a box of the Gibbs CFCMC moves depends on the other box, and a Widom move samples with it)
    // (of all the boxes: among three the fractional molecule of the swaps may be in the one that was not drawn)
    System::shareGibbsState(systems);

    std::size_t selectedComponent = selectedSystem.randomComponent(random);
    if (auto& sink = selectedSystem.energyTermsLogSink; sink.numerical)
    {
      sink.phase = production                                           ? "production"
                   : equilibration                                      ? "equilibration"
                   : simulationStage == SimulationStage::Initialization ? "initialization"
                                                                        : "preinitialization";
      sink.cycle = currentCycle + 1;
      sink.step = j + 1;
    }

    Move::Types selectedMove = Move::Types::Count;
    mbxCycle.beforeMove(selectedSystem, selectedComponent);

    switch (simulationStage)
    {
      case SimulationStage::Uninitialized:
        break;
      case SimulationStage::PreInitialization:
        MC_Moves::performRandomMovePreInitialization(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                     fractionalMoleculeSystem);
        break;
      case SimulationStage::Initialization:
        MC_Moves::performRandomMoveInitialization(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem);
        break;
      case SimulationStage::Equilibration:
        selectedMove = MC_Moves::performRandomMoveEquilibration(random, selectedSystem, selectedSecondSystem,
                                                                selectedComponent, fractionalMoleculeSystem);

        selectedSystem.components[selectedComponent].lambdaGC.WangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
            selectedSystem.lambdaWangLandauIsActive(selectedComponent));

        if (hasSecondSystem)
        {
          selectedSecondSystem.components[selectedComponent].lambdaGC.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
              selectedSecondSystem.lambdaWangLandauIsActive(selectedComponent));
        }

        if (selectedSystem.components[selectedComponent].usesGibbsConventionalCFCMC())
        {
          selectedSystem.components[selectedComponent].lambdaGibbs.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample, true);
          if (hasSecondSystem)
          {
            selectedSecondSystem.components[selectedComponent].lambdaGibbs.WangLandauIteration(
                PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample, true);
          }
        }

        selectedSystem.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        selectedSystem.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        if (hasSecondSystem)
        {
          selectedSecondSystem.pairSwapLambdaWangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
          selectedSecondSystem.reactionLambdaWangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        }
        break;
      case SimulationStage::Production:
        selectedMove =
            MC_Moves::performRandomMoveProduction(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem, estimation.currentBin);
        numberOfSteps++;
        break;
    }

    mbxCycle.afterMove(selectedSystem, selectedComponent, selectedMove, j + 1, numberOfStepsPerCycle);

    selectedSystem.components[selectedComponent].lambdaGC.sampleOccupancy(
        selectedSystem.gcFractionalMoleculeIsActive(selectedComponent));
    if (selectedSystem.components[selectedComponent].usesGibbsConventionalCFCMC())
    {
      selectedSystem.components[selectedComponent].lambdaGibbs.sampleOccupancy(true);
    }
    selectedSystem.pairSwapLambdaSampleOccupancy();
    selectedSystem.reactionLambdaSampleOccupancy();
    if (hasSecondSystem)
    {
      selectedSecondSystem.components[selectedComponent].lambdaGC.sampleOccupancy(
          selectedSecondSystem.gcFractionalMoleculeIsActive(selectedComponent));
      if (selectedSecondSystem.components[selectedComponent].usesGibbsConventionalCFCMC())
      {
        selectedSecondSystem.components[selectedComponent].lambdaGibbs.sampleOccupancy(true);
      }
      selectedSecondSystem.pairSwapLambdaSampleOccupancy();
      selectedSecondSystem.reactionLambdaSampleOccupancy();
    }
  }
  mbxCycle.finish(numberOfStepsPerCycle, numberOfSteps, sampleProduction);

  if (mbxRunCounters.active && simulationStage != SimulationStage::Uninitialized)
  {
    mbxRunCounters.count(std::to_underlying(simulationStage) - std::to_underlying(SimulationStage::PreInitialization),
                         numberOfStepsPerCycle + mbxCycle.extraSelections);
  }
}

void MonteCarlo::preInitialize(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  std::chrono::steady_clock::time_point t1, t2;

  if (simulationStage == SimulationStage::PreInitialization) goto continuePreInitializationStage;
  simulationStage = SimulationStage::PreInitialization;

  for (std::size_t system_id{0}; System& system : systems)
  {
    system.precomputeTotalRigidEnergy();
    system.runningEnergies = system.computeTotalEnergies();

    if (outputToFiles)
    {
      if (system_id >= streams.size())
      {
        throw std::runtime_error("Output not opened, did you forgot to call 'setup'?\n");
      }

      std::ostream stream(streams[system_id].rdbuf());
      stream << system.runningEnergies.printMC("Recomputed from scratch");
      std::print(stream, "\n\n\n\n");

      system.writeRestartFile(system_id);
    }

    ++system_id;
  }

  for (currentCycle = 0uz; currentCycle < numberOfPreInitializationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    performCycle();

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        if (outputToFiles)
        {
          std::ostream stream(streams[system_id].rdbuf());
          std::print(stream, "{}",
                     system.writePreInitializationStatusReport(currentCycle, numberOfPreInitializationCycles));
          std::flush(stream);
        }

        ++system_id;
      }
    }

    if (callBackEvery != 0uz && currentCycle % callBackEvery == 0uz)
    {
      if (call_back_function)
      {
        call_back_function();
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    checkpointIfDue(currentCycle);

    for (std::size_t system_id{0}; System& system : systems)
    {
      if (outputToFiles) system.writePropertiesEvolution(system_id, absoluteCurrentCycle);

      ++system_id;
    }

    if (writeRestartEvery && (currentCycle + 1uz) % writeRestartEvery == 0uz)
    {
      // write restart
      if (outputToFiles)
      {
        for (std::size_t system_id{0}; System& system : systems)
        {
          system.writeRestartFile(system_id);

          ++system_id;
        }
      }
    }

    t2 = std::chrono::steady_clock::now();

    totalPreInitializationSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);

  continuePreInitializationStage:;
  }
}

void MonteCarlo::initialize(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  std::chrono::steady_clock::time_point t1, t2;

  if (simulationStage == SimulationStage::Initialization) goto continueInitializationStage;
  simulationStage = SimulationStage::Initialization;

  for (std::size_t system_id{0}; System& system : systems)
  {
    system.precomputeTotalRigidEnergy();
    system.runningEnergies = system.computeTotalEnergies();

    if (outputToFiles)
    {
      if(system_id >= streams.size())
      {
        throw std::runtime_error("Output not opened, did you forgot to call 'setup'?\n");
      }

      std::ostream stream(streams[system_id].rdbuf());
      stream << system.runningEnergies.printMC("Recomputed from scratch");
      std::print(stream, "\n\n\n\n");

      system.writeRestartFile(system_id);
    }

    ++system_id;
  }

  for (currentCycle = 0uz; currentCycle < numberOfInitializationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    performCycle();

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        if (outputToFiles)
        {
          std::ostream stream(streams[system_id].rdbuf());
          // Consistency guard of the incrementally maintained Monte Carlo cell list (O(N), once per report).
          if (!system.verifyCellList())
          {
            throw std::runtime_error(
                std::format("Initialization: Monte Carlo cell list inconsistent with the atom positions at cycle {}",
                            currentCycle));
          }
          std::print(stream, "{}", system.writeInitializationStatusReport(currentCycle, numberOfInitializationCycles));
          std::flush(stream);
        }

        ++system_id;
      }
    }

    if (callBackEvery != 0uz && currentCycle % callBackEvery == 0uz)
    {
      if(call_back_function)
      {
        call_back_function();
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    checkpointIfDue(currentCycle);

    for (std::size_t system_id{0}; System& system : systems)
    {
      if (outputToFiles) system.writePropertiesEvolution(system_id, absoluteCurrentCycle);

      ++system_id;
    }

    if (writeRestartEvery && (currentCycle + 1uz) % writeRestartEvery == 0uz)
    {
      // write restart
      if (outputToFiles)
      {
        for (std::size_t system_id{0}; System& system : systems)
        {
          system.writeRestartFile(system_id);

          ++system_id;
        }
      }
    }

    t2 = std::chrono::steady_clock::now();

    totalInitializationSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);

  continueInitializationStage:;
  }
}

void MonteCarlo::equilibrate(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  std::chrono::steady_clock::time_point t1, t2;

  requireOpenedOutput(outputToFiles, streams.size(), systems.size());
  if (simulationStage == SimulationStage::Equilibration) goto continueEquilibrationStage;
  simulationStage = SimulationStage::Equilibration;
  productionCycleLength.clear();

  for (System& system : systems)
  {
    system.runningEnergies = system.computeTotalEnergies();

    for (Component& component : system.components)
    {
      component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
      component.lambdaGC.clear();
      if (component.usesGibbsConventionalCFCMC())
      {
        component.lambdaGibbs.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize,
                                                  true);
        component.lambdaGibbs.clear();
      }
    }

    system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
    system.pairSwapLambdaClearBookkeeping();

    system.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
    system.reactionLambdaClearBookkeeping();
  };

  for (currentCycle = 0uz; currentCycle < numberOfEquilibrationCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    performCycle();

    // the molecule count of the second half of the equilibration sets the length of a production cycle
    // (the length of an automatic equilibration is not known yet: the count restarts at every power of two, which
    // leaves at most the second half)
    if (automaticEquilibration && std::has_single_bit(currentCycle)) productionCycleLength.clear();
    if (automaticEquilibration || currentCycle >= numberOfEquilibrationCycles / 2uz)
    {
      productionCycleLength.sample(std::transform_reduce(
          systems.begin(), systems.end(), 0uz, std::plus<>{},
          [](const System& system) { return system.numberOfMolecules(); }));
    }

    for (System& system : systems)
    {
      system.samplePropertiesEvolution(absoluteCurrentCycle);
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        if (outputToFiles)
        {
          std::ostream stream(streams[system_id].rdbuf());
          // Consistency guard of the incrementally maintained Monte Carlo cell list (O(N), once per report).
          if (!system.verifyCellList())
          {
            throw std::runtime_error(std::format(
                "Equilibration: Monte Carlo cell list inconsistent with the atom positions at cycle {}", currentCycle));
          }
          std::print(stream, "{}", system.writeEquilibrationStatusReportMC(currentCycle, numberOfEquilibrationCycles));
          std::flush(stream);
        }

        ++system_id;
      }
    }

    if (callBackEvery != 0uz && currentCycle % callBackEvery == 0uz)
    {
      if(call_back_function)
      {
        call_back_function();
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    if ((currentCycle + 1uz) % rescaleWangLandauEvery == 0uz)
    {
      const PropertyLambdaProbabilityHistogram::WangLandauPhase adjust =
          automaticEquilibration ? PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactorsWhenFlat
                                 : PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors;
      // The fractional molecule of the serial Gibbs CFCMC swaps is in one of the two boxes at a time and walks the
      // GC lambda of both: flat is the histogram of the two together, and the scaling factor is halved for both
      // at once ('wangLandauHistogramsAreFlat'). Decided here, before a histogram of the pair is reset.
      const auto walksBothBoxes = [&](std::size_t componentId)
      {
        return systems.size() == 2uz &&
               std::ranges::all_of(
                   systems, [&](const System& system)
                   {
                     return componentId < system.components.size() &&
                            componentId < system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC.size() &&
                            system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC[componentId] > 0uz;
                   });
      };
      std::vector<std::uint8_t> flatInBothBoxes(systems.front().components.size(), std::uint8_t{0});
      for (std::size_t componentId = 0; automaticEquilibration && componentId < flatInBothBoxes.size(); ++componentId)
      {
        if (!walksBothBoxes(componentId)) continue;
        flatInBothBoxes[componentId] = PropertyLambdaProbabilityHistogram::wangLandauHistogramsAreFlat(
                                           systems[0].components[componentId].lambdaGC,
                                           systems[1].components[componentId].lambdaGC)
                                           ? std::uint8_t{1}
                                           : std::uint8_t{0};
      }
      for (std::size_t system_id{0}; System& system : systems)
      {
        for (std::size_t componentId = 0; Component& component : system.components)
        {
          const std::size_t id = componentId++;
          if (automaticEquilibration && walksBothBoxes(id))
          {
            if (flatInBothBoxes[id])
            {
              component.lambdaGC.WangLandauIteration(
                  PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
            }
          }
          else
          {
            component.lambdaGC.WangLandauIteration(adjust);
          }
          if (component.usesGibbsConventionalCFCMC())
          {
            component.lambdaGibbs.WangLandauIteration(adjust, true);
          }
        }

        system.pairSwapLambdaWangLandauIteration(adjust);

        system.reactionLambdaWangLandauIteration(adjust);

        if (outputToFiles)
        {
          std::filesystem::create_directories("bias_factors");
          for (Component& component : system.components)
          {
            component.lambdaGC.writeBiasingFile(
                std::format("bias_factors/lambda_bias_{}.s{}.json", component.name, system_id));
            if (component.usesGibbsConventionalCFCMC())
            {
              component.lambdaGibbs.writeBiasingFile(
                  std::format("bias_factors/lambda_gibbs_bias_{}.s{}.json", component.name, system_id));
            }
          }
          system.pairSwapLambdaWriteBiasingFiles(system_id);
          system.reactionLambdaWriteBiasingFiles(system_id);
        }

        ++system_id;
      }
    }

    if (automaticEquilibration)
    {
      double largest = 0.0;
      for (const System& system : systems)
      {
        largest = std::max(largest, system.largestLambdaWangLandauFactor().value_or(0.0));
      }
      const bool converged = largest <= lambdaWangLandauTarget;
      // the stage ends with this cycle (before the checkpoint below is written)
      if (converged && (currentCycle + 1uz) % rescaleWangLandauEvery == 0uz)
      {
        numberOfEquilibrationCycles = currentCycle + 1uz;
      }
      if (outputToFiles && currentCycle + 1uz == numberOfEquilibrationCycles)
      {
        for (std::ofstream& file : streams)
        {
          std::ostream stream(file.rdbuf());
          std::print(stream, "{}: {} cycles, largest Wang-Landau factor of the lambda bias {:.3e} (target {:.1e})\n\n",
                     converged ? "Automatic equilibration converged"
                               : "WARNING: automatic equilibration reached its limit, the lambda bias has NOT converged",
                     numberOfEquilibrationCycles, largest, lambdaWangLandauTarget);
          std::flush(stream);
        }
      }
    }

    for (std::size_t system_id{0}; System& system : systems)
    {
      if (outputToFiles) system.writePropertiesEvolution(system_id, absoluteCurrentCycle);

      ++system_id;
    }

    checkpointIfDue(currentCycle);

    if (writeRestartEvery && (currentCycle + 1uz) % writeRestartEvery == 0uz)
    {
      // write restart
      if (outputToFiles)
      {
        for (std::size_t system_id{0}; System& system : systems)
        {
          system.writeRestartFile(system_id);

          ++system_id;
        }
      }
    }

    t2 = std::chrono::steady_clock::now();

    totalEquilibrationSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);

  continueEquilibrationStage:;
  }
}

void MonteCarlo::sampleProductionProperties(std::size_t sampleIndex)
{
  Raspa27Scope p27_sampling("sampling");
  // the weight of a box of the Gibbs CFCMC moves depends on the other box: on its molecules for the conventional
  // moves, and on the fractional molecule it holds for the serial swaps
  System::shareGibbsState(systems);
  for (std::size_t system_id{0}; System& system : systems)
  {
    // the virial of this configuration before it is sampled: sampleProperties adds the current excess pressure to
    // the pressure averages, and computed after it the first cycle sampled no virial and the others an earlier one
    bool freshPressure = false;
    std::chrono::steady_clock::duration freshPressureTime{};
    if (sampleIndex % 10uz == 0uz || sampleIndex % printEvery == 0uz)
    {
      const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
      Raspa27Scope p27_pressure("energy_pressure_sampling");
      system.updateMolecularPressureForMC();
      freshPressure = true;
      freshPressureTime = std::chrono::steady_clock::now() - start;
    }
    // (the pressure is sampled in the cycles its tensor was computed for)
    system.sampleProperties(system_id, estimation.currentBin, sampleIndex, false, freshPressure);
    if (system.forceBasedRDFSampleDue(sampleIndex))
    {
      system.sampleForceBasedRDFWithFullGradients(sampleIndex, estimation.currentBin);
    }

    if (sampleIndex % 10uz == 0uz || sampleIndex % printEvery == 0uz)
    {
      system.mc_moves_cputime.energyPressureComputation += freshPressureTime;
      system.averageEnergies.addSample(estimation.currentBin, system.currentEnergyStatus, system.weight());

      if (system.hasMolecularPressure() && std::getenv("RASPA_PRESSURE_FD") != nullptr &&
          sampleIndex % printEvery == 0uz)
      {
        double analyticExcess =
            system.mbx.currentIsotropicExcessPressure.value_or(system.currentExcessPressureTensor.trace() / 3.0);
        double deltaFD = 1e-5;
        SimulationBox boxP = system.simulationBox.scaled(std::cbrt(1.0 + deltaFD));
        SimulationBox boxM = system.simulationBox.scaled(std::cbrt(1.0 - deltaFD));
        auto posP = system.scaledCenterOfMassPositions(system.simulationBox, boxP);
        auto posM = system.scaledCenterOfMassPositions(system.simulationBox, boxM);
        double eP = (Interactions::computeInterMolecularEnergy(system.forceField, boxP, posP.second) +
                     Interactions::computeInterMolecularTailEnergyAggregated(
                         system.forceField, boxP, system.effectiveNumberOfPseudoAtomsVDW,
                         system.fractionalPseudoAtomCountsPerGroup))
                        .potentialEnergy();
        double eM = (Interactions::computeInterMolecularEnergy(system.forceField, boxM, posM.second) +
                     Interactions::computeInterMolecularTailEnergyAggregated(
                         system.forceField, boxM, system.effectiveNumberOfPseudoAtomsVDW,
                         system.fractionalPseudoAtomCountsPerGroup))
                        .potentialEnergy();
        double fdExcess = -(eP - eM) / (boxP.volume - boxM.volume);
        std::print(std::cerr,
                   "[RASPA_PRESSURE_FD] cycle={} analytic={:.8e} FD={:.8e} delta={:.8e} relative={:.4e}\n",
                   sampleIndex, analyticExcess, fdExcess, analyticExcess - fdExcess,
                   std::abs(analyticExcess - fdExcess) / std::max(1.0, std::abs(fdExcess)));
      }
    }

    ++system_id;
  }
}

void MonteCarlo::production(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  MBXProductionMeter meter;
  const bool resumedSegment = simulationStage == SimulationStage::Production;
  mbxPerformanceSummary = nullptr;
  std::chrono::steady_clock::time_point t1, t2;

  requireOpenedOutput(outputToFiles, streams.size(), systems.size());
  for (auto& system : systems) system.mutualMC = {};
  if (outputToFiles)
    for (std::size_t i = 0; i < systems.size(); ++i)
    {
      // (a block in flight at a restart carries the reference it started with)
      const bool surrogateBlocks =
          mbxBlockClock.candidate
              ? !mbxBlockClock.classicalReference
              : configuredMBXBlockLength(systems[i]) > 0 && !systems[i].mbx.blockClassicalReference.value_or(false);
      systems[i].beginHostGuestLog(i, resumedSegment, resumedSegment ? currentCycle + 1 : 0, surrogateBlocks);
    }
  // The energy-bias maps adapt to a moving host until here. The sampled chain uses fixed proposal rules.
  for (System& system : systems) system.fixEnergyBiasGridsForProduction();
  if (simulationStage == SimulationStage::Production) goto continueProductionStage;
  simulationStage = SimulationStage::Production;
  inductionFraction.startProduction();
  mbxBlockClock.startProduction();

  for (System& system : systems)
  {
    system.runningEnergies = system.computeTotalEnergies();

    system.mc_moves_statistics.clearMoveStatistics();
    system.mbx.startProduction();
    system.mc_moves_cputime.clearTimingStatistics();

    for (Component& component : system.components)
    {
      component.mc_moves_statistics.clearMoveStatistics();
      component.mc_moves_cputime.clearTimingStatistics();

      component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
      component.lambdaGC.clear();
      if (component.usesGibbsConventionalCFCMC())
      {
        component.lambdaGibbs.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize, true);
        component.lambdaGibbs.clear();
      }
    }

    system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
    system.pairSwapLambdaClearBookkeeping();

    system.reactionLambdaFinalize();
    system.reactionLambdaClearBookkeeping();
  };

  // every lambda bias to a minimum of zero, histogram by histogram (see System::normalizeLambdaBiasFactors)
  System::normalizeLambdaBiasFactors(systems);

  if (outputToFiles)
  {
    std::filesystem::create_directories("bias_factors");
    for (std::size_t system_id{0}; System& system : systems)
    {
      for (Component& component : system.components)
      {
        component.lambdaGC.writeBiasingFile(
            std::format("bias_factors/lambda_bias_{}.s{}.json", component.name, system_id));
        if (component.usesGibbsConventionalCFCMC())
        {
          component.lambdaGibbs.writeBiasingFile(
              std::format("bias_factors/lambda_gibbs_bias_{}.s{}.json", component.name, system_id));
        }
      }
      system.pairSwapLambdaWriteBiasingFiles(system_id);
      system.reactionLambdaWriteBiasingFiles(system_id);

      ++system_id;
    }
  }

  // the number of steps of a production cycle is fixed here (see 'ProductionCycleLength')
  productionCycleLength.fix(
      std::transform_reduce(systems.begin(), systems.end(), 0uz, std::plus<>{},
                            [](const System& system) { return system.numberOfMolecules(); }),
      systems.front().numerOfAdsorbateComponents());
  for (std::size_t system_id{0}; system_id != streams.size(); ++system_id)
  {
    std::ostream stream(streams[system_id].rdbuf());
    std::print(stream, "Production: {} Monte Carlo steps per cycle (fixed for the whole production stage)\n\n",
               productionCycleLength.stepsPerCycle);
  }

  numberOfSteps = 0uz;
  for (currentCycle = 0uz; currentCycle < numberOfProductionCycles; ++currentCycle, ++absoluteCurrentCycle)
  {
    meter.prepare(systems, currentCycle, numberOfSteps, resumedSegment);
    t1 = std::chrono::steady_clock::now();
    meter.enterCycle(t1);
    if (raspa27_begin_cycle) raspa27_begin_cycle(currentCycle);

    estimation.setCurrentSample(currentCycle);

    {
      const bool blockCycle = mbxBlockClock.candidate || configuredMBXBlockLength(systems.front());
      performCycle();
      if (!blockCycle) sampleProductionProperties(currentCycle);
    }
    for (System& system : systems) system.samplePropertiesEvolution(absoluteCurrentCycle);

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        const std::string inductionStatus =
            sampleMBXInductionFraction(system, mbxBlockClock, inductionFraction, currentCycle);
        if (outputToFiles)
        {
          std::ostream stream(streams[system_id].rdbuf());
          // Consistency guard of the incrementally maintained Monte Carlo cell list (O(N), once per report).
          if (!system.verifyCellList())
          {
            throw std::runtime_error(std::format(
                "Production: Monte Carlo cell list inconsistent with the atom positions at cycle {}", currentCycle));
          }
          std::string status_line{std::format("Current cycle: {} out of {}\n", currentCycle, numberOfProductionCycles)};
          std::print(stream, "{}",
                     system.writeProductionStatusReportMC(status_line,
                                                          std::make_pair(currentCycle, numberOfProductionCycles)));
          std::print(stream, "{}", inductionStatus);
          std::flush(stream);
        }

        ++system_id;
      }
    }

    if (callBackEvery != 0uz && currentCycle % callBackEvery == 0uz)
    {
      if(call_back_function)
      {
        call_back_function();
      }
    }

    for (std::size_t system_id{0}; System& system : systems)
    {
      if (outputToFiles)
      {
        system.writeHostGuestLog(currentCycle + 1);
        system.writeSampledPropertiesMC(system_id, currentCycle);
        if (printEvery && (currentCycle + 1uz) % printEvery == 0uz)
          system.writeProductionFrame(system_id, currentCycle + 1uz);
      }

      ++system_id;
    }

    for (std::size_t system_id{0}; System& system : systems)
    {
      if (outputToFiles) system.writePropertiesEvolution(system_id, absoluteCurrentCycle);

      ++system_id;
    }


    checkpointIfDue(currentCycle);

    if (writeRestartEvery && (currentCycle + 1uz) % writeRestartEvery == 0uz)
    {
      // write restart
      if (outputToFiles)
      {
        for (std::size_t system_id{0}; System& system : systems)
        {
          system.writeRestartFile(system_id);

          ++system_id;
        }
      }
    }

    t2 = std::chrono::steady_clock::now();
    meter.leaveCycle(t2);
    if (raspa27_end_cycle) raspa27_end_cycle(std::chrono::duration_cast<std::chrono::nanoseconds>(t2 - t1).count());
    switch (simulationStage)
    {
      case SimulationStage::Initialization:
        totalInitializationSimulationTime += (t2 - t1);
        break;
      case SimulationStage::Equilibration:
        totalEquilibrationSimulationTime += (t2 - t1);
        break;
      case SimulationStage::Production:
        totalProductionSimulationTime += (t2 - t1);
        break;
      default:
        throw std::runtime_error("Unexpected simulation stage");
    }
    totalSimulationTime += (t2 - t1);

  continueProductionStage:;
  }

  mbxPerformanceSummary = meter.finish(numberOfSteps);

  // Carry out last write of properties after simulation has finished
  if (outputToFiles)
  {
    // Write out last status
    for (std::size_t system_id{0}; System& system : systems)
    {
      system.writeRestartFile(system_id);

      system.forceField.initializeAutomaticCutOff(system.simulationBox);

      system.updateMolecularPressureForMC();

      system.loadings =
          LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

      std::ostream stream(streams[system_id].rdbuf());

      std::print(stream, "\n");
      std::print(stream, "========================================================================================================================\n");
      std::print(stream, "                             Simulation finished!\n");
      std::print(stream, "========================================================================================================================\n");
      std::print(stream, "\n");

      std::string status_line{std::format("Final state after {} cycles\n", numberOfProductionCycles)};
      std::print(stream, "{}", system.writeProductionStatusReportMC(status_line));
      std::flush(stream);

      // (cycle 0 passes the 'writeEvery' gate of every writer: with the number of the last cycle the final state
      // was written only when the number of production cycles was a multiple of each 'writeEvery')
      system.writeSampledPropertiesMC(system_id, 0uz);
      system.writePropertiesEvolution(system_id, absoluteCurrentCycle, true);

      ++system_id;
    }
  }
}

void MonteCarlo::output()
{
  // (What a box of the conventional Gibbs CFCMC moves knows of the other one is no part of a restart file: a run
  // that is read back with no cycles left wrote its lambda statistics without the bias of the other box.)
  System::shareGibbsState(systems);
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
  total.countPairedMovesOnce({Move::Types::GibbsVolume});
  countTotal.countPairedMovesOnce({Move::Types::GibbsVolume});

  for (std::size_t system_id{0}; System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());

    // The drift is a check of the running energy. MBX must calculate the final state again. Thus the stored
    // energy of this state is not used.
    RunningEnergy recomputedEnergies = withoutMBXStateReuse(system, [&] { return system.computeTotalEnergies(); });
    RunningEnergy drift = system.runningEnergies - recomputedEnergies;
    stream << system.runningEnergies.printMCDiff(recomputedEnergies);

    std::print(stream, "\n\n");

    std::print(stream, "Monte-Carlo moves statistics\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", system.writeMCMoveStatistics());
    // Snapshot before the raw-energy report makes additional, non-sampling calls.
    if (system.usesMBX()) outputJsons[system_id]["output"]["MBXMCExecution"] = system.jsonMBXMCExecution();
    std::print(stream, "{}", system.writeMBXStatistics());

    std::print(stream, "Production run counting of the MC moves summed over systems and components\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", countTotal.writeMCMoveStatistics(numberOfSteps));

    std::print(stream, "\n\n");

    std::print(stream, "Production run CPU timings of the MC moves\n");
    std::print(stream, "========================================================================================================================\n\n");

    for (std::size_t componentId{0}; const Component& component : system.components)
    {
      std::print(stream, "{}",
                 component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));

      ++componentId;
    }
    std::print(stream, "{}", system.mc_moves_cputime.writeMCMoveCPUTimeStatistics());
    std::print(stream, "{}", MC_Moves::hybridMCForceEngineReport(system));

    std::print(stream, "Production run CPU timings of the MC moves summed over systems and components\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", total.writeMCMoveCPUTimeStatistics(totalProductionSimulationTime));
    if (totalGridCreationTime.count() > 1e-4)
    {
      std::print(stream, "Grid creation time:             {:14f} [s]\n", totalGridCreationTime.count());
    }
    std::print(stream, "Pre-initialization simulation time: {:14f} [s]\n",
               totalPreInitializationSimulationTime.count());
    std::print(stream, "Initalization simulation time:  {:14f} [s]\n", totalInitializationSimulationTime.count());
    std::print(stream, "Equilibration simulation time:  {:14f} [s]\n", totalEquilibrationSimulationTime.count());
    std::print(stream, "Production simulation time:     {:14f} [s]\n", totalProductionSimulationTime.count());
    std::print(stream, "Total simulation time:          {:14f} [s]\n", totalSimulationTime.count());
    std::print(stream, "\n\n");

    std::print(
        stream, "{}",
        system.averageEnergies.writeAveragesStatistics(system.hasExternalField, system.framework, system.components,
                                                     system.usesMBX()));

    if (system.hasMolecularPressure() && !(system.framework.has_value() && !system.framework->hasMobileAtoms()))
    {
      std::print(stream, "{}", system.averagePressure.writeAveragesStatistics(!system.usesIsotropicMBXPressure()));
    }

    std::print(
        stream, "{}",
        system.averageEnthalpiesOfAdsorption.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(
        stream, "{}",
        system.averagePartialMolarProperties.writeAveragesStatistics(system.swappableComponents, system.components));
    std::print(stream, "{}",
               system.averageLoadings.writeAveragesStatistics(
                   system.components, system.frameworkMass(),
                   system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));

    std::flush(stream);

    if (outputJsons[system_id].contains("output"))
    {
      outputJsons[system_id]["output"].erase("MBXPerformanceSummary");
      outputJsons[system_id]["output"].erase("MBXRunTotalPerformanceSummary");
    }
    if (!mbxPerformanceSummary.is_null() &&
        system_id == mbxPerformanceSummary.at("system_indices").at(0).get<std::size_t>())
    {
      outputJsons[system_id]["output"]["MBXPerformanceSummary"] = mbxPerformanceSummary;
      std::print(stream, "{}", formatMBXProductionSummary(mbxPerformanceSummary));
    }

    // json statistics
    reportMBXBlocks(outputJsons[system_id]["output"], system, mbxBlockClock, inductionFraction, numberOfSteps,
                    printEvery);
    if (system.forceField.mutualPolarization())
    {
      const auto& mc = system.mutualMC;
      const double mean = mc.solves ? static_cast<double>(mc.iterations) / static_cast<double>(mc.solves) : 0.0;
      std::print(stream, "Mutual polarization in this production segment: {} screened, {} PCG solves, {} accepted, "
                         "{:.3f} mean iterations, {} maximum, {:.6e} maximum relative residual\n",
                 mc.screens, mc.solves, mc.accepted, mean, mc.maximumIterations, mc.maximumRelativeResidual);
      outputJsons[system_id]["output"]["mutualPolarization"] = {
          {"screened", mc.screens}, {"solves", mc.solves}, {"accepted", mc.accepted},
          {"averageIterations", mean}, {"maximumIterations", mc.maximumIterations},
          {"maximumRelativeResidual", mc.maximumRelativeResidual}};
    }
    outputJsons[system_id]["output"]["runningEnergies"] = system.runningEnergies.jsonMC();
    outputJsons[system_id]["output"]["recomputedEnergies"] = recomputedEnergies.jsonMC();
    outputJsons[system_id]["output"]["drift"] = drift.jsonMC();
    reportMBXFinalState(outputJsons[system_id]["output"], system);

    outputJsons[system_id]["output"]["MCMoveStatistics"]["system"] = system.jsonMCMoveStatistics();
    // outputJsons[system.systemId]["output"]["MCMoveStatistics"]["summedOverAllSystems"] =
    //    countTotal.jsonAllSystemStatistics(numberOfSteps);

    outputJsons[system_id]["output"]["cpuTimings"]["summedSystemsAndComponents"] =
        total.jsonOverallMCMoveCPUTimeStatistics(totalProductionSimulationTime);
    outputJsons[system_id]["output"]["cpuTimings"]["gridCreation"] = totalGridCreationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["preInitialization"] =
        totalPreInitializationSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["initialization"] = totalInitializationSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["equilibration"] = totalEquilibrationSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["production"] = totalProductionSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["total"] = totalSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["system"] =
        system.mc_moves_cputime.jsonSystemMCMoveCPUTimeStatistics();

    outputJsons[system_id]["properties"]["averageEnergies"] =
        system.averageEnergies.jsonAveragesStatistics(system.hasExternalField, system.framework, system.components);
    if (system.hasMolecularPressure())
      outputJsons[system_id]["properties"]["averagePressure"] =
          system.averagePressure.jsonAveragesStatistics(!system.usesIsotropicMBXPressure());
    else
      outputJsons[system_id]["properties"]["averagePressure"] = nullptr;
    outputJsons[system_id]["properties"]["averageLoadings"] = system.averageLoadings.jsonAveragesStatistics(
        system.components, system.frameworkMass(),
        system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; }));
    outputJsons[system_id]["properties"]["averageEnthalpy"] =
        system.averageEnthalpiesOfAdsorption.jsonAveragesStatistics(system.swappableComponents, system.components);
    if (system.mbx.acceleration.keepCacheOnCheckpointWrite || system.mbx.acceleration.bufferedEnergyLog)
      outputJsons[system_id]["output"]["mbxCheckpointIO"] = {
          {"retainedCacheCheckpointWrites", system.retainedCacheCheckpointWrites},
          {"acceptedLogSnapshotFlushes", system.acceptedLogSnapshotFlushes}};
    outputJsons[system_id]["properties"]["averagePartialMolarProperties"] =
        system.averagePartialMolarProperties.jsonAveragesStatistics(system.swappableComponents, system.components);

    for (const Component& component : system.components)
    {
      // outputJsons[system.systemId]["output"]["MCMoveStatistics"][component.name]["percentage"] =
      //     component.mc_moves_statistics.jsonMCMoveStatistics(numberOfSteps);
      outputJsons[system_id]["output"]["cpuTimings"][component.name] =
          component.mc_moves_cputime.jsonComponentMCMoveCPUTimeStatistics();
    }

    std::ofstream json(outputJsonFileNames[system_id]);
    json << outputJsons[system_id].dump(4);

    ++system_id;
  }
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const MonteCarlo& mc)
{
  archive << mc.versionNumber;

  archive << mc.outputToFiles;
  archive << mc.random;

  archive << mc.numberOfProductionCycles;
  archive << mc.numberOfPreInitializationCycles;
  archive << mc.numberOfInitializationCycles;
  archive << mc.numberOfEquilibrationCycles;
  archive << mc.automaticEquilibration;
  archive << mc.numberOfSteps;

  archive << mc.printEvery;
  archive << mc.writeBinaryRestartEvery;
  archive << mc.rescaleWangLandauEvery;
  archive << mc.optimizeMCMovesEvery;

  archive << mc.currentCycle;
  archive << mc.simulationStage;

  archive << mc.systems;
  // the JSON output so far: its header (version, seed, initial conditions) is written by setup(), which a resumed
  // run skips, so the final output written after a restart lost it
  {
    std::vector<std::string> jsons;
    for (const nlohmann::json& json : mc.outputJsons) jsons.push_back(json.dump());
    archive << jsons;
  }
  archive << mc.fractionalMoleculeSystem;

  archive << mc.estimation;

  // the overall cycle number that indexes the property-evolution samples
  archive << mc.absoluteCurrentCycle;

  // not written: totalGridCreationTime

  // the fixed number of steps of a production cycle
  archive << mc.productionCycleLength.moleculeCountSum;
  archive << mc.productionCycleLength.numberOfSamples;
  archive << mc.productionCycleLength.stepsPerCycle;
  archive << mc.productionCycleLength.fixed;

  archive << mc.totalPreInitializationSimulationTime;
  archive << mc.totalInitializationSimulationTime;
  archive << mc.totalEquilibrationSimulationTime;
  archive << mc.totalProductionSimulationTime;
  archive << mc.totalSimulationTime;

  // (version 2)
  archive << mc.writeRestartEvery;
  writeMBXBlockClock(archive, mc.mbxBlockClock, mc.inductionFraction, mc.systems);

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, MonteCarlo& mc)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber == 0 || versionNumber > mc.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'MonteCarlo' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }
  archive >> mc.outputToFiles;
  archive >> mc.random;

  archive >> mc.numberOfProductionCycles;
  archive >> mc.numberOfPreInitializationCycles;
  archive >> mc.numberOfInitializationCycles;
  archive >> mc.numberOfEquilibrationCycles;
  mc.automaticEquilibration = false;
  if (versionNumber >= 2) archive >> mc.automaticEquilibration;
  archive >> mc.numberOfSteps;

  archive >> mc.printEvery;
  archive >> mc.writeBinaryRestartEvery;
  archive >> mc.rescaleWangLandauEvery;
  archive >> mc.optimizeMCMovesEvery;

  archive >> mc.currentCycle;
  archive >> mc.simulationStage;

  archive >> mc.systems;
  {
    std::vector<std::string> jsons;
    archive >> jsons;
    mc.outputJsons.clear();
    for (const std::string& json : jsons) mc.outputJsons.push_back(nlohmann::json::parse(json));
  }
  archive >> mc.fractionalMoleculeSystem;

  archive >> mc.estimation;

  archive >> mc.absoluteCurrentCycle;

  // not written: totalGridCreationTime

  archive >> mc.productionCycleLength.moleculeCountSum;
  archive >> mc.productionCycleLength.numberOfSamples;
  archive >> mc.productionCycleLength.stepsPerCycle;
  archive >> mc.productionCycleLength.fixed;

  archive >> mc.totalPreInitializationSimulationTime;
  archive >> mc.totalInitializationSimulationTime;
  archive >> mc.totalEquilibrationSimulationTime;
  archive >> mc.totalProductionSimulationTime;
  archive >> mc.totalSimulationTime;

  mc.mbxBlockClock = {};
  mc.inductionFraction = {};
  if (versionNumber >= 2)
  {
    archive >> mc.writeRestartEvery;
    readMBXBlockClock(archive, mc.mbxBlockClock, mc.inductionFraction, mc.systems);
  }

  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("MonteCarlo: Invalid magic number {} at the end of the restart data\n",
                                         magicNumber));
  }
  return archive;
}
