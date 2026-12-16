module;
#include "../raspa27_profile.hpp"

module monte_carlo;

import std;
import json;
import mbx_engine;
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
import mbx_proposal_performance;
import mbx_production_performance;
import mbx_scope_diagnostics;
import ewald_structure_factor;

#include "../mbx/mbx_grand_block.hpp"

// The tuning pilot needs configuredGrandBlockLength from the block driver.
#include "../mbx/autotune.inc"

namespace
{
// Calls f with the reuse of stored MBX state energies set to off, then sets the previous value again.
// A recalculation that is a check must not get the stored energy of the same state.
template <typename F>
auto withoutMBXStateReuse(System& system, F&& f)
{
  struct Restore
  {
    System& system;
    std::optional<bool> previous;
    ~Restore() { system.mbxReuseStateEnergy = previous; }
  } restore{system, system.mbxReuseStateEnergy};
  system.mbxReuseStateEnergy = false;
  return f();
}
}  // namespace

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
  MBXDiagnostics::Window runWindow;
  runWindow.open(systems);
  measureRunCycles = runWindow.active();
  runDiagnosticCycles = {};
  runDiagnosticSteps = {};
  mbxRunTotalPerformance = nullptr;
  const bool resumedRun = simulationStage != SimulationStage::Uninitialized;
  const auto runStart = std::chrono::steady_clock::now();
  if (mbxBlockClock.wasteRecycling.enabled && (systems.empty() || !configuredGrandBlockLength(systems.front())))
    throw std::invalid_argument("MBXBlockWasteRecycling requires a positive MBXCBMCBlockLength");
  for (const System& system : systems)
  {
    if (system.mbxBlockClassicalReference.value_or(false) && !configuredGrandBlockLength(system))
      throw std::invalid_argument("MBXBlockClassicalReference requires a positive MBXCBMCBlockLength");
    if (system.mbxBlockDuringEquilibration.value_or(false) && !configuredGrandBlockLength(system))
      throw std::invalid_argument("MBXBlockDuringEquilibration requires a positive MBXCBMCBlockLength");
    const auto framePolicy = system.mbxMCAcceleration.requested.find("MBXWriteProductionFrames");
    if (framePolicy != system.mbxMCAcceleration.requested.end() && framePolicy->second &&
        (configuredGrandBlockLength(system) || mbxBlockClock.candidate))
      throw std::invalid_argument("MBXWriteProductionFrames requires a resolved, unblocked Monte Carlo state");
    system.validateMBXMonteCarloConfiguration();
  }
  if (!systems.empty() && (mbxBlockClock.candidate || configuredGrandBlockLength(systems.front())))
    validateGrandBlock(systems);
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
    mbxRunTotalPerformance =
        runWindow.finish(resumedRun ? "Total run (resumed process segment)" : "Total run", elapsed,
                         std::accumulate(runDiagnosticCycles.begin(), runDiagnosticCycles.end(), std::size_t{}),
                         std::accumulate(runDiagnosticSteps.begin(), runDiagnosticSteps.end(), std::size_t{}));
    constexpr std::array<const char*, 4> stages{"preinitialization", "initialization", "equilibration", "production"};
    for (std::size_t i = 0; i < stages.size(); ++i)
      mbxRunTotalPerformance["stage_counts"][stages[i]] = {{"cycles", runDiagnosticCycles[i]},
                                                           {"mc_steps", runDiagnosticSteps[i]}};
    mbxRunTotalPerformance["boundaries"] =
        "MonteCarlo::run after counter setup through native teardown and log flush; final diagnostics serialization "
        "excluded";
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
  measureRunCycles = false;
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

    // The input reader refuses this combination; a system put together in code reaches the driver without that
    // check. The polarization field of the framework is taken from the structure factor of its lab-fixed atoms:
    // the charges of mobile framework atoms are missing from the Monte Carlo field differences, and the energies
    // drift.
    if (system.forceField.computePolarization && system.framework.has_value() && system.framework->hasMobileAtoms())
    {
      throw std::runtime_error(
          "Monte Carlo with 'ComputePolarization' is not supported with a flexible or mixed framework (its mobile "
          "atoms are not part of the framework field)\n");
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
    if (!system.mbxMCAcceleration.autoTune) continue;
    MBXTuning::tune(system, random.seed, systems.size() == 1, printEvery, numberOfProductionCycles);
    if (outputToFiles && system.mbxMCAcceleration.tuneReport)
      streams.at(i) << "MBX AutoTune " << system.mbxMCAcceleration.tuneReport->dump() << '\n';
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
  const bool equilibrationBlocks = equilibration && systems.front().mbxBlockDuringEquilibration.value_or(false);
  const auto completedAtStart = mbxBlockClock.completed;
  std::size_t selectedInBlocks{}, extraSelections{};
  if (production || equilibrationBlocks || (equilibration && mbxBlockClock.candidate))
  {
    const auto blockLength = production || equilibrationBlocks ? configuredGrandBlockLength(systems.front()) : 0uz;
    if (production)
    {
      const auto fixedSteps = readStepCount("RASPA_MBX_STEPS_PER_CYCLE");
      if (fixedSteps) numberOfStepsPerCycle = fixedSteps;
    }
    // Keep the proposal parameters fixed until the block acceptance test. Complete the block
    // before adjusting move sizes or starting production, even if it extends past the cycle.
    const bool finishBeforeBoundary = equilibration &&
        (currentCycle % optimizeMCMovesEvery == 0 || currentCycle + 1 == numberOfEquilibrationCycles ||
         // (an automatic equilibration can end here)
         (automaticEquilibration && (currentCycle + 1) % rescaleWangLandauEvery == 0));

    if (blockLength || mbxBlockClock.candidate)
    {
      validateGrandBlock(systems);
      const GrandBlockMoves moves(systems.front());
      while (selectedInBlocks < numberOfStepsPerCycle && (mbxBlockClock.candidate || blockLength))
      {
        // A checkpointed proposal always finishes with its original length, including
        // when the input selects a new length or disables subsequent blocks.
        const auto length = mbxBlockClock.candidate ? mbxBlockClock.length : blockLength;
        if (!mbxBlockClock.candidate && moves.chooseVolume(random, length))
        {
          const auto component = moves.volumeWeights.size() == 1 ? 0uz : random.categoricalDistribution(moves.volumeWeights);
          performBlockMove(random, systems.front(), component, Move::Types::VolumeChange, estimation.currentBin,
                           fractionalMoleculeSystem, production);
          mbxBlockClock.retainedInduction.reset();  // The next block needs the full induction at the new cell.
          mbxBlockClock.retainedGap.reset();
          ++mbxBlockClock.volumeAttempts;
          ++selectedInBlocks;
          ++numberOfSteps;
          if (production) sampleProductionProperties(mbxBlockClock.completed + mbxBlockClock.volumeAttempts - 1);
          continue;
        }
        const auto remaining = length - mbxBlockClock.attempted;
        const auto scheduled = std::min(numberOfStepsPerCycle - selectedInBlocks, remaining);
        const auto steps = finishBeforeBoundary ? remaining : scheduled;
        performGrandBlockSegment(systems.front(), random, mbxBlockClock, length, steps,
                                 estimation.currentBin, fractionalMoleculeSystem, production, moves);
        numberOfSteps += steps;
        selectedInBlocks += scheduled;
        extraSelections += steps - scheduled;
        if (production && !mbxBlockClock.candidate)
          sampleProductionProperties(mbxBlockClock.completed + mbxBlockClock.volumeAttempts - 1);
      }
    }
  }

  if (selectedInBlocks < numberOfStepsPerCycle)
  {
    mbxBlockClock.retainedInduction.reset();
    mbxBlockClock.retainedGap.reset();
  }
  struct MBXWindowGuard
  {
    const System* owner{};
    ~MBXWindowGuard()
    {
      if (owner) owner->endMBXTrialWindow();
    }
  } trialWindow;
  if ((production || equilibration) && systems.size() == 1 && systems.front().mbxMCAcceleration.localMonomerEnergy &&
      selectedInBlocks == 0 && !mbxBlockClock.candidate && configuredGrandBlockLength(systems.front()) == 0 &&
      systems.front().beginMBXTrialWindow())
    trialWindow.owner = &systems.front();
  // Opt-in replay diagnostic for single-component, two-stage GCMC. The probe
  // records the existing second draw without evaluating an extra trial or RNG.
  const char* traceFlag = std::getenv("RASPA_MBX_TRACE_GCMC");
  const bool traceGCMC = (production || equilibration) && traceFlag && std::string_view(traceFlag) == "1";
  if (traceGCMC && (systems.size() != 1 || systems.front().components.size() != 1 || !systems.front().usesMBX() ||
                    !systems.front().mbxDelayedAcceptance || selectedInBlocks || systems.front().tmmc.doTMMC))
    throw std::runtime_error("RASPA_MBX_TRACE_GCMC requires single-component, unblocked delayed-acceptance MBX MC");
  for (std::size_t j = selectedInBlocks; j != numberOfStepsPerCycle; j++)
  {
    // move to 'slide' when implemented in llvm
    // [[maybe_unused]] auto s = std::ranges::views::iota(0uz, systems.size());
    // std::ranges::views::slide(s, 2uz);

    std::pair<std::size_t, std::size_t> selectedSystemPair = random.randomPairAdjacentIntegers(systems.size());
    System& selectedSystem = systems[selectedSystemPair.first];
    System& selectedSecondSystem = systems[selectedSystemPair.second];
    // with a single system both references alias the same system: sample it once, not twice
    const bool hasSecondSystem = &selectedSecondSystem != &selectedSystem;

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

    Move::Types traceMove = Move::Types::Count;
    std::size_t beforeN{};
    double insertionsBefore{};
    if (traceGCMC)
    {
      beforeN = selectedSystem.numberOfIntegerMolecules();
      const auto& stats = selectedSystem.components[selectedComponent].mc_moves_statistics;
      insertionsBefore = std::get<MoveStatistics<double3>>(stats[Move::Types::SwapCBMC]).totalCounts.x;
      auto& probe = selectedSystem.mbxMCAcceleration;
      probe.probing = true;
      probe.probeDelta.reset();
      probe.probeDraw.reset();
      probe.probeAcceptance.reset();
    }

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
        traceMove = MC_Moves::performRandomMoveEquilibration(random, selectedSystem, selectedSecondSystem,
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
        traceMove =
            MC_Moves::performRandomMoveProduction(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem, estimation.currentBin);
        numberOfSteps++;
        break;
    }

    if (traceGCMC)
    {
      auto& probe = selectedSystem.mbxMCAcceleration;
      probe.probing = false;
      const auto& stats = selectedSystem.components[selectedComponent].mc_moves_statistics;
      std::string_view kind;
      switch (traceMove)
      {
        case Move::Types::Translation:
          kind = "translation";
          break;
        case Move::Types::Rotation:
          kind = "rotation";
          break;
        case Move::Types::ReinsertionCBMC:
          kind = "reinsertion_cbmc";
          break;
        case Move::Types::SwapCBMC:
          kind = std::get<MoveStatistics<double3>>(stats[traceMove]).totalCounts.x > insertionsBefore ? "insertion_cbmc"
                                                                                                      : "deletion_cbmc";
          break;
        default:
          throw std::runtime_error("Unsupported move for RASPA_MBX_TRACE_GCMC");
      }
      static thread_local std::ofstream trace;
      if (!trace.is_open())
      {
        trace.exceptions(std::ios::badbit | std::ios::failbit);
        trace.open("mbx_gcmc_trace.csv");
        trace << "phase,cycle,step,move,N_before,N_after,rng_count,stage2,accepted,dU_kcal_mol,draw,p2,U_kcal_mol\n";
      }
      const bool stage2 = probe.probeDraw.has_value();
      const bool accepted = stage2 && *probe.probeDraw < probe.probeAcceptance.value();
      std::print(trace, "{},{},{},{},{},{},{},{},{},", production ? "production" : "equilibration", currentCycle + 1,
                 j + 1, kind, beforeN, selectedSystem.numberOfIntegerMolecules(), random.count, int(stage2),
                 int(accepted));
      if (stage2)
        std::print(trace, "{:.17g},{:.17g},{:.17g},", probe.probeDelta.value(), *probe.probeDraw,
                   probe.probeAcceptance.value());
      else
        trace << ",,,";
      std::println(trace, "{:.17g}", selectedSystem.runningEnergies.potentialEnergy() * Units::EnergyToKCalPerMol);
      if (j + 1 == numberOfStepsPerCycle) trace.flush();
    }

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
  // If the restart disables block proposals, finish the saved block and use the full
  // potential for each remaining move in the cycle.
  if (selectedInBlocks)
  {
    if (production && selectedInBlocks < numberOfStepsPerCycle) sampleProductionProperties(currentCycle);
    if (std::getenv("RASPA_MBX_TRACE_BLOCKS"))
    {
      if (production)
        std::println(std::cout, "MBX_BLOCK_CLOCK,{},{},{},{},{},{}", currentCycle, numberOfStepsPerCycle, numberOfSteps,
                     mbxBlockClock.completed - completedAtStart, mbxBlockClock.completed, mbxBlockClock.attempted);
      else
        std::println(std::cout, "MBX_EQUIL_BLOCK_CLOCK,{},{},{},{},{},{},{}", currentCycle,
                     selectedInBlocks + extraSelections, numberOfSteps, mbxBlockClock.completed - completedAtStart,
                     mbxBlockClock.completed, mbxBlockClock.attempted, extraSelections);
    }
  }
  if (measureRunCycles)
  {
    std::size_t index;
    switch (simulationStage)
    {
      case SimulationStage::PreInitialization:
        index = 0;
        break;
      case SimulationStage::Initialization:
        index = 1;
        break;
      case SimulationStage::Equilibration:
        index = 2;
        break;
      case SimulationStage::Production:
        index = 3;
        break;
      default:
        return;
    }
    ++runDiagnosticCycles[index];
    runDiagnosticSteps[index] += numberOfStepsPerCycle + extraSelections;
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

    if (currentCycle % optimizeMCMovesEvery == 0uz)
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

    if (currentCycle % optimizeMCMovesEvery == 0uz)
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

    if (currentCycle % optimizeMCMovesEvery == 0uz)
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
      for (std::size_t system_id{0}; System& system : systems)
      {
        for (Component& component : system.components)
        {
          component.lambdaGC.WangLandauIteration(adjust);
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
            system.currentMBXIsotropicExcessPressure.value_or(system.currentExcessPressureTensor.trace() / 3.0);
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

bool MonteCarlo::tracksInductionFraction(const System& system) const
{
  return system.usesMBX() && inductionFraction.enabled.value_or(configuredGrandBlockLength(system) > 0);
}

double MonteCarlo::sampleInductionFraction(const System& system)
{
  double induction{};
  if (mbxBlockClock.candidate)
  {
    // Until the block acceptance test, sample the configuration at the start of the block.
    induction = mbxBlockClock.oldInduction;
  }
  else if (mbxBlockClock.retainedInduction)
  {
    induction = *mbxBlockClock.retainedInduction;
  }
  else
  {
    // Ordinary per-move MC can request the same estimator at its reporting cycles.
    std::array<double, 7> terms{};
    mbxStateEnergy(system, &terms);
    induction = terms[6] / Units::EnergyToKCalPerMol;
  }
  const double inductionKelvin = induction * Units::EnergyToKelvin;
  if (inductionFraction.samples == 0) inductionFraction.firstCycle = currentCycle;
  ++inductionFraction.samples;
  inductionFraction.lastCycle = currentCycle;
  inductionFraction.sumInductionKelvin += inductionKelvin;
  inductionFraction.sumInteractionKelvin += system.runningEnergies.potentialEnergy() * Units::EnergyToKelvin;
  return inductionKelvin;
}

void MonteCarlo::production(std::function<void()> call_back_function, std::size_t callBackEvery)
{
  MBXProductionMeter meter;
  const bool resumedSegment = simulationStage == SimulationStage::Production;
  mbxPerformanceSummary = nullptr;
  std::chrono::steady_clock::time_point t1, t2;

  requireOpenedOutput(outputToFiles, streams.size(), systems.size());
  if (simulationStage == SimulationStage::Production) goto continueProductionStage;
  simulationStage = SimulationStage::Production;
  inductionFraction = {.enabled = inductionFraction.enabled};
  {
    const bool collectWasteRecycling = mbxBlockClock.wasteRecycling.enabled;
    mbxBlockClock = {};
    mbxBlockClock.wasteRecycling.enabled = collectWasteRecycling;
  }

  for (System& system : systems)
  {
    system.runningEnergies = system.computeTotalEnergies();

    system.mc_moves_statistics.clearMoveStatistics();
    system.mbxAcceptance = {};
    system.mbxPressureProductionBaseline = system.mbxPressureTotals;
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
      const bool blockCycle = mbxBlockClock.candidate || configuredGrandBlockLength(systems.front());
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

        std::optional<double> inductionKelvin;
        if (tracksInductionFraction(system)) inductionKelvin = sampleInductionFraction(system);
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
          if (inductionKelvin)
          {
            const auto percent = inductionFraction.percent();
            std::print(stream, "MBX induction [K]: {:.17g}  interaction energy [K]: {:.17g}  cumulative share [%]: {}  samples: {}\n",
                       *inductionKelvin, system.runningEnergies.potentialEnergy() * Units::EnergyToKelvin,
                       percent ? std::format("{:.12g}", *percent) : "undefined", inductionFraction.samples);
          }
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
    if (mbxBlockClock.completed || mbxBlockClock.candidate || configuredGrandBlockLength(system))
      outputJsons[system_id]["output"]["MBXBlockClock"] = {
          {"selectedMoves", numberOfSteps}, {"completedBlocks", mbxBlockClock.completed},
          {"fullVolumeAttempts", mbxBlockClock.volumeAttempts},
          {"pendingAttempts", mbxBlockClock.attempted}, {"activeBlockLength", mbxBlockClock.length}};

    if (tracksInductionFraction(system) || inductionFraction.samples > 0)
    {
      const auto& stats = inductionFraction;
      auto& report = outputJsons[system_id]["output"]["MBXInductionFraction"];
      report = {{"samples", stats.samples}, {"sampleEveryCycles", printEvery},
                {"firstProductionCycle", nullptr}, {"lastProductionCycle", nullptr},
                {"sumInduction [K]", stats.sumInductionKelvin}, {"sumInteractionEnergy [K]", stats.sumInteractionKelvin},
                {"percent", nullptr}};
      if (stats.samples)
      {
        report["firstProductionCycle"] = stats.firstCycle;
        report["lastProductionCycle"] = stats.lastCycle;
      }
      if (const auto percent = stats.percent()) report["percent"] = *percent;
    }
    const auto& wr = mbxBlockClock.wasteRecycling;
    if (wr.enabled || wr.samples)
    {
      auto& report = outputJsons[system_id]["output"]["MBXBlockWasteRecycling"];
      report = {{"enabled", wr.enabled}, {"completedBlockSamples", wr.samples},
                {"meanLoading [molecules/simulation box]", nullptr},
                {"meanPotentialEnergy [internal energy units]", nullptr}, {"meanPotentialEnergy [K]", nullptr}};
      report["perComponent"] = nlohmann::json::array();
      for (std::size_t i = 0; i < system.components.size(); ++i)
      {
        nlohmann::json entry{{"componentId", i}, {"name", system.components[i].name},
                             {"meanLoading [molecules/simulation box]", nullptr}};
        if (wr.samples) entry["meanLoading [molecules/simulation box]"] = wr.meanComponentLoadings.at(i);
        report["perComponent"].push_back(std::move(entry));
      }
      if (wr.samples)
      {
        report["meanLoading [molecules/simulation box]"] = wr.meanLoading;
        report["meanPotentialEnergy [internal energy units]"] = wr.meanPotentialEnergy;
        report["meanPotentialEnergy [K]"] = wr.meanPotentialEnergy * Units::EnergyToKelvin;
      }
    }
    outputJsons[system_id]["output"]["runningEnergies"] = system.runningEnergies.jsonMC();
    outputJsons[system_id]["output"]["recomputedEnergies"] = recomputedEnergies.jsonMC();
    outputJsons[system_id]["output"]["drift"] = drift.jsonMC();
    if (system.usesMBX())
    {
      auto& output = outputJsons[system_id]["output"];
      output["pressureEstimator"] = system.mbxPressureEstimator();
      if (system.usesIsotropicMBXPressure() && !system.lastFlexiblePressureBackend.empty())
        output["lastPressureSampleBackend"] = system.lastFlexiblePressureBackend;
      std::array<double, 7> terms{};
      // Report the terms of a new MBX calculation, not the stored terms.
      withoutMBXStateReuse(system, [&] { return system.mbxEnergy(0, {}, {}, &terms); });
      // The induced energy in its two parts: the direct polarization (the dipoles in the field of the permanent
      // charges) and what their mutual induction adds. Without 'MBXMutualInduction' the first is all of it.
      const double direct = withoutMBXStateReuse(system, [&] { return system.mbxDirectPolarization(); });
      output["mbxRawEnergyTerms [kcal/mol]"] = {
          {"oneBody (1B)", terms[0]},         {"twoBody (2B)", terms[1]}, {"threeBody (3B)", terms[2]},
          {"fourBody (4B)", terms[3]},        {"dispersion", terms[4]},   {"permanentElectrostatics", terms[5]},
          {"inducedElectrostatics", terms[6]}, {"directPolarization", direct},
          {"mutualInduction", terms[6] - direct}};
      output["MBXPolarization"] = system.mbxPolarizationEnabled();
      output["mbxMutualInduction"] = system.mbxPolarizationEnabled() && system.mbxMutualInduction;
    }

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
    if (system.mbxMCAcceleration.keepCacheOnCheckpointWrite || system.mbxMCAcceleration.bufferedEnergyLog)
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
  // Only an unfinished proposal needs the extra clock fields. Keep ordinary archives readable by v3.
  // (and only an automatic equilibration its flag)
  const std::uint64_t archiveVersion = mc.automaticEquilibration ? mc.versionNumber : mc.mbxBlockClock.candidate ? 4 : 3;
  archive << archiveVersion;

  archive << mc.outputToFiles;
  archive << mc.random;

  archive << mc.numberOfProductionCycles;
  archive << mc.numberOfPreInitializationCycles;
  archive << mc.numberOfInitializationCycles;
  archive << mc.numberOfEquilibrationCycles;
  if (archiveVersion >= 5) archive << mc.automaticEquilibration;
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

  archive << mc.writeRestartEvery;
  const auto& clock = mc.mbxBlockClock;
  archive << clock.completed;
  archive << clock.length;
  archive << clock.attempted;
  if (clock.candidate)
  {
    archive << clock.insertions;
    archive << clock.deletions;
    archive << clock.oldInduction;
    archive << clock.oldDirect;
    archive << clock.guestEwaldReference;
    archive << clock.classicalReference;
    if (clock.guestEwaldReference || clock.classicalReference) archive << clock.oldGap;
    archive << clock.pendingGPUPME.value_or(mc.systems.front().mbxUseGPUPME)
            << clock.pendingHostField.value_or(mc.systems.front().mbxBlockUsesHostField());
    std::apply([&](const auto&... fields) { ((archive << fields), ...); }, *clock.candidate);
  }


  archive << clock.wasteRecycling.enabled;
  archive << clock.wasteRecycling.samples;
  archive << clock.wasteRecycling.meanLoading;
  archive << clock.wasteRecycling.meanPotentialEnergy;

  const auto& fraction = mc.inductionFraction;
  archive << fraction.enabled << fraction.samples << fraction.firstCycle << fraction.lastCycle;
  archive << fraction.sumInductionKelvin << fraction.sumInteractionKelvin;
  archive << clock.wasteRecycling.meanComponentLoadings << clock.volumeAttempts;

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
  if (versionNumber >= 5) archive >> mc.automaticEquilibration;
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
    // Before System v4 the device appeared in the initialization record only. A short-lived
    // experimental v3 writer also exposed PCG there, but never recorded its value on continuation.
    for (std::size_t i = 0; i < mc.systems.size() && i < mc.outputJsons.size(); ++i)
    {
      System& system = mc.systems[i];
      const auto& json = mc.outputJsons[i];
      if (!system.mbxLegacyExecutionModes || !system.usesMBX() || !json.contains("initialization")) continue;
      const auto& init = json.at("initialization");
      if (!init.contains("initialConditions")) continue;
      const auto& state = init.at("initialConditions");
      if (state.contains("MBXGPUInductionMolecularPCG"))
        throw std::runtime_error(
            "This experimental binary restart predates storage of the molecular PCG solver. "
            "Use its coordinate restart to start a new run.");
      system.mbxUseGPUPME = state.value("MBXUseGPUPME", false);
    }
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

  auto& clock = mc.mbxBlockClock;
  clock = {};
  if (versionNumber >= 2)
  {
    archive >> mc.writeRestartEvery;
    archive >> clock.completed;
    archive >> clock.length;
    archive >> clock.attempted;
    if (clock.attempted)
    {
      if (clock.attempted >= clock.length)
        throw std::runtime_error("Invalid pending MBX block in restart");
      archive >> clock.insertions;
      archive >> clock.deletions;
      archive >> clock.oldInduction;
      archive >> clock.oldDirect;
      if (versionNumber >= 3)
      {
        archive >> clock.guestEwaldReference;
        if (versionNumber >= 4) archive >> clock.classicalReference;
        if (clock.guestEwaldReference && clock.classicalReference)
          throw std::runtime_error("Ambiguous MBX block reference in restart");
        if (clock.guestEwaldReference || clock.classicalReference) archive >> clock.oldGap;
        clock.restoredGuestEwaldCandidate = clock.guestEwaldReference;
        if (versionNumber >= 4)
        {
          bool gpu{}, host{};
          archive >> gpu >> host;
          clock.pendingGPUPME = gpu;
          clock.pendingHostField = host;
        }
      }
      clock.candidate.emplace();
      std::apply([&](auto&... fields) { ((archive >> fields), ...); }, *clock.candidate);
    }
    else if (clock.length)
      throw std::runtime_error("Invalid empty MBX block in restart");
  }

  if (versionNumber >= 2)
  {
    archive >> clock.wasteRecycling.enabled;
    archive >> clock.wasteRecycling.samples;
    archive >> clock.wasteRecycling.meanLoading;
    archive >> clock.wasteRecycling.meanPotentialEnergy;
  }

  auto& fraction = mc.inductionFraction;
  fraction = {};
  if (versionNumber >= 2)
  {
    archive >> fraction.enabled >> fraction.samples >> fraction.firstCycle >> fraction.lastCycle;
    archive >> fraction.sumInductionKelvin >> fraction.sumInteractionKelvin;
  }
  if (versionNumber >= 2)
  {
    archive >> clock.wasteRecycling.meanComponentLoadings >> clock.volumeAttempts;
    if (clock.wasteRecycling.samples && (mc.systems.size() != 1 ||
        clock.wasteRecycling.meanComponentLoadings.size() != mc.systems.front().components.size()))
      throw std::runtime_error("Inconsistent MBX waste-recycling component counts in checkpoint");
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
