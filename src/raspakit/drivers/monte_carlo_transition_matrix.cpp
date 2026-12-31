module;
#ifdef __linux__
#include <sys/socket.h>

#include <cerrno>
#endif

module monte_carlo_transition_matrix;

import std;
import json;
import transition_matrix_nd;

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
import property_widom;
import property_simulationbox;
import property_energy;
import mc_moves;
import system_preparation;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_statistics;
import property_pressure;
import transition_matrix;
import interactions_ewald;
import equation_of_states;
import interpolation_energy_grid;
import simulation_schedule;

namespace
{

bool isTMMCCrossSystemMove(Move::Types moveType)
{
  // every move that acts on two systems (a list of its own left out the parallel-tempering swap and the Gibbs
  // identity change, after which the second system was not sampled)
  return crossSystemMoves.contains(moveType);
}

// Programmatic systems and old checkpoints can bypass the input move checks.
void requireIntegerJointState(const System& system)
{
  if (!system.tmmc.joint) return;
  if (std::ranges::any_of(system.numberOfFractionalMoleculesPerComponent, [](std::size_t count) { return count != 0; }))
    throw std::invalid_argument("TMMC: joint particle-number windows cannot include fractional molecules");
  for (const auto move : {Move::Types::IdentityChangeCBMC,
                          Move::Types::GibbsIdentityChangeCBMC,
                          Move::Types::SwapCFCMC,
                          Move::Types::SwapCBCFCMC,
                          Move::Types::VolumeChange,
                          Move::Types::AnisotropicVolumeChange,
                          Move::Types::GibbsSwapMultiTrialCBMC,
                          Move::Types::GibbsVolume,
                          Move::Types::GibbsSwapCBMC,
                          Move::Types::GibbsSwapCFCMC,
                          Move::Types::GibbsSwapCBCFCMC,
                          Move::Types::GibbsConventionalCFCMC,
                          Move::Types::GibbsConventionalCBCFCMC,
                          Move::Types::ParallelTempering,
                          Move::Types::ReactionCBMC,
                          Move::Types::ReactionConventionalCFCMC,
                          Move::Types::ReactionConventionalCBCFCMC,
                          Move::Types::ReactionCFCMC,
                          Move::Types::ReactionCBCFCMC,
                          Move::Types::PairSwap,
                          Move::Types::PairSwapCBMC,
                          Move::Types::PairSwapCFCMC,
                          Move::Types::PairSwapCBCFCMC,
                          Move::Types::GroupSwap,
                          Move::Types::GroupSwapCBMC,
                          Move::Types::GroupSwapCFCMC,
                          Move::Types::GroupSwapCBCFCMC,
                          Move::Types::WidomCFCMC,
                          Move::Types::WidomCBCFCMC})
  {
    if (system.mc_moves_probabilities.getProbability(move) > 0.0 ||
        std::ranges::any_of(system.components, [move](const Component& component)
                            { return component.mc_moves_probabilities.getProbability(move) > 0.0; }))
      throw std::invalid_argument(
          std::format("TMMC: incompatible joint macrostate move {}", Move::moveNames[std::to_underlying(move)]));
  }
}

#include "joint_tmmc_snapshots.inc"

void sampleTMMCState(System& system, std::size_t componentId, TransitionMatrix::BiasUpdate update)
{
  if (system.tmmc.joint)
  {
    ++system.tmmc.numberOfSteps;
    system.tmmc.joint->updateHistogram(system.numberOfIntegerMoleculesPerComponent,
                                       system.runningEnergies.potentialEnergy());
    if (update == TransitionMatrix::BiasUpdate::Keep) captureJointFaces(system);
    return;
  }
  const std::size_t N = system.numberOfIntegerMoleculesPerComponent[componentId];
  const std::size_t lambdaBin =
      (system.tmmc.lambdaChain() && componentId < system.components.size())
          ? system.components[componentId].lambdaGC.currentBin
          : 0uz;
  system.tmmc.updateHistogram(N, lambdaBin);
  system.tmmc.numberOfSteps++;
  if (update == TransitionMatrix::BiasUpdate::Adapt) system.tmmc.visitWangLandau(N, lambdaBin);
  system.tmmc.adjustBias(update);
}

}  // namespace

MonteCarloTransitionMatrix::MonteCarloTransitionMatrix() : random(std::nullopt) {};

MonteCarloTransitionMatrix::MonteCarloTransitionMatrix(InputReader& reader) noexcept
    : numberOfProductionCycles(reader.numberOfProductionCycles),
      numberOfPreInitializationCycles(reader.numberOfPreInitializationCycles),
      numberOfInitializationCycles(reader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(reader.numberOfEquilibrationCycles),
      printEvery(std::max(1uz, reader.printEvery)),
      writeBinaryRestartEvery(reader.writeBinaryRestartEvery),
      rescaleWangLandauEvery(std::max(1uz, reader.rescaleWangLandauEvery)),
      optimizeMCMovesEvery(std::max(1uz, reader.optimizeMCMovesEvery)),
      jointTMMCStepsPerCycle(reader.jointTMMCStepsPerCycle),
      systems(std::move(reader.systems)),
      random(reader.randomSeed),
      outputJsons(systems.size()),
      estimation(reader.numberOfBlocks, reader.numberOfProductionCycles)
{
}

MonteCarloTransitionMatrix::MonteCarloTransitionMatrix(const SimulationSchedule& schedule, std::vector<System>& systems,
                                                       RandomNumber& randomSeed, std::size_t numberOfBlocks)
    : numberOfProductionCycles(schedule.numberOfProductionCycles),
      numberOfPreInitializationCycles(schedule.numberOfPreInitializationCycles),
      numberOfInitializationCycles(schedule.numberOfInitializationCycles),
      numberOfEquilibrationCycles(schedule.numberOfEquilibrationCycles),
      printEvery(std::max(1uz, schedule.printEvery)),
      writeBinaryRestartEvery(schedule.writeBinaryRestartEvery),
      rescaleWangLandauEvery(std::max(1uz, schedule.rescaleWangLandauEvery)),
      optimizeMCMovesEvery(std::max(1uz, schedule.optimizeMCMovesEvery)),
      systems(systems),
      random(randomSeed),
      outputJsons(systems.size()),
      estimation(numberOfBlocks, schedule.numberOfProductionCycles)
{
  // as MonteCarlo: every stage reads the components of the first system, and the block of a sample comes from
  // 'estimation', so the systems must hold as many blocks of averages
  if (this->systems.empty()) throw std::invalid_argument("MonteCarloTransitionMatrix: no systems given\n");
  for (const System& system : this->systems)
  {
    requireIntegerJointState(system);
    if (system.averageEnergies.numberOfBlocks != numberOfBlocks)
    {
      throw std::invalid_argument(
          std::format("MonteCarloTransitionMatrix: number_of_blocks {} differs from the {} blocks of a system\n",
                      numberOfBlocks, system.averageEnergies.numberOfBlocks));
    }
  }

  // What the input reader sets up for a TMMC system, for systems put together in code as well. A CFCMC swap on
  // several lambda bins walks the (N, lambda) chain: left on the plain N chain the move refuses itself
  // (System::cfcmcSwapFitsTMMC). And each box writes its own statistics file: under the one default name the
  // boxes of a Gibbs run wrote over each other.
  for (std::size_t i = 0uz; i < this->systems.size(); ++i)
  {
    System& system = this->systems[i];
    if (!system.tmmc.doTMMC || system.tmmc.joint || system.components.empty()) continue;
    const Component& component = system.components[system.tmmcComponent()];
    const bool usesCFCMCSwap = component.mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) > 0.0 ||
                               component.mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) > 0.0;
    if (usesCFCMCSwap && component.lambdaGC.numberOfSamplePoints > 1uz && !system.tmmc.lambdaChain())
    {
      system.tmmc.numberOfLambdaBins = component.lambdaGC.numberOfSamplePoints;
    }
    if (this->systems.size() > 1uz && system.tmmc.statisticsFileName == TransitionMatrix{}.statisticsFileName)
    {
      system.tmmc.statisticsFileName = std::format("tmmc/tmmc_statistics.s{}.txt", i);
    }
    // the bias of a Gibbs transfer is that of one box of the pair, a rule for two boxes
    // (System::gibbsTransferTMMCBiasFactor)
    if (this->systems.size() > 2uz && system.tmmcTracksGibbsTransfers())
    {
      throw std::runtime_error(std::format(
          "[MonteCarloTransitionMatrix]: system {} makes Gibbs transfers of its TMMC component among {} systems; "
          "the transition-matrix bias of a Gibbs transfer satisfies detailed balance between two boxes only\n",
          i, this->systems.size()));
    }
  }
}

System& MonteCarloTransitionMatrix::randomSystem()
{
  return systems[std::size_t(random.uniform() * static_cast<double>(systems.size()))];
}

void MonteCarloTransitionMatrix::run()
{
  Interactions::ElectrostaticScratchScope scratchScope;
  for (const System& system : systems)
  {
    requireIntegerJointState(system);
    if (system.usesMBX() && systems.size() != 1) throw std::runtime_error("MBX TMMC requires one simulation box");
    system.validateMBXMonteCarloConfiguration(true);
  }
  // (initialization and equilibration are not sampled and production fixes the maps: they may adapt until then)
  for (System& system : systems) system.energyBiasAdaptationAllowed = true;
  switch (simulationStage)
  {
    case SimulationStage::PreInitialization:
      goto continuePreInitializationStage;
    case SimulationStage::Initialization:
      goto continueInitializationStage;
    case SimulationStage::Equilibration:
      goto continueEquilibrationStage;
    case SimulationStage::Production:
      goto continueProductionStage;
    case SimulationStage::Uninitialized:
      setup();
      break;
    default:
      // an unlisted stage (e.g. a newly added stage without resume dispatch) must fail loudly
      // instead of silently rerunning the simulation from the beginning
      throw std::runtime_error("MonteCarloTransitionMatrix::run(): no resume dispatch for the checkpointed simulation stage");
  }

continuePreInitializationStage:
  preInitialize();
continueInitializationStage:
  initialize();
continueEquilibrationStage:
  equilibrate();
continueProductionStage:
  production();

  output();
  // (as 'MonteCarlo::tearDown' does: the logs of the energy terms are buffered, and were left to the destructors
  // of the systems, which cannot report a write that fails)
  for (const System& system : systems) system.flushEnergyTermsLog();
}

void MonteCarloTransitionMatrix::setup()
{
  // The input reader refuses these; a set of systems put together in code reaches the driver without the checks (as
  // MonteCarlo::setup). The Gibbs moves pair a system with a neighbour in the list (see randomPairAdjacentIntegers):
  // with one system the pair is that system twice. The volume moves scale the molecules and leave every framework
  // atom in place.
  for (std::size_t i = 0uz; i < systems.size(); ++i)
  {
    const System& system = systems[i];
    requireIntegerJointState(system);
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
          std::format("[MonteCarloTransitionMatrix]: system {} enables a Gibbs move, which needs a second system\n", i));
    }
    if (system.framework.has_value() &&
        (system.mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
         system.mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0))
    {
      throw std::runtime_error(std::format(
          "[MonteCarloTransitionMatrix]: system {} has a framework, which the volume move would not scale\n", i));
    }
    // the MSD, VACF and end-to-end ACF follow the molecules by their index within a component (as the input reader)
    if (const std::optional<std::string> reason = system.timeCorrelationUnsupportedReason(true))
    {
      throw std::runtime_error(std::format("[MonteCarloTransitionMatrix]: system {}: {}\n", i, reason.value()));
    }
    if (volumeExchange)
    {
      for (std::size_t j : {i - 1uz, i + 1uz})
      {
        if (j >= systems.size()) continue;
        if (system.framework.has_value() || systems[j].framework.has_value())
        {
          throw std::runtime_error(std::format("[MonteCarloTransitionMatrix]: the Gibbs volume move of system {} "
                                               "would scale a framework (systems {} and {})\n",
                                               i, i, j));
        }
      }
    }
  }
  // The Gibbs CFCMC moves index the fractional molecule of a component in both boxes of a pair, and every system is
  // paired with its neighbours: a box without the slot was indexed out of bounds (as MonteCarlo::setup).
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
              "[MonteCarloTransitionMatrix]: component {} is transferred by the {} in system {} but not in system "
              "{}; the move needs its fractional molecule in every box it pairs\n",
              componentId, name, i, j));
        }
      }
    }
  }

  // this case only happens at first run, not when using a binary-restart file (same as MonteCarlo::setup)
  for (std::size_t system_id{0}; System& system : systems)
  {
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);

    // Bond-dipole trials use the current fixed and mobile framework sources.
    InputReader::validateElectrostatics(system, InputReader::SimulationType::MonteCarloTransitionMatrix);

    // The serial Gibbs swap shares one active fractional molecule between its boxes: on in the first box, off in
    // the others. Every other system (independent boxes with their own CFCMC moves, the conventional Gibbs swap
    // with a fractional molecule in each box) owns its fractional molecules and keeps them active.
    system.setContainsTheFractionalMolecules(!(system.usesGibbsSwapCFCMC() && system_id != 0uz));

    // inactive fractional molecules must not contribute dUdlambda: set their groupId to zero
    system.initializeGibbsSwapFractionalMoleculeGroupIds();

    if (system.usesGibbsConventionalCFCMC())
    {
      // one shared lambda pairs two boxes only (see the input reader and MonteCarlo::setup)
      if (systems.size() != 2uz)
      {
        throw std::runtime_error(std::format(
            "[MonteCarloTransitionMatrix]: the conventional Gibbs CFCMC moves need exactly two systems, {} were "
            "given\n",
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
  Preparation::prepareSystems(systems);

  createOutputFiles();
  writeOutputHeader();

  createInterpolationGrids();
}

void MonteCarloTransitionMatrix::writeOutputHeader()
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
    outputJsons[system_id]["initialization"]["forceField"]["pseudoAtoms"] = system.forceField.jsonPseudoAtomStatus();
    outputJsons[system_id]["initialization"]["components"] = system.jsonComponentStatus();
    outputJsons[system_id]["initialization"]["reactions"] = system.reactions.jsonStatus();
    outputJsons[system_id]["initialization"]["crossLinks"] = system.crossLinks.jsonStatus();

    std::ofstream json(outputJsonFileNames[system_id]);
    json << outputJsons[system_id].dump(4);

    ++system_id;
  }
}

void MonteCarloTransitionMatrix::createInterpolationGrids()
{
  // the grids are not stored in the binary restart file: also called after a restart (run_simulation)
  for (std::size_t system_id{0}; System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());
    system.createExternalFieldInterpolationGrid(stream, system_id);
    system.createFrameworkInterpolationGrids(stream);

    ++system_id;
  }
}

void MonteCarloTransitionMatrix::createOutputFiles(bool append)
{
  const std::ios::openmode mode = append ? std::ios::app : std::ios::out;
  streams.clear();
  outputJsonFileNames.clear();
  std::filesystem::create_directories("output");
  for (std::size_t system_id{0}; System& system : systems)
  {
    std::string fileNameString =
        std::format("output/output_{}_{}.s{}.txt", system.temperature, system.input_pressure, system_id);
    streams.emplace_back(fileNameString, mode);
    fileNameString = std::format("output/output_{}_{}.s{}.json", system.temperature, system.input_pressure, system_id);
    outputJsonFileNames.emplace_back(fileNameString);
    system.configureEnergyTermsLog(std::format("output/energy_terms.s{}.csv", system_id), append);

    ++system_id;
  }
}

#ifdef __linux__
#include "joint_tmmc_io.inc"
namespace
{
int jointChannel()
{
  static const int channel = []()
  {
    const auto* value = std::getenv("RASPA_JOINT_TMMC_SOCKET");
    return value ? std::stoi(value) : -1;
  }();
  return channel;
}

void exchangeJointVisits(TransitionMatrixMultidimensional& matrix, std::size_t cycle)
{
  const int fd = jointChannel();
  if (fd < 0 || cycle % matrix.sampleTMMCEvery != 0) return;
  jointIO(fd, &cycle, sizeof(cycle), true);
  jointVector(fd, matrix.histogram, true);
  jointVector(fd, matrix.histogram, false);
}

void sendJointProduction(TransitionMatrixMultidimensional& matrix)
{
  const int fd = jointChannel();
  if (fd < 0) return;
  std::size_t end = 0;
  jointIO(fd, &end, sizeof(end), true);
  jointIO(fd, &matrix.numberOfUpdates, sizeof(matrix.numberOfUpdates), true);
  jointVector(fd, matrix.bias, true);
  jointVector(fd, matrix.overallHistogram, true);
  jointVector(fd, matrix.cmatrix, true);
  jointVector(fd, matrix.sumPotentialEnergy, true);
}
}  // namespace
#endif

namespace
{
// Whether the run uses a joint option that the binary restart file does not hold: the fixed number of steps of a
// cycle, which is the driver's, and the centred bias, the crossing diagnostics and the axis bias of a joint matrix,
// with all they have learnt and counted. The input reader allows these options in a fresh run without a periodic
// restart file only ('configureJointDiagnostics').
bool usesJointOptionsWithoutRestartState(std::size_t jointTMMCStepsPerCycle, const std::vector<System>& systems)
{
  if (jointTMMCStepsPerCycle != 0uz) return true;
  return std::ranges::any_of(systems,
                             [](const System& system)
                             {
                               if (!system.tmmc.joint) return false;
                               const TransitionMatrixMultidimensional& matrix = *system.tmmc.joint;
                               return matrix.centerBias || matrix.trackCrossings || matrix.learningRounds != 0uz ||
                                      matrix.frozenRounds != 0uz;
                             });
}
}  // namespace

void MonteCarloTransitionMatrix::checkpointIfDue(std::size_t currentCycle)
{
  if (simulationStage == SimulationStage::Equilibration || simulationStage == SimulationStage::Production)
  {
    for (System& system : systems)
    {
      if (!system.tmmc.joint) continue;
      const auto completedCycles = currentCycle + 1;
      if (simulationStage == SimulationStage::Equilibration)
      {
#ifdef __linux__
        exchangeJointVisits(*system.tmmc.joint, completedCycles);
#endif
        system.tmmc.joint->adjustBias(completedCycles);
      }
      if (completedCycles % system.tmmc.joint->writeTMMCEvery == 0) system.tmmc.writeStatistics();
    }
  }
  // periodic binary restart file
  // After every 'writeBinaryRestartEvery' cycles of the stage: the cycle counted here is the one that has just been
  // done, from zero, and the test on it wrote after the first cycle and then one cycle after each interval, and
  // never at the end of a stage of exactly that many cycles.
  if (writeBinaryRestartEvery != 0uz && (currentCycle + 1uz) % writeBinaryRestartEvery == 0uz)
  {
    writeBinaryRestartFile(*this);
  }

  // graceful shutdown: checkpoint at this cycle boundary and exit cleanly
  if (GracefulShutdown::requested())
  {
#ifdef __linux__
    if (jointChannel() >= 0 || std::getenv("RASPA_JOINT_TMMC_WORKER") != nullptr)
    {
      for (std::ofstream& outputStream : streams) std::flush(outputStream);
      for (const System& system : systems) system.flushEnergyTermsLog();
      throw std::runtime_error("Joint ParallelTMMC worker interrupted by termination signal");
    }
#endif
    // No file for a joint run with options that it does not hold. It was written all the same, and read back it
    // gave a run without them and without a word: cycles of the native length up to the production, a bias that
    // is no longer centred, no crossings, and in the middle of an equilibration the update of the bias from the
    // joint histogram in place of the axis bias that was being learnt. The run ends as an interrupted one and
    // says that there is nothing to resume from. (Every other run is checkpointed as before.)
    if (usesJointOptionsWithoutRestartState(jointTMMCStepsPerCycle, systems))
    {
      for (std::ofstream& outputStream : streams) std::flush(outputStream);
      for (const System& system : systems) system.flushEnergyTermsLog();
      throw std::runtime_error(
          "[MonteCarloTransitionMatrix]: interrupted by a termination signal; no binary restart file is written, "
          "because JointTMMCStepsPerCycle, JointTMMCCenterBias, JointTMMCTrackCrossings and JointTMMCAxisBias have "
          "no restart state: this run cannot be resumed\n");
    }
    writeBinaryRestartFile(*this);
    // std::exit skips stack unwinding: flush the text output streams explicitly
    for (std::ofstream& outputStream : streams) std::flush(outputStream);
    for (const System& system : systems) system.flushEnergyTermsLog();
    GracefulShutdown::exitAfterCheckpoint();
  }
}

// (The time-evolution properties were not sampled by this driver: asked for in the input, their files were never
// written.)
void MonteCarloTransitionMatrix::sampleEvolution(std::size_t absoluteCycle)
{
  for (std::size_t system_id{0}; System& system : systems)
  {
    system.samplePropertiesEvolution(absoluteCycle);
    system.writePropertiesEvolution(system_id, absoluteCycle);
    ++system_id;
  }
}

void MonteCarloTransitionMatrix::performCycle()
{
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

  if (jointTMMCStepsPerCycle) numberOfStepsPerCycle = jointTMMCStepsPerCycle;
  for (std::size_t j = 0uz; j != numberOfStepsPerCycle; j++)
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
    Move::Types performedMove = Move::Types::Count;

    switch (simulationStage)
    {
      case SimulationStage::Uninitialized:
        break;
      case SimulationStage::PreInitialization:
        performedMove = MC_Moves::performRandomMovePreInitialization(random, selectedSystem, selectedSecondSystem,
                                                                     selectedComponent, fractionalMoleculeSystem);
        break;
      case SimulationStage::Initialization:
        performedMove = MC_Moves::performRandomMoveInitialization(random, selectedSystem, selectedSecondSystem,
                                                                  selectedComponent, fractionalMoleculeSystem);

        // the bias follows the collection matrix from the start: initialization recorded its transitions under
        // a bias of zero, and the walk stayed in the adsorption well it started in
        sampleTMMCState(selectedSystem, selectedSystem.tmmcComponent(), TransitionMatrix::BiasUpdate::Adapt);
        if (isTMMCCrossSystemMove(performedMove) && hasSecondSystem)
        {
          sampleTMMCState(selectedSecondSystem, selectedSecondSystem.tmmcComponent(), TransitionMatrix::BiasUpdate::Adapt);
        }
        break;
      case SimulationStage::Equilibration:
        performedMove = MC_Moves::performRandomMoveEquilibration(random, selectedSystem, selectedSecondSystem,
                                                                 selectedComponent, fractionalMoleculeSystem);

        sampleTMMCState(selectedSystem, selectedSystem.tmmcComponent(), TransitionMatrix::BiasUpdate::Adapt);
        if (isTMMCCrossSystemMove(performedMove) && hasSecondSystem)
        {
          sampleTMMCState(selectedSecondSystem, selectedSecondSystem.tmmcComponent(), TransitionMatrix::BiasUpdate::Adapt);
        }

        // Wang-Landau biasing of the CFCMC lambda moves. Off when the transition matrix is of the (N, lambda)
        // chain and flattens lambda itself: a second bias on lambda would bias the endpoint jumps twice.
        // (only of the TMMC component: a CFCMC co-adsorbate keeps its own Wang-Landau bias)
        if (!(selectedSystem.tmmc.lambdaChain() && selectedComponent == selectedSystem.tmmcComponent()))
        {
          selectedSystem.components[selectedComponent].lambdaGC.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
              selectedSystem.lambdaWangLandauIsActive(selectedComponent));
        }
        if (selectedSystem.components[selectedComponent].usesGibbsConventionalCFCMC())
        {
          selectedSystem.components[selectedComponent].lambdaGibbs.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample, true);
        }
        selectedSystem.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        selectedSystem.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        if (hasSecondSystem)
        {
          if (!(selectedSecondSystem.tmmc.lambdaChain() && selectedComponent == selectedSecondSystem.tmmcComponent()))
          {
            selectedSecondSystem.components[selectedComponent].lambdaGC.WangLandauIteration(
                PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
                selectedSecondSystem.lambdaWangLandauIsActive(selectedComponent));
          }
          if (selectedSecondSystem.components[selectedComponent].usesGibbsConventionalCFCMC())
          {
            selectedSecondSystem.components[selectedComponent].lambdaGibbs.WangLandauIteration(
                PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample, true);
          }
          selectedSecondSystem.pairSwapLambdaWangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
          selectedSecondSystem.reactionLambdaWangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        }
        break;
      case SimulationStage::Production:
        performedMove =
            MC_Moves::performRandomMoveProduction(random, selectedSystem, selectedSecondSystem, selectedComponent,
                                                  fractionalMoleculeSystem, estimation.currentBin);

        sampleTMMCState(selectedSystem, selectedSystem.tmmcComponent(), TransitionMatrix::BiasUpdate::Keep);
        if (isTMMCCrossSystemMove(performedMove) && hasSecondSystem)
        {
          sampleTMMCState(selectedSecondSystem, selectedSecondSystem.tmmcComponent(), TransitionMatrix::BiasUpdate::Keep);
        }

        numberOfSteps++;
        break;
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
}

void MonteCarloTransitionMatrix::preInitialize()
{
  std::chrono::steady_clock::time_point t1, t2;

  if (simulationStage == SimulationStage::PreInitialization) goto continuePreInitializationStage;
  simulationStage = SimulationStage::PreInitialization;

  for (std::size_t system_id{0}; System& system : systems)
  {
    verifyJointStart(system);
    system.precomputeTotalRigidEnergy();
    system.runningEnergies = system.computeTotalEnergies();

    std::ostream stream(streams[system_id].rdbuf());
    stream << system.runningEnergies.printMC("Recomputed from scratch");
    std::print(stream, "\n\n\n\n");

    system.writeRestartFile(system_id);

    ++system_id;
  };

  for (currentCycle = 0uz; currentCycle < numberOfPreInitializationCycles; currentCycle++)
  {
    t1 = std::chrono::steady_clock::now();

    performCycle();

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        std::ostream stream(streams[system_id].rdbuf());
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        std::print(stream, "{}",
                   system.writePreInitializationStatusReport(currentCycle, numberOfPreInitializationCycles));
        std::flush(stream);

        ++system_id;
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    sampleEvolution(currentCycle);

    checkpointIfDue(currentCycle);

    t2 = std::chrono::steady_clock::now();

    totalPreInitializationSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);

  continuePreInitializationStage:;
  }
}

void MonteCarloTransitionMatrix::initialize()
{
  std::chrono::steady_clock::time_point t1, t2;

  if (simulationStage == SimulationStage::Initialization) goto continueInitializationStage;
  simulationStage = SimulationStage::Initialization;

  for (std::size_t system_id{0}; System& system : systems)
  {
    system.tmmc.initialize();

    system.precomputeTotalRigidEnergy();
    system.runningEnergies = system.computeTotalEnergies();

    std::ostream stream(streams[system_id].rdbuf());
    stream << system.runningEnergies.printMC("Recomputed from scratch");
    std::print(stream, "\n\n\n\n");

    system.writeRestartFile(system_id);

    ++system_id;
  };

  for (currentCycle = 0uz; currentCycle < numberOfInitializationCycles; currentCycle++)
  {
    t1 = std::chrono::steady_clock::now();

    performCycle();

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        std::ostream stream(streams[system_id].rdbuf());
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        std::print(stream, "{}", system.writeInitializationStatusReport(currentCycle, numberOfInitializationCycles));
        std::flush(stream);

        ++system_id;
      }
    }

    if ((currentCycle + 1uz) % optimizeMCMovesEvery == 0uz)
    {
      for (System& system : systems)
      {
        system.optimizeMCMoves();
      }
    }

    sampleEvolution(numberOfPreInitializationCycles + currentCycle);

    checkpointIfDue(currentCycle);

    t2 = std::chrono::steady_clock::now();

    totalInitializationSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);

  continueInitializationStage:;
  }
}

void MonteCarloTransitionMatrix::equilibrate()
{
  std::chrono::steady_clock::time_point t1, t2;

  if (simulationStage == SimulationStage::Equilibration) goto continueEquilibrationStage;
  simulationStage = SimulationStage::Equilibration;
  productionCycleLength.clear();

  for (std::size_t system_id{0}; System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());

    system.runningEnergies = system.computeTotalEnergies();

    system.tmmc.clearCMatrix();
    if (system.tmmc.joint) system.tmmc.joint->beginAxisLearning(system.tmmc.rezeroAfterInitialization);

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

    ++system_id;
  };

  for (currentCycle = 0uz; currentCycle < numberOfEquilibrationCycles; ++currentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    performCycle();

    // the molecule count of the second half of the equilibration sets the length of a production cycle
    if (currentCycle >= numberOfEquilibrationCycles / 2uz)
    {
      productionCycleLength.sample(std::transform_reduce(
          systems.begin(), systems.end(), 0uz, std::plus<>{},
          [](const System& system) { return system.numberOfMolecules(); }));
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        std::ostream stream(streams[system_id].rdbuf());
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        std::print(stream, "{}", system.writeEquilibrationStatusReportMC(currentCycle, numberOfEquilibrationCycles));
        std::flush(stream);

        ++system_id;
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
      for (System& system : systems)
      {
        for (std::size_t componentId = 0; Component& component : system.components)
        {
          // the (N, lambda) chain flattens the lambda of the TMMC component only
          if (!(system.tmmc.lambdaChain() && componentId == system.tmmcComponent()))
          {
            component.lambdaGC.WangLandauIteration(
                PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
          }
          if (component.usesGibbsConventionalCFCMC())
          {
            component.lambdaGibbs.WangLandauIteration(
                PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors, true);
          }
          ++componentId;
        }

        system.pairSwapLambdaWangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);

        system.reactionLambdaWangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
      }
    }

    sampleEvolution(numberOfPreInitializationCycles + numberOfInitializationCycles + currentCycle);

    checkpointIfDue(currentCycle);

    t2 = std::chrono::steady_clock::now();

    totalEquilibrationSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);

  continueEquilibrationStage:;
  }

  // Complete the last partial training interval even if the run is shorter than TMMCUpdateEvery.
  // Wang-Landau already has its final weights from the last visit.
  for (System& system : systems)
  {
    TransitionMatrix& matrix = system.tmmc;
    if (matrix.doTMMC && !matrix.joint && matrix.useBias && matrix.useTMBias && !matrix.useWangLandau &&
        matrix.updateTMEvery != 0uz && matrix.numberOfSteps % matrix.updateTMEvery != 0uz)
    {
      matrix.recomputeLnPiAndBias();
    }
  }
}

void MonteCarloTransitionMatrix::production()
{
  std::chrono::steady_clock::time_point t1, t2;

  // The energy-bias maps adapt to a moving host until here. The collection matrix needs fixed proposal rules
  // (or a map that is a function of the current host, 'EnergyBiasRebuildEvery' 1), as in MonteCarlo::production.
  for (System& system : systems) system.fixEnergyBiasGridsForProduction();

  if (simulationStage == SimulationStage::Production)
  {
    // Older production checkpoints may include samples collected under changing weights.
    for (std::size_t i = 0; i < systems.size(); ++i)
    {
      const auto& matrix = systems[i].tmmc;
      if (!matrix.doTMMC || !matrix.useBias) continue;
      auto& status = outputJsons[i]["output"]["tmmc"];
      if (!status.contains("fixedInProduction"))
      {
        status["fixedInProduction"] = false;
        status["fixedOnResume"] = true;
        std::print(streams[i], "WARNING: freezing the saved TMMC bias. Earlier production samples may include adaptive bias updates.\n");
      }
    }
    goto continueProductionStage;
  }
  simulationStage = SimulationStage::Production;

  for (std::size_t system_id{0}; System& system : systems)
  {
    std::ostream stream(streams[system_id].rdbuf());

    system.runningEnergies = system.computeTotalEnergies();

    system.tmmc.numberOfSteps = 0;
    system.mbx.acceptance = {};
    // Keep the weights learned during equilibration. Only fresh production statistics
    // enter the estimates, including when equilibration was skipped.
    if (system.tmmc.joint)
    {
      system.tmmc.joint->startProduction();
      const auto& m = *system.tmmc.joint;
      if (m.learningRounds)
      {
        auto& info = outputJsons[system_id]["output"]["tmmc"]["axisBias"];
        info["updates"] = m.numberOfComputes;
        info["holdCycles"] = m.frozenRounds * m.sampleTMMCEvery;
        info["slopeLimit"] = m.slopeLimit;
      }
    }
    else
    {
      if (system.tmmc.useWangLandau) system.tmmc.fixWangLandauBias();
      system.tmmc.clearStatisticsKeepBias();
    }
    outputJsons[system_id]["output"]["tmmc"]["fixedInProduction"] = true;

    system.mc_moves_statistics.clearMoveStatistics();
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

    ++system_id;
  }

  // every lambda bias to a minimum of zero, histogram by histogram (see System::normalizeLambdaBiasFactors)
  System::normalizeLambdaBiasFactors(systems);

  // the number of steps of a production cycle is fixed here (see 'ProductionCycleLength')
  productionCycleLength.fix(
      std::transform_reduce(systems.begin(), systems.end(), 0uz, std::plus<>{},
                            [](const System& system) { return system.numberOfMolecules(); }),
      systems.front().numerOfAdsorbateComponents());
  if (jointTMMCStepsPerCycle) productionCycleLength.stepsPerCycle = jointTMMCStepsPerCycle;
  for (auto& sys : systems)
    if (sys.tmmc.joint && sys.tmmc.joint->trackCrossings)
      sys.tmmc.joint->beginCrossings(sys.numberOfIntegerMoleculesPerComponent, numberOfProductionCycles,
                                     productionCycleLength.stepsPerCycle);
  for (std::size_t system_id{0}; system_id != streams.size(); ++system_id)
  {
    std::ostream stream(streams[system_id].rdbuf());
    std::print(stream, "Production: {} Monte Carlo steps per cycle (fixed for the whole production stage)\n\n",
               productionCycleLength.stepsPerCycle);
  }

  numberOfSteps = 0uz;
  // (The stage loops end at 'currentCycle < n': a stage that is entered again from a restart file comes in at the
  // bottom of the body, where the counter is advanced before it is tested. With '!=', a restart file that was
  // already at or past the number of cycles of the input, lowered since, counted on until the counter wrapped.)
  for (currentCycle = 0uz; currentCycle < numberOfProductionCycles; ++currentCycle)
  {
    t1 = std::chrono::steady_clock::now();

    estimation.setCurrentSample(currentCycle);

    performCycle();

    // the weight of a box of the Gibbs CFCMC moves depends on the other box: on its molecules for the
    // conventional moves, and on the fractional molecule it holds for the serial swaps
    System::shareGibbsState(systems);
    for (std::size_t system_id{0}; System& system : systems)
    {
      // the virial of this configuration before it is sampled: sampleProperties adds the current excess pressure to
      // the pressure averages, and computed after it the first cycle sampled no virial and the others an earlier one
      bool freshPressure = false;
      std::chrono::steady_clock::duration freshPressureTime{};
      if (currentCycle % 10uz == 0uz || currentCycle % printEvery == 0uz)
      {
        const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
        // As the Monte Carlo driver: for a classical system this is the molecular virial over the volume, as it
        // was here. With MBX, which this driver runs too, it also sets the isotropic estimator of the water
        // stencils that the pressure average then samples; the plain routine that was called here never set it,
        // and the analytic tensor that such a system does not use was stored instead.
        system.updateMolecularPressureForMC();
        freshPressure = true;
        freshPressureTime = std::chrono::steady_clock::now() - start;
      }
      // (the pressure is sampled in the cycles its tensor was computed for)
      system.sampleProperties(system_id, estimation.currentBin, currentCycle, false, freshPressure);
      if (system.forceBasedRDFSampleDue(currentCycle))
      {
        system.sampleForceBasedRDFWithFullGradients(currentCycle, estimation.currentBin);
      }

      if (currentCycle % 10uz == 0uz || currentCycle % printEvery == 0uz)
      {
        system.mc_moves_cputime.energyPressureComputation += freshPressureTime;
        system.averageEnergies.addSample(estimation.currentBin, system.currentEnergyStatus, system.weight());
      }

      system.writeSampledPropertiesMC(system_id, currentCycle);

      ++system_id;
    }

    if (currentCycle % printEvery == 0uz)
    {
      for (std::size_t system_id{0}; System& system : systems)
      {
        std::ostream stream(streams[system_id].rdbuf());
        system.loadings =
            LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent, system.simulationBox);

        std::string status_line{std::format("Current cycle: {} out of {}\n", currentCycle, numberOfProductionCycles)};
        std::print(
            stream, "{}",
            system.writeProductionStatusReportMC(status_line, std::make_pair(currentCycle, numberOfProductionCycles)));
        std::flush(stream);

        ++system_id;
      }
    }

    sampleEvolution(numberOfPreInitializationCycles + numberOfInitializationCycles +
                    numberOfEquilibrationCycles + currentCycle);

    checkpointIfDue(currentCycle);

    t2 = std::chrono::steady_clock::now();

    totalProductionSimulationTime += (t2 - t1);
    totalSimulationTime += (t2 - t1);

  continueProductionStage:;
  }

  // Write the collection matrix and the last state of the sampled properties
  for (std::size_t system_id{0}; System& system : systems)
  {
    // Refresh the estimate after the final partial interval without changing the saved bias.
    // (the statistics are written once, below: the refresh wrote them too, and the file was written twice here)
    if (system.tmmc.doTMMC && !system.tmmc.joint)
      system.tmmc.recomputeLnPiAndBias(TransitionMatrix::BiasUpdate::Keep, false);
    system.tmmc.writeStatistics();
    if (system.tmmc.joint) system.tmmc.joint->writeCrossings();
#ifdef __linux__
    if (system.tmmc.joint) sendJointProduction(*system.tmmc.joint);
#endif
    // TMMC writes the initialization coordinates before sampling. Preserve the
    // actual endpoint for MBX energy and accepted-state replay checks.
    if (system.usesMBX() && numberOfProductionCycles > 0) system.writeRestartFile(system_id);
    // cycle 0 passes the 'writeEvery' gate of every writer: with the number of the last cycle the final state was
    // written only when the number of production cycles was a multiple of each 'writeEvery' (with the default of
    // 5000 a run of 1000 cycles left the file of its first cycle, of one sample)
    system.writeSampledPropertiesMC(system_id, 0uz);
    system.writePropertiesEvolution(system_id,
                                    numberOfPreInitializationCycles + numberOfInitializationCycles +
                                        numberOfEquilibrationCycles + numberOfProductionCycles,
                                    true);
    ++system_id;
  }
}

void MonteCarloTransitionMatrix::output()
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
    const std::optional<bool> reuseStateEnergy = system.mbx.reuseStateEnergy;
    system.mbx.reuseStateEnergy = false;
    RunningEnergy recomputedEnergies = system.computeTotalEnergies();
    system.mbx.reuseStateEnergy = reuseStateEnergy;
    RunningEnergy drift = system.runningEnergies - recomputedEnergies;
    stream << system.runningEnergies.printMCDiff(recomputedEnergies);

    std::print(stream, "\n\n");

    std::print(stream, "Monte-Carlo moves statistics\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", system.writeMCMoveStatistics());
    std::print(stream, "{}", system.writeMBXStatistics());

    std::print(stream, "Production run counting of the MC moves summed over systems and components\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", countTotal.writeMCMoveStatistics(numberOfSteps));

    std::print(stream, "\n\n");

    std::print(stream, "Production run CPU timings of the MC moves\n");
    std::print(stream, "========================================================================================================================\n\n");

    for (std::size_t componentId{0}; const Component& component : system.components)
    {
      std::print(stream, "{}", component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));
      ++componentId;
    }
    std::print(stream, "{}", system.mc_moves_cputime.writeMCMoveCPUTimeStatistics());

    std::print(stream, "Production run CPU timings of the MC moves summed over systems and components\n");
    std::print(stream, "========================================================================================================================\n\n");

    std::print(stream, "{}", total.writeMCMoveCPUTimeStatistics(totalProductionSimulationTime));
    std::print(stream, "Pre-initialization simulation time: {:14f} [s]\n",
               totalPreInitializationSimulationTime.count());
    std::print(stream, "Initalization simulation time:  {:14f} [s]\n", totalInitializationSimulationTime.count());
    std::print(stream, "Equilibration simulation time:  {:14f} [s]\n", totalEquilibrationSimulationTime.count());
    std::print(stream, "Production simulation time:     {:14f} [s]\n", totalProductionSimulationTime.count());
    std::print(stream, "Total simulation time:          {:14f} [s]\n", totalSimulationTime.count());
    std::print(stream, "\n\n");

    // Under the TMMC bias the walk samples a flattened distribution of N, so the averages below are flat-histogram
    // averages over the macrostate window, not grand-canonical properties at the fugacity of the run. The
    // grand-canonical loading follows from ln Pi.
    if (system.tmmc.doTMMC && !system.tmmc.joint)
    {
      const std::size_t trackedComponent = system.tmmcComponent();
      // The estimate is that of the end of the production, which refreshed it and wrote the statistics; it is
      // refreshed here for an output that is written on its own. No step lies between the two: this is no update
      // to count (the file said one more than there were) and no reason to write the statistics a third time.
      const std::size_t numberOfUpdates = system.tmmc.numberOfUpdates;
      system.tmmc.recomputeLnPiAndBias(TransitionMatrix::BiasUpdate::Keep, false);
      system.tmmc.numberOfUpdates = numberOfUpdates;
      const std::optional<std::pair<double, double>> reweighted =
          system.tmmc.reweightedMoleculeCountMeanAndVariance();
      std::print(stream, "Transition-matrix reweighting\n");
      std::print(stream, "========================================================================================================================\n\n");
      if (system.tmmc.useBias)
      {
        std::print(stream,
                   "    The walk ran under the TMMC bias: the energies, enthalpies, loadings, histograms and other\n"
                   "    averages printed below are flat-histogram averages over the macrostate window [{}, {}], not\n"
                   "    grand-canonical properties at the pressure of the run.\n",
                   system.tmmc.minMacrostate, system.tmmc.maxMacrostate);
      }
      if (reweighted.has_value())
      {
        std::print(stream,
                   "    Grand-canonical loading of '{}' from ln Pi at the pressure of the run (within the window):\n"
                   "        <N> = {:.6f} molecules, var(N) = {:.6f}\n\n",
                   system.components[trackedComponent].name, reweighted->first, reweighted->second);
        outputJsons[system_id]["output"]["tmmcReweighted"]["meanNumberOfMolecules"] = reweighted->first;
        outputJsons[system_id]["output"]["tmmcReweighted"]["varianceNumberOfMolecules"] = reweighted->second;
        // ln Pi is one estimate only over a run of links with accepted transitions in both directions
        const std::optional<std::pair<std::size_t, std::size_t>> visited = system.tmmc.visitedMoleculeRange();
        const std::optional<std::pair<std::size_t, std::size_t>> supported = system.tmmc.supportedMoleculeRange();
        if (visited.has_value() && supported.has_value())
        {
          outputJsons[system_id]["output"]["tmmcReweighted"]["supportedRange"] = {supported->first, supported->second};
          if (supported.value() != visited.value())
          {
            std::print(stream,
                       "    WARNING: the visited range N = {}-{} is not connected: a link between neighbouring states\n"
                       "    has no accepted transition in one of its directions, and ln Pi is carried flat across it.\n"
                       "    The loading above is over the longest connected run, N = {}-{} (column 'segment' of\n"
                       "    '{}').\n\n",
                       visited->first, visited->second, supported->first, supported->second,
                       system.tmmc.statisticsFileName);
          }
        }
      }
      else
      {
        std::print(stream, "    No macrostate was visited; no reweighted loading.\n\n");
      }
      outputJsons[system_id]["output"]["tmmcReweighted"]["flatHistogramAverages"] = system.tmmc.useBias;
    }

    std::print(
        stream, "{}",
        system.averageEnergies.writeAveragesStatistics(system.hasExternalField, system.framework, system.components,
                                                       system.usesMBX()));
    if (system.hasMolecularPressure() && !(system.framework.has_value() && !system.framework->hasMobileAtoms()))
    {
      // (the isotropic MBX estimator has no tensor to print, as in the Monte Carlo driver)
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

    // json statistics
    outputJsons[system_id]["output"]["runningEnergies"] = system.runningEnergies.jsonMC();
    outputJsons[system_id]["output"]["recomputedEnergies"] = recomputedEnergies.jsonMC();
    outputJsons[system_id]["output"]["drift"] = drift.jsonMC();

    outputJsons[system_id]["output"]["MCMoveStatistics"]["system"] = system.jsonMCMoveStatistics();
    // outputJsons[system.systemId]["output"]["MCMoveStatistics"]["summedOverAllSystems"] =
    //    countTotal.jsonAllSystemStatistics(numberOfSteps);

    outputJsons[system_id]["output"]["cpuTimings"]["summedSystemsAndComponents"] =
        total.jsonOverallMCMoveCPUTimeStatistics(totalProductionSimulationTime);
    outputJsons[system_id]["output"]["cpuTimings"]["preInitialization"] = totalPreInitializationSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["initialization"] = totalInitializationSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["equilibration"] = totalEquilibrationSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["production"] = totalProductionSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["total"] = totalSimulationTime.count();
    outputJsons[system_id]["output"]["cpuTimings"]["system"] =
        system.mc_moves_cputime.jsonSystemMCMoveCPUTimeStatistics();

    for (const Component& component : system.components)
    {
      // outputJsons[system.systemId]["output"]["MCMoveStatistics"][component.name]["percentage"] =
      //     component.mc_moves_statistics.jsonMCMoveStatistics(numberOfSteps);
      outputJsons[system_id]["output"]["cpuTimings"][component.name] =
          component.mc_moves_cputime.jsonComponentMCMoveCPUTimeStatistics();
    }

    if (system.usesMBX())
    {
      auto execution = system.jsonMBXMCExecution();
      const auto& stats = system.mbx.engine.statistics;
      execution["TMMCRunTotals"] = {{"gpu_pme_calls", stats.gpuPMECalls},
                                    {"gpu_framework_calls", stats.gpuFrameworkCalls},
                                    {"gpu_framework_fallbacks", stats.gpuFrameworkFallbacks},
                                    {"pair_gpu_updates", stats.pairGpuUpdates},
                                    {"pair_gpu_rebuilds", stats.pairGpuRebuilds},
                                    {"pair_fallbacks", stats.pairFallbacks},
                                    {"water_trimer_updates", stats.waterTrimerUpdates},
                                    {"water_trimer_rebuilds", stats.waterTrimerRebuilds}};
      outputJsons[system_id]["output"]["MBXMCExecution"] = std::move(execution);
    }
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
    outputJsons[system_id]["properties"]["averagePartialMolarProperties"] =
        system.averagePartialMolarProperties.jsonAveragesStatistics(system.swappableComponents, system.components);

    std::ofstream json(outputJsonFileNames[system_id]);
    json << outputJsons[system_id].dump(4);

    ++system_id;
  }
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const MonteCarloTransitionMatrix& mc)
{
  archive << mc.versionNumber;

  archive << mc.numberOfProductionCycles;
  archive << mc.numberOfPreInitializationCycles;
  archive << mc.numberOfInitializationCycles;
  archive << mc.numberOfEquilibrationCycles;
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
  archive << mc.random;

  archive << mc.fractionalMoleculeSystem;

  archive << mc.estimation;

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

  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, MonteCarloTransitionMatrix& mc)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > mc.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'MonteCarloTransitionMatrix' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> mc.numberOfProductionCycles;
  archive >> mc.numberOfPreInitializationCycles;
  archive >> mc.numberOfInitializationCycles;
  archive >> mc.numberOfEquilibrationCycles;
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
  archive >> mc.random;

  archive >> mc.fractionalMoleculeSystem;

  archive >> mc.estimation;

  archive >> mc.productionCycleLength.moleculeCountSum;
  archive >> mc.productionCycleLength.numberOfSamples;
  archive >> mc.productionCycleLength.stepsPerCycle;
  archive >> mc.productionCycleLength.fixed;

  archive >> mc.totalPreInitializationSimulationTime;
  archive >> mc.totalInitializationSimulationTime;
  archive >> mc.totalEquilibrationSimulationTime;
  archive >> mc.totalProductionSimulationTime;
  archive >> mc.totalSimulationTime;

  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("MonteCarloTransitionMatrix: Error in binary restart\n"));
  }

  for (const System& system : mc.systems)
  {
    const auto& matrix = system.tmmc;
    if (!matrix.doTMMC) continue;
    const auto& counts = system.numberOfIntegerMoleculesPerComponent;
    if (matrix.joint)
    {
      requireIntegerJointState(system);
      matrix.joint->collectionRow(counts);
    }
    else if (system.tmmcComponent() >= counts.size() ||
             (matrix.rejectOutOfBound && (counts[system.tmmcComponent()] < matrix.minMacrostate ||
                                         counts[system.tmmcComponent()] > matrix.maxMacrostate)))
    {
      throw std::runtime_error("TMMC checkpoint population is outside the archived scalar window");
    }
  }
  return archive;
}
