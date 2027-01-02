module;
#ifdef __linux__
#include <fcntl.h>
#include <signal.h>
#include <spawn.h>
#include <sys/socket.h>
#include <sys/wait.h>
#include <unistd.h>

#include <cerrno>
#endif

module parallel_tmmc;

import std;

import stringutils;
import finite_value;
import hardware_info;
import archive;
import graceful_shutdown;
import system;
import walker_ewald_workspace;
import interactions_ewald;
import framework;
import randomnumbers;
import input_reader;
import component;
import averages;
import property_loading;
import units;
import simulationbox;
import forcefield;
import vdwparameters;
import equation_of_states;
import energy_status;
import running_energy;
import atom;
import scaling;
import int3;
import double3;
import double3x3;
import property_lambda_probability_histogram;
import simulation_schedule;
import transition_matrix;
import transition_matrix_nd;
import mc_moves;
import mc_moves_move_types;
import mc_moves_parallel_tempering_swap;
import system_preparation;
import mc_moves_cputime;
import mc_moves_statistics;
import mc_moves_probabilities;
import move_statistics;
import cbmc;
import json;
import isotherm_bet;
import nitrogen_bet_setup;

#include "internal/walker_barrier.inc"

// An increment of ln Pi whose error exceeds this many natural logs is reported as poorly converged: it moves
// the pressure at which that macrostate fills by the same factor, exp(0.5) = 1.6.
static constexpr double poorlyConvergedIncrementError = 0.5;
static constexpr std::size_t maximumRefinementBatchCycles = 40000uz;

// The analysis-property writers (RDFs, density grid, histograms, molecule properties) gate
// themselves on their own 'writeEvery'; a cycle argument of 0 forces the write (used for the
// final flush at the end of the run). The walker id keys the output filenames, so every walker
// writes its own set of files.
static void writeWalkerAnalysisOutputs(System& system, std::size_t walkerId, std::size_t cycle)
{
  if (system.propertyConventionalRadialDistributionFunction.has_value())
  {
    system.propertyConventionalRadialDistributionFunction->writeOutput(
        system.forceField, walkerId, system.simulationBox.volume, system.totalNumberOfPseudoAtoms, cycle);
  }
  if (system.propertyRadialDistributionFunction.has_value())
  {
    system.propertyRadialDistributionFunction->writeOutput(system.forceField, walkerId, system.simulationBox.volume,
                                                           system.totalNumberOfPseudoAtoms, cycle);
  }
  if (system.propertyDensityGrid.has_value())
  {
    system.propertyDensityGrid->writeOutput(walkerId, system.simulationBox, system.forceField, system.framework,
                                            system.components, cycle,
                                            system.spanOfFrameworkAtoms());
  }
  if (system.averageEnergyHistogram.has_value())
  {
    system.averageEnergyHistogram->writeOutput(walkerId, cycle);
  }
  if (system.averageNumberOfMoleculesHistogram.has_value())
  {
    system.averageNumberOfMoleculesHistogram->writeOutput(walkerId, system.components, cycle);
  }
  if (system.propertyMoleculeProperties.has_value())
  {
    system.propertyMoleculeProperties->writeOutput(walkerId, system.components, cycle);
  }
  // (sampled with the other properties of the replica, and written by the parallel-tempering driver only)
  if (system.propertyEndToEndACF.has_value())
  {
    system.propertyEndToEndACF->writeOutput(walkerId, system.components, cycle);
  }
  if (system.propertyMoleculeShape.has_value())
  {
    system.propertyMoleculeShape->writeOutput(walkerId, system.components, cycle);
  }
  if (system.propertyMoleculeBackbone.has_value())
  {
    system.propertyMoleculeBackbone->writeOutput(walkerId, system.components, cycle);
  }
  // sampled every cycle (System::sampleProperties) as in MonteCarlo, which writes it in writeSampledPropertiesMC
  if (system.propertyMSD.has_value())
  {
    system.propertyMSD->writeOutput(walkerId, system.components, cycle);
  }
}

namespace
{
// Adding the walker ID to the run seed makes adjacent runs share all but
// one stream. Mix the full inputs separately, independent of thread order.
// A helper gets a new stream each time a paused slot is put back to work.
std::size_t walkerSeed(std::uint64_t runSeed, std::uint64_t slot,
                       std::optional<std::uint64_t> helperStart = std::nullopt)
{
  const auto cycle = helperStart.value_or(0);
  // seed_seq consumes 32-bit words. Keep both halves of every input.
  std::seed_seq sequence{runSeed, runSeed >> 32, slot, slot >> 32, std::uint64_t{helperStart.has_value()},
                         cycle, cycle >> 32};
  std::array<std::uint32_t, 2> words;
  sequence.generate(words.begin(), words.end());
  return static_cast<std::size_t>((std::uint64_t{words[1]} << 32) | words[0]);
}

// A window whose lower bound is past the physical packing can never be grown into. The whole
// budget is spent per molecule, single-threaded, before any sampling starts, so it also sets how
// long the run takes to notice that the window is impossible.
constexpr std::size_t maxGrowAttempts = 5000uz;

// Placement bypasses the normal accepted-move energy updates. Rebuild
// before fixed-loading relaxation so the first energy difference is valid.
std::size_t relaxPacking(System& system, RandomNumber& rng, std::size_t id)
{
  const auto count = system.numberOfIntegerMoleculesPerComponent[id];
  if (!count) return 0uz;
  const auto& moves = system.components[id].mc_moves_probabilities;
  const bool translate = moves.getProbability(Move::Types::Translation) > 0.0;
  const bool reinsert = moves.getProbability(Move::Types::ReinsertionCBMC) > 0.0;
  const bool rotate = system.components[id].atoms.size() > 1uz && moves.getProbability(Move::Types::Rotation) > 0.0;
  if (!translate && !rotate && !reinsert) return 0uz;

  system.rebuildConfigurationDerivedState();
  const auto steps = std::clamp(count, 20uz, 500uz);
  std::size_t fractional = 0uz;
  for (std::size_t step = 0; step < steps; ++step)
  {
    auto move = Move::Types::Translation;
    if (reinsert && ((!translate && !rotate) || step % 4uz == 0uz))
      move = Move::Types::ReinsertionCBMC;
    else if (rotate && (!translate || step % 2uz != 0uz))
      move = Move::Types::Rotation;
    MC_Moves::performRandomMoveEquilibration(rng, system, system, id, fractional, move);
  }
  // The next window can inherit this configuration during setup.
  system.mc_moves_statistics.clearMoveStatistics();
  system.mc_moves_cputime.clearTimingStatistics();
  system.components[id].mc_moves_statistics.clearMoveStatistics();
  system.components[id].mc_moves_cputime.clearTimingStatistics();
  return steps;
}

bool canReduceTo(const System& system, std::size_t component, std::size_t target)
{
  std::size_t linked = 0;
  for (auto j = system.numberOfFractionalMoleculesPerComponent[component];
       j < system.numberOfMoleculesPerComponent[component]; ++j)
    if (system.crossLinks.moleculeIsLinked(component, j) && ++linked > target) return false;
  return true;
}

bool growToMacrostate(System& system, RandomNumber& rng, std::size_t target, std::size_t& relaxationSteps)
{
  // the macrostate is the count of the tracked adsorbate (a cation may come before it in the list)
  const std::size_t componentId = system.tmmcComponent();
  // A template that already holds more molecules than the window starts at (put together in code, or read from a
  // restart file, which 'CreateNumberOfMolecules' does not count) is brought down to it. Growing only upward left
  // the lower windows above their range, where the walk is let back in by unbiased deletions alone, which a
  // condensing fugacity never accepts: those windows collected nothing. The energies and the Ewald sums are
  // computed after the growth, for the molecules that are then there.
  while (system.numberOfIntegerMoleculesPerComponent[componentId] > target)
  {
    const std::size_t first = system.numberOfFractionalMoleculesPerComponent[componentId];
    std::optional<std::size_t> selectedMolecule{};
    for (std::size_t moleculeId = system.numberOfMoleculesPerComponent[componentId]; moleculeId-- > first;)
    {
      // a cross-linked molecule can not leave the system
      if (system.crossLinks.moleculeIsLinked(componentId, moleculeId)) continue;
      selectedMolecule = moleculeId;
      break;
    }
    if (!selectedMolecule.has_value())
    {
      throw std::runtime_error(std::format(
          "[ParallelTMMC]: the template system holds {} cross-linked molecules of the adsorbate, more than the "
          "macrostate {} its window starts at\n",
          system.numberOfIntegerMoleculesPerComponent[componentId], target));
    }
    system.deleteMolecule(componentId, selectedMolecule.value(),
                          system.spanOfMolecule(componentId, selectedMolecule.value()));
  }
  while (system.numberOfIntegerMoleculesPerComponent[componentId] < target)
  {
    // The grow filters every trial against the blocking pockets, so the returned molecule needs no
    // further pocket check.
    std::optional<CBMC::GrowResult> growData = std::nullopt;
    for (std::size_t attempt = 0; attempt < maxGrowAttempts; ++attempt)
    {
      if (attempt == 64uz || attempt == 256uz || attempt == 1024uz || attempt == 4096uz)
        relaxationSteps += relaxPacking(system, rng, componentId);
      growData = CBMC::growNewMolecule(rng, system.makeGrowContext(CBMC::CutOffMode::Full).forPlacement(),
                                       system.components[componentId],
                                       {.componentId = componentId, .moleculeId = system.numberOfMolecules()});
      if (growData && growData->energies.potentialEnergy() <= system.forceField.energyOverlapCriteria) break;
      growData.reset();
    }
    if (!growData) return false;

    system.insertMolecule(componentId, growData->molecule, growData->atoms);
  }
  return true;
}

// Keep the initial exploration through equilibration. Production starts with fresh statistics.
void pinWalkerWindow(System& system, double temperature, std::size_t windowIndex, std::size_t minN, std::size_t maxN)
{
  system.tmmc.minMacrostate = minN;
  system.tmmc.maxMacrostate = maxN;
  system.tmmc.rezeroAfterInitialization = false;
  system.tmmc.statisticsFileName = std::format("tmmc/tmmc_statistics_{}_w{}.parallel_tmmc.txt", temperature, windowIndex);
  system.tmmc.initialize();
}

// Neighboring partition segments [boundaries[w], boundaries[w+1]] are expanded by `overlap` so
// the walkers share several interior macrostates, not only the bound state they cannot cross.
struct WindowRange
{
  std::size_t lo;
  std::size_t hi;
};

WindowRange overlappedWindow(std::size_t windowIndex, std::size_t numberOfWindows, std::size_t minMacrostate,
                             std::size_t maxMacrostate, const std::vector<std::size_t>& windowBoundaries)
{
  WindowRange range{windowBoundaries[windowIndex], windowBoundaries[windowIndex + 1uz]};
  if (numberOfWindows <= 1uz) return range;
  const std::size_t span = maxMacrostate - minMacrostate;
  const std::size_t slice = std::max(1uz, span / numberOfWindows);
  const std::size_t overlap = std::max(4uz, slice / 3uz);
  if (windowIndex > 0uz)
  {
    range.lo -= std::min(overlap, range.lo - minMacrostate);
  }
  if (windowIndex + 1uz < numberOfWindows)
  {
    range.hi = std::min(maxMacrostate, range.hi + overlap);
  }
  return range;
}

WindowRange initialWindow(const ParallelTMMC& driver, std::size_t slot)
{
  const std::size_t w = slot / driver.minimumWalkersPerWindow;
  if (!driver.automaticWindows)
    return overlappedWindow(w, driver.numberOfWindows, driver.minMacrostate, driver.maxMacrostate,
                            driver.windowBoundaries);
  // Reserve several groups per initial interval for recursive bisection.
  // Partition all slots evenly between parents, including an odd remainder.
  const auto slots = driver.numberOfWindows;
  const auto parents =
      driver.automaticEquilibration
          ? std::max(1uz, std::min(slots / 4uz, static_cast<std::size_t>(std::sqrt(static_cast<double>(slots)))))
          : slots;
  const auto parent = w * parents / slots;
  const auto start = (parent * slots + parents - 1uz) / parents;
  const auto end = ((parent + 1uz) * slots + parents - 1uz) / parents;
  const std::size_t lo = driver.windowBoundaries[start];
  const std::size_t hi = driver.windowBoundaries[end];
  const std::size_t overlap = driver.sharedBias ? 1uz : std::clamp((hi - lo) / 5uz, 1uz, 4uz);
  return {lo - std::min(overlap, lo - driver.minMacrostate), hi + std::min(overlap, driver.maxMacrostate - hi)};
}
}  // namespace

std::vector<std::size_t> tmmcWindowBoundariesWithinPacking(const std::vector<std::size_t>& boundaries,
                                                           std::size_t packed)
{
  std::vector<std::size_t> kept;
  if (boundaries.empty()) return kept;
  kept.push_back(boundaries.front());
  for (std::size_t index = 1uz; index + 1uz < boundaries.size() && boundaries[index] < packed; ++index)
  {
    kept.push_back(boundaries[index]);
  }
  kept.push_back(packed);
  return kept;
}

static double rowTotal(const double3& row) { return row.x + row.y + row.z; }

// Keep every supported increment, even in a short segment disconnected from the rest of the
// window. Comparing these local ratios needs no common normalization between windows.
static std::vector<double> tmmcLogIncrements(std::span<const double3> collectionMatrix,
                                             std::size_t numberOfMacrostates, std::size_t nLambda,
                                             double logZero, double logZeroThreshold,
                                             std::span<const double3> attempts = {},
                                             std::span<const double> localLogRatios = {},
                                             std::vector<double>* chainIncrements = nullptr)
{
  const std::size_t nChain = collectionMatrix.size();
  if (!localLogRatios.empty() && localLogRatios.size() + 1uz != nChain)
    throw std::runtime_error("ParallelTMMC: expected one local reference per chain link");

  // the detailed-balance increment of every chain link, ln P(i -> i+1) - ln P(i+1 -> i); a link
  // without an accepted transition in one of its directions, or out of an unvisited row, has none
  std::vector<double> chainIncrement(nChain > 0uz ? nChain - 1uz : 0uz, logZero);
  for (std::size_t index = 0; index < nChain; ++index)
  {
    if (index + 1uz >= nChain) continue;
    const auto [forwardTotal, reverseTotal] = TransitionMatrix::linkDenominators(collectionMatrix, attempts, index);
    if (collectionMatrix[index].z > 0.0 && collectionMatrix[index + 1uz].x > 0.0 && forwardTotal > 0.0 &&
        reverseTotal > 0.0)
    {
      chainIncrement[index] = std::log(collectionMatrix[index].z) - std::log(forwardTotal) -
                              std::log(collectionMatrix[index + 1uz].x) + std::log(reverseTotal);
      // Undo the local tilt before summing the path from (N,0) to (N+1,0).
      if (!localLogRatios.empty()) chainIncrement[index] -= localLogRatios[index];
    }
  }

  // the macrostate increment ln Pi(N+1) - ln Pi(N) is the walk from (N, 0) to (N+1, 0) along the
  // chain (one link for 1D TMMC, nLambda links for (N, λ)), supported when every link on it is
  std::vector<double> increment(numberOfMacrostates - 1uz, logZero);
  for (std::size_t n = 0; n + 1uz < numberOfMacrostates; ++n)
  {
    double sum = 0.0;
    bool supported = true;
    for (std::size_t k = 0; k < nLambda; ++k)
    {
      const std::size_t index = n * nLambda + k;
      if (index >= chainIncrement.size() || chainIncrement[index] <= logZeroThreshold)
      {
        supported = false;
        break;
      }
      sum += chainIncrement[index];
    }
    if (supported) increment[n] = sum;
  }

  if (chainIncrements) *chainIncrements = std::move(chainIncrement);
  return increment;
}

// A single available path supplies the entire increment. A leave-one-out
// estimate must retain every contribution used by the full sample.
static double directShare(double chain, double integer, double weight)
{
  if (integer <= -1e299) return 0.0;
  if (chain <= -1e299) return 1.0;
  return weight;
}

static double mixedIncrement(double chain, double integer, double weight)
{
  if ((weight < 1.0 && chain <= -1e299) || (weight > 0.0 && integer <= -1e299)) return -1e300;
  if (weight == 0.0) return chain;
  if (weight == 1.0) return integer;
  return std::lerp(chain, integer, weight);
}

static std::vector<double> integrateIncrements(std::span<const double3> collectionMatrix,
                                               std::span<const double> increment, std::size_t nLambda, double logZero,
                                               double logZeroThreshold)
{
  const auto numberOfMacrostates = increment.size() + 1uz;
  const auto nChain = collectionMatrix.size();
  std::vector<double> logPi(numberOfMacrostates, logZero);

  // ln Pi is one estimate only over a run of supported increments: nothing ties the gauge across an increment
  // that nothing supports. The recursion runs over the longest such run (of several of one length the one with
  // the most moves out of its integer states: the first one was taken, and a single visit of N = 0 on the way into
  // a basin that was then sampled for the whole run won from that basin), as
  // TransitionMatrix::supportedMoleculeRange does, gauged to zero at its lowest macrostate; the states outside
  // it stay at the 'log of zero' sentinel. It started at the lowest visited macrostate and stopped at the first
  // unsupported increment: a lowest state that was visited without a transition back into it (one visit in the
  // collection matrix of a block, or a visit of (N, k > 0) without (N, 0) on an (N, lambda) chain) then left
  // the whole chain above it at the sentinel, and the isotherm collapsed onto that state.
  auto integerStateTotal = [&](std::size_t n) -> double
  {
    const std::size_t index = n * nLambda;
    return index < nChain ? rowTotal(collectionMatrix[index]) : 0.0;
  };
  std::size_t runStart = numberOfMacrostates;
  std::size_t runLength = 0uz;
  double runTotal = 0.0;
  for (std::size_t n = 0; n < increment.size();)
  {
    if (increment[n] <= logZeroThreshold)
    {
      ++n;
      continue;
    }
    std::size_t end = n;
    while (end < increment.size() && increment[end] > logZeroThreshold) ++end;
    double total = 0.0;
    for (std::size_t state = n; state <= end; ++state) total += integerStateTotal(state);
    if (end - n > runLength || (end - n == runLength && total > runTotal))
    {
      runStart = n;
      runLength = end - n;
      runTotal = total;
    }
    n = end;
  }
  // Without a supported increment a single macrostate is all there is: the one whose integer state (N, 0) has
  // the most moves out of it. (The lowest visited one was taken, also when only its fractional states (N, k > 0)
  // of an (N, lambda) chain were visited: a loading was then reported at a molecule count that was never sampled.)
  if (runLength == 0uz)
  {
    double largest = 0.0;
    for (std::size_t n = 0; n < numberOfMacrostates; ++n)
    {
      if (integerStateTotal(n) > largest)
      {
        largest = integerStateTotal(n);
        runStart = n;
      }
    }
  }
  if (runStart >= numberOfMacrostates) return logPi;

  logPi[runStart] = 0.0;
  for (std::size_t n = runStart; n < runStart + runLength; ++n)
  {
    logPi[n + 1uz] = logPi[n] + increment[n];
  }
  return logPi;
}

std::vector<double> tmmcReconstructLogPi(const std::vector<double3>& collectionMatrix, std::size_t numberOfMacrostates,
                                         std::size_t nLambda, double logZero, double logZeroThreshold)
{
  if (numberOfMacrostates == 0uz) return {};
  nLambda = std::max(1uz, nLambda);
  const auto increment = tmmcLogIncrements(collectionMatrix, numberOfMacrostates, nLambda, logZero, logZeroThreshold);
  return integrateIncrements(collectionMatrix, increment, nLambda, logZero, logZeroThreshold);
}

static bool validProductionTargets(std::optional<double> loading, std::optional<double> area)
{
  const auto valid = [](std::optional<double> target)
  { return !target || (isFiniteValue(*target) && *target > 0.0 && *target < 1.0); };
  return (loading || area) && valid(loading) && valid(area);
}

// The iteration was carried out on the probabilities themselves: p(s) and Z_i as doubles, with the weights as
// exp(bias + shift). That holds within one window, whose span is limited when the grid is laid out, and not over
// the grid: with ln p spanning more than the 709 of a double (a few hundred molecules of an adsorbate) the states
// of low probability were flushed to zero by the normalization, the windows that hold only such states got a
// normalizer of zero, and the run that had sampled all of them ended with "Invalid window normalization" (or, a
// normalizer near the bottom of the range under a large weight, with an infinity and "Invalid WHAM
// normalization"). Below that limit the distribution came out, with its tail rounded off.
JointWhamSolution solveJointWham(std::span<const JointWhamLink> links, std::size_t numberOfWindows,
                                 std::size_t numberOfStates, std::size_t maximumIterations, double tolerance)
{
  // (the mark of a sum without terms: a finite number, since the build's flags do not keep an infinity)
  constexpr double absent = std::numeric_limits<double>::lowest();
  JointWhamSolution solution;
  solution.logProbability.assign(numberOfStates, absent);
  solution.logNormalizers.assign(numberOfWindows, 0.0);
  solution.counts.assign(numberOfStates, 0uz);
  std::vector<std::size_t>& counts = solution.counts;
  std::vector<std::size_t> visits(numberOfWindows, 0uz);

  for (const JointWhamLink& link : links)
  {
    if (link.window >= numberOfWindows || link.state >= numberOfStates)
      throw std::invalid_argument("Joint WHAM: a link outside the windows or the states");
    counts[link.state] += link.visits;
    visits[link.window] += link.visits;
  }
  std::vector<JointWhamLink> kept;
  kept.reserve(links.size());
  for (const JointWhamLink& link : links)
  {
    if (!counts[link.state]) continue;
    if (!isFiniteValue(link.logWeight)) throw std::runtime_error("Invalid joint bias");
    kept.push_back(link);
  }
  std::vector<std::size_t> active;
  std::vector<double> logCounts(numberOfStates, 0.0);
  for (std::size_t s = 0; s < numberOfStates; ++s)
  {
    if (!counts[s]) continue;
    active.push_back(s);
    logCounts[s] = std::log(static_cast<double>(counts[s]));
  }
  std::vector<double> logVisits(numberOfWindows, 0.0);
  for (std::size_t i = 0; i < numberOfWindows; ++i)
    if (visits[i]) logVisits[i] = std::log(static_cast<double>(visits[i]));

  std::vector<double>& logProbability = solution.logProbability;
  std::vector<double>& logNormalizers = solution.logNormalizers;

  // The first estimate of the normalizers. In a state that two windows visited, c_i(s) / (n_i w_i(s)) is p(s) / Z_i
  // in both of them, so that the difference of its logarithms is ln Z_j - ln Z_i; averaged over the states the two
  // share, with the weight c_i c_j / (c_i + c_j) of the less visited of the two. The windows are then reached
  // one from another, the pair with the most shared visits first.
  {
    std::vector<std::size_t> order;
    order.reserve(kept.size());
    for (std::size_t j = 0; j < kept.size(); ++j)
      if (kept[j].visits) order.push_back(j);
    std::ranges::stable_sort(order, {}, [&](std::size_t j) { return kept[j].state; });
    std::map<std::pair<std::size_t, std::size_t>, std::pair<double, double>> shared;
    const auto ownEstimate = [&](const JointWhamLink& link)
    { return std::log(static_cast<double>(link.visits)) - logVisits[link.window] - link.logWeight; };
    for (std::size_t first = 0; first < order.size();)
    {
      std::size_t last = first;
      while (last < order.size() && kept[order[last]].state == kept[order[first]].state) ++last;
      for (std::size_t x = first; x < last; ++x)
        for (std::size_t y = x + 1; y < last; ++y)
        {
          const JointWhamLink& one = kept[order[x]];
          const JointWhamLink& other = kept[order[y]];
          if (one.window == other.window) continue;
          const JointWhamLink& lower = one.window < other.window ? one : other;
          const JointWhamLink& upper = one.window < other.window ? other : one;
          const double weight = static_cast<double>(lower.visits) * static_cast<double>(upper.visits) /
                                (static_cast<double>(lower.visits) + static_cast<double>(upper.visits));
          std::pair<double, double>& sums = shared[{lower.window, upper.window}];
          sums.first += weight * (ownEstimate(lower) - ownEstimate(upper));
          sums.second += weight;
        }
      first = last;
    }
    struct Step
    {
      double weight;
      std::size_t from, to;
      double difference;  // ln Z_to - ln Z_from
      bool operator<(const Step& other) const
      {
        return weight != other.weight ? weight < other.weight : std::tie(from, to) > std::tie(other.from, other.to);
      }
    };
    std::vector<std::vector<Step>> neighbours(numberOfWindows);
    for (const auto& [pair, sums] : shared)
    {
      const double difference = sums.first / sums.second;
      neighbours[pair.first].push_back({sums.second, pair.first, pair.second, difference});
      neighbours[pair.second].push_back({sums.second, pair.second, pair.first, -difference});
    }
    std::vector<bool> reached(numberOfWindows, false);
    for (std::size_t seed = 0; seed < numberOfWindows; ++seed)
    {
      if (reached[seed]) continue;
      reached[seed] = true;
      std::priority_queue<Step> queue(neighbours[seed].begin(), neighbours[seed].end());
      while (!queue.empty())
      {
        const Step step = queue.top();
        queue.pop();
        if (reached[step.to]) continue;
        reached[step.to] = true;
        logNormalizers[step.to] = logNormalizers[step.from] + step.difference;
        for (const Step& onward : neighbours[step.to])
          if (!reached[onward.to]) queue.push(onward);
      }
    }
    for (const double value : logNormalizers)
      if (!isFiniteValue(value)) throw std::runtime_error("Invalid window normalization");
  }

  std::vector<double> exponent(kept.size());
  std::vector<double> stateTop(numberOfStates), stateSum(numberOfStates);
  std::vector<double> windowTop(numberOfWindows), windowSum(numberOfWindows), next(numberOfWindows);
  for (std::size_t step = 1; step <= maximumIterations; ++step)
  {
    // ln sum_i n_i w_i(s) / Z_i (a window without visits has no term in it)
    for (const std::size_t s : active) stateTop[s] = absent;
    for (std::size_t j = 0; j < kept.size(); ++j)
    {
      const JointWhamLink& link = kept[j];
      if (!visits[link.window]) continue;
      exponent[j] = logVisits[link.window] + link.logWeight - logNormalizers[link.window];
      stateTop[link.state] = std::max(stateTop[link.state], exponent[j]);
    }
    for (const std::size_t s : active) stateSum[s] = 0.0;
    for (std::size_t j = 0; j < kept.size(); ++j)
    {
      const JointWhamLink& link = kept[j];
      if (!visits[link.window]) continue;
      stateSum[link.state] += std::exp(exponent[j] - stateTop[link.state]);
    }
    double highest = absent;
    for (const std::size_t s : active)
    {
      if (!(stateSum[s] > 0.0) || !isFiniteValue(stateSum[s]) || !isFiniteValue(stateTop[s]))
        throw std::runtime_error("Invalid WHAM normalization");
      logProbability[s] = logCounts[s] - stateTop[s] - std::log(stateSum[s]);
      highest = std::max(highest, logProbability[s]);
    }
    if (active.empty()) throw std::runtime_error("Invalid WHAM normalization");
    double total = 0.0;
    for (const std::size_t s : active) total += std::exp(logProbability[s] - highest);
    const double logTotal = highest + std::log(total);
    if (!(total > 0.0) || !isFiniteValue(logTotal)) throw std::runtime_error("Invalid WHAM normalization");
    for (const std::size_t s : active) logProbability[s] -= logTotal;

    // ln Z_i = ln sum_s p(s) w_i(s)
    std::ranges::fill(windowTop, absent);
    for (std::size_t j = 0; j < kept.size(); ++j)
    {
      const JointWhamLink& link = kept[j];
      exponent[j] = logProbability[link.state] + link.logWeight;
      windowTop[link.window] = std::max(windowTop[link.window], exponent[j]);
    }
    std::ranges::fill(windowSum, 0.0);
    for (std::size_t j = 0; j < kept.size(); ++j)
      windowSum[kept[j].window] += std::exp(exponent[j] - windowTop[kept[j].window]);
    double change = 0.0;
    for (std::size_t i = 0; i < numberOfWindows; ++i)
    {
      if (!(windowSum[i] > 0.0) || !isFiniteValue(windowSum[i]) || !isFiniteValue(windowTop[i]))
        throw std::runtime_error("Invalid window normalization");
      next[i] = windowTop[i] + std::log(windowSum[i]);
      change = std::max(change, std::abs(next[i] - logNormalizers[i]));
    }
    logNormalizers.swap(next);
    solution.iterations = step;
    solution.maxLogChange = change;
    // (the first step takes the normalizers from the chain to those of the estimate, whatever the chain was)
    if (change > tolerance) continue;
    solution.converged = true;
    break;
  }
  return solution;
}

// Keep the optional process coordinator separate from the scalar ParallelTMMC driver.
#include "joint_tmmc_workers.inc"

ParallelTMMC::ParallelTMMC(InputReader& reader)
    : random(reader.randomSeed),
      numberOfProductionCycles(reader.numberOfProductionCycles),
      numberOfPreInitializationCycles(reader.numberOfPreInitializationCycles),
      numberOfInitializationCycles(reader.numberOfInitializationCycles),
      numberOfEquilibrationCycles(reader.numberOfEquilibrationCycles),
      automaticEquilibration(reader.automaticEquilibration),
      wangLandauTarget(reader.tmmcWangLandauTarget),
      automaticWindows(reader.tmmcAutomaticWindows),
      automaticProduction(reader.tmmcAutomaticProduction),
      minimumWalkersPerWindow(reader.tmmcMinimumWalkersPerWindow),
      swapEvery(reader.tmmcSwapEvery),
      targetRelativeLoadingError(reader.tmmcTargetRelativeLoadingError),
      targetRelativeBETAreaError(reader.tmmcTargetRelativeBETAreaError),
      optimizeLambda(reader.tmmcOptimizeLambda),
      adaptiveWalkers(reader.tmmcAdaptiveWalkers),
      sharedBias(reader.tmmcSharedBias),
      hybridTM(reader.tmmcHybridTM),
      vaporRoot(reader.tmmcVaporRoot),
      combinePathways(reader.tmmcCombinePathways),
      localFugacity(reader.tmmcLocalFugacity),
      localFugacityRefinement(reader.tmmcLocalFugacityRefinement),
      traceFractionalMolecule(reader.tmmcTraceFractionalMolecule),
      fractionalIdentityExchangeFraction(reader.tmmcFractionalIdentityExchangeFraction),
      // Preserve the implicit one-thread-per-walker layout for numeric windows.
      numberOfThreads(reader.tmmcExplicitThreadCount || reader.tmmcAutomaticWindows ? reader.numberOfThreads : 0uz),
      refinementTolerances(reader.tmmcRefinementTolerances),
      printEvery(std::max(1uz, reader.printEvery)),
      optimizeMCMovesEvery(std::max(1uz, reader.optimizeMCMovesEvery)),
      rescaleWangLandauEvery(std::max(1uz, reader.rescaleWangLandauEvery)),
      writeBinaryRestartEvery(reader.writeBinaryRestartEvery),
      numberOfBlocks(reader.numberOfBlocks),
      betScoutMaximumCycles(reader.betScoutMaximumCycles),
      reweightingNumberOfPressures(reader.reweightingNumberOfPressures),
      computeBET(reader.computeBET),
      autoReweightingPressureRange(reader.autoReweightingPressureRange),
      autoMacroStateMaximum(reader.autoMacroStateMaximum),
      temperatures(reader.parallelTemperingTemperatures),
      numberOfWindows(reader.tmmcNumberOfWindows)
{
  if (reader.jointTMMCWalkers) throw std::invalid_argument("Joint ParallelTMMC requires ParallelTMMC::runJoint");
  // a single 'ExternalTemperature' gives a one-temperature run
  if (temperatures.empty())
  {
    temperatures.push_back(reader.systems.front().temperature);
  }
  numberOfTemperatures = temperatures.size();
  numberOfWalkers = numberOfTemperatures * walkersPerTemperature();

  referencePressure = reader.systems.front().input_pressure;

  System templateSystem = std::move(reader.systems.front());
  reader.systems.clear();

  // On a binary restart the restart file carries everything built below: the scouted pressure plan and
  // filling ceiling, the macrostate range, the window partition and the walkers themselves. The Henry and
  // occupancy scouts are minutes of GCMC whose only product the restart file would then overwrite, and a
  // range placed by the scout is not there to validate before the file is read.
  if (reader.restartFromBinary)
  {
    systems.push_back(std::move(templateSystem));
    return;
  }

  if (autoReweightingPressureRange || autoMacroStateMaximum)
  {
    // The saturation scout only covers its own temperature and pressures up to P0.
    bool useTMMCTail = false;
    if (autoMacroStateMaximum && numberOfTemperatures == 1uz)
    {
      const auto& probe = templateSystem.components[templateSystem.tmmcComponent()];
      useTMMCTail = autoReweightingPressureRange ||
                    (reader.reweightingPressureRange &&
                     reader.reweightingPressureRange->second <= probe.saturationPressure.value_or(0.0));
    }
    const NitrogenBETAutoSetupResult betSetup = applyNitrogenBETAutoSetup(
        templateSystem, temperatures.front(), random.seed, reader.numberOfThreads, betScoutMaximumCycles,
        autoReweightingPressureRange, autoMacroStateMaximum, useTMMCTail, vaporRoot, optimizeLambda);
    nitrogenBETPressurePlan = std::move(betSetup.pressurePlan);
    nitrogenBETFillingCeiling = std::move(betSetup.fillingCeiling);
  }
  if (autoReweightingPressureRange && nitrogenBETPressurePlan.has_value())
  {
    reweightingPressureRange =
        std::make_pair(nitrogenBETPressurePlan->lowestPressure, nitrogenBETPressurePlan->highestPressure);
    if (!reader.reweightingNumberOfPressuresSpecified)
    {
      reweightingNumberOfPressures = nitrogenBETPressurePlan->tmmcReweightingNumberOfPressures;
    }
  }
  else if (!autoReweightingPressureRange)
  {
    reweightingPressureRange =
        reader.reweightingPressureRange.value_or(std::make_pair(0.01 * referencePressure, 100.0 * referencePressure));
  }
  if (templateSystem.tmmc.maxMacrostate <= templateSystem.tmmc.minMacrostate)
  {
    throw std::runtime_error(
        "[ParallelTMMC]: the template system needs a macrostate range with minimum < maximum\n");
  }
  const std::size_t macrostateSpan = templateSystem.tmmc.maxMacrostate - templateSystem.tmmc.minMacrostate;
  if (numberOfWindows > macrostateSpan)
  {
    numberOfWindows = std::max(1uz, macrostateSpan);
  }
  numberOfWalkers = numberOfTemperatures * walkersPerTemperature();

  initializeWalkers(std::move(templateSystem));
  numberOfStepsPerCycle = std::max(1uz, maxMacrostate);
  if (reader.tmmcAdaptiveCeiling && computeBET && automaticEquilibration && automaticWindows &&
      numberOfTemperatures == 1uz && nitrogenBETFillingCeiling && nitrogenBETPressurePlan &&
      numberOfWalkers >= 2uz && minMacrostate == 0uz &&
      (systems.front().tmmc.lambdaChain() ||
       systems.front().components[systems.front().tmmcComponent()].mc_moves_probabilities.getProbability(
           Move::Types::SwapCBMC) > 0.0 ||
       systems.front().components[systems.front().tmmcComponent()].mc_moves_probabilities.getProbability(
           Move::Types::SwapMultiTrialCBMC) > 0.0))
    prepareCeiling(systems.front());
  if (reader.tmmcAutomaticWalkers) scaleWalkerCount();
}

ParallelTMMC::ParallelTMMC(System templateSystem, std::vector<double> temperatures_, ParallelTMMCParameters parameters)
    : random(parameters.randomSeed),
      numberOfProductionCycles(parameters.numberOfProductionCycles),
      numberOfPreInitializationCycles(parameters.numberOfPreInitializationCycles),
      numberOfInitializationCycles(parameters.numberOfInitializationCycles),
      numberOfEquilibrationCycles(parameters.numberOfEquilibrationCycles),
      automaticEquilibration(parameters.automaticEquilibration),
      wangLandauTarget(parameters.wangLandauTarget),
      requiredWindowCrossings(parameters.requiredWindowCrossings),
      windowTestCycles(std::max(1uz, parameters.windowTestCycles)),
      automaticWindows(parameters.automaticWindows),
      automaticProduction(parameters.automaticProduction),
      minimumWalkersPerWindow(parameters.minimumWalkersPerWindow),
      swapEvery(parameters.swapEvery),
      targetRelativeLoadingError(parameters.targetRelativeLoadingError),
      targetRelativeBETAreaError(parameters.targetRelativeBETAreaError),
      optimizeLambda(parameters.optimizeLambda),
      adaptiveWalkers(parameters.adaptiveWalkers),
      sharedBias(parameters.sharedBias.value_or(false)),
      hybridTM(resolveHybridTM(parameters.automaticWindows, parameters.automaticEquilibration, parameters.sharedBias,
                               parameters.hybridTM)),
      vaporRoot(parameters.vaporRoot),
      combinePathways(parameters.combinePathways),
      localFugacity(parameters.localFugacity),
      localFugacityRefinement(parameters.localFugacityRefinement),
      traceFractionalMolecule(parameters.traceFractionalMolecule),
      fractionalIdentityExchangeFraction(parameters.fractionalIdentityExchangeFraction),
      numberOfThreads(parameters.numberOfThreads),
      refinementTolerances(parameters.refinementTolerances),
      printEvery(std::max(1uz, parameters.printEvery)),
      optimizeMCMovesEvery(std::max(1uz, parameters.optimizeMCMovesEvery)),
      rescaleWangLandauEvery(std::max(1uz, parameters.rescaleWangLandauEvery)),
      writeBinaryRestartEvery(parameters.writeBinaryRestartEvery),
      numberOfBlocks(parameters.numberOfBlocks),
      betScoutMaximumCycles(parameters.betScoutMaximumCycles),
      reweightingPressureRange(parameters.reweightingPressureRange),
      reweightingNumberOfPressures(parameters.reweightingNumberOfPressures),
      computeBET(parameters.computeBET),
      temperatures(std::move(temperatures_)),
      numberOfWindows(std::max(1uz, parameters.numberOfWindows))
{
  if (temperatures.empty())
  {
    temperatures.push_back(templateSystem.temperature);
  }
  numberOfTemperatures = temperatures.size();

  referencePressure = templateSystem.input_pressure;

  templateSystem.tmmc.doTMMC = true;
  templateSystem.tmmc.useBias = true;
  templateSystem.tmmc.useTMBias = true;
  templateSystem.tmmc.rejectOutOfBound = true;
  templateSystem.tmmc.useWangLandau = true;
  templateSystem.tmmc.updateTMEvery = std::max(1uz, parameters.tmmcUpdateEvery);

  if (templateSystem.tmmc.maxMacrostate <= templateSystem.tmmc.minMacrostate)
  {
    throw std::runtime_error(
        "[ParallelTMMC]: the template system needs a macrostate range with minimum < maximum\n");
  }
  const std::size_t macrostateSpan = templateSystem.tmmc.maxMacrostate - templateSystem.tmmc.minMacrostate;
  if (numberOfWindows > macrostateSpan)
  {
    numberOfWindows = std::max(1uz, macrostateSpan);
  }
  numberOfWalkers = numberOfTemperatures * walkersPerTemperature();

  initializeWalkers(std::move(templateSystem));
  numberOfStepsPerCycle = std::max(1uz, maxMacrostate);
}

// The scouts may tighten the ceiling. Expand the initial thread-sized pool
// only afterwards, before packing, statistics or output streams exist.
void ParallelTMMC::scaleWalkerCount()
{
  const auto span = maxMacrostate - minMacrostate;
  const auto bins = systems.front().tmmc.lambdaBinCount();
  // sqrt-spaced boundaries give dense windows about half the mean width.
  // Reserve two overlap increments and leave headroom for dense
  // fractional windows that may later absorb a ceiling extension.
  const auto target = hybridTM && adaptiveWalkers ? 50uz : 60uz;
  const auto width = bins == 1uz ? 16uz : std::max(3uz, target / bins) - 2uz;
  const auto desired = 1uz + (span - 1uz) / (2uz * width);
  const auto budget = 64uz / numberOfTemperatures / minimumWalkersPerWindow;
  const auto limit = adaptiveCeiling ? ceilingFloor : span;
  const auto available = sharedBias ? (limit > 2uz ? limit - 2uz : 1uz) : limit;
  const auto count = std::max(numberOfWindows, std::min({desired, budget, available}));
  outputJson["initialization"]["automaticWalkerSizing"] = {
      {"span", span}, {"lambdaBins", bins}, {"targetDenseWidth", width + 2uz},
      {"initialWindows", numberOfWindows}, {"windowsPerTemperature", count}};
  if (count == numberOfWindows) return;

  const auto oldSlots = walkersPerTemperature();
  numberOfWindows = count;
  numberOfWalkers = numberOfTemperatures * walkersPerTemperature();
  setInitialWindowBoundaries();
  // Reuse each temperature's prepared systems, including its EOS and ideal-gas references.
  std::vector<System> expanded;
  expanded.reserve(numberOfWalkers);
  randoms.clear();
  randoms.reserve(numberOfWalkers);
  for (std::size_t t = 0; t < numberOfTemperatures; ++t)
  {
    for (std::size_t slot = 0; slot < walkersPerTemperature(); ++slot)
    {
      if (slot < oldSlots) expanded.push_back(std::move(systems[t * oldSlots + slot]));
      else expanded.push_back(expanded[walkerIndex(t, 0uz)]);
      const auto range = initialWindow(*this, slot);
      pinWalkerWindow(expanded.back(), temperatures[t], slot, range.lo, range.hi);
      randoms.emplace_back(walkerSeed(random.seed, walkerIndex(t, slot)));
    }
  }
  systems = std::move(expanded);
  blockCollectionMatrices.resize(numberOfWalkers);
  stepsPerWalker.assign(numberOfWalkers, 0uz);
}

void ParallelTMMC::setInitialWindowBoundaries()
{
  windowBoundaries.resize(numberOfWindows + 1uz);
  for (std::size_t windowIndex = 0; windowIndex <= numberOfWindows; ++windowIndex)
  {
    const std::size_t span = maxMacrostate - minMacrostate;
    if (automaticWindows && windowIndex != 0uz && windowIndex < numberOfWindows)
    {
      // Leave at least one link for every remaining window.
      const double fraction = static_cast<double>(windowIndex) / static_cast<double>(numberOfWindows);
      const auto offset = static_cast<std::size_t>(std::sqrt(fraction) * static_cast<double>(span));
      const auto pad = sharedBias ? 1uz : 0uz;
      windowBoundaries[windowIndex] =
          std::clamp(minMacrostate + offset, windowBoundaries[windowIndex - 1uz] + 1uz + (windowIndex == 1uz ? pad : 0uz),
                     maxMacrostate - (numberOfWindows - windowIndex) - pad);
    }
    else
      windowBoundaries[windowIndex] = minMacrostate + (windowIndex * span) / numberOfWindows;
  }
}

void ParallelTMMC::initializeWalkers(System templateSystem)
{
  refinementTolerances.validate();
  // The macrostate is the count of one adsorbate (System::tmmcComponent); a second swappable component would
  // change the composition along the walk without the matrix seeing it.
  if (templateSystem.components.empty())
  {
    throw std::runtime_error("[ParallelTMMC]: the template system needs an adsorbate component\n");
  }
  // The walkers run at the fugacity of their temperature from the pressure and the equation of state; a
  // chemical potential given on a component would be overwritten by it without a word (the input reader
  // refuses the keyword for this driver).
  for (const Component& component : templateSystem.components)
  {
    if (component.chemicalPotential.has_value())
    {
      throw std::runtime_error(std::format(
          "[ParallelTMMC]: component '{}' has a chemical potential; the driver takes the fugacity of every "
          "temperature from the pressure, give the pressure instead\n",
          component.name));
    }
  }
  if (std::ranges::count_if(templateSystem.components, [](const Component& c) { return c.swappable; }) > 1)
  {
    throw std::runtime_error(
        "[ParallelTMMC]: the macrostate is the molecule count of a single adsorbate; more than one swappable "
        "component was given\n");
  }
  // ln Pi(N) is the distribution at one volume: the insertion acceptances, the densities and the saturation
  // pressure take the volume of the first walker as that of all. A volume move makes it a sampled variable that
  // the macrostate does not carry. The input reader refuses the move next to a framework only, so a bulk box (the
  // vapor-liquid case) passed (ReweightedHistogram refuses the same).
  for (const auto& [move, name] : {std::pair{Move::Types::VolumeChange, "VolumeMoveProbability"},
                                   std::pair{Move::Types::AnisotropicVolumeChange, "AnisotropicVolumeMoveProbability"}})
  {
    if (templateSystem.mc_moves_probabilities.getProbability(move) > 0.0)
    {
      throw std::runtime_error(std::format(
          "[ParallelTMMC]: '{}' is not supported: the macrostate distribution is that of the grand-canonical "
          "ensemble at fixed volume\n",
          name));
    }
  }
  // The numbers of the run, for the input reader and the programmatic constructor alike. The walkers insert at
  // the fugacity of the reference pressure: at zero ('ExternalPressure' left out) no insertion is accepted, a
  // deletion divides by it, and the analysis takes its logarithm. The block count sizes the block snapshots.
  auto requirePositive = [](double value, std::string_view what)
  {
    if (!(value > 0.0) || !(value < 1e300))
    {
      throw std::runtime_error(std::format("[ParallelTMMC]: {} must be positive and finite (got {})\n", what, value));
    }
  };
  requirePositive(referencePressure, "the reference pressure ('ExternalPressure')");
  for (const double temperature : temperatures) requirePositive(temperature, "every temperature");
  if (numberOfBlocks == 0uz)
  {
    throw std::runtime_error("[ParallelTMMC]: 'NumberOfBlocks' must be at least 1\n");
  }
  if (!autoReweightingPressureRange || nitrogenBETPressurePlan.has_value())
  {
    requirePositive(reweightingPressureRange.first, "the lower bound of the reweighting pressure range");
    requirePositive(reweightingPressureRange.second, "the upper bound of the reweighting pressure range");
    if (!(reweightingPressureRange.first < reweightingPressureRange.second))
    {
      throw std::runtime_error(std::format(
          "[ParallelTMMC]: the reweighting pressure range must be [min, max] with min < max (got [{}, {}])\n",
          reweightingPressureRange.first, reweightingPressureRange.second));
    }
  }
  // (An ideal-gas Rosenbluth weight belongs to one temperature: the walkers of a ladder get the one of their own
  // temperature, see 'Preparation::prepareIdealGasReferences' below, which refuses one number for a flexible molecule.)
  {
    const Component& component = templateSystem.components[templateSystem.tmmcComponent()];
    const bool usesCFCMCSwap =
        component.mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) > 0.0;
    const std::size_t componentLambdaBins = component.lambdaGC.numberOfSamplePoints;
    if (localFugacityRefinement && !hybridTM)
      throw std::runtime_error("ParallelTMMC: TMMCLocalFugacityRefinement requires HybridTM");
    if (combinePathways || localFugacity || localFugacityRefinement)
    {
      const auto& moves = component.mc_moves_probabilities;
      const bool cbmc = moves.getProbability(Move::Types::SwapCBMC) > 0.0;
      const bool multi = moves.getProbability(Move::Types::SwapMultiTrialCBMC) > 0.0;
      if (combinePathways && (!usesCFCMCSwap || !cbmc || multi || componentLambdaBins <= 1uz ||
                              templateSystem.tmmc.joint || moves.getProbability(Move::Types::Swap) > 0.0))
        throw std::runtime_error("ParallelTMMC: TMMCCombinePathways requires a lambda chain and single-trial SwapCBMC");
      if (templateSystem.tmmc.joint || moves.getProbability(Move::Types::Swap) > 0.0 ||
          (usesCFCMCSwap ? (componentLambdaBins <= 1uz || multi)
                         : (!(cbmc || multi) || templateSystem.tmmc.lambdaChain())))
        throw std::runtime_error(
            "ParallelTMMC: local references require integer CBMC or a lambda chain with optional single-trial CBMC");
    }
    if (usesCFCMCSwap && componentLambdaBins > 1uz)
    {
      if (templateSystem.tmmc.numberOfLambdaBins != 1uz &&
          templateSystem.tmmc.numberOfLambdaBins != componentLambdaBins)
      {
        throw std::runtime_error(std::format(
            "[ParallelTMMC]: transition-matrix lambda bins ({}) do not match the CFCMC component lambda bins ({})\n",
            templateSystem.tmmc.numberOfLambdaBins, componentLambdaBins));
      }
      templateSystem.tmmc.numberOfLambdaBins = componentLambdaBins;
    }
  }

  numberOfWalkers = numberOfTemperatures * walkersPerTemperature();

  if (minimumWalkersPerWindow == 0uz ||
      minimumWalkersPerWindow > systems.max_size() / numberOfTemperatures / numberOfWindows)
    throw std::runtime_error("[ParallelTMMC]: invalid TMMCMinimumWalkersPerWindow");
  if (hybridTM) sharedBias = true;
  if (sharedBias)
  {
    if (!automaticWindows || !automaticEquilibration)
      throw std::runtime_error("[ParallelTMMC]: TMMCSharedBias requires automatic windows and equilibration");
    // Reserve one final slot per primary, with two shared links between neighbours.
    const auto span = templateSystem.tmmc.maxMacrostate - templateSystem.tmmc.minMacrostate;
    numberOfWindows = std::min(walkersPerTemperature(), span > 2uz ? span - 2uz : 1uz);
    minimumWalkersPerWindow = 1uz;
    numberOfWalkers = numberOfTemperatures * numberOfWindows;
  }
  if (!targetRelativeLoadingError && !targetRelativeBETAreaError) targetRelativeLoadingError = 0.01;
  if (targetRelativeBETAreaError)
  {
    if (!automaticProduction || !computeBET || !templateSystem.framework ||
        numberOfProductionCycles / numberOfBlocks < 2uz || (!targetRelativeLoadingError && numberOfTemperatures > 1uz))
      throw std::runtime_error(
          "[ParallelTMMC]: BET stopping requires automatic production, ComputeBET, a framework, "
          "two cycles per block and a loading target for multiple temperatures");
    requireBETProbeProperties(templateSystem.components.at(templateSystem.tmmcComponent()));
  }
  if (automaticProduction &&
      (numberOfBlocks < 3uz || reweightingNumberOfPressures == 0uz || numberOfProductionCycles < numberOfBlocks ||
       !validProductionTargets(targetRelativeLoadingError, targetRelativeBETAreaError)))
    throw std::runtime_error(
        "[ParallelTMMC]: automatic production requires a pressure grid, at least three blocks, a cycle per block and a "
        "relative error between zero and one");
  if (templateSystem.tmmc.lambdaChain())
  {
    const auto& component = templateSystem.components[templateSystem.tmmcComponent()];
    if (component.mc_moves_probabilities.getProbability(Move::Types::SwapCBMC) > 0.0)
      templateSystem.tmmc.directCBMC.resize(1uz);  // initialize() sizes it to each window.
    if (optimizeLambda)
    {
      initializeVDWProbeGrid(templateSystem);
      // Reserve a short final soft-core interval on the six-bin neutral
      // chain. Keep the four earlier intervals evenly spaced in VDW coupling.
      auto& grid = templateSystem.tmmc.lambdaGrid;
      if (grid.size() == 6uz && vdwOnlyProbe(templateSystem))
        for (std::size_t k = 1; k < 5uz; ++k)
          grid[k] = lambdaForVDW(0.90 * static_cast<double>(k) / 4.0);
      // A template can come with its fractional molecule part of the way in (a system that was sampled before it
      // was handed over). Its atoms then carry the coupling of that bin on the uniform grid, and the bin now stands
      // for another coupling: the walkers sampled the bin, and measured their first hops out of it, at a coupling
      // that is not on their grid. The molecule goes to the coupling of its bin, as wherever else a grid is set.
      const auto tracked = templateSystem.tmmcComponent();
      if (!grid.empty() && component.hasFractionalMolecule && templateSystem.usesGCLambda(tracked) &&
          templateSystem.gcFractionalMoleculeIsActive(tracked))
      {
        const auto molecule = templateSystem.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, tracked);
        for (auto& atom : templateSystem.spanOfMolecule(tracked, molecule))
          atom.setScaling(grid.at(component.lambdaGC.currentBin));
        templateSystem.computeTailCorrectionCounts();
        templateSystem.invalidateCellList();
      }
    }
  }

  // the macrostate windows: windowBoundaries is a partition of [min, max]; each walker is then
  // expanded so neighboring windows can independently measure several of the same increments.
  minMacrostate = templateSystem.tmmc.minMacrostate;
  maxMacrostate = templateSystem.tmmc.maxMacrostate;
  setInitialWindowBoundaries();

  // Each (temperature, window, replica) has its own system.
  if (numberOfWalkers > 1) templateSystem.fixedFrameworkStoredEik.freezeFramework();
  systems.reserve(numberOfWalkers);
  for (std::size_t walkerId = 0; walkerId + 1 < numberOfWalkers; ++walkerId)
  {
    systems.push_back(templateSystem);
  }
  systems.push_back(std::move(templateSystem));

  // walker (t, w) is pinned at temperature T_t and macrostate window w, with its own
  // random-number stream and its own transition-matrix statistics file
  randoms.reserve(numberOfWalkers);
  for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
  {
    for (std::size_t windowIndex = 0; windowIndex < walkersPerTemperature(); ++windowIndex)
    {
      const std::size_t walkerId = walkerIndex(temperatureIndex, windowIndex);
      System& system = systems[walkerId];
      const double T = temperatures[temperatureIndex];

      system.temperature = T;
      system.beta = 1.0 / (Units::KB * T);

      if (system.forceField.temperature != T)
      {
        system.forceField.temperature = T;
        system.forceField.preComputeDerivedParameters();
        system.forceField.preComputePotentialShift();
        system.forceField.preComputeTailCorrection();
      }

      // convert the reference pressure to the per-temperature reference fugacity: the fugacity
      // coefficient is recomputed with the Peng-Robinson equation of state at (T_t, P_ref)
      // (an explicitly given 'FugacityCoefficient' would only be valid at one temperature)
      for (Component& component : system.components)
      {
        // A given coefficient is kept on a single temperature, where it is unambiguous, and for a
        // component without critical constants, which has no Peng-Robinson of its own to replace it.
        // A coefficient that was not given is always taken anew. Every component without critical
        // constants used to keep its value here, also one the equation of state had computed when
        // the system was made. That was not wrong in this driver: the counted adsorbate is the only
        // swappable component (see initializeWalkers), so without critical constants the fluid of
        // the equation of state is an ideal gas and the coefficient is one at every state point,
        // kept or computed. The test is on what was given all the same, as in the tempering
        // drivers, where a mixture makes such a coefficient follow the state point.
        if (component.fugacityCoefficientGiven &&
            (numberOfTemperatures == 1uz ||
             !EquationOfState::hasCriticalConstants(component.criticalTemperature, component.criticalPressure)))
        {
          continue;
        }
        component.fugacityCoefficient = std::nullopt;
      }
      system.equationOfState =
          EquationOfState(EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals, T,
                          referencePressure, system.simulationBox, system.heliumVoidFraction, system.components, vaporRoot);
      // and the species partition functions follow the temperature, as in the (hyper) parallel-tempering drivers
      for (Component& component : system.components) component.updateLnPartitionFunction(T);

      // the conformations of the isolated molecules are Boltzmann samples at the system temperature
      Preparation::prepareConformations(system);

      // Confine the walker to its overlapping window.
      const WindowRange range = initialWindow(*this, windowIndex);
      system.tmmc.minMacrostate = range.lo;
      system.tmmc.maxMacrostate = range.hi;
      system.tmmc.rezeroAfterInitialization = false;
      system.tmmc.statisticsFileName = std::format("tmmc/tmmc_statistics_{}_w{}.parallel_tmmc.txt", T, windowIndex);
      system.tmmc.initialize();

      randoms.emplace_back(walkerSeed(random.seed, walkerId));
    }
  }

  // the ideal-gas Rosenbluth weight of a flexible molecule at the temperature of each walker: the entry of the
  // list that was given for the ladder, or the computed one
  Preparation::prepareIdealGasReferences(systems, temperatures);

  blockCollectionMatrices.resize(numberOfWalkers);
  stepsPerWalker.assign(numberOfWalkers, 0uz);
}

void ParallelTMMC::run()
{
  Interactions::ElectrostaticScratchScope scratchScope;
  setup();
  runStage(SimulationStage::PreInitialization, numberOfPreInitializationCycles);
  runStage(SimulationStage::Initialization, numberOfInitializationCycles);
  // A production that finds the range too low extends it and goes back to equilibration (see 'returnToEquilibration').
  do
  {
    runStage(SimulationStage::Equilibration, numberOfEquilibrationCycles);
    runStage(SimulationStage::Production, numberOfProductionCycles);
  } while (simulationStage == SimulationStage::Equilibration);
  output();
}

static bool lateEquilibration(std::size_t cycle, std::size_t limit)
{
  return cycle > limit / 10uz * 7uz + limit % 10uz * 7uz / 10uz;
}

static bool denseFractionalWindow(const TransitionMatrix& m, std::size_t ceiling)
{
  return m.lambdaChain() && m.minMacrostate >= ceiling - ceiling / 5uz;
}

// Whether the bounds of a window were moved because a window of its group could not be crossed in time. The history of
// the moves is part of a restart file.
static bool movedAfterTimeout(const ParallelTMMC& driver, std::size_t id)
{
  const nlohmann::json::json_pointer path("/output/tmmc/windowRebalances");
  const nlohmann::json& json = driver.outputJson;
  if (!json.contains(path)) return false;
  return std::ranges::any_of(json.at(path),
                             [id](const nlohmann::json& event)
                             {
                               const auto right = event.at("rightWalker").get<std::size_t>();
                               return (right == id || right == id + 1uz) &&
                                      event.value("reason", "") == "crossingTimeout";
                             });
}

static std::size_t hybridTravelBudget(const ParallelTMMC& driver, std::size_t id)
{
  const auto& m = driver.systems[id].tmmc;
  const auto& test = driver.windowTravelTests[id];
  const auto base = driver.windowTestCycles;
  const auto ceiling = driver.maxMacrostate;
  const auto links = std::max(1uz, m.numberOfChainStates() - 1uz);
  const auto retry = denseFractionalWindow(m, ceiling) ? 2uz : 1uz;
  auto initial = m.lambdaChain()
                     ? std::min(6uz, std::clamp(1uz + (links - 1uz) / 32uz, 2uz, 4uz) +
                                         retry * std::min(test.failedTests, 2uz))
                     // (in a dense window eight walkers together take about two units for a crossing)
                     : (test.failedTests ? 4uz : 1uz);
  // Crossings are known to be slow in a window that was moved after a timeout. A short first test would mostly fail,
  // and send the window back to exploration.
  if (!test.failedTests && initial < 4uz && movedAfterTimeout(driver, id)) initial = 4uz;
  // A slow but consistent frozen chain can earn a longer initial
  // deadline at the barrier. Credit subsequent crossings up to 12 units.
  if (denseFractionalWindow(m, ceiling) && base && test.testCycles / base >= 8uz) initial = 8uz;
  const auto units = std::min(12uz, initial + 2uz * std::min(test.crossings, 3uz));
  constexpr auto limit = std::numeric_limits<std::size_t>::max();
  return base > limit / units ? limit : base * units;
}

void WindowTravelTest::visit(std::size_t N, std::size_t lowest, std::size_t highest, std::size_t lambdaBin)
{
  if (passed || !biasHeld || lambdaBin != 0uz || (N != lowest && N != highest)) return;
  const End end = (N == lowest) ? End::Lower : End::Upper;
  if (lastEnd != End::None && lastEnd != end) ++crossings;
  lastEnd = end;
}

void WindowTravelTest::endCycle(bool targetReached, std::size_t requiredCrossings, std::size_t firstTestCycles)
{
  if (passed) return;
  ++cycles;
  if (biasHeld)
  {
    if (travelled(requiredCrossings))
    {
      // the bias stays held: another one would not have been tested
      passed = true;
    }
    else if (cycles >= testCycles)
    {
      ++failedTests;
      failedSamples += heldSamples;
      failedCrossings += crossings;
      resetStability();
      biasHeld = false;
      cycles = 0uz;
    }
    return;
  }
  if (targetReached) startTest(firstTestCycles);
}

void WindowTravelTest::step(std::size_t from, std::size_t to, std::size_t links)
{
  if (passed || !biasHeld || from == to || std::max(from, to) > links) return;
  coverageTrials.resize(2uz * links);
  const auto direction = to > from ? 0uz : 1uz;
  for (auto j = std::min(from, to); j < std::max(from, to); ++j) ++coverageTrials[2uz * j + direction];
}

bool WindowTravelTest::connected(std::size_t links, std::size_t minimum) const
{
  return biasHeld && links && coverageTrials.size() == 2uz * links &&
         std::ranges::all_of(coverageTrials, [&](double steps) { return steps >= static_cast<double>(minimum); });
}

bool WindowTravelTest::travelled(std::size_t requiredCrossings) const
{
  const auto own = crossings - std::min(helperCrossings, crossings);
  return crossings >= requiredCrossings &&
         (own >= requiredCrossings || helperWalkers + (own > 0uz ? 1uz : 0uz) >= 2uz);
}

void WindowTravelTest::startTest(std::size_t firstTestCycles)
{
  if (biasHeld || passed || (failedTests > 0uz && cycles < testCycles)) return;
  biasHeld = true;
  resetStability();
  batchTotals.clear();
  batchMembers.clear();
  batchCounts.clear();
  batchDuration = 0uz;
  batchDisagreed = false;
  pooledBias = false;
  travelWait = 0uz;
  heldSamples = 0uz;
  lastEnd = End::None;
  crossings = 0uz;
  testHelpers = helperCrossings = helperWalkers = 0uz;
  cycles = 0uz;
  testCycles = (testCycles == 0uz) ? firstTestCycles : 2uz * testCycles;
}

std::size_t ParallelTMMC::productionTop(std::size_t temperature) const
{
  return temperature < productionEnds.size() ? std::min(productionEnds[temperature], maxMacrostate) : maxMacrostate;
}

void ParallelTMMC::restoreProductionEnds()
{
  productionEnds.clear();
  const nlohmann::json::json_pointer path("/output/tmmc/productionEnd");
  if (!outputJson.contains(path)) return;
  const auto& ends = outputJson.at(path);
  for (std::size_t t = 0; t < ends.size() && t < numberOfTemperatures; ++t)
  {
    if (!ends[t].is_object() || !ends[t].contains("loading")) continue;
    productionEnds.resize(numberOfTemperatures, std::numeric_limits<std::size_t>::max());
    productionEnds[t] = ends[t].at("loading").get<std::size_t>();
  }
}

bool ParallelTMMC::passedWithPooledBias(std::size_t walkerId) const
{
  if (!sharedBias || walkerId >= windowTravelTests.size()) return false;
  const auto& test = windowTravelTests[walkerId];
  return test.pooledBias && test.biasHeld && test.passed;
}

namespace
{
// Before its last windows are released, a range is only shortened to an end that is less probable than half of this.
constexpr double maxBoundaryProbability = 1.0e-4;

// A change of the loading by less than this does not justify more sampling, unless a stricter precision was requested.
constexpr double negligibleLoadingChange = 0.01;

// The range of loadings is too small when extending it would change the mean loading by more than this fraction (see
// missingLoading): a hundredth of the precision that is asked of the loading itself, so that the cut stays far inside
// the error of the isotherm. The mean loading is all that the isotherm and the BET area use, so that this, and not the
// probability of the last loading, tells what a longer range is worth. At a probability of 0.4 % for its last loading
// the steep tail of argon in FAU misses 0.004 % of the loading, while every loading added there restarts the tests
// of the last windows and has its insertions accepted a few times in a million trials. Equilibration, production
// and the reports share the limit: a range that equilibration accepts must not keep production from finishing.
double missingLoadingLimit(const ParallelTMMC& driver)
{
  return 0.01 * std::min(negligibleLoadingChange, driver.targetRelativeLoadingError.value_or(1.0));
}

// The loading above the ceiling has a negligible probability. The last loading can be the most probable one then, and
// nothing is missing beyond it. See closeCeiling.
bool closedCeiling(const ParallelTMMC& driver)
{
  const nlohmann::json::json_pointer path("/output/tmmc/closedCeiling/maximum");
  return driver.adaptiveCeiling && driver.outputJson.contains(path) &&
         driver.outputJson.at(path) == driver.maxMacrostate;
}

bool unresolvedCeiling(const ParallelTMMC& driver)
{
  if (closedCeiling(driver) || !driver.adaptiveCeiling) return false;
  // A weak high-edge measurement cannot justify growth or certify a
  // safe ceiling. The wall walker keeps sampling even after passing.
  if (driver.unsafeCeilingChecks > 0uz) return true;
  // The last check of this range since its counts were last discarded. Its record is part of the output, which a
  // restart reads back.
  const nlohmann::json::json_pointer path("/output/tmmc/missingLoading");
  if (!driver.hybridTM || !driver.ceilingFinalized || driver.maxMacrostate >= driver.ceilingLimit ||
      driver.lastCeilingProbability < 0.0 || !driver.outputJson.contains(path))
    return false;
  const auto& last = driver.outputJson.at(path);
  return last.value("maximum", 0uz) == driver.maxMacrostate &&
         last.value("relativeChange", 0.0) > missingLoadingLimit(driver);
}

// Whether nothing has checked yet that the range is long enough, since it started or was last extended. The windows of
// a range that is much too short pass their tests as easily as those of any other range, and used to end the
// equilibration before the check: production then found the loading at the highest pressure some percents too low.
// What shortened a range was such a check, or two pools that agreed on the lower end.
bool uncheckedCeiling(const ParallelTMMC& driver)
{
  if (!driver.hybridTM || !driver.adaptiveCeiling || closedCeiling(driver) ||
      driver.maxMacrostate >= driver.ceilingLimit)
    return false;
  const nlohmann::json::json_pointer checked("/output/tmmc/missingLoading"), changes("/output/tmmc/ceilingUpdates");
  if (driver.outputJson.contains(checked) &&
      driver.outputJson.at(checked).value("maximum", 0uz) >= driver.maxMacrostate)
    return false;
  if (!driver.outputJson.contains(changes) || driver.outputJson.at(changes).empty()) return true;
  const auto& last = driver.outputJson.at(changes).back();
  return last.value("previous", 0uz) <= last.value("maximum", 0uz);
}
}  // namespace

bool ParallelTMMC::equilibrationHasConverged() const
{
  if (automaticEquilibration && !untravelledWalkers().empty()) return false;
  if (sharedBias && windowTravelTests.size() != systems.size()) return false;
  if (unresolvedCeiling(*this)) return false;
  // Freezing sets live steps to zero. Retain the actual step even if the
  // fixed-bias test was earned through the pooled chain.
  if (!equilibrationWangLandauSteps.empty()) return unconvergedWalkers().empty();
  for (std::size_t id = 0; id < systems.size(); ++id)
    if (systems[id].tmmc.wangLandauFactor > wangLandauTarget && !passedWithPooledBias(id)) return false;
  return true;
}

void ParallelTMMC::writeAutomaticEquilibration()
{
  // (the Wang-Landau step of every window is listed at the start of production)
  if (sharedBias)
  {
    if (equilibrationHasConverged())
      std::print(stream, "Automatic equilibration: every final window qualified and was crossed from end to end\n"
                         "    at least {} times with its bias fixed, after {} cycles\n",
                 requiredWindowCrossings, numberOfEquilibrationCycles);
    else
      std::print(stream, "WARNING: automatic equilibration reached its limit of {} cycles before every final window "
                         "qualified and passed its fixed-bias test\n", numberOfEquilibrationCycles);
  }
  else if (equilibrationHasConverged())
  {
    std::print(stream,
               "Automatic equilibration: every window reached the Wang-Landau target and was crossed from end to end\n"
               "    at least {} times with its bias fixed, after {} cycles\n",
               requiredWindowCrossings, numberOfEquilibrationCycles);
  }
  else
  {
    std::print(stream,
               "WARNING: automatic equilibration reached its limit of {} cycles before every window reached the\n"
               "    Wang-Landau target and was crossed from end to end {} times with its bias fixed\n",
               numberOfEquilibrationCycles, requiredWindowCrossings);
  }
  for (std::size_t walkerId = 0; walkerId < windowTravelTests.size(); ++walkerId)
  {
    const WindowTravelTest& test = windowTravelTests[walkerId];
    const TransitionMatrix& matrix = systems[walkerId].tmmc;
    std::print(stream, "    walker {:4d} (temperature {:10.4f} [K], window [{}, {}]): {}\n", walkerId,
               systems[walkerId].temperature, matrix.minMacrostate, matrix.maxMacrostate,
               test.testCycles == 0uz
                   ? std::string(sharedBias ? "not tested, final window or bias not ready"
                                            : "not tested, the Wang-Landau target was not reached")
                   : std::format("{}, {} crossings in the last test, {} failed tests", test.passed ? "passed" : "NOT PASSED",
                                 test.crossings, test.failedTests));
    auto& travel = outputJson["output"]["tmmc"]["windowTravel"][walkerId];
    travel = {{"passed", test.passed},
              {"crossings", test.crossings},
              {"required", requiredWindowCrossings},
              {"failedTests", test.failedTests},
              {"failedCrossingTests", walkerJsons[walkerId].value("failedCrossingTests", nlohmann::json::array())}};
    if (sharedBias)
    {
      travel["qualification"] = test.testCycles == 0uz ? "none" : (test.pooledBias ? "pooled" : "Wang-Landau");
      if (!hybridTM) travel["wangLandauStep"] = matrix.wangLandauFactor;
      if (hybridTM)
      {
        travel["phase"] = test.biasHeld ? "frozen" : (test.refining ? "refinement" : "exploration");
        travel["explorationAttempts"] = test.explorationAttempts;
        if (walkerJsons[walkerId].contains("exploration"))
          travel["exploration"] = walkerJsons[walkerId]["exploration"];
        travel["heldSamples"] = test.heldSamples;
        travel["testHelpers"] = test.testHelpers;
        travel["helperCrossings"] = test.helperCrossings;
        travel["helpersThatCrossed"] = test.helperWalkers;
        if (test.biasHeld) travel["testCycles"] = test.testCycles;
        if (walkerJsons[walkerId].contains("crossingTestExtensions"))
          travel["crossingTestExtensions"] = walkerJsons[walkerId]["crossingTestExtensions"];
        if (test.refining && walkerJsons[walkerId].contains("refinement"))
        {
          auto& report = travel["refinement"];
          report = walkerJsons[walkerId]["refinement"];
          if (!test.biasHeld && test.batchDuration)
            report["nextBatchEarliestCycle"] = test.batchCycle + test.batchDuration;
          if (!test.biasHeld && report.contains("lastCheck"))
          {
            const auto& check = report.at("lastCheck");
            std::print(stream, "        Last refinement check at cycle {}: {}\n",
                       check.at("cycle").get<std::size_t>(), check.at("result").get<std::string>());
          }
        }
      }
      travel["window"] = {matrix.minMacrostate, matrix.maxMacrostate};
    }
  }
  std::flush(stream);
}

std::vector<std::size_t> ParallelTMMC::unconvergedWalkers() const
{
  std::vector<std::size_t> walkers;
  for (std::size_t walkerId = 0; walkerId < equilibrationWangLandauSteps.size(); ++walkerId)
  {
    if (equilibrationWangLandauSteps[walkerId] > wangLandauTarget && !passedWithPooledBias(walkerId))
      walkers.push_back(walkerId);
  }
  return walkers;
}

std::vector<std::size_t> ParallelTMMC::untravelledWalkers() const
{
  std::vector<std::size_t> walkers;
  for (std::size_t walkerId = 0; walkerId < windowTravelTests.size(); ++walkerId)
  {
    if (!windowTravelTests[walkerId].passed) walkers.push_back(walkerId);
  }
  return walkers;
}

void ParallelTMMC::setup()
{
  System::requireWithoutMBX(systems, "ParallelTMMC");
  validateFractionalOptions();
  if (swapEvery != 0uz)
    if (const auto reason = MC_Moves::parallelTemperingUnsupportedReason(systems.front(), false, true))
      throw std::runtime_error(std::format("[ParallelTMMC]: cannot exchange windows: {}", *reason));
  numberOfStepsPerCycle = std::max(1uz, maxMacrostate);

  for (System& system : systems)
  {
    system.forceField.initializeAutomaticCutOff(system.simulationBox);
    system.forceField.initializeEwaldParameters(system.simulationBox);
    InputReader::validateElectrostatics(system, InputReader::SimulationType::ParallelTMMC);
    // (the input reader refuses these; systems built in code are held here, as in the Monte Carlo driver)
    if (const std::optional<std::string> reason = system.timeCorrelationUnsupportedReason(true))
    {
      throw std::runtime_error(std::format("[Parallel TMMC]: {}\n", *reason));
    }
  }

  std::filesystem::create_directories("output");
  std::filesystem::create_directories("tmmc");

  // on a binary-restart resume append to the existing output files (and skip re-printing the
  // headers) so each log continues where the interrupted run left off
  const bool resumedFromBinaryRestart = simulationStage != SimulationStage::Uninitialized;
  stream.open("output/output.parallel_tmmc.txt", resumedFromBinaryRestart ? std::ios::app : std::ios::out);
  outputJsonFileName = "output/output.parallel_tmmc.json";

  if (!resumedFromBinaryRestart)
  {
    std::print(stream, "{}", systems.front().writeOutputHeader());
    std::print(stream, "Random seed: {}\n\n", random.seed);
    std::print(stream, "{}\n", HardwareInfo::writeInfo());
    std::print(stream, "{}", Units::printStatus());
  }

  // Interpolation grids are computed once and shared (copied) between the walkers. A temperature-dependent pair
  // potential (Feynman-Hibbs) makes the framework grids a function of the temperature: each temperature of the
  // ladder then builds its own, shared by the macrostate windows at that temperature (a grid of T_0 copied to a
  // walker at T_t sampled the host-guest energies of T_0 and failed the drift check at the end).
  // The grids of the energy-biased insertion go with them. The two kinds of interpolation grid were copied here
  // by hand, and the maps of the energy bias, which the first walker builds with its framework grids, were not:
  // every other walker proposed its insertions uniformly, without a word, where 'UseEnergyBias' was asked for.
  // A map holds Boltzmann weights, so the first walker of a temperature takes that of the first temperature only
  // at the same temperature and builds its own otherwise, and the windows of a temperature share the map of their
  // first walker (System::shareOrCreateInterpolationGrids, which also decides whether the framework grids can be
  // shared).
  // (with gradients when a gradient-based move is on: the default polynomial scheme has none, and the hybrid
  // and smart Monte Carlo moves ran without the forces of the framework)
  for (System& system : systems) system.upgradeInterpolationSchemeForGradientMoves();
  systems.front().createExternalFieldInterpolationGrid(stream, 0);
  systems.front().createFrameworkInterpolationGrids(stream);
  for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
  {
    const std::size_t firstWalker = walkerIndex(temperatureIndex, 0uz);
    if (firstWalker != 0uz) systems[firstWalker].shareOrCreateInterpolationGrids(systems.front(), stream);
    for (std::size_t windowIndex = 1; windowIndex < walkersPerTemperature(); ++windowIndex)
    {
      const std::size_t walkerId = walkerIndex(temperatureIndex, windowIndex);
      if (walkerId == 0uz || walkerId == firstWalker) continue;
      systems[walkerId].shareOrCreateInterpolationGrids(systems[firstWalker], stream);
    }
  }

  // Checkpoints omit grids and device selection. A helper uses its target's
  // temperature and force field, including temperature-dependent grids.
  // (And the maps of the energy bias of its target, which a helper read from a checkpoint was left without.)
  for (auto* group : {&helpers, &equilibrationHelpers})
    for (auto& helper : *group)
    {
      const auto& source = systems[helper.target];
      // (the settings of the energy bias are those of the target too: the input of a continued run may have
      // changed them, and it is given to the walkers only)
      helper.system.energyBiasSettings = source.energyBiasSettings;
      helper.system.energyBiasInputSpecified = source.energyBiasInputSpecified;
      helper.system.componentEnergyBiasEnabled = source.componentEnergyBiasEnabled;
      helper.system.shareOrCreateInterpolationGrids(source, stream);
      helper.system.cbmcDevice = source.cbmcDevice;
      helper.system.rebuildConfigurationDerivedState();
    }

  // Grow windows in increasing-N order per temperature: copy the previous walker's configuration
  // and insert the extra molecules. Independent growth from empty into a high window hangs when
  // that window's lower bound exceeds the physical packing. If packing stops short of Nmax, the
  // macrostate range ends at the packing and the windows above it are dropped.
  //
  // Every temperature is grown into the layout the constructor made, and the range, the windows
  // and the bounds of the walkers are settled once, after the last of them. Settling them as the
  // first temperature ran out of room left the layout half changed: the walkers already pinned
  // (the lower windows of that temperature, and every window of the temperatures before it) kept
  // upper bounds above the new maximum, and the temperatures after it were laid out against a
  // range that was no longer the one the others had.
  if (!resumedFromBinaryRestart)
  {
    std::print(stream, "Growing the initial configurations into their windows (CBMC)\n");
    std::flush(stream);

    const std::size_t layoutWindows = walkersPerTemperature();
    std::size_t windowsToGrow = layoutWindows;
    std::optional<std::size_t> packing{};
    for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
    {
      for (std::size_t windowIndex = 0; windowIndex < windowsToGrow; ++windowIndex)
      {
        const std::size_t walkerId = temperatureIndex * layoutWindows + windowIndex;
        const WindowRange range = initialWindow(*this, windowIndex);
        if (windowIndex >= minimumWalkersPerWindow)
        {
          const std::size_t previousId = walkerId - minimumWalkersPerWindow;
          systems[walkerId] = systems[previousId];
          pinWalkerWindow(systems[walkerId], temperatures[temperatureIndex], windowIndex, range.lo, range.hi);
        }
        std::size_t relaxationSteps = 0uz;
        const bool grown = growToMacrostate(systems[walkerId], randoms[walkerId], range.lo, relaxationSteps);
        if (relaxationSteps)
          outputJson["initialization"]["packingRelaxation"].push_back(
              {{"walker", walkerId}, {"target", range.lo}, {"steps", relaxationSteps}, {"reached", grown}});
        if (grown) continue;

        const std::size_t packed =
            systems[walkerId].numberOfIntegerMoleculesPerComponent[systems[walkerId].tmmcComponent()];
        if (windowIndex == 0uz || packed <= minMacrostate)
        {
          throw std::runtime_error(
              "[ParallelTMMC]: CBMC could not place a molecule in the empty box; the macrostate range is empty\n");
        }

        // the temperatures share one macrostate grid, so the range ends where the first of them
        // does; no temperature after this one needs the windows this one could not reach
        packing = std::min(packing.value_or(packed), packed);
        windowsToGrow = (windowIndex / minimumWalkersPerWindow) * minimumWalkersPerWindow;
        break;
      }
    }

    if (packing.has_value())
    {
      adaptiveCeiling = false;
      maxMacrostate = packing.value();
      windowBoundaries = tmmcWindowBoundariesWithinPacking(windowBoundaries, maxMacrostate);
      // Restore the extra link reserved at the upper end for the last
      // cooperative child. Otherwise a truncated parent may never split.
      if (sharedBias && windowBoundaries.size() > 2uz &&
          windowBoundaries[windowBoundaries.size() - 2uz] == maxMacrostate - 1uz)
        windowBoundaries.erase(windowBoundaries.end() - 2);
      numberOfWindows = windowBoundaries.size() - 1uz;
      std::print(stream, "Physical packing is {} molecules; dropping windows above that bound\n", maxMacrostate);
    }

    if (walkersPerTemperature() < layoutWindows)
    {
      std::vector<System> compacted;
      compacted.reserve(numberOfTemperatures * walkersPerTemperature());
      std::vector<RandomNumber> compactedRandoms;
      compactedRandoms.reserve(numberOfTemperatures * walkersPerTemperature());
      for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
      {
        for (std::size_t windowIndex = 0; windowIndex < walkersPerTemperature(); ++windowIndex)
        {
          const std::size_t walkerId = temperatureIndex * layoutWindows + windowIndex;
          compacted.push_back(std::move(systems[walkerId]));
          compactedRandoms.push_back(std::move(randoms[walkerId]));
        }
      }
      systems = std::move(compacted);
      randoms = std::move(compactedRandoms);
      numberOfWalkers = systems.size();

      // no window reaches past the packing: the upper bound of every walker left is brought down
      // to it, at every temperature alike. A walker keeps its lower bound, which is where it was
      // grown to and lies below the packing for every window that was kept.
      for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
      {
        for (std::size_t windowIndex = 0; windowIndex < walkersPerTemperature(); ++windowIndex)
        {
          System& system = systems[walkerIndex(temperatureIndex, windowIndex)];
          if (system.tmmc.maxMacrostate <= maxMacrostate) continue;
          pinWalkerWindow(system, temperatures[temperatureIndex], windowIndex, system.tmmc.minMacrostate,
                          maxMacrostate);
        }
      }
      blockCollectionMatrices.resize(numberOfWalkers);
      stepsPerWalker.assign(numberOfWalkers, 0uz);

      // the macrostate range ended at the physical packing: the steps per cycle follow
      numberOfStepsPerCycle = std::max(1uz, maxMacrostate);
    }

    std::print(stream, "Initial configurations ready\n\n");
    std::flush(stream);
  }

  if (!resumedFromBinaryRestart)
  {
    std::print(stream, "Parallel transition-matrix Monte Carlo (TMMC)\n");
    std::print(stream, "========================================================================================================================\n\n");
    std::print(stream, "Number of temperatures:                      {}\n", numberOfTemperatures);
    std::print(stream, "Number of macrostate windows:                {}\n", numberOfWindows);
    std::print(stream, "Number of walkers / worker threads:          {} / {}\n", numberOfWalkers, workerCount());
    std::print(stream, "MC steps per cycle:                          {} (global macrostate ceiling N_max)\n",
               numberOfStepsPerCycle);
    std::string temperatureLadder;
    for (double T : temperatures) temperatureLadder += std::format("{} ", T);
    std::print(stream, "{}",
               wrapText(temperatureLadder + "[K]", "Temperature ladder:                          ",
                        std::string(45, ' ')));
    std::print(stream, "Reference pressure:                          {:.5e} [Pa]\n", referencePressure);
    std::print(stream, "Macrostate range:                            [{}, {}] molecules\n", minMacrostate, maxMacrostate);
    if (hybridTM)
      std::print(stream, "HybridTM refinement tolerances:              link drift {}, window drift {}, bias change {}\n",
                 refinementTolerances.linkDrift, refinementTolerances.windowDrift, refinementTolerances.biasChange);
    if (adaptiveCeiling)
      std::print(stream, "Adaptive filling ceiling:                   active (scout floor {})\n", ceilingFloor);
    if (systems.front().tmmc.lambdaChain())
    {
      std::print(stream,
                 "Lambda bins per molecule count:              {} (macrostate is (N, λ); isotherm uses λ = 0)\n",
                 systems.front().tmmc.lambdaBinCount());
      const Component& tracked = systems.front().components[systems.front().tmmcComponent()];
      if (!(tracked.mc_moves_probabilities.getProbability(Move::Types::FractionalReinsertionCBMC) > 0.0))
      {
        std::print(stream,
                   "    WARNING: the fractional molecule of '{}' is hardly ever moved at high loading: without\n"
                   "             'FractionalReinsertionProbability' ln Pi, the isotherm and the BET area can be badly wrong\n",
                   tracked.name);
      }
    }
    std::print(stream, "ln Pi statistics refreshed every:            {} steps\n", systems.front().tmmc.updateTMEvery);
    std::print(stream, "Isotherm/coexistence pressure scan:          {:.5e} - {:.5e} [Pa], {} log-spaced points\n\n",
               reweightingPressureRange.first, reweightingPressureRange.second, reweightingNumberOfPressures);
    if (nitrogenBETPressurePlan.has_value())
    {
      writeNitrogenBETPressurePlan(stream, *nitrogenBETPressurePlan);
    }
    if (nitrogenBETFillingCeiling.has_value())
    {
      writeNitrogenBETFillingCeiling(stream, *nitrogenBETFillingCeiling);
    }

    std::print(stream, "Walker grid: walker (t, slot) = t * {} + slot\n", walkersPerTemperature());
    std::print(stream, "    walker    temperature [K]    window [molecules]\n");
    std::print(stream, "    ----------------------------------------------\n");
    for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
    {
      for (std::size_t windowIndex = 0; windowIndex < walkersPerTemperature(); ++windowIndex)
      {
        const std::size_t walkerId = walkerIndex(temperatureIndex, windowIndex);
        std::print(stream, "    {:6d}    {:15.4f}    [{}, {}]\n", walkerId, temperatures[temperatureIndex],
                   systems[walkerId].tmmc.minMacrostate, systems[walkerId].tmmc.maxMacrostate);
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
  outputJson["initialization"]["referencePressure"] = referencePressure;
  if (!resumedFromBinaryRestart || !adaptiveCeiling)
  {
    outputJson["initialization"]["macrostateRange"] = std::vector<std::size_t>{minMacrostate, maxMacrostate};
    outputJson["initialization"]["numberOfStepsPerCycle"] = numberOfStepsPerCycle;
    outputJson["initialization"]["windowBoundaries"] = windowBoundaries;
  }
  outputJson["initialization"]["numberOfLambdaBins"] = systems.front().tmmc.lambdaBinCount();
  outputJson["initialization"]["logicalWalkers"] = numberOfWalkers;
  outputJson["initialization"]["workerThreads"] = workerCount();
  outputJson["initialization"]["adaptiveWalkers"] = adaptiveWalkers;
  outputJson["initialization"]["fractionalIdentityExchangeFraction"] = fractionalIdentityExchangeFraction;
  outputJson["initialization"]["traceFractionalMolecule"] = traceFractionalMolecule;
  outputJson["initialization"]["walkersPerWindow"] = minimumWalkersPerWindow;
  outputJson["initialization"]["automaticWindows"] = automaticWindows;
  outputJson["initialization"]["automaticProduction"] = automaticProduction;
  if (automaticProduction)
  {
    auto& init = outputJson["initialization"];
    init["targetRelativeLoadingError"] = nullptr;
    init["targetRelativeBETAreaError"] = nullptr;
    if (targetRelativeLoadingError) init["targetRelativeLoadingError"] = *targetRelativeLoadingError;
    if (targetRelativeBETAreaError) init["targetRelativeBETAreaError"] = *targetRelativeBETAreaError;
  }
  outputJson["initialization"]["adaptiveCeiling"] = adaptiveCeiling;
  outputJson["initialization"]["sharedBias"] = sharedBias;
  outputJson["initialization"]["biasMethod"] = hybridTM ? "HybridTM" : "WangLandau";
  if (hybridTM)
    outputJson["initialization"]["refinementTolerances"] = {{"linkDrift", refinementTolerances.linkDrift},
                                                            {"windowDrift", refinementTolerances.windowDrift},
                                                            {"biasChange", refinementTolerances.biasChange}};
  outputJson["initialization"]["eosRoot"] = vaporRoot ? "Vapor" : "Stable";
  outputJson["initialization"]["combinePathways"] = combinePathways;
  outputJson["initialization"]["localFugacity"] = localFugacity;
  outputJson["initialization"]["localFugacityRefinement"] = localFugacityRefinement;
  if (!resumedFromBinaryRestart) outputJson["initialization"]["lambdaGrid"] = systems.front().tmmc.lambdaGrid;
  outputJson["initialization"]["directCBMC"] = !systems.front().tmmc.directCBMC.empty();
  outputJson["initialization"]["reweightingPressureRange"] =
      std::vector<double>{reweightingPressureRange.first, reweightingPressureRange.second};
  outputJson["initialization"]["reweightingNumberOfPressures"] = reweightingNumberOfPressures;
  outputJson["initialization"]["betScoutMaximumCycles"] = betScoutMaximumCycles;
  if (nitrogenBETPressurePlan.has_value())
  {
    outputJson["initialization"]["nitrogenBETHenryCoefficient"] = nitrogenBETPressurePlan->henryCoefficientPerCell;
    outputJson["initialization"]["autoReweightingPressureRange"] = autoReweightingPressureRange;
  }
  if (nitrogenBETFillingCeiling.has_value())
  {
    outputJson["initialization"]["autoMacroStateMaximum"] = autoMacroStateMaximum;
    outputJson["initialization"]["fillingCeiling"] = nitrogenBETFillingCeiling->maxMacrostate;
    outputJson["initialization"]["fillingCeilingMeanOccupancy"] = nitrogenBETFillingCeiling->meanOccupancy;
  }

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);

  // per-walker output files: each worker thread writes exclusively to its own stream
  walkerStreams.reserve(numberOfWalkers);
  walkerJsonFileNames.reserve(numberOfWalkers);
  walkerJsons.resize(numberOfWalkers);
  for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
  {
    for (std::size_t windowIndex = 0; windowIndex < walkersPerTemperature(); ++windowIndex)
    {
      const std::size_t walkerId = walkerIndex(temperatureIndex, windowIndex);
      const System& system = systems[walkerId];
      walkerStreams.emplace_back(
          std::format("output/output_{}_w{}.parallel_tmmc.r{}.txt", system.temperature, windowIndex, walkerId),
          resumedFromBinaryRestart ? std::ios::app : std::ios::out);
      walkerJsonFileNames.emplace_back(
          std::format("output/output_{}_w{}.parallel_tmmc.r{}.json", system.temperature, windowIndex, walkerId));

      if (!resumedFromBinaryRestart)
      {
        std::ostream walkerStream(walkerStreams[walkerId].rdbuf());
        std::print(walkerStream, "{}", system.writeOutputHeader());
        std::print(walkerStream, "Parallel TMMC: walker {} of {} (temperature {} [K], window [{}, {}] molecules)\n",
                   walkerId, numberOfWalkers, system.temperature, system.tmmc.minMacrostate, system.tmmc.maxMacrostate);
        std::print(walkerStream, "Random seed of this walker: {}\n\n", randoms[walkerId].seed);
        std::print(walkerStream, "{}\n", HardwareInfo::writeInfo());
        std::print(walkerStream, "{}", Units::printStatus());
        std::print(walkerStream, "{}", system.writeSystemStatus());
        std::print(walkerStream, "{}", system.forceField.printPseudoAtomStatus());
        std::print(walkerStream, "{}", system.forceField.printForceFieldStatus());
        std::print(walkerStream, "{}", system.writeComponentStatus());
        std::print(walkerStream, "{}", system.writeNumberOfPseudoAtoms());
      }

#ifdef VERSION
      walkerJsons[walkerId]["version"] = EXPAND_AND_QUOTE(VERSION);
#endif
      walkerJsons[walkerId]["seed"] = randoms[walkerId].seed;
      walkerJsons[walkerId]["walkerId"] = walkerId;
      walkerJsons[walkerId]["temperature"] = system.temperature;
      walkerJsons[walkerId]["window"] = std::vector<std::size_t>{system.tmmc.minMacrostate, system.tmmc.maxMacrostate};
      // a resumed run keeps the initial conditions it restored, not the mid-run state of the restart
      if (!resumedFromBinaryRestart || !walkerJsons[walkerId]["initialization"].contains("initialConditions"))
      {
        walkerJsons[walkerId]["initialization"]["initialConditions"] = system.jsonSystemStatus();
        walkerJsons[walkerId]["initialization"]["components"] = system.jsonComponentStatus();
      }

      std::ofstream walkerJson(walkerJsonFileNames[walkerId]);
      walkerJson << walkerJsons[walkerId].dump(4);
    }
  }
}

namespace
{
constexpr double reliableMass = 16.0;
constexpr double provisionalSlopeLimit = 16.0;
// The limit of any slope and local reference, in log units.
constexpr double slopeLimit = 60.0;

// The lambda grid of an equilibration of 'cycles' cycles is checked after one, two and four times this number of
// cycles: three early chances to learn the grid, with at least half the stage left to equilibrate again.
std::size_t lambdaGridInterval(const ParallelTMMC& driver, std::size_t cycles)
{
  const auto every = driver.rescaleWangLandauEvery;
  const auto pooled = driver.automaticEquilibration && driver.sharedBias;
  return std::min(pooled ? std::min(every, std::max(1uz, cycles / 16uz)) : every, cycles / 8uz);
}

bool tunesLambdaGrid(const ParallelTMMC& driver)
{
  return driver.optimizeLambda && !driver.systems.empty() && driver.systems.front().tmmc.lambdaBinCount() >= 3uz;
}

// Both the barrier and the exploration bound must use the same cadence.
// TMMCUpdateEvery counts steps, rounded up to cycles at the initial ceiling.
std::size_t hybridSyncInterval(const ParallelTMMC& driver, std::size_t cycles)
{
  const auto interval = std::min(driver.rescaleWangLandauEvery, std::max(1uz, cycles / 16uz));
  const auto every = driver.systems.front().tmmc.updateTMEvery;
  if (!every) return interval;
  const auto steps = std::max(
      1uz, driver.nitrogenBETFillingCeiling ? driver.nitrogenBETFillingCeiling->maxMacrostate : driver.maxMacrostate);
  return std::min(interval, 1uz + (every - 1uz) / steps);
}

// The held-bias histogram measures the residual nonuniformity of the walk.
// Take half a log-histogram step, with a pseudocount to bound the change
// even for an unvisited bin. Wang-Landau then resumes before another test.
bool correctWindowBias(TransitionMatrix& matrix, std::size_t heldSamples)
{
  const auto& visits = matrix.wangLandauHistogram;
  const double total = std::accumulate(visits.begin(), visits.end(), 0.0);
  // A checkpoint from an older version can lack part of the test histogram.
  if (total <= 0.0 || total != static_cast<double>(heldSamples)) return false;
  const double mean = total / static_cast<double>(visits.size());
  const double prior = mean / 3.0;
  for (std::size_t i = 0; i < visits.size(); ++i)
  {
    const double ratio = std::clamp((visits[i] + prior) / (mean + prior), 0.25, 4.0);
    matrix.bias[i] -= 0.5 * std::log(ratio);
  }
  return true;
}
}  // namespace

namespace
{
// For counts collected before tracking second moments, use the conservative
// bound sum(p^2) <= max(p) sum(p).
void initializeMoments(std::span<const double3> rows, std::vector<double3>& squares, std::vector<double>& up,
                       std::vector<double>& down)
{
  if (!squares.empty()) return;
  squares.resize(rows.size());
  up.resize(rows.size());
  down.resize(rows.size());
  for (std::size_t i = 0; i < rows.size(); ++i)
  {
    if (rows[i].x > 0.0 && down[i] == 0.0) down[i] = 1.0;
    if (rows[i].z > 0.0 && up[i] == 0.0) up[i] = 1.0;
    squares[i] = double3(rows[i].x * down[i], 0.0, rows[i].z * up[i]);
  }
}
}  // namespace

bool ParallelTMMC::sampleEquilibration(System& system, RandomNumber& rng, std::size_t selected, std::size_t& fractional,
                                       std::size_t block, std::optional<std::size_t> primary, WindowTravelTest* test)
{
  if (!test) return performSamplingMove(system, rng, selected, fractional, block, false, primary);
  const auto tracked = system.tmmcComponent();
  auto& m = system.tmmc;
  const auto old = m.chainIndex(system.numberOfIntegerMoleculesPerComponent[tracked],
                                system.components[tracked].lambdaGC.currentBin);
  initializeMoments(m.cmatrix, test->squares, test->maxUp, test->maxDown);
  if (!m.localCMatrix.empty())
    initializeMoments(m.localCMatrix, test->localSquares, test->localMaxUp, test->localMaxDown);
  const auto before = old < m.cmatrix.size() ? m.cmatrix[old] : double3{};
  const auto localBefore = old < m.localCMatrix.size() ? m.localCMatrix[old] : double3{};
  const auto trialsBefore = primary && test->recoveryLink && old < m.lambdaAttempts.size()
                                ? m.lambdaAttempts[old] : double3{};
  const bool attempted = performSamplingMove(system, rng, selected, fractional, block, false, primary);
  if (test->biasHeld && !test->passed && old < m.bias.size())
  {
    const auto now = m.chainIndex(system.numberOfIntegerMoleculesPerComponent[tracked],
                                  system.components[tracked].lambdaGC.currentBin);
    test->step(old, now, m.bias.size() - 1uz);
  }
  if (attempted && old < m.cmatrix.size())
  {
    // The failed test cleared this checkpointed histogram. Only the primary
    // can demonstrate passage or fresh attempts from both adjacent states.
    if (primary && test->recoveryLink)
    {
      const auto j = *test->recoveryLink;
      const auto now = m.chainIndex(system.numberOfIntegerMoleculesPerComponent[tracked],
                                    system.components[tracked].lambdaGC.currentBin);
      const auto trials = m.lambdaAttempts.empty() ? m.cmatrix[old] - before : m.lambdaAttempts[old] - trialsBefore;
      if ((old == j && now == j + 1uz) || (old == j + 1uz && now == j))
      {
        ++m.wangLandauHistogram[old];
        ++m.wangLandauHistogram[now];
      }
      else if ((old == j && trials.z > 0.0) || (old == j + 1uz && trials.x > 0.0))
        ++m.wangLandauHistogram[old];
    }
    auto add = [old](double3 delta, auto& squares, auto& up, auto& down)
    {
      up[old] = std::max(up[old], delta.z);
      down[old] = std::max(down[old], delta.x);
      squares[old].x += delta.x * delta.x;
      squares[old].z += delta.z * delta.z;
    };
    add(m.cmatrix[old] - before, test->squares, test->maxUp, test->maxDown);
    if (!m.localCMatrix.empty())
      add(m.localCMatrix[old] - localBefore, test->localSquares, test->localMaxUp, test->localMaxDown);
  }
  return attempted;
}

void ParallelTMMC::performWalkerCycle(std::size_t walkerId, SimulationStage stage, std::size_t currentBlock,
                                      std::size_t completedCycles)
{
  System& system = systems[walkerId];
  RandomNumber& rng = randoms[walkerId];

  // Budget the exploration tilt over all possible attempts between barriers.
  // Use the live cycle length, which can change after a ceiling resize.
  const double intervalSteps = hybridTM && stage == SimulationStage::Equilibration
                                   ? static_cast<double>(hybridSyncInterval(*this, numberOfEquilibrationCycles)) *
                                         static_cast<double>(numberOfStepsPerCycle)
                                   : 1.0;

  // every walker is self-contained; the Gibbs-style moves that need a partner system are not
  // supported by this driver
  std::size_t fractionalMoleculeSystem = 0uz;

  // global maxMacrostate, not the current loading or the window width: every walker does the
  // same number of moves per cycle so cycle-based sampling compares equal amounts of work
  for (std::size_t j = 0uz; j != numberOfStepsPerCycle; ++j)
  {
    std::size_t selectedComponent = system.randomComponent(rng);

    bool attempted = false;
    switch (stage)
    {
      case SimulationStage::Uninitialized:
        break;
      case SimulationStage::PreInitialization:
        MC_Moves::performRandomMovePreInitialization(rng, system, system, selectedComponent, fractionalMoleculeSystem);
        break;
      case SimulationStage::Initialization:
        if (swapModel)
          swapModel(system, rng);
        else
          MC_Moves::performRandomMoveInitialization(rng, system, system, selectedComponent, fractionalMoleculeSystem);
        break;
      case SimulationStage::Equilibration:
      {
        auto* test = hybridTM && walkerId < windowTravelTests.size() ? &windowTravelTests[walkerId] : nullptr;
        attempted =
            sampleEquilibration(system, rng, selectedComponent, fractionalMoleculeSystem, currentBlock, walkerId, test);

        // Wang-Landau biasing of the CFCMC lambda moves. Off when TMMC already flattens the
        // (N, λ) chain: that Wang-Landau would double-bias λ and is replaced by tmmc.visitWangLandau. Only the
        // lambda of the tracked component is the chain's: the gate was on the whole system, and another
        // component with a CFCMC lambda of its own (a Widom probe, say) was left without any bias.
        if (!(system.tmmc.lambdaChain() && selectedComponent == system.tmmcComponent()))
        {
          system.components[selectedComponent].lambdaGC.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample,
              system.lambdaWangLandauIsActive(selectedComponent));
        }
        system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        system.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Sample);
        break;
      }
      case SimulationStage::Production:
        performSamplingMove(system, rng, selectedComponent, fractionalMoleculeSystem, currentBlock, true, walkerId);
        ++stepsPerWalker[walkerId];
        break;
    }

    // The moves record unbiased acceptance probabilities. Count every visit, including rejections.
    const std::size_t trackedComponent = system.tmmcComponent();
    const std::size_t currentN = system.numberOfIntegerMoleculesPerComponent[trackedComponent];
    const std::size_t lambdaBin =
        system.tmmc.lambdaChain() ? system.components[trackedComponent].lambdaGC.currentBin : 0uz;
    system.tmmc.updateHistogram(currentN, lambdaBin);
    system.tmmc.numberOfSteps++;
    if (stage == SimulationStage::Initialization || stage == SimulationStage::Equilibration ||
        stage == SimulationStage::Production)
    {
      // Held tests and production refresh statistics without modifying the bias.
      const bool tested = stage == SimulationStage::Equilibration && !windowTravelTests.empty();
      if (tested)
      {
        auto& test = windowTravelTests[walkerId];
        auto& matrix = system.tmmc;
        test.visit(currentN, matrix.minMacrostate, matrix.maxMacrostate, lambdaBin);
        // The flatness histogram is idle while the bias is held. Reuse its
        // checkpointed storage for just this test, including rejected moves.
        if (test.biasHeld && !test.passed)
        {
          ++test.heldSamples;
          const auto index = matrix.chainIndex(currentN, lambdaBin);
          if (index < matrix.wangLandauHistogram.size()) ++matrix.wangLandauHistogram[index];
        }
      }
      // (a window that holds the loading where the results end is crossed between its lowest loading and that one)
      if (stage == SimulationStage::Production && !productionTravel.empty())
        productionTravel[walkerId].visit(
            currentN, system.tmmc.minMacrostate,
            std::min(system.tmmc.maxMacrostate, productionTop(walkerId / walkersPerTemperature())), lambdaBin);
      if (stage != SimulationStage::Production && !(tested && windowTravelTests[walkerId].biasHeld))
      {
        if (!hybridTM)
          system.tmmc.visitWangLandau(currentN, lambdaBin);
        else if (tested && attempted && !windowTravelTests[walkerId].refining)
        {
          // Penalize a connected segment as a unit. Its measured internal slopes
          // remain intact. Scale by segment length before applying the bounds.
          auto& m = system.tmmc;
          auto& test = windowTravelTests[walkerId];
          const auto t = walkerId / walkersPerTemperature();
          const auto offset = (m.minMacrostate - minMacrostate) * m.lambdaBinCount();
          auto reliable = [&](std::size_t j)
          {
            // The next pooled update closes the split after fresh passage.
            if (test.recoveryLink == j) return false;
            return t < previousSharedMass.size() && offset + j < previousSharedMass[t].size() &&
                   previousSharedMass[t][offset + j] >= reliableMass;
          };
          const auto index = m.chainIndex(currentN, lambdaBin);
          if (index < m.bias.size())
          {
            auto lo = index, hi = index;
            while (lo > 0uz && reliable(lo - 1uz)) --lo;
            while (hi + 1uz < m.bias.size() && reliable(hi)) ++hi;
            if (hi - lo + 1uz < m.bias.size())
            {
              const double t0 = 64.0 * static_cast<double>(m.bias.size());
              // Keep a small late push even for a long trapped segment. A
              // singleton visited at every step can lose at most two log
              // units before the next pooled update, including after reheating.
              const double gain = t0 / (t0 + static_cast<double>(++test.explorationAttempts));
              double penalty =
                  std::clamp(gain / static_cast<double>(hi - lo + 1uz), 0.1 / intervalSteps, 2.0 / intervalSteps);
              // The interval budget alone allows a cliff to accumulate across
              // barriers. Lower the whole segment only as far as both open
              // edges allow. Never reverse the push on an inherited steep edge.
              if (lo > 0uz)
                penalty = std::min(penalty, provisionalSlopeLimit + (m.bias[lo] - m.bias[lo - 1uz]));
              if (hi + 1uz < m.bias.size())
                penalty = std::min(penalty, provisionalSlopeLimit + (m.bias[hi] - m.bias[hi + 1uz]));
              if (penalty > 0.0)
                for (auto k = lo; k <= hi; ++k) m.bias[k] -= penalty;
            }
          }
        }
      }
      system.tmmc.adjustBias(TransitionMatrix::BiasUpdate::Keep, false);
    }

    system.components[selectedComponent].lambdaGC.sampleOccupancy(system.gcFractionalMoleculeIsActive(selectedComponent));
    system.pairSwapLambdaSampleOccupancy();
    system.reactionLambdaSampleOccupancy();
  }

  // File output follows the reporting cadence, independently of TM feedback.
  if (printEvery && completedCycles && completedCycles % printEvery == 0uz && system.tmmc.numberOfUpdates)
    system.tmmc.writeStatistics();

  if (stage == SimulationStage::Equilibration && !windowTravelTests.empty())
  {
    auto& test = windowTravelTests[walkerId];
    auto& matrix = system.tmmc;
    const bool held = test.biasHeld;
    if (hybridTM && held && !test.passed && !test.travelled(requiredWindowCrossings) &&
        test.cycles + 1uz >= test.testCycles)
    {
      const auto budget = hybridTravelBudget(*this, walkerId);
      if (budget > test.testCycles)
      {
        walkerJsons[walkerId]["crossingTestExtensions"].push_back(
            {{"cycle", completedCycles}, {"crossings", test.crossings}, {"from", test.testCycles}, {"to", budget}});
        test.testCycles = budget;
      }
    }
    // The clock of a test is that of the walker of its window: the deadline is checked here, in the thread of the
    // walker and within the interval between two barriers. The helpers that take the test along are added at the
    // barriers only ('collectEquilibrationHelpers'), so what they crossed since the last barrier does not count
    // towards the deadline: at most one interval (GracefulShutdown::checkEvery cycles) of a test of
    // 'windowTestCycles' or more. That is by design. The deadline is a budget, and a test that ends without the
    // last interval of its helpers costs a retry at most. Nothing that was sampled is lost: the transition counts of
    // a helper do not depend on the bias and go to the window at every barrier, also when its walker has returned
    // to exploration and changed its bias; the crossings and samples of the rest of the interval go to the totals of
    // the failed tests (the time per crossing); and the barrier sets the local counts aside ('retainCounts') before
    // it clears them.
    // (a test that ends discards its steps)
    const bool connected = hybridTM && held && test.connected(matrix.bias.size() - 1uz, requiredWindowCrossings);
    test.endCycle(!sharedBias && matrix.wangLandauFactor <= wangLandauTarget, requiredWindowCrossings, windowTestCycles);
    if (held != test.biasHeld)
    {
      // Refining a window or its grid resets the live test. Retain the failures
      // from earlier windows, including those too late for another recovery.
      if (held)
        walkerJsons[walkerId]["failedCrossingTests"].push_back({{"cycle", completedCycles},
                                                               {"window", {matrix.minMacrostate, matrix.maxMacrostate}},
                                                               {"testCycles", test.testCycles},
                                                               {"crossings", test.crossings},
                                                               {"everyLinkPassed", connected},
                                                               {"helpers", test.testHelpers},
                                                               {"helpersThatCrossed", test.helperWalkers}});
      // An extended test must not lengthen the cooldown before a retry.
      // Partial travel demonstrates connectivity, and so do steps in both
      // directions on every link. Keep the refined counts and references
      // but take fresh stability and batch baselines.
      if (held && hybridTM) test.testCycles = windowTestCycles;
      if (held && hybridTM && (test.crossings > 0uz || connected))
      {
        test.batchCycle = test.stabilityCycle = completedCycles;
      }
      else if (held && completedCycles < numberOfEquilibrationCycles &&
               numberOfEquilibrationCycles - completedCycles > test.testCycles &&
               (hybridTM || correctWindowBias(matrix, test.heldSamples)))
      {
        if (hybridTM)
        {
          // Retain the failed test's transitions for the next pooled update.
          // Require fresh refinement observations before trying the new bias.
          test.refining = false;
          test.recenteredWeakLinks.clear();
          // The barrier sets the local counts aside, after adding those of the helpers.
          test.bestCoverage = test.lastCoverageProgress = test.lastCoverageCorrection = 0uz;
          if (matrix.bias.size() > 1uz)
          {
            // Reopen the steepest drop in the held histogram. Reheating
            // alone cannot move the relative weights of a connected chain.
            test.explorationAttempts = std::min(test.explorationAttempts, 256uz * matrix.bias.size());
            const auto& visits = matrix.wangLandauHistogram;
            double largest = -1.0;
            for (std::size_t j = 0; j + 1uz < visits.size(); ++j)
            {
              const double gap = std::abs(std::log1p(visits[j]) - std::log1p(visits[j + 1uz]));
              if (gap > largest)
              {
                largest = gap;
                test.recoveryLink = j;
              }
            }
          }
        }
        else
          matrix.wangLandauFactor = std::max(matrix.wangLandauFactor, std::min(1.0, 4.0 * wangLandauTarget));
        walkerJsons[walkerId]["biasRecoveries"].push_back({{"cycle", completedCycles},
                                                          {"crossings", test.crossings},
                                                          {"window", {matrix.minMacrostate, matrix.maxMacrostate}}});
        if (test.recoveryLink)
          walkerJsons[walkerId]["biasRecoveries"].back()["reopenedLink"] = *test.recoveryLink;
      }
      std::ranges::fill(matrix.wangLandauHistogram, 0.0);
      matrix.wangLandauVisits = 0uz;
    }
  }
}

// Keep the same snapshot layout for primary walkers, helper blocks and restarts.
static std::size_t productionRowCount(const TransitionMatrix& m)
{
  return m.cmatrix.size() + m.directCBMC.size() + m.lambdaAttempts.size() + m.localCMatrix.size() +
         m.localDirectCBMC.size();
}

static std::vector<double3> productionRows(const TransitionMatrix& m)
{
  std::vector<double3> rows;
  rows.reserve(productionRowCount(m));
  for (const auto* part : {&m.cmatrix, &m.directCBMC, &m.lambdaAttempts, &m.localCMatrix, &m.localDirectCBMC})
    rows.insert(rows.end(), part->begin(), part->end());
  return rows;
}

std::vector<double3> ParallelTMMC::productionCollectionMatrix(std::size_t walkerId) const
{
  if (walkerId >= systems.size() || walkerId >= productionStartCollectionMatrices.size())
  {
    throw std::runtime_error("[ParallelTMMC]: production collection-matrix snapshot is missing");
  }
  const auto& m = systems[walkerId].tmmc;
  const auto& start = productionStartCollectionMatrices[walkerId];
  if (start.size() != m.cmatrix.size())
    throw std::runtime_error("[ParallelTMMC]: production collection-matrix snapshot has the wrong size");
  auto matrix = productionRows(m);
  for (std::size_t index = 0; index < start.size(); ++index) matrix[index] -= start[index];
  return matrix;
}

// Difference all sets of raw statistics before taking any ratios. The
// direct CBMC kernel and the symmetric lambda proposals stay separate.
std::vector<double3> ParallelTMMC::productionBlock(std::size_t walker, std::size_t block) const
{
  const auto& snapshots = blockCollectionMatrices[walker];
  const std::size_t count = automaticProduction ? numberOfBlocks : snapshots.size();
  // Automatic runs accumulate complete batches of blocks. Group consecutive
  // snapshots into equally long blocks even when one walker stopped earlier.
  const std::size_t stride = snapshots.size() / count;
  std::vector<double3> result = snapshots[(block + 1uz) * stride - 1uz];
  if (block != 0uz)
  {
    const auto& previous = snapshots[block * stride - 1uz];
    for (std::size_t i = 0; i < result.size(); ++i) result[i] -= previous[i];
  }
  return result;
}

// Identify the lower end of each missing chain link, including the hop
// from the last bin of N to bin zero of N+1.
static nlohmann::json missingLinks(std::span<const double3> rows, std::span<const double3> attempts,
                                   std::size_t lowest, std::size_t bins)
{
  auto missing = nlohmann::json::array();
  for (std::size_t i = 0; i + 1uz < rows.size(); ++i)
  {
    const auto [up, down] = TransitionMatrix::linkDenominators(rows, attempts, i);
    const bool forward = rows[i].z > 0.0 && up > 0.0;
    const bool reverse = rows[i + 1uz].x > 0.0 && down > 0.0;
    if (!forward || !reverse)
      missing.push_back({{"N", lowest + i / bins}, {"lambdaBin", i % bins},
                         {"missingForward", !forward}, {"missingReverse", !reverse}});
  }
  return missing;
}

// A rare successful direct insertion can dominate its entire row. Screen
// raw differences using accumulated acceptance mass in both directions.
// This is a counting-noise scale, separate from the block jackknife.
static bool significantPathDifference(std::span<const double3> direct, std::span<const double3> chain,
                                      std::size_t bins, std::size_t i, double difference)
{
  const auto& a = direct[i];
  const auto& b = direct[i + 1uz];
  if (std::min(a.z, b.x) < reliableMass || std::min(a.x + a.y + a.z, b.x + b.y + b.z) < 64.0) return false;
  double variance = 1.0 / a.z + 1.0 / b.x;
  for (auto k = i * bins; k < (i + 1uz) * bins; ++k)
  {
    if (!(chain[k].z > 0.0 && chain[k + 1uz].x > 0.0)) return false;
    variance += 1.0 / chain[k].z + 1.0 / chain[k + 1uz].x;
  }
  return difference > std::max(poorlyConvergedIncrementError, 2.0 * std::sqrt(variance));
}

std::vector<double> ParallelTMMC::pooledLogPi(std::size_t temperature, std::optional<std::size_t> block, bool leaveOut,
                                              bool report, std::vector<std::size_t>* pathDisagreements,
                                              std::span<const double> localLogRatios,
                                              std::vector<double>* chainIncrements,
                                              std::span<const double> directLogRatios,
                                              std::vector<double>* fullDirectWeights,
                                              std::vector<std::size_t>* unsupportedIncrements,
                                              std::vector<double>* macrostateIncrements)
{
  // The loadings above the one where production ended the results are left out, as if the range ended there (see
  // 'updateProductionEnd'): a window can reach above it, and the references are those of the whole range.
  const std::size_t n = productionTop(temperature) - minMacrostate + 1uz;
  const std::size_t bins = systems.front().tmmc.lambdaBinCount();
  std::vector<double3> pooled((n - 1uz) * bins + 1uz, double3{});
  std::vector<double3> direct(systems.front().tmmc.directCBMC.empty() ? 0uz : n, double3{});
  const bool local = !localLogRatios.empty();
  localLogRatios = localLogRatios.first(std::min(localLogRatios.size(), pooled.size() - 1uz));
  directLogRatios = directLogRatios.first(std::min(directLogRatios.size(), n - 1uz));
  if (directLogRatios.size() != (local && !direct.empty() ? n - 1uz : 0uz))
    throw std::runtime_error("ParallelTMMC: expected one local reference per direct CBMC link");
  std::vector<double3> attempts(systems.front().tmmc.lambdaAttempts.empty() ? 0uz : pooled.size(), double3{});
  for (std::size_t slot = 0; slot < walkersPerTemperature(); ++slot)
  {
    const std::size_t id = walkerIndex(temperature, slot);
    const auto& tm = systems[id].tmmc;
    const std::size_t offset = tm.minMacrostate - minMacrostate;
    auto add = [&](const std::vector<double3>& rows)
    {
      const auto countsStart = tm.cmatrix.size() + tm.directCBMC.size();
      const auto localStart = countsStart + tm.lambdaAttempts.size();
      if (rows.size() != productionRowCount(tm) || tm.lambdaAttempts.empty() != attempts.empty() ||
          tm.directCBMC.empty() != direct.empty())
        throw std::runtime_error("ParallelTMMC: incompatible production snapshot");
      if (local && (tm.localCMatrix.size() != tm.cmatrix.size() || (bins > 1uz && attempts.empty()) ||
                    tm.localDirectCBMC.size() != tm.directCBMC.size()))
        throw std::runtime_error("ParallelTMMC: incompatible local reference snapshot");
      // Both production estimators use exactly the same directional trials, including failed proposals.
      for (std::size_t i = 0; i < tm.lambdaAttempts.size() && offset * bins + i < attempts.size(); ++i)
        attempts[offset * bins + i] += rows[countsStart + i];
      const auto start = local ? localStart : 0uz;
      for (std::size_t i = 0; i < tm.cmatrix.size() && offset * bins + i < pooled.size(); ++i)
        pooled[offset * bins + i] += rows[start + i];
      const auto directStart = local ? localStart + tm.localCMatrix.size() : tm.cmatrix.size();
      for (std::size_t i = 0; i < tm.directCBMC.size() && offset + i < direct.size(); ++i)
        direct[offset + i] += rows[directStart + i];
    };
    // Regroup each trajectory independently, just as for primary walkers.
    // Interleaving sub-blocks from successive batches would break up runs of
    // correlated samples and could understate the jackknife uncertainty.
    for (std::size_t i = 0; i < helperTargets.size(); ++i)
    {
      if (helperTargets[i] != id) continue;
      const auto& extra = helperBlocks[i];
      const auto stride = extra.size() / numberOfBlocks;
      if (stride == 0uz || extra.size() % numberOfBlocks)
        throw std::runtime_error("ParallelTMMC: incomplete helper batch");
      for (std::size_t j = 0; j < extra.size(); ++j)
        if (!block || (j / stride == *block) != leaveOut) add(extra[j]);
    }
    if (!block)
      add(productionCollectionMatrix(id));
    else if (!leaveOut)
      add(productionBlock(id, *block));
    else
    {
      // Sum the other blocks explicitly. Subtracting a rare link from the total
      // can leave positive roundoff and create support where there is none.
      const std::size_t count = std::min(numberOfBlocks, blockCollectionMatrices[id].size());
      for (std::size_t b = 0; b < count; ++b)
        if (b != *block) add(productionBlock(id, b));
    }
  }
  if (report)
    outputJson["output"]["tmmc"]["missingLinks"][temperature] = missingLinks(pooled, attempts, minMacrostate, bins);
  auto chain = tmmcLogIncrements(pooled, n, bins, -1e300, -1e299, attempts, localLogRatios, chainIncrements);
  // Integration retains only the longest connected segment. Locate actual
  // gaps before that step, after applying any fixed pathway weights.
  auto integrate = [&]
  {
    if (unsupportedIncrements)
      for (std::size_t i = 0; i < chain.size(); ++i)
        if (chain[i] <= -1e299) unsupportedIncrements->push_back(minMacrostate + i);
    // The increments ln Pi(N+1) - ln Pi(N) as they go into the integration, one per macrostate but
    // the last and the 'log of zero' sentinel where there is none. What is asked of a single
    // increment (which blocks measured it, its error, the comparison of two estimators) is read
    // from these: the differences of the integrated ln Pi only exist inside the longest connected
    // run, so an increment outside the run of a block or of a leave-one-out replicate looked
    // unmeasured, although its own transitions were all there.
    if (macrostateIncrements) *macrostateIncrements = chain;
    return integrateIncrements(pooled, chain, bins, -1e300, -1e299);
  };
  if (direct.empty()) return integrate();
  const auto integer = tmmcLogIncrements(direct, n, 1uz, -1e300, -1e299, {}, directLogRatios);
  // A leave-one-out replicate keeps the estimator of the full estimate at every link, also where the direct
  // increment is only the fallback for a missing one (a share of zero or one). A replicate that has lost the one
  // block that supports a fractional link has a gap there: taking the direct increment in its place put the
  // difference between the two estimators in the error bar.
  const bool fixed = leaveOut && fullDirectWeights;
  if (!block && fullDirectWeights) fullDirectWeights->resize(chain.size());
  auto share = [&](std::size_t i)
  {
    if (fixed) return fullDirectWeights->at(i);
    return directShare(chain[i], integer[i], combinePathways ? directWeights.at(temperature).at(i) : 0.0);
  };
  if (report || pathDisagreements)
  {
    std::vector<std::size_t> disagreements;
    for (std::size_t i = 0; i + 1uz < n; ++i)
      if (chain[i] > -1e299 && integer[i] > -1e299 && std::abs(chain[i] - integer[i]) > poorlyConvergedIncrementError)
        disagreements.push_back(minMacrostate + i);
    std::vector<std::size_t> significant;
    for (auto state : disagreements)
    {
      const auto i = state - minMacrostate;
      if (significantPathDifference(direct, pooled, bins, i, std::abs(chain[i] - integer[i])))
        significant.push_back(state);
    }
    if (pathDisagreements) *pathDisagreements = significant;
    if (report)
    {
      auto& output = outputJson["output"]["tmmc"]["pathways"][temperature];
      output = {{"temperature", temperatures[temperature]}, {"disagreements", disagreements.size()}};
      output["significantDisagreements"] = significant;
      output["combinePathways"] = combinePathways;
      for (std::size_t i = 0; i + 1uz < n; ++i)
      {
        nlohmann::json link = {{"N", minMacrostate + i}, {"fractional", nullptr}, {"direct", nullptr}};
        if (chain[i] > -1e299) link["fractional"] = chain[i];
        if (integer[i] > -1e299) link["direct"] = integer[i];
        if (local) link["directLogFugacityRatio"] = directLogRatios[i];
        if (combinePathways)
        {
          link["frozenDirectWeight"] = directWeights.at(temperature).at(i);
          const double weight = share(i);
          const double value = mixedIncrement(chain[i], integer[i], weight);
          link["combined"] = nullptr;
          if (value > -1e299)
          {
            link["directWeight"] = weight;
            link["fractionalWeight"] = 1.0 - weight;
            link["combined"] = value;
          }
        }
        output["increments"].push_back(std::move(link));
      }
      for (const auto& row : direct) output["directRows"].push_back({row.x, row.y, row.z});
      if (!significant.empty())
        std::print(stream, "WARNING: {} direct CBMC and fractional increments disagree at {} K. Check convergence.\n",
                   significant.size(), temperatures[temperature]);
    }
  }
  // Only combine after the independent disagreement checks above.
  for (std::size_t i = 0; i < chain.size(); ++i)
  {
    const double weight = share(i);
    if (!block && fullDirectWeights) (*fullDirectWeights)[i] = weight;
    chain[i] = mixedIncrement(chain[i], integer[i], weight);
  }
  return integrate();
}

namespace
{
// Estimate the work of traversing each integer increment from the least
// mobile hop along it. Use both directions, including all fractional hops.
// A single rare event must not put a whole child at one end of the range.
// Sum the inverse square root of the measured bidirectional mobility.
// Keep the slowest lambda hop at each loading, and cap sparse bottlenecks.
std::vector<double> windowCosts(std::span<const System> walkers, std::size_t lo, std::size_t hi)
{
  const auto bins = walkers.front().tmmc.lambdaBinCount();
  struct Mobility
  {
    double up{}, down{}, forward{}, reverse{};
  };
  std::vector<Mobility> links((hi - lo) * bins);
  for (const System& walker : walkers)
  {
    const auto& m = walker.tmmc;
    const auto offset = (m.minMacrostate - lo) * bins;
    // Ignore outward proposals at a wall and any part above a contracting
    // ceiling. Fractional chains count trials separately for each direction.
    for (std::size_t i = 0; i + 1uz < m.cmatrix.size() && offset + i < links.size(); ++i)
    {
      auto& link = links[offset + i];
      const auto [a, b] = TransitionMatrix::linkDenominators(m.cmatrix, m.lambdaAttempts, i);
      link.forward += a;
      link.reverse += b;
      link.up += m.cmatrix[i].z;
      link.down += m.cmatrix[i + 1uz].x;
    }
  }

  std::vector<double> cost(hi - lo, 0.0);
  for (std::size_t i = 0; i < links.size(); ++i)
  {
    const auto& link = links[i];
    if (std::min(link.forward, link.reverse) < 32.0) continue;
    const double overlap = 2.0 * std::sqrt((link.up / link.forward) * (link.down / link.reverse));
    cost[i / bins] = std::max({cost[i / bins], 1.0, 1.0 / std::sqrt(std::max(overlap, 1.e-4))});
  }
  // An increment that was not sampled costs as much as the measured ones on average. It had the cost of a free one,
  // the lowest there is, although it is often unsampled because the walkers have yet to get there. The measured part
  // then took every cut, and the rest stayed a single window. For CBMC of argon in MWF at 87 K a measured increment
  // costs about 36, and four splits of 0 to 311 atoms left the part from 25 on a single window. After 385,000 cycles
  // it had no counts above 192 atoms, while 17 of the 18 other windows had passed.
  double sum = 0.0;
  std::size_t measured = 0uz;
  for (const auto x : cost)
    if (x > 0.0)
    {
      sum += x;
      ++measured;
    }
  const double typical = measured ? sum / static_cast<double>(measured) : 1.0;
  for (auto& x : cost)
    if (!(x > 0.0)) x = typical;
  std::partial_sum(cost.begin(), cost.end(), cost.begin());
  return cost;
}

std::size_t windowSplitOffset(std::span<const double> cost, std::size_t left, std::size_t groups)
{
  const double target = cost.back() * static_cast<double>(left) / static_cast<double>(groups);
  const auto cut = std::lower_bound(cost.begin(), cost.end(), target);
  auto offset = static_cast<std::size_t>(cut - cost.begin()) + 1uz;
  if (offset > 1uz && target - cost[offset - 2uz] <= *cut - target) --offset;
  return offset;
}

// Modify a candidate copy only. A coupled molecule cannot occupy the upper wall.
bool placeInWindow(System& candidate, RandomNumber& rng, WindowRange range)
{
  auto& m = candidate.tmmc;
  const auto component = candidate.tmmcComponent();
  const auto bin = m.lambdaChain() ? candidate.components[component].lambdaGC.currentBin : 0uz;
  const auto n = candidate.numberOfIntegerMoleculesPerComponent[component];
  const auto target = std::clamp(n, range.lo, range.hi - (bin != 0uz));
  if (target == n) return true;
  if (target < n && !canReduceTo(candidate, component, target)) return false;
  std::size_t steps = 0;
  if (!growToMacrostate(candidate, rng, target, steps)) return false;
  if (m.lambdaChain())
  {
    const auto molecule = candidate.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, component);
    const auto lambda = m.coupling(bin, candidate.components[component].lambdaGC.delta);
    for (auto& atom : candidate.spanOfMolecule(component, molecule)) atom.setScaling(lambda);
    m.currentLambdaBin = bin;
  }
  candidate.invalidateCellList();
  relaxPacking(candidate, rng, component);
  candidate.invalidateCellList();
  candidate.rebuildConfigurationDerivedState();
  return true;
}
}  // namespace

static std::size_t ceilingAnchor(const NitrogenBETFillingCeiling& scout)
{
  return static_cast<std::size_t>(
      std::max(0.0, std::floor(scout.meanOccupancy - std::max(6.0, 5.0 * scout.standardDeviation))));
}

static std::size_t ceilingPairDeadline(const ParallelTMMC& driver)
{
  const auto limit = driver.numberOfEquilibrationCycles;
  const auto fallback = limit - limit / 4uz;
  return driver.hybridTM ? std::min(100000uz, fallback) : fallback;
}

void ParallelTMMC::refineWindows(std::size_t completedCycles)
{
  if (simulationStage == SimulationStage::Production || !automaticWindows || !automaticEquilibration ||
      windowTravelTests.size() != systems.size())
    return;
  const auto replicas = minimumWalkersPerWindow;
  for (std::size_t t = 0; t < numberOfTemperatures; ++t)
  {
    const auto end = walkerIndex(t, 0uz) + walkersPerTemperature();
    const auto start = walkerIndex(t, 0uz);
    auto sameWindow = [&](std::size_t a, std::size_t b)
    {
      return systems[a].tmmc.minMacrostate == systems[b].tmmc.minMacrostate &&
             systems[a].tmmc.maxMacrostate == systems[b].tmmc.maxMacrostate;
    };
    // Until the ceiling is settled, refineCeiling estimates it twice: from the walkers with an even
    // and from those with an odd index, and it needs every link of the tail in both. A window with
    // several walkers per group always has both. With one walker per group a tail window needs two
    // groups for that, whether the bias is shared or not: only the shared-bias branch kept the
    // pairs, so that without a shared bias the first split or transfer of the tail left one of the
    // two estimates without its links and no ceiling check gave a proposal from then on.
    auto needsBothCeilingLanes = [&](std::size_t upper)
    {
      return replicas == 1uz && adaptiveCeiling && !ceilingFinalized &&
             upper > ceilingAnchor(*nitrogenBETFillingCeiling) && completedCycles < ceilingPairDeadline(*this);
    };
    // A passed window can donate an entire boundary replica group to its
    // struggling neighbour while retaining the configured minimum. Keeping
    // slots in window order preserves the exchange lanes and checkpoint IDs.
    if (!sharedBias && adaptiveWalkers && completedCycles + windowTestCycles < numberOfEquilibrationCycles)
    {
      for (std::size_t target = start; target < end; target += replicas)
      {
        const auto& m = systems[target].tmmc;
        if (m.maxMacrostate - m.minMacrostate < 4uz ||
            (target > start && sameWindow(target - replicas, target)) ||
            (target + replicas < end && sameWindow(target, target + replicas)))
          continue;
        const auto tests = std::span(windowTravelTests).subspan(target, replicas);
        if (!std::ranges::any_of(tests, [](const auto& test) { return !test.passed && test.failedTests > 0uz; }))
          continue;
        auto canDonate = [&](std::size_t group, std::size_t neighbour)
        {
          return sameWindow(group, neighbour) &&
                 std::ranges::all_of(std::span(windowTravelTests).subspan(std::min(group, neighbour), 2uz * replicas),
                                     &WindowTravelTest::passed);
        };
        // (a tail window that still needs both of its ceiling estimates gives a group away only
        // when two stay behind)
        auto keepsItsLanes = [&](std::size_t group, std::size_t neighbour, bool third)
        {
          return !needsBothCeilingLanes(systems[group].tmmc.maxMacrostate) ||
                 (third && sameWindow(neighbour, group < neighbour ? neighbour + replicas : neighbour - replicas));
        };
        std::size_t donor;
        if (target >= start + 2uz * replicas && canDonate(target - replicas, target - 2uz * replicas) &&
            keepsItsLanes(target - replicas, target - 2uz * replicas, target >= start + 3uz * replicas))
          donor = target - replicas;
        else if (target + 2uz * replicas < end && canDonate(target + replicas, target + 2uz * replicas) &&
                 keepsItsLanes(target + replicas, target + 2uz * replicas, target + 3uz * replicas < end))
          donor = target + replicas;
        else
          continue;
        previousCeilingProposal = 0uz;
        for (std::size_t lane = 0; lane < replicas; ++lane)
        {
          const auto id = donor + lane;
          auto& destination = systems[id];
          const auto filename = destination.tmmc.statisticsFileName;
          destination = systems[target + lane];
          destination.tmmc.statisticsFileName = filename;
          destination.tmmc.clearStatisticsKeepBias();
          std::ranges::fill(destination.tmmc.wangLandauHistogram, 0.0);
          destination.tmmc.wangLandauVisits = 0uz;
          windowTravelTests[id] = {};
          walkerJsons[id]["window"] = {m.minMacrostate, m.maxMacrostate};
        }
        outputJson["output"]["tmmc"]["walkerTransfers"].push_back(
            {{"cycle", completedCycles}, {"firstWalker", donor}, {"replicas", replicas},
             {"target", target}, {"window", {m.minMacrostate, m.maxMacrostate}}});
      }
    }
    // A leaf consists of consecutive replica groups with identical bounds.
    // These bounds are checkpointed with the walkers, including after a split.
    for (std::size_t first = walkerIndex(t, 0uz), next; first < end; first = next)
    {
      const auto lo = systems[first].tmmc.minMacrostate;
      const auto hi = systems[first].tmmc.maxMacrostate;
      next = first + replicas;
      while (next < end && systems[next].tmmc.minMacrostate == lo && systems[next].tmmc.maxMacrostate == hi)
        next += replicas;
      const auto groups = (next - first) / replicas;
      if (groups < 2uz || hi - lo < 4uz) continue;

      if (sharedBias)
      {
        // Preserve both ceiling lanes until the tail is stable or the
        // last scheduled ceiling check has passed.
        if (hi - lo < groups + 2uz) continue;
        const auto scheduled = numberOfEquilibrationCycles / (groups >= 4uz ? 8uz : 4uz);
        const auto deadline = hybridTM ? std::min(scheduled, groups >= 4uz ? 10000uz : 20000uz) : scheduled;
        if (completedCycles < deadline)
        {
          if (!hybridTM || t >= previousSharedMass.size()) continue;
          const auto bins = systems[first].tmmc.lambdaBinCount();
          const auto offset = (lo - minMacrostate) * bins;
          const auto count = (hi - lo) * bins;
          const auto support = std::span(previousSharedMass[t]);
          if (offset + count > support.size() ||
              !std::ranges::all_of(support.subspan(offset, count), [](double x) { return x >= reliableMass; }))
            continue;
        }
        if (adaptiveCeiling && !ceilingFinalized && groups < 4uz && hi > ceilingAnchor(*nitrogenBETFillingCeiling) &&
            completedCycles < ceilingPairDeadline(*this))
          continue;
      }
      else
      {
        bool slow = false;
        for (std::size_t id = first; id < next; ++id)
        {
          const auto& test = windowTravelTests[id];
          const auto sampled = systems[id].tmmc.numberOfSteps / numberOfStepsPerCycle;
          const bool stalled = test.failedTests > 0uz && !test.biasHeld && test.crossings == 0uz;
          const bool overdue = completedCycles >= numberOfEquilibrationCycles / 4uz &&
                               sampled >= std::min(windowTestCycles, numberOfEquilibrationCycles / 8uz);
          slow |= !test.passed && (stalled || test.failedTests >= 2uz || overdue);
        }
        if (!slow) continue;
      }

      // Partition the current configurations by (N, bin). A walker at the
      // upper wall of its new window must be decoupled. Move the cut to
      // accommodate the configurations without widening the overlap.
      auto state = [&](std::size_t id)
      {
        const auto& system = systems[id];
        const auto component = system.tmmcComponent();
        return std::pair{system.numberOfIntegerMoleculesPerComponent[component],
                         system.tmmc.lambdaChain() ? system.components[component].lambdaGC.currentBin : 0uz};
      };
      std::vector<std::size_t> order(next - first);
      std::iota(order.begin(), order.end(), first);
      std::stable_sort(order.begin(), order.end(), [&](auto a, auto b) { return state(a) < state(b); });
      const auto cost = windowCosts(std::span(systems).subspan(first, next - first), lo, hi);
      // Compare work per group, counting the two shared increments on both
      // sides. Track a second choice unconstrained by current configurations.
      struct Split
      {
        std::size_t left{}, cut{}, preferred{};
        double work{std::numeric_limits<double>::max()};
      };
      Split feasible, planned;
      const bool keepPairs = (sharedBias && adaptiveCeiling && !ceilingFinalized &&
                              hi > ceilingAnchor(*nitrogenBETFillingCeiling) &&
                              completedCycles < ceilingPairDeadline(*this)) ||
                             needsBothCeilingLanes(hi);
      for (std::size_t left = 1; left < groups; ++left)
      {
        if (!adaptiveWalkers && left != groups / 2uz) continue;
        // A singleton in the tail would remove one even/odd ceiling lane.
        if (keepPairs && (left < 2uz || groups - left < 2uz)) continue;
        const auto leftWidth = sharedBias ? left + 2uz : 3uz;
        const auto rightWidth = sharedBias ? groups - left + 2uz : 3uz;
        if (hi - lo + 2uz < leftWidth + rightWidth) continue;
        const auto minCut = lo + leftWidth;
        const auto maxCut = hi - rightWidth + 2uz;
        auto preferred = lo + windowSplitOffset(cost, left, groups);
        if (!sharedBias)
        {
          const auto margin = std::max(2uz, (hi - lo) / 4uz);
          preferred = std::clamp(preferred, lo + margin, hi - margin);
        }
        auto consider = [&](Split& choice, std::size_t earliest, std::size_t latest)
        {
          if (earliest > latest) return;
          const auto cut = std::clamp(preferred + 1uz, earliest, latest);
          const double lower = cost[cut - lo - 1uz];
          const double upper = cost.back() - cost[cut - lo - 3uz];
          const double work = std::max(lower / static_cast<double>(left), upper / static_cast<double>(groups - left));
          if (work < choice.work || (work == choice.work && left == groups / 2uz))
            choice = {left, cut, preferred, work};
        };
        consider(planned, minCut, maxCut);
        const auto n = left * replicas;
        const auto [lowerN, lowerBin] = state(order[n - 1uz]);
        const auto upperWall = state(order[n]).first;
        consider(feasible, std::max(minCut, lowerN + (lowerBin != 0uz)), std::min(maxCut, upperWall + 2uz));
      }
      // A clustered parent can force a very costly partition. Only replace
      // the feasible split once every displaced configuration is ready.
      std::size_t prepared = 0;
      if (hybridTM && hi - lo >= 16uz && planned.left && feasible.work > 1.2 * planned.work)
      {
        struct Placement
        {
          std::size_t id;
          System system;
          RandomNumber rng;
        };
        std::vector<Placement> placements;
        bool ready = true;
        for (std::size_t i = 0; i < order.size(); ++i)
        {
          const auto id = order[i];
          const auto [n, k] = state(id);
          const auto range = i < planned.left * replicas ? WindowRange{lo, planned.cut}
                                                         : WindowRange{planned.cut - 2uz, hi};
          if (n >= range.lo && n + (k != 0uz) <= range.hi) continue;
          auto& candidate = placements.emplace_back(id, systems[id], randoms[id]);
          if (!placeInWindow(candidate.system, candidate.rng, range))
          {
            ready = false;
            break;
          }
        }
        if (ready)
        {
          prepared = placements.size();
          for (auto& [id, candidate, rng] : placements)
          {
            systems[id] = std::move(candidate);
            randoms[id] = std::move(rng);
          }
          feasible = planned;
        }
      }
      const auto count = feasible.left * replicas;
      const auto lowerEnd = feasible.cut;
      const auto preferred = feasible.preferred;
      if (!count) continue;
      const auto upperStart = lowerEnd - 2uz;
      previousCeilingProposal = 0uz;
      if (sharedBias && adaptiveCeiling && hi > ceilingAnchor(*nitrogenBETFillingCeiling))
      {
        // A split discards the parent's transition rows. Old observations
        // cannot confirm a trend in the rebuilt pool.
        stableCeilingChecks = unsafeCeilingChecks = 0uz;
        lastCeilingProbability = -1.0;
        lastCeilingMass = 0.0;
      }
      // The next two pooled measurements must use the children's own
      // statistics. Adjacent windows outside this range retain their history.
      if (sharedBias && !previousSharedMass.empty() && !previousSharedMass[t].empty())
      {
        const auto bins = systems[first].tmmc.lambdaBinCount();
        auto history = std::span(previousSharedMass[t]).subspan((lo - minMacrostate) * bins, (hi - lo) * bins);
        std::ranges::fill(history, 0.0);
      }

      // Move only configurations on the wrong side of the partition. This
      // is equilibration, and the children start fresh tests and statistics.
      std::size_t upper = count;
      for (std::size_t i = 0; i < count; ++i)
      {
        if (order[i] < first + count) continue;
        while (order[upper] >= first + count) ++upper;
        auto& a = systems[order[i]];
        auto& b = systems[order[upper++]];
        a.exchangeConfiguration(b);
        a.rebuildConfigurationDerivedState();
        b.rebuildConfigurationDerivedState();
      }
      for (std::size_t id = first; id < next; ++id)
      {
        auto& m = systems[id].tmmc;
        const auto bias = m.bias;
        m.minMacrostate = id < first + count ? lo : upperStart;
        m.maxMacrostate = id < first + count ? lowerEnd : hi;
        const auto offset = (m.minMacrostate - lo) * m.lambdaBinCount();
        m.initialize();
        // A child only removes states. Keep the parent's annealed step
        // and bias, but measure flatness and travel on the new bounds.
        if (sharedBias) m.currentLambdaBin = state(id).second;
        if ((adaptiveCeiling || sharedBias || localFugacity || !m.directCBMC.empty()) && m.lambdaChain())
          m.lambdaAttempts.assign(m.cmatrix.size(), double3{});
        std::copy_n(bias.begin() + static_cast<std::ptrdiff_t>(offset), m.bias.size(), m.bias.begin());
        m.clearStatisticsKeepBias();
        windowTravelTests[id] = {};
        walkerJsons[id]["window"] = {m.minMacrostate, m.maxMacrostate};
        std::print(walkerStreams[id], "Equilibration cycle {}: window reduced to [{}, {}]\n", completedCycles,
                   m.minMacrostate, m.maxMacrostate);
      }
      outputJson["output"]["tmmc"]["windowSplits"].push_back({{"temperature", temperatures[t]},
                                                              {"cycle", completedCycles},
                                                              {"parent", {lo, hi}},
                                                              {"preferredCut", preferred},
                                                              {"preparedWalkers", prepared},
                                                              {"children", {{lo, lowerEnd}, {upperStart, hi}}},
                                                              {"walkers", {count, next - first - count}}});
      std::print(stream, "Equilibration cycle {} at {} K: split [{}, {}] into [{}, {}] and [{}, {}]\n", completedCycles,
                 temperatures[t], lo, hi, lo, lowerEnd, upperStart, hi);
    }
  }
}

namespace
{
// Estimate the difficulty of a lambda hop from the geometric mean of the
// two unbiased, row-normalized transition probabilities. Measure at each
// loading before averaging: opposite slopes at different N must not cancel.
// The final link changes N and is not a spacing that can be adjusted.
std::vector<double> lambdaIntervalCosts(const std::vector<double3>& rows, std::size_t bins)
{
  std::vector<double> costs(bins - 1uz);
  std::vector<std::size_t> samples(bins - 1uz);
  for (std::size_t start = 0; start + bins < rows.size(); start += bins)
    for (std::size_t k = 0; k + 1uz < bins; ++k)
    {
      const auto& left = rows[start + k];
      const auto& right = rows[start + k + 1uz];
      const double a = rowTotal(left);
      const double b = rowTotal(right);
      if (std::min(a, b) < 32.0) continue;
      // Symmetric +/- proposals give 1/2 for a completely free hop.
      // Ignore small deviations consistent with random proposal direction.
      const double overlap = 2.0 * std::sqrt((left.z / a) * (right.x / b));
      const double noise = std::sqrt(1.0 / a + 1.0 / b);
      const double penalty = std::max(0.0, -std::log(std::max(overlap, 1e-4)) - noise);
      // With full coverage the top decile carries roughly half the
      // weight. An empty dense row never masquerades as a bottleneck.
      const auto weight = start / bins >= ((rows.size() - 1uz) / bins) * 9uz / 10uz ? 9uz : 1uz;
      costs[k] += static_cast<double>(weight) * std::sqrt(0.04 + penalty);
      samples[k] += weight;
    }
  double total = 0.0;
  std::size_t measured = 0uz;
  for (std::size_t k = 0; k < costs.size(); ++k)
    if (samples[k] != 0uz)
    {
      costs[k] /= static_cast<double>(samples[k]);
      total += costs[k];
      ++measured;
    }
  if (measured < 2uz || measured * 2uz < costs.size()) return {};
  for (std::size_t k = 0; k < costs.size(); ++k)
    if (samples[k] == 0uz) costs[k] = total / static_cast<double>(measured);
  return costs;
}
}  // namespace

void ParallelTMMC::refineLambdaGrid(std::size_t completedCycles)
{
  if (!optimizeLambda || simulationStage != SimulationStage::Equilibration) return;
  const auto bins = systems.front().tmmc.lambdaBinCount();
  if (bins < 3uz) return;
  for (std::size_t t = 0; t < numberOfTemperatures; ++t)
  {
    const auto first = walkerIndex(t, 0uz);
    const auto end = first + walkersPerTemperature();
    const auto& reference = systems[first];
    const bool vdwOnly = vdwOnlyProbe(reference);
    const auto delta = reference.components[reference.tmmcComponent()].lambdaGC.delta;
    std::vector<double3> rows((maxMacrostate - minMacrostate) * bins + 1uz);
    for (std::size_t id = first; id < end; ++id)
    {
      const auto& matrix = systems[id].tmmc;
      const auto start = (matrix.minMacrostate - minMacrostate) * bins;
      for (std::size_t i = 0; i < matrix.cmatrix.size(); ++i) rows[start + i] += matrix.cmatrix[i];
    }
    const auto costs = lambdaIntervalCosts(rows, bins);
    if (costs.empty()) continue;

    // Equalize cumulative cost with a damped update. Limit displacement to
    // 0.35 of a neighbouring interval so adjacent grid points cannot cross.
    std::vector<double> cumulative(bins);
    std::partial_sum(costs.begin(), costs.end(), cumulative.begin() + 1);
    std::vector<double> grid(bins), shift(bins);
    grid.back() = 1.0;
    double largest = 0.0;
    for (std::size_t k = 1; k + 1uz < bins; ++k)
    {
      const double target = cumulative.back() * static_cast<double>(k) / static_cast<double>(bins - 1uz);
      const auto pos = std::upper_bound(cumulative.begin(), cumulative.end(), target);
      const auto j = static_cast<std::size_t>(pos - cumulative.begin()) - 1uz;
      const double desired = static_cast<double>(j) + (target - cumulative[j]) / costs[j];
      shift[k] = std::clamp(0.5 * (desired - static_cast<double>(k)), -0.35, 0.35);
      const double x = reference.tmmc.coupling(k, delta);
      if (vdwOnly && bins == 6uz && k + 2uz == bins)
      {
        // Constrain the actual interpolation fraction so the transferred
        // bias and the new physical grid describe the same displacement.
        const double current = Scaling::scalingVDW(x);
        const double left = Scaling::scalingVDW(reference.tmmc.coupling(k - 1uz, delta));
        // The short final interval can transfer the bottleneck one bin
        // earlier. Let the measured costs decide which side needs room.
        const double minimum = costs[k - 1uz] > costs[k] ? 0.75 : 0.90;
        auto displacement = [&](double targetCoupling)
        {
          const double width = targetCoupling < current ? current - left : 1.0 - current;
          return std::clamp((targetCoupling - current) / width, -0.35, 0.35);
        };
        shift[k] = std::clamp(shift[k], displacement(minimum), displacement(0.95));
      }
      largest = std::max(largest, std::abs(shift[k]));
      const double y = reference.tmmc.coupling(shift[k] < 0 ? k - 1uz : k + 1uz, delta);
      const double fraction = std::abs(shift[k]);
      grid[k] = vdwOnly ? lambdaForVDW(std::lerp(Scaling::scalingVDW(x), Scaling::scalingVDW(y), fraction))
                        : std::lerp(x, y, fraction);
    }
    if (largest < 0.02) continue;

    if (!previousSharedIncrements.empty()) previousSharedIncrements[t].clear();
    if (!previousSharedMass.empty()) previousSharedMass[t].clear();
    if (t < retainedLinks.size()) retainedLinks[t].clear();
    stableCeilingChecks = unsafeCeilingChecks = 0uz;
    lastCeilingProbability = -1.0;
    lastCeilingMass = 0.0;
    // A common grid per temperature keeps exchanges and row pooling valid.
    // Interpolate each walker's own log bias within each N. The endpoints,
    // including the lone top state (maxN,0), never move.
    for (std::size_t id = first; id < end; ++id)
    {
      auto& system = systems[id];
      auto& m = system.tmmc;
      auto bias = m.bias;
      for (std::size_t start = 0; start + bins < bias.size(); start += bins)
        for (std::size_t k = 1; k + 1uz < bins; ++k)
        {
          const auto i = start + k;
          bias[i] = std::lerp(m.bias[i], m.bias[shift[k] < 0 ? i - 1uz : i + 1uz], std::abs(shift[k]));
        }
      m.lambdaGrid = grid;
      m.initialize();
      if (adaptiveCeiling || sharedBias || localFugacity || !m.directCBMC.empty())
      {
        previousCeilingProposal = 0uz;
        m.lambdaAttempts.assign(m.cmatrix.size(), double3{});
      }
      m.bias = std::move(bias);
      m.clearStatisticsKeepBias();
      m.wangLandauFactor = std::max(m.wangLandauFactor, 1.0 / 64.0);
      if (!windowTravelTests.empty()) windowTravelTests[id] = {};

      const auto component = system.tmmcComponent();
      const auto current = system.components[component].lambdaGC.currentBin;
      m.currentLambdaBin = current;
      const bool changed = current != 0uz && current + 1uz != bins;
      if (changed)
      {
        const auto molecule = system.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, component);
        for (Atom& atom : system.spanOfMolecule(component, molecule)) atom.setScaling(grid[current]);
        system.invalidateCellList();
      }
      // Restarting recomputes the Ewald sums. Refresh those for endpoint
      // walkers too so later grid decisions see the same numerical starting point.
      if (changed || !vdwOnly) system.rebuildConfigurationDerivedState();
    }
    outputJson["output"]["tmmc"]["lambdaUpdates"].push_back(
        {{"cycle", completedCycles}, {"temperature", temperatures[t]}, {"costs", costs}, {"grid", grid}});
    std::print(stream, "Equilibration cycle {} at {} K: adjusted lambda grid {}\n", completedCycles, temperatures[t],
               nlohmann::json(grid).dump());
  }
}

static bool monitorsCeiling(const ParallelTMMC& driver, std::size_t id)
{
  return driver.adaptiveCeiling && driver.ceilingFinalized &&
         driver.systems[id].tmmc.maxMacrostate == driver.maxMacrostate;
}

namespace
{
bool sameBounds(const TransitionMatrix& a, const TransitionMatrix& b)
{
  return a.minMacrostate == b.minMacrostate && a.maxMacrostate == b.maxMacrostate;
}

// A zero-crossing timeout can send the target back to exploration. Keep mixing
// throughout that recovery, then leave the entire frozen test independent.
bool canDonate(const ParallelTMMC& driver, std::size_t donor, std::size_t target)
{
  const auto& test = driver.windowTravelTests[target];
  if (test.passed || test.biasHeld || !(test.refining || test.failedTests)) return false;
  const auto& a = driver.systems[donor].tmmc;
  const auto& b = driver.systems[target].tmmc;
  return !sameBounds(a, b) && a.minMacrostate <= b.maxMacrostate && b.minMacrostate <= a.maxMacrostate;
}
}  // namespace

std::size_t ParallelTMMC::windowExchangeInterval(SimulationStage stage) const
{
  if (stage == SimulationStage::Production) return swapEvery;
  // Mix configurations while both neighbours are free to exchange between frozen tests.
  if (stage == SimulationStage::Equilibration && automaticEquilibration && hybridTM)
    return std::min(swapEvery, 50uz);
  return 0uz;
}

void ParallelTMMC::exchangeWindows(std::size_t completedCycles)
{
  // Disjoint even and odd pairs in the same temperature and replica lane.
  // Exchange only configurations. Neither collection matrix sees these proposals.
  const auto interval = windowExchangeInterval(simulationStage);
  if (!interval || !completedCycles || completedCycles % interval) return;
  const std::size_t parity = (completedCycles / interval - 1uz) % 2uz;
  for (std::size_t t = 0; t < numberOfTemperatures; ++t)
    for (std::size_t w = parity; w + 1uz < numberOfWindows; w += 2uz)
      for (std::size_t r = 0; r < minimumWalkersPerWindow; ++r)
      {
        const auto a = walkerIndex(t, w * minimumWalkersPerWindow + r);
        const auto b = a + minimumWalkersPerWindow;
        const bool equilibrating = simulationStage == SimulationStage::Equilibration;
        if (!equilibrating && !activeWalkers.empty() && (!activeWalkers[a] || !activeWalkers[b])) continue;
        // Identical unsplit parents already sample the same range. Preserve
        // their independent trajectories and the meaning of the crossing test.
        if (sameBounds(systems[a].tmmc, systems[b].tmmc)) continue;
        if (equilibrating)
        {
          const auto& lower = windowTravelTests[a];
          const auto& upper = windowTravelTests[b];
          if ((lower.biasHeld && !lower.passed) || (upper.biasHeld && !upper.passed)) continue;
          if (lower.passed && !canDonate(*this, a, b)) continue;
          if (upper.passed && !monitorsCeiling(*this, b) && !canDonate(*this, b, a)) continue;
        }
        ++(equilibrating ? equilibrationExchangeAttempts : exchangeAttempts);
        if (MC_Moves::ParallelTemperingSwap(randoms[a], systems[a], systems[b], true))
        {
          ++(equilibrating ? equilibrationExchangeAccepted : exchangeAccepted);
          if (equilibrating)
            for (auto id : {a, b})
              if (!windowTravelTests[id].passed) windowTravelTests[id].lastEnd = WindowTravelTest::End::None;
          if (!fractionalTraces.empty())
          {
            recordFractionalState(a, 0);
            recordFractionalState(b, 0);
          }
          // A jump supplied by a neighbour is not a traversal by this walker.
          if (!productionTravel.empty())
            productionTravel[a].lastEnd = productionTravel[b].lastEnd = WindowTravelTest::End::None;
        }
      }
}

namespace
{
double tmmcFugacity(const System& system, std::size_t temperatureCount, double pressurePa, bool vaporRoot,
                    bool* liquid = nullptr)
{
  const auto id = system.tmmcComponent();
  const auto& component = system.components[id];
  double coefficient = component.fugacityCoefficient.value_or(1.0);
  // A given coefficient is kept on a single temperature and for a component without critical
  // constants; every other one is computed at this pressure. (A component without critical
  // constants used to keep its coefficient whether it was given or not. With the single swappable
  // component of this driver that is the ideal gas's one at every pressure, so the two agree; the
  // test is on what was given so that it stays right if a second fluid component is ever let in.)
  const bool keepsGivenCoefficient =
      component.fugacityCoefficientGiven &&
      (temperatureCount == 1uz ||
       !EquationOfState::hasCriticalConstants(component.criticalTemperature, component.criticalPressure));
  if (!keepsGivenCoefficient)
  {
    // (the driver takes one swappable component, so that there is no pair-swap partner here, whose fraction the
    // mixture would count twice: see EquationOfState::computeComponentFluidProperties)
    std::vector<EquationOfState::FluidInput> fluid;
    for (const auto& c : system.components)
      fluid.push_back({c.criticalTemperature, c.criticalPressure, c.acentricFactor, c.molFraction, c.swappable});
    const auto results = EquationOfState::computeFluidProperties(system.temperature, pressurePa, fluid,
                                                                 EquationOfState::Type::PengRobinson,
                                                                 EquationOfState::MixingRules::VanDerWaals, vaporRoot);
    coefficient = results[id].fugacityCoefficient.value_or(1.0);
    if (liquid) *liquid = results[id].fluidState == EquationOfState::FluidState::Liquid;
  }
  return component.molFraction * coefficient * pressurePa / Units::PressureConversionFactor;
}

// Invert a Henry-constrained filling curve at each half-integer occupancy.
// All quantities refer to the full simulation cell. The extrapolated tail is
// deliberately bounded and never enters a measured transition count.
void seedHybridBias(ParallelTMMC& driver)
{
  if (!driver.hybridTM || driver.numberOfTemperatures != 1uz || !driver.nitrogenBETPressurePlan ||
      !driver.nitrogenBETFillingCeiling || !driver.systems.front().framework) return;
  const auto& system = driver.systems.front();
  const auto& scout = *driver.nitrogenBETFillingCeiling;
  const auto cells = system.framework->numberOfUnitCells;
  const double henry = driver.nitrogenBETPressurePlan->henryCoefficientPerCell *
                       static_cast<double>(cells.x * cells.y * cells.z);
  const auto& component = system.components[system.tmmcComponent()];
  const double reference = system.pressure * component.molFraction * component.fugacityCoefficient.value_or(1.0);
  const double p0 = scout.saturationPressure;
  if (!(henry > 0.0 && reference > 0.0 && p0 > 0.0 && scout.meanOccupancy > 0.0)) return;
  const auto fit =
      fitNitrogenBETPreIsotherm(henry, scout.meanOccupancy, static_cast<double>(scout.gurvichCap), driver.seedProbes);
  driver.outputJson["initialization"]["seedModel"] = fit.selectionReason;
  const double f0 = tmmcFugacity(system, 1uz, p0, driver.vaporRoot);
  if (!(f0 > 0.0)) return;
  std::vector<double> slopes(driver.maxMacrostate);
  const auto plateau = nitrogenBETPreIsothermLoadingPerCell(fit, p0);
  for (std::size_t n = 0; n < slopes.size(); ++n)
  {
    const double target = static_cast<double>(n) + 0.5;
    double slope = std::log(f0 / reference) + std::min(4.0, (target - plateau) /
                                                     std::max(1.0, scout.standardDeviation * scout.standardDeviation));
    if (target < plateau)
    {
      double lo = 0.0, hi = p0;
      for (int step = 0; step < 64; ++step)
      {
        const double p = std::midpoint(lo, hi);
        if (nitrogenBETPreIsothermLoadingPerCell(fit, p) < target) lo = p;
        else hi = p;
      }
      slope = std::log(tmmcFugacity(system, 1uz, hi, driver.vaporRoot) / reference);
    }
    slopes[n] = std::clamp(slope, -16.0, 16.0);
  }
  for (auto& walker : driver.systems)
  {
    auto& m = walker.tmmc;
    const auto bins = m.lambdaBinCount();
    m.bias.front() = 0.0;
    for (std::size_t j = 1; j < m.bias.size(); ++j)
      m.bias[j] = m.bias[j - 1uz] + slopes[m.minMacrostate + (j - 1uz) / bins] / static_cast<double>(bins);
    const double largest = std::ranges::max(m.bias);
    for (auto& b : m.bias) b -= largest;
  }
  driver.outputJson["initialization"]["seedLogBiasIncrements"] = slopes;
}

bool connected(const std::vector<double>& logPi)
{
  return std::ranges::all_of(logPi, [](double x) { return x > -1e299; });
}

// Equilibrium mean and probability of occupying the ceiling. Only for a connected chain.
std::pair<double, double> meanAndCeiling(const std::vector<double>& logPi, double delta, std::size_t lowest,
                                         std::span<double> probabilities = {})
{
  double maximum = logPi.front();
  for (std::size_t i = 1; i < logPi.size(); ++i) maximum = std::max(maximum, logPi[i] + static_cast<double>(i) * delta);
  double sum = 0.0, moment = 0.0, weight = 0.0;
  for (std::size_t i = 0; i < logPi.size(); ++i)
  {
    weight = std::exp(logPi[i] + static_cast<double>(i) * delta - maximum);
    if (!probabilities.empty()) probabilities[i] = weight;
    sum += weight;
    moment += static_cast<double>(lowest + i) * weight;
  }
  for (double& probability : probabilities) probability /= sum;
  return {moment / sum, weight / sum};
}
}  // namespace

// The loadings over which the tail beyond a range is summed with the ratio of its last step, and the least that an
// extension may add.
constexpr std::size_t ceilingExtension = 4uz;

// The standard deviations of the loading between its mean and the end of the range, as for the range of the scouts.
constexpr double ceilingSpreads = 5.0;

// The standard deviation of the loading at the highest fugacity, at most that of P0, for which the measured range
// holds the mean loading and 'ceilingSpreads' standard deviations. The end of a range that is too short does not
// change this spread, while at P0 it cuts the distribution off.
static double heldSpread(std::span<const double> slopes)
{
  if (slopes.empty()) return 0.0;
  std::vector<double> logWeights(slopes.size() + 1uz);
  double steepest = 0.0;
  for (std::size_t i = 0; i < slopes.size(); ++i)
  {
    if (!isFiniteValue(slopes[i]) || slopes[i] <= -1e299) return 0.0;
    logWeights[i + 1uz] = logWeights[i] + slopes[i];
    steepest = std::max(steepest, slopes[i]);
  }
  const auto moments = [&](double shift)
  {
    double peak = logWeights.front();
    for (std::size_t i = 0; i < logWeights.size(); ++i)
      peak = std::max(peak, logWeights[i] + static_cast<double>(i) * shift);
    double sum = 0.0, first = 0.0, second = 0.0;
    for (std::size_t i = 0; i < logWeights.size(); ++i)
    {
      const double n = static_cast<double>(i);
      const double weight = std::exp(logWeights[i] + n * shift - peak);
      sum += weight, first += n * weight, second += n * n * weight;
    }
    const double mean = first / sum;
    return std::pair{mean, std::sqrt(std::max(0.0, second / sum - mean * mean))};
  };
  const auto held = [&](const std::pair<double, double>& m)
  { return m.first + ceilingSpreads * m.second <= static_cast<double>(slopes.size()); };
  auto best = moments(0.0);
  if (held(best)) return best.second;
  // (at the lower end every loading is far less probable than the one before)
  double low = -(steepest + 50.0), high = 0.0;
  best = moments(low);
  if (!held(best)) return 0.0;
  for (int i = 0; i < 60; ++i)
  {
    const double middle = 0.5 * (low + high);
    if (const auto m = moments(middle); held(m))
      low = middle, best = m;
    else
      high = middle;
  }
  return best.second;
}

// The slope of the logarithm of the distribution at the end of a range: the middle one of the last steps, and the
// flatter of the last two when there are no more, so that a step that came out too steep cannot hide the tail. The
// number of steps is the spread of the loading. In a full pore the slope changes with every loading, and the last two
// tell it. On a multilayer it hardly changes over twenty, while the error of each step is as large as the slope
// itself: from two of them a model that needs 227 molecules asked for 210 to 235 in successive checks.
static double tailSlope(std::span<const double> slopes, std::size_t stretch)
{
  std::vector<double> last(slopes.end() - static_cast<std::ptrdiff_t>(stretch), slopes.end());
  const auto middle = last.begin() + static_cast<std::ptrdiff_t>(stretch / 2uz);
  std::ranges::nth_element(last, middle);
  return *middle;
}

// The most loadings that the next extension may add. The first may add as many as the spread of independent molecules,
// the square root of their number: what a few loadings are to a range depends on its size. An extension that proved too
// short is followed by one of at most twice its length. A range that starts far too low then takes a few extensions
// and not dozens. Each of them restarts the tests of the last windows and waits until the bias of the new last window
// is stable. For CFCMC of argon in MWF at 87 K the scout ended at 598 atoms, while WHAM has up to 616 at P0. The range
// grew ten times by at most four, every 55,000 to 110,000 cycles, and was at 628 atoms after 695,000 cycles. With
// steps of 4, 8 and 16 CBMC still went from 599 to 603 atoms at cycle 165,000 and to 611 at 275,000, and asked for 627
// after that. On 25 model isotherms with a range that starts 4 % too low, the longer first step took the equilibration
// from 348,000 to 291,000 cycles on average, with 1.7 changes of the range and not 2.7. The measured tail decides how
// much of it is used, see ceilingGrowth.
static std::size_t longestExtension(const nlohmann::json& stats, std::size_t upper)
{
  const auto first =
      std::max(ceilingExtension, static_cast<std::size_t>(std::ceil(std::sqrt(static_cast<double>(upper)))));
  const auto updates = stats.find("ceilingUpdates");
  if (updates == stats.end() || updates->empty()) return first;
  const auto previous = updates->back().at("previous").get<std::size_t>();
  const auto maximum = updates->back().at("maximum").get<std::size_t>();
  return maximum > previous ? std::max(first, 2uz * (maximum - previous)) : first;
}

// The relative change of the mean loading when the range is extended once, by ceilingExtension loadings. On a stable
// part of the isotherm every further loading is less probable by the factor of the last step, see tailSlope. Where
// each loading is several times less probable than the one before, as in a full pore, these few loadings are all of the
// tail. A tail that does not decline has no sum, and the same loadings then say what it holds within reach.
static double missingLoading(double edge, double slope, double upper, double mean)
{
  if (!(mean > 0.0)) return 1.0;
  // (a step this high has no meaning beyond: every further loading would be the most probable one by far)
  const double ratio = std::exp(std::min(slope, 50.0));
  double tail = 0.0, moment = 0.0, weight = edge;
  for (std::size_t added = 1uz; added <= ceilingExtension; ++added)
  {
    weight *= ratio;
    tail += weight;
    moment += weight * (upper + static_cast<double>(added) - mean);
  }
  return std::min(1.0, moment / ((1.0 + tail) * mean));
}

// The same for a connected distribution at a fugacity that is shifted by delta.
static double missingLoading(const std::vector<double>& logPi, double delta, std::size_t lowest)
{
  const auto size = logPi.size();
  if (size < 2uz) return 1.0;
  const auto [mean, edge] = meanAndCeiling(logPi, delta, lowest);
  double slope = logPi[size - 1uz] - logPi[size - 2uz];
  if (size > 2uz) slope = std::max(slope, logPi[size - 2uz] - logPi[size - 3uz]);
  return missingLoading(edge, slope + delta, static_cast<double>(lowest + size - 1uz), mean);
}

// Whether a range misses too much of the loading, given the estimate of what it misses and the error of that estimate.
// More samples do not make a range larger, they only tell better what it misses, so that an estimate within its own
// error of the limit is no finding: for CBMC of argon in FAU that error is larger than the limit itself after 590,000
// cycles. Production and the report of the isotherm share the test. The report compared without the error, and warned
// about a range on which production had just finished without objection: 0.015 +/- 0.084 % against a limit of 0.01 %
// for argon in FAU with 131 atoms.
static bool missesLoading(double missing, double error, double limit) { return missing - error > limit; }

// How much steeper the tail gets with every loading, if it is that of a Gaussian: minus the inverse of the variance. The
// range cuts the Gaussian off, and its mean is that of the part below the end. With z the distance of the end from the
// whole mean in standard deviations, the slope at the end is -z / sigma, and the distance of the end from the mean of
// the part is sigma * (z + phi(z) / Phi(z)). That grows with sigma, so that the two give one sigma. Taking the mean of
// the part for that of the whole makes a tail too long: a model that needs 226 molecules went to 272 and did not
// finish its equilibration.
static double tailSteepening(double slope, double distance)
{
  if (!(slope < 0.0) || !(distance > 0.0)) return 0.0;
  const auto reach = [&](double sigma)
  {
    const double z = -slope * sigma;
    const double density = std::exp(-0.5 * z * z) / std::sqrt(2.0 * std::numbers::pi);
    return sigma * (z + density / (0.5 * std::erfc(-z / std::numbers::sqrt2)));
  };
  // (at z = 0 the distance is sigma * sqrt(2 / pi), and it is larger for every other tail that declines)
  double low = 0.0, high = distance * std::sqrt(0.5 * std::numbers::pi);
  for (int i = 0; i < 60; ++i)
  {
    const double middle = 0.5 * (low + high);
    (reach(middle) < distance ? low : high) = middle;
  }
  return high > 0.0 ? -1.0 / (high * high) : 0.0;
}

// The number of loadings to add to a range that misses too much of the loading: the smallest number that leaves less
// than the limit beyond the new end, with the same tail. All of that tail counts. In a full pore that is the next few
// loadings, but on a multilayer the next four are a small part of it. A model that needs 227 molecules then went to
// 198, 206, 217, 218 and 233, each after another 45,000 to 280,000 cycles. Always adding the most is
// too much for a full pore, where each loading costs a factor of ten and its insertions are accepted a few times in a
// million trials: argon in FAU went from 132 to 136 atoms and had to come back to 134.
// Beyond 'ceilingExtension' loadings the tail is taken to steepen as it did from the mean loading to the top, which
// is exact for a Gaussian. With one ratio for all loadings a long extension overshoots: a model with a Gaussian that
// needs 188 molecules went from 178 to 210, and took 150,000 cycles to come back.
static std::size_t ceilingGrowth(double edge, double slope, double upper, double mean, double limit,
                                 std::size_t longest)
{
  if (!(slope < 0.0) || !(mean > 0.0)) return longest;
  const double steepening = tailSteepening(slope, upper - mean);
  // the weight of every loading beyond the present end, until it no longer matters
  std::vector<double> weights;
  for (double weight = edge; weight > 1e-6 * limit && weights.size() < 100uz * longest;)
  {
    const double added = static_cast<double>(weights.size() + 1uz);
    const double bent = std::max(0.0, added - static_cast<double>(ceilingExtension));
    weight = edge * std::exp(added * slope + 0.5 * bent * (bent + 1.0) * steepening);
    weights.push_back(weight);
  }
  const double total = 1.0 + std::accumulate(weights.begin(), weights.end(), 0.0);
  double missed = 0.0;
  auto steps = weights.size();
  for (; steps > 0uz; --steps)
  {
    missed += weights[steps - 1uz] * (upper + static_cast<double>(steps) - mean);
    if (missed > limit * total * mean) break;
  }
  return std::clamp(steps, 1uz, longest);
}

// The ceiling decision is made at the largest requested fugacity. Ratios
// only need a connected high-N segment. Omitting lower states overestimates
// the probability at its upper edge, which is conservative for a contraction.
template <std::size_t lanes>
static std::optional<TMMCCeilingEstimate> estimateCeiling(std::size_t lower, std::size_t floor, std::size_t limit,
    const std::array<std::span<const double>, lanes>& slopes, double contractionLimit, double loadingLimit,
    std::size_t longest = ceilingExtension)
{
  static_assert(lanes == 1 || lanes == 2);
  const auto size = slopes.front().size();
  if (size < 3uz || lower > limit || size > limit - lower || floor > lower + size) return std::nullopt;
  const auto upper = lower + size;
  std::array<std::vector<double>, lanes> weights;
  std::array<double, lanes> totals{};
  double mean = 0.0;
  for (std::size_t lane = 0; lane < lanes; ++lane)
  {
    if (slopes[lane].size() != size) return std::nullopt;
    auto& w = weights[lane];
    w.push_back(0.0);
    for (double x : slopes[lane])
    {
      if (!isFiniteValue(x) || x <= -1e299 || !isFiniteValue(w.back() + x)) return std::nullopt;
      w.push_back(w.back() + x);
    }
    const double peak = std::ranges::max(w);
    for (std::size_t i = 0; i <= size; ++i)
    {
      w[i] = std::exp(w[i] - peak);
      totals[lane] += w[i];
    }
    for (std::size_t i = 0; i <= size; ++i) mean += static_cast<double>(lower + i) * w[i] / totals[lane] / lanes;
  }

  const double a = weights.front().back() / totals.front();
  const double b = weights.back().back() / totals.back();
  const auto stretch = std::clamp(
      static_cast<std::size_t>(std::min(heldSpread(slopes.front()), heldSpread(slopes.back()))), 2uz, size);
  const double flattest = std::max(tailSlope(slopes.front(), stretch), tailSlope(slopes.back(), stretch));
  const double end = static_cast<double>(upper);
  TMMCCeilingEstimate result{upper, std::max(a, b), 0.0, mean, missingLoading(std::max(a, b), flattest, end, mean)};
  // Both pools have to miss too much of the loading before the range grows.
  if (missingLoading(std::min(a, b), flattest, end, mean) > loadingLimit)
  {
    result.contractionStop = "growth";
    result.proposal +=
        std::min(ceilingGrowth(result.boundaryProbability, flattest, end, mean, loadingLimit, longest), limit - upper);
    return result;
  }

  // Walk inward only through a declining tail in every pool.
  // A second peak, even a small one, stops the search. Use the least
  // favourable measured ratio in the suffix. It has at least three links,
  // and those beyond the candidate count too: full pores can go from a
  // rising to a steeply falling distribution within one molecule.
  // Seed with a measured link. Infinity is not a valid sentinel under -ffast-math.
  double worst = slopes.front().back();
  for (std::size_t i = size; i >= 1uz && lower + i >= floor; --i)
  {
    for (auto k = std::min(i - 1uz, size - 3uz); k < size; ++k)
      worst = std::max({worst, slopes.front()[k], slopes.back()[k]});
    if (worst >= 0.0)
    {
      result.contractionStop = "nonDecliningTail";
      break;
    }
    const double edge = std::max(weights[0][i] / totals[0], weights.back()[i] / totals.back());
    // Conditional geometric extrapolation, not a bound on an unseen phase.
    const double tail = edge * std::exp(worst) / -std::expm1(worst);
    if (edge > contractionLimit || tail > contractionLimit)
    {
      result.contractionStop = edge > contractionLimit ? "edgeProbability" : "omittedMass";
      break;
    }
    result.proposal = lower + i;
    result.tailEstimate = tail;
    if (result.proposal == floor) result.contractionStop = "floor";
    for (std::size_t lane = 0; lane < lanes; ++lane) totals[lane] -= weights[lane][i];
  }
  return result;
}

TMMCLoadingPrecision tmmcLoadingPrecision(std::span<const TMMCIsothermPoint> isotherm, double windowLow,
                                          double windowHigh, double limit)
{
  TMMCLoadingPrecision result{.limit = limit};
  for (const auto& point : isotherm)
  {
    if (!point.valid || !(point.moleculesPerCell > 0.0)) continue;
    const double error = point.moleculesPerCellError / point.moleculesPerCell;
    auto& part = point.pressure < windowLow    ? result.below
                 : point.pressure > windowHigh ? result.above
                                               : result.inside;
    if (!(part.pressure > 0.0) || error > part.error) part = {error, point.pressure};
    if (!(error > limit)) continue;
    if (!result.numberAboveLimit++) result.lowestAboveLimit = result.highestAboveLimit = point.pressure;
    result.lowestAboveLimit = std::min(result.lowestAboveLimit, point.pressure);
    result.highestAboveLimit = std::max(result.highestAboveLimit, point.pressure);
  }
  return result;
}

TMMCPressureBand::Position TMMCPressureBand::position(double windowLow, double windowHigh) const
{
  if (high < windowLow) return Position::Below;
  if (low > windowHigh) return Position::Above;
  return Position::Inside;
}

std::vector<TMMCPressureBand> tmmcPressureBands(std::span<const double> pressures, std::span<const double> values,
                                                double limit)
{
  std::vector<TMMCPressureBand> bands;
  bool open = false;
  for (std::size_t i = 0; i < std::min(pressures.size(), values.size()); ++i)
  {
    if (!(values[i] > limit))
    {
      open = false;
      continue;
    }
    if (!open) bands.push_back({pressures[i], pressures[i]});
    bands.back().high = pressures[i];
    open = true;
  }
  return bands;
}

std::optional<TMMCCeilingEstimate> tmmcEstimateCeiling(std::size_t lower, std::size_t floor, std::size_t limit,
                                                       std::span<const double> first, std::span<const double> second,
                                                       double loadingLimit, std::size_t longest)
{
  return estimateCeiling(lower, floor, limit, std::array{first, second}, 0.5 * maxBoundaryProbability, loadingLimit,
                         longest);
}

void ParallelTMMC::prepareCeiling(const System& system)
{
  const auto& scout = *nitrogenBETFillingCeiling;
  const auto& plan = *nitrogenBETPressurePlan;
  const auto cells = system.framework->numberOfUnitCells;
  const double henry = plan.henryCoefficientPerCell * static_cast<double>(cells.x * cells.y * cells.z);
  const double p0 = scout.saturationPressure;
  if (!(henry > 0.0 && scout.meanOccupancy > 0.0 && maxMacrostate <= scout.gurvichCap)) return;

  // Henry's law and the measured saturation loading place a probe near
  // half filling. A second probe checks that the high-pressure branch
  // actually levels off. Never use a fitted Langmuir tail to discard states.
  if (!(plan.lowestPressure < 0.5 * p0)) return;
  const double knee = std::clamp(scout.meanOccupancy / henry, plan.lowestPressure, 0.5 * p0);
  const auto middle = scoutNitrogenBETOccupancy(system, knee, random.seed, std::min(betScoutMaximumCycles, 5000uz),
                                                false, vaporRoot, optimizeLambda);
  const auto high = scoutNitrogenBETOccupancy(system, 0.8 * p0, random.seed, betScoutMaximumCycles, false, vaporRoot,
                                              optimizeLambda);
  // Fit only an exploration prior. The plateau and ceiling decisions below
  // continue to use the original, unmodified occupancy observations.
  if (hybridTM && knee < 0.8 * p0)
  {
    seedProbes.clear();
    auto addProbe = [&](double pressure, const NitrogenBETScoutPoint& point)
    {
      if (!(point.meanOccupancy > 0.0 && point.meanOccupancy <= scout.meanOccupancy)) return;
      const double predicted = scout.meanOccupancy / (1.0 + scout.meanOccupancy / (henry * pressure));
      const double weight = point.converged ? 1.0 : 0.25;
      const double loading = std::lerp(predicted, point.meanOccupancy, weight);
      if (!seedProbes.empty() && loading <= seedProbes.back().moleculesPerCell) return;
      seedProbes.push_back({pressure, loading});
      outputJson["initialization"]["seedProbes"].push_back(
          {{"pressurePa", pressure}, {"observed", point.meanOccupancy}, {"weight", weight}, {"loading", loading}});
    };
    addProbe(knee, middle);
    const double bridge = std::sqrt(knee * (0.8 * p0));
    addProbe(bridge, scoutNitrogenBETOccupancy(system, bridge, random.seed, std::min(betScoutMaximumCycles, 5000uz),
                                               false, vaporRoot, optimizeLambda));
    addProbe(0.8 * p0, high);
  }
  applyCeilingScouts(middle, high);
  outputJson["initialization"]["ceilingScouts"]["pressuresPa"] = {knee, 0.8 * p0, p0};
}

void ParallelTMMC::applyCeilingScouts(const NitrogenBETScoutPoint& middle, const NitrogenBETScoutPoint& high)
{
  auto& scout = *nitrogenBETFillingCeiling;
  const double tolerance = std::max(1.0, 0.05 * scout.meanOccupancy);
  // A noisy intermediate loading can veto an inversion but cannot
  // establish a plateau. Require stability only near saturation.
  const bool agree = high.meanOccupancy > 0.0 && middle.meanOccupancy <= high.meanOccupancy + tolerance &&
                     std::abs(high.meanOccupancy - scout.meanOccupancy) <= tolerance;
  const bool plateau = high.converged && agree;
  // Early TMMC slopes can be too steep before packing relaxes. Keep the
  // scout fluctuation margin and three states beyond any empty-start peak.
  // Do not lower this floor once the tail has counts: for CFCMC of argon in
  // FAU the first steps put 131 atoms below 1e-6, the settled bias at 0.07.
  // Full pores, with a one-sided distribution, are left to 'closeCeiling'.
  const auto peak = std::max({scout.peakOccupancy, high.peakOccupancy, middle.peakOccupancy});
  ceilingFloor = std::min(maxMacrostate, std::max(peak + 3uz, static_cast<std::size_t>(
                                              std::ceil(scout.meanOccupancy + 5.0 * scout.standardDeviation))));
  // Scouts that disagree do not lock the range at its start: the loadings that they reached are the floor in every
  // case, and a contraction to it needs reliable counts, a scout from full pores and two checks. For CBMC of argon in
  // LAU the scout at P0 ended at 83 molecules and the one at 0.8 P0 at 90. The floor became the start of 152
  // molecules, where other runs needed 95 to 99, and no window started a test in 710,000 cycles.
  ceilingFloor = std::max(ceilingFloor, std::min(maxMacrostate, numberOfWindows + (sharedBias ? 2uz : 0uz)));
  ceilingLimit = scout.gurvichCap;
  // Only an adaptive run can grow back if a sharp plateau proves premature.
  // Reserve two more states above the floor and cover fluctuations at both
  // high pressures, instead of adding sqrt(peak) regardless of compressibility.
  // A scout that did not settle gives half as much again as it saw, for a range that has to be right at once. This one
  // can grow, and loadings that no pressure reaches cost far more than an extension: the walkers have to fill them
  // before the first check of the range. It starts with the margin of a settled scout above the highest peak.
  const auto original = maxMacrostate;
  const bool sharp =
      plateau && std::abs(high.meanOccupancy - scout.meanOccupancy) <= std::max(1.0, 0.02 * scout.meanOccupancy);
  if (sharp || !scout.converged)
  {
    const auto highMargin = static_cast<std::size_t>(std::ceil(high.meanOccupancy + 5.0 * high.standardDeviation));
    auto initial = std::max(ceilingFloor + 2uz, highMargin);
    if (!sharp)
    {
      const double seen = static_cast<double>(peak);
      initial = std::max(initial, static_cast<std::size_t>(std::ceil(seen + std::sqrt(seen) + 3.0)));
    }
    if (initial < maxMacrostate)
    {
      scout.maxMacrostate = maxMacrostate = numberOfStepsPerCycle = initial;
      setInitialWindowBoundaries();
      for (std::size_t id = 0; id < systems.size(); ++id)
      {
        const auto range = initialWindow(*this, id);
        pinWalkerWindow(systems[id], temperatures.front(), id, range.lo, range.hi);
      }
    }
  }
  adaptiveCeiling = true;
  outputJson["initialization"]["ceilingScouts"] = {
      {"estimator", systems.front().tmmc.lambdaChain() ? "lambda" : "CBMC"},
      {"scoutMaximum", original},
      {"meanOccupancies", {middle.meanOccupancy, high.meanOccupancy, scout.meanOccupancy}},
      {"converged", {middle.converged, high.converged, scout.converged}},
      {"agree", agree},
      {"plateau", plateau},
      {"highestScoutPeak", peak},
      {"saturationStandardDeviation", scout.standardDeviation},
      {"floor", ceilingFloor},
      {"initialMaximum", maxMacrostate}};
}

namespace
{
// A link only receives data from windows containing both endpoints.
// Keep the two source denominators separate even at overlapping walls.
std::vector<PooledLink> poolLinks(std::span<const System> walkers, std::size_t lower, std::size_t upper,
                                  std::size_t first = 0uz, std::size_t stride = 1uz,
                                  std::span<const WindowTravelTest> tests = {}, bool refinementOnly = false)
{
  const auto& reference = walkers.front().tmmc;
  const auto bins = reference.lambdaBinCount();
  std::vector<PooledLink> links((upper - lower) * bins);
  for (std::size_t id = first; id < walkers.size(); id += stride)
  {
    if (refinementOnly && !(tests[id].refining || tests[id].biasHeld || tests[id].passed)) continue;
    const auto& m = walkers[id].tmmc;
    if (m.lambdaBinCount() != bins || m.lambdaGrid != reference.lambdaGrid || m.minMacrostate < lower ||
        m.maxMacrostate > upper || m.cmatrix.size() != m.numberOfChainStates())
      throw std::runtime_error("ParallelTMMC: incompatible grids in equilibration pool");
    if (m.lambdaChain() && m.lambdaAttempts.size() != m.cmatrix.size()) continue;
    const auto offset = (m.minMacrostate - lower) * bins;
    // Only the refinement pool may use local statistics. The global
    // pool still drives subdivision, and most steps of the exploration
    // and of the ceiling (see withRefinedDeletions).
    const bool local = refinementOnly && !m.localCMatrix.empty();
    const auto& rows = local ? m.localCMatrix : m.cmatrix;
    for (std::size_t k = 0; k + 1uz < rows.size(); ++k)
    {
      auto [forward, reverse] = TransitionMatrix::linkDenominators(rows, m.lambdaAttempts, k);
      auto& link = links[offset + k];
      if (local)
      {
        // Recalibration resets only the local weights. Subtract the trials
        // preceding that reset without disturbing the global estimator.
        const auto& start = tests[id].localAttemptStart;
        if (!start.empty())
        {
          const auto [oldForward, oldReverse] = TransitionMatrix::linkDenominators(rows, start, k);
          forward -= oldForward;
          reverse -= oldReverse;
        }
        const double ratio = m.localFugacityRatio[k + 1uz];
        if (link.fugacityRatio > 0.0 && link.fugacityRatio != ratio)
          throw std::runtime_error("ParallelTMMC: inconsistent refinement references on overlapping links");
        link.fugacityRatio = ratio;
      }
      link.up += rows[k].z;
      link.down += rows[k + 1uz].x;
      if (!tests.empty())
      {
        const auto& test = tests[id];
        const auto& up = local ? test.localMaxUp : test.maxUp;
        const auto& down = local ? test.localMaxDown : test.maxDown;
        const bool recorded = up.size() == rows.size() && down.size() == rows.size();
        const auto& squares = local ? test.localSquares : test.squares;
        const double maxUp = recorded && up[k] > 0.0 ? up[k] : 1.0;
        const double maxDown = recorded && down[k + 1uz] > 0.0 ? down[k + 1uz] : 1.0;
        if (rows[k].z > 0.0) link.maxUp = std::max(link.maxUp, maxUp);
        if (rows[k + 1uz].x > 0.0) link.maxDown = std::max(link.maxDown, maxDown);
        link.upSquares += squares.empty() ? rows[k].z * maxUp : squares[k].z;
        link.downSquares += squares.empty() ? rows[k + 1uz].x * maxDown : squares[k + 1uz].x;
      }
      link.forwardTotal += forward;
      link.reverseTotal += reverse;
    }
  }
  return links;
}

void accumulate(PooledLink& sum, const PooledLink& link)
{
  sum.up += link.up;
  sum.down += link.down;
  sum.forwardTotal += link.forwardTotal;
  sum.reverseTotal += link.reverseTotal;
  sum.maxUp = std::max(sum.maxUp, link.maxUp);
  sum.maxDown = std::max(sum.maxDown, link.maxDown);
  sum.upSquares += link.upSquares;
  sum.downSquares += link.downSquares;
}

// Reduce the effective support of each direction to at most 'limit'. The weights and the trials of a direction scale
// together, which keeps its acceptance probability. The squares scale with the same factor, not with its square: that
// would leave the Kish sample size as it was. The largest single contribution does not change.
PooledLink capped(PooledLink link, double limit)
{
  const double forward = link.forwardSupport(), reverse = link.reverseSupport();
  if (forward > limit)
    for (double* x : {&link.up, &link.forwardTotal, &link.upSquares}) *x *= limit / forward;
  if (reverse > limit)
    for (double* x : {&link.down, &link.reverseTotal, &link.downSquares}) *x *= limit / reverse;
  return link;
}

// The counts of one window in the refinement pool, also when it has just left the refinement.
std::vector<PooledLink> refinedLinks(const System& system, WindowTravelTest test)
{
  test.refining = true;
  return poolLinks(std::span(&system, 1uz), system.tmmc.minMacrostate, system.tmmc.maxMacrostate, 0uz, 1uz,
                   std::span<const WindowTravelTest>(&test, 1uz), true);
}

// The swap trials behind those counts.
double refinedTrials(const TransitionMatrix& m)
{
  const auto& rows = m.localCMatrix.empty() ? m.cmatrix : m.localCMatrix;
  return std::accumulate(rows.begin(), rows.end(), 0.0,
                         [](double sum, const double3& row) { return sum + rowTotal(row); });
}

// Whether a window holds counts that its refinement can use. Without local references a window keeps its counts when a
// test fails, until the next refinement starts.
bool hasRefinedCounts(const ParallelTMMC& driver, std::size_t id)
{
  const auto& test = driver.windowTravelTests[id];
  return driver.hybridTM && (test.refining || test.biasHeld || test.passed ||
                             (test.failedTests && !driver.localFugacityRefinement));
}

// What a refinement uses of the retained counts. Those of an exploration are kept with their full weight, because there
// they steer the bias. With the reduced one an error of half a log unit per step remained, and it did not go away: a
// loading that came out too improbable was visited less, and its counts were replaced last. In a model of full pores
// the slopes below the top were one to two log units too steep for as long as the window was exploring.
PooledLink refinementRecord(const RetainedLink& retained) { return capped(retained.counts, 0.5 * reliableMass); }

// A test without a crossing and a change of the bounds both discard the refined counts of a window. On a rare link of a
// dense window it takes hundreds of thousands of cycles to collect them again. Keep them at a reduced weight: at most
// half of the support that a link needs, in each direction, so that a window never qualifies without new counts.
// Counts at another reference are not added. The larger record remains.
void retainCounts(ParallelTMMC& driver, std::size_t id, bool exploration = false)
{
  const auto& m = driver.systems[id].tmmc;
  const double trials = refinedTrials(m);
  if (!(trials > 0.0)) return;
  const auto links = refinedLinks(driver.systems[id], driver.windowTravelTests[id]);
  driver.retainedLinks.resize(driver.numberOfTemperatures);
  auto& retained = driver.retainedLinks[id / driver.walkersPerTemperature()];
  const auto offset = (m.minMacrostate - driver.minMacrostate) * m.lambdaBinCount();
  retained.resize(std::max(retained.size(), offset + links.size()));
  for (std::size_t j = 0; j < links.size(); ++j)
  {
    // Trials without any weight in one direction do not measure an increment. The short intervals of an exploration
    // all count, though: with only those that had an acceptance in both directions the acceptances come out too high.
    if (!exploration && !links[j].supported()) continue;
    if (!(links[j].forwardTotal + links[j].reverseTotal > 0.0)) continue;
    auto& [counts, supportPerTrial] = retained[offset + j];
    if (counts.fugacityRatio != links[j].fugacityRatio)
    {
      if (counts.support() > links[j].support()) continue;
      counts = {};
      counts.fugacityRatio = links[j].fugacityRatio;
    }
    if (!exploration) counts = refinementRecord(retained[offset + j]);
    accumulate(counts, links[j]);
    if (!exploration) counts = refinementRecord(retained[offset + j]);
    // (of a short interval the support says little: the rate of a whole exploration is not needed)
    if (!exploration) supportPerTrial = links[j].support() / trials;
  }
}

// The record of an exploration can hold acceptances in one direction only, until later intervals add the other. It
// measures no increment then, and is not used: its trials of the direction without acceptances have no support that
// 'capped' could reduce, went into the new counts in full, and were never dropped, because the difference from such a
// record and its noise are both infinite ('dropContradicted'). (Not 'supported': the 64 trials that asks for are of
// uncapped counts, and a link with a high acceptance keeps fewer at its reduced weight.)
bool usesRetained(const PooledLink& link, const RetainedLink& retained)
{
  return retained.counts.up > 0.0 && retained.counts.down > 0.0 &&
         retained.counts.fugacityRatio == link.fugacityRatio;
}

std::vector<PooledLink> withRetained(std::vector<PooledLink> links, std::span<const RetainedLink> retained)
{
  for (std::size_t k = 0; k < std::min(links.size(), retained.size()); ++k)
    if (usesRetained(links[k], retained[k])) accumulate(links[k], refinementRecord(retained[k]));
  return links;
}

// The cap limits the support of retained counts, not their trials. When they come from a packing with a much lower
// acceptance, their many trials would dominate the new estimate for long. Drop them once new counts disagree by more
// than the tolerance and the noise of both. Only reliable new counts can tell: a few of them systematically miss the
// rare growths with a large weight.
void dropContradicted(std::span<RetainedLink> retained, std::span<const PooledLink> links, double tolerance)
{
  for (std::size_t k = 0; k < std::min(links.size(), retained.size()); ++k)
  {
    const auto& link = links[k];
    const auto counts = refinementRecord(retained[k]);
    if (!usesRetained(link, retained[k]) || !link.supported() || link.support() < reliableMass) continue;
    const double variance = 1.0 / link.forwardSupport() + 1.0 / link.reverseSupport() + 1.0 / counts.forwardSupport() +
                            1.0 / counts.reverseSupport();
    if (std::abs(link.increment() - counts.increment()) > std::max(tolerance, 2.0 * std::sqrt(variance)))
      retained[k] = {};
  }
}

// The limit for a slope that is taken from these counts. Counts at a local reference measure steps of any size. The
// hops of a fractional chain, a small part of a step each, keep the provisional limit.
double estimateLimit(const PooledLink& link, bool fractional)
{
  const bool measured = link.fugacityRatio > 0.0 && link.supported() && link.support() >= 2.0;
  return measured && !fractional ? slopeLimit : provisionalSlopeLimit;
}

// Lets the exploring windows of integer CBMC count their trials also at a local fugacity for each step, until the next
// barrier. That moves the counts to the retained ones: they steer the bias and never qualify a window. At saturation
// the first molecules in pores with strong adsorption are favourable by twelve to twenty log units, and the counts
// missed the rare deletions with a large weight. In a model of such pores the slopes were wrong by up to three log
// units per step, and a window of 19 loadings was not covered in two million cycles. A reference follows the retained
// counts, or the bias where there are none, and changes when it is more than two log units away, as in a refinement.
void prepareLocalExploration(ParallelTMMC& driver)
{
  if (!driver.hybridTM || !driver.sharedBias || !driver.localFugacityRefinement ||
      driver.windowTravelTests.size() != driver.systems.size() || driver.systems.front().tmmc.lambdaChain())
    return;
  driver.retainedLinks.resize(driver.numberOfTemperatures);
  driver.exploringLocally.assign(driver.systems.size(), 0);
  std::vector<std::vector<bool>> settled(driver.numberOfTemperatures);
  for (std::size_t id = 0; id < driver.systems.size(); ++id)
  {
    auto& m = driver.systems[id].tmmc;
    auto& test = driver.windowTravelTests[id];
    if (test.refining || test.biasHeld || test.passed || !m.localCMatrix.empty() || m.bias.size() < 2uz) continue;
    const auto t = id / driver.walkersPerTemperature();
    const auto offset = m.minMacrostate - driver.minMacrostate;
    const auto end = offset + m.bias.size() - 1uz;
    auto& retained = driver.retainedLinks[t];
    retained.resize(std::max(retained.size(), end));
    settled[t].resize(std::max(settled[t].size(), end));
    m.localFugacityRatio.assign(m.bias.size() + 1uz, 1.0);
    for (auto k = offset; k < end; ++k)
    {
      // Windows that share a step count it at the same reference.
      auto& counts = retained[k].counts;
      if (!settled[t][k])
      {
        const auto j = k - offset;
        const bool measured = counts.supported() && counts.support() >= 2.0;
        const double target =
            std::clamp(measured ? -counts.increment() : m.bias[j + 1uz] - m.bias[j], -slopeLimit, slopeLimit);
        if (!(counts.fugacityRatio > 0.0) || std::abs(target - std::log(counts.fugacityRatio)) > 2.0)
        {
          retained[k] = {};
          counts.fugacityRatio = std::exp(target);
        }
        settled[t][k] = true;
      }
      m.localFugacityRatio[k - offset + 1uz] = counts.fugacityRatio;
    }
    const auto prepare = [&](TransitionMatrix& matrix, WindowTravelTest& moments)
    {
      matrix.localFugacityRatio = m.localFugacityRatio;
      matrix.localCMatrix.assign(matrix.cmatrix.size(), double3{});
      moments.localSquares.clear();
      moments.localMaxUp.clear();
      moments.localMaxDown.clear();
    };
    prepare(m, test);
    driver.exploringLocally[id] = 1;
    for (auto& helper : driver.equilibrationHelpers)
      if (helper.target == id) prepare(helper.system.tmmc, helper.travel);
  }
}

// The counts of the whole run, with those of the refinement for the steps that lack deletions. The walkers count their
// trials at one fugacity, that of saturation. Far below the loading at saturation the steps are strongly favourable
// there. Their deletions are accepted less than once in a hundred thousand trials, and the few that carry the weight
// are missed: the counts then make the step even more favourable than it is, or do not measure it at all. The
// refinement counts the same trials at the fugacity of equal probability of each step, where both directions are
// accepted. Its counts replace those of such a step once they hold more expected acceptances. Steps that lack
// insertions keep their counts at saturation, the fugacity for which the rules for the end of the range bound them. A
// fractional chain divides a step into small hops and does not need this.
std::vector<PooledLink> withRefinedDeletions(std::vector<PooledLink> links, std::span<const PooledLink> refined,
                                             std::size_t bins)
{
  if (bins > 1uz) return links;
  const auto swaps = [](const PooledLink& link)
  { return link.supported() ? std::min({link.support(), link.up, link.down}) : 0.0; };
  for (std::size_t k = 0; k < std::min(links.size(), refined.size()); ++k)
  {
    // At least two expected acceptances each way, as for the counts at saturation, or the support that ends a batch.
    const bool measured = refined[k].support() >= reliableMass || std::min(refined[k].up, refined[k].down) >= 2.0;
    if (links[k].down < std::min(reliableMass, links[k].up) && measured && swaps(refined[k]) > swaps(links[k]))
      links[k] = refined[k];
  }
  return links;
}

// Predict only the first few unvisited levels beyond a measured frontier.
// Each lambda phase has its own slope, including the final change of N.
// Never extrapolate through a poorly sampled interior or through a recovery split.
// 'saturated' are the counts at the saturation fugacity, which compare the acceptances of different steps.
void extrapolateFrontier(std::span<const PooledLink> links, std::span<const PooledLink> saturated, TransitionMatrix& m)
{
  const auto bins = m.lambdaBinCount();
  const auto levels = links.size() / bins;
  if (levels < 4uz) return;
  for (const bool reverse : {false, true})
  {
    auto index = [&](std::size_t n, std::size_t k) { return (reverse ? levels - 1uz - n : n) * bins + k; };
    auto empty = [&](std::size_t n)
    {
      for (std::size_t k = 0; k < bins; ++k)
      {
        const auto& link = links[index(n, k)];
        if ((reverse ? link.forwardTotal : link.reverseTotal) > 0.0) return false;
      }
      return true;
    };
    // An overlapping neighbour can already supply the far wall. Find the
    // widest gap even when the last one or two links have observations.
    std::size_t front = 0, gap = 0;
    for (std::size_t n = 3; n < levels;)
    {
      if (!empty(n))
      {
        ++n;
        continue;
      }
      const auto begin = n;
      while (n < levels && empty(n)) ++n;
      if (n - begin > gap)
      {
        front = begin;
        gap = n - begin;
      }
    }
    if (!gap || empty(front - 1uz)) continue;
    std::vector<double> prediction(bins);
    std::size_t nearest = 0;  // the measured step closest to the front
    bool ready = true;
    for (std::size_t k = 0; k < bins; ++k)
    {
      std::array<double, 3> samples{};
      std::size_t count = 0;
      double limit = provisionalSlopeLimit;
      for (std::size_t back = 1; back <= std::min(front, 6uz) && count < samples.size(); ++back)
      {
        const auto& link = links[index(front - back, k)];
        if (!link.supported() || link.support() < reliableMass) continue;
        if (count == 0uz) nearest = index(front - back, k);
        samples[count++] = -link.increment();
        limit = std::max(limit, estimateLimit(link, bins > 1uz));
      }
      if (count < samples.size())
      {
        ready = false;
        break;
      }
      std::ranges::sort(samples);
      prediction[k] = std::clamp(samples[1], -limit, limit);
    }
    if (!ready) continue;
    // The first unvisited step of integer CBMC has trials from one side. Once these are ample at the acceptance of the
    // nearest measured step, a lower acceptance tells how much steeper the step is, as in the rule that closes a
    // range. The prediction then no longer takes back what pushes the walkers across. Pores that are full at 120
    // molecules, after steps that are favourable by ten log units, need five log units the other way: in a model the
    // prediction of ten held the walkers below the first unvisited loading for eleven million attempts, until the
    // equilibration ended.
    const auto acceptance = [&](const PooledLink& link)
    { return reverse ? link.down / std::max(1.0, link.reverseTotal) : link.up / std::max(1.0, link.forwardTotal); };
    const auto& tried = saturated[index(front, 0uz)];
    const double trials = reverse ? tried.reverseTotal : tried.forwardTotal;
    const double usual = acceptance(saturated[nearest]);
    const bool ample = bins == 1uz && trials * usual >= reliableMass;
    double steeper = -slopeLimit;
    if (ample)
      steeper = std::min(slopeLimit, (reverse ? 1.0 : -1.0) * links[nearest].increment() +
                                         std::log(usual / std::max(acceptance(tried), 1.0 / trials)));
    // Keep the relative bias in the measured region intact. Limit each
    // extrapolation to two log units of total change across the entire tail.
    double shift = 0.0;
    for (std::size_t n = front; n < levels; ++n)
      for (std::size_t phase = 0; phase < bins; ++phase)
      {
        const auto k = reverse ? bins - 1uz - phase : phase;
        const auto j = index(n, k);
        const auto from = reverse ? j + 1uz : j;
        const auto to = reverse ? j : j + 1uz;
        if (n - front < std::min(gap, 4uz))
        {
          const double slope = m.bias[to] - (m.bias[from] - shift);
          double desired = reverse ? -prediction[k] : prediction[k];
          if (ample) desired = std::max({desired, steeper, n == front ? slope : -slopeLimit});
          const double limit = 0.5 / static_cast<double>(bins);
          shift += std::clamp(0.25 * (desired - slope), -limit, limit);
        }
        m.bias[to] += shift;
      }
  }
}

// A single local CBMC event can imply an extreme slope. Use the pooled
// global estimate only for bias updates, never to qualify the local sample.
bool preferGlobalCBMC(const PooledLink& local, const PooledLink& global)
{
  return local.support() < 4.0 && global.supported() && global.support() >= reliableMass;
}

struct LocalReferenceUpdates
{
  std::vector<double> ratios;
  std::vector<bool> reliableWindows;
  std::vector<bool> emergency;
  std::vector<bool> stalled;  ///< Links that would not get enough support at their present reference.
  std::vector<bool> kept;     ///< Windows that keep their references, because a change would cost too many counts.
};

// The factor by which the support of a link grows in one more batch of the longest kind, at its rate since the
// refinement began. Empty unless the refinement has been waiting for longer than such a batch. A link that this factor
// does not bring to reliable support is stalled: the refinement would wait for it at least as long again.
std::optional<double> stalledGrowth(const WindowTravelTest& test, std::size_t cycle)
{
  const auto since = std::max(test.batchCycle, test.refinementStart);
  const bool waiting = test.refining && !test.biasHeld && !test.passed;
  if (!waiting || cycle < since + maximumRefinementBatchCycles) return std::nullopt;
  const double more = static_cast<double>(maximumRefinementBatchCycles) /
                      static_cast<double>(cycle - test.refinementStart);
  return 1.0 + more;
}

// A reference far from balance makes one direction so rare that a few large contributions carry its whole estimate.
// Each of them lowers the effective support again, also after the link has qualified for its first batches. The
// refinement then waits for support that does not come, while the saved batch and the windows that have passed at the
// same reference lock it. Report such a link once the refinement has been waiting for longer than the longest batch
// and the link would need at least as long again. Of the two estimates of the balanced reference, take the one with
// the largest support.
std::optional<double> stalledReference(const PooledLink& link, const PooledLink& global, const RetainedLink& retained,
                                       const WindowTravelTest& test, std::size_t cycle)
{
  const auto growth = stalledGrowth(test, cycle);
  if (!growth) return std::nullopt;
  if (!(link.fugacityRatio > 0.0) || std::min(link.forwardTotal, link.reverseTotal) < 1024.0) return std::nullopt;
  auto counts = link;
  if (usesRetained(link, retained)) accumulate(counts, refinementRecord(retained));
  const double support = counts.supported() ? counts.support() : 0.0;
  if (support * *growth >= reliableMass) return std::nullopt;
  const bool useGlobal = global.supported() && global.support() > support;
  if ((useGlobal ? global.support() : support) < 4.0) return std::nullopt;
  const double target = std::clamp(-(useGlobal ? global : counts).increment(), -60.0, 60.0);
  if (std::abs(target - std::log(link.fugacityRatio)) <= 2.0) return std::nullopt;
  return target;
}

// An exploratory bias can be several log units away from a balanced
// reference. Decide once from a common snapshot, before any window freezes.
// A link already used in a comparison or a fixed test keeps its reference.
LocalReferenceUpdates localReferenceUpdates(std::span<const System> walkers, std::span<const WindowTravelTest> tests,
                                             std::span<const PooledLink> links, std::span<const PooledLink> global,
                                             std::span<const RetainedLink> retained, std::size_t lower, bool late,
                                             std::size_t cycle)
{
  LocalReferenceUpdates updates{std::vector<double>(links.size()), std::vector<bool>(walkers.size()),
                                std::vector<bool>(links.size()), std::vector<bool>(links.size()),
                                std::vector<bool>(walkers.size())};
  for (std::size_t i = 0; i < walkers.size(); ++i)
  {
    const auto& m = walkers[i].tmmc;
    if (m.localCMatrix.empty()) continue;
    const auto& test = tests[i];
    const auto offset = (m.minMacrostate - lower) * m.lambdaBinCount();
    const auto window = links.subspan(offset, m.bias.size() - 1uz);
    auto changes = std::span(updates.ratios).subspan(offset, window.size());
    if (test.biasHeld || test.passed || !test.batchCounts.empty())
    {
      // A negative entry vetoes changes from either neighbour, independent of order.
      std::ranges::fill(changes, -1.0);
      continue;
    }
    // A provisional reference can suppress one direction so strongly that the
    // effective support never reaches reliableMass. Veto a second provisional
    // reset from either owner, but leave the reliable adjustment available.
    for (std::size_t j = 0; j < test.recenteredWeakLinks.size(); ++j)
      if (test.recenteredWeakLinks[j] && window[j].support() < reliableMass) changes[j] = -1.0;
    // Retained counts confirm their reference. The first few counts of a new refinement can miss it by many log units,
    // and a change would make the retained ones useless.
    for (std::size_t j = 0; j < window.size(); ++j)
      if (const auto& record = retained[offset + j]; window[j].support() < reliableMass &&
                                                     usesRetained(window[j], record) && record.counts.support() >= 4.0)
        changes[j] = -1.0;
    const bool covered = std::ranges::all_of(window, &PooledLink::supported);
    const auto reliable = [](const PooledLink& link) { return link.support() >= reliableMass; };
    const bool ready = covered && std::ranges::all_of(window, reliable);
    updates.reliableWindows[i] = test.localReferencesAdjusted || ready;
    // A window that is ready has the support of every link at its present references, and a new reference discards
    // the counts of the whole window. Balanced references make the batches that follow faster, by the factor that a
    // reference was off. That does not pay for counts that took longer to collect than the longest of these batches,
    // and in a dense window they do not come back at the rate at which they came: for CBMC of argon in FAU the last
    // step of the range had its support after 236,000 cycles, a reference moved by 1.03 log units, and in the 327,000
    // cycles that were left the step collected 2 of the 16 units. The references are kept then, also against a
    // neighbour, unless one of them is so far off that it has to be repaired.
    const bool kept = ready && cycle >= test.refinementStart + maximumRefinementBatchCycles;
    updates.kept[i] = kept;
    for (std::size_t j = 0; j < window.size(); ++j)
    {
      const auto& link = window[j];
      if (!link.supported() || changes[j] < 0.0) continue;
      // A reference moves on a measurement. In a dense window a thousand trials hold one accepted insertion or none,
      // and the estimate of one event is many log units off: for CBMC of argon in FAU the three steps at the top of
      // the range started a refinement at 2.8, 2.7 and 1.0 log units, near their balance, and were sent to 11, 16 and
      // 16 within 1,400 cycles, each time by one event. It took 60,000 cycles and three more changes to get them back,
      // and every change in an integer window discards the counts of all its links. The least support that moves a
      // stalled reference is asked here as well.
      if (!m.lambdaChain() && link.support() < 4.0) continue;
      const double limit = reliable(link) ? 60.0 : provisionalSlopeLimit;
      const double target = std::clamp(-link.increment(), -limit, limit);
      const double error = std::abs(target - std::log(link.fugacityRatio));
      // A badly displaced reference can starve all the links beyond it.
      // Once both directions are measured, repair it independently of those
      // links. Require fresh evidence before another provisional correction.
      const bool emergency = error > 8.0 && (reliable(link) || std::min(link.forwardTotal, link.reverseTotal) >= 1024.0);
      // Integer references share row denominators. A late emergency
      // adjustment would erase the whole matrix of every overlapping owner.
      if (emergency && !m.lambdaChain() && (late || preferGlobalCBMC(link, global[offset + j]))) continue;
      if ((test.localReferencesAdjusted || kept) && !emergency)
      {
        changes[j] = -1.0;
        continue;
      }
      const bool provisional = covered && !reliable(link) && std::min(link.forwardTotal, link.reverseTotal) >= 1024.0;
      if (!emergency && !ready && !provisional) continue;
      if (error > (ready ? 1.0 : 2.0))
      {
        changes[j] = std::exp(target);
        updates.emergency[offset + j] = emergency;
      }
    }
  }
  // The vetoes above protect measurements that still make progress. A stalled link has none to protect. A window that
  // has passed keeps its bias and its result, and only collects its counts again. A test in progress needs the counts
  // for its extensions and always ends: wait for it.
  for (std::size_t i = 0; i < walkers.size(); ++i)
  {
    const auto& m = walkers[i].tmmc;
    if (m.localCMatrix.empty()) continue;
    const auto offset = (m.minMacrostate - lower) * m.lambdaBinCount();
    for (std::size_t k = offset; k + 1uz < offset + m.bias.size(); ++k)
    {
      const auto target = stalledReference(links[k], global[k], retained[k], tests[i], cycle);
      if (!target) continue;
      const auto n = lower + k / m.lambdaBinCount();
      bool tested = false;
      for (std::size_t other = 0; other < walkers.size(); ++other)
      {
        const auto& owner = walkers[other].tmmc;
        tested |= owner.minMacrostate <= n && n < owner.maxMacrostate && tests[other].biasHeld && !tests[other].passed;
      }
      if (tested) continue;
      updates.ratios[k] = std::exp(*target);
      updates.emergency[k] = updates.stalled[k] = true;
    }
  }
  return updates;
}

constexpr std::size_t linkFields = 6uz;
void appendLink(std::vector<double>& dst, const PooledLink& link)
{
  dst.insert(dst.end(), {link.up, link.down, link.forwardTotal, link.reverseTotal, link.upSquares, link.downSquares});
}

PooledLink sinceSnapshot(PooledLink link, std::span<const double> totals, std::size_t j)
{
  if (totals.empty()) return link;
  link.up -= totals[j];
  link.down -= totals[j + 1uz];
  link.forwardTotal -= totals[j + 2uz];
  link.reverseTotal -= totals[j + 3uz];
  link.upSquares -= totals[j + 4uz];
  link.downSquares -= totals[j + 5uz];
  return link;
}

double batchIncrementChange(const PooledLink& link, std::span<const double> counts, std::size_t j)
{
  PooledLink prior{counts[j], counts[j + 1uz], counts[j + 2uz], counts[j + 3uz]};
  prior.fugacityRatio = link.fugacityRatio;
  return link.increment() - prior.increment();
}

// Measure the full bias on a fixed clock independent of TM feedback and
// disjoint-batch growth. Offsets cancel in the range of the differences.
// 'settled' tells whether the bias of a chain with reliable support has stopped changing, also if some link had no new
// counts since the last snapshot or the batches still disagree. A link that the walkers no longer reach would keep the
// first snapshot for good, and with it every change of the bias since then. Judge such a chain once per longest batch
// and renew the snapshot if the bias still changed.
bool stationaryBias(WindowTravelTest& test, std::span<const PooledLink> links, std::span<const PooledLink> live,
                    const TransitionMatrix& m, std::size_t cycle, std::size_t interval, double correction,
                    const TMMCRefinementTolerances& limits, nlohmann::json* report, bool& settled)
{
  settled = false;
  if (cycle < test.stabilityCycle + interval) return false;
  const auto periods = [&](std::size_t at)
  { return (std::max(at, test.refinementStart) - test.refinementStart) / maximumRefinementBatchCycles; };
  const bool due = periods(cycle) > periods(test.stabilityCycle);
  const bool compare = !test.savedBias.empty();
  double low = 0.0, high = 0.0, largestChange = 0.0;
  bool covered = compare;
  if (compare)
  {
    low = high = m.bias.front() - test.savedBias.front();
    for (std::size_t j = 0; j < m.bias.size(); ++j)
    {
      const auto delta = m.bias[j] - test.savedBias[j];
      low = std::min(low, delta);
      high = std::max(high, delta);
    }
    for (std::size_t j = 0; j < links.size(); ++j)
    {
      const auto& link = links[j];
      if (!link.supported() || link.support() < reliableMass ||
          !sinceSnapshot(live[j], test.stabilityTotals, linkFields * j).supported())
      {
        covered = false;
        break;
      }
      // A long cumulative history can mask a large change on one fresh lambda hop.
      // Compare the current disjoint batch, even if its minimum duration has grown
      // or the comparison would otherwise be skipped at this very barrier.
      if (!test.batchCounts.empty())
      {
        const auto offset = linkFields * j;
        const auto fresh = sinceSnapshot(live[j], test.batchTotals, offset);
        if (!fresh.supported())
        {
          covered = false;
          break;
        }
        largestChange = std::max(largestChange, std::abs(batchIncrementChange(fresh, test.batchCounts, offset)));
      }
    }
  }
  test.stabilityCycle = cycle;
  test.coverageTrials.clear();
  const auto limit = std::min({0.25, limits.windowDrift, limits.biasChange});
  const bool outdated = compare && !covered && due && high - low > limit;
  if (!compare || covered || outdated)
  {
    test.savedBias = m.bias;
    test.stabilityTotals.clear();
    for (const auto& link : live) appendLink(test.stabilityTotals, link);
  }
  else if (test.batchCounts.empty())
  {
    // One-sided recovery measures only the last interval, even when the
    // stationarity comparison needs several intervals to cover every link.
    for (const auto& link : live)
      test.coverageTrials.insert(test.coverageTrials.end(), {link.forwardTotal, link.reverseTotal});
  }
  // A deliberately stricter per-link criterion still requires batch agreement.
  const bool steady = high - low <= limit && correction <= limits.biasChange && limits.linkDrift >= limits.windowDrift;
  const bool stable = steady && largestChange <= 2.0 * limits.linkDrift;
  settled = compare && steady && (covered || due) &&
            std::ranges::all_of(links, [](const PooledLink& link)
                                { return link.supported() && link.support() >= reliableMass; });
  if (!compare || !stable)
    test.stableIntervals = 0uz;
  else if (covered)
    test.stableIntervals = std::min(2uz, test.stableIntervals + 1uz);
  if (report && compare)
    (*report)["cumulativeBias"] = {{"cycle", cycle},
                                   {"drift", high - low},
                                   {"limit", limit},
                                   {"freshCoverage", covered},
                                   {"snapshotRenewed", covered || outdated},
                                   {"maxBatchLinkChange", largestChange},
                                   {"stableIntervals", test.stableIntervals}};
  return covered && test.stableIntervals >= 2uz;
}

// Compare disjoint periods of the same refinement pool. Wait for fresh
// probabilities and denominators in both directions on every link. A slow
// link extends the batch instead of resetting progress on faster links.
// 'links' includes the retained counts, which add to the support. The batches see 'live' counts only.
bool refinementReady(WindowTravelTest& test, std::span<const PooledLink> links, std::span<const PooledLink> live,
                     std::span<const System> walkers, std::span<const WindowTravelTest> tests,
                     const TransitionMatrix& matrix, std::size_t cycle, std::size_t interval,
                     std::size_t cycleLimit, double biasChange, const TMMCRefinementTolerances& tolerances,
                     nlohmann::json* report)
{
  if (cycle < test.batchCycle) return false;
  std::vector<std::size_t> members;
  bool aligned = true;
  for (std::size_t i = 0; i < walkers.size(); ++i)
  {
    const auto& m = walkers[i].tmmc;
    const auto& member = tests[i];
    // Walkers entering refinement at this barrier were absent from the snapshot.
    if (!(member.refining || member.biasHeld || member.passed) || member.refinementStart == cycle ||
        m.minMacrostate >= matrix.maxMacrostate || m.maxMacrostate <= matrix.minMacrostate)
      continue;
    members.push_back(i);
    members.push_back(member.refinementStart);
    aligned = aligned && member.refinementStart == test.refinementStart;
  }
  // A new contributor may bring counts from before this window started.
  // Take a fresh baseline rather than attributing them to the last interval.
  auto& totals = test.batchTotals;
  // A stability snapshot may precede the first complete disjoint batch.
  const bool changed = (!totals.empty() || !test.savedBias.empty()) && members != test.batchMembers;
  // A partial crossing timeout retains the pool, including data from
  // before the test. Exclude these counts from the next disjoint batch.
  const bool differentStart = totals.empty() && (!aligned || test.batchCycle != test.refinementStart);
  const bool partialTimeout = test.failedTests && test.batchCycle != test.refinementStart;
  auto snapshot = [&]
  {
    test.batchCycle = cycle;
    test.batchMembers = std::move(members);
    totals.clear();
    totals.reserve(linkFields * live.size());
    for (const auto& link : live) appendLink(totals, link);
  };
  if (changed || differentStart)
  {
    if (report)
    {
      (*report)["lastCheck"] = {{"cycle", cycle},
                                {"result", !changed && partialTimeout ? "partialCrossingTimeout" : "poolChanged"}};
      report->erase("lastComparison");
    }
    snapshot();
    test.resetStability();
    if (report) report->erase("cumulativeBias");
    test.batchCounts.clear();
    test.batchDuration = 0uz;
    test.batchDisagreed = false;
    return false;
  }

  // A membership change needs an immediate baseline, even before a
  // complete batch is due or every link has enough cumulative support.
  if (totals.empty() && test.savedBias.empty()) test.batchMembers = members;
  bool settled = false;
  if (stationaryBias(test, links, live, matrix, cycle, interval, biasChange, tolerances, report, settled))
  {
    if (report) (*report)["lastCheck"] = {{"cycle", cycle}, {"result", "stationaryBias"}};
    return true;
  }
  // A rearrangement of the molecules that takes longer than a batch keeps the batches apart, however long the
  // refinement lasts. The cumulative bias has settled by then. To freeze it changes little for the sampling, whereas
  // crossings count only under a frozen bias.
  if (settled && cycle - std::min(cycle, test.refinementStart) >= maximumRefinementBatchCycles)
  {
    if (report) (*report)["lastCheck"] = {{"cycle", cycle}, {"result", "settledBias"}};
    return true;
  }
  const auto duration = cycle - test.batchCycle;
  const auto minimumDuration = std::max(interval, test.batchDuration);
  if (duration < minimumDuration) return false;

  // Each increment is normalized by its own directional trial totals.
  // A slow link can extend one batch without invalidating the previous one.
  const bool compare = !test.batchCounts.empty();
  double drift = 0.0, low = 0.0, high = 0.0, largestChange = 0.0;
  std::size_t worstLink = 0;
  auto insufficient = [&](std::size_t i, const PooledLink& link, const char* reason)
  {
    if (report)
      (*report)["lastCheck"] = {{"cycle", cycle},
                                {"result", reason},
                                {"batchCycles", duration},
                                {"link", i},
                                {"forwardTrials", link.forwardTotal},
                                {"reverseTrials", link.reverseTotal},
                                {"up", link.up},
                                {"down", link.down},
                                {"cumulativeSupport", links[i].support()},
                                {"cumulativeUpSquares", links[i].upSquares},
                                {"cumulativeDownSquares", links[i].downSquares},
                                {"maxUp", links[i].maxUp},
                                {"maxDown", links[i].maxDown}};
    return false;
  };
  std::vector<double> current;
  current.reserve(linkFields * links.size());
  for (std::size_t i = 0; i < links.size(); ++i)
  {
    auto link = links[i];
    if (!link.supported() || link.support() < reliableMass) return insufficient(i, link, "insufficientSupport");
    const auto j = linkFields * i;
    link = sinceSnapshot(live[i], totals, j);
    if (!link.supported()) return insufficient(i, link, "insufficientFreshSamples");
    appendLink(current, link);
    if (compare)
    {
      const auto change = batchIncrementChange(link, test.batchCounts, j);
      if (std::abs(change) > largestChange)
      {
        largestChange = std::abs(change);
        worstLink = i;
      }
      drift += change;
      low = std::min(low, drift);
      high = std::max(high, drift);
    }
  }

  snapshot();
  // After A and B disagree, try B against C. If they also disagree,
  // combine B and C as the first longer batch. Add raw sufficient
  // statistics so unequal visits retain their correct weights.
  // Every link is the difference of adjacent partial sums. Only a stricter
  // link limit adds a constraint beyond the range of those sums.
  const bool linkDrift = tolerances.linkDrift < tolerances.windowDrift && largestChange > tolerances.linkDrift;
  const bool windowDrift = high - low > tolerances.windowDrift;
  const bool biasStable = biasChange <= tolerances.biasChange;
  const bool stable = compare && !linkDrift && !windowDrift;
  // The final cycle has no bias update. If growth would put the next
  // check beyond the budget, keep sliding at the current minimum.
  const bool repeatedDrift = compare && !stable && test.batchDisagreed;
  // Cap the scheduled wait, never the time needed to obtain fresh counts.
  const bool atCap = minimumDuration >= maximumRefinementBatchCycles;
  const auto nextDuration = atCap ? minimumDuration
                                  : minimumDuration + std::min(duration, maximumRefinementBatchCycles - minimumDuration);
  const bool extend = repeatedDrift && !atCap && cycle < cycleLimit && nextDuration < cycleLimit - cycle;
  test.batchDisagreed = compare && !stable && !extend;
  // Only repeated disagreement raises the minimum for future batches.
  test.batchDuration = extend ? nextDuration : minimumDuration;
  if (extend)
    for (std::size_t i = 0; i < current.size(); ++i) current[i] += test.batchCounts[i];
  test.batchCounts = std::move(current);
  if (report)
  {
    auto& check = (*report)["lastCheck"];
    check = {{"cycle", cycle}, {"batchCycles", duration}, {"result", "firstBatch"}};
    if (compare)
    {
      if (repeatedDrift && !extend)
        check[atCap ? "extensionSkippedAtBatchCap" : "extensionSkippedAtLimit"] = true;
      if (linkDrift)
        check["result"] = "incrementDrift";
      else if (windowDrift)
        check["result"] = "windowDrift";
      else if (!biasStable)
        check["result"] = "biasChange";
      else
        check["result"] = "stable";
      (*report)["lastComparison"] = {{"cycle", cycle}, {"link", worstLink}, {"maxIncrementChange", largestChange},
                                     {"windowDrift", high - low}, {"biasChange", biasChange}};
    }
  }
  // A large bias correction defers the crossing test without lengthening the statistical batches.
  return stable && biasStable;
}

// The pooled bias can be ready on the counts of helpers and neighbours alone. Hold the test back while the primary
// walker has not been at both ends of its window since the refinement started (helpers do not add to its histogram),
// or while the slopes from the counts of this window, with those of its helpers, contradict the pool with the
// neighbours: the walkers are then in another packing than those that supplied most of the counts, and climb a slope
// where the pool is flat. A test without a crossing discards the refined counts and returns to exploration.
// Refinement, helpers and exchanges go on during the wait. It is not longer than the test that it delays, so that a
// window that cannot be crossed still fails and is rebalanced.
bool awaitsTravel(WindowTravelTest& test, const TransitionMatrix& m, std::span<const PooledLink> pooled,
                  std::span<const PooledLink> own, std::size_t cycle, std::size_t cycleLimit, std::size_t budget,
                  double tolerance, nlohmann::json* report)
{
  const auto& visits = m.histogram;
  // (without a single visit there is nothing to judge)
  const bool sampled = std::ranges::any_of(visits, [](std::size_t count) { return count > 0uz; });
  const bool bothEnds = !sampled || (visits.front() > 0uz && visits.back() > 0uz);
  double difference = 0.0, low = 0.0, high = 0.0;
  for (std::size_t j = 0; j < pooled.size(); ++j)
  {
    if (!own[j].supported() || own[j].support() < reliableMass || !pooled[j].supported()) continue;
    difference += own[j].increment() - pooled[j].increment();
    low = std::min(low, difference);
    high = std::max(high, difference);
  }
  // Near the limit only a test that starts now can still pass.
  const auto remaining = cycleLimit - std::min(cycle, cycleLimit);
  if ((bothEnds && high - low <= tolerance) || remaining / 2uz <= budget)
  {
    if (test.travelWait && report && report->contains("travelWait"))
    {
      (*report)["travelWait"]["waiting"] = false;
      (*report)["travelWait"]["cycle"] = cycle;
    }
    return false;
  }
  if (!test.travelWait) test.travelWait = cycle;
  const bool waiting = cycle - test.travelWait < budget;
  if (report)
    (*report)["travelWait"] = {{"startCycle", test.travelWait}, {"cycle", cycle}, {"maximumCycles", budget},
                               {"lowerEndVisits", sampled ? visits.front() : 0uz},
                               {"upperEndVisits", sampled ? visits.back() : 0uz},
                               {"ownSlopeDifference", high - low}, {"limit", tolerance}, {"waiting", waiting}};
  return waiting;
}

}  // namespace

void ParallelTMMC::updateSharedBias(std::size_t completedCycles)
{
  if (!sharedBias || simulationStage != SimulationStage::Equilibration) return;
  if (windowTravelTests.size() != systems.size())
    throw std::runtime_error("ParallelTMMC: missing shared bias window state");
  // Check timeouts before taking pool snapshots. A zero-crossing failure
  // returns to exploration and may never qualify for another frozen test.
  if (hybridTM && adaptiveWalkers)
  {
    const auto period = std::max(1uz, windowTestCycles);
    const auto sync = hybridSyncInterval(*this, numberOfEquilibrationCycles);
    for (std::size_t id = 0; id < systems.size(); ++id)
    {
      const auto& test = windowTravelTests[id];
      if (test.failedTests && test.cycles % period < sync) rebalanceWindows(id, completedCycles);
    }
  }
  previousSharedIncrements.resize(numberOfTemperatures);
  previousSharedMass.resize(numberOfTemperatures);
  for (std::size_t t = 0; t < numberOfTemperatures; ++t)
  {
    const auto first = walkerIndex(t, 0uz);
    auto walkers = std::span(systems).subspan(first, walkersPerTemperature());
    const auto tests = hybridTM ? std::span<const WindowTravelTest>(windowTravelTests).subspan(first, walkers.size())
                                : std::span<const WindowTravelTest>{};
    const auto links = poolLinks(walkers, minMacrostate, maxMacrostate, 0uz, 1uz, tests);
    // Snapshot both pools before a walker can clear its exploration counts.
    auto refined = hybridTM ? poolLinks(walkers, minMacrostate, maxMacrostate, 0uz, 1uz, tests, true)
                            : std::vector<PooledLink>{};
    // Retained counts supplement the bias and the support of refined links. New counts alone decide whether a part of
    // the window is still out of reach.
    if (hybridTM)
    {
      retainedLinks.resize(numberOfTemperatures);
      retainedLinks[t].resize(std::max(retainedLinks[t].size(), links.size()));
    }
    const auto retained = hybridTM ? std::span(retainedLinks[t]) : std::span<RetainedLink>{};
    dropContradicted(retained, refined, refinementTolerances.linkDrift);
    const auto supplemented = withRetained(refined, retained);
    // (a window that enters the refinement at this barrier can still add to the record)
    std::vector<bool> carried(refined.size());
    for (std::size_t k = 0; k < refined.size(); ++k) carried[k] = usesRetained(refined[k], retained[k]);
    const auto [newReferences, reliableWindows, emergency, stalled, keptReferences] =
        localFugacityRefinement
            ? localReferenceUpdates(walkers, tests, refined, links, retained, minMacrostate,
                                    lateEquilibration(completedCycles, numberOfEquilibrationCycles), completedCycles)
            : LocalReferenceUpdates{};
    for (std::size_t i = 0; i < keptReferences.size(); ++i)
      if (keptReferences[i] && first + i < walkerJsons.size() && walkerJsons[first + i].contains("refinement"))
        walkerJsons[first + i]["refinement"]["referencesKeptCycle"] = completedCycles;
    // What an exploring window learns its bias from. The retained counts count where no window is refining: the last
    // window of a range that was extended keeps the slopes that it had measured.
    auto explored = links;
    if (hybridTM && localFugacityRefinement && !walkers.front().tmmc.lambdaChain())
    {
      for (std::size_t k = 0; k < explored.size(); ++k)
      {
        auto& link = explored[k];
        const auto& local = supplemented[k].supported() ? supplemented[k] : retained[k].counts;
        if (local.fugacityRatio <= 0.0 || !local.supported() || local.support() < 2.0) continue;
        // Deletions that are accepted often enough measure the step at saturation. Otherwise the better counts are
        // those with the more equal acceptances of the two directions.
        if (!(link.down < std::min(reliableMass, link.up))) continue;
        if (!link.supported() ||
            std::abs(local.increment() + std::log(local.fugacityRatio)) < std::abs(link.increment()))
          link = local;
      }
    }
    auto needsAdjustment = [&](const TransitionMatrix& m)
    {
      if (m.localCMatrix.empty() || newReferences.empty()) return false;
      const auto offset = (m.minMacrostate - minMacrostate) * m.lambdaBinCount();
      const auto changes = std::span(newReferences).subspan(offset, m.bias.size() - 1uz);
      return std::ranges::any_of(changes, [](double ratio) { return ratio > 0.0; });
    };
    const auto qualificationInterval =
        std::min({5000uz, rescaleWangLandauEvery, std::max(1uz, numberOfEquilibrationCycles / 16uz)});
    auto& previous = previousSharedIncrements[t];
    auto& lastMass = previousSharedMass[t];
    std::vector<double> mass(links.size(), 0.0);
    constexpr double missing = -1.e300;
    std::vector<double> increments(links.size(), missing);
    std::size_t supported = 0, compared = 0, updated = 0, started = 0, pooledStarts = 0;
    double drift = 0.0;
    for (std::size_t k = 0; k < links.size(); ++k)
    {
      const auto& link = explored[k];
      if (!link.supported() || link.support() < 2.0) continue;
      increments[k] = link.increment();
      mass[k] = link.support();
      ++supported;
      if (previous.size() == links.size() && previous[k] != missing)
      {
        ++compared;
        drift = std::max(drift, std::abs(increments[k] - previous[k]));
      }
    }

    auto beginTest = [&](std::size_t id, bool pooled)
    {
      auto& test = windowTravelTests[id];
      auto& m = systems[id].tmmc;
      test.startTest(windowTestCycles);
      if (!test.biasHeld) return;
      if (hybridTM) test.testCycles = hybridTravelBudget(*this, id);
      test.pooledBias = pooled;
      if (pooled) ++pooledStarts;
      std::ranges::fill(m.wangLandauHistogram, 0.0);
      m.wangLandauVisits = 0uz;
      ++started;
    };
    for (std::size_t i = 0; i < walkers.size(); ++i)
    {
      auto& m = walkers[i].tmmc;
      auto& test = windowTravelTests[first + i];
      if (test.passed) continue;
      const auto offset = (m.minMacrostate - minMacrostate) * m.lambdaBinCount();
      const bool refining = hybridTM && test.refining;
      const auto window =
          std::span<const PooledLink>(refining ? supplemented : explored).subspan(offset, m.bias.size() - 1uz);
      const auto fresh = std::span<const PooledLink>(refining ? refined : links).subspan(offset, m.bias.size() - 1uz);
      if (test.biasHeld)
      {
        // Only a barrier can inspect neighbouring walkers safely. Check the
        // pooled, reference-corrected slopes just before a timeout. A window
        // where the walkers passed every link both ways is slow, not blocked:
        // more time is all it needs. Its test goes on in steps of twelve
        // units, with at least one crossing for every 24 units. The counts
        // that it adds are not lost if it fails in the end. Other windows get
        // more time only in their first test. Retries must earn it by
        // actually crossing the window.
        const bool connected = test.connected(m.bias.size() - 1uz, requiredWindowCrossings) &&
                               test.crossings >= test.testCycles / (24uz * std::max(1uz, windowTestCycles));
        const auto units = connected ? 12uz * (1uz + test.testCycles / (12uz * std::max(1uz, windowTestCycles))) : 8uz;
        if (refining &&
            (connected || (denseFractionalWindow(m, maxMacrostate) && !test.failedTests && !test.crossings)) &&
            test.cycles && test.cycles < test.testCycles &&
            test.testCycles - test.cycles <= hybridSyncInterval(*this, numberOfEquilibrationCycles) &&
            windowTestCycles <= std::numeric_limits<std::size_t>::max() / units &&
            test.testCycles < units * windowTestCycles)
        {
          double residual = 0.0, low = 0.0, high = 0.0, largest = 0.0;
          bool supportedWindow = true;
          for (std::size_t j = 0; j < window.size(); ++j)
          {
            const auto& link = window[j];
            if (!link.supported() || link.support() < reliableMass)
            {
              supportedWindow = false;
              break;
            }
            const double error = m.bias[j + 1uz] - m.bias[j] + link.increment();
            largest = std::max(largest, std::abs(error));
            residual += error;
            low = std::min(low, residual);
            high = std::max(high, residual);
          }
          if (supportedWindow && largest <= refinementTolerances.linkDrift &&
              high - low <= refinementTolerances.windowDrift)
          {
            if (first + i < walkerJsons.size())
              walkerJsons[first + i]["crossingTestExtensions"].push_back(
                  {{"cycle", completedCycles}, {"crossings", test.crossings}, {"from", test.testCycles},
                   {"to", units * windowTestCycles}, {"reason", connected ? "everyLinkPassed" : "consistentBias"},
                   {"maxLinkResidual", largest}, {"windowResidual", high - low}});
            test.testCycles = units * windowTestCycles;
          }
        }
        continue;
      }
      const bool parent = (i && sameBounds(m, walkers[i - 1uz].tmmc)) ||
                          (i + 1uz < walkers.size() && sameBounds(m, walkers[i + 1uz].tmmc));
      bool checkCoverage = false;
      if (hybridTM && !parent && test.batchCounts.empty())
      {
        // Count only progress towards the trial and support thresholds.
        // Support can fall when a larger observation arrives. Only a new
        // high can restart the wait, so oscillations cannot mask a stall.
        std::size_t coverage = 0;
        for (const auto& link : fresh)
        {
          coverage += static_cast<std::size_t>(std::round(std::min(link.forwardTotal, 64.0)));
          coverage += static_cast<std::size_t>(std::round(std::min(link.reverseTotal, 64.0)));
          coverage += static_cast<std::size_t>(std::min(link.support(), reliableMass));
        }
        if (coverage > test.bestCoverage)
        {
          if (test.bestCoverage) test.lastCoverageProgress = completedCycles;
          test.bestCoverage = coverage;
        }
        checkCoverage = (refining || test.cycles >= windowTestCycles) &&
                        completedCycles >= std::max(test.refinementStart, test.lastCoverageProgress) + windowTestCycles &&
                        completedCycles >= test.lastCoverageCorrection + qualificationInterval;
      }
      bool stable = !hybridTM && previous.size() == links.size();
      bool hasEstimate = false;
      // A rare reverse move can dominate the global estimate even after
      // extensive exploration. Require coverage before starting a fresh
      // local measurement, then enforce full support on that measurement.
      const bool localCoverage = localFugacityRefinement && !refining && !parent &&
                                 test.cycles >= qualificationInterval &&
                                 std::ranges::all_of(window, &PooledLink::supported) &&
                                 std::ranges::all_of(m.cmatrix, [](const auto& row) { return rowTotal(row) >= 64.0; });
      const bool enterRefinement =
          hybridTM && !parent && !refining && (!test.recoveryLink || test.cycles >= windowTestCycles) &&
          (localCoverage || std::ranges::all_of(window, [](const PooledLink& link)
                                                { return link.supported() && link.support() >= reliableMass; }));
      if (hybridTM && !refining && !enterRefinement && !test.recoveryLink) extrapolateFrontier(window, fresh, m);
      // Qualification above the WL target requires new information across
      // the entire window. A gap or a stationary, stale pool is insufficient.
      bool pooledReady = stable && lastMass.size() == links.size();
      double cumulativeChange = 0.0, minimumChange = 0.0, maximumChange = 0.0;
      std::vector<double> correction(m.bias.size(), 0.0);
      for (std::size_t j = 0; j + 1uz < m.bias.size(); ++j)
      {
        const auto k = offset + j;
        correction[j + 1uz] = correction[j];
        const auto& link = window[j];
        if (refining && !m.lambdaChain() && !m.localCMatrix.empty() && preferGlobalCBMC(link, links[k]))
        {
          correction[j + 1uz] += -links[k].increment() - (m.bias[j + 1uz] - m.bias[j]);
          hasEstimate = true;
          continue;
        }
        const double strength = link.supported() ? link.support() : 0.0;
        // The stability snapshots already store separate trial totals per
        // direction. A blocked frontier must not wait for unrelated links
        // to stop improving, nor receive repeated pushes on stale evidence.
        const auto [few, many] = std::minmax(fresh[j].forwardTotal, fresh[j].reverseTotal);
        // A step with trials on both sides can keep its walkers on one of them as well. Below two units of support
        // the counts do not move the slope any more (see below), and it stays what they made of it before. For CBMC
        // of argon in FAU the step from 127 to 128 atoms had a slope of 13.9 log units where its counts gave 2.3,
        // with 1.5 units of support: one insertion in 137,000 carried them. The walker and its helpers stayed above
        // the step (a million trials at 128 atoms between two snapshots, none at 127), and the refinement waited
        // 315,000 cycles for it, until the window above had passed and helpers that started below the step took over.
        // Once a refinement has waited for longer than its longest batch, such a step counts as one that has not
        // been covered.
        const bool unsteered = refining && strength < 2.0 && stalledGrowth(test, completedCycles).has_value();
        const bool blocked = refining && test.batchCounts.empty() && (few < 64.0 || unsteered) && many >= 1000.0;
        bool correct = checkCoverage;
        bool accelerate = false;
        // (the trials since the snapshot: the totals of such a step say where its walkers were, not where they are)
        double recent = 0.0;
        if (blocked)
        {
          const auto& totals = test.coverageTrials.empty() ? test.stabilityTotals : test.coverageTrials;
          const auto index = test.coverageTrials.empty() ? linkFields * j + 2uz : 2uz * j;
          const double forward = fresh[j].forwardTotal - (totals.empty() ? 0.0 : totals[index]);
          const double reverse = fresh[j].reverseTotal - (totals.empty() ? 0.0 : totals[index + 1uz]);
          const auto trials = std::max(forward, reverse);
          // A handful of visits before the snapshot does not constitute
          // progress on the starved side in this interval.
          accelerate = std::min(forward, reverse) == 0.0 && trials >= 1000.0;
          correct = completedCycles >= test.stabilityCycle + qualificationInterval &&
                    (accelerate || (checkCoverage && trials > 0.0));
          // The totals of a step shrink when a window that shared it has left the pool, or has started its counts
          // anew, since the snapshot. A difference below nought is no number of trials: how many of the trials are
          // new is not known then, and such a step is not accelerated. (The snapshot is discarded at this barrier,
          // see 'refinementReady'.) Only a step that is accelerated reads the logarithms, and neither of its
          // differences is below nought. They were taken of every blocked step, also of a difference below minus
          // one, of which there is no logarithm.
          if (accelerate) recent = std::log1p(forward) - std::log1p(reverse);
        }
        const bool reopened = test.recoveryLink == j;
        const bool uncovered = few < 64.0 && many >= 64.0;
        const bool kept = !uncovered && unsteered && accelerate;
        if (correct && !enterRefinement && !reopened && (uncovered || kept))
        {
          // The row totals count swap trials from the two endpoints.
          // Lift the less visited side without changing its internal slopes.
          const double imbalance =
              kept ? recent : std::log1p(fresh[j].forwardTotal) - std::log1p(fresh[j].reverseTotal);
          if (std::abs(imbalance) > std::log(4.0))
          {
            // Accelerate only against an existing adverse slope. Never
            // drive a favourable slope further by more than the normal step.
            const double slope = m.bias[j + 1uz] - m.bias[j];
            const double limit = accelerate ? std::clamp(-std::copysign(1.0, imbalance) * slope, 1.0, 4.0) : 1.0;
            const double shift = std::clamp(0.5 * imbalance, -limit, limit);
            correction[j + 1uz] += shift;
            test.lastCoverageCorrection = completedCycles;
            if (first + i < walkerJsons.size())
              walkerJsons[first + i][refining ? "refinement" : "exploration"]["lastCoverageCorrection"] =
                  {{"cycle", completedCycles}, {"link", j}, {"logBiasShift", shift},
                   {"forwardTrials", fresh[j].forwardTotal}, {"reverseTrials", fresh[j].reverseTotal}};
          }
        }
        // A link that neither barrier has an estimate of does not keep a window from its test: the difference of the two
        // marks is nought. That is meant. Such a window goes to its test because its modification factor has reached the
        // target, for which its histogram was flat (the other way, 'pooledReady', asks for reliable counts of every
        // link), and the test passes only a window that is crossed, over that link too. Held back, it would wait with
        // a bias that hardly changes any more: a test that fails is what corrects the bias and raises the factor again.
        if (stable && std::abs(increments[k] - previous[k]) > poorlyConvergedIncrementError) stable = false;
        if (pooledReady)
        {
          pooledReady = stable && lastMass[k] >= reliableMass && mass[k] > lastMass[k] &&
                        std::abs(increments[k] - previous[k]) <= 0.1;
          if (pooledReady)
          {
            // Small systematic errors can accumulate along a long lambda chain.
            cumulativeChange += increments[k] - previous[k];
            minimumChange = std::min(minimumChange, cumulativeChange);
            maximumChange = std::max(maximumChange, cumulativeChange);
            pooledReady = maximumChange - minimumChange <= poorlyConvergedIncrementError;
          }
        }
        // Keep the split open while exploring. Both handoff paths require
        // bidirectional measurements. Restore the measured slope at the
        // reopened link before clearing the only counts that can repair it.
        if (reopened && !enterRefinement)
        {
          const auto& visits = m.wangLandauHistogram;
          if (!link.supported() || visits[j] == 0.0 || visits[j + 1uz] == 0.0) continue;
          // Do not wait for unrelated links. Restore this slope in full
          // below, but keep the exploration counts and qualification gates.
          test.recoveryLink.reset();
          if (first + i < walkerJsons.size())
          {
            auto& recoveries = walkerJsons[first + i]["biasRecoveries"];
            if (!recoveries.empty()) recoveries.back()["restoredCycle"] = completedCycles;
          }
        }
        const double current = m.bias[j + 1uz] - m.bias[j];
        double shift = 0.0;
        if (reopened || strength >= 2.0)
        {
          hasEstimate = true;
          if (hybridTM && strength < reliableMass)
          {
            const double limit = estimateLimit(link, m.lambdaChain());
            const double target = std::clamp(-link.increment(), -limit, limit);
            const double weight = 0.5 * strength / (strength + reliableMass);
            shift = reopened ? target - current : std::clamp(weight * (target - current), -1.0, 1.0);
          }
          else
          {
            const double weight = hybridTM ? 1.0 : 0.5 * strength / (strength + reliableMass);
            shift = weight * (-link.increment() - current);
          }
        }
        // Local refinement can start even below the two-sample update
        // threshold. Bound the actual inherited slope, not just its reference.
        if (enterRefinement && strength < reliableMass)
        {
          const double limit = estimateLimit(link, m.lambdaChain());
          shift = std::clamp(current + shift, -limit, limit) - current;
        }
        correction[j + 1uz] += shift;
      }

      // HybridTM limits individual weak links above. Only Wang-Landau
      // limits the range of the entire correction.
      const auto [low, high] = std::ranges::minmax(correction);
      if (high > low)
      {
        const double scale = hybridTM ? 1.0 : std::min(1.0, 2.0 / (high - low));
        for (std::size_t j = 0; j < m.bias.size(); ++j) m.bias[j] += scale * correction[j];
        const double largest = std::ranges::max(m.bias);
        for (auto& b : m.bias) b -= largest;
        ++updated;
      }

      if (enterRefinement)
      {
        // Keep the learned bias. Do not certify a final window using the
        // configurations that initially filled it, including a failed test.
        test.refining = true;
        test.resetStability();
        test.stabilityCycle = test.refinementStart = test.batchCycle = completedCycles;
        test.bestCoverage = test.lastCoverageProgress = 0uz;
        test.localReferencesAdjusted = false;
        test.recenteredWeakLinks.clear();
        test.lastCoverageCorrection = 0uz;
        test.batchCounts.clear();
        test.batchDuration = 0uz;
        test.batchDisagreed = false;
        test.batchTotals.clear();
        test.batchMembers.clear();
        test.recoveryLink.reset();
        test.travelWait = 0uz;
        // (local counts were set aside when the test failed)
        if (test.failedTests && !localFugacityRefinement) retainCounts(*this, first + i);
        m.clearStatisticsKeepBias();
        test.squares.clear();
        test.maxUp.clear();
        test.maxDown.clear();
        if (localFugacityRefinement)
        {
          // Reserve the first entrant's reference for every shared link,
          // including neighbours starting at this same barrier. The bias
          // supplies a provisional slope if a global estimate is weak.
          m.localCMatrix.assign(m.cmatrix.size(), double3{});
          m.localFugacityRatio.assign(m.cmatrix.size() + 1uz, 1.0);
          test.localMaxUp.assign(m.cmatrix.size(), 0.0);
          test.localMaxDown.assign(m.cmatrix.size(), 0.0);
          test.localAttemptStart.clear();
          for (std::size_t j = 0; j < window.size(); ++j)
          {
            auto& ratio = refined[offset + j].fugacityRatio;
            // Without a neighbour that fixes the reference, continue at the one of the retained counts.
            if (!(ratio > 0.0)) ratio = retained[offset + j].counts.fugacityRatio;
            if (!(ratio > 0.0))
            {
              const double slope = window[j].support() >= reliableMass
                                       ? -window[j].increment()
                                       : std::clamp(m.bias[j + 1uz] - m.bias[j], -provisionalSlopeLimit,
                                                    provisionalSlopeLimit);
              ratio = std::exp(std::clamp(slope, -60.0, 60.0));
            }
            m.localFugacityRatio[j + 1uz] = ratio;
          }
          if (first + i < walkerJsons.size())
          {
            walkerJsons[first + i]["localRefinementRatios"] =
                std::vector<double>(m.localFugacityRatio.begin() + 1, m.localFugacityRatio.end() - 1);
            // The links that start without reliable counts, with what was known about each of them. Their first
            // references decide how long the refinement takes: for CBMC in full pores they were up to 14 log units
            // from the ones that balance the steps, and cost 80,000 to 250,000 cycles.
            auto weak = nlohmann::json::array();
            for (std::size_t j = 0; j < window.size(); ++j)
            {
              const double support = window[j].supported() ? window[j].support() : 0.0;
              if (support >= reliableMass) continue;
              weak.push_back({{"link", j}, {"support", support}, {"biasIncrement", m.bias[j + 1uz] - m.bias[j]},
                              {"logRatio", std::log(m.localFugacityRatio[j + 1uz])}});
              if (support > 0.0) weak.back()["estimate"] = -window[j].increment();
            }
            if (!weak.empty())
              walkerJsons[first + i]["weakLinksAtRefinementStart"].push_back(
                  {{"cycle", completedCycles}, {"links", std::move(weak)}});
          }
        }
        if (first + i < walkerJsons.size())
        {
          walkerJsons[first + i]["refinementStarts"].push_back(completedCycles);
          walkerJsons[first + i]["refinement"] = {{"startCycle", completedCycles}};
        }
        continue;
      }
      const bool reachedTarget = !hybridTM && m.wangLandauFactor <= wangLandauTarget;
      if (hybridTM)
      {
        if (!refining || needsAdjustment(m)) continue;
        auto* report = first + i < walkerJsons.size() ? &walkerJsons[first + i]["refinement"] : nullptr;
        const auto from = carried.begin() + static_cast<std::ptrdiff_t>(offset);
        const auto retainedInWindow =
            static_cast<std::size_t>(std::count(from, from + static_cast<std::ptrdiff_t>(window.size()), true));
        if (report) (*report)["retainedLinks"] = retainedInWindow;
        if (!refinementReady(test, window, fresh, walkers, tests, m, completedCycles, qualificationInterval,
                             numberOfEquilibrationCycles, high - low, refinementTolerances, report))
          continue;
        // (a parent window is not tested)
        if (!parent && hasEstimate)
        {
          const auto own = poolLinks(walkers.subspan(i, 1uz), minMacrostate, maxMacrostate, 0uz, 1uz,
                                     tests.subspan(i, 1uz), true);
          if (awaitsTravel(test, m, window, std::span(own).subspan(offset, window.size()), completedCycles,
                           numberOfEquilibrationCycles, hybridTravelBudget(*this, first + i),
                           2.0 * refinementTolerances.windowDrift, report))
            continue;
        }
      }
      else if (!stable || !(reachedTarget || pooledReady))
        continue;
      if (!parent && hasEstimate) beginTest(first + i, !reachedTarget);
    }
    // Finish bias updates at the old references before changing any owner,
    // including windows that joined at this barrier. Keep global statistics.
    if (localFugacityRefinement)
    {
      for (std::size_t i = 0; i < walkers.size(); ++i)
      {
        auto& m = walkers[i].tmmc;
        if (!needsAdjustment(m)) continue;
        auto& test = windowTravelTests[first + i];
        const auto offset = (m.minMacrostate - minMacrostate) * m.lambdaBinCount();
        bool provisional = false;
        bool repair = false;
        bool unblocked = false;
        for (std::size_t j = 0; j + 1uz < m.bias.size(); ++j) unblocked |= stalled[offset + j];
        // The other links of the window lose their counts with the rows that they share with the link whose reference
        // changes. They keep a part of them, as after a test that failed.
        if (!m.lambdaChain()) retainCounts(*this, first + i);
        for (std::size_t j = 0; j + 1uz < m.bias.size(); ++j)
        {
          if (newReferences[offset + j] <= 0.0) continue;
          if (first + i < walkerJsons.size())
            walkerJsons[first + i]["referenceChanges"].push_back(
                {{"cycle", completedCycles}, {"link", m.minMacrostate + j / m.lambdaBinCount()},
                 {"from", std::log(m.localFugacityRatio[j + 1uz])}, {"to", std::log(newReferences[offset + j])},
                 {"support", refined[offset + j].supported() ? refined[offset + j].support() : 0.0},
                 {"emergency", static_cast<bool>(emergency[offset + j])},
                 {"stalled", static_cast<bool>(stalled[offset + j])}});
          m.localFugacityRatio[j + 1uz] = newReferences[offset + j];
          repair |= emergency[offset + j];
          if (refined[offset + j].support() < reliableMass)
          {
            if (test.recenteredWeakLinks.empty()) test.recenteredWeakLinks.resize(m.bias.size() - 1uz);
            test.recenteredWeakLinks[j] = 1;
            provisional = true;
          }
        }
        if (repair && m.lambdaChain())
        {
          // Fractional trials have independent directional denominators.
          // Preserve the other direction of each row and all untouched links.
          test.localAttemptStart.resize(m.lambdaAttempts.size());
          for (std::size_t j = 0; j + 1uz < m.bias.size(); ++j)
          {
            if (newReferences[offset + j] <= 0.0) continue;
            m.localCMatrix[j].z = m.localCMatrix[j + 1uz].x = 0.0;
            test.localMaxUp[j] = test.localMaxDown[j + 1uz] = 0.0;
            if (!test.localSquares.empty()) test.localSquares[j].z = test.localSquares[j + 1uz].x = 0.0;
            test.localAttemptStart[j].z = m.lambdaAttempts[j].z;
            test.localAttemptStart[j + 1uz].x = m.lambdaAttempts[j + 1uz].x;
          }
        }
        else
        {
          // Integer CBMC shares the row denominator across directions.
          std::ranges::fill(m.localCMatrix, double3{});
          test.localAttemptStart = m.lambdaAttempts;
          test.localSquares.clear();
          std::ranges::fill(test.localMaxUp, 0.0);
          std::ranges::fill(test.localMaxDown, 0.0);
        }
        // An inherited overlap reference must not consume the opportunity
        // to balance interior links that had no reliable measurement yet.
        test.localReferencesAdjusted = reliableWindows[i];
        test.resetStability();
        test.stabilityCycle = test.refinementStart = test.batchCycle = completedCycles;
        test.bestCoverage = test.lastCoverageProgress = 0uz;
        // (only a stalled link changes the reference of a window with a saved batch)
        test.batchCounts.clear();
        test.batchDuration = 0uz;
        test.batchDisagreed = false;
        test.batchTotals.clear();
        test.batchMembers.clear();
        if (first + i < walkerJsons.size())
        {
          auto& json = walkerJsons[first + i];
          auto& report = json["refinement"];
          if (unblocked) report["stalledReferenceCycle"] = completedCycles;
          if (repair) report["emergencyReferenceCycle"] = completedCycles;
          if (provisional) report["weakLinkAdjustmentCycle"] = completedCycles;
          else if (test.localReferencesAdjusted) report["localReferenceAdjustmentCycle"] = completedCycles;
          else report["inheritedReferenceCycle"] = completedCycles;
          report.erase("lastCheck");
          report.erase("lastComparison");
          report.erase("cumulativeBias");
          json["localRefinementRatios"] =
              std::vector<double>(m.localFugacityRatio.begin() + 1, m.localFugacityRatio.end() - 1);
        }
      }
      for (std::size_t k = 0; k < stalled.size(); ++k)
      {
        if (!stalled[k]) continue;
        // (a later refinement must not take the old reference from the record)
        retained[k] = {};
        const auto bins = systems[first].tmmc.lambdaBinCount();
        std::print(stream, "Equilibration cycle {} at {} K: reference of the stalled link {} -> {} (lambda bin {}) "
                           "moved from {:.3f} to {:.3f} log units\n",
                   completedCycles, temperatures[t], minMacrostate + k / bins, minMacrostate + k / bins + 1uz, k % bins,
                   std::log(refined[k].fugacityRatio), std::log(newReferences[k]));
      }
    }
    previous = std::move(increments);
    lastMass = std::move(mass);
    outputJson["output"]["tmmc"]["sharedBiasUpdates"].push_back(
        {{"cycle", completedCycles}, {"temperature", temperatures[t]}, {"links", links.size()},
         {"supported", supported}, {"compared", compared}, {"maxIncrementChange", drift},
         {"updated", updated}, {"testsStarted", started}, {"pooledTestsStarted", pooledStarts}});
    std::print(stream, "Equilibration cycle {} at {} K: shared bias, {}/{} links supported, {} updates, "
                       "{} tests started ({} via pooled estimates)\n",
               completedCycles, temperatures[t], supported, links.size(), updated, started, pooledStarts);
  }
}

static double ceilingSupport(std::span<const PooledLink> links, std::size_t bins)
{
  // Check every lambda hop in the same three integer increments used to
  // characterize the declining tail. A rare outlier can dominate any hop.
  const auto tail = links.last(std::min(links.size(), 3uz * bins));
  return std::ranges::min(tail | std::views::transform([](const PooledLink& link)
                                                       { return link.supported() ? link.support() : 0.0; }));
}

static std::vector<double> ceilingLogIncrements(std::span<const PooledLink> links, std::size_t bins)
{
  const auto upper = links.size() / bins;
  std::vector<double> increments(upper, 0.0);
  for (std::size_t n = 0; n < upper; ++n)
  {
    for (std::size_t k = n * bins; k < (n + 1uz) * bins; ++k)
    {
      const auto& link = links[k];
      // Lambda denominators count twice the directional attempts. Integer
      // CBMC counts the entire source row, including rejected growths. Require
      // at least two expected acceptances each way to discount isolated hits.
      // At the reference of a refinement the support that it asks for suffices.
      const bool refined = link.fugacityRatio > 0.0 && link.support() >= reliableMass;
      if (!link.supported() || (bins == 1uz && !refined && std::min(link.up, link.down) < 2.0))
      {
        increments[n] = -1e300;
        break;
      }
      increments[n] += link.increment();
    }
  }
  return increments;
}

// A step of integer CBMC with ample insertions and hardly any deletions. Two expected deletions, the least that
// measures a step, would still leave it favourable at f0. How favourable is not known, but the loadings below it are
// then less probable than the one above it, and the end of the range does not depend on them.
static bool lacksDeletions(const PooledLink& link, double delta)
{
  return link.up >= reliableMass && link.down < 2.0 &&
         2.0 * link.forwardTotal < link.up * link.reverseTotal * std::exp(std::min(700.0, delta));
}

// The lowest loading that an estimate of the end needs. The highest step without deletions separates it from all lower
// loadings. Leaving those out makes the end somewhat more probable, never less. At least three steps have to remain,
// which is what an estimate asks for. A single such step used to prevent every estimate, also far below the end: in
// full pores with strong adsorption no check of the range came about for as long as the last window was exploring.
static std::size_t connectedAnchor(std::span<const PooledLink> links, std::size_t bins, std::size_t anchor,
                                   double delta)
{
  if (bins > 1uz) return anchor;
  for (auto n = links.size(); n-- > anchor;)
  {
    if (!(ceilingLogIncrements(links.subspan(n, 1uz), 1uz).front() > -1e299) && lacksDeletions(links[n], delta))
      return n + 4uz <= links.size() ? n + 1uz : anchor;
  }
  return anchor;
}

// The acceptance at saturation of the deletion that goes back over a measured step, from its insertions in the counts
// at saturation and its increment. Where the refinement measured the step, those counts hardly have any deletions.
static double deletionAcceptance(const PooledLink& saturated, double increment)
{
  return saturated.up / saturated.forwardTotal * std::exp(-increment);
}

// An initial scout can overshoot just as an extension can. A hard rejection
// identifies a blocked interval, but only a measured, declining prefix can
// establish that the tail is negligible at the proposed integer endpoint.
static std::optional<std::size_t> blockedCeilingProposal(nlohmann::json& stats, std::span<const PooledLink> links,
    std::size_t bins, std::size_t anchor, std::size_t floor, double delta, double loadingLimit, std::size_t cycle)
{
  const auto upper = links.size() / bins;
  const auto first = std::max(anchor + 3uz, floor);
  for (auto n = first; n < upper; ++n)
  {
    const auto interval = links.subspan(n * bins, bins);
    // Fractional denominators count twice the directional attempts.
    const double factor = bins > 1uz ? 2.0 : 1.0;
    const auto gap = std::ranges::find_if(interval, [factor](const auto& hop)
                                          { return hop.up == 0.0 && hop.forwardTotal >= factor * 10000.0; });
    if (gap == interval.end()) continue;
    const double trials = gap->forwardTotal / factor;
    const auto link = n * bins + static_cast<std::size_t>(gap - interval.begin());
    auto increments = ceilingLogIncrements(links.first(n * bins), bins);
    for (auto& x : increments) x += delta;
    const auto tail = std::span<const double>(increments).subspan(anchor);
    const auto estimate = estimateCeiling(anchor, first, n, std::array{tail}, 1.e-6, loadingLimit);
    if (!estimate) break;
    // Keep every measured secondary peak. Move outward if the preferred
    // retained endpoint itself has weak support.
    auto retained = estimate->proposal;
    while (retained <= n && ceilingSupport(links.first(retained * bins), bins) < reliableMass) ++retained;
    if (retained > n) break;
    const auto prefix = links.first(retained * bins);
    const auto bound = estimateCeiling(anchor, retained, retained, std::array{tail.first(retained - anchor)}, 1.e-6,
                                       loadingLimit);
    // Reaching the floor means both the edge and geometric tail passed,
    // including the case where the tail probability underflows to zero.
    if (!bound || bound->contractionStop != "floor") break;
    auto& checks = stats["blockedCeilingChecks"];
    const double retainedMass = std::min(prefix.back().up, prefix.back().down);
    // The retained prefix may belong to parked walkers. Require new
    // failed attempts at the gap and reject a reset of the retained pool.
    const bool confirmed = !checks.empty() && checks.back().at("maximum") == upper &&
                           checks.back().at("link") == link && checks.back().at("proposal") == retained &&
                           checks.back().at("cycle").get<std::size_t>() + 5000uz == cycle &&
                           trials > checks.back().at("trials").get<double>() &&
                           retainedMass >= checks.back().at("retainedMass").get<double>();
    checks.push_back({{"cycle", cycle}, {"maximum", upper}, {"link", link}, {"trials", trials},
                      {"proposal", retained}, {"retainedMass", retainedMass}, {"retainedEdge", bound->boundaryProbability},
                      {"estimatedTail", bound->tailEstimate}, {"confirmed", confirmed}});
    if (confirmed) return retained;
    break;
  }
  return std::nullopt;
}

// A hop without any acceptance has its own test, which needs ten thousand attempts and new ones at each check. While
// that test makes progress, the measured part of the range leaves the decision to it. A check that repeats the one
// before without a new attempt is no progress: no walker comes there any more.
static bool blockedHopPending(const nlohmann::json& stats, std::size_t cycle)
{
  const auto checks = stats.find("blockedCeilingChecks");
  if (checks == stats.end() || checks->empty() || checks->back().at("cycle") != cycle) return false;
  const auto& last = checks->back();
  if (checks->size() < 2uz) return true;
  const auto& previous = (*checks)[checks->size() - 2uz];
  return previous.at("maximum") != last.at("maximum") || previous.at("link") != last.at("link") ||
         last.at("trials").get<double>() > previous.at("trials").get<double>();
}

// The lowest ceiling that agrees with the earlier checks. A ceiling whose stable, well-supported bias gave it a clear
// probability must be kept, and one that missed too much of the loading must be exceeded. With 'proposed' that is by as
// much as the check asked for. A ceiling that a production found too low is always exceeded.
static std::size_t lowestMeasuredCeiling(const nlohmann::json& checks, double loadingLimit, bool proposed = false)
{
  std::size_t lowest = 0uz;
  for (const auto& check : checks)
  {
    if (check.value("production", false))
      lowest = std::max(lowest, proposed ? check.at("tailProposal").get<std::size_t>()
                                         : check.at("maximum").get<std::size_t>() + 1uz);
    const double edge = check.value("pooledEdge", 0.0);
    if (!check.value("wallReady", false) || !check.value("wallStable", false) ||
        check.value("tailSupport", 0.0) < reliableMass || edge <= 1.e-5)
      continue;
    const bool tooSmall = check.value("missingLoading", 0.0) > loadingLimit;
    lowest = std::max(lowest, check.value("maximum", 0uz) + (tooSmall ? 1uz : 0uz));
    if (tooSmall && proposed) lowest = std::max(lowest, check.value("tailProposal", 0uz));
  }
  return lowest;
}

// A range that starts too wide has loadings at its top that no walker reaches for a long time. A single unmeasured step
// up there leaves the whole tail without an estimate, and the windows above the real end of the isotherm keep
// equilibration waiting. The measured part below can already show that everything above a lower loading is negligible.
// Such a part can only shorten the range, and its own last loading has to be as improbable as the end of a fully
// measured range that is shortened: nothing is known about the loadings above it.
static std::optional<std::size_t> measuredCeilingProposal(nlohmann::json& stats, std::span<const PooledLink> links,
    std::span<const double> tail, std::size_t bins, std::size_t anchor, std::size_t floor, double contractionLimit,
    double negligibleEdge, double loadingLimit, std::size_t cycle)
{
  const auto upper = anchor + tail.size();
  const auto steps = static_cast<std::size_t>(
      std::ranges::find_if(tail, [](double x) { return !(x > -1e299); }) - tail.begin());
  const auto top = anchor + steps;
  if (top >= upper || top < floor) return std::nullopt;
  const auto measured = tail.first(steps);
  const auto estimate = estimateCeiling(anchor, floor, top, std::array{measured}, contractionLimit, loadingLimit);
  if (!estimate || estimate->contractionStop == "growth") return std::nullopt;
  // The walk also answers with the top when the top itself did not pass.
  if (estimate->proposal == top)
  {
    const auto bound = estimateCeiling(anchor, top, top, std::array{measured}, contractionLimit, loadingLimit);
    if (!bound || bound->contractionStop != "floor") return std::nullopt;
  }
  // An earlier range with a stable, well-supported bias is not overruled by the first counts of a new one.
  const auto earlier = stats.find("ceilingSafetyChecks");
  const auto proposal =
      std::max(estimate->proposal, earlier == stats.end() ? 0uz : lowestMeasuredCeiling(*earlier, loadingLimit));
  if (proposal > top) return std::nullopt;
  const auto retained = links.first(proposal * bins);
  const double support = ceilingSupport(retained, bins);
  const bool accepted = estimate->boundaryProbability < negligibleEdge && support >= reliableMass;
  stats["measuredCeilingChecks"].push_back(
      {{"cycle", cycle}, {"maximum", upper}, {"measured", top}, {"edge", estimate->boundaryProbability},
       {"tailProposal", proposal}, {"contractionStop", estimate->contractionStop},
       {"estimatedTail", estimate->tailEstimate}, {"retainedSupport", support},
       {"retainedMass", std::min(retained.back().up, retained.back().down)},
       {"proposal", accepted ? proposal : upper}});
  if (!accepted) return std::nullopt;
  return proposal;
}

// The lowest end of the range that keeps the loading. An end passes when the loadings that were measured above it, and
// four further ones beyond the end itself, each change the mean loading at the highest pressure by less than the limit.
// The second part is the test that makes a range grow.
// It extrapolates from the end with the flatter of the two steps below it, also where the loadings above the end were
// measured. Below a kink in the distribution that overrules the counts: in FAU the steps up to 130 atoms cost a factor
// of two each and the ones above it a factor of twenty. For the last 'trusted' loadings the counts decide instead: an
// end among them also passes when the loadings measured above it, together with the four beyond the last of them,
// change the loading by less than the limit.
static std::optional<std::size_t> sufficientCeiling(std::span<const double> slopes, std::size_t lower,
                                                    std::size_t floor, double limit, std::size_t trusted = 0uz)
{
  const auto size = slopes.size();
  std::vector<double> weights(size + 1uz, 0.0);
  for (std::size_t i = 0; i < size; ++i) weights[i + 1uz] = weights[i] + slopes[i];
  const double peak = std::ranges::max(weights);
  double total = 0.0, mean = 0.0;
  for (std::size_t i = 0; i <= size; ++i)
  {
    weights[i] = std::exp(weights[i] - peak);
    total += weights[i];
    mean += static_cast<double>(lower + i) * weights[i];
  }
  mean /= total;
  std::optional<std::size_t> proposal;
  double above = 0.0, outside = 0.0;
  for (std::size_t i = size; i >= 2uz && lower + i >= floor; --i)
  {
    const double end = static_cast<double>(lower + i);
    const double beyond = missingLoading(weights[i] / total, std::max(slopes[i - 1uz], slopes[i - 2uz]), end, mean);
    if (i == size) outside = beyond;
    const double measured = above / (total * mean);
    const bool counted = i < size && size - i <= trusted && measured + outside <= limit;
    if ((beyond > limit || measured > limit) && !counted) break;
    proposal = lower + i;
    above += weights[i] * (end - mean);
  }
  return proposal;
}

// Statistics that settle a step: sixteen expected acceptances in each direction, none of them dominant.
static bool reliableLink(const PooledLink& link, std::size_t bins)
{
  return link.supported() && link.support() >= reliableMass &&
         (bins > 1uz || std::min(link.up, link.down) >= reliableMass);
}

// The links for which the refinement of a window waits. It tests a window only when each of its links has reliable
// support in the counts of the refinement, to which the retained counts add. The counts of the whole run can hide that
// a link does not get there. For CBMC of argon in FAU a correction of the bias sent the walkers once through the last
// link of a range of 133 atoms: 15 units of acceptance probability within 35,000 cycles, and 4 more in the 570,000
// cycles after that. In the counts of the run the link was reliable from then on, with an increment that was 60 times
// too high and fell at every check, while its window waited for it until the limit of the equilibration.
// A link is stalled when the refinement has waited for longer than its longest batch and would wait for this link at
// least as long again, the measure that also moves the reference of a link.
struct AwaitedLinks
{
  std::vector<bool> awaited;
  std::vector<bool> stalled;
};

static AwaitedLinks awaitedLinks(const ParallelTMMC& driver, std::span<const WindowTravelTest> tests,
                                 std::size_t upper, std::size_t cycle)
{
  const auto& walkers = driver.systems;
  const auto bins = walkers.front().tmmc.lambdaBinCount();
  AwaitedLinks result{std::vector<bool>(upper * bins, false), std::vector<bool>(upper * bins, false)};
  const auto refining = [](const WindowTravelTest& test) { return test.refining && !test.biasHeld && !test.passed; };
  if (tests.size() != walkers.size() || std::ranges::none_of(tests, refining)) return result;
  auto counts = poolLinks(walkers, 0uz, upper, 0uz, 1uz, tests, true);
  if (!driver.retainedLinks.empty()) counts = withRetained(std::move(counts), driver.retainedLinks.front());
  for (std::size_t id = 0; id < walkers.size(); ++id)
  {
    if (!refining(tests[id])) continue;
    const auto growth = stalledGrowth(tests[id], cycle);
    const auto& m = walkers[id].tmmc;
    for (auto k = m.minMacrostate * bins; k < std::min(m.maxMacrostate * bins, counts.size()); ++k)
    {
      const double support = counts[k].supported() ? counts[k].support() : 0.0;
      if (support >= reliableMass) continue;
      result.awaited[k] = true;
      if (growth && support * *growth < reliableMass) result.stalled[k] = true;
    }
  }
  return result;
}

// Whether the steps below a needed end have stopped on their way to reliable statistics. 'weakest' is the smallest
// support among them. The checks keep what it was at each of them since they first asked for this end of this range,
// back to the last check that is a longest batch of a refinement old. The steps are stalled when there is such a
// check and the gain since then, over as long again, leaves them short of reliable support.
static bool stalledBelowEnd(nlohmann::json& stats, std::size_t maximum, std::size_t needed, double weakest,
                            std::size_t cycle)
{
  auto& wait = stats["neededCeilingWait"];
  if (!wait.is_object() || wait.value("maximum", 0uz) != maximum || wait.value("needed", 0uz) != needed)
    wait = {{"maximum", maximum}, {"needed", needed}, {"points", nlohmann::json::array()}};
  auto& points = wait["points"];
  if (points.empty() || points.back().at(0).get<std::size_t>() < cycle) points.push_back({cycle, weakest});
  // Keep the last point that is old enough, and those after it.
  const auto old = [&](const nlohmann::json& point)
  { return point.at(0).get<std::size_t>() + maximumRefinementBatchCycles <= cycle; };
  while (points.size() > 1uz && old(points[1])) points.erase(points.begin());
  const auto& first = points.front();
  if (!old(first)) return false;
  const double batches = static_cast<double>(cycle - first.at(0).get<std::size_t>()) /
                         static_cast<double>(maximumRefinementBatchCycles);
  return weakest + (weakest - first.at(1).get<double>()) / batches < reliableMass;
}

// A range can hold loadings at its top that hardly collect statistics. In pores that are nearly full an insertion is
// accepted once in a hundred thousand attempts, and each further loading is ten times worse: CBMC of argon in FAU
// passed its tests in 400,000 cycles with a range of 132 atoms, and not in a million with 133, 134 or 136. The window
// at the top then waits for loadings that do not change the isotherm. Sampling does not settle them, but the steps
// below them do: when these are reliable and show that everything above a lower loading changes the loading at the
// highest pressure by less than half of what makes a range grow, the range ends there. The half keeps the shortened
// range from growing at the next check. A top with reliable steps is left alone, because its window can pass: as long
// as that window is on its way to a test. It is while it is tested, and while its refinement has not lasted longer
// than its longest batch, after which a bias that has settled is tested anyway. A refinement beyond that has a bias
// that does not settle, and a failed test tells the same about the travel. Reliable counts do not make such a window
// pass: for CBMC of argon in FAU a range of 134 atoms, of which 132 were needed, had reliable steps at every check
// from cycle 235,000 on, while its last window refined without a test until cycle 294,000 and then failed one. The
// range was shortened at cycle 365,000, when a step had lost its support, and the run passed at 442,575. Runs of the
// same system that were shortened before cycle 200,000 passed before 280,000.
// A step for which a refinement waits is such a step without reliable statistics, whatever the counts of the run say
// about it. These counts then do not tell what lies above it either: the steps below the first of them decide alone,
// with the same extrapolation that would make a range grow from there.
// A refinement that has only just begun waits for every step, which tells nothing about the top: the steps below the
// new end must not be waited for as well, unless a step above it is stalled. In FAU the step from 131 to 132 atoms is
// three times as slow as the ones below it and the step to 133 ten times. The refinement waited for both, and a range
// of 133 atoms was shortened only at cycle 955,000 of a million, when the lower one had its support.
// The floor of the scouts does not hold here. It guards against the first counts of a new range, and the plateau of a
// scout that started from full pores is no equilibrium where molecules are this hard to insert and to remove: in FAU
// it stayed at 131.5 atoms, with an equilibrium loading of 128.0. Kept are the loadings that a scout reached from the
// empty pores, and an earlier range with a stable, well-supported bias.
// The steps below the new end have to be reliable, and they only become so while walkers visit them. A window at the
// top that cannot reach its last loadings is never tested, and the push that makes a walker cover its window holds it
// and its helpers at the highest loading that they reached. For CBMC of argon in FAU two ranges of 140 and 141 atoms,
// of which 132 were needed, had 60 million trials at 134 to 136 atoms in 60,000 cycles and not one at 133 atoms or
// below: the step from 131 to 132 atoms kept 4.5 and 14.1 expected insertions, where 16 make it reliable, and the
// runs were still waiting for it at cycle 600,000. Such a step is stalled in the sense of a refinement: the checks
// have asked for the same end for longer than the longest batch, and at its rate over that time the step would not be
// reliable after as long again. Its counts still measure the step, and the walkers reach it only once the range ends
// there, so the range is shortened on them.
static std::optional<std::size_t> neededCeilingProposal(const ParallelTMMC& driver, nlohmann::json& stats,
    std::span<const PooledLink> links, std::span<const WindowTravelTest> tests, std::span<const double> tail,
    std::size_t bins, std::size_t anchor, double loadingLimit, std::size_t cycle)
{
  const auto upper = anchor + tail.size();
  const auto measured = static_cast<std::size_t>(
      std::ranges::find_if(tail, [](double x) { return !(x > -1e299); }) - tail.begin());
  const nlohmann::json::json_pointer visited("/initialization/ceilingScouts/highestScoutPeak");
  if (measured < 3uz || !driver.outputJson.contains(visited)) return std::nullopt;
  const auto earlier = stats.find("ceilingSafetyChecks");
  const auto floor = std::max({driver.outputJson.at(visited).get<std::size_t>(), driver.numberOfWindows + 2uz,
                               earlier == stats.end() ? 0uz : lowestMeasuredCeiling(*earlier, loadingLimit)});
  const auto [awaited, stalled] = awaitedLinks(driver, tests, upper, cycle);
  const auto waiting = [&](std::size_t k) { return k < awaited.size() && awaited[k]; };
  const auto stalls = [&](std::size_t k) { return k < stalled.size() && stalled[k]; };
  const auto reliable = [&](std::size_t k) { return reliableLink(links[k], bins); };
  // Whether a window that holds loadings above an end is no longer on its way to a test (see above).
  const auto overdueAbove = [&](std::size_t end)
  {
    const auto& walkers = driver.systems;
    if (tests.size() != walkers.size()) return false;
    for (std::size_t id = 0; id < walkers.size(); ++id)
    {
      const auto& test = tests[id];
      if (walkers[id].tmmc.maxMacrostate <= end || test.biasHeld || test.passed) continue;
      if (test.failedTests > 0uz) return true;
      if (test.refining && cycle > test.refinementStart + maximumRefinementBatchCycles) return true;
    }
    return false;
  };
  // A stalled step does not get the statistics that its window needs, and what it took to stall tells that its
  // loading is improbable. When the counts of the run are reliable for it and for the steps above it, they tell how
  // improbable, and the loadings above an end are counted as they were measured. In FAU the steps to 131 and to 132
  // atoms came out two and seven times too probable in one run, after a burst of insertions at an unrelaxed packing.
  // The extrapolation from 132 atoms then asked for a range of 133, whose last step was measured and was stalled:
  // the range was shortened at cycle 950,000 of a million, where the counts gave 132 atoms from cycle 520,000 on.
  std::size_t trusted = 0uz;
  const auto reliableStep = [&](std::size_t n)
  {
    for (auto k = n * bins; k < (n + 1uz) * bins; ++k)
      if (k >= links.size() || !reliable(k)) return false;
    return true;
  };
  while (trusted < measured && reliableStep(anchor + measured - 1uz - trusted)) ++trusted;
  bool stalledTop = false;
  for (auto k = (anchor + measured - trusted) * bins; k < (anchor + measured) * bins; ++k)
    stalledTop = stalledTop || stalls(k);
  if (!stalledTop) trusted = 0uz;
  // The steps below the first one above the anchor for which a refinement waits.
  auto reached = measured;
  for (std::size_t k = anchor * bins; k < (anchor + measured) * bins; ++k)
  {
    if (!waiting(k)) continue;
    reached = k / bins - anchor;
    break;
  }
  std::optional<std::size_t> proposal;
  const auto evaluate = [&](std::size_t steps)
  {
    if (steps < 3uz) return;
    const auto counted = steps == measured ? trusted : 0uz;
    const auto needed = sufficientCeiling(tail.first(steps), anchor, floor, 0.5 * loadingLimit, counted);
    if (!needed || *needed >= upper) return;
    const auto last = *needed * bins;
    bool settled = true, sampled = true, waitedBelow = false, waitedAbove = false, stalledAbove = false;
    // (what 'reliableLink' asks of a step, as one number: the smallest of the three steps below the end)
    double weakest = std::numeric_limits<double>::max();
    for (auto k = last - std::min(last, 3uz * bins); k < last; ++k)
    {
      settled = settled && reliable(k);
      waitedBelow = waitedBelow || waiting(k);
      const auto& link = links[k];
      const double mass = !link.supported() ? 0.0
                          : bins > 1uz      ? link.support()
                                            : std::min({link.support(), link.up, link.down});
      weakest = std::min(weakest, mass);
    }
    for (auto k = last; k < links.size(); ++k)
    {
      sampled = sampled && reliable(k);
      waitedAbove = waitedAbove || waiting(k);
      stalledAbove = stalledAbove || stalls(k);
    }
    if ((waitedAbove && !waitedBelow) || stalledAbove) sampled = false;
    const bool overdue = sampled && overdueAbove(*needed);
    // Steps below the end that are measured and no longer become reliable (see above). Judged on all measured steps
    // only: the second evaluation asks for another end, and must not restart the wait for this one.
    bool stalledBelow = false;
    if (steps == measured)
    {
      if (settled)
        stats.erase("neededCeilingWait");
      else
        stalledBelow = stalledBelowEnd(stats, upper, *needed, weakest, cycle);
    }
    const bool accepted = (settled || stalledBelow) && (!sampled || overdue);
    nlohmann::json check = {{"cycle", cycle}, {"maximum", upper}, {"measured", anchor + steps}, {"floor", floor},
                            {"needed", *needed}, {"retainedReliable", settled}, {"aboveReliable", sampled},
                            {"proposal", accepted ? *needed : upper}};
    if (reached < measured) check["awaited"] = anchor + reached;
    if (stalledAbove) check["stalled"] = true;
    if (stalledBelow) check["stalledBelow"] = weakest;
    if (overdue) check["overdue"] = true;
    if (counted) check["countedSteps"] = counted;
    stats["neededCeiling"] = check;
    if (!accepted) return;
    stats["neededCeilingChecks"].push_back(std::move(check));
    proposal = needed;
  };
  // All measured steps first. Without a proposal from them, the steps below the first one that is waited for.
  evaluate(measured);
  if (!proposal && reached < measured) evaluate(reached);
  return proposal;
}

// 'densest' is the loading that the walker needs to have from which the scout starts. That is the highest loading that
// the scout from the empty pores visited, unless a range closes below it (see closeCeiling).
static std::optional<NitrogenBETScoutPoint> runDenseCeilingScout(ParallelTMMC& driver, std::size_t completedCycles,
                                                                 std::optional<std::size_t> densest = std::nullopt)
{
  const auto& scout = *driver.nitrogenBETFillingCeiling;
  // Relax a copy of a dense walker at P0 without any window or TMMC
  // weights. Start the scout at the decoupled endpoint.
  auto count = [](const System& s) { return s.numberOfIntegerMoleculesPerComponent[s.tmmcComponent()]; };
  // The walker of the last window visits its dense end only now and then. Its helpers can be there as well.
  const System* walker = &*std::ranges::max_element(driver.systems, {}, count);
  for (const auto& helper : driver.equilibrationHelpers)
    if (count(helper.system) > count(*walker)) walker = &helper.system;
  const auto& source = *walker;
  if (count(source) < densest.value_or(scout.peakOccupancy)) return std::nullopt;
  System dense = source;
  if (dense.tmmc.lambdaChain())
  {
    const auto id = dense.tmmcComponent();
    const auto molecule = dense.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, id);
    dense.components[id].lambdaGC.currentBin = 0uz;
    for (Atom& atom : dense.spanOfMolecule(id, molecule)) atom.setScaling(0.0);
    dense.invalidateCellList();
  }
  dense.tmmc = TransitionMatrix{};
  const auto probe = scoutNitrogenBETOccupancy(std::move(dense), scout.saturationPressure, driver.random.seed,
                                                driver.betScoutMaximumCycles, true, driver.vaporRoot,
                                                driver.optimizeLambda);
  driver.applyDenseCeilingScout(probe, count(source), completedCycles);
  return probe;
}

// An upper limit for the Monte Carlo steps of the scout at P0 from the empty pores, and so for its attempts at any one
// step: each of its cycles has a step for every molecule, and at least twenty, for each component.
static double saturationScoutSteps(const ParallelTMMC& driver)
{
  const auto& scout = *driver.nitrogenBETFillingCeiling;
  const auto& system = driver.systems.front();
  // (the molecules that are no whole molecules of the adsorbate: fractional ones, and those of other components)
  const auto others = system.numberOfMolecules() - system.numberOfIntegerMoleculesPerComponent[system.tmmcComponent()];
  return static_cast<double>(scout.cycles) *
         static_cast<double>(std::max(scout.peakOccupancy + others, 20uz) * system.components.size());
}

// The highest loading that matters is the one where the fugacity of equal probability f*(N) of the step to N + 1 passes
// the largest requested fugacity f0. A soft distribution needs several more states, until its tail is negligible. Full
// pores do not: every cage of CHA holds 6 argon atoms, and f* jumps from 0.02 f0 to 1e8 f0 for the next one. Even that
// single overfilled state is hard to sample, because its molecules hardly rearrange. Its step may not converge for the
// rest of the run, while no pressure ever visits it. Close the range at the last loading before such a jump.
// Integer CBMC cannot reach the next loading at all and has no moves back from it. Its attempts still bound the step.
// The ratio of two loadings is the acceptance of the insertion over that of the deletion, and a molecule too many is
// not harder to remove than the last one that fits. A walker that starts from the densest configuration must agree with
// the scouts, and two checks with new attempts must confirm the ratio.
// The first measured steps between overfilled loadings are much too small, because the molecules still have to
// rearrange. The first steep one can then be a few loadings too high: 329 instead of 324 for CHA. It only shows that
// the pores are full. The range closes at the lowest loading beyond which every probability is negligible compared to
// the most probable loading. The steps keep growing while the last windows are sampled, so a closed range is checked
// again.
// 'saturated' are the counts at the saturation fugacity, 'links' those of the refinement where these are better.
static bool closeCeiling(ParallelTMMC& driver, std::span<const PooledLink> links, std::span<const PooledLink> saturated,
                         std::size_t bins, std::size_t anchor, double delta, std::size_t completedCycles)
{
  constexpr double negligible = 1.e-6;  // the limit for the omitted tail of a measured contraction
  const auto& scout = *driver.nitrogenBETFillingCeiling;
  if (static_cast<double>(scout.peakOccupancy) < scout.meanOccupancy) return false;
  auto& stats = driver.outputJson["output"]["tmmc"];
  const auto increments = ceilingLogIncrements(links, bins);
  const auto upper = increments.size();
  const bool closed = closedCeiling(driver);
  auto connected = [&](std::size_t n) { return increments[n] > -1e299; };
  // The loading to close at, with the probability of the next one at f0 relative to the most probable loading.
  struct Candidate
  {
    std::size_t loading;
    double relative, trials, expected;
  };
  std::optional<Candidate> candidate;
  bool steep = false;
  double relative = 1.0;
  // The attempts and the expected counts of the step that was found steep, which need not be the step the range
  // closes at: the candidate can be a lower loading with a measured step, where the tail became negligible, and
  // the steep step the unreachable one after it. Only those of the candidate were checked below, so that one
  // attempt at the next loading, with no acceptance, closed the range, and no further attempt was needed to
  // confirm it.
  double steepTrials = 0.0, steepExpected = 0.0;
  for (std::size_t n = anchor; n < upper && !steep; ++n)
  {
    // The step to the next loading at f0, measured or bounded by the attempts.
    const auto step = links.subspan(n * bins, bins);
    if (bins == 1uz && !connected(n) && lacksDeletions(step.front(), delta))
    {
      // The next loading can be the most probable one so far.
      relative = 1.0;
      candidate.reset();
      continue;
    }
    double ratio = 0.0, trials = 0.0, expected = 0.0;
    for (const auto& link : step) trials += link.forwardTotal;
    if (connected(n))
    {
      expected = std::ranges::min(step | std::views::transform(&PooledLink::support));
      ratio = std::exp(std::min(0.0, increments[n] + delta));
    }
    else
    {
      if (bins > 1uz || n == anchor || !(trials > 0.0)) return false;
      const auto& last = saturated[n - 1uz];
      // Without a deletion from the next loading and from this one only an insertion that always fails bounds the step.
      const bool measured = step.front().supported() || connected(n - 1uz);
      if (!measured && step.front().up > 0.0) return false;
      const double reverse = !measured                 ? 1.0
                             : step.front().supported() ? step.front().down / step.front().reverseTotal
                                                        : deletionAcceptance(last, increments[n - 1uz]);
      // With the acceptance of the last insertion these attempts would have given ample counts.
      expected = trials * last.up / last.forwardTotal;
      // 'up' is the sum of the acceptance probabilities of the attempts and not a number of accepted moves: it is
      // zero only if every attempt found an overlap for each of its trial positions, and the quotient is the mean
      // acceptance as measured, which is what the transition matrix would use for this step. It is no upper
      // limit of confidence, (up + 3) / trials, on purpose: with that a step of 1e-6 needs millions of attempts
      // at the last loading and a range with full pores would never close (see the manual: the bound counts only
      // with ample expected counts, the agreement of the dense scout and a confirmation with new attempts).
      ratio = step.front().up / trials * std::exp(std::min(700.0, delta)) / reverse;
    }
    // A step up can lead to a second peak. Compare with the highest of all loadings so far.
    relative = connected(n) ? std::min(1.0, relative * std::exp(std::min(700.0, increments[n] + delta)))
                            : relative * ratio;
    if (relative > negligible || n == anchor)
      candidate.reset();
    else if (!candidate)
      candidate = {n, relative, trials, expected};
    // Without a steep step the tail is that of a soft distribution, which has its own limits.
    steep = candidate && (ratio <= negligible || closed);
    if (!steep && !connected(n)) return false;
    steepTrials = trials;
    steepExpected = expected;
  }
  if (!steep) return false;
  if (steepExpected < reliableMass) return false;
  const auto n = candidate->loading;
  // A closed range only shrinks if that removes a window that still has to pass.
  if (closed &&
      std::ranges::none_of(std::views::iota(0uz, std::min(driver.systems.size(), driver.windowTravelTests.size())),
                           [&](std::size_t id)
                           {
                             return driver.systems[id].tmmc.maxMacrostate > n && !driver.windowTravelTests[id].passed;
                           }))
    return false;
  // The first steps of a soft tail can be far too large instead, just after the range was extended. CFCMC of argon in
  // FAU gave 131 atoms a relative probability of 6e-8, while the settled bias of an earlier, lower ceiling had shown a
  // few percent. Such an earlier check decides, and the ordinary limits of the tail apply.
  // The end of such an earlier range was measured, and stays. That the loading needs the next one as well was an
  // extrapolation. For integer CBMC the attempts at that next one overrule it once the new range has had the time of
  // the longest batch: in a model of full pores a range that had to go beyond 83 molecules, which was all that fits,
  // tried the next insertion five million times without a single acceptance and could not end there.
  const auto measuredEnd = lowestMeasuredCeiling(stats["ceilingSafetyChecks"], missingLoadingLimit(driver));
  const auto& updates = stats["ceilingUpdates"];
  const bool first = bins > 1uz || updates.empty() ||
                     completedCycles < updates.back().at("cycle").get<std::size_t>() + maximumRefinementBatchCycles;
  if (n + (first ? 0uz : 1uz) < measuredEnd) return false;
  // Keep every loading that a scout visited, and any denser state behind a barrier. A scout fills the pores from
  // empty, though, and can pass through a packing that full pores do not reach again. For CBMC of argon in CHA, where
  // a cage holds six atoms and 324 fill the cell, the scout of one run in seven visited 325 atoms within its first
  // 2,000 cycles, had a mean of 324.1 over the next 1,000 and of 324.0 over the 2,000 after that. The walkers of that
  // run then tried the insertion at 324 atoms 62 million times without one acceptance. The range of 330 atoms could
  // not end below 325, and its last window was not crossed in 465,000 cycles. The six runs whose scouts stopped at 324
  // atoms closed there before cycle 130,000 and had passed their tests by cycle 157,000.
  // The scout tried the step at most once in each of its Monte Carlo steps. With an acceptance of once in that many
  // attempts the walkers would have had reliable counts for the step by now. They found none, or a negligible ratio:
  // the visit of the scout was no visit of the equilibrium at this loading, and does not hold the range.
  const bool unreached = n < scout.peakOccupancy;
  if (unreached && (scout.cycles == 0uz ||
                    std::min(candidate->trials, steepTrials) < reliableMass * saturationScoutSteps(driver)))
    return false;
  if (n < driver.numberOfWindows + 2uz || candidate->expected < reliableMass) return false;
  const auto last = bins > 1uz ? ceilingSupport(links.first(n * bins), bins) : links[n - 1uz].support();
  if (last < reliableMass) return false;
  for (auto m = n + 1uz; m < upper && connected(m); ++m)
    if (increments[m] + delta >= 0.0) return false;
  // (no walker is denser than the loading at which such a range closes)
  if (!driver.denseScoutDone && !runDenseCeilingScout(driver, completedCycles, std::min(n, scout.peakOccupancy)))
    return false;
  if (!stats.contains("denseCeilingScout") || !stats["denseCeilingScout"].value("agreement", false)) return false;

  auto& checks = stats["closedCeilingChecks"];
  const bool confirmed = !checks.empty() && checks.back().at("proposal") == n &&
                         checks.back().at("maximum") == upper &&
                         candidate->trials > checks.back().at("trials").get<double>() &&
                         steepTrials > checks.back().value("steepTrials", 0.0);
  checks.push_back({{"cycle", completedCycles}, {"maximum", upper}, {"proposal", n}, {"trials", candidate->trials},
                    {"steepTrials", steepTrials},
                    {"measured", connected(n)}, {"expectedCounts", candidate->expected},
                    {"nextLoadingRatio", candidate->relative}, {"confirmed", confirmed}});
  if (unreached) checks.back()["scoutPeak"] = scout.peakOccupancy;
  if (!confirmed) return false;
  driver.ceilingFloor = std::min(driver.ceilingFloor, n);
  driver.resizeCeiling(n, completedCycles);
  if (driver.maxMacrostate != n) return false;
  stats["closedCeiling"] = checks.back();
  stats["closedCeiling"]["maximum"] = n;
  std::print(driver.stream,
             "Equilibration cycle {}: closed the range at {} molecules, the next loading has a relative probability "
             "of {:.1g} at P0\n", completedCycles, n, candidate->relative);
  if (unreached)
    std::print(driver.stream,
               "    (the scout from the empty pores visited {} molecules; the walkers tried the step from {} molecules "
               "{:.0f} times)\n", scout.peakOccupancy, n, candidate->trials);
  return true;
}

// Insertions beyond a closed ceiling are still attempted and counted, and rejected. If whole molecules can be inserted
// after all, open the range again and let the edge probability decide. The first hop of a fractional molecule says
// nothing about the whole step, which was measured before the range was closed.
static bool staysClosed(ParallelTMMC& driver, std::span<const PooledLink> links, std::span<const PooledLink> saturated,
                        std::size_t bins, std::size_t anchor, double delta)
{
  if (bins > 1uz) return true;
  // The probability of the last loading at f0 relative to the most probable one, as in closeCeiling.
  double relative = 1.0;
  const auto increments = ceilingLogIncrements(links, bins);
  for (const double x : increments | std::views::drop(anchor))
    relative = x > -1e299 ? std::min(1.0, relative * std::exp(std::min(700.0, x + delta))) : 1.0;
  double up = 0.0, trials = 0.0;
  for (const auto& system : driver.systems)
  {
    const auto& m = system.tmmc;
    if (m.maxMacrostate != driver.maxMacrostate || m.cmatrix.empty()) continue;
    up += m.cmatrix.back().z;
    trials += m.cmatrix.back().x + m.cmatrix.back().y + m.cmatrix.back().z;
  }
  if (up < 2.0 || !(increments.back() > -1e299) ||
      relative * up / trials * std::exp(std::min(700.0, delta)) <=
          1.e-6 * deletionAcceptance(saturated.back(), increments.back()))
    return true;
  driver.outputJson["output"]["tmmc"].erase("closedCeiling");
  return false;
}

// The first check of an end above which the loading needs nothing. The steps to loadings that hardly fit get next to no
// insertions at saturation, and the checks below may wait for them for a million cycles after every window has passed.
// The windows passed on their refined counts, which measure these steps as well. They only confirm an end: where they
// find that the loading needs more, or for a shorter range, the checks below decide.
static void confirmCeiling(ParallelTMMC& driver, std::span<const PooledLink> links, std::vector<PooledLink> refined,
                           std::size_t bins, std::size_t anchor, double delta, std::size_t completedCycles)
{
  if (bins > 1uz || !uncheckedCeiling(driver) || !driver.untravelledWalkers().empty() || refined.empty()) return;
  if (!driver.retainedLinks.empty()) refined = withRetained(std::move(refined), driver.retainedLinks.front());
  std::vector<double> increments = ceilingLogIncrements(links, bins);
  for (std::size_t k = 0; k < increments.size(); ++k)
  {
    if (!(increments[k] > -1e299) && refined[k].supported() && refined[k].support() >= reliableMass)
      increments[k] = refined[k].increment();
    increments[k] += delta;
  }
  const auto upper = driver.maxMacrostate;
  const auto start = connectedAnchor(links, bins, anchor, delta);
  const double limit = missingLoadingLimit(driver);
  const auto estimate = estimateCeiling(start, upper, driver.ceilingLimit,
                                        std::array{std::span<const double>(increments).subspan(start)}, 1.e-6, limit);
  if (!estimate || estimate->missingLoading > limit) return;
  driver.outputJson["output"]["tmmc"]["missingLoading"] = {{"cycle", completedCycles}, {"maximum", upper},
                                                           {"relativeChange", estimate->missingLoading},
                                                           {"limit", limit}, {"refinedCounts", true}};
}

void ParallelTMMC::refineCeiling(std::size_t completedCycles)
{
  const auto& scout = *nitrogenBETFillingCeiling;
  const auto& system = systems.front();
  const auto& component = system.components[system.tmmcComponent()];
  const double reference = system.pressure * component.molFraction * component.fugacityCoefficient.value_or(1.0);
  const double f0 = tmmcFugacity(system, 1uz, scout.saturationPressure, vaporRoot);
  const auto upper = maxMacrostate;
  const auto lowest = ceilingAnchor(scout);
  if (!(reference > 0.0 && f0 > 0.0) || lowest >= upper)
  {
    stableCeilingChecks = 0uz;
    previousCeilingProposal = 0uz;
    return;
  }
  const double delta = std::log(f0 / reference);
  const auto bins = system.tmmc.lambdaBinCount();

  // A new pool or a reset of the wall statistics breaks a confirmation streak.
  const auto tests = hybridTM ? std::span<const WindowTravelTest>(windowTravelTests)
                              : std::span<const WindowTravelTest>{};
  const auto refinementPool = [&](std::size_t first, std::size_t stride)
  {
    return tests.size() == systems.size() ? poolLinks(systems, 0uz, upper, first, stride, tests, true)
                                          : std::vector<PooledLink>{};
  };
  const auto saturated = poolLinks(systems, 0uz, upper, 0uz, 1uz, tests);
  const auto refined = refinementPool(0uz, 1uz);
  const auto pooled = withRefinedDeletions(saturated, refined, bins);
  const auto anchor = connectedAnchor(pooled, bins, lowest, delta);
  const auto& wall = pooled.back();
  const double mass = std::min(wall.up, wall.down);
  const bool fresh = mass > lastCeilingMass;
  if (mass < lastCeilingMass)
  {
    stableCeilingChecks = unsafeCeilingChecks = previousCeilingProposal = 0uz;
  }
  lastCeilingMass = mass;
  auto& stats = outputJson["output"]["tmmc"];
  // A new ceiling invalidates the wall's qualification. A late excess
  // remains unresolved and must still block production. Once every window
  // has passed, nothing else is left to do: growth is then the only way to
  // resolve the excess, so use the remaining time for it.
  const bool timeForGrowth =
      !hybridTM || (completedCycles < numberOfEquilibrationCycles &&
                    (!ceilingFinalized || !lateEquilibration(completedCycles, numberOfEquilibrationCycles) ||
                     untravelledWalkers().empty()) &&
                    numberOfEquilibrationCycles - completedCycles >=
                        std::max(numberOfEquilibrationCycles / 10uz, windowTestCycles));
  const bool timeForContraction = completedCycles < numberOfEquilibrationCycles &&
                                  numberOfEquilibrationCycles - completedCycles > windowTestCycles;
  if (hybridTM && ceilingFloor < upper && timeForContraction)
  {
    if (auto next = blockedCeilingProposal(stats, pooled, bins, anchor, ceilingFloor, delta,
                                           missingLoadingLimit(*this), completedCycles))
    {
      resizeCeiling(*next, completedCycles);
      return;
    }
  }
  if (ceilingFinalized)
  {
    if (closedCeiling(*this) && staysClosed(*this, pooled, saturated, bins, lowest, delta))
    {
      unsafeCeilingChecks = 0uz;
      if (hybridTM && timeForContraction)
        closeCeiling(*this, pooled, saturated, bins, lowest, delta, completedCycles);
      return;
    }
    if (hybridTM && timeForContraction &&
        closeCeiling(*this, pooled, saturated, bins, lowest, delta, completedCycles))
      return;
    if (upper == ceilingLimit && upper == ceilingFloor)
    {
      unsafeCeilingChecks = 0uz;
      return;
    }
    confirmCeiling(*this, pooled, refined, bins, lowest, delta, completedCycles);
    // Growth needs fresh wall counts. A stagnant discarded wall need not
    // prevent comparison of two fresh estimates at the retained endpoint.
    if (!fresh && !(hybridTM && timeForContraction && ceilingFloor < upper)) return;
    auto slopes = ceilingLogIncrements(pooled, bins);
    for (auto& x : slopes) x += delta;
    const auto tail = std::span<const double>(slopes).subspan(anchor);
    const auto& updates = stats["ceilingUpdates"];
    const bool reversible = hybridTM && ceilingFloor < upper && !updates.empty() &&
                            updates.back().at("previous") == ceilingFloor && updates.back().at("maximum") == upper;
    const double loadingLimit = missingLoadingLimit(*this);
    const double contractionLimit = reversible ? 1.e-5 : 1.e-6;
    // The end of a range that is shortened has to be this improbable.
    const double negligibleEdge = reversible ? 1.e-6 : 1.e-8;
    const auto estimate =
        estimateCeiling(anchor, ceilingFloor, ceilingLimit, std::array{tail}, contractionLimit, loadingLimit,
                        longestExtension(stats, upper));
    // The second of two checks that agree shortens the range. An end that the loading needs is not held by the floor
    // of the scouts, once the scout from full pores has run.
    // Such an end is final. The walkers at the new end come from the loadings above it, in packings that take hundreds
    // of thousands of cycles to relax, and their first counts make the end look far too probable: for CBMC of argon in
    // FAU a range that went from 133 to 132 atoms was at 135 atoms 55,000 cycles later, where no window can pass. What
    // shortened the range were reliable steps and the extrapolation that makes a range grow. The first counts of a new
    // end are neither. Production measures what the range misses, and goes back to equilibration with a longer one if
    // that is too much (see 'returnToEquilibration').
    const auto confirmShortening = [&](std::size_t proposed, bool needed)
    {
      const bool second = needed && previousCeilingProposal != 0uz && previousCeilingProposal < upper;
      // The scout from full pores runs at the second check, and before the floor is lowered. In the other order the
      // range stopped at the floor of the scouts and became final there: at 80 molecules where 77 were needed, for
      // CBMC of argon in SAF. The window on the three loadings that no pressure visits was first crossed after 340,000
      // cycles of production, and the run ended at its limit. A scout that disagrees asks for two new checks.
      if (second && proposed < upper && !denseScoutDone && runDenseCeilingScout(*this, completedCycles) &&
          previousCeilingProposal == 0uz)
        return;
      if (second && denseScoutDone)
        ceilingFloor = std::min(ceilingFloor, std::max(previousCeilingProposal, proposed));
      confirmCeilingProposal(proposed, completedCycles);
      if (!needed || maxMacrostate >= upper) return;
      ceilingFloor = ceilingLimit = maxMacrostate;
      stats["neededCeiling"]["final"] = maxMacrostate;
    };
    if (!estimate)
    {
      if (hybridTM) unsafeCeilingChecks = 0uz;
      std::optional<std::size_t> measured, needed;
      if (hybridTM && timeForContraction && !blockedHopPending(stats, completedCycles))
      {
        measured = measuredCeilingProposal(stats, pooled, tail, bins, anchor, ceilingFloor, contractionLimit,
                                           negligibleEdge, loadingLimit, completedCycles);
        needed = neededCeilingProposal(*this, stats, pooled, tests, tail, bins, anchor, loadingLimit, completedCycles);
        if (measured && needed && *measured <= *needed) needed.reset();
      }
      // Two checks in a row have to agree, and the dense scout has to have run, as for a fully measured range.
      if (needed)
        confirmShortening(*needed, true);
      else if (measured)
        confirmCeilingProposal(*measured, completedCycles);
      else
        previousCeilingProposal = 0uz;
      return;
    }
    const double edge = estimate->boundaryProbability;
    const auto support = ceilingSupport(pooled, bins);
    bool wallReady = true, wallStable = true;
    for (std::size_t i = 0; i < tests.size(); ++i)
    {
      if (systems[i].tmmc.maxMacrostate != upper) continue;
      const auto& test = tests[i];
      if (test.biasHeld || test.passed) continue;
      wallReady &= test.refining;
      wallStable &= test.stableIntervals > 0uz;
    }
    // The first counts of a new wall can put the dense states many orders of
    // magnitude too low, because the molecules still have to rearrange. Until
    // the bias at the wall is stable, they do not overrule earlier checks. Those hold the whole extension that they
    // asked for: with one loading of it left, the range has to grow again, and waits for a stable bias once more. In
    // MWF the range went from 623 to 627 atoms and back to 624 within 10,000 cycles, on a probability of 1e-10 for the
    // new top. The range had to grow to 628 atoms 45,000 cycles later.
    auto target = std::min(upper, estimate->proposal);
    if (hybridTM && !wallStable)
      target = std::min(upper,
                        std::max(target, lowestMeasuredCeiling(stats["ceilingSafetyChecks"], loadingLimit, true)));
    const auto retained = std::span(pooled).first(target * bins);
    const auto retainedSupport = ceilingSupport(retained, bins);
    const auto retainedMass = std::min(retained.back().up, retained.back().down);
    auto& checks = stats["ceilingSafetyChecks"];
    if (!fresh)
    {
      if (target >= upper)
      {
        // A wall without new counts is what a top that cannot be sampled looks like, and whether the loading needs
        // that top does not depend on such counts. The run in FAU above had no new counts at its wall for 215,000
        // cycles in a row.
        if (hybridTM && timeForContraction)
          if (const auto needed = neededCeilingProposal(*this, stats, pooled, tests, tail, bins, anchor, loadingLimit,
                                                        completedCycles))
          {
            confirmShortening(*needed, true);
            return;
          }
        // A check that asks for no shorter range ends the series, as everywhere else: two checks in a row have to
        // agree. The proposal of an earlier check stayed here, and the next check that asked for a shorter range,
        // however much later, counted as the second one and made that range final.
        previousCeilingProposal = 0uz;
        return;
      }
      const bool sameCut = !checks.empty() && checks.back().at("maximum") == upper &&
                           checks.back().value("tailProposal", 0uz) == estimate->proposal;
      if (sameCut && retainedMass <= checks.back().value("retainedMass", 0.0)) return;
      if (!sameCut) previousCeilingProposal = 0uz;
    }
    const bool reliable = !hybridTM || (wallReady && support >= reliableMass);
    // A rapid change in edge mass is one new observation, not confirmation
    // of the previous tail estimate. Keep checking while the wall relaxes.
    const auto prior = std::exchange(lastCeilingProbability, edge);
    const bool jumped = hybridTM && prior > 0.0 && (edge > 2.0 * prior || prior > 2.0 * edge);
    // Kish support can be high for many uniformly tiny probabilities.
    // For integer CBMC also require actual transition mass in both
    // directions at each of the last three links before adding states.
    double weakestMass = mass;
    for (const auto& link : std::span(pooled).last(std::min(pooled.size(), 3uz * bins)))
      weakestMass = std::min({weakestMass, link.up, link.down});
    const bool enoughMass = !hybridTM || bins > 1uz || weakestMass >= reliableMass;
    const double missing = estimate->missingLoading;
    stats["missingLoading"] = {{"cycle", completedCycles}, {"maximum", upper}, {"relativeChange", missing},
                               {"limit", loadingLimit}};
    if (reliable && enoughMass && wallStable && timeForGrowth && upper < ceilingLimit && missing > loadingLimit)
      unsafeCeilingChecks = jumped ? 1uz : unsafeCeilingChecks + 1uz;
    else
      unsafeCeilingChecks = 0uz;
    std::size_t proposed = upper;
    if (timeForContraction && target < upper && (!hybridTM || retainedSupport >= reliableMass) &&
        edge < negligibleEdge)
      proposed = target;
    // (a range that misses too much of the loading has no end that keeps it)
    const auto needed = hybridTM && timeForContraction
                            ? neededCeilingProposal(*this, stats, pooled, tests, tail, bins, anchor, loadingLimit,
                                                    completedCycles)
                            : std::nullopt;
    const bool shortened = needed && *needed < proposed;
    if (shortened) proposed = *needed;
    checks.push_back({{"cycle", completedCycles}, {"maximum", upper}, {"pooledEdge", edge},
                      {"missingLoading", missing}, {"missingLoadingLimit", loadingLimit},
                      {"floor", ceilingFloor}, {"tailProposal", estimate->proposal},
                      {"contractionStop", estimate->contractionStop},
                      {"tailSupport", support}, {"minimumTailMass", weakestMass},
                      {"retainedSupport", retainedSupport}, {"retainedMass", retainedMass},
                      {"wallReady", wallReady}, {"edgeJump", jumped},
                      {"wallStable", wallStable}, {"timeForGrowth", timeForGrowth},
                      {"reversible", reversible}, {"estimatedTail", estimate->tailEstimate},
                      {"proposal", proposed}, {"unsafeChecks", unsafeCeilingChecks}});
    if (unsafeCeilingChecks >= 3uz && estimate->proposal > upper)
    {
      if (hybridTM && !denseScoutDone)
      {
        const auto probe = runDenseCeilingScout(*this, completedCycles);
        if (!probe) return;
        if (probe->converged && probe->meanOccupancy + 5.0 * probe->standardDeviation < static_cast<double>(upper))
        {
          // A scout can veto this proposal, never certify the boundary.
          // Require fresh confirmations before reconsidering growth.
          stats["ceilingSafetyChecks"].back()["growthDeferredByScout"] = true;
          unsafeCeilingChecks = previousCeilingProposal = 0uz;
          return;
        }
      }
      resizeCeiling(estimate->proposal, completedCycles);
      return;
    }
    confirmShortening(proposed, shortened);
    return;
  }

  // Separate replica lanes even after a transfer or a split. Add a link
  // only from windows containing BOTH ends: a wall proposal has no partner.
  std::array<std::vector<double>, 2> slopes;
  std::array<std::vector<PooledLink>, 2> laneLinks;
  auto start = lowest;
  for (std::size_t lane = 0; lane < 2; ++lane)
  {
    laneLinks[lane] = withRefinedDeletions(poolLinks(systems, 0uz, upper, lane, 2uz, tests),
                                           refinementPool(lane, 2uz), bins);
    slopes[lane] = ceilingLogIncrements(laneLinks[lane], bins);
    start = std::max(start, connectedAnchor(laneLinks[lane], bins, lowest, delta));
    for (auto& x : slopes[lane]) x += delta;
  }

  const double loadingLimit = missingLoadingLimit(*this);
  auto estimate = tmmcEstimateCeiling(start, ceilingFloor, ceilingLimit, std::span(slopes[0]).subspan(start),
                                      std::span(slopes[1]).subspan(start), loadingLimit,
                                      longestExtension(stats, upper));
  if (!estimate)
  {
    stableCeilingChecks = 0uz;
    previousCeilingProposal = 0;
    outputJson["output"]["tmmc"]["lastUnsupportedCeilingCheck"] = completedCycles;
    return;
  }
  // log(f*/f0) = -log[Pi(N+1; f0)/Pi(N; f0)]. Save the latest
  // inverse isotherm and, when connected, the provisional mean curve.
  std::vector<double> ratios;
  for (std::size_t n = start; n < upper; ++n) ratios.push_back(-0.5 * (slopes[0][n] + slopes[1][n]));
  stats["inverseIsotherm"] = {{"cycle", completedCycles},
                              {"firstN", start},
                              {"logFugacityRatio", ratios},
                              {"saturationFugacityPa", f0 * Units::PressureConversionFactor}};
  if (connected(slopes[0]) && connected(slopes[1]))
  {
    std::vector<double> lnPi(upper + 1uz);
    for (std::size_t n = 0; n < upper; ++n) lnPi[n + 1uz] = lnPi[n] + 0.5 * (slopes[0][n] + slopes[1][n]);
    for (auto p : nitrogenBETPressurePlan->samplingPressures)
    {
      const auto shift = std::log(tmmcFugacity(system, 1uz, p, vaporRoot) / f0);
      const auto [mean, edge] = meanAndCeiling(lnPi, shift, 0uz);
      stats["inverseIsotherm"]["isotherm"].push_back({{"pressurePa", p}, {"mean", mean}, {"edge", edge}});
    }
  }

  std::array<double, 2> support{};
  const auto endpoint = std::min(upper, estimate->proposal);
  for (std::size_t lane = 0; lane < 2; ++lane)
    support[lane] = ceilingSupport(std::span(laneLinks[lane]).first(endpoint * bins), bins);
  const bool deferContraction = hybridTM && estimate->proposal < upper && std::ranges::min(support) < reliableMass;
  const bool deferGrowth = hybridTM && estimate->proposal > upper &&
                           (!timeForGrowth || std::ranges::min(support) < reliableMass);
  const auto proposed = deferGrowth || deferContraction ? upper : estimate->proposal;
  stats["ceilingChecks"].push_back({{"cycle", completedCycles},
                                    {"tailSupport", support}, {"growthDeferred", deferGrowth},
                                    {"contractionDeferred", deferContraction},
                                    {"floor", ceilingFloor}, {"contractionStop", estimate->contractionStop},
                                    {"maximum", upper},
                                    {"proposal", proposed},
                                    {"lower", start},
                                    {"conditionalMean", estimate->mean},
                                    {"edge", estimate->boundaryProbability},
                                    {"missingLoading", estimate->missingLoading},
                                    {"missingLoadingLimit", loadingLimit}});
  stats["missingLoading"] = {{"cycle", completedCycles}, {"maximum", upper},
                             {"relativeChange", estimate->missingLoading}, {"limit", loadingLimit}};
  if (proposed < upper) stats["ceilingChecks"].back()["estimatedTailAtProposal"] = estimate->tailEstimate;
  std::print(stream, "Equilibration cycle {}: ceiling {}, conditional edge probability {:.4g} at P0, missing "
                     "{:.4g} of the loading, proposal {} (floor {}, tail check {})\n",
             completedCycles, upper, estimate->boundaryProbability, estimate->missingLoading, proposed, ceilingFloor,
             estimate->contractionStop);
  // An unchanged proposal alone is inconclusive: one lane may still
  // favour growth. Require that BOTH lanes miss less than half of what
  // makes the range grow, over a sustained series of supported checks,
  // before releasing the pairs.
  const double priorEdge = std::exchange(lastCeilingProbability, estimate->boundaryProbability);
  const bool rising = priorEdge >= 0.0 && estimate->boundaryProbability > std::max(1.e-10, 1.2 * priorEdge);
  if (sharedBias && !rising && fresh && proposed == upper && estimate->missingLoading <= 0.5 * loadingLimit)
  {
    if (stableCeilingChecks++ == 0uz) stableCeilingSince = completedCycles;
    const auto earliest = numberOfEquilibrationCycles / 4uz;
    const auto span = numberOfEquilibrationCycles / 20uz;
    if (stableCeilingChecks >= 5uz && completedCycles >= (hybridTM ? std::min(25000uz, earliest) : earliest) &&
        completedCycles - stableCeilingSince >= (hybridTM ? std::min(10000uz, span) : span))
    {
      ceilingFinalized = true;
      stats["stableCeiling"] = {{"cycle", completedCycles}, {"maximum", upper},
                                {"since", stableCeilingSince}, {"checks", stableCeilingChecks}};
      std::print(stream, "Equilibration cycle {}: ceiling stable at {} after {} checks, releasing tail windows\n",
                 completedCycles, upper, stableCeilingChecks);
    }
  }
  else
    stableCeilingChecks = 0uz;
  confirmCeilingProposal(proposed, completedCycles);
}

void ParallelTMMC::applyDenseCeilingScout(const NitrogenBETScoutPoint& probe, std::size_t start,
                                          std::size_t completedCycles)
{
  const auto upper = maxMacrostate;
  const auto& scout = *nitrogenBETFillingCeiling;
  auto& stats = outputJson["output"]["tmmc"];
  denseScoutDone = true;
  // The peak of this scout includes its deliberately overfilled initial
  // configuration. Only the relaxed plateau sets a safety margin.
  const bool agreement = probe.converged && std::abs(probe.meanOccupancy - scout.meanOccupancy) <=
                                                std::max(1.0, 0.02 * scout.meanOccupancy);
  const auto& updates = stats["ceilingUpdates"];
  // A higher, converged dense plateau can disprove the empty-start
  // estimate without requiring the entire four-state extension. Retain
  // at least half the extension and the larger scout fluctuation margin.
  const bool partial = hybridTM && ceilingFinalized && !agreement && probe.converged &&
                       probe.meanOccupancy > scout.meanOccupancy && ceilingFloor < upper && !updates.empty() &&
                       updates.back().at("previous") == ceilingFloor && updates.back().at("maximum") == upper;
  // A converged plateau outside the tolerance sets the floor with its own margin. A dense packing can stay a few
  // molecules above the equilibrium loading. Locking the current maximum for that would keep windows far above both
  // plateaus, which no pressure visits. Only a scout without a plateau leaves the range as it is.
  if (probe.converged)
  {
    const auto margin = static_cast<std::size_t>(std::ceil(
        probe.meanOccupancy + std::max(agreement ? 0.0 : 3.0, 5.0 * probe.standardDeviation)));
    if (partial) ceilingFloor += (upper - ceilingFloor + 1uz) / 2uz;
    ceilingFloor = std::min(upper, std::max(ceilingFloor, margin));
  }
  else
    ceilingFloor = upper;
  stats["denseCeilingScout"] = {{"cycle", completedCycles},     {"start", start},
                                {"mean", probe.meanOccupancy},  {"peak", probe.peakOccupancy},
                                {"standardDeviation", probe.standardDeviation},
                                {"converged", probe.converged}, {"agreement", agreement},
                                {"partialRollback", partial && ceilingFloor < upper}, {"floor", ceilingFloor}};
  // The pending proposals preceded this result, or used the looser tolerances
  // of a reversible extension. Require two fresh checks after a disagreement.
  if (!agreement) previousCeilingProposal = 0uz;
}

void ParallelTMMC::confirmCeilingProposal(std::size_t proposed, std::size_t completedCycles)
{
  const auto upper = maxMacrostate;
  const auto prior = std::exchange(previousCeilingProposal, proposed);
  if (proposed == upper || prior == 0uz || prior == upper || (prior < upper) != (proposed < upper)) return;
  auto next = proposed < upper ? std::max(prior, proposed) : std::min(prior, proposed);
  if (next < upper && !denseScoutDone)
  {
    if (!runDenseCeilingScout(*this, completedCycles)) return;
    if (!previousCeilingProposal) return;
  }

  if (next < upper)
  {
    next = std::max(next, ceilingFloor);
    // Leave room for distinct windows with two shared increments.
    next = std::max(next, numberOfWindows + 2uz);
  }
  if (proposed < upper) next = std::min(next, upper);
  if (next != upper) resizeCeiling(next, completedCycles);
}

namespace
{
void resetWindow(ParallelTMMC& driver, std::size_t id, WindowRange range, std::vector<double> bias)
{
  auto& s = driver.systems[id];
  auto& m = s.tmmc;
  if (hasRefinedCounts(driver, id)) retainCounts(driver, id);
  m.minMacrostate = range.lo;
  m.maxMacrostate = range.hi;
  if (m.lambdaChain()) m.currentLambdaBin = s.components[s.tmmcComponent()].lambdaGC.currentBin;
  m.initialize();
  if (m.lambdaChain()) m.lambdaAttempts.assign(m.cmatrix.size(), double3{});
  m.clearStatisticsKeepBias();
  m.bias = std::move(bias);
  m.wangLandauFactor = std::max(m.wangLandauFactor, 1.0 / 64.0);
  driver.windowTravelTests[id] = {};
  if (id >= driver.walkerJsons.size()) return;
  auto& json = driver.walkerJsons[id];
  json["window"] = {range.lo, range.hi};
  json.erase("refinement");
  json.erase("localRefinementRatios");
}

// The swap trials that every window of a group still needs before it can be tested, with its present bounds and with
// those of a plan. Every link needs reliable support. The pool keeps the counts of the other windows and the retained
// ones. The present counts tell how fast support builds up. Empty without such a measurement.
struct QualificationTrials
{
  std::vector<double> present;
  std::vector<double> planned;
};

std::optional<QualificationTrials> qualificationTrials(const ParallelTMMC& driver, std::size_t first,
                                                       std::span<const WindowRange> plan)
{
  const auto slots = driver.walkersPerTemperature();
  const auto t = first / slots;
  const auto bins = driver.systems[first].tmmc.lambdaBinCount();
  const auto lowest = driver.minMacrostate;
  const auto size = (driver.maxMacrostate - lowest) * bins;
  std::vector<PooledLink> others(size), present(size);
  std::vector<double> support(size), trials(size);
  for (auto id = t * slots; id < (t + 1uz) * slots; ++id)
  {
    const auto& test = driver.windowTravelTests[id];
    if (!hasRefinedCounts(driver, id)) continue;
    const auto& m = driver.systems[id].tmmc;
    const bool moves = id >= first && id < first + plan.size();
    const auto links = refinedLinks(driver.systems[id], test);
    const double total = refinedTrials(m);
    for (std::size_t j = 0; j < links.size(); ++j)
    {
      const auto k = (m.minMacrostate - lowest) * bins + j;
      accumulate(moves ? present[k] : others[k], links[j]);
      (moves ? present[k] : others[k]).fugacityRatio = links[j].fugacityRatio;
      if (!moves) continue;
      support[k] += links[j].support();
      trials[k] += total;
    }
  }

  std::vector<double> before(size), after(size);  // Missing support per unit of support that a trial adds.
  bool measured = false;
  for (std::size_t k = 0; k < size; ++k)
  {
    const bool known = t < driver.retainedLinks.size() && k < driver.retainedLinks[t].size();
    const auto kept = known ? driver.retainedLinks[t][k] : RetainedLink{};
    const double rate = support[k] > 0.0 ? support[k] / trials[k] : kept.supportPerTrial;
    if (!(rate > 0.0)) continue;
    measured = true;
    auto moved = present[k];
    const double reference = std::max(others[k].fugacityRatio, moved.fugacityRatio);
    if (!(reference > 0.0) || reference == kept.counts.fugacityRatio) accumulate(moved, refinementRecord(kept));
    auto now = others[k], then = others[k];
    accumulate(now, moved);
    accumulate(then, capped(moved, 0.5 * reliableMass));
    before[k] = std::max(0.0, reliableMass - now.support()) / rate;
    after[k] = std::max(0.0, reliableMass - then.support()) / rate;
  }
  if (!measured) return std::nullopt;

  // The slowest link decides for each window. Windows that share a link collect its counts together. A window that has
  // passed needs nothing more, as long as its bounds stay.
  auto work = [&](std::span<const WindowRange> windows, std::span<const double> missing, bool present)
  {
    auto done = [&](std::size_t i) { return present && driver.windowTravelTests[first + i].passed; };
    std::vector<double> needed(windows.size());
    for (std::size_t i = 0; i < windows.size(); ++i)
    {
      if (done(i)) continue;
      for (auto k = (windows[i].lo - lowest) * bins; k < (windows[i].hi - lowest) * bins; ++k)
      {
        const auto n = lowest + k / bins;
        double sharing = 0.0;
        for (std::size_t j = 0; j < windows.size(); ++j)
          if (!done(j) && windows[j].lo <= n && n < windows[j].hi) sharing += 1.0;
        needed[i] = std::max(needed[i], missing[k] / sharing);
      }
    }
    return needed;
  };
  std::vector<WindowRange> bounds;
  for (auto id = first; id < first + plan.size(); ++id)
    bounds.push_back({driver.systems[id].tmmc.minMacrostate, driver.systems[id].tmmc.maxMacrostate});
  return QualificationTrials{work(bounds, before, true), work(plan, after, false)};
}

// The fraction of the Monte Carlo steps that are swap trials. The counts of helpers add trials without steps to a
// window: take the lowest value.
double swapTrialsPerStep(std::span<const System> walkers)
{
  double fraction = 1.0;
  for (const auto& walker : walkers)
  {
    const auto& m = walker.tmmc;
    if (m.numberOfSteps < 1000uz) continue;
    const double trials = std::accumulate(m.cmatrix.begin(), m.cmatrix.end(), 0.0,
                                          [](double sum, const double3& row) { return sum + rowTotal(row); });
    if (trials > 0.0) fraction = std::min(fraction, trials / static_cast<double>(m.numberOfSteps));
  }
  return fraction;
}

// The cycles until every window of a group has passed, with its present bounds and with those of a plan. New bounds
// make the slow window faster, but they discard counts, and a window that has passed must cross again. The free walkers
// divide themselves over the open windows. The counts of all walkers of a window add up. Each crossing is the work of
// one walker, so that more walkers than crossings do not shorten a test.
std::optional<std::pair<double, double>> expectedCycles(const ParallelTMMC& driver, std::size_t slow, double slowTime,
                                                        std::size_t first, std::span<const WindowRange> plan)
{
  const auto qualification = qualificationTrials(driver, first, plan);
  if (!qualification) return std::nullopt;
  const auto slots = driver.walkersPerTemperature();
  const auto start = first / slots * slots;
  const auto group = std::span(driver.systems).subspan(first, plan.size());
  const auto lo = plan.front().lo;
  const auto costs = windowCosts(group, lo, plan.back().hi);
  auto length = [&](const WindowRange& range)
  { return costs[range.hi - lo - 1uz] - (range.lo == lo ? 0.0 : costs[range.lo - lo - 1uz]); };
  auto bounds = [&](std::size_t id)
  { return WindowRange{driver.systems[id].tmmc.minMacrostate, driver.systems[id].tmmc.maxMacrostate}; };

  std::size_t open = 0, openHere = 0;
  for (std::size_t id = 0; id < driver.systems.size(); ++id)
  {
    if (driver.windowTravelTests[id].passed || (id >= first && id < first + plan.size())) continue;
    ++open;
    if (id >= start && id < start + slots) ++openHere;
  }
  const auto workers = driver.workerCount();
  const auto walkers = static_cast<double>(
      std::max(1uz, std::min(workers - std::min(open, workers - 1uz), slots - std::min(openHere, slots - 1uz))));
  const auto required = static_cast<double>(driver.requiredWindowCrossings);
  const double trialsPerStep = swapTrialsPerStep(std::span(driver.systems).subspan(start, slots));

  double total[2]{}, longest[2]{};
  for (std::size_t i = 0; i < plan.size(); ++i)
  {
    const auto id = first + i;
    const auto& test = driver.windowTravelTests[id];
    // The time of a crossing goes with the square of the cost. A window that has not passed has no time of its own.
    const auto& reference = test.passed ? bounds(id) : bounds(slow);
    const double time = test.passed ? static_cast<double>(test.heldSamples) /
                                          static_cast<double>(std::max(driver.requiredWindowCrossings, test.crossings))
                                    : slowTime;
    for (const bool planned : {false, true})
    {
      if (test.passed && !planned) continue;
      const double ratio = length(planned ? plan[i] : bounds(id)) / length(reference);
      const double crossing = time * ratio * ratio;
      const double counts = (planned ? qualification->planned[i] : qualification->present[i]) / trialsPerStep;
      total[planned] += counts + required * crossing;
      longest[planned] = std::max(longest[planned], counts / walkers + std::max(1.0, required / walkers) * crossing);
    }
  }
  const auto steps = static_cast<double>(std::max(1uz, driver.maxMacrostate));
  auto cycles = [&](bool planned) { return std::max(longest[planned], total[planned] / walkers) / steps; };
  return std::pair{cycles(false), cycles(true)};
}

// Minimize the largest predicted crossing time across a contiguous group
// of neighbours. Keep two shared increments at every cut.
std::optional<std::size_t> redistributeWindows(ParallelTMMC& driver, std::size_t slow, std::size_t cycle,
                                               std::size_t upper)
{
  const auto& systems = driver.systems;
  const auto& tests = driver.windowTravelTests;
  const auto& test = tests[slow];
  const bool growth = upper > driver.maxMacrostate;
  const auto slots = driver.walkersPerTemperature();
  const auto start = slow / slots * slots;
  const auto end = start + slots;
  auto& history = driver.outputJson["output"]["tmmc"]["windowRebalances"];
  if (history.is_null()) history = nlohmann::json::array();

  // Credit the unfinished crossing at timeout to avoid overestimating
  // the advantage of an already qualified neighbour. Take all failed tests
  // on these bounds together: a short retry without a crossing only shows
  // that a crossing takes longer than the retry.
  auto perCrossing = [](std::size_t samples, std::size_t crossings)
  { return static_cast<double>(samples) / static_cast<double>(crossings + 1uz); };
  const double slowTime = std::max(perCrossing(test.heldSamples, test.crossings),
                                   perCrossing(test.failedSamples, test.failedCrossings));
  // The estimates below change with every new count. Judge a move once per failed test: with a new chance at every
  // check, noise alone would eventually tip the balance. The samples per crossing identify the failed tests.
  if (const auto& tmmc = driver.outputJson["output"]["tmmc"]; !growth && tmmc.contains("declinedRebalances"))
    for (const auto& event : tmmc["declinedRebalances"])
      if (event.at("slowWalker") == slow && event.at("samplesPerCrossing") == slowTime) return std::nullopt;
  const bool late = !growth && lateEquilibration(cycle, driver.numberOfEquilibrationCycles);
  const auto& slowMatrix = systems[slow].tmmc;
  const bool wideGrowth = growth && slowMatrix.lambdaChain() &&
                          (upper - slowMatrix.minMacrostate) * slowMatrix.lambdaBinCount() > 60uz;
  double best = std::sqrt(late ? 0.6 : (!growth && test.failedTests == 1uz ? 0.7 : 0.8));
  std::size_t first = 0uz;
  std::vector<WindowRange> plan;
  // A longer range takes as many windows as it needs, a slow window the nearest ones.
  constexpr auto nearest = 6uz;
  const auto largest = growth ? slots : std::min(nearest, slots);
  const auto search = [&](bool interrupt)
  {
    for (auto count = 2uz; count <= largest; ++count)
    {
      // A group beyond the nearest neighbours resets windows that have passed. Give these up only for half of the
      // expected time, as below.
      const double wanted = best;
      if (count > nearest) best *= std::sqrt(0.5);
      bool found = false;
      for (auto left = std::max(start + count - 1uz, slow) + 1uz - count;
           left <= slow && left + count <= end; ++left)
      {
        const auto last = left + count - 1uz;
        const auto lo = systems[left].tmmc.minMacrostate;
        const auto hi = growth ? upper : systems[last].tmmc.maxMacrostate;
        if ((left > start && sameBounds(systems[left - 1uz].tmmc, systems[left].tmmc)) ||
            (last + 1uz < end && sameBounds(systems[last].tmmc, systems[last + 1uz].tmmc))) continue;

        bool eligible = true;
        std::vector<double> scale(count);
        for (auto id = left; id <= last; ++id)
        {
          const auto& m = systems[id].tmmc;
          if (id > left)
          {
            const auto& prev = systems[id - 1uz].tmmc;
            if (prev.maxMacrostate != m.minMacrostate + 2uz || prev.minMacrostate >= m.minMacrostate ||
                prev.maxMacrostate >= m.maxMacrostate ||
                (!growth && std::count_if(history.begin(), history.end(), [&](const auto& event)
                 {
                   return event.at("rightWalker") == id && event.value("reason", "") != "ceilingGrowth";
                 }) >= 2))
              eligible = false;
          }
          if (id == slow) continue;
          const auto& fast = tests[id];
          if (growth)
          {
            if (fast.biasHeld && !fast.passed && !interrupt && (!wideGrowth || fast.crossings)) eligible = false;
            continue;
          }
          // A slow interior window may pass work along to a qualified
          // outer donor, but may neither widen nor lose a live test.
          if (id > left && id < last && !fast.passed && !fast.biasHeld) continue;
          // The test that a donor passed measures its speed. Failures before
          // it, under another bias, do not disqualify a donor that is faster.
          if (!fast.passed || !fast.heldSamples) eligible = false;
          const double time = static_cast<double>(fast.heldSamples) /
                              static_cast<double>(std::max(driver.requiredWindowCrossings, fast.crossings));
          if (time >= slowTime) eligible = false;
          scale[id - left] = std::sqrt(time / slowTime);
        }
        if (!eligible) continue;

        auto costs = windowCosts(std::span(systems).subspan(left, count), lo, hi);
        if (growth)
        {
          // Price unsampled steps like the last three measured steps.
          const auto old = driver.maxMacrostate - lo;
          const auto tail = std::min(old, 3uz);
          const auto mean = (costs[old - 1uz] - (old > tail ? costs[old - tail - 1uz] : 0.0)) /
                            static_cast<double>(tail);
          for (auto j = old; j < costs.size(); ++j) costs[j] = costs[j - 1uz] + mean;
        }
        auto length = [&](std::size_t low, std::size_t high)
        {
          return costs[high - lo - 1uz] - (low == lo ? 0.0 : costs[low - lo - 1uz]);
        };
        // Dynamic programming over integer cuts. For each possible right
        // endpoint retain only the cheapest prefix ending at that cut.
        const auto width = hi - lo;
        std::vector<std::vector<std::size_t>> previous(count, std::vector<std::size_t>(width + 1uz));
        std::vector<double> prefix(width + 1uz, 2.0);
        prefix[0] = 0.0;
        for (auto id = left; id <= last; ++id)
        {
          const auto& m = systems[id].tmmc;
          const auto index = id - left;
          const auto original = length(m.minMacrostate, m.maxMacrostate);
          const bool bridge = !growth && id != slow && !tests[id].passed;
          const double factor =
              growth || bridge ? 1.0 / length(slowMatrix.minMacrostate, growth ? upper : slowMatrix.maxMacrostate)
                               : (id == slow ? 1.0 : scale[index]) / original;
          std::vector<double> next(width + 1uz, 2.0);
          for (auto k = 0uz; k < width; ++k)
          {
            if (prefix[k] > best) continue;
            const auto low = k ? lo + k - 2uz : lo;
            for (auto cut = id == last ? hi : low + 3uz; cut <= hi - (last - id); ++cut)
            {
              if (id != last)
              {
                const auto shift = late ? 2uz : 1uz;
                if (id < slow && cut < m.maxMacrostate + shift) continue;
                if (id >= slow && cut + shift > m.maxMacrostate) break;
              }
              const auto cost = length(low, cut);
              if (bridge && (cut - low > m.maxMacrostate - m.minMacrostate || cost > original)) break;
              double work = std::max(prefix[k], factor * cost);
              // (the cost of a step above the old end is a guess: its window gets no more loadings than its share)
              if (growth && cut > driver.maxMacrostate)
                work = std::max(work, static_cast<double>(cut - low) /
                                          static_cast<double>(upper - slowMatrix.minMacrostate));
              if (work > best) break;
              if (work >= next[cut - lo]) continue;
              next[cut - lo] = work;
              previous[index][cut - lo] = k;
            }
          }
          prefix.swap(next);
        }
        // Prefer fewer resets on ties.
        if (prefix.back() > best || (prefix.back() == best && !plan.empty())) continue;
        best = prefix.back();
        found = true;
        first = left;
        plan.resize(count);
        auto cut = width;
        for (auto i = count; i > 0uz; --i)
        {
          const auto k = previous[i - 1uz][cut];
          plan[i - 1uz] = {k ? lo + k - 2uz : lo, lo + cut};
          cut = k;
        }
      }
      if (!found) best = wanted;
    }
  };
  search(false);
  // A neighbour in the middle of its test keeps its bounds. Without any other plan the last window would get the whole
  // extension: for a model multilayer that went from 161 to 201 loadings it was 61 loadings wide, and it was not
  // crossed in 1,500,000 cycles. Then interrupt the test, for half of the expected time.
  if (growth && plan.empty())
  {
    best = std::sqrt(0.5);
    search(true);
  }
  if (plan.empty()) return std::nullopt;

  // A shorter crossing alone is no gain when it takes longer to qualify the windows again. The time of a crossing is
  // uncertain by a factor of two or more after a test with few crossings, or none. That a neighbour has passed is
  // certain. Give it up only for half of the expected time.
  nlohmann::json expected;
  if (!growth)
  {
    const auto cycles = expectedCycles(driver, slow, slowTime, first, plan);
    if (cycles) expected = {{"unchanged", cycles->first}, {"rebalanced", cycles->second}};
    // An earlier timeout has moved these cuts already. Going back would only repeat that failure.
    bool returns = false;
    for (std::size_t i = 1; i < plan.size(); ++i)
      returns |= std::ranges::any_of(history,
                                     [&](const nlohmann::json& event)
                                     {
                                       return event.at("rightWalker") == first + i &&
                                              event.value("reason", "") == "crossingTimeout" &&
                                              event.value("oldCut", 0uz) == plan[i - 1uz].hi;
                                     });
    if (returns || (cycles && cycles->second > 0.5 * cycles->first))
    {
      driver.outputJson["output"]["tmmc"]["declinedRebalances"].push_back(
          {{"cycle", cycle}, {"slowWalker", slow}, {"firstWalker", first}, {"windows", plan.size()},
           {"reason", returns ? "earlierBounds" : "expectedCycles"}, {"predictedTimeRatio", best * best},
           {"samplesPerCrossing", slowTime}, {"expectedCycles", expected}});
      return std::nullopt;
    }
  }

  // Prepare all configurations and slopes before changing a single owner.
  // An infeasible insertion must leave even the random streams unchanged.
  struct Placement
  {
    System system;
    RandomNumber random;
    std::vector<double> bias;
  };
  std::vector<Placement> prepared;
  prepared.reserve(plan.size());
  for (std::size_t i = 0; i < plan.size(); ++i)
  {
    const auto id = first + i;
    const auto [lo, hi] = plan[i];
    // Start from the configuration of the group whose loading is nearest to the new window, its own if that is as near.
    // With many windows in the group some move up by dozens of loadings, and a pore that is nearly full takes few
    // insertions. The counts stay with the walker, which keeps them as reliable steps when its window is reset.
    const auto distance = [&](std::size_t walker)
    {
      const auto& system = systems[walker];
      const auto component = system.tmmcComponent();
      const auto n = system.numberOfIntegerMoleculesPerComponent[component];
      const auto top = n + (system.tmmc.lambdaChain() && system.components[component].lambdaGC.currentBin != 0uz);
      return n < lo ? lo - n : top > hi ? top - hi : 0uz;
    };
    auto source = id;
    for (auto walker = first; growth && walker < first + plan.size(); ++walker)
      if (distance(walker) < distance(source)) source = walker;
    auto& candidate = prepared.emplace_back(systems[source], driver.randoms[id], std::vector<double>{});
    if (source != id) candidate.system.tmmc = systems[id].tmmc;
    if (!placeInWindow(candidate.system, candidate.random, plan[i])) return std::nullopt;
    const auto bins = systems[id].tmmc.lambdaBinCount();
    auto& bias = candidate.bias;
    bias.resize((hi - lo) * bins + 1uz);
    for (std::size_t j = 0; j + 1uz < bias.size(); ++j)
    {
      const auto n = lo + j / bins;
      auto donor = id;
      while (donor > first && n < systems[donor].tmmc.minMacrostate) --donor;
      while (donor + 1uz < first + plan.size() && n >= systems[donor].tmmc.maxMacrostate) ++donor;
      const auto& source = systems[donor].tmmc;
      bias[j + 1uz] = bias[j];
      if (n >= source.maxMacrostate) continue;  // Unsampled ceiling extension.
      const auto k = (n - source.minMacrostate) * bins + j % bins;
      bias[j + 1uz] += source.bias[k + 1uz] - source.bias[k];
    }
  }
  for (std::size_t i = 1; i < plan.size(); ++i)
    history.push_back({{"cycle", cycle}, {"slowWalker", slow}, {"rightWalker", first + i},
                       {"oldCut", systems[first + i - 1uz].tmmc.maxMacrostate}, {"newCut", plan[i - 1uz].hi},
                       {"reason", growth ? "ceilingGrowth" : "crossingTimeout"}, {"windows", plan.size()},
                       {"predictedWorkRatio", best}, {"predictedTimeRatio", best * best},
                       {"failedTests", test.failedTests}, {"samplesPerCrossing", slowTime},
                       {"stableIntervals", test.stableIntervals},
                       {"expectedCycles", expected}});
  const bool wall = plan.back().hi == upper;
  for (std::size_t i = 0; i < plan.size(); ++i)
  {
    auto& [system, random, bias] = prepared[i];
    driver.systems[first + i] = std::move(system);
    driver.randoms[first + i] = std::move(random);
    resetWindow(driver, first + i, plan[i], std::move(bias));
  }
  const auto t = slow / slots;
  if (t < driver.previousSharedIncrements.size()) driver.previousSharedIncrements[t].clear();
  if (t < driver.previousSharedMass.size()) driver.previousSharedMass[t].clear();
  if (driver.adaptiveCeiling && wall)
  {
    driver.previousCeilingProposal = driver.stableCeilingChecks = driver.unsafeCeilingChecks = 0uz;
    driver.lastCeilingProbability = -1.0;
    driver.lastCeilingMass = 0.0;
  }
  return first;
}
}  // namespace

bool ParallelTMMC::rebalanceWindows(std::size_t slow, std::size_t completedCycles)
{
  if (!hybridTM || !adaptiveWalkers || simulationStage != SimulationStage::Equilibration ||
      completedCycles >= numberOfEquilibrationCycles ||
      (adaptiveCeiling && !ceilingFinalized)) return false;
  const auto& test = windowTravelTests[slow];
  const auto budget = hybridTravelBudget(*this, slow);
  if ((numberOfEquilibrationCycles - completedCycles) / 3uz < budget) return false;
  // Enough crossings by a single helper, with every other walker trapped, did not pass the test. Such a window may
  // still need another partition.
  if (test.passed || test.biasHeld || !test.failedTests || (test.failedTests == 1uz && test.crossings) ||
      !test.heldSamples || test.travelled(requiredWindowCrossings)) return false;
  return redistributeWindows(*this, slow, completedCycles, maxMacrostate).has_value();
}

void ParallelTMMC::resizeCeiling(std::size_t upper, std::size_t completedCycles)
{
  const auto old = maxMacrostate;
  if (!adaptiveCeiling || simulationStage == SimulationStage::Production || upper == old || upper < ceilingFloor ||
      upper > ceilingLimit || (upper < old && upper < numberOfWindows + 2uz))
    return;

  std::optional<std::size_t> distributed;
  if (upper > old && hybridTM && adaptiveWalkers && ceilingFinalized && windowTravelTests.size() == systems.size())
  {
    distributed = redistributeWindows(*this, systems.size() - 1uz, completedCycles, upper);
    // If a donor is temporarily unavailable, avoid dumping the entire
    // extension onto an already long fractional chain. Allow at least
    // the balanced two-window width when the whole tail is wide.
    const auto& wall = systems.back().tmmc;
    if (!distributed && wall.lambdaChain() && systems.size() > 1uz)
    {
      const auto& neighbour = systems[systems.size() - 2uz].tmmc;
      if (neighbour.minMacrostate < wall.minMacrostate && neighbour.maxMacrostate == wall.minMacrostate + 2uz)
      {
        const auto balanced = (upper - neighbour.minMacrostate + 3uz) / 2uz;
        const auto limit = std::max(60uz / wall.lambdaBinCount(), balanced);
        upper = std::min(upper, wall.minMacrostate + limit);
        if (upper <= old) return;
      }
    }
  }
  // Work back from the new wall. Keep identical replica groups together
  // and leave space to split each parent into overlapping final windows.
  // Stop as soon as the existing partition fits.
  std::vector<WindowRange> changed;
  auto hi = upper;
  for (std::size_t end = systems.size(); !distributed && end > 0uz;)
  {
    const auto& m = systems[end - 1uz].tmmc;
    if (upper > old)
    {
      if (m.maxMacrostate != old) break;
      changed.push_back({m.minMacrostate, upper});
      --end;
      continue;
    }
    if (m.maxMacrostate <= hi) break;
    auto first = end - 1uz;
    while (first && sameBounds(m, systems[first - 1uz].tmmc)) --first;
    const auto groups = (end - first) / minimumWalkersPerWindow;
    if (hi < groups + 2uz) return;
    const auto lo = std::min(m.minMacrostate, hi - groups - 2uz);
    changed.insert(changed.end(), end - first, WindowRange{lo, hi});
    hi = lo + 2uz;
    end = first;
  }
  // If only the last final window shrank, share its spare capacity
  // with an unqualified neighbour before either window is reset. Moving
  // this cut down requires at most deletions in the lower window.
  if (hybridTM && adaptiveWalkers && upper < old && changed.size() == 1uz && systems.size() >= 2uz)
  {
    const auto left = systems.size() - 2uz;
    const auto& a = systems[left].tmmc;
    const auto& b = systems.back().tmmc;
    const auto& test = windowTravelTests[left];
    if (!test.biasHeld && !test.passed && a.maxMacrostate == b.minMacrostate + 2uz &&
        a.minMacrostate < b.minMacrostate && (!left || !sameBounds(a, systems[left - 1uz].tmmc)) && upper > a.maxMacrostate)
    {
      const auto lo = a.minMacrostate;
      const auto cost = windowCosts(std::span(systems).last(2uz), lo, upper);
      const auto cut = std::clamp(lo + windowSplitOffset(cost, 1uz, 2uz) + 1uz, lo + 3uz, upper - 1uz);
      const auto work = std::max(cost[cut - lo - 1uz], cost.back() - cost[cut - lo - 3uz]);
      const auto component = systems[left].tmmcComponent();
      const auto coupled = a.lambdaChain() && systems[left].components[component].lambdaGC.currentBin != 0uz;
      if (cut < a.maxMacrostate && work <= 0.8 * cost[a.maxMacrostate - lo - 1uz] &&
          canReduceTo(systems[left], component, cut - coupled))
      {
        changed.front().lo = cut - 2uz;
        changed.push_back({lo, cut});
      }
    }
  }
  std::ranges::reverse(changed);
  const auto start = systems.size() - changed.size();
  const auto firstChanged = distributed.value_or(start);
  // A coupled molecule cannot occupy (hi, lambda > 0). Check all placements
  // before changing any live window. Moving walls inward only needs deletions.
  auto lastAllowed = [&](std::size_t id)
  {
    const auto& s = systems[id];
    const bool coupled = s.tmmc.lambdaChain() && s.components[s.tmmcComponent()].lambdaGC.currentBin != 0uz;
    return changed[id - start].hi - static_cast<std::size_t>(coupled);
  };
  for (auto id = start; id < systems.size(); ++id)
  {
    const auto& s = systems[id];
    const auto component = s.tmmcComponent();
    if (s.numberOfIntegerMoleculesPerComponent[component] > lastAllowed(id) &&
        !canReduceTo(s, component, lastAllowed(id))) return;
  }

  previousSharedIncrements.clear();
  previousSharedMass.clear();
  stableCeilingChecks = unsafeCeilingChecks = 0uz;
  lastCeilingProbability = -1.0;
  lastCeilingMass = 0.0;
  // Visit right to left so a shifted window can inherit bias differences
  // from its original neighbours without joining their arbitrary offsets.
  for (auto end = systems.size(); end > start; --end)
  {
    const auto id = end - 1uz;
    auto& s = systems[id];
    auto& m = s.tmmc;
    const auto [low, high] = changed[id - start];
    const auto component = s.tmmcComponent();
    if (s.numberOfIntegerMoleculesPerComponent[component] > lastAllowed(id))
    {
      std::size_t steps = 0;
      growToMacrostate(s, randoms[id], lastAllowed(id), steps);
      s.invalidateCellList();
      s.rebuildConfigurationDerivedState();
    }
    const auto bins = m.lambdaBinCount();
    const auto size = (high - low) * bins + 1uz;
    std::vector<double> bias;
    if (low == m.minMacrostate)
    {
      bias = std::move(m.bias);
      bias.resize(size, bias.back());
    }
    else
    {
      bias.resize(size);
      auto source = id;
      for (auto k = size - 1uz; k > 0uz; --k)
      {
        const auto link = low * bins + k - 1uz;
        while (source && link < systems[source].tmmc.minMacrostate * bins) --source;
        const auto& donor = systems[source].tmmc;
        const auto j = link - donor.minMacrostate * bins;
        bias[k - 1uz] = bias[k] + (donor.bias[j] - donor.bias[j + 1uz]);
      }
    }
    resetWindow(*this, id, {low, high}, std::move(bias));
  }
  // HybridTM can undo the most recent extension after fresh evidence
  // and a dense scout. A repeated extension at the same wall locks it.
  if (upper > old)
  {
    const auto& updates = outputJson["output"]["tmmc"]["ceilingUpdates"];
    const bool repeated = std::ranges::any_of(
        updates, [&](const auto& event) { return event.at("previous") == old && event.at("maximum") == upper; });
    ceilingFloor = hybridTM && !repeated ? old : upper;
  }
  previousCeilingProposal = 0uz;
  maxMacrostate = upper;
  numberOfStepsPerCycle = upper;
  windowBoundaries.back() = upper;
  for (std::size_t i = numberOfWindows; i > 0uz; --i)
    windowBoundaries[i - 1uz] = std::min(windowBoundaries[i - 1uz], windowBoundaries[i] - 1uz);
  outputJson["output"]["tmmc"]["ceilingUpdates"].push_back(
      {{"cycle", completedCycles}, {"previous", old}, {"maximum", upper}, {"firstChangedWalker", firstChanged}});
  std::print(stream, "Equilibration cycle {}: adjusted filling ceiling from {} to {} molecules\n", completedCycles, old,
             upper);
}

namespace
{
bool qualifiedForParking(const ParallelTMMC& driver, std::size_t id)
{
  return driver.adaptiveWalkers && driver.windowTravelTests[id].passed && !monitorsCeiling(driver, id);
}

bool parkedWalker(const ParallelTMMC& driver, std::size_t id)
{
  if (!qualifiedForParking(driver, id)) return false;
  if (!driver.windowExchangeInterval(ParallelTMMC::SimulationStage::Equilibration)) return true;
  const auto stride = driver.minimumWalkersPerWindow;
  const auto slot = id % driver.walkersPerTemperature();
  return !(slot >= stride && canDonate(driver, id, id - stride)) &&
         !(slot + stride < driver.walkersPerTemperature() && canDonate(driver, id, id + stride));
}

// Whether a state, with its own integer loading and coupling, lies on the chain of a window.
bool stateFits(const TransitionMatrix& m, const System& state)
{
  if (m.lambdaGrid != state.tmmc.lambdaGrid || m.lambdaBinCount() != state.tmmc.lambdaBinCount()) return false;
  const auto c = state.tmmcComponent();
  return m.chainIndex(state.numberOfIntegerMoleculesPerComponent[c], state.components[c].lambdaGC.currentBin) !=
         TransitionMatrix::outsideChain;
}

std::optional<std::size_t> neighbouringWindow(const ParallelTMMC& driver, std::size_t target, bool upper)
{
  const auto stride = driver.minimumWalkersPerWindow;
  const auto slot = target % driver.walkersPerTemperature();
  if (upper ? slot + stride >= driver.walkersPerTemperature() : slot < stride) return std::nullopt;
  const auto id = upper ? target + stride : target - stride;
  if (sameBounds(driver.systems[target].tmmc, driver.systems[id].tmmc)) return std::nullopt;
  return id;
}

// How long the current batch of a refinement has been waiting. Batches are scheduled for at most
// maximumRefinementBatchCycles: one that takes longer lacks new counts on some link, which the walkers in their present
// packing do not reach.
std::size_t refinementWait(const WindowTravelTest& test, std::size_t cycle)
{
  if (!test.refining || test.biasHeld || test.passed) return 0uz;
  return cycle - std::min(cycle, std::max(test.batchCycle, test.refinementStart));
}

// Whether a window has yet to find counts on all of its links. Its own walker extends them from one place. Copies of it
// start there too, and a wide window filled from one end only: for CBMC of argon in MWF at 87 K all thirteen helpers
// that a window of 25 to 311 atoms was given started from its walker, which came from the lower end, while the walker
// of the window above also sampled 309 to 311 atoms.
bool explores(const WindowTravelTest& test) { return !test.passed && !test.biasHeld && !test.refining; }

struct HelperSource
{
  std::size_t id{};
  const System* state{};  ///< The configuration to start from. Empty for the target's own.
  bool recorded{};        ///< The state is from an earlier barrier.
};

// Seed alternate helpers from the overlap during or after a test, in a window
// that is still exploring, and in a refinement that waits for counts. Prefer
// the upper neighbour first, then alternate sides when both states fit. Use
// the last state of a neighbour in the overlap if it is elsewhere at this
// barrier.
HelperSource helperSource(const ParallelTMMC& driver, std::size_t target, std::size_t load, std::size_t cycle)
{
  const auto& test = driver.windowTravelTests[target];
  const bool waits = refinementWait(test, cycle) > maximumRefinementBatchCycles;
  if (!(test.failedTests || test.biasHeld || waits || explores(test)) || load % 2uz) return {target};
  const auto& m = driver.systems[target].tmmc;
  for (bool upper : {load % 4uz == 0uz, load % 4uz != 0uz})
  {
    const auto id = neighbouringWindow(driver, target, upper);
    if (!id) continue;
    if (stateFits(m, driver.systems[*id])) return {*id, &driver.systems[*id]};
    if (target >= driver.overlapStates.size()) continue;
    const auto& recorded = driver.overlapStates[target][upper ? 1uz : 0uz];
    if (recorded && stateFits(m, *recorded)) return {*id, &*recorded, true};
  }
  return {target};
}

// The windows whose neighbours are followed: those that can take helpers from another packing, while they explore,
// during a test and after a failed one, or soon because their refinement waits for counts.
bool needsOverlapStates(const WindowTravelTest& test, std::size_t cycle)
{
  return !test.passed &&
         (test.biasHeld || test.failedTests || explores(test) ||
          refinementWait(test, cycle) > maximumRefinementBatchCycles / 2uz);
}
}  // namespace

void ParallelTMMC::recordOverlapStates(std::size_t cycle)
{
  overlapStates.resize(systems.size());
  for (std::size_t id = 0; id < systems.size(); ++id)
  {
    auto& states = overlapStates[id];
    if (!needsOverlapStates(windowTravelTests[id], cycle))
    {
      states = {};
      continue;
    }
    for (const bool upper : {false, true})
    {
      auto& state = states[upper ? 1uz : 0uz];
      const auto neighbour = neighbouringWindow(*this, id, upper);
      if (neighbour && stateFits(systems[id].tmmc, systems[*neighbour]))
      {
        // Only the configuration is used. The energy grids are held by value: leave them out of the copy.
        // (The maps of the energy bias as well, which every walker holds now.)
        auto& source = systems[*neighbour];
        auto grids = std::exchange(source.interpolationGrids, {});
        auto external = std::exchange(source.externalFieldInterpolationGrid, std::nullopt);
        auto biasGrids = std::exchange(source.energyBiasGrids, {});
        state = source;
        source.interpolationGrids = std::move(grids);
        source.externalFieldInterpolationGrid = std::move(external);
        source.energyBiasGrids = std::move(biasGrids);
      }
      else if (state && !stateFits(systems[id].tmmc, *state))
        state.reset();  // The window or its lambda grid has changed.
    }
  }
}

// A helper has a private configuration and random stream. It follows the
// primary bias between barriers and never contributes crossing-test visits.
void ParallelTMMC::performEquilibrationHelperCycle(ProductionHelper& helper)
{
  auto& system = helper.system;
  std::size_t fractional = 0;
  for (std::size_t step = 0; step < numberOfStepsPerCycle; ++step)
  {
    const auto selected = system.randomComponent(helper.rng);
    sampleEquilibration(system, helper.rng, selected, fractional, 0uz, std::nullopt, &helper.travel);
    if (!helper.travel.biasHeld) continue;
    const auto& m = system.tmmc;
    const auto tracked = system.tmmcComponent();
    helper.travel.visit(system.numberOfIntegerMoleculesPerComponent[tracked], m.minMacrostate, m.maxMacrostate,
                        m.lambdaChain() ? system.components[tracked].lambdaGC.currentBin : 0uz);
    // The way to the first end is no part of a crossing. Each helper has one: with many helpers in a short test they
    // would make the window look slower than the same window tested by a single walker.
    if (helper.travel.lastEnd != WindowTravelTest::End::None) ++helper.travel.heldSamples;
  }
}

// Fold independent increments into their owner exactly once, before any
// grid, reference or window can change. Membership of the pool stays fixed.
void ParallelTMMC::collectEquilibrationHelpers()
{
  for (auto& helper : equilibrationHelpers)
  {
    auto& owner = systems[helper.target].tmmc;
    auto& test = windowTravelTests[helper.target];
    auto& m = helper.system.tmmc;
    auto& extra = helper.travel;
    auto merge = [](auto& dst, const auto& src)
    {
      for (std::size_t j = 0; j < src.size(); ++j) dst[j] += src[j];
    };
    auto mergeMoments =
        [&](auto& rows, auto& squares, auto& up, auto& down, const auto& more, const auto& moreUp, const auto& moreDown)
    {
      if (more.empty()) return;
      initializeMoments(rows, squares, up, down);
      merge(squares, more);
      for (std::size_t j = 0; j < more.size(); ++j)
      {
        up[j] = std::max(up[j], moreUp[j]);
        down[j] = std::max(down[j], moreDown[j]);
      }
    };
    mergeMoments(owner.cmatrix, test.squares, test.maxUp, test.maxDown, extra.squares, extra.maxUp, extra.maxDown);
    mergeMoments(owner.localCMatrix, test.localSquares, test.localMaxUp, test.localMaxDown, extra.localSquares,
                 extra.localMaxUp, extra.localMaxDown);
    merge(owner.cmatrix, m.cmatrix);
    merge(owner.localCMatrix, m.localCMatrix);
    merge(owner.lambdaAttempts, m.lambdaAttempts);
    merge(owner.directCBMC, m.directCBMC);
    merge(owner.chainSquares, m.chainSquares);
    merge(owner.directSquares, m.directSquares);
    m.clearStatisticsKeepBias();
    // Exploration changes the owner's bias between pooling updates. A
    // checkpoint or shutdown can occur at any barrier, before rescheduling.
    m.bias = owner.bias;
    // The crossings of the test walkers count together, and so do their samples: the time per crossing of a window
    // does not depend on the number of walkers that measured it.
    const bool testing = test.biasHeld && !test.passed;
    if (extra.biasHeld && testing)
    {
      test.heldSamples += extra.heldSamples;
      test.crossings += extra.crossings;
      test.helperCrossings += extra.crossings;
      test.coverageTrials.resize(std::max(test.coverageTrials.size(), extra.coverageTrials.size()));
      merge(test.coverageTrials, extra.coverageTrials);
      if (extra.crossings && !helper.crossed)
      {
        helper.crossed = true;
        ++test.helperWalkers;
      }
    }
    else if (extra.biasHeld && !test.passed)
    {
      // The test ended within the interval: its walker reached the deadline in 'performWalkerCycle', before the
      // counts of this interval could be added. They are those of the test that failed, not a reason to revive it:
      // its walker has gone on without the held bias since.
      test.failedSamples += extra.heldSamples;
      test.failedCrossings += extra.crossings;
    }
    const bool held = extra.biasHeld && testing;
    const auto lastEnd = extra.lastEnd;
    extra = {};
    extra.biasHeld = held;
    if (held) extra.lastEnd = lastEnd;
  }
  for (auto& helper : equilibrationHelpers)
  {
    auto& test = windowTravelTests[helper.target];
    if (!test.biasHeld || test.passed || !helper.crossed || !test.travelled(requiredWindowCrossings)) continue;
    test.passed = true;
    if (test.crossings > test.helperCrossings) continue;
    // The walker of the window has not crossed itself. It is the one that goes on to production: let it continue from
    // a configuration that travels.
    auto& owner = systems[helper.target];
    owner.exchangeConfiguration(helper.system);
    for (System* system : {&owner, &helper.system})
    {
      system->invalidateCellList();
      system->rebuildConfigurationDerivedState();
    }
  }

  // The local counts of an exploration, and of a test without a crossing, which sent its window back to exploration.
  if (!localFugacityRefinement || simulationStage != SimulationStage::Equilibration ||
      windowTravelTests.size() != systems.size()) return;
  for (std::size_t id = 0; id < systems.size(); ++id)
  {
    auto& test = windowTravelTests[id];
    auto& m = systems[id].tmmc;
    if (test.refining || m.localCMatrix.empty()) continue;
    retainCounts(*this, id, id < exploringLocally.size() && exploringLocally[id]);
    const auto clearLocalCounts = [](TransitionMatrix& matrix, WindowTravelTest& moments)
    {
      matrix.localCMatrix.clear();
      matrix.localFugacityRatio.clear();
      moments.localSquares.clear();
      moments.localMaxUp.clear();
      moments.localMaxDown.clear();
    };
    clearLocalCounts(m, test);
    test.localAttemptStart.clear();
    // Not every barrier assigns the helpers anew. One that stays with the window has the same arrays as the window:
    // its counts are added to them at the next barrier, and a restart file with other arrays is refused.
    for (auto& helper : equilibrationHelpers)
      if (helper.target == id) clearLocalCounts(helper.system.tmmc, helper.travel);
  }
}

void ParallelTMMC::extendEquilibration(std::size_t limit)
{
  // An equilibration that has converged ended below its limit. It is not resumed.
  // (as 'runStage' decides it: windows that pass their tests do not end it while nothing has checked the top of the
  // range and cycles are left. A run that was stopped there, by a signal or at its wall time, was taken for a finished
  // one: a larger limit was ignored, and the check still had to be made within the old one.)
  const bool finished =
      simulationStage == SimulationStage::Equilibration && equilibrationHasConverged() &&
      !(cyclesCompletedThisStage < numberOfEquilibrationCycles && uncheckedCeiling(*this));
  if (!automaticEquilibration || simulationStage > SimulationStage::Equilibration ||
      limit <= numberOfEquilibrationCycles || finished) return;
  // The checks of the lambda grid stay on the schedule of the limit that the stage started with ('runStage' keeps
  // it in the output, which is part of a restart file). A restart file of an earlier version has no record of it:
  // the limit that it was written with is the closest there is.
  if (simulationStage == SimulationStage::Equilibration && cyclesCompletedThisStage && tunesLambdaGrid(*this))
  {
    auto& stored = outputJson["output"]["tmmc"]["lambdaGridInterval"];
    if (!stored.is_number_unsigned()) stored = lambdaGridInterval(*this, numberOfEquilibrationCycles);
  }
  numberOfEquilibrationCycles = limit;
}

void ParallelTMMC::raiseLimits(std::size_t equilibration, std::size_t production)
{
  extendEquilibration(equilibration);
  if (simulationStage != SimulationStage::Production || !adaptiveCeiling || !automaticProduction) return;
  auto& stats = outputJson["output"]["tmmc"];
  const auto raise = [&](const char* key, std::size_t limit) { stats[key] = std::max(limit, stats.value(key, 0uz)); };
  raise("equilibrationCycleLimit", equilibration);
  raise("productionCycleLimit", production);
}

void ParallelTMMC::scheduleEquilibrationHelpers(std::size_t cycle)
{
  if (!hybridTM || !adaptiveWalkers || simulationStage != SimulationStage::Equilibration) return;
  recordOverlapStates(cycle);
  std::vector<std::size_t> load(systems.size());
  std::vector<bool> spare(systems.size());
  std::size_t busy = 0;
  for (std::size_t id = 0; id < systems.size(); ++id)
  {
    spare[id] = parkedWalker(*this, id);
    if (!spare[id]) ++busy;
  }
  auto capacity = workerCount() - std::min(busy, workerCount());
  if (!capacity && equilibrationHelpers.empty()) return;
  auto& log = outputJson["output"]["tmmc"]["equilibrationHelpers"];
  // Unsplit siblings share a range.
  auto isParent = [&](std::size_t id)
  {
    const auto slot = id % walkersPerTemperature();
    const auto& m = systems[id].tmmc;
    return (slot > 0uz && sameBounds(m, systems[id - 1uz].tmmc)) ||
           (slot + 1uz < walkersPerTemperature() && sameBounds(m, systems[id + 1uz].tmmc));
  };
  // The helpers of a window take its crossing test too: they are at the tested bias, on trajectories of their own.
  // A test that starts keeps no more than an equal share for every open window, so that it does not hold up the others.
  std::vector<std::size_t> share(numberOfTemperatures), open(numberOfTemperatures), testers(systems.size());
  for (const auto& helper : equilibrationHelpers) ++share[helper.target / walkersPerTemperature()];
  for (std::size_t id = 0; id < systems.size(); ++id)
    if (!windowTravelTests[id].passed && !isParent(id)) ++open[id / walkersPerTemperature()];
  for (std::size_t t = 0; t < numberOfTemperatures; ++t)
    if (open[t]) share[t] = (share[t] + open[t] - 1uz) / open[t];
  // The helpers of a refinement that waits for counts on some link are copies of its own walker, in the same packing, or
  // have returned to it. Start each of them again after the longest batch, from other packings where a neighbour has
  // one. The log tells when each started.
  auto started = [&](const ProductionHelper& helper)
  {
    for (const auto& event : std::views::reverse(log))
      if (event.at("event") == "start" && event.at("slot") == helper.slot) return event.at("cycle").get<std::size_t>();
    return 0uz;
  };
  auto starved = [&](const ProductionHelper& helper)
  {
    return refinementWait(windowTravelTests[helper.target], cycle) > maximumRefinementBatchCycles &&
           !isParent(helper.target) && cycle >= started(helper) + maximumRefinementBatchCycles &&
           helperSource(*this, helper.target, 0uz, cycle).state;
  };
  std::erase_if(equilibrationHelpers,
                [&](const auto& helper)
                {
                  const auto id = helper.target;
                  const auto& target = systems[id].tmmc;
                  auto& m = helper.system.tmmc;
                  const auto& test = windowTravelTests[id];
                  const bool held = test.biasHeld && !test.passed;
                  // After a test without a crossing the helpers start again, from other packings.
                  const bool failed = helper.tested && !test.biasHeld && !test.crossings;
                  const bool joins = held && !helper.tested;
                  if (!capacity || !spare[helper.slot] || test.passed || failed || starved(helper) ||
                      (held && isParent(id)) ||
                      (joins && testers[id] >= share[id / walkersPerTemperature()]) || !sameBounds(m, target) ||
                      m.lambdaGrid != target.lambdaGrid)
                  {
                    log.push_back({{"event", "stop"}, {"cycle", cycle}, {"slot", helper.slot}, {"target", id}});
                    return true;
                  }
                  if (held) ++testers[id];
                  ++load[id];
                  --capacity;
                  spare[helper.slot] = false;
                  return false;
                });
  for (auto& helper : equilibrationHelpers)
  {
    // Take part in a test from its start, and refine again after a partial one.
    if (auto& test = windowTravelTests[helper.target]; test.biasHeld != helper.tested)
    {
      helper.tested = test.biasHeld;
      helper.crossed = false;
      helper.travel = {};
      helper.travel.biasHeld = helper.tested;
      if (helper.tested) ++test.testHelpers;
    }
    // A reference reset starts a new empty local matrix on this trajectory too.
    const auto& target = systems[helper.target].tmmc;
    auto& m = helper.system.tmmc;
    m.bias = target.bias;
    m.localFugacityRatio = target.localFugacityRatio;
    m.localCMatrix.resize(target.localCMatrix.size());
  }
  for (std::size_t slot = 0; slot < systems.size() && capacity; ++slot)
  {
    if (!spare[slot]) continue;
    const auto first = walkerIndex(slot / walkersPerTemperature(), 0uz);
    const auto end = first + walkersPerTemperature();
    auto target = end;
    double best = 0.0;
    int bestRank = 3;
    for (auto id = first; id < end; ++id)
    {
      const auto& test = windowTravelTests[id];
      const auto& m = systems[id].tmmc;
      if (test.passed) continue;
      // Unsplit siblings already share a range. Use spare capacity there
      // only when no final window can accept a helper. A slot that would
      // otherwise be idle can join a test that has already started.
      const bool parent = isParent(id);
      if (parent && test.biasHeld) continue;
      const int rank = test.biasHeld ? 2 : (parent ? 1 : 0);
      if (rank > bestRank) continue;
      // Prioritize unexplored length and windows with failed crossings.
      const double score = std::sqrt(static_cast<double>(m.bias.size())) * (test.refining ? 1.0 : 2.0) *
                           static_cast<double>(1uz + std::min(2uz, test.failedTests)) /
                           static_cast<double>(1uz + load[id]);
      if (rank < bestRank || score > best)
      {
        bestRank = rank;
        best = score;
        target = id;
      }
    }
    if (target == end) continue;
    const auto seed = walkerSeed(random.seed, slot + systems.size(), cycle);
    const auto source = helperSource(*this, target, load[target], cycle);
    auto& helper =
        equilibrationHelpers.emplace_back(ProductionHelper{slot, target, {}, RandomNumber(seed), systems[target]});
    if (source.state)
    {
      // Keep the target's bias, local references and move controls. Neither
      // primary trajectory changes, even when the source is taking a test.
      System copy = *source.state;
      helper.system.exchangeConfiguration(copy);
    }
    helper.system.tmmc.clearStatisticsKeepBias();
    helper.system.invalidateCellList();
    helper.system.rebuildConfigurationDerivedState();
    helper.tested = helper.travel.biasHeld = windowTravelTests[target].biasHeld;
    if (helper.tested) ++windowTravelTests[target].testHelpers;
    ++load[target];
    --capacity;
    log.push_back({{"event", "start"}, {"cycle", cycle}, {"slot", slot}, {"target", target},
                   {"source", source.id}, {"recordedState", source.recorded},
                   {"crossingTest", helper.tested}, {"seed", seed}});
  }
}

// The crossings of a window in production, with those of its helpers, as in the test during equilibration. A window
// that needed all of its helpers there cannot be crossed four times by one walker in a reasonable time. The log of the
// assignments holds the crossings of the helpers that have stopped or passed, and is part of a restart file.
WindowTravelTest ParallelTMMC::windowTravelInProduction(std::size_t walkerId) const
{
  WindowTravelTest travel;
  travel.crossings = productionTravel.at(walkerId).crossings;
  auto add = [&](std::size_t crossings)
  {
    if (!crossings) return;
    travel.crossings += crossings;
    travel.helperCrossings += crossings;
    ++travel.helperWalkers;
  };
  const nlohmann::json::json_pointer path("/output/tmmc/helperAssignments");
  const nlohmann::json& json = outputJson;
  if (json.contains(path))
    for (const auto& event : json.at(path))
      if (event.at("target") == walkerId) add(event.value("crossings", 0uz));
  for (const auto& helper : helpers)
    if (helper.target == walkerId && !helper.travel.passed) add(helper.travel.crossings);
  return travel;
}

// The log entry of a helper that stops. One that has passed has reported its crossings already.
static nlohmann::json helperStop(const ParallelTMMC::ProductionHelper& helper, std::size_t cycle)
{
  nlohmann::json event = {{"cycle", cycle}, {"slot", helper.slot}, {"target", helper.target}, {"event", "stop"}};
  if (!helper.travel.passed) event["crossings"] = helper.travel.crossings;
  return event;
}

// The BET area that has passed its test is judged again at every later check, and a judgement changes only with new
// samples. The walkers of the windows that the area is read from used to stop with the test, so that for the rest of
// the run, which other windows can hold for a multiple of that time, the area and its error stayed what they were at
// that check. The error from a few blocks is a noisy number, the test is passed at one of its low values, and that
// value was then the error of the result: 0.27 % for argon in FAU at 87 K, after 0.95 % one check earlier, with an
// area 0.75 % below that of sixteen other seeds. Where a wide window happened to keep its walker, the error came
// back to 1 % for another 150,000 cycles and the test was withdrawn.
//
// These walkers go on, without being waited for. Each takes a thread that a helper of a window in need would have
// had, so the two are weighed the way the helpers are among themselves: a window in need by its score over the
// trajectories it has, a paused window by its part of the error of the area over the target. At equal value the
// walker goes first, since its samples count from the first one and those of a helper after its crossings.
std::vector<std::size_t> ParallelTMMC::continueWalkers(std::span<const double> claims,
                                                       std::span<const double> priority)
{
  const auto needed = static_cast<std::size_t>(std::ranges::count(activeWalkers, 1uz));
  auto capacity = workerCount() - std::min(needed, workerCount());
  // (the condition on which the run schedules helpers)
  const bool helpersCompete = adaptiveWalkers && (hybridTM || !sharedBias) && !priority.empty();
  std::vector<std::size_t> demand(numberOfWalkers), spare(numberOfTemperatures), continued;
  for (std::size_t id = 0; id < numberOfWalkers; ++id)
    if (!activeWalkers[id]) ++spare[id / walkersPerTemperature()];
  for (; capacity; --capacity)
  {
    double score = 0.0, claim = 0.0;
    std::size_t target = 0uz, walker = 0uz;
    for (std::size_t id = 0; id < numberOfWalkers; ++id)
    {
      if (activeWalkers[id] == 1uz)
      {
        if (!helpersCompete || !spare[id / walkersPerTemperature()]) continue;
        const double value = priority[id] / static_cast<double>(1uz + demand[id]);
        if (value > score)
        {
          score = value;
          target = id;
        }
      }
      else if (!activeWalkers[id] && claims[id] > claim)
      {
        claim = claims[id];
        walker = id;
      }
    }
    if (score == 0.0 && claim == 0.0) break;
    if (claim >= score)
    {
      activeWalkers[walker] = 2uz;
      continued.push_back(walker);
      --spare[walker / walkersPerTemperature()];
    }
    else
    {
      ++demand[target];
      --spare[target / walkersPerTemperature()];
    }
  }
  std::ranges::sort(continued);
  return continued;
}

// Lend idle CPU slots to windows whose uncertainty affects the isotherm.
// Each extra trajectory starts from a configuration in the destination
// window, with that window's frozen bias and a separate random stream.
// Assign only between complete batches. Never move a primary trajectory's
// accumulated counts or credit a helper with its parent's crossings.
void ParallelTMMC::scheduleHelpers(std::size_t completedCycles, bool canStart, std::span<const double> priority)
{
  // (a walker that goes on for the BET area has its thread, see 'continueWalkers')
  const auto busy = numberOfWalkers - static_cast<std::size_t>(std::ranges::count(activeWalkers, 0uz));
  const auto capacity = workerCount() - std::min(busy, workerCount());
  if (!capacity && helpers.empty()) return;

  // Greedy proportional allocation, including one existing walker per score.
  // Limit donors to the same temperature. Prefer a continuing trajectory
  // whenever a slot is still needed at its target.
  std::vector<std::size_t> demand(numberOfWalkers), spare(numberOfTemperatures);
  for (std::size_t id = 0; id < numberOfWalkers; ++id)
    if (!activeWalkers[id]) ++spare[id / walkersPerTemperature()];
  for (std::size_t i = 0; i < capacity; ++i)
  {
    double best = 0.0;
    std::size_t target = 0;
    for (std::size_t id = 0; id < numberOfWalkers; ++id)
    {
      if (activeWalkers[id] != 1uz || !spare[id / walkersPerTemperature()]) continue;
      const double score = priority[id] / static_cast<double>(1uz + demand[id]);
      if (score > best)
      {
        best = score;
        target = id;
      }
    }
    if (best == 0.0) break;
    ++demand[target];
    --spare[target / walkersPerTemperature()];
  }

  auto occupied = activeWalkers;
  auto& log = outputJson["output"]["tmmc"]["helperAssignments"];
  if (log.is_null()) log = nlohmann::json::array();
  std::erase_if(helpers, [&](const ProductionHelper& helper)
  {
    if (occupied[helper.slot] || !demand[helper.target] || (!canStart && !helper.travel.passed))
    {
      log.push_back(helperStop(helper, completedCycles));
      return true;
    }
    --demand[helper.target];
    occupied[helper.slot] = 1uz;
    return false;
  });
  if (!canStart) return;
  for (std::size_t id = 0; id < numberOfWalkers; ++id)
  {
    if (!demand[id]) continue;
    auto slot = walkerIndex(id / walkersPerTemperature(), 0uz);
    for (std::size_t i = 0; i < demand[id]; ++i)
    {
      while (occupied.at(slot)) ++slot;
      occupied[slot] = 1uz;
      const auto seed = walkerSeed(random.seed, slot, completedCycles);
      auto& helper = helpers.emplace_back(ProductionHelper{slot, id, {}, RandomNumber(seed), systems[id]});
      helper.travel.biasHeld = true;
      helper.system.tmmc.clearStatisticsKeepBias();
      helper.system.invalidateCellList();
      helper.system.rebuildConfigurationDerivedState();
      log.push_back({{"cycle", completedCycles}, {"slot", slot}, {"target", id}, {"seed", seed}, {"event", "start"}});
    }
  }
}

void ParallelTMMC::performHelperCycle(ProductionHelper& helper, std::size_t block)
{
  auto& system = helper.system;
  auto& matrix = system.tmmc;
  const auto component = system.tmmcComponent();
  std::size_t fractional = 0uz;
  for (std::size_t step = 0; step < numberOfStepsPerCycle; ++step)
  {
    const auto selected = system.randomComponent(helper.rng);
    performSamplingMove(system, helper.rng, selected, fractional, block, true, std::nullopt);
    const auto n = system.numberOfIntegerMoleculesPerComponent[component];
    const auto k = matrix.lambdaChain() ? system.components[component].lambdaGC.currentBin : 0uz;
    matrix.updateHistogram(n, k);
    ++matrix.numberOfSteps;
    if (!helper.travel.passed)
      helper.travel.visit(n, matrix.minMacrostate,
                          std::min(matrix.maxMacrostate, productionTop(helper.target / walkersPerTemperature())), k);
  }
  ++helper.travel.cycles;
}

// Each contributing batch adds the same duration (to within one cycle)
// to each jackknife block. Accumulate raw rows in slot order, keeping the
// primary walker statistics independent for the overlap test.
// The crossings of a helper count for its window from the start, its samples only after its own test. It starts as a
// copy of the primary walker: without crossings of its own it would mostly count the packing of that walker again.
void ParallelTMMC::collectHelpers(std::size_t block)
{
  for (auto& helper : helpers)
  {
    auto& m = helper.system.tmmc;
    if (!helper.travel.passed)
    {
      helperWarmupSteps += m.numberOfSteps;
      // Discard the entire test batch, including visits after the last crossing.
      if (block + 1uz == numberOfBlocks && helper.travel.crossings >= requiredWindowCrossings)
      {
        helper.travel.passed = true;
        outputJson["output"]["tmmc"]["helperAssignments"].push_back(
            {{"event", "ready"}, {"target", helper.target}, {"slot", helper.slot},
             {"warmupCycles", helper.travel.cycles}, {"crossings", helper.travel.crossings}});
      }
    }
    else
    {
      helperSteps += m.numberOfSteps;
      if (!helper.series)
      {
        helperTargets.push_back(helper.target);
        helperBlocks.emplace_back();
        helper.series = helperBlocks.size();
      }
      helperBlocks[helper.series - 1uz].push_back(productionRows(m));
      if (helperHistograms.empty()) helperHistograms.resize(numberOfWalkers);
      auto& histogram = helperHistograms[helper.target];
      if (histogram.empty()) histogram.resize(m.histogram.size());
      for (std::size_t i = 0; i < histogram.size(); ++i) histogram[i] += m.histogram[i];
    }
    m.clearStatisticsKeepBias();
  }
}

// Estimate relative precision from global equilibration samples only. In each
// direction the delta-method variance of log(mean p) is approximately
// (trials / ESS - 1) / (trials - 1), using the sample variance of p.
// Correlations enter the production jackknife.
static std::vector<double> mixedDirectWeights(std::span<const System> walkers, std::size_t lower, std::size_t upper)
{
  const auto bins = walkers.front().tmmc.lambdaBinCount();
  struct Moments
  {
    double sum{}, squares{}, trials{};
    std::optional<double> variance() const
    {
      if (!(trials >= 64.0 && sum > 0.0 && squares > 0.0)) return std::nullopt;
      const double inverseESS = (squares / sum) / sum;
      if (inverseESS > 1.0 / reliableMass) return std::nullopt;
      // Constant directional acceptances (e.g. ideal-gas lambda hops)
      // carry no counting noise. Ignore roundoff in the two moment sums.
      const double dispersion = trials * inverseESS - 1.0;
      return dispersion <= 1.e-10 ? 0.0 : dispersion / (trials - 1.0);
    }
  };
  struct Link
  {
    Moments up, down;
    std::optional<double> variance() const
    {
      const auto a = up.variance(), b = down.variance();
      if (!a || !b) return std::nullopt;
      return *a + *b;
    }
  };
  std::vector<Link> direct(upper - lower), chain(direct.size() * bins);
  // Pool both source rows, including proposals made at overlapping walls.
  auto add =
      [](auto& links, std::size_t offset, const auto& rows, const auto& squares, std::span<const double3> attempts)
  {
    if (squares.empty()) return;  // No equilibration samples.
    for (std::size_t i = 0; i < rows.size(); ++i)
    {
      const auto j = offset + i;
      const auto& row = rows[i];
      if (j < links.size())
      {
        auto& up = links[j].up;
        up.sum += row.z;
        up.squares += squares[i].z;
        up.trials += attempts.empty() ? rowTotal(row) : attempts[i].z;
      }
      if (j > 0uz)
      {
        auto& down = links[j - 1uz].down;
        down.sum += row.x;
        down.squares += squares[i].x;
        down.trials += attempts.empty() ? rowTotal(row) : attempts[i].x;
      }
    }
  };
  for (const auto& system : walkers)
  {
    const auto& m = system.tmmc;
    const auto offset = m.minMacrostate - lower;
    add(direct, offset, m.directCBMC, m.directSquares, {});
    add(chain, offset * bins, m.cmatrix, m.chainSquares, m.lambdaAttempts);
  }
  std::vector<double> weights(direct.size(), 0.0);
  for (std::size_t i = 0; i < direct.size(); ++i)
  {
    const auto integer = direct[i].variance();
    if (!integer) continue;  // Fractional first when neither path is well measured.
    double fractional = 0.0;
    bool complete = true;
    for (const auto& link : std::span(chain).subspan(i * bins, bins))
    {
      const auto hop = link.variance();
      if (!hop)
      {
        complete = false;
        break;
      }
      fractional += *hop;
    }
    if (!complete)
      weights[i] = 1.0;
    else if (fractional > 0.0)
      weights[i] = fractional / (fractional + *integer);
  }
  return weights;
}

// A direct swap spans the whole path between consecutive decoupled states.
// Work on the full ladder before slicing, since a window has only one hop
// beyond each wall. The two exterior entries keep the global reference.
static std::vector<double> directProductionFactors(std::span<const double> factors, std::size_t bins)
{
  const auto count = (factors.size() - 2uz) / bins;
  std::vector<double> direct(count + 2uz, 1.0);
  for (std::size_t i = 0; i < count; ++i)
  {
    double sum = 0.0;
    for (double factor : factors.subspan(1uz + i * bins, bins)) sum += std::log(factor);
    direct[i + 1uz] = std::exp(std::clamp(sum, -60.0, 60.0));
  }
  return direct;
}

// Merge frozen references once per temperature, including outward proposals.
static std::pair<std::vector<double>, std::vector<double>> productionLogRatios(const ParallelTMMC& driver,
                                                                               std::size_t temperature)
{
  if (!driver.localFugacity) return {};
  const auto& first = driver.systems[driver.walkerIndex(temperature, 0uz)].tmmc;
  const auto bins = first.lambdaBinCount();
  const auto count = driver.maxMacrostate - driver.minMacrostate;
  const bool mixed = !first.directCBMC.empty();
  std::vector<double> ratios(count * bins + 2uz, 0.0);
  std::vector<double> direct(mixed ? count + 2uz : 0uz, 0.0);
  auto merge = [](std::vector<double>& dest, std::size_t offset, std::span<const double> src)
  {
    for (std::size_t j = 0; j < src.size(); ++j)
    {
      const auto value = src[j];
      if (!isFiniteValue(value) || value <= 0.0) throw std::runtime_error("ParallelTMMC: invalid local reference");
      auto& ratio = dest.at(offset + j);
      if (ratio > 0.0 && ratio != value)
        throw std::runtime_error("ParallelTMMC: inconsistent fugacities on overlapping links");
      ratio = value;
    }
  };
  for (std::size_t w = 0; w < driver.walkersPerTemperature(); ++w)
  {
    const auto& m = driver.systems[driver.walkerIndex(temperature, w)].tmmc;
    if (m.lambdaBinCount() != bins || m.localCMatrix.size() != m.numberOfChainStates() ||
        m.localFugacityRatio.size() != m.localCMatrix.size() + 1uz ||
        (bins > 1uz && m.lambdaAttempts.size() != m.localCMatrix.size()) ||
        m.directCBMC.size() != (mixed ? m.numberOfMoleculeStates() : 0uz) ||
        m.localDirectCBMC.size() != m.directCBMC.size() ||
        m.directLocalFugacityRatio.size() != (mixed ? m.directCBMC.size() + 1uz : 0uz))
      throw std::runtime_error("ParallelTMMC: invalid local production matrix");
    const auto offset = m.minMacrostate - driver.minMacrostate;
    merge(ratios, offset * bins, m.localFugacityRatio);
    if (mixed) merge(direct, offset, m.directLocalFugacityRatio);
  }
  auto logRatios = [](const std::vector<double>& factors)
  {
    std::vector<double> shifts;
    for (std::size_t i = 1; i + 1uz < factors.size(); ++i)
    {
      if (!(factors[i] > 0.0)) throw std::runtime_error("ParallelTMMC: missing local reference");
      shifts.push_back(std::log(factors[i]));
    }
    return shifts;
  };
  return {logRatios(ratios), logRatios(direct)};
}

// What the counts of a window with direct insertions beside its fractional chain leave to be sampled.
struct MixedChainCheck
{
  bool fractionalGap{false};  // a step that the fractional chain has not measured
  bool pathsDiffer{false};    // the two pathways disagree on a step
};

// Independent primary walkers must use the same estimator as the pooled
// convergence check. Helpers contribute only to the pooled estimate.
static std::vector<double> productionIncrements(const ParallelTMMC& driver, std::size_t temperature,
                                                const TransitionMatrix& m, std::span<const double3> globalRows,
                                                std::span<const double> shifts, std::span<const double> directShifts,
                                                MixedChainCheck* check = nullptr)
{
  const auto bins = m.lambdaBinCount();
  const auto offset = m.minMacrostate - driver.minMacrostate;
  // (only the loadings up to the one where production ended the results, see 'updateProductionEnd')
  const auto top = driver.productionTop(temperature);
  if (m.minMacrostate >= top) return {};
  const auto states = std::min(m.maxMacrostate, top) - m.minMacrostate + 1uz;
  const bool local = !shifts.empty();
  const auto chainRows = (local ? std::span(m.localCMatrix) : globalRows).first((states - 1uz) * bins + 1uz);
  const auto attempts = std::span(m.lambdaAttempts).first(std::min(m.lambdaAttempts.size(), chainRows.size()));
  if (local) shifts = shifts.subspan(offset * bins, chainRows.size() - 1uz);
  auto chain = tmmcLogIncrements(chainRows, states, bins, -1e300, -1e299, attempts, shifts);
  if (m.directCBMC.empty() || (!check && !driver.combinePathways)) return chain;

  const auto directRows = std::span(local ? m.localDirectCBMC : m.directCBMC).first(states);
  if (local) directShifts = directShifts.subspan(offset, states - 1uz);
  const auto direct = tmmcLogIncrements(directRows, states, 1uz, -1e300, -1e299, {}, directShifts);
  for (std::size_t i = 0; i < chain.size(); ++i)
  {
    // A direct fallback must not certify a gap in fractional walker coverage.
    if (check && chain[i] <= -1e299) check->fractionalGap = true;
    if (check && direct[i] > -1e299 && chain[i] > -1e299 &&
        significantPathDifference(directRows, chainRows, bins, i, std::abs(direct[i] - chain[i])))
      check->pathsDiffer = true;
    if (driver.combinePathways)
    {
      const auto weight = directShare(chain[i], direct[i], driver.directWeights.at(temperature).at(offset + i));
      chain[i] = mixedIncrement(chain[i], direct[i], weight);
    }
  }
  return chain;
}

// The same derivatives for an area that is read at the monolayer point (see BETSurfaceArea::MonolayerPoint). The
// capacity is a function of the loadings at three pressures: the one with the largest n (1 - x)² and the two next to
// it. An increment that grows by d raises ln Pi of all loadings above it by d, and the logarithm of the mean loading
// at a pressure by d times the centred moment of those loadings over the mean. The capacity follows the logarithms of
// the three loadings with weights that add up to one, the shift of the point included.
static std::vector<double> monolayerPointLogAreaGradient(const std::vector<double>& logPi, std::size_t lowest,
                                                         std::span<const SimulatedIsothermPoint> points,
                                                         std::span<const double> logFugacityShifts,
                                                         double saturationPressure,
                                                         const BETSurfaceArea::MonolayerPoint& reference)
{
  std::vector<double> gradient(logPi.size() - 1uz), probabilities(logPi.size());
  // The pressures in order, as the fit read them: those that 'nitrogenBETIsotherm' hands to it, which leaves out a
  // pressure within 1e-12 of saturation. A point there (the end of a pressure range at P0) was kept here, and made a
  // candidate of the pressure below it, which the fit does not have.
  std::vector<std::size_t> order;
  for (std::size_t i = 0; i < points.size(); ++i)
  {
    const double x = points[i].pressure / saturationPressure;
    if (x > 0.0 && x < 1.0 - 1.e-12) order.push_back(i);
  }
  std::ranges::stable_sort(order, {}, [&](std::size_t i) { return points[i].pressure; });
  std::vector<IsothermPoint> given;
  for (const auto index : order)
    given.push_back({points[index].pressure / saturationPressure, points[index].moleculesPerCell});
  // One loading per pressure, the mean of those that were given for it, as the fit takes them before it looks for the
  // point (BETSurfaceArea::fromIsothermMonolayerPoint). 'members' holds where in 'order' the loadings of each of these
  // pressures are. Two loadings at one pressure were read here as two pressures: the point between three of them does
  // not exist, and the derivatives were those of a lower maximum, or all nought.
  std::vector<IsothermPoint> sorted;
  std::vector<std::pair<std::size_t, std::size_t>> members;
  for (std::size_t begin = 0; begin < given.size();)
  {
    const double x = given[begin].relativePressure;
    double loading = 0.0;
    std::size_t end = begin;
    do
    {
      loading += (given[end].moleculesPerCell - loading) / static_cast<double>(end - begin + 1uz);
      ++end;
    } while (end < given.size() && given[end].relativePressure == x);
    if (loading > 0.0 && isFiniteValue(loading))
    {
      sorted.push_back({x, loading});
      members.emplace_back(begin, end);
    }
    begin = end;
  }
  // The maximum that a refit takes.
  const auto centre = BETSurfaceArea::monolayerPointIndex(sorted, reference.searchLow, reference.searchHigh);
  if (!centre) return gradient;
  const std::size_t i = *centre;

  const auto point = BETSurfaceArea::monolayerPointThrough(sorted[i - 1uz], sorted[i], sorted[i + 1uz]);
  if (!point) return gradient;
  const auto& weights = point->weights;
  for (std::size_t j = 0; j < 3uz; ++j)
  {
    // The logarithm of a mean follows that of each of its loadings by the share of the loading in their sum: all of
    // it for a pressure that was given once.
    const auto [begin, end] = members[i + j - 1uz];
    const double sum = static_cast<double>(end - begin) * sorted[i + j - 1uz].moleculesPerCell;
    for (auto member = begin; member < end; ++member)
    {
      const std::size_t index = order[member];
      const double weight = weights[j] * (given[member].moleculesPerCell / sum);
      const double mean = meanAndCeiling(logPi, logFugacityShifts[index], lowest, probabilities).first;
      if (!(mean > 0.0)) continue;
      double tail = 0.0;
      for (auto k = logPi.size() - 1uz; k > 0uz; --k)
      {
        tail += (static_cast<double>(lowest + k) - mean) * probabilities[k];
        gradient[k - 1uz] += weight * tail / mean;
      }
    }
  }
  return gradient;
}

std::vector<double> tmmcBETLogAreaGradient(const std::vector<double>& logPi, std::size_t lowest,
                                           std::span<const SimulatedIsothermPoint> points,
                                           std::span<const double> logFugacityShifts, double saturationPressure,
                                           const BETSurfaceArea& fit)
{
  if (logPi.size() < 2uz || points.size() != logFugacityShifts.size())
    throw std::invalid_argument("TMMC BET sensitivity requires a connected chain and one shift per pressure");
  if (fit.monolayerPoint)
    return monolayerPointLogAreaGradient(logPi, lowest, points, logFugacityShifts, saturationPressure,
                                         *fit.monolayerPoint);
  // For a fixed OLS window, slope + intercept is the predicted ordinate at x = 1.
  std::vector<std::size_t> window;
  double meanX = 0.0, sxx = 0.0;
  for (std::size_t i = 0; i < points.size(); ++i)
  {
    const double x = points[i].pressure / saturationPressure;
    if (x <= 0.0 || x >= 1.0 - 1.e-12 || x < fit.windowLow || x > fit.windowHigh || points[i].moleculesPerCell <= 0.0)
      continue;
    window.push_back(i);
    const double diff = x - meanX;
    meanX += diff / static_cast<double>(window.size());
    sxx += diff * (x - meanX);
  }
  std::vector<double> gradient(logPi.size() - 1uz), probabilities(logPi.size());
  if (window.size() < 3uz || !(sxx > 0.0)) return gradient;
  for (auto i : window)
  {
    const double x = points[i].pressure / saturationPressure;
    const double weight = 1.0 / static_cast<double>(window.size()) + (1.0 - meanX) * (x - meanX) / sxx;
    const double y = x / ((1.0 - x) * points[i].moleculesPerCell);
    const double mean = meanAndCeiling(logPi, logFugacityShifts[i], lowest, probabilities).first;
    if (!(mean > 0.0)) continue;
    // n_m*y uses unit cells. The centered tail moment and mean both count the entire box.
    double tail = 0.0;
    for (auto k = logPi.size() - 1uz; k > 0uz; --k)
    {
      tail += (static_cast<double>(lowest + k) - mean) * probabilities[k];
      gradient[k - 1uz] += weight * fit.monolayerCapacity * y * (tail / mean);
    }
  }
  return gradient;
}

namespace
{
double gridPressure(std::pair<double, double> range, std::size_t count, std::size_t index)
{
  if (count == 1uz) return range.first;
  const double low = std::log(range.first);
  return std::exp(low + static_cast<double>(index) * (std::log(range.second) - low) / static_cast<double>(count - 1uz));
}

bool validBETArea(const BETSurfaceArea& fit)
{
  return !fit.plateauReading && fit.windowHigh > fit.windowLow && fit.monolayerCapacity > 0.0 &&
         isFiniteValue(fit.gravimetricArea) && fit.gravimetricArea > 0.0;
}

struct BETPrecision
{
  std::vector<SimulatedIsothermPoint> points;
  std::vector<std::vector<SimulatedIsothermPoint>> jack;
  std::vector<double> shifts;
  BETSurfaceArea fit{};
  double error{};
  double relativeError{};
  std::optional<double> change;
  std::size_t passes{};
  bool noWindowWithinError{};

  bool evaluate(const System& system, const BETProbeProperties& probe, double cells, double target,
                const nlohmann::json& history, const std::string& estimator, std::size_t cycles)
  {
    const double mass = system.frameworkMass().value_or(system.framework->unitCellMass * cells) / cells;
    const double volume = system.simulationBox.volume / cells;
    fit = fitNitrogenBET(points, mass, volume, probe);
    noWindowWithinError = noBETWindowWithinError(fit, points, jack, mass, volume, probe);
    if (!fit.monolayerPressureConsistent || !validBETArea(fit)) return false;
    std::vector<double> areas;
    for (const auto& omitted : jack)
    {
      // (by the rule that gave the area: the monolayer point of each, or the line through the same window)
      const auto refit = refitNitrogenBET(omitted, mass, volume, fit, probe);
      if (!validBETArea(refit)) return false;
      areas.push_back(refit.gravimetricArea);
    }
    error = jackknifeErrorEstimate(areas, fit.gravimetricArea, areas.size());
    relativeError = error / fit.gravimetricArea;
    if (!isFiniteValue(relativeError)) return false;
    if (relativeError <= target) passes = 1uz;
    if (!history.empty())
    {
      const auto& previous = history.back();
      if (previous.value("betValid", false) && previous.value("betStatus", "") == "Valid" &&
          previous.value("estimator", "") == estimator &&
          previous.value("cycles", 0uz) < cycles)
      {
        const double prior = previous.at("betArea").get<double>();
        change = std::abs(fit.gravimetricArea - prior) / prior;
        if (passes && previous.value("betConsecutivePasses", 0uz) && *change <= target) passes = 2uz;
      }
    }
    return true;
  }
};
}  // namespace

namespace
{
struct NegligibleIncrements
{
  std::vector<std::size_t> increments;
  double loadingChange{};         ///< Largest relative change of the loading by all of them together.
  std::size_t pressureIndex{};    ///< Where that is.
  double betChange{};             ///< Their relative change of the BET area.
  /// Per pressure, the relative change of the loading by the uncertain increments that are not among these.
  std::vector<double> otherChanges;
};

// Which poorly known increments cannot change the requested results noticeably? An increment that is off by d scales
// Pi at every higher N by exp(d). Near the ceiling, where a dense window is the slowest to sample, this moves little
// probability at any requested pressure. Take the deviations (zero for an increment that is known well enough) in the
// least favourable direction, and add up their changes: together they have to stay within the tolerance everywhere.
NegligibleIncrements negligibleIncrements(const std::vector<double>& logPi, std::size_t lowest,
                                          std::span<const double> logFugacityShifts, std::span<const double> deviations,
                                          double loadingTolerance, std::span<const double> betGradient = {},
                                          double betTolerance = 0.0)
{
  std::vector<std::size_t> uncertain;
  for (std::size_t j = 0; j < deviations.size(); ++j)
    if (deviations[j] > 0.0) uncertain.push_back(j);
  NegligibleIncrements result;
  if (uncertain.empty() || logFugacityShifts.empty()) return result;

  // Moves all probability to one side already. A larger one would leave only roundoff in the sums below.
  constexpr double largestDeviation = 20.0;
  const auto pressures = logFugacityShifts.size();
  std::vector<std::vector<double>> changes(uncertain.size(), std::vector<double>(pressures));
  std::vector<double> probabilities(logPi.size());
  for (std::size_t i = 0; i < pressures; ++i)
  {
    const double mean = meanAndCeiling(logPi, logFugacityShifts[i], lowest, probabilities).first;
    double above = 0.0, moment = 0.0;
    auto k = logPi.size() - 1uz;
    for (std::size_t u = uncertain.size(); u-- > 0uz;)
    {
      for (; k > uncertain[u]; --k)
      {
        above += probabilities[k];
        moment += (static_cast<double>(lowest + k) - mean) * probabilities[k];
      }
      for (const double sign : {-1.0, 1.0})
      {
        const double factor = std::expm1(sign * std::min(deviations[uncertain[u]], largestDeviation));
        const double change = std::abs(factor * moment / (1.0 + factor * above));
        changes[u][i] = std::max(changes[u][i], mean > 0.0 ? change / mean : 0.0);
      }
    }
  }

  std::vector<std::size_t> order(uncertain.size());
  std::iota(order.begin(), order.end(), 0uz);
  std::ranges::stable_sort(order, {}, [&](std::size_t u) { return std::ranges::max(changes[u]); });
  std::vector<double> total(pressures);
  result.otherChanges.assign(pressures, 0.0);
  for (const auto u : order)
  {
    const auto j = uncertain[u];
    const double bet = result.betChange + (betGradient.empty() ? 0.0 : std::abs(betGradient[j]) * deviations[j]);
    auto sum = total;
    for (std::size_t i = 0; i < pressures; ++i) sum[i] += changes[u][i];
    if (std::ranges::max(sum) > loadingTolerance || (!betGradient.empty() && bet > betTolerance))
    {
      for (std::size_t i = 0; i < pressures; ++i) result.otherChanges[i] += changes[u][i];
      continue;
    }
    total = std::move(sum);
    result.betChange = bet;
    result.increments.push_back(lowest + j);
  }
  std::ranges::sort(result.increments);
  const auto largest = std::ranges::max_element(total);
  result.loadingChange = *largest;
  result.pressureIndex = static_cast<std::size_t>(largest - total.begin());
  return result;
}
}  // namespace

// The increments of a window from the counts of its walker and of its helpers together.
static std::vector<double> incrementsWithHelpers(const ParallelTMMC& driver, std::size_t temperature, std::size_t id,
                                                 std::span<const double> shifts,
                                                 std::span<const double> directShifts,
                                                 MixedChainCheck* check = nullptr)
{
  auto window = driver.systems[id].tmmc;
  for (std::size_t i = 0; i < driver.helperTargets.size(); ++i)
  {
    if (driver.helperTargets[i] != id) continue;
    for (const auto& rows : driver.helperBlocks[i])
    {
      std::size_t offset = 0uz;
      for (auto* part : {&window.cmatrix, &window.directCBMC, &window.lambdaAttempts, &window.localCMatrix,
                         &window.localDirectCBMC})
        for (auto& row : *part) row += rows.at(offset++);
    }
  }
  return productionIncrements(driver, temperature, window, window.cmatrix, shifts, directShifts, check);
}

// The pooled production counts of a loading on an integer chain, as the estimate of 'pooledLogPi' has them.
static double3 pooledProductionRow(const ParallelTMMC& driver, std::size_t temperature, std::size_t loading)
{
  double3 row{};
  for (std::size_t slot = 0; slot < driver.walkersPerTemperature(); ++slot)
  {
    const auto id = driver.walkerIndex(temperature, slot);
    const auto& tm = driver.systems[id].tmmc;
    if (loading < tm.minMacrostate || loading > tm.maxMacrostate) continue;
    const auto start = driver.localFugacity ? tm.cmatrix.size() + tm.directCBMC.size() + tm.lambdaAttempts.size() : 0uz;
    const auto index = start + loading - tm.minMacrostate;
    row += driver.productionCollectionMatrix(id).at(index);
    for (std::size_t i = 0; i < driver.helperTargets.size(); ++i)
      if (driver.helperTargets[i] == id)
        for (const auto& rows : driver.helperBlocks[i]) row += rows.at(index);
  }
  return row;
}

// An upper limit of ln Pi(N + 1) - ln Pi(N) at the reference fugacity for a step of an integer chain that the walkers
// do not take, from their attempts at it. The ratio of two loadings is the acceptance of the insertion over that of
// the deletion. The insertion is accepted at most as often as would have given reliable counts on top of the ones that
// were found. (A step with reliable counts of its own is one that the walkers take: it is measured, not bounded.) The
// deletion is the measured one where the upper loading has reliable counts of it. Otherwise it is that of the loading
// itself: a molecule too many is not harder to remove than the last one that fits (as in closeCeiling). Those
// deletions were counted at the local fugacity of the step below, and a higher fugacity makes a deletion rarer by at
// most its ratio.
static std::optional<double> unsampledStepLimit(const ParallelTMMC& driver, std::size_t temperature,
                                                std::size_t loading, std::span<const double> shifts,
                                                nlohmann::json& record)
{
  if (loading <= driver.minMacrostate || loading >= driver.maxMacrostate) return std::nullopt;
  const auto here = pooledProductionRow(driver, temperature, loading);
  const auto above = pooledProductionRow(driver, temperature, loading + 1uz);
  const double trials = rowTotal(here);
  if (!(trials > 0.0) || here.z >= reliableMass) return std::nullopt;
  const auto link = loading - driver.minMacrostate;
  double limit = std::log((here.z + reliableMass) / trials);
  if (above.x >= reliableMass)
    limit -= std::log(above.x / rowTotal(above));
  else if (here.x >= reliableMass)
  {
    limit -= std::log(here.x / trials);
    if (!shifts.empty()) limit += std::max(0.0, shifts[link] - shifts[link - 1uz]);
  }
  else
    return std::nullopt;
  if (!shifts.empty()) limit -= shifts[link];
  record = {{"trials", trials}, {"up", here.z}, {"down", here.x}, {"reverse", above.x}, {"logRatioLimit", limit}};
  return limit;
}

// The largest relative change of the loading, over the pressures of the isotherm, by all loadings above the last one
// of 'logPi', when the first of them is less probable than that one by the given factor and every further one by the
// same factor again: the pores are full there, and no molecule fits better than the one before. A tail that does not
// decline has no sum, and nothing is known about it then.
static double missingAboveLimit(const ParallelTMMC& driver, std::size_t temperature, const std::vector<double>& logPi,
                                double logRatioLimit)
{
  const auto& system = driver.systems[driver.walkerIndex(temperature, 0uz)];
  const auto& component = system.components[system.tmmcComponent()];
  const double reference = system.pressure * component.molFraction * component.fugacityCoefficient.value_or(1.0);
  const double upper = static_cast<double>(driver.minMacrostate + logPi.size() - 1uz);
  double largest = 0.0;
  for (std::size_t i = 0; i < driver.reweightingNumberOfPressures; ++i)
  {
    const double p = gridPressure(driver.reweightingPressureRange, driver.reweightingNumberOfPressures, i);
    const double delta =
        std::log(tmmcFugacity(system, driver.numberOfTemperatures, p, driver.vaporRoot)) - std::log(reference);
    if (!(logRatioLimit + delta < 0.0)) return 1.0;
    const double ratio = std::exp(logRatioLimit + delta);
    const auto [mean, edge] = meanAndCeiling(logPi, delta, driver.minMacrostate);
    if (!(mean > 0.0)) return 1.0;
    // (the sums over k = 1, 2, ... of ratio^k and of ratio^k (upper + k - mean))
    const double tail = edge * ratio / (1.0 - ratio);
    const double moment = tail * (upper - mean + 1.0 / (1.0 - ratio));
    largest = std::max(largest, moment / ((1.0 + tail) * mean));
  }
  return std::min(1.0, largest);
}

// Production holds the range that equilibration found, and a step at its top that the walkers do not take leaves the
// results without an estimate: the full sample and every sample with one block left out have to measure every step,
// and production waited for that. For CBMC of argon in FAU at 87 K one run in sixteen had kept the range of 133 atoms
// that it started with. After 390,000 production cycles its walkers had tried the insertion at 131 atoms 938,000
// times with summed acceptances of 0.9, had been at 132 atoms once, for 92 attempts, and never at 133. It had no BET
// area after 470,000 cycles. Fourteen of the other runs ended at 130 to 132 atoms and finished within 390,000 cycles,
// with areas that differ by 0.2 %.
//
// The attempts bound such a step (see unsampledStepLimit), and with it all that lies above (see missingAboveLimit).
// Where the loadings above the lowest unmeasured step change the loading by less than the range may miss anyway
// (missingLoadingLimit), at every pressure, the results end at the loading below that step: 0.005 % against 0.01 % for
// that run, with a limit of 0.12 for the step. Two checks in a row have to find the same end, since a step that one
// check misses can be measured at the next, and no scout from the empty pores may have reached a higher loading.
// (New attempts between the two checks are not asked for: in the next 40,000 cycles of that run no walker was at 131
// atoms.) Nothing is cut from the range: the walkers keep their windows and their counts, and the estimates of
// 'pooledLogPi' leave out the loadings above the end.
//
// The limit is judged again at every check, and one that no longer holds keeps production going. Walkers that take
// the step after all, with reliable counts, give the results back to the whole range, and that loading is no end
// again. A window that held the end was crossed to that loading in the meantime, so its crossings start again.
//
// A chain of fractional states has many links to the next loading, and the attempts at one of them do not bound the
// step. Its range is left as it is.
//
// Returns whether the end has changed.
static bool updateProductionEnd(ParallelTMMC& driver, std::size_t temperature, std::size_t cycle,
                                const std::vector<double>& full, std::span<const std::size_t> gaps,
                                std::span<const double> shifts)
{
  constexpr auto none = std::numeric_limits<std::size_t>::max();
  const auto firstWalker = driver.walkerIndex(temperature, 0uz);
  const auto& window = driver.systems[firstWalker].tmmc;
  if (window.lambdaBinCount() > 1uz || !window.directCBMC.empty()) return false;
  auto& output = driver.outputJson["output"]["tmmc"];
  const double limit = missingLoadingLimit(driver);
  // (the list of the checks is made when there is one to add)
  auto record = [&](nlohmann::json check)
  {
    auto& checks = output["productionEndChecks"][temperature];
    if (checks.is_null()) checks = nlohmann::json::array();
    checks.push_back(std::move(check));
  };
  // What the loadings above 'loading', the last one of 'logPi', can add.
  auto judge = [&](std::size_t loading, const std::vector<double>& logPi) -> std::optional<nlohmann::json>
  {
    nlohmann::json check;
    const auto step = unsampledStepLimit(driver, temperature, loading, shifts, check);
    if (!step) return std::nullopt;
    check["cycle"] = cycle;
    check["loading"] = loading;
    check["maximum"] = driver.maxMacrostate;
    check["missingLoading"] = missingAboveLimit(driver, temperature, logPi, *step);
    check["missingLoadingLimit"] = limit;
    return check;
  };

  // The crossings of a window to an end of the results that is no longer the one it is crossed to do not count. Its
  // helpers start their test again as well, also those that had passed it: they had crossed the window up to that end
  // only, and a helper that has passed adds no crossings. (What they sampled so far stays; the next samples of such a
  // helper are a series of their own. The end moves between complete batches only, see 'scheduleHelpers'.)
  auto restartCrossings = [&](std::size_t id)
  {
    if (id < driver.productionTravel.size())
    {
      driver.productionTravel[id].crossings = 0uz;
      driver.productionTravel[id].lastEnd = WindowTravelTest::End::None;
    }
    for (auto& helper : driver.helpers)
    {
      if (helper.target != id) continue;
      helper.travel.crossings = 0uz;
      helper.travel.lastEnd = WindowTravelTest::End::None;
      helper.travel.cycles = 0uz;
      helper.travel.passed = false;
      helper.series = 0uz;
    }
    if (!output.contains("helperAssignments")) return;
    for (auto& event : output["helperAssignments"])
    {
      if (event.value("target", none) != id || !event.contains("crossings")) continue;
      event["crossingsToEarlierEnd"] = event["crossings"];
      event.erase("crossings");
    }
  };

  const auto current = driver.productionTop(temperature);
  if (current < driver.maxMacrostate && connected(full))
  {
    auto& end = output["productionEnd"][temperature];
    const auto since = end.value("since", cycle);
    const auto taken = pooledProductionRow(driver, temperature, current);
    if (taken.z >= reliableMass)
    {
      record({{"cycle", cycle}, {"lifted", current}, {"trials", rowTotal(taken)}, {"up", taken.z}});
      std::print(driver.stream,
                 "Production cycle {}: the results no longer end at {} molecules. The step to {} molecules has "
                 "summed acceptances of {:.3g} in {:.0f} attempts\n",
                 cycle, current, current + 1uz, taken.z, rowTotal(taken));
      end = nullptr;
      driver.productionEnds[temperature] = none;
      for (auto id = firstWalker; id < firstWalker + driver.walkersPerTemperature(); ++id)
      {
        const auto& m = driver.systems[id].tmmc;
        if (m.minMacrostate < current && m.maxMacrostate > current) restartCrossings(id);
      }
      return true;
    }
    if (const auto check = judge(current, full))
      end = *check;
    else
      end["missingLoading"] = 1.0;
    end["since"] = since;
  }

  if (gaps.empty()) return false;
  const nlohmann::json::json_pointer peak("/initialization/ceilingScouts/highestScoutPeak");
  const auto visited = driver.outputJson.contains(peak) ? driver.outputJson.at(peak).get<std::size_t>() : 0uz;
  std::optional<nlohmann::json> proposal;
  for (const auto gap : gaps)
  {
    const auto states = gap - driver.minMacrostate + 1uz;
    if (gap <= driver.minMacrostate || states > full.size()) break;
    const std::vector<double> cut(full.begin(), full.begin() + static_cast<std::ptrdiff_t>(states));
    // (nothing can be said about what lies above a step that the estimate lacks lower down)
    if (!connected(cut)) break;
    if (gap < visited) continue;
    auto check = judge(gap, cut);
    if (!check || check->at("missingLoading").get<double>() > limit) continue;
    proposal = std::move(check);
    break;
  }
  if (!proposal) return false;
  // The check before this one has to have found the same end.
  const auto& history = output["productionCheckHistory"][temperature];
  const nlohmann::json::json_pointer earlier(std::format("/productionEndChecks/{}", temperature));
  bool confirmed = false;
  if (output.contains(earlier) && !output.at(earlier).empty() && !history.empty())
  {
    const auto& previous = output.at(earlier).back();
    confirmed = previous.value("loading", none) == proposal->at("loading").get<std::size_t>() &&
                previous.value("cycle", 0uz) == history.back().value("cycles", none);
  }
  (*proposal)["confirmed"] = confirmed;
  record(*proposal);
  if (!confirmed) return false;
  const auto loading = proposal->at("loading").get<std::size_t>();
  output["productionEnd"][temperature] = *proposal;
  output["productionEnd"][temperature]["since"] = cycle;
  driver.productionEnds.resize(driver.numberOfTemperatures, none);
  driver.productionEnds[temperature] = loading;
  // A window that held an earlier end and lies above this one was crossed to the earlier one. Nothing counts its
  // crossings while it lies above the end, and those it had would be taken for crossings of the whole window once
  // the end is given up.
  for (auto id = firstWalker; id < firstWalker + driver.walkersPerTemperature(); ++id)
  {
    const auto& m = driver.systems[id].tmmc;
    if (m.minMacrostate >= loading && m.minMacrostate < current && m.maxMacrostate > current) restartCrossings(id);
  }
  std::print(driver.stream,
             "Production cycle {}: the results end at {} molecules. The step to {} molecules was tried {:.0f} times "
             "with summed acceptances of {:.3g},\n    and the loadings above change the loading by less than {:.2g} % "
             "(limit {:g} %)\n",
             cycle, loading, loading + 1uz, proposal->at("trials").get<double>(), proposal->at("up").get<double>(),
             100.0 * proposal->at("missingLoading").get<double>(), 100.0 * limit);
  return true;
}

bool ParallelTMMC::checkProduction(std::size_t completedCycles, std::span<double> priority)
{
  // Each test uses only frozen-bias production samples. Keep collecting for
  // both sides of a discrepancy, since we do not know which side is wrong.
  auto& output = outputJson["output"]["tmmc"];
  if (output.contains("terminationReason")) output.erase("terminationReason");
  bool persistentInvalid = false;
  bool readyExceptBET = true;
  std::ranges::fill(priority, 0.0);
  std::vector<std::size_t> extend(numberOfWalkers, 0uz);
  // What a window still adds to the error of a BET area that has passed its test, over the target.
  std::vector<double> claims(numberOfWalkers, 0.0);
  for (std::size_t t = 0; t < numberOfTemperatures; ++t)
  {
    const auto first = walkerIndex(t, 0uz);
    const auto end = first + walkersPerTemperature();
    const auto [shifts, directShifts] = productionLogRatios(*this, t);
    // The pooled estimate and its leave-one-out replicates come first: they tell where the results end (see
    // updateProductionEnd), and the walkers are judged up to that loading.
    std::vector<std::size_t> pathDisagreements;
    std::vector<double> fullWeights;
    std::vector<std::size_t> gaps;
    std::vector<double> full;
    std::vector<std::vector<double>> jack;
    bool supported = false;
    bool allBlocksConnected = true;
    auto estimate = [&]
    {
      gaps.clear();
      jack.clear();
      allBlocksConnected = true;
      full = pooledLogPi(t, std::nullopt, false, false, &pathDisagreements, shifts, nullptr, directShifts,
                         &fullWeights, &gaps);
      supported = connected(full);
      for (std::size_t b = 0; b < numberOfBlocks; ++b)
      {
        if (allBlocksConnected)
          allBlocksConnected = connected(pooledLogPi(t, b, false, false, nullptr, shifts, nullptr, directShifts));
        jack.push_back(pooledLogPi(t, b, true, false, nullptr, shifts, nullptr, directShifts, &fullWeights, &gaps));
        supported &= connected(jack.back());
      }
      // Individual blocks are diagnostic. Only gaps in the full estimate
      // or a leave-one-out replicate prevent a jackknife uncertainty.
      std::ranges::sort(gaps);
      gaps.erase(std::ranges::unique(gaps).begin(), gaps.end());
    };
    estimate();
    if (updateProductionEnd(*this, t, completedCycles, full, gaps, shifts)) estimate();
    const auto top = productionTop(t);
    const bool ended = top < maxMacrostate;

    // Adjacent comparisons alone can miss a gradual spread across seeds.
    std::vector<double> lowest(top - minMacrostate, 1e300);
    std::vector<double> highest(top - minMacrostate, -1e300);
    std::vector<std::size_t> untravelled;
    for (std::size_t id = first; id < end; ++id)
    {
      const auto& m = systems[id].tmmc;
      // (a window above the loading where the results end has nothing to add to them)
      if (m.minMacrostate >= top) continue;
      MixedChainCheck own;
      const auto g = productionIncrements(*this, t, m, m.cmatrix, shifts, directShifts, &own);
      const bool travelled = windowTravelInProduction(id).travelled(requiredWindowCrossings);
      if (!travelled) untravelled.push_back(id);
      // A step that the walker of a window has not taken is not waited for when its helpers have: they are
      // trajectories of their own that crossed the window, their counts are in the pooled estimate, and their
      // crossings count for the window already. For CBMC of argon in FAU at 87 K two runs in sixteen had a last
      // window of 128 to 133 atoms whose walker was never at 133 atoms in 650,000 and 690,000 production cycles,
      // with 1.3 million and 0.4 million attempts at 132. Twelve helpers of each had crossed that window 32 and 28
      // times, every step was measured in the full sample and without each block, and the BET area had first passed
      // its test at cycles 600,000 and 440,000. Both runs still waited for that one walker.
      // The same holds for the steps of the fractional chain of a window with direct insertions beside it: a step that
      // its walker alone has not measured kept such a run going whatever its helpers had. The counts that are taken
      // for those of the walker are held to the same comparison of the two pathways: the pooled one below has the
      // counts of the other walkers of a step as well, in which a difference of these is lost.
      bool measured = connected(g) && !own.fractionalGap;
      bool pathsDiffer = own.pathsDiffer;
      if (!measured)
      {
        MixedChainCheck together;
        measured = connected(incrementsWithHelpers(*this, t, id, shifts, directShifts, &together)) &&
                   !together.fractionalGap;
        pathsDiffer = pathsDiffer || together.pathsDiffer;
      }
      if (!travelled || !measured || pathsDiffer) extend[id] = 1uz;
      for (std::size_t i = 0; i < g.size(); ++i)
      {
        if (g[i] <= -1e299) continue;
        const auto j = m.minMacrostate - minMacrostate + i;
        lowest[j] = std::min(lowest[j], g[i]);
        highest[j] = std::max(highest[j], g[i]);
      }
    }

    auto extendAt = [&](std::size_t n, double weight = 0.0)
    {
      for (std::size_t id = first; id < end; ++id)
      {
        const auto& m = systems[id].tmmc;
        if (m.minMacrostate <= n && n < m.maxMacrostate)
        {
          extend[id] = 1uz;
          if (!priority.empty()) priority[id] += weight;
        }
      }
    };
    for (auto n : pathDisagreements) extendAt(n);
    // How far a poorly known increment may be off, zero for the others.
    std::vector<double> deviations(lowest.size(), 0.0);
    for (std::size_t i = 0; i < lowest.size(); ++i)
      if (highest[i] - lowest[i] > poorlyConvergedIncrementError) deviations[i] = highest[i] - lowest[i];
    for (auto n : gaps) extendAt(n, 1.0);
    auto flags = std::span(extend).subspan(first, end - first);
    double worstError = 0.0;
    double worstPressure = 0.0;
    double largestContribution = 0.0;
    std::size_t dominantIncrement = 0uz;
    double ceiling = 0.0, ceilingError = 0.0;
    double missing = 0.0, missingError = 0.0;
    std::vector<std::size_t> loadingIncrements;
    auto& history = outputJson["output"]["tmmc"]["productionCheckHistory"][t];
    const std::string estimator = localFugacity ? "local" : "global";
    const auto betTarget = t == 0uz ? targetRelativeBETAreaError : std::nullopt;
    BETPrecision bet;
    bool betValid = false;
    double dominantBETError = 0.0;
    std::size_t dominantBETIncrement = 0uz;
    std::vector<std::size_t> betIncrements;
    std::vector<std::size_t> betContinuedIncrements;
    bool extendAll = !supported && gaps.empty();
    NegligibleIncrements negligible;
    if (supported)
    {
      std::vector<double> incrementErrors(full.size() - 1uz);
      std::vector<double> values(numberOfBlocks);
      for (std::size_t i = 0; i < incrementErrors.size(); ++i)
      {
        for (std::size_t b = 0; b < numberOfBlocks; ++b) values[b] = jack[b][i + 1uz] - jack[b][i];
        incrementErrors[i] = jackknifeErrorEstimate(values, full[i + 1uz] - full[i], numberOfBlocks);
        if (incrementErrors[i] > poorlyConvergedIncrementError)
          deviations[i] = std::max(deviations[i], incrementErrors[i]);
      }

      std::vector<double> probabilities(full.size());
      std::vector<double> logFugacityShifts, betGradient;
      std::vector<double> needed(incrementErrors.size(), 0.0);
      const auto& system = systems[first];
      const auto& component = system.components[system.tmmcComponent()];
      double cells = 1.0;
      if (betTarget)
      {
        const auto counts = system.framework->numberOfUnitCells;
        cells = static_cast<double>(counts.x * counts.y * counts.z);
        bet.jack.resize(numberOfBlocks);
      }
      const double reference = system.pressure * component.molFraction * component.fugacityCoefficient.value_or(1.0);
      for (std::size_t i = 0; i < reweightingNumberOfPressures; ++i)
      {
        const double p = gridPressure(reweightingPressureRange, reweightingNumberOfPressures, i);
        const double delta = std::log(tmmcFugacity(system, numberOfTemperatures, p, vaporRoot)) - std::log(reference);
        logFugacityShifts.push_back(delta);
        const auto [mean, tail] = meanAndCeiling(full, delta, minMacrostate, probabilities);
        if (tail > ceiling && !closedCeiling(*this))
        {
          ceiling = tail;
          for (std::size_t b = 0; b < numberOfBlocks; ++b)
            values[b] = meanAndCeiling(jack[b], delta, minMacrostate).second;
          ceilingError = jackknifeErrorEstimate(values, tail, numberOfBlocks);
        }
        // What the loadings beyond the range would add to this loading tells whether the range is large enough.
        // (the attempts at the step out of the last loading tell that where the results end below the range)
        const double gap = missingLoading(full, delta, minMacrostate);
        if (gap > missing && !closedCeiling(*this) && !ended)
        {
          missing = gap;
          for (std::size_t b = 0; b < numberOfBlocks; ++b) values[b] = missingLoading(jack[b], delta, minMacrostate);
          missingError = jackknifeErrorEstimate(values, gap, numberOfBlocks);
        }
        for (std::size_t b = 0; b < numberOfBlocks; ++b)
          values[b] = meanAndCeiling(jack[b], delta, minMacrostate).first;
        if (betTarget)
        {
          bet.shifts.push_back(delta);
          bet.points.push_back({p, mean / cells});
          for (std::size_t b = 0; b < numberOfBlocks; ++b) bet.jack[b].push_back({p, values[b] / cells});
        }
        const double error = jackknifeErrorEstimate(values, mean, numberOfBlocks);
        const double relativeError = mean > 0.0 ? error / mean : 1.0;
        const bool worst = i == 0uz || relativeError > worstError;
        if (worst)
        {
          worstError = relativeError;
          worstPressure = p;
          largestContribution = 0.0;
        }
        const bool failing = targetRelativeLoadingError && relativeError > *targetRelativeLoadingError;
        if (!worst && !failing) continue;

        // Changing increment j shifts log Pi at every N above j. The derivative
        // of the mean is the centered first moment of that upper tail. Use it
        // only to schedule work. The full jackknife still decides convergence.
        const double share =
            mean * targetRelativeLoadingError.value_or(0.0) / static_cast<double>(incrementErrors.size());
        double sensitivity = 0.0;
        bool located = false;
        for (std::size_t k = full.size() - 1uz; k > 0uz; --k)
        {
          sensitivity += (static_cast<double>(minMacrostate + k) - mean) * probabilities[k];
          const double contribution = sensitivity * incrementErrors[k - 1uz];
          if (worst && contribution > largestContribution)
          {
            largestContribution = contribution;
            dominantIncrement = minMacrostate + k - 1uz;
          }
          if (failing && contribution > share)
          {
            needed[k - 1uz] =
                std::max(needed[k - 1uz], contribution / std::max(mean, 1.0e-300) / *targetRelativeLoadingError);
            located = true;
          }
        }
        if (failing && !located) extendAll = true;
      }
      for (std::size_t i = 0; i < needed.size(); ++i)
        if (needed[i] > 0.0) loadingIncrements.push_back(minMacrostate + i);

      if (betTarget)
      {
        const auto probe = requireBETProbeProperties(component);
        betValid = bet.evaluate(system, probe, cells, *betTarget, history, estimator, completedCycles);
        if (betValid)
        {
          betGradient =
              tmmcBETLogAreaGradient(full, minMacrostate, bet.points, bet.shifts, probe.saturationPressure, bet.fit);
          const double share = *betTarget / static_cast<double>(betGradient.size());
          for (std::size_t i = 0; i < betGradient.size(); ++i)
          {
            const double contribution = std::abs(betGradient[i]) * incrementErrors[i];
            if (contribution > dominantBETError)
            {
              dominantBETError = contribution;
              dominantBETIncrement = minMacrostate + i;
            }
            if (contribution <= share) continue;
            if (bet.passes < 2uz)
            {
              betIncrements.push_back(minMacrostate + i);
              needed[i] = std::max(needed[i], contribution / *betTarget);
              continue;
            }
            // The test is passed, and the increment is not waited for. Its windows go on while the run lasts: as
            // long as one increment adds more than its share, the errors of all of them could add up to the target.
            betContinuedIncrements.push_back(minMacrostate + i);
            for (std::size_t id = first; id < end; ++id)
            {
              const auto& m = systems[id].tmmc;
              if (m.minMacrostate <= minMacrostate + i && minMacrostate + i < m.maxMacrostate)
                claims[id] += contribution / *betTarget;
            }
          }
        }
      }
      for (std::size_t i = 0; i < needed.size(); ++i)
        if (needed[i] > 0.0) extendAt(minMacrostate + i, needed[i]);
      negligible = negligibleIncrements(full, minMacrostate, logFugacityShifts, deviations,
                                        std::min(negligibleLoadingChange, targetRelativeLoadingError.value_or(1.0)),
                                        betGradient, betTarget.value_or(0.0));
    }
    std::vector<std::size_t> uncertain;
    for (std::size_t i = 0; i < deviations.size(); ++i)
      if (deviations[i] > 0.0 && !std::ranges::binary_search(negligible.increments, minMacrostate + i))
        uncertain.push_back(minMacrostate + i);
    for (const auto n : uncertain) extendAt(n);
    // Without a dominant precision target, share spare slots among the windows
    // still failing their own checks. Score before adding exchange neighbours.
    // Extra samples improve pooled estimates, never a primary's crossing count.
    if (hybridTM && !priority.empty() && supported && loadingIncrements.empty() && betIncrements.empty())
      for (auto id = first; id < end; ++id)
        if (extend[id]) priority[id] = 1.0;

    // A frozen range cannot grow. Stop only after repeated, well resolved
    // violations with connected full and leave-one-out estimates.
    const double loadingLimit = missingLoadingLimit(*this);
    // (the limit of what the loadings above an end of the results can add is no estimate of it, and one that is
    // too high only keeps production going: see updateProductionEnd)
    if (ended) missing = outputJson["output"]["tmmc"]["productionEnd"][t].value("missingLoading", 1.0);
    const bool excessive = supported && !ended && missing - 3.0 * missingError > loadingLimit;
    // Count consecutive ceiling violations only for the same estimator.
    const auto excessiveWithSameEstimator = [&](const nlohmann::json& check)
    { return check.value("excessiveEdge", false) && check.value("estimator", "global") == estimator; };
    const bool insufficient =
        excessive && history.size() >= 2uz && history.back().value("cycles", 0uz) < completedCycles &&
        excessiveWithSameEstimator(history.back()) && excessiveWithSameEstimator(history[history.size() - 2uz]);
    productionRangeInsufficient |= insufficient;
    // Keep every physical safeguard and requested loading target independent
    // of the extra confirmation samples requested by BET alone.
    // (an estimate within its own error of the limit does not hold production, see missesLoading)
    const bool missed = missesLoading(missing, missingError, loadingLimit);
    readyExceptBET &= supported && !extendAll && !missed &&
                      (!targetRelativeLoadingError || worstError <= *targetRelativeLoadingError) &&
                      std::ranges::all_of(flags, [](auto flag) { return !flag; });
    // No BET area can be computed across a missing increment. That is no reason to continue all windows if it lasts:
    // the finished ones would occupy the threads that helpers need to find the increment.
    const bool lastingGap = !gaps.empty() && !history.empty() && history.back().contains("unsupportedIncrements") &&
                            !history.back().at("unsupportedIncrements").empty();
    // The verdict that the isotherm has no BET window is a result as well. Once it stands, the samples of all windows
    // are not needed any more, and the run waits only for those that fail a check of their own. With all windows
    // going, no thread is left for a helper of these: argon in IRMOF-10 at 87 K had its verdict, and its 24 walkers
    // went on for three poorly known increments above 760 of 783 atoms.
    nlohmann::json verdict = {{"estimator", estimator}, {"cycles", completedCycles}};
    if (betTarget)
    {
      if (supported)
      {
        recordBETWindow(verdict, bet.fit);
        verdict["noBETWindowWithinError"] = bet.noWindowWithinError;
      }
      const bool eligible = supported && pathDisagreements.empty() && !missed &&
                            (!automaticEquilibration || equilibrationHasConverged());
      persistentInvalid = persistentInvalidBET(verdict, history.empty() ? nullptr : &history.back(), eligible);
      if (bet.passes < 2uz && betIncrements.empty() && !lastingGap && !persistentInvalid) extendAll = true;
    }
    if (extendAll || missed) std::ranges::fill(flags, 1uz);
    if (swapEvery && hybridTM)
    {
      const auto needed = std::vector<std::size_t>(flags.begin(), flags.end());
      for (std::size_t i = 0; i < needed.size(); ++i)
        if (needed[i])
        {
          if (i) flags[i - 1uz] = 1uz;
          if (i + 1uz < flags.size()) flags[i + 1uz] = 1uz;
        }
    }
    auto& status = outputJson["output"]["tmmc"]["productionChecks"][t];
    status = {{"temperature", temperatures[t]},
              {"estimator", estimator},
              {"cycles", completedCycles},
              {"connected", supported},
              {"allBlocksConnected", allBlocksConnected},
              {"unsupportedIncrements", gaps},
              {"pathDisagreements", pathDisagreements},
              {"walkersWithoutCrossings", untravelled},
              {"uncertainIncrements", uncertain},
              {"negligibleIncrements", negligible.increments},
              {"negligibleLoadingChange", negligible.loadingChange},
              {"negligibleBETAreaChange", negligible.betChange},
              {"targetRelativeLoadingError", nullptr},
              {"loadingConverged", nullptr},
              {"targetRelativeBETAreaError", nullptr},
              {"maxRelativeLoadingError", nullptr},
              {"maxRelativeLoadingErrorPressurePa", nullptr},
              {"loadingErrorIncrements", loadingIncrements},
              {"dominantLoadingIncrement", nullptr},
              {"maxCeilingProbability", nullptr},
              {"maxMissingLoading", nullptr},
              {"missingLoadingLimit", loadingLimit},
              {"walkersToExtend", std::ranges::count(flags, 1uz)},
              {"walkerIds", nlohmann::json::array()},
              {"continuedWalkerIds", nlohmann::json::array()}};
    if (ended) status["resultsEnd"] = top;
    if (targetRelativeLoadingError)
    {
      status["targetRelativeLoadingError"] = *targetRelativeLoadingError;
      status["loadingConverged"] = supported && worstError <= *targetRelativeLoadingError;
    }
    if (betTarget)
    {
      status.update(verdict);
      status["targetRelativeBETAreaError"] = *betTarget;
      status["betValid"] = betValid;
      status["betConsecutivePasses"] = bet.passes;
      status["betConverged"] = bet.passes == 2uz;
      status["betErrorIncrements"] = betIncrements;
      status["betContinuedIncrements"] = betContinuedIncrements;
      for (auto key : {"betArea", "betAreaError", "betRelativeAreaError", "betRelativeChange", "betWindow",
                       "dominantBETIncrement"})
        status[key] = nullptr;
      if (betValid)
      {
        status["betArea"] = bet.fit.gravimetricArea;
        status["betAreaError"] = bet.error;
        status["betRelativeAreaError"] = bet.relativeError;
        if (bet.change) status["betRelativeChange"] = *bet.change;
        status["betWindow"] = {bet.fit.windowLow, bet.fit.windowHigh};
        if (dominantBETError > 0.0)
          status["dominantBETIncrement"] = {{"N", dominantBETIncrement},
                                            {"estimatedRelativeAreaError", dominantBETError}};
        std::print(stream,
                   "BET at cycle {}: {:.6g} +/- {:.3g} m^2/g, relative error {:.4g} (target {:.4g}), {}/2 passes\n",
                   completedCycles, bet.fit.gravimetricArea, bet.error, bet.relativeError, *betTarget, bet.passes);
      }
      else
        std::print(stream, "BET at cycle {}: {} ({} consecutive stable checks without a BET area). "
                           "Precision requires connected samples and a monolayer point in every block.\n",
                   completedCycles, status.value("betStatus", "Incomplete"), status.at("invalidBETChecks").get<std::size_t>());
    }
    for (std::size_t id = first; id < end; ++id)
      if (extend[id]) status["walkerIds"].push_back(id);
    if (supported)
    {
      status["maxRelativeLoadingError"] = worstError;
      status["maxRelativeLoadingErrorPressurePa"] = worstPressure;
      status["maxCeilingProbability"] = ceiling;
      status["maxMissingLoading"] = missing;
      if (largestContribution > 0.0)
        status["dominantLoadingIncrement"] = {{"N", dominantIncrement}, {"estimatedLoadingError", largestContribution}};
    }
    if (supported) status["ceilingProbabilityError"] = ceilingError;
    if (supported) status["missingLoadingError"] = missingError;
    status["excessiveEdge"] = excessive;
    status["insufficientRange"] = insufficient;
    history.push_back(status);
  }
  if (persistentInvalid && readyExceptBET && !productionRangeInsufficient)
  {
    auto& check = output["productionChecks"][0];
    output["terminationReason"] = noBETAreaReason(check);
    check["terminationReason"] = noBETAreaReason(check);
    check["walkersToExtend"] = 0uz;
    check["walkerIds"].clear();
    output["productionCheckHistory"][0].back() = check;
    activeWalkers.assign(numberOfWalkers, 0uz);
    return false;
  }
  activeWalkers = std::move(extend);
  const auto remaining = std::ranges::count(activeWalkers, 1uz);
  // (a run that ends here has no use for them)
  const auto continued = remaining ? continueWalkers(claims, priority) : std::vector<std::size_t>{};
  for (const auto id : continued)
  {
    const auto t = id / walkersPerTemperature();
    output["productionChecks"][t]["continuedWalkerIds"].push_back(id);
    output["productionCheckHistory"][t].back() = output["productionChecks"][t];
  }
  std::print(stream, "Automatic production at cycle {}: {} of {} walkers need more sampling", completedCycles,
             remaining, numberOfWalkers);
  if (!continued.empty()) std::print(stream, ", {} more go on for the BET area", continued.size());
  std::print(stream, "\n");
  return remaining == 0;
}

namespace
{
// Keep the workers alive across synchronization intervals. The caller also
// executes tasks. A slot is owned by just one thread until the next boundary.
class WalkerWorkers
{
 public:
  explicit WalkerWorkers(std::size_t count) : barrier(count)
  {
    workers.reserve(count - 1uz);
    try
    {
      for (std::size_t i = 1; i < count; ++i)
        workers.emplace_back([this, i]
        {
          WalkerEwaldWorkspace scratch;
          for (;;)
          {
            barrier.wait(i);
            if (!task) return;
            work(i, scratch);
            barrier.wait(i);
          }
        });
    }
    catch (...)
    {
      for (std::size_t i = workers.size() + 1uz; i < count; ++i) barrier.drop();
      barrier.wait(0);
      throw;
    }
  }

  ~WalkerWorkers()
  {
    task = {};
    barrier.wait(0);
  }

  void run(std::size_t count, std::function<void(std::size_t, WalkerEwaldWorkspace&)> action)
  {
    if (workers.empty())
    {
      for (std::size_t i = 0; i < count; ++i) action(i, caller);
      return;
    }
    task = std::move(action);
    limit = count;
    next = workers.size() + 1;
    barrier.wait(0);
    work(0, caller);
    barrier.wait(0);
    if (error) std::rethrow_exception(error);
  }

 private:
  void work(std::size_t worker, WalkerEwaldWorkspace& scratch) noexcept
  {
    try
    {
      // Stable first assignments keep a walker's phase tables on the same
      // worker. Only oversubscribed intervals need the shared queue.
      if (worker < limit) task(worker, scratch);
      if (limit <= workers.size() + 1) return;
      for (;;)
      {
        const auto id = next.fetch_add(1uz, std::memory_order_relaxed);
        if (id >= limit) return;
        task(id, scratch);
      }
    }
    catch (...)
    {
      std::scoped_lock lock(errorMutex);
      if (!error) error = std::current_exception();
    }
  }

  WalkerEwaldWorkspace caller;
  WalkerBarrier<> barrier;
  std::function<void(std::size_t, WalkerEwaldWorkspace&)> task;
  std::size_t limit{};
  std::atomic<std::size_t> next{};
  std::mutex errorMutex;
  std::exception_ptr error;
  std::vector<std::jthread> workers;
};
}  // namespace

// Production holds the range that equilibration found. Where it finds that the loadings above the end are needed after
// all (see 'checkProduction'), the run used to stop with the request to repeat the equilibration. For CFCMC of nitrogen
// in MFI at 77 K a range of 200 molecules was shortened to 182 at cycle 255,000, on counts of a packing that had not
// relaxed: they made the loadings above 182 up to 30 log units too improbable. That end was final, and after 130,000
// production cycles the loading at the saturation pressure was 2.2 % too low, where 0.01 % is allowed. In 19 hours the
// run had a BET area and no isotherm up to saturation.
//
// The range now grows by what the counts of production ask for, as at a check in equilibration, and the run goes back
// to equilibration at the cycle where that ended. The windows that hold the old end, and those that share the longer
// range with them, are explored and tested again. All others keep their bias, the test that they passed and their
// counts, which are those of production. The next production starts from nothing, as every production does.
//
// No extrapolation shortens the range to the end that was too low, or below it, a second time. Every return leaves
// fewer ends, so that a run cannot go back and forth for ever. (The range can still close there, when the attempts at
// the next loading show that it does not fit: see 'closeCeiling'. Production accepts that.) A longer range needs the
// time of an extension in equilibration. Without that time, at the largest range that is allowed, or when the walkers
// cannot be placed, the run stops with the message, as before.
bool ParallelTMMC::returnToEquilibration()
{
  auto& stats = outputJson["output"]["tmmc"];
  const auto completed = numberOfEquilibrationCycles;
  const auto limit = stats.value("equilibrationCycleLimit", completed);
  if (!productionRangeInsufficient || !adaptiveCeiling || !hybridTM || !automaticEquilibration ||
      windowTravelTests.size() != systems.size() || (localFugacityRefinement && !localFugacity) ||
      limit <= completed || limit - completed < std::max(limit / 10uz, windowTestCycles))
    return false;
  const auto& scout = *nitrogenBETFillingCeiling;
  const auto old = maxMacrostate;
  const auto largest = scout.gurvichCap;
  const auto anchor = ceilingAnchor(scout);
  if (old >= largest || anchor >= old) return false;

  // The distribution at the saturation pressure, which needs the longest range.
  const auto [shifts, directShifts] = productionLogRatios(*this, 0uz);
  const auto logPi = pooledLogPi(0uz, std::nullopt, false, false, nullptr, shifts, nullptr, directShifts);
  if (!connected(logPi)) return false;
  const auto& component = systems.front().components[systems.front().tmmcComponent()];
  const double reference =
      systems.front().pressure * component.molFraction * component.fugacityCoefficient.value_or(1.0);
  const double delta =
      std::log(tmmcFugacity(systems.front(), 1uz, scout.saturationPressure, vaporRoot) / reference);
  std::vector<double> slopes;
  for (auto n = anchor; n < old; ++n) slopes.push_back(logPi[n + 1uz] - logPi[n] + delta);
  const double loadingLimit = missingLoadingLimit(*this);
  const auto estimate = estimateCeiling(anchor, old, largest, std::array{std::span<const double>(slopes)}, 1.e-6,
                                        loadingLimit, longestExtension(stats, old));
  // (another pressure can miss more than that of saturation)
  const auto proposal = std::min(largest, std::max(old + 1uz, estimate ? estimate->proposal : old + 1uz));

  // Production does not add the squares of the acceptances that the counts of an equilibration have. Without them, and
  // without a largest one, the support of a step is the sum of its acceptances, which is never too much.
  for (auto& test : windowTravelTests)
  {
    test.squares.clear();
    test.localSquares.clear();
    for (auto* largestOnes : {&test.maxUp, &test.maxDown, &test.localMaxUp, &test.localMaxDown})
      std::ranges::fill(*largestOnes, 0.0);
  }
  const auto floor = std::exchange(ceilingFloor, std::min(ceilingFloor, old));
  const auto previousLimit = std::exchange(ceilingLimit, largest);
  simulationStage = SimulationStage::Equilibration;
  numberOfEquilibrationCycles = limit;
  resizeCeiling(proposal, completed);
  if (maxMacrostate <= old)
  {
    ceilingFloor = floor;
    ceilingLimit = previousLimit;
    simulationStage = SimulationStage::Production;
    numberOfEquilibrationCycles = completed;
    return false;
  }

  for (std::size_t id = 0; id < systems.size(); ++id)
  {
    auto& system = systems[id];
    auto& m = system.tmmc;
    auto& test = windowTravelTests[id];
    if (id < equilibrationWangLandauSteps.size())
      m.wangLandauFactor = std::max(m.wangLandauFactor, equilibrationWangLandauSteps[id]);
    m.localDirectCBMC.clear();
    m.directLocalFugacityRatio.clear();
    // (the counts of a refinement at a local fugacity go on with those of production, and its references)
    if (!localFugacityRefinement || !test.refining)
    {
      m.localCMatrix.clear();
      m.localFugacityRatio.clear();
      test.localMaxUp.clear();
      test.localMaxDown.clear();
    }
    if (combinePathways)
    {
      // (no acceptance is above one, and neither are the squares)
      m.chainSquares = m.cmatrix;
      m.directSquares = m.directCBMC;
    }
    // The averages of a walker are those of one production in one window. Setting another number of blocks is what
    // makes them anew.
    system.setNumberOfBlocks(numberOfBlocks + 1uz);
    system.setNumberOfBlocks(numberOfBlocks);
  }
  ceilingFloor = std::max(ceilingFloor, old + 1uz);

  const auto& checks = stats["productionChecks"];
  const auto last = checks.is_array() && !checks.empty() ? checks.front() : nlohmann::json::object();
  const auto number = [&](const char* key)
  { return last.contains(key) && last.at(key).is_number() ? last.at(key).get<double>() : 0.0; };
  const double missing = number("maxMissingLoading"), error = number("missingLoadingError");
  stats["ceilingSafetyChecks"].push_back({{"cycle", completed}, {"maximum", old}, {"production", true},
                                          {"missingLoading", missing}, {"missingLoadingLimit", loadingLimit},
                                          {"tailProposal", maxMacrostate}});
  stats["insufficientRanges"].push_back({{"maximum", old}, {"extendedTo", maxMacrostate},
                                         {"equilibrationCycles", completed},
                                         {"productionCycles", numberOfProductionCycles}, {"check", last}});
  std::print(stream,
             "Production cycle {}: the range of {} molecules is too low. The loadings above it change the loading by\n"
             "    {:.2g} +/- {:.2g} % (limit {:g} %). The range goes to {} molecules, and the run goes back to "
             "equilibration\n",
             numberOfProductionCycles, old, 100.0 * missing, 100.0 * error, 100.0 * loadingLimit, maxMacrostate);

  // What belongs to the production that has ended.
  for (const char* key : {"productionChecks", "productionCheckHistory", "productionWindows", "productionCeiling",
                          "productionEnd", "productionEndChecks", "helperAssignments", "productionConverged",
                          "productionRangeInsufficient", "wangLandau", "neededCeiling", "neededCeilingWait"})
    stats.erase(key);
  productionConverged = productionRangeInsufficient = false;
  productionTravel.clear();
  activeWalkers.clear();
  productionEnds.clear();
  directWeights.clear();
  helperTargets.clear();
  helperBlocks.clear();
  helperHistograms.clear();
  helperSteps = helperWarmupSteps = 0uz;
  exchangeAttempts = exchangeAccepted = 0uz;
  productionStartCollectionMatrices.clear();
  productionStartHistograms.clear();
  equilibrationWangLandauSteps.clear();
  blockCollectionMatrices.assign(numberOfWalkers, {});
  numberOfProductionCycles = stats.value("productionCycleLimit", numberOfProductionCycles);

  // The equilibration goes on at the cycle where it ended. The cycles of the time evolution count on from here.
  cyclesCompletedThisStage = completed;
  absoluteCycleOffset -= completed;
  returnedToEquilibration = true;
  return true;
}

void ParallelTMMC::runStage(SimulationStage stage, std::size_t numberOfCycles)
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
  // (in this process, and not from a restart file)
  const bool returned = std::exchange(returnedToEquilibration, false);

  simulationStage = stage;

  // (also on a resume from an older restart file, which has no tests)
  if (stage == SimulationStage::Equilibration && automaticEquilibration && windowTravelTests.size() != systems.size())
  {
    windowTravelTests.assign(systems.size(), WindowTravelTest{});
  }

  // The limits of both stages, for a production that goes back to equilibration ('returnToEquilibration'). A stage that
  // ends before its limit replaces that by its own length.
  if (adaptiveCeiling && automaticEquilibration && automaticProduction && stage >= SimulationStage::Equilibration)
  {
    auto& stats = outputJson["output"]["tmmc"];
    if (stage == SimulationStage::Equilibration)
      stats["equilibrationCycleLimit"] = numberOfCycles;
    else if (startCycle == 0uz || !stats.contains("productionCycleLimit"))
      stats["productionCycleLimit"] = numberOfCycles;
  }

  // serial per-stage preparation
  if (startCycle == 0uz && stage == SimulationStage::Equilibration)
  {
    seedHybridBias(*this);
    for (System& system : systems)
    {
      // drop the collection-matrix statistics of the relaxing initial configurations
      system.tmmc.clearStatisticsKeepBias();
      if (combinePathways)
      {
        auto& m = system.tmmc;
        m.chainSquares.resize(m.cmatrix.size());
        m.directSquares.resize(m.directCBMC.size());
      }
      // Count proposal directions and acceptance sums over exactly the same interval.
      if ((adaptiveCeiling || sharedBias || localFugacity || !system.tmmc.directCBMC.empty()) && system.tmmc.lambdaChain())
        system.tmmc.lambdaAttempts.assign(system.tmmc.cmatrix.size(), double3{});

      for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
      {
        if (system.tmmc.lambdaChain() && componentId == system.tmmcComponent()) continue;
        Component& component = system.components[componentId];
        component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
        component.lambdaGC.clear();
      }
      system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
      system.pairSwapLambdaClearBookkeeping();
      system.reactionLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Initialize);
      system.reactionLambdaClearBookkeeping();
    }
  }
  if (stage == SimulationStage::Production && startCycle > 0uz)
  {
    // Older checkpoints can contain an adaptive Wang-Landau or transition-matrix bias.
    // Preserve the saved weights and flag any statistics collected before freezing them.
    for (std::size_t walkerId = 0; walkerId < systems.size(); ++walkerId)
    {
      TransitionMatrix& matrix = systems[walkerId].tmmc;
      if (matrix.wangLandauBiasIsFixed()) continue;
      matrix.useWangLandau = true;
      matrix.fixWangLandauBias();
      std::print(stream, "WARNING: walker {} resumed with its bias fixed. Earlier production samples used an adaptive bias.\n",
                 walkerId);
      outputJson["output"]["tmmc"]["wangLandau"][walkerId]["fixedOnResume"] = true;
    }
  }
  if (startCycle == 0uz && stage == SimulationStage::Production)
  {
    if (sharedBias)
    {
      if (unresolvedCeiling(*this))
      {
        std::ofstream json(outputJsonFileName);
        json << outputJson.dump(4);
        throw std::runtime_error("ParallelTMMC: unresolved excess probability at the upper boundary. "
                                 "Check ceilingSafetyChecks before increasing the ceiling.");
      }
      if (windowTravelTests.size() != systems.size() || !equilibrationHasConverged())
      {
        std::ofstream json(outputJsonFileName);
        json << outputJson.dump(4);
        throw std::runtime_error("ParallelTMMC: shared bias equilibration ended before all final windows passed "
                                 "their fixed-bias tests. See output/output.parallel_tmmc.txt. To continue, set "
                                 "RestartFromBinaryFile to true and NumberOfEquilibrationCycles to a larger limit.");
      }
      previousSharedIncrements.clear();
      previousSharedMass.clear();
      for (const auto& system : systems)
        outputJson["output"]["tmmc"]["productionWindows"].push_back(
            {system.tmmc.minMacrostate, system.tmmc.maxMacrostate});
    }
    // (a production that went back to equilibration was a part of it)
    totalEquilibrationSimulationTime += totalProductionSimulationTime;
    totalProductionSimulationTime = std::chrono::duration<double>::zero();
    productionTravel.assign(systems.size(), WindowTravelTest{});
    for (auto& travel : productionTravel) travel.biasHeld = true;
    productionEnds.clear();
    if (auto& stats = outputJson["output"]["tmmc"]; stats.is_object())
    {
      stats.erase("productionEnd");
      stats.erase("productionEndChecks");
    }
    activeWalkers.assign(systems.size(), 1uz);
    if (adaptiveCeiling)
    {
      outputJson["output"]["tmmc"]["productionCeiling"] = maxMacrostate;
      std::print(stream, "Frozen production ceiling: {} molecules\n", maxMacrostate);
    }
    directWeights.clear();
    if (combinePathways)
    {
      for (std::size_t t = 0; t < numberOfTemperatures; ++t)
      {
        const auto walkers = std::span(systems).subspan(walkerIndex(t, 0uz), walkersPerTemperature());
        directWeights.push_back(mixedDirectWeights(walkers, minMacrostate, maxMacrostate));
      }
    }
    if (localFugacity)
    {
      // The pooled production estimator uses whole rows, including proposals
      // rejected at a wall. Both directions must use one common reference on
      // every link, even when submitted from different overlapping windows.
      for (std::size_t t = 0; t < numberOfTemperatures; ++t)
      {
        auto walkers = std::span(systems).subspan(walkerIndex(t, 0uz), walkersPerTemperature());
        const auto tests = localFugacityRefinement
                               ? std::span<const WindowTravelTest>(windowTravelTests)
                                     .subspan(walkerIndex(t, 0uz), walkers.size())
                               : std::span<const WindowTravelTest>{};
        // Read the refinement measurements before replacing their references.
        // increment() already restores the slope at the global fugacity.
        const auto links = poolLinks(walkers, minMacrostate, maxMacrostate, 0uz, 1uz, tests, localFugacityRefinement);
        std::vector<double> factors(links.size() + 2uz, 1.0);
        for (std::size_t k = 0; k < links.size(); ++k)
        {
          double slope = 0.0;
          if (links[k].supported())
            slope = -links[k].increment();
          else
          {
            // Average frozen log-bias differences over windows containing
            // both endpoints. A shared wall must use the same ratio on both sides.
            std::size_t count = 0;
            for (const auto& walker : walkers)
            {
              const auto& m = walker.tmmc;
              const auto offset = (m.minMacrostate - minMacrostate) * m.lambdaBinCount();
              if (k < offset || k - offset + 1uz >= m.bias.size()) continue;
              const auto j = k - offset;
              slope += m.bias[j + 1uz] - m.bias[j];
              ++count;
            }
            if (count) slope /= static_cast<double>(count);
          }
          factors[k + 1uz] = std::exp(std::clamp(slope, -60.0, 60.0));
        }
        const auto& first = walkers.front().tmmc;
        const auto directFactors =
            first.directCBMC.empty() ? std::vector<double>{} : directProductionFactors(factors, first.lambdaBinCount());
        for (auto& walker : walkers)
        {
          auto& m = walker.tmmc;
          const auto offset = m.minMacrostate - minMacrostate;
          const auto window = std::span(factors).subspan(offset * m.lambdaBinCount(), m.cmatrix.size() + 1uz);
          if (!directFactors.empty())
          {
            const auto direct = std::span(directFactors).subspan(offset, m.directCBMC.size() + 1uz);
            m.directLocalFugacityRatio.assign(direct.begin(), direct.end());
            m.localDirectCBMC.assign(m.directCBMC.size(), double3{});
          }
          m.localFugacityRatio.assign(window.begin(), window.end());
          m.localCMatrix.assign(m.cmatrix.size(), double3{});
        }
      }
    }
    productionStartCollectionMatrices.resize(systems.size());
    productionStartHistograms.resize(systems.size());
    equilibrationWangLandauSteps.assign(systems.size(), 0.0);
    for (std::size_t walkerId = 0; walkerId < systems.size(); ++walkerId)
    {
      System& system = systems[walkerId];

      // The collection matrix estimates conditional averages at each macrostate. Discard the
      // exploration samples and freeze the bias even if the Wang-Landau step missed its target.
      equilibrationWangLandauSteps[walkerId] = system.tmmc.wangLandauFactor;
      system.tmmc.fixWangLandauBias();
      system.tmmc.chainSquares.clear();
      system.tmmc.directSquares.clear();
      system.tmmc.clearStatisticsKeepBias();
      if (walkerId < windowTravelTests.size()) windowTravelTests[walkerId].localAttemptStart.clear();
      if (!localFugacity)
      {
        system.tmmc.localCMatrix.clear();
        system.tmmc.localFugacityRatio.clear();
        system.tmmc.directLocalFugacityRatio.clear();
        system.tmmc.localDirectCBMC.clear();
      }
      if (system.tmmc.lambdaChain()) system.tmmc.lambdaAttempts.assign(system.tmmc.cmatrix.size(), double3{});
      productionStartCollectionMatrices[walkerId] = system.tmmc.cmatrix;
      productionStartHistograms[walkerId] = system.tmmc.histogram;

      system.mc_moves_statistics.clearMoveStatistics();
      system.mc_moves_cputime.clearTimingStatistics();

      for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
      {
        Component& component = system.components[componentId];
        component.mc_moves_statistics.clearMoveStatistics();
        component.mc_moves_cputime.clearTimingStatistics();

        if (!(system.tmmc.lambdaChain() && componentId == system.tmmcComponent()))
        {
          component.lambdaGC.WangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
          component.lambdaGC.clear();
        }
      }
      system.pairSwapLambdaWangLandauIteration(PropertyLambdaProbabilityHistogram::WangLandauPhase::Finalize);
      system.pairSwapLambdaClearBookkeeping();
      system.reactionLambdaFinalize();
      system.reactionLambdaClearBookkeeping();
      // Wang-Landau only lowers the bias: left as it ended, exp(-bias) in System::weight() overflows and
      // every weighted average of the production run becomes inf / inf
      system.normalizeLambdaBiasFactors();
    }
    std::fill(stepsPerWalker.begin(), stepsPerWalker.end(), 0uz);
  }

  {
    std::scoped_lock lock(outputMutex);
    const std::string_view stageName = (stage == SimulationStage::PreInitialization) ? "Pre-initialization"
                                       : (stage == SimulationStage::Initialization)  ? "Initialization"
                                       : (stage == SimulationStage::Equilibration)   ? "Equilibration"
                                                                                     : "Production";
    if (startCycle == 0uz && stage == SimulationStage::Production)
    {
      if (hybridTM)
        std::print(stream, "\nHybridTM biases qualified and frozen after {} equilibration cycles\n",
                   numberOfEquilibrationCycles);
      else
        std::print(stream, "\nWang-Landau step of the macrostate bias after {} equilibration cycles (target {:.1e})\n",
                   numberOfEquilibrationCycles, wangLandauTarget);
      for (std::size_t walkerId = 0; walkerId < systems.size(); ++walkerId)
      {
        if (hybridTM)
        {
          outputJson["output"]["tmmc"]["wangLandau"][walkerId] = {
              {"enabled", false}, {"fixedInProduction", true}, {"passedWithPooledBias", passedWithPooledBias(walkerId)}};
          continue;
        }
        const double step = equilibrationWangLandauSteps[walkerId];
        std::print(stream, "    walker {:4d} (temperature {:10.4f} [K], window [{}, {}]): {:.3e}, {}bias fixed in production\n",
                   walkerId, systems[walkerId].temperature, systems[walkerId].tmmc.minMacrostate,
                   systems[walkerId].tmmc.maxMacrostate, step,
                   passedWithPooledBias(walkerId) ? "pooled qualification, " : (step > wangLandauTarget ? "target missed, " : ""));
        outputJson["output"]["tmmc"]["wangLandau"][walkerId] = {{"step", step},
                                                                {"target", wangLandauTarget},
                                                                {"targetMet", step <= wangLandauTarget},
                                                                {"fixedInProduction", true}};
        if (sharedBias)
          outputJson["output"]["tmmc"]["wangLandau"][walkerId]["passedWithPooledBias"] = passedWithPooledBias(walkerId);
      }
      if (!unconvergedWalkers().empty())
      {
        std::print(stream,
                   "    WARNING: {} of {} windows missed the Wang-Landau target. A fixed bias can trap walkers and give\n"
                   "             unreliable ln Pi. Extend equilibration (now {} cycles) and check window overlaps.\n",
                   unconvergedWalkers().size(), systems.size(), numberOfEquilibrationCycles);
      }
    }
    if (startCycle == 0uz && stage == SimulationStage::Production && !untravelledWalkers().empty())
    {
      std::print(
          stream,
          "    WARNING: {} of {} windows were not crossed from end to end {} times with a fixed bias. Their walkers\n"
          "             can stay in one part of the window, and ln Pi can be wrong or incomplete there.\n",
          untravelledWalkers().size(), systems.size(), requiredWindowCrossings);
    }
    if (startCycle == 0uz)
    {
      std::print(stream, "\n{} stage: {} cycles on {} walkers\n", stageName, numberOfCycles, numberOfWalkers);
    }
    else if (returned)
    {
      std::print(stream, "\n{} stage: continued at cycle {} of {} on {} walkers\n", stageName, startCycle,
                 numberOfCycles, numberOfWalkers);
    }
    else
    {
      std::print(stream, "\n{} stage: resumed from binary restart at cycle {} of {} on {} walkers\n", stageName,
                 startCycle, numberOfCycles, numberOfWalkers);
    }
    std::flush(stream);
  }

  if (stage == SimulationStage::Production && startCycle < numberOfCycles && traceFractionalMolecule)
    startFractionalTraces();
  const std::size_t stageCycleOffset = absoluteCycleOffset;

  const bool automatic = automaticEquilibration && stage == SimulationStage::Equilibration;
  // Three early chances to learn the grid. All workers use the same absolute
  // cycle numbers on a restart, with at least half the stage left to re-equilibrate.
  // Short cooperative runs still need barriers for splitting and comparing biases.
  const auto wlInterval = automatic && sharedBias
                              ? std::min(rescaleWangLandauEvery, std::max(1uz, numberOfCycles / 16uz))
                              : rescaleWangLandauEvery;
  const auto syncEvery = automatic && hybridTM ? hybridSyncInterval(*this, numberOfCycles) : wlInterval;
  auto interval = std::min(wlInterval, numberOfCycles / 8uz);
  // The checks of the grid belong to the start of the equilibration, and their cycles follow from the length that
  // the stage started with. A limit that is raised on a restart ('extendEquilibration') lengthens the interval:
  // taken from the new limit, checks that had passed came back at later cycles (a change of the grid clears the
  // counts and the crossing tests of its temperature, also those that had passed), and the checks of the ceiling
  // waited for them. The interval of the start is kept in the output, which is part of a restart file.
  if (stage == SimulationStage::Equilibration && tunesLambdaGrid(*this))
  {
    auto& stored = outputJson["output"]["tmmc"]["lambdaGridInterval"];
    if (startCycle != 0uz && stored.is_number_unsigned())
      interval = stored.get<std::size_t>();
    else
      stored = interval;
  }
  const bool tuneGrid = stage == SimulationStage::Equilibration && optimizeLambda &&
                        systems.front().tmmc.lambdaBinCount() >= 3uz && interval != 0uz;
  auto gridCheckDue = [=](std::size_t cycle)
  {
    return tuneGrid && (cycle == interval || cycle == 2uz * interval || cycle == 4uz * interval);
  };
  // Repeated observations of almost the same cumulative tail cannot
  // confirm an excess. Keep this cadence independent of bias pooling.
  auto ceilingCheckDue = [&](std::size_t cycle)
  {
    if (!automatic || !adaptiveCeiling || (tuneGrid && cycle <= 4uz * interval)) return false;
    if (ceilingFinalized) return cycle % 5000uz == 0uz || cycle == numberOfCycles;
    return cycle % 5000uz == 0uz && cycle <= ceilingPairDeadline(*this) && numberOfCycles - cycle > windowTestCycles;
  };
  bool equilibrationEnded = false;
  const bool adaptive = automaticProduction && stage == SimulationStage::Production;
  const auto exchangeEvery = windowExchangeInterval(stage);
  // Bound checkpoint memory to 100 batches. Each contains numberOfBlocks
  // snapshots, so consecutive samples can be regrouped at every check.
  const std::size_t batches = adaptive ? std::clamp(numberOfCycles / std::max(10000uz, numberOfBlocks),
                                                    targetRelativeBETAreaError ? 2uz : 1uz, 100uz)
                                       : 1uz;
  const std::size_t snapshotCount = numberOfBlocks * batches;
  bool productionEnded = false;

  // Accumulate stage wall time before each checkpoint so that a mid-stage or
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

  WalkerEwaldWorkspace::FrameworkPool frameworks;
  WalkerWorkers workers(workerCount());
  workers.run(numberOfWalkers, [&](std::size_t id, WalkerEwaldWorkspace& scratch)
  {
    auto& system = systems[id];
    WalkerEwaldWorkspace::Scope scope(scratch, system);
    if (stage == SimulationStage::PreInitialization || stage == SimulationStage::Initialization)
      system.precomputeTotalRigidEnergy();
    if (numberOfWalkers > 1) frameworks.share(system.fixedFrameworkStoredEik);
    system.runningEnergies = system.computeTotalEnergies();
  });

  // Preserve the per-walker block schedule across worker changes and restarts.
  std::vector<BlockErrorEstimation> estimates(numberOfWalkers,
      BlockErrorEstimation(numberOfBlocks, std::max(1uz, numberOfProductionCycles)));
  // The block that is open when the stage starts or resumes: that of the last cycle that was sampled, or of the
  // first cycle. A snapshot closes it when a cycle enters another block. It is not the number of snapshots: with
  // fewer production cycles than blocks the leading block boundaries coincide at cycle zero, so that the first
  // cycle is not in block 0, and a snapshot of nothing was put in front of it (a block without counts, and a
  // jackknife replicate equal to the full estimate).
  BlockErrorEstimation openBlock(numberOfBlocks, std::max(1uz, numberOfProductionCycles));
  openBlock.setCurrentSample(startCycle ? startCycle - 1uz : 0uz);
  std::vector<std::size_t> currentBlocks(blockCollectionMatrices.size(), openBlock.currentBin);
  auto advance = [&](std::size_t walkerId, std::size_t begin, std::size_t end)
  {
    auto& system = systems[walkerId];
    auto& estimation = estimates[walkerId];
    auto& currentBlock = currentBlocks[walkerId];
    for (std::size_t cycle = begin; cycle < end; ++cycle)
    {
      if (adaptive)
      {
        estimation.currentBin = (cycle * snapshotCount / numberOfCycles) % numberOfBlocks;
      }
      else if (stage == SimulationStage::Production)
      {
        estimation.setCurrentSample(cycle);

        // cumulative production-only collection-matrix snapshot at every block boundary
        // (the per-block increments give the error bars of the analysis)
        if (estimation.currentBin != currentBlock)
        {
          blockCollectionMatrices[walkerId].push_back(productionCollectionMatrix(walkerId));
          currentBlock = estimation.currentBin;
        }
      }

      performWalkerCycle(walkerId, stage, estimation.currentBin, cycle + 1uz);

      // time-evolution properties (number of molecules, volume): sampled over all stages,
      // indexed by the absolute cycle number; the writers gate on their own 'writeEvery'
      const std::size_t absoluteCycle = stageCycleOffset + cycle;
      system.samplePropertiesEvolution(absoluteCycle);
      if (system.propertyNumberOfMoleculesEvolution.has_value())
      {
        system.propertyNumberOfMoleculesEvolution->writeOutput(walkerId, absoluteCycle);
      }
      if (system.propertyVolumeEvolution.has_value())
      {
        system.propertyVolumeEvolution->writeOutput(walkerId, absoluteCycle);
      }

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
        system.sampleProperties(walkerId, estimation.currentBin, cycle, false, freshPressure.has_value());
        // the force-based RDF needs the full gradients, which the moves leave out: sampled as in MonteCarlo
        if (system.forceBasedRDFSampleDue(cycle))
          system.sampleForceBasedRDFWithFullGradients(cycle, estimation.currentBin);

        // analysis-property files (RDFs, density grid, histograms, molecule properties);
        // the writers gate on their own 'writeEvery'
        writeWalkerAnalysisOutputs(system, walkerId, cycle);

        // energy/pressure averages for the per-walker final report
        if (cycle % 10uz == 0uz || cycle % printEvery == 0uz)
        {
          const std::pair<EnergyStatus, double3x3> molecularPressure = *freshPressure;

          system.mc_moves_cputime.energyPressureComputation += freshPressureTime;
          system.averageEnergies.addSample(estimation.currentBin, molecularPressure.first, system.weight());
        }
      }

      // the step sizes are tuned while the system equilibrates only: an adaptive kernel during production
      // makes the chain depend on its history and breaks detailed balance
      if (stage != SimulationStage::Production && (cycle + 1uz) % optimizeMCMovesEvery == 0uz)
      {
        system.optimizeMCMoves();
      }

      // Wang-Landau biasing-factor adjustment (all state is owned by this walker)
      if (stage == SimulationStage::Equilibration && (cycle + 1uz) % wlInterval == 0uz)
      {
        for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
        {
          if (system.tmmc.lambdaChain() && componentId == system.tmmcComponent()) continue;
          system.components[componentId].lambdaGC.WangLandauIteration(
              PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
        }
        system.pairSwapLambdaWangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
        system.reactionLambdaWangLandauIteration(
            PropertyLambdaProbabilityHistogram::WangLandauPhase::AdjustBiasingFactors);
      }

      if (cycle % printEvery == 0uz)
      {
        // each thread writes exclusively to its own walker stream: no locking needed
        system.loadings = LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent,
                                      system.simulationBox);

        std::ostream walkerStream(walkerStreams[walkerId].rdbuf());
        switch (stage)
        {
          case SimulationStage::PreInitialization:
            std::print(walkerStream, "{}", system.writePreInitializationStatusReport(cycle, numberOfCycles));
            break;
          case SimulationStage::Initialization:
            std::print(walkerStream, "{}", system.writeInitializationStatusReport(cycle, numberOfCycles));
            break;
          case SimulationStage::Equilibration:
            std::print(walkerStream, "{}", system.writeEquilibrationStatusReportMC(cycle, numberOfCycles));
            break;
          case SimulationStage::Production:
          {
            std::string status_line = std::format("Current cycle: {} out of {}\n", cycle, numberOfCycles);
            std::print(
                walkerStream, "{}",
                system.writeProductionStatusReportMC(status_line, std::make_pair(cycle, numberOfCycles)));
            break;
          }
          default:
            break;
        }
        std::flush(walkerStream);
      }

      if (adaptive &&
          (cycle + 1uz) * snapshotCount / numberOfCycles != cycle * snapshotCount / numberOfCycles)
        blockCollectionMatrices[walkerId].push_back(productionCollectionMatrix(walkerId));
    }
  };

  std::vector<std::size_t> ready;
  ready.reserve(numberOfWalkers);
  for (std::size_t begin = startCycle; begin < numberOfCycles;)
  {
    // All trajectories stop at the same exchange, reallocation and checkpoint
    // boundaries regardless of the order in which the queue is drained.
    auto boundary = [&](std::size_t n)
    {
      return n == numberOfCycles || n % GracefulShutdown::checkEvery == 0uz ||
             (writeBinaryRestartEvery && n % writeBinaryRestartEvery == 0uz) ||
             (automatic && n % syncEvery == 0uz) || gridCheckDue(n) || ceilingCheckDue(n) ||
             (exchangeEvery && n % exchangeEvery == 0uz) ||
             (adaptive && n * snapshotCount / numberOfCycles != (n - 1uz) * snapshotCount / numberOfCycles);
    };
    auto completedCycles = begin + 1uz;
    while (!boundary(completedCycles)) ++completedCycles;
    ready.clear();
    for (std::size_t id = 0; id < numberOfWalkers; ++id)
      if ((!adaptive || activeWalkers[id]) && !(automatic && parkedWalker(*this, id))) ready.push_back(id);
    // Every walker takes the same number of steps. For the full guest field
    // start the largest field projections first to shorten the final wait.
    if (workerCount() > 1 && ready.size() > workerCount() && systems.front().forceField.useEwaldGuestPolarization)
      std::ranges::sort(ready, [&](std::size_t a, std::size_t b)
      {
        const auto na = systems[a].spanOfMoleculeAtoms().size(), nb = systems[b].spanOfMoleculeAtoms().size();
        return na == nb ? a < b : na > nb;
      });
    if (stage == SimulationStage::Equilibration) prepareLocalExploration(*this);
    const auto helperCount = helpers.size() + equilibrationHelpers.size();
    workers.run(ready.size() + helperCount, [&](std::size_t index, WalkerEwaldWorkspace& scratch)
    {
      if (index < ready.size())
      {
        const auto id = ready[index];
        WalkerEwaldWorkspace::Scope scope(scratch, systems[id]);
        advance(id, begin, completedCycles);
        return;
      }

      const auto slot = index - ready.size();
      const bool production = slot < helpers.size();
      auto& helper = production ? helpers[slot] : equilibrationHelpers[slot - helpers.size()];
      WalkerEwaldWorkspace::Scope scope(scratch, helper.system);
      for (auto cycle = begin; cycle < completedCycles; ++cycle)
      {
        if (production)
          performHelperCycle(helper, (cycle * snapshotCount / numberOfCycles) % numberOfBlocks);
        else
          performEquilibrationHelperCycle(helper);
      }
    });
    for (auto cycle = begin; cycle < completedCycles; ++cycle)
      if (cycle % printEvery == 0uz)
      {
        std::print(stream, "Parallel-TMMC cycle {} of {} ({} active walkers, {} helpers)\n", cycle, numberOfCycles,
                   ready.size(), helperCount);
        std::flush(stream);
      }
    const auto snapshots = completedCycles * snapshotCount / numberOfCycles;
    if (!helpers.empty() && snapshots != (completedCycles - 1uz) * snapshotCount / numberOfCycles)
      collectHelpers((snapshots - 1uz) % numberOfBlocks);
    collectEquilibrationHelpers();
    // A helper runs in the place of a parked walker, on a window whose test is still open. Both can end at any
    // barrier (a neighbour whose test timed out takes a donation again, and its donor is no longer parked; the
    // test of the target passes), while the helpers are assigned at the barriers of the bias only: until the next
    // of those the walker and the helper in its place both ran, more trajectories than there are workers, and a
    // helper went on sampling a window that had passed. Such helpers stop here, as 'scheduleEquilibrationHelpers'
    // stops them.
    if (!equilibrationHelpers.empty())
    {
      auto& helperLog = outputJson["output"]["tmmc"]["equilibrationHelpers"];
      std::erase_if(equilibrationHelpers,
                    [&](const auto& helper)
                    {
                      if (parkedWalker(*this, helper.slot) && !windowTravelTests[helper.target].passed) return false;
                      helperLog.push_back({{"event", "stop"},
                                           {"cycle", completedCycles},
                                           {"slot", helper.slot},
                                           {"target", helper.target}});
                      return true;
                    });
    }
    if (gridCheckDue(completedCycles)) refineLambdaGrid(completedCycles);
    if (ceilingCheckDue(completedCycles)) refineCeiling(completedCycles);
    if (automatic && (completedCycles % syncEvery == 0uz || completedCycles == numberOfCycles))
    {
      // The pooled safety checks start a new series after release.
      if (sharedBias && adaptiveCeiling && !ceilingFinalized &&
          completedCycles >= ceilingPairDeadline(*this))
      {
        ceilingFinalized = true;
        lastCeilingProbability = -1.0;
        previousCeilingProposal = 0uz;
        outputJson["output"]["tmmc"]["ceilingPairReleaseCycle"] = completedCycles;
      }
      if (sharedBias && completedCycles < numberOfCycles) updateSharedBias(completedCycles);
      if (automaticWindows && completedCycles < numberOfCycles) refineWindows(completedCycles);
      if (equilibrationHasConverged() && !(completedCycles < numberOfCycles && uncheckedCeiling(*this)))
      {
        numberOfEquilibrationCycles = completedCycles;
        equilibrationEnded = true;
        // Production does not use them. An equilibration that only reaches its limit can continue from its checkpoint,
        // and keeps them.
        retainedLinks.clear();
      }
    }
    if (automatic && hybridTM && adaptiveWalkers)
    {
      if (equilibrationEnded || completedCycles == numberOfCycles)
      {
        for (const auto& helper : equilibrationHelpers)
          outputJson["output"]["tmmc"]["equilibrationHelpers"].push_back(
              {{"event", "stop"}, {"cycle", completedCycles}, {"slot", helper.slot}, {"target", helper.target}});
        equilibrationHelpers.clear();
        overlapStates.clear();
      }
      else if (completedCycles % syncEvery == 0uz || gridCheckDue(completedCycles) || ceilingCheckDue(completedCycles))
        scheduleEquilibrationHelpers(completedCycles);
    }
    if (adaptive && completedCycles * batches / numberOfCycles != (completedCycles - 1uz) * batches / numberOfCycles)
    {
      std::vector<double> priority(numberOfWalkers);
      productionConverged = checkProduction(completedCycles, priority);
      const bool noWindow = outputJson["output"]["tmmc"].contains("terminationReason");
      if (adaptiveWalkers && (hybridTM || !sharedBias) && !productionConverged && !productionRangeInsufficient && !noWindow &&
          completedCycles < numberOfCycles)
        scheduleHelpers(completedCycles, completedCycles * batches / numberOfCycles + 1uz < batches, priority);
      else if (!helpers.empty())
      {
        for (const auto& helper : helpers)
          outputJson["output"]["tmmc"]["helperAssignments"].push_back(helperStop(helper, completedCycles));
        helpers.clear();
      }
      if (productionConverged || productionRangeInsufficient || noWindow)
      {
        numberOfProductionCycles = completedCycles;
        productionEnded = true;
      }
    }
    if (exchangeEvery && !productionEnded && !equilibrationEnded && completedCycles < numberOfCycles)
      exchangeWindows(completedCycles);
    const bool stopRequested = GracefulShutdown::requested();
    // A shared-bias equilibration that reaches its limit ends the run. Leave a checkpoint from which it can be
    // extended, also without periodic ones.
    const bool unfinished = automatic && sharedBias && !equilibrationEnded && completedCycles == numberOfCycles;
    const bool binaryRestartDue =
        unfinished || (writeBinaryRestartEvery != 0uz &&
                       (completedCycles % writeBinaryRestartEvery == 0uz || completedCycles == numberOfCycles ||
                        productionEnded || equilibrationEnded));
    if (binaryRestartDue || stopRequested)
    {
      accumulateStageTime();
      for (auto& trace : fractionalTraces) trace.flush();
      writeBinaryRestartFile(completedCycles);
    }
    // all worker threads are parked on this barrier, so the checkpoint just written is a
    // consistent snapshot: safe to exit here on a shutdown signal
    if (stopRequested)
    {
      // std::exit skips stack unwinding: flush the text output streams explicitly
      std::flush(stream);
      for (std::ofstream& walkerStream : walkerStreams) std::flush(walkerStream);
      GracefulShutdown::exitAfterCheckpoint();
    }
    if (equilibrationEnded || productionEnded) break;
    begin = completedCycles;
  }
  for (auto& trace : fractionalTraces) trace.close();
  fractionalTraces.clear();
  if (stage == SimulationStage::Production && !adaptive)
    for (std::size_t id = 0; id < numberOfWalkers; ++id)
      blockCollectionMatrices[id].push_back(productionCollectionMatrix(id));

  absoluteCycleOffset += equilibrationEnded ? numberOfEquilibrationCycles
                         : productionEnded  ? numberOfProductionCycles
                                            : numberOfCycles;
  if (adaptive)
  {
    outputJson["output"]["tmmc"]["productionConverged"] = productionConverged;
    outputJson["output"]["tmmc"]["productionRangeInsufficient"] = productionRangeInsufficient;
    if (productionRangeInsufficient)
    {
      if (!returnToEquilibration())
        std::print(stream, "WARNING: production stopped at cycle {}. Frozen ceiling is too low. "
                           "Repeat equilibration with a larger maximum.\n", numberOfProductionCycles);
    }
    else if (outputJson["output"]["tmmc"].contains("terminationReason"))
      std::print(stream, "{}",
                 noBETAreaConclusion("TMMC", numberOfProductionCycles,
                                     outputJson["output"]["tmmc"]["productionChecks"][0]));
    else if (!productionConverged)
      std::print(stream,
                 "WARNING: automatic production reached {} cycles without convergence. Check coverage, overlap, "
                 "precision targets and the upper bound.\n",
                 numberOfCycles);
  }
  if (automatic) writeAutomaticEquilibration();

  accumulateStageTime();
}

void ParallelTMMC::output()
{
  std::size_t numberOfSteps = std::accumulate(stepsPerWalker.begin(), stepsPerWalker.end(), 0uz);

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

  // Bound final pressure and energy recomputations by the same thread limit.
  std::vector<RunningEnergy> recomputed(systems.size());
  WalkerWorkers(workerCount()).run(systems.size(), [&](std::size_t walkerId, WalkerEwaldWorkspace& scratch)
  {
    System& system = systems[walkerId];
    WalkerEwaldWorkspace::Scope scope(scratch, system);
    recomputed[walkerId] = system.computeTotalEnergies();

    std::pair<EnergyStatus, double3x3> molecularPressure = system.computeMolecularPressure();
    system.currentEnergyStatus = molecularPressure.first;
    system.currentExcessPressureTensor = molecularPressure.second / system.simulationBox.volume;
    system.loadings = LoadingData(system.components.size(), system.numberOfIntegerMoleculesPerComponent,
                                  system.simulationBox);

    // Refresh ln Pi for the final partial update interval, keeping the production bias.
    system.tmmc.recomputeLnPiAndBias(TransitionMatrix::BiasUpdate::Keep, false);
    system.tmmc.writeStatistics();

    // Keep the primary files suitable for independent walker comparisons.
    // Publish the additional rows separately so the pooled result is auditable.
    if (!helperHistograms.empty() && !helperHistograms[walkerId].empty())
    {
      auto extra = system.tmmc;
      extra.clearStatisticsKeepBias();
      extra.statisticsFileName = std::format("tmmc/helper_statistics_w{}.parallel_tmmc.txt", walkerId);
      extra.histogram = helperHistograms[walkerId];
      extra.numberOfSteps = std::accumulate(extra.histogram.begin(), extra.histogram.end(), 0uz);
      for (std::size_t i = 0; i < helperTargets.size(); ++i)
      {
        if (helperTargets[i] != walkerId) continue;
        for (const auto& rows : helperBlocks[i])
        {
          std::size_t offset = 0;
          for (auto* part :
               {&extra.cmatrix, &extra.directCBMC, &extra.lambdaAttempts, &extra.localCMatrix, &extra.localDirectCBMC})
            for (auto& row : *part) row += rows[offset++];
        }
      }
      extra.recomputeLnPiAndBias(TransitionMatrix::BiasUpdate::Keep, false);
      extra.writeStatistics();
    }
  });

  writeWalkerFinalReports(recomputed);
  auto& stats = outputJson["output"]["tmmc"];
  if (systems.front().tmmc.lambdaChain())
  {
    for (std::size_t t = 0; t < numberOfTemperatures; ++t)
    {
      const auto& system = systems[walkerIndex(t, 0uz)];
      const auto delta = system.components[system.tmmcComponent()].lambdaGC.delta;
      std::vector<double> grid(system.tmmc.lambdaBinCount());
      for (std::size_t k = 0; k < grid.size(); ++k) grid[k] = system.tmmc.coupling(k, delta);
      stats["lambdaGrids"][t] = {{"temperature", temperatures[t]}, {"grid", grid}};
    }
  }
  if (helperWarmupSteps || helperSteps)
    std::print(stream, "Additional TMMC trajectories: {} retained steps, {} discarded warm-up steps\n",
               helperSteps, helperWarmupSteps);
  for (std::size_t id = 0; id < systems.size(); ++id)
  {
    const auto& component = systems[id].components[systems[id].tmmcComponent()];
    constexpr auto move = Move::Types::FractionalIdentityExchange;
    if (fractionalIdentityExchangeFraction == 0.0 && component.mc_moves_probabilities.getProbability(move) == 0.0)
      continue;
    const auto& counts = std::get<MoveStatistics<double>>(component.mc_moves_statistics[move]);
    stats["fractionalIdentityExchange"][id] = {{"trials", static_cast<std::size_t>(counts.totalCounts)},
                                               {"accepted", static_cast<std::size_t>(counts.totalAccepted)}};
  }
  stats["helperSteps"] = helperSteps;
  stats["helperWarmupSteps"] = helperWarmupSteps;
  stats["transitionEstimator"] = systems.front().tmmc.lambdaAttempts.empty() ? "rowTotal" : "directional";
  stats["exchangeAttempts"] = exchangeAttempts;
  stats["equilibrationExchangeEvery"] = windowExchangeInterval(SimulationStage::Equilibration);
  stats["productionExchangeEvery"] = windowExchangeInterval(SimulationStage::Production);
  stats["equilibrationExchangeAttempts"] = equilibrationExchangeAttempts;
  stats["equilibrationExchangeAccepted"] = equilibrationExchangeAccepted;
  stats["exchangeAccepted"] = exchangeAccepted;
  for (std::size_t id = 0; id < productionTravel.size(); ++id)
  {
    const auto travel = windowTravelInProduction(id);
    stats["productionTravel"][id] = {{"crossings", productionTravel[id].crossings},
                                     {"helperCrossings", travel.helperCrossings},
                                     {"helpersThatCrossed", travel.helperWalkers},
                                     {"cycles", stepsPerWalker[id] / numberOfStepsPerCycle},
                                     {"window", {systems[id].tmmc.minMacrostate, systems[id].tmmc.maxMacrostate}}};
  }

  std::print(stream, "Energy drift per walker\n");
  std::print(stream, "========================================================================================================================\n\n");
  for (std::size_t walkerId = 0; walkerId < systems.size(); ++walkerId)
  {
    const RunningEnergy drift = systems[walkerId].runningEnergies - recomputed[walkerId];
    std::print(stream, "    walker {:4d} (temperature {:10.4f} [K], window [{}, {}]): drift {: .6e} [K]\n", walkerId,
               systems[walkerId].temperature, systems[walkerId].tmmc.minMacrostate,
               systems[walkerId].tmmc.maxMacrostate, Units::EnergyToKelvin * drift.potentialEnergy());
  }
  std::print(stream, "\n\n");

  std::print(stream, "Production run counting of the MC moves summed over walkers and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", countTotal.writeMCMoveStatistics(numberOfSteps));
  std::print(stream, "\n\n");

  // macrostate coverage per walker: every state of the window must be visited for the stitched
  // ln Pi(N) to be reliable; the min/max visit counts diagnose the flatness of the biased walk
  std::print(stream, "Macrostate coverage per walker (production)\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "    walker    temperature [K]    window            visited    min visits    max visits\n");
  std::print(stream, "    ------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t walkerId = 0; walkerId < systems.size(); ++walkerId)
  {
    const System& system = systems[walkerId];

    // production-only visits: the cumulative histogram minus its production-start snapshot
    std::vector<std::size_t> histogram = system.tmmc.histogram;
    if (walkerId < productionStartHistograms.size() &&
        productionStartHistograms[walkerId].size() == histogram.size())
    {
      for (std::size_t index = 0; index < histogram.size(); ++index)
      {
        histogram[index] -= productionStartHistograms[walkerId][index];
      }
    }
    const std::size_t visited =
        static_cast<std::size_t>(std::ranges::count_if(histogram, [](std::size_t count) { return count > 0uz; }));
    const std::size_t minVisits = histogram.empty() ? 0uz : *std::ranges::min_element(histogram);
    const std::size_t maxVisits = histogram.empty() ? 0uz : *std::ranges::max_element(histogram);
    std::print(stream, "    {:6d}    {:15.4f}    [{:5d}, {:5d}]    {:4d}/{:<4d}   {:10d}    {:10d}\n", walkerId,
               system.temperature, system.tmmc.minMacrostate, system.tmmc.maxMacrostate, visited, histogram.size(),
               minVisits, maxVisits);

    outputJson["output"]["tmmc"]["coverage"][walkerId] = {
        {"temperature", system.temperature},
        {"window", std::vector<std::size_t>{system.tmmc.minMacrostate, system.tmmc.maxMacrostate}},
        {"missingLinks",
         missingLinks(localFugacity ? system.tmmc.localCMatrix : system.tmmc.cmatrix, system.tmmc.lambdaAttempts,
                      system.tmmc.minMacrostate, system.tmmc.lambdaBinCount())},
        {"visited", visited},
        {"states", histogram.size()},
        {"minVisits", minVisits},
        {"maxVisits", maxVisits}};
  }
  std::print(stream, "\n\n");

  // the transition-matrix analysis: combines the collection matrices of the windows per
  // temperature and writes ln Pi(N), the reweighted isotherms and the vapor-liquid coexistence
  performTransitionMatrixAnalysis();

  std::print(stream, "Production run CPU timings of the MC moves summed over walkers and components\n");
  std::print(stream, "========================================================================================================================\n\n");
  std::print(stream, "{}", total.writeMCMoveCPUTimeStatistics(totalProductionSimulationTime));
  std::print(stream, "Pre-initialization simulation time: {:14f} [s]\n", totalPreInitializationSimulationTime.count());
  std::print(stream, "Initalization simulation time:  {:14f} [s]\n", totalInitializationSimulationTime.count());
  std::print(stream, "Equilibration simulation time:  {:14f} [s]\n", totalEquilibrationSimulationTime.count());
  std::print(stream, "Production simulation time:     {:14f} [s]\n", totalProductionSimulationTime.count());
  std::print(stream, "Analysis time:                  {:14f} [s]\n", totalAnalysisTime.count());
  std::print(stream, "Total simulation time:          {:14f} [s]\n", (totalSimulationTime + totalAnalysisTime).count());
  std::print(stream, "\n\n");
  std::flush(stream);

  outputJson["output"]["numberOfSteps"] = numberOfSteps + helperSteps;
  outputJson["output"]["cpuTimings"]["preInitialization"] = totalPreInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["initialization"] = totalInitializationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["equilibration"] = totalEquilibrationSimulationTime.count();
  outputJson["output"]["cpuTimings"]["production"] = totalProductionSimulationTime.count();
  outputJson["output"]["cpuTimings"]["analysis"] = totalAnalysisTime.count();
  outputJson["output"]["cpuTimings"]["total"] = (totalSimulationTime + totalAnalysisTime).count();

  std::ofstream json(outputJsonFileName);
  json << outputJson.dump(4);
}

// Compare neighboring walkers at the same temperature before pooling their production rows.
// The absolute tolerance is a diagnostic on the same log scale as the block-error warning.
// Near full loading the molecules hardly rearrange, and two correct windows often differ by more than that, without any
// effect on the isotherm. This table only lists the differences. It returns the largest one for every increment, and
// the report on the support of ln Pi warns about those that can change the loading.
static std::vector<double> reportWindowOverlap(ParallelTMMC& driver, std::size_t temperatureIndex,
                                               std::span<const double> shifts, std::span<const double> directShifts,
                                               double logZeroThreshold)
{
  std::vector<double> differences(driver.maxMacrostate - driver.minMacrostate, 0.0);
  if (driver.walkersPerTemperature() < 2uz) return differences;
  const double temperature = driver.temperatures[temperatureIndex];
  std::print(driver.stream, "Window overlap at {} K: independent increments ln Pi(N+1) - ln Pi(N), tolerance {}\n",
             temperature, poorlyConvergedIncrementError);
  auto increments = [&](std::size_t window)
  {
    const std::size_t walker = driver.walkerIndex(temperatureIndex, window);
    const TransitionMatrix& matrix = driver.systems[walker].tmmc;
    const auto rows = driver.productionCollectionMatrix(walker);
    return productionIncrements(driver, temperatureIndex, matrix, std::span(rows).first(matrix.cmatrix.size()), shifts,
                                directShifts);
  };

  std::size_t allCompared = 0uz;
  std::size_t allDisagreements = 0uz;
  std::vector<double> left = increments(0uz);
  for (std::size_t w = 1; w < driver.walkersPerTemperature(); ++w)
  {
    std::vector<double> right = increments(w);
    const TransitionMatrix& a = driver.systems[driver.walkerIndex(temperatureIndex, w - 1uz)].tmmc;
    const TransitionMatrix& b = driver.systems[driver.walkerIndex(temperatureIndex, w)].tmmc;
    const std::size_t first = std::max(a.minMacrostate, b.minMacrostate);
    // (two windows above the loading where the results end have nothing to compare, see updateProductionEnd)
    const auto top = driver.productionTop(temperatureIndex);
    if (first >= top)
    {
      left = std::move(right);
      continue;
    }
    const std::size_t last = std::min({a.maxMacrostate, b.maxMacrostate, top});
    const std::size_t shared = last > first ? last - first : 0uz;
    std::size_t compared = 0uz;
    std::size_t disagreements = 0uz;
    double largest = 0.0;
    std::size_t worst = first;
    nlohmann::json links = nlohmann::json::array();
    for (std::size_t n = first; n < last; ++n)
    {
      const double x = left[n - a.minMacrostate];
      const double y = right[n - b.minMacrostate];
      nlohmann::json link = {{"N", n}, {"left", nullptr}, {"right", nullptr}};
      if (x > logZeroThreshold) link["left"] = x;
      if (y > logZeroThreshold) link["right"] = y;
      links.push_back(std::move(link));
      if (x <= logZeroThreshold || y <= logZeroThreshold) continue;
      ++compared;
      const double difference = std::abs(x - y);
      if (difference > poorlyConvergedIncrementError) ++disagreements;
      auto& known = differences[n - driver.minMacrostate];
      known = std::max(known, difference);
      if (difference > largest || compared == 1uz)
      {
        largest = difference;
        worst = n;
      }
    }

    std::print(driver.stream, "    windows {} and {}: {}/{} shared increments measured in both, {} above tolerance",
               w - 1uz, w, compared, shared, disagreements);
    if (compared > 0uz)
    {
      std::print(driver.stream, ", largest difference {:.4g} at N = {} ({:.4g} vs {:.4g})", largest, worst,
                 left[worst - a.minMacrostate], right[worst - b.minMacrostate]);
    }
    std::print(driver.stream, "\n");
    allCompared += compared;
    allDisagreements += disagreements;
    if (compared == 0uz || compared < shared)
      std::print(driver.stream, "    WARNING: incomplete window overlap. Only jointly measured increments can be compared.\n");

    driver.outputJson["output"]["tmmc"]["windowOverlap"].push_back(
        {{"temperature", temperature}, {"leftWindow", w - 1uz}, {"rightWindow", w},
         {"tolerance", poorlyConvergedIncrementError}, {"shared", shared}, {"compared", compared},
         {"disagreements", disagreements}, {"increments", std::move(links)}});
    left = std::move(right);
  }
  if (allDisagreements > 0uz)
    std::print(driver.stream,
               "    {} of {} shared increments differ by more than {}. The support of ln Pi below tells whether this\n"
               "    can change the loading.\n",
               allDisagreements, allCompared, poorlyConvergedIncrementError);
  std::print(driver.stream, "\n");
  return differences;
}

namespace
{
// Keep the two estimates paired through every leave-one-block-out calculation.
// The uncertainty of their difference includes their covariance.
struct PairedEstimate
{
  std::vector<double> global;
  std::vector<std::vector<double>> globalJackknife;

  template <typename Measure>
  nlohmann::json compare(const std::vector<double>& local, const std::vector<std::vector<double>>& samples,
                         Measure measure) const
  {
    nlohmann::json result = {{"global", nullptr}, {"local", nullptr}, {"difference", nullptr},
                             {"globalError", nullptr}, {"localError", nullptr}, {"differenceError", nullptr}};
    const auto a = measure(global);
    const auto b = measure(local);
    if (a) result["global"] = *a;
    if (b) result["local"] = *b;
    if (a && b) result["difference"] = *b - *a;
    const auto blocks = samples.size();
    if (blocks < 3uz) return result;
    std::vector<double> x, y, difference;
    for (std::size_t i = 0; i < blocks; ++i)
    {
      const auto u = measure(globalJackknife[i]);
      const auto v = measure(samples[i]);
      if (u) x.push_back(*u);
      if (v) y.push_back(*v);
      if (u && v) difference.push_back(*v - *u);
    }
    if (a && x.size() == blocks) result["globalError"] = jackknifeErrorEstimate(x, *a, blocks);
    if (b && y.size() == blocks) result["localError"] = jackknifeErrorEstimate(y, *b, blocks);
    if (a && b && difference.size() == blocks)
      result["differenceError"] = jackknifeErrorEstimate(difference, *b - *a, blocks);
    return result;
  }
};

}  // namespace

void ParallelTMMC::performTransitionMatrixAnalysis()
{
  reweightedIsotherms.clear();
  outputJson["output"]["tmmc"]["productionEstimator"] = localFugacity ? "local" : "global";
  outputJson["output"]["tmmc"]["windowOverlap"] = nlohmann::json::array();
  outputJson["output"]["tmmc"]["pathways"] = nlohmann::json::array();

  std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();

  std::print(stream, "Transition-matrix analysis\n");
  std::print(stream, "========================================================================================================================\n\n");

  // (of the temperature at hand: its results can end below the range, see updateProductionEnd)
  std::size_t numberOfMacrostates = maxMacrostate - minMacrostate + 1uz;
  const std::size_t nLambda = std::max(1uz, systems.front().tmmc.lambdaBinCount());

  // the code base is compiled with -ffast-math, so infinities must not occur: unsampled states
  // carry this finite 'log of zero' sentinel instead and drop out of the sums
  constexpr double logZero = -1e300;
  constexpr double logZeroThreshold = -1e299;

  // ln Pi over the macrostate grid comes from tmmcReconstructLogPi: the detailed-balance recursion
  // ln Pi(i+1) = ln Pi(i) + ln P(i -> i+1) - ln P(i+1 -> i) along the 1D chain (for (N, λ) the
  // flattened nearest-neighbour walk, of which WHAM samples the λ = 0 slice: Π_GC(N) ∝ Π_EE(N, k = 0)).
  // No other estimator enters. States the chain cannot reach stay at the 'log of zero' sentinel.

  auto logSumExpRange = [&](const std::vector<double>& values, std::size_t begin, std::size_t end) -> double
  {
    double largest = logZero;
    for (std::size_t n = begin; n < end; ++n)
    {
      if (values[n] > logZeroThreshold) largest = std::max(largest, values[n]);
    }
    if (largest <= logZeroThreshold) return logZero;
    double sum = 0.0;
    for (std::size_t n = begin; n < end; ++n)
    {
      if (values[n] > logZeroThreshold) sum += std::exp(values[n] - largest);
    }
    return largest + std::log(sum);
  };

  // ln Pi(N; f) = ln Pi(N; f_ref) + N ln(f / f_ref) (exact); N is the global molecule count
  auto reweightedDistribution = [&](const std::vector<double>& logPi, double deltaLogFugacity) -> std::vector<double>
  {
    std::vector<double> logProbability(numberOfMacrostates, logZero);
    for (std::size_t index = 0; index < numberOfMacrostates; ++index)
    {
      if (logPi[index] <= logZeroThreshold) continue;
      logProbability[index] = logPi[index] + static_cast<double>(minMacrostate + index) * deltaLogFugacity;
    }
    return logProbability;
  };

  // conditional average of N over the macrostate subrange [begin, end)
  auto conditionalAverageMolecules = [&](const std::vector<double>& logProbability, std::size_t begin,
                                         std::size_t end) -> double
  {
    const double logPartition = logSumExpRange(logProbability, begin, end);
    if (logPartition <= logZeroThreshold) return 0.0;
    double average = 0.0;
    for (std::size_t index = begin; index < end; ++index)
    {
      if (logProbability[index] <= logZeroThreshold) continue;
      average += static_cast<double>(minMacrostate + index) * std::exp(logProbability[index] - logPartition);
    }
    return average;
  };

  auto averageMolecules = [&](const std::vector<double>& logProbability) -> double
  { return conditionalAverageMolecules(logProbability, 0uz, numberOfMacrostates); };

  // The phase cut at the deepest valley of ln P(N), or nothing when the distribution is one phase; see
  // findMacrostatePhaseSplit for what an unsampled N counts as.
  constexpr double bimodalDepthThreshold = 0.2;
  auto findPhaseSplit = [&](const std::vector<double>& logProbability)
  { return findMacrostatePhaseSplit(logProbability, logZeroThreshold, bimodalDepthThreshold); };

  // unit conversions shared by all walkers (identical framework/box)
  const System& front = systems.front();
  const Component& frontComponent = front.components[front.tmmcComponent()];
  const double volume = front.simulationBox.volume;
  double toMoleculesPerUnitCell = 1.0;
  double toMolePerKg = 0.0;
  double toMgPerG = 0.0;
  if (front.framework.has_value())
  {
    const int3 numberOfUnitCells = front.framework->numberOfUnitCells;
    toMoleculesPerUnitCell = 1.0 / static_cast<double>(numberOfUnitCells.x * numberOfUnitCells.y * numberOfUnitCells.z);
    // (a framework without mass has no loading per kg, see System::frameworkMass)
    if (const std::optional<double> frameworkMass = front.frameworkMass(); frameworkMass.has_value())
    {
      toMolePerKg = 1000.0 / frameworkMass.value();
      toMgPerG = 1000.0 * frontComponent.totalMass / frameworkMass.value();
    }
  }

  const double logPressureMinimum = std::log(reweightingPressureRange.first);
  const double logPressureMaximum = std::log(reweightingPressureRange.second);

  struct CoexistencePoint
  {
    double logBetaFugacity;
    double fugacityPa;
    std::optional<double> saturationPressurePa;  // nothing: the macrostates do not reach a state of known pressure
    bool saturationPressureFromEmptyBox;  // exact normalization (false: ideal-gas reference)
    double vaporDensity;                  // [kg/m^3]
    double liquidDensity;                 // [kg/m^3]
    double vaporMolecules;
    double liquidMolecules;
    double valleyDepth;
    std::size_t cut;
    std::vector<double> logProbability;
  };

  std::ofstream coexistence;
  // (a bulk box of the counted component alone: see 'System::isBulkFluidOfComponent'. Every box without a framework
  // was taken, one with ions or a solvent of a fixed number, or in an external field, among them.)
  const bool doVLE = front.isBulkFluidOfComponent(front.tmmcComponent());
  if (!front.framework.has_value() && !doVLE)
  {
    std::print(stream, "Vapor-liquid equilibrium skipped: the box holds molecules of another component or lies in "
                       "an external field (no bulk fluid of '{}' alone)\n\n",
               frontComponent.name);
  }
  if (doVLE)
  {
    coexistence.open("output/vle_coexistence.parallel_tmmc.txt", std::ios::trunc);
    std::print(coexistence, "# Parallel TMMC: vapor-liquid coexistence of {} (equal-weight criterion)\n",
               frontComponent.name);
    std::print(coexistence, "# box volume {:.4f} [A^3]; jackknife errors over the blocks of production\n",
               volume);
    std::print(coexistence,
               "# an error is 'nan' without three leave-one-block-out solutions: those need every macrostate\n"
               "# in every replicate and, for the saturation pressure, the normalization of column 13\n");
    std::print(coexistence,
               "# the saturation pressure follows from beta p V = ln Xi, normalized by the empty-box\n"
               "# state when sampled (column 13 = 0), otherwise approximately by an ideal-gas reference\n"
               "# at the dilute end of the scanned pressure range (column 13 = 1)\n");
    std::print(coexistence, "# column 1: temperature [K]\n");
    std::print(coexistence, "# column 2, 3: coexistence fugacity, error [Pa]\n");
    std::print(coexistence, "# column 4, 5: saturation pressure, error [Pa]\n");
    std::print(coexistence, "# column 6, 7: vapor density, error [kg/m^3]\n");
    std::print(coexistence, "# column 8, 9: liquid density, error [kg/m^3]\n");
    std::print(coexistence, "# column 10, 11: vapor, liquid peak [molecules]\n");
    std::print(coexistence, "# column 12: ln P(N) valley depth [-] (vanishes towards the critical point)\n");
    std::print(coexistence,
               "# column 13: saturation-pressure normalization (0 exact, 1 ideal-gas reference, 2 none: the\n"
               "#            macrostates reach neither the empty box nor the dilute vapor, 'nan' in column 4, 5)\n\n");
  }

  bool anyApproximateNormalization = false;
  bool anyUnavailableSaturationPressure = false;
  bool anyUnavailableCoexistenceError = false;

  if (computeBET)
  {
    outputJson["output"]["tmmc"]["bet"] = nlohmann::json::array();
  }

  for (std::size_t temperatureIndex = 0; temperatureIndex < numberOfTemperatures; ++temperatureIndex)
  {
    const double temperature = temperatures[temperatureIndex];
    const double beta = 1.0 / (Units::KB * temperature);
    const std::size_t top = productionTop(temperatureIndex);
    numberOfMacrostates = top - minMacrostate + 1uz;

    // the reference fugacity of this temperature (all windows share it)
    const System& windowFront = systems[walkerIndex(temperatureIndex, 0uz)];
    const Component& component = windowFront.components[windowFront.tmmcComponent()];
    const double referenceFugacity =
        component.molFraction * component.fugacityCoefficient.value_or(1.0) * windowFront.pressure;
    const double referenceLogFugacity = std::log(referenceFugacity);

    auto logBetaFugacityToDelta = [&](double fugacityInternal) -> double
    { return std::log(fugacityInternal) - referenceLogFugacity; };

    auto fugacityOfPressure = [&](double pressurePa)
    { return tmmcFugacity(windowFront, numberOfTemperatures, pressurePa, vaporRoot); };

    const auto [shifts, directShifts] = productionLogRatios(*this, temperatureIndex);
    const auto overlapDifferences =
        reportWindowOverlap(*this, temperatureIndex, shifts, directShifts, logZeroThreshold);

    std::size_t availableBlocks = numberOfBlocks;
    for (std::size_t windowIndex = 0; windowIndex < walkersPerTemperature(); ++windowIndex)
    {
      availableBlocks =
          std::min(availableBlocks, blockCollectionMatrices[walkerIndex(temperatureIndex, windowIndex)].size());
    }

    const bool compareChain = localFugacity && nLambda > 1uz;
    std::vector<double> chain;
    std::vector<std::vector<double>> jackknifeChain;
    std::vector<double> fullWeights;
    // (the increments of the full estimate, of every block and of every leave-one-out replicate
    // are taken as they are before the integration; see below)
    std::vector<double> increments;
    const auto logPi = pooledLogPi(temperatureIndex, std::nullopt, false, true, nullptr, shifts,
                                   compareChain ? &chain : nullptr, directShifts, &fullWeights, nullptr, &increments);
    std::vector<std::vector<double>> jackknifeLogPi;
    std::vector<std::vector<double>> blockIncrements(availableBlocks);
    std::vector<std::vector<double>> jackknifeIncrements(availableBlocks);
    for (std::size_t block = 0; block < availableBlocks; ++block)
    {
      (void)pooledLogPi(temperatureIndex, block, false, false, nullptr, shifts, nullptr, directShifts, nullptr, nullptr,
                        &blockIncrements[block]);
      jackknifeLogPi.push_back(pooledLogPi(temperatureIndex, block, true, false, nullptr, shifts,
                                           compareChain ? &jackknifeChain.emplace_back() : nullptr, directShifts,
                                           &fullWeights, nullptr, &jackknifeIncrements[block]));
    }

    // How well the collection matrix supports every increment ln Pi(N+1) - ln Pi(N): the number of blocks that
    // have it and its jackknife error. Nothing stands in for an increment the matrix does not have or has badly, so
    // both are reported. (The error comes from the scatter between blocks: it does not see an error they share.)
    // 'hasIncrement' is for the integrated ln Pi: whether both ends of an increment are in its connected run.
    auto hasIncrement = [&](const std::vector<double>& values, std::size_t index) -> bool
    {
      return index + 1uz < values.size() && values[index] > logZeroThreshold && values[index + 1uz] > logZeroThreshold;
    };
    // 'measured' is for the increments themselves. The blocks and the replicates were counted with
    // 'hasIncrement' on their integrated ln Pi, which holds only the longest connected run: a block
    // with a gap anywhere lost every increment on the short side of it, so that well-measured
    // increments were reported as measured in a few blocks only, and a replicate that had lost one
    // link dropped out of the error of all the increments beyond it.
    auto measured = [&](const std::vector<double>& values, std::size_t index) -> bool
    { return index < values.size() && values[index] > logZeroThreshold; };
    std::vector<std::size_t> incrementBlocks(numberOfMacrostates, 0uz);
    std::vector<double> incrementError(numberOfMacrostates, 0.0);
    for (std::size_t index = 0; index + 1uz < numberOfMacrostates; ++index)
    {
      incrementBlocks[index] = static_cast<std::size_t>(std::ranges::count_if(
          blockIncrements, [&](const std::vector<double>& values) { return measured(values, index); }));
      std::vector<double> leaveOneOutValues;
      for (const std::vector<double>& values : jackknifeIncrements)
      {
        if (measured(values, index)) leaveOneOutValues.push_back(values[index]);
      }
      if (measured(increments, index))
      {
        incrementError[index] = jackknifeErrorEstimate(leaveOneOutValues, increments[index], availableBlocks);
      }
    }
    // The poorly converged increments that can change the loading, and where they do: the pressures at which they
    // can change it by more than the limit, or the one at which they change it most if they stay within the limit
    // (which they then pass only together with the uncertain increments without effect). The warning named the
    // molecule counts only. For CBMC of argon at 87 K it was given for 76 to 82 atoms in MRT and for 27 to 36 in MOR,
    // loadings that the isotherm passes near 2 Pa and 0.1 Pa with BET windows of 1723 to 5711 Pa and 456 to 861 Pa,
    // and for 395 atoms in ITT, passed near 37 kPa above a window of 3716 to 6837 Pa. Whether the BET window was
    // concerned had to be worked out from the isotherm.
    std::vector<std::size_t> poorIncrements;
    std::vector<TMMCPressureBand> poorBands;
    double poorLimit = 0.0, poorChange = 0.0;
    auto bandText = [](const TMMCPressureBand& band)
    {
      return band.high > band.low ? std::format("{:.4g} -- {:.4g} Pa", band.low, band.high)
                                  : std::format("{:.4g} Pa", band.low);
    };
    {
      // consecutive molecule counts as ranges: "3--7, 12"
      auto ranges = [&](const std::vector<std::size_t>& indices) -> std::string
      {
        std::string text;
        for (std::size_t i = 0; i < indices.size();)
        {
          std::size_t j = i;
          while (j + 1uz < indices.size() && indices[j + 1uz] == indices[j] + 1uz) ++j;
          if (!text.empty()) text += ", ";
          text += i == j ? std::format("{}", minMacrostate + indices[i])
                         : std::format("{}--{}", minMacrostate + indices[i], minMacrostate + indices[j]);
          i = j + 1uz;
        }
        return text;
      };
      std::vector<std::size_t> missing;
      std::vector<std::size_t> poor;
      // The largest error among the increments that ln Pi is made of. The search started at the first increment
      // whether ln Pi has it or not: its error is set wherever it is measured, also on a stretch that is not
      // connected to the reported one, and such an error was reported as the largest when it was.
      std::optional<std::size_t> worst;
      for (std::size_t index = 0; index + 1uz < numberOfMacrostates; ++index)
      {
        if (!hasIncrement(logPi, index))
        {
          missing.push_back(index);
          continue;
        }
        if (incrementBlocks[index] < availableBlocks || incrementError[index] > poorlyConvergedIncrementError ||
            overlapDifferences[index] > poorlyConvergedIncrementError)
        {
          poor.push_back(index);
        }
        if (!worst.has_value() || incrementError[index] > incrementError[*worst]) worst = index;
      }
      std::print(stream, "Collection-matrix support of ln Pi at {} K\n", temperature);
      std::print(stream, "    increments ln Pi(N+1) - ln Pi(N):      {} of {} measured\n",
                 numberOfMacrostates - 1uz - missing.size(), numberOfMacrostates - 1uz);
      if (top < maxMacrostate)
      {
        // (see updateProductionEnd)
        const auto& end = outputJson["output"]["tmmc"]["productionEnd"][temperatureIndex];
        std::print(stream,
                   "    last loading of the results:           N = {} of a range up to N = {}. The step to N = {} was\n"
                   "             tried {:.0f} times with summed acceptances of {:.3g}: the loadings above change the\n"
                   "             loading by less than {:.2g}%.\n",
                   top, maxMacrostate, top + 1uz, end.value("trials", 0.0), end.value("up", 0.0),
                   100.0 * end.value("missingLoading", 1.0));
      }
      if (worst.has_value())
      {
        std::print(stream, "    largest error of an increment:         {:.3f} (out of N = {})\n",
                   incrementError[*worst], minMacrostate + *worst);
      }
      if (!missing.empty())
      {
        std::print(stream,
                   "    WARNING: no estimate of the increments out of N = {}: not connected to the sampled range by\n"
                   "             accepted transitions in both directions. These macrostates are missing from ln Pi and\n"
                   "             from the isotherms.\n",
                   ranges(missing));
      }
      // An increment that is not measured in every block can have a small error by chance.
      NegligibleIncrements negligible;
      if (!poor.empty() && missing.empty())
      {
        std::vector<double> deviations(numberOfMacrostates - 1uz, 0.0), deltas;
        for (const auto index : poor)
          deviations[index] =
              std::max({incrementError[index], overlapDifferences[index], poorlyConvergedIncrementError});
        for (std::size_t i = 0; i < reweightingNumberOfPressures; ++i)
          deltas.push_back(logBetaFugacityToDelta(
              fugacityOfPressure(gridPressure(reweightingPressureRange, reweightingNumberOfPressures, i))));
        poorLimit = std::min(negligibleLoadingChange, targetRelativeLoadingError.value_or(1.0));
        negligible = negligibleIncrements(logPi, minMacrostate, deltas, deviations, poorLimit);
        std::erase_if(poor, [&](std::size_t index)
                      { return std::ranges::binary_search(negligible.increments, minMacrostate + index); });
        // (a run without a pressure grid has no isotherm whose loadings the increments could change: they are listed
        // without the pressures where they matter. The largest of no changes at all was read here.)
        if (!poor.empty() && !negligible.otherChanges.empty())
        {
          std::vector<double> pressures;
          for (std::size_t i = 0; i < deltas.size(); ++i)
            pressures.push_back(gridPressure(reweightingPressureRange, reweightingNumberOfPressures, i));
          const auto& changes = negligible.otherChanges;
          const auto largest = std::ranges::max_element(changes);
          poorChange = *largest;
          poorBands = tmmcPressureBands(pressures, changes, poorLimit);
          if (poorBands.empty())
          {
            const auto pressure = pressures[static_cast<std::size_t>(largest - changes.begin())];
            poorBands.push_back({pressure, pressure});
          }
        }
      }
      for (const auto index : poor) poorIncrements.push_back(minMacrostate + index);
      if (!poor.empty())
      {
        // A production that only had to reach a precise BET area did so. It stops the windows that the area does not
        // need, and their loadings had no target.
        const bool onlyBET = temperatureIndex == 0uz && automaticProduction && productionConverged &&
                             targetRelativeBETAreaError && !targetRelativeLoadingError;
        std::print(stream,
                   "    WARNING: poorly converged increments out of N = {}: error or difference between windows\n"
                   "             above {}, or not measured in every block. ",
                   ranges(poor), poorlyConvergedIncrementError);
        // (where they matter: see 'poorBands'. Increments that stay within the limit by themselves pass it only
        // together with the ones without effect, and are no reason to distrust the loadings that depend on them.)
        const bool located = !poorBands.empty(), within = located && !(poorChange > poorLimit);
        const auto small =
            !within ? std::string()
                    : std::format("increments change the loading by at most {:.2g}% (at {}),\n"
                                  "             which is more than {:.2g}% only together with the uncertain "
                                  "increments without effect.\n",
                                  100.0 * poorChange, bandText(poorBands.front()), 100.0 * poorLimit);
        if (!onlyBET)
        {
          std::print(stream, "The isotherms and the BET area are not\n             reliable; run longer.\n");
          if (within) std::print(stream, "             These {}", small);
          if (located && !within)
            std::print(stream, "             These increments can change the loading by more than {:.2g}% at\n",
                       100.0 * poorLimit);
        }
        else if (!located)
          std::print(stream,
                     "The BET area reached its target, but the\n"
                     "             loadings that depend on these increments are not reliable. The BET section\n"
                     "             lists the loading errors inside and outside the BET window.\n");
        else if (within)
          std::print(stream, "The BET area reached its target. These\n             {}", small);
        else
          std::print(stream,
                     "The BET area reached its target, but the\n"
                     "             loadings that depend on these increments are not reliable: they can change the\n"
                     "             loading by more than {:.2g}% at\n",
                     100.0 * poorLimit);
        if (located && !within)
          for (const auto& band : poorBands) std::print(stream, "                 {}\n", bandText(band));
        if (onlyBET && located)
          std::print(stream,
                     "             The BET section tells whether that is below, in or above the BET window, and\n"
                     "             lists the loading errors inside and outside it.\n");
      }
      if (!negligible.increments.empty())
      {
        auto indices = negligible.increments;
        for (auto& index : indices) index -= minMacrostate;
        std::print(stream,
                   "    uncertain increments without effect:   N = {}: error or difference between windows above\n"
                   "             {}, or not measured in every block. Together they change the loading by at most\n"
                   "             {:.2g}% (at {:.4g} Pa).\n",
                   ranges(indices), poorlyConvergedIncrementError, 100.0 * negligible.loadingChange,
                   gridPressure(reweightingPressureRange, reweightingNumberOfPressures, negligible.pressureIndex));
      }
      {
        std::string windows;
        for (const std::size_t walkerId : unconvergedWalkers())
        {
          if (walkerId / walkersPerTemperature() != temperatureIndex) continue;
          windows += std::format("{}[{}, {}]", windows.empty() ? "" : ", ", systems[walkerId].tmmc.minMacrostate,
                                 systems[walkerId].tmmc.maxMacrostate);
        }
        if (!windows.empty())
        {
          std::print(stream,
                     "    WARNING: production started above the Wang-Landau target in windows {}:\n"
                     "             ln Pi can be wrong there without large errors. Raise\n"
                     "             'NumberOfEquilibrationCycles'.\n",
                     windows);
        }
      }
      std::print(stream, "\n");
    }

    // total visit histogram over the windows (a pure diagnostic); (N, λ) visits are summed over λ
    std::vector<std::size_t> totalHistogram(numberOfMacrostates, 0uz);
    for (std::size_t windowIndex = 0; windowIndex < walkersPerTemperature(); ++windowIndex)
    {
      const System& system = systems[walkerIndex(temperatureIndex, windowIndex)];
      const std::size_t offset = system.tmmc.minMacrostate - minMacrostate;
      const std::size_t windowLambda = std::max(1uz, system.tmmc.lambdaBinCount());
      for (std::size_t index = 0; index < system.tmmc.histogram.size(); ++index)
      {
        const std::size_t molIndex = offset + index / windowLambda;
        std::size_t visits = system.tmmc.histogram[index];
        const std::size_t walkerId = walkerIndex(temperatureIndex, windowIndex);
        if (walkerId < productionStartHistograms.size() &&
            index < productionStartHistograms[walkerId].size())
        {
          visits -= productionStartHistograms[walkerId][index];
        }
        if (!helperHistograms.empty() && !helperHistograms[walkerId].empty())
          visits += helperHistograms[walkerId][index];
        if (molIndex < totalHistogram.size()) totalHistogram[molIndex] += visits;
      }
    }

    // ln Pi(N) at the reference fugacity, normalized to unit total probability, with the error
    // from the solutions with one block left out (normalized the same way, which removes the arbitrary gauge)
    {
      std::ofstream lnpiFile(std::format("tmmc/lnpi_{}.parallel_tmmc.txt", temperature), std::ios::trunc);
      std::print(lnpiFile, "# Parallel TMMC: macrostate probability distribution of {} at {} [K]\n",
                 frontComponent.name, temperature);
      std::print(lnpiFile, "# at the reference fugacity {:.6e} [Pa] (reference pressure {:.6e} [Pa])\n",
                 referenceFugacity * Units::PressureConversionFactor, referencePressure);
      std::print(lnpiFile, "# window collection matrices pooled on the global macrostate grid (production only)\n");
      if (localFugacity) std::print(lnpiFile, "# local transition weights corrected to the reference fugacity\n");
      if (nLambda > 1uz)
      {
        std::print(lnpiFile,
                   "# (N, λ) TMMC: ln Pi is the λ = 0 slice of the chain (WHAM samples the decoupled molecule)\n");
      }
      std::print(lnpiFile, "# reweight exactly with ln Pi(N; f) = ln Pi(N) + N ln(f / f_ref)\n");
      std::print(lnpiFile, "# column 1: N [molecules]\n");
      std::print(lnpiFile, "# column 2, 3: ln Pi(N), error (normalized to unit total probability; the error is\n"
                           "#              'nan' without three leave-one-block-out solutions over the same N)\n");
      std::print(lnpiFile, "# column 4: visits (summed over the windows)\n");
      std::print(lnpiFile, "# column 5: error of the increment ln Pi(N+1) - ln Pi(N)\n");
      std::print(lnpiFile, "# column 6: number of blocks that measured the increment\n\n");

      const double logNormalization = logSumExpRange(logPi, 0uz, numberOfMacrostates);
      std::vector<double> blockLogNormalization(availableBlocks);
      for (std::size_t block = 0; block < availableBlocks; ++block)
      {
        blockLogNormalization[block] = logSumExpRange(jackknifeLogPi[block], 0uz, numberOfMacrostates);
      }
      // A replicate is normalized over the macrostates it has. One that has lost a link holds only
      // its longest connected run, so its unit total probability is that of fewer states and all
      // its values are shifted by the weight that is missing: that shift went into the error bar of
      // every macrostate of the run. Only the replicates over the same macrostates as the full
      // estimate are compared with it, and without three of those there is no error ('nan').
      std::vector<std::size_t> comparableReplicates;
      for (std::size_t block = 0; block < availableBlocks; ++block)
      {
        bool sameSupport =
            blockLogNormalization[block] > logZeroThreshold && jackknifeLogPi[block].size() == logPi.size();
        for (std::size_t index = 0; sameSupport && index < numberOfMacrostates; ++index)
        {
          sameSupport = (jackknifeLogPi[block][index] > logZeroThreshold) == (logPi[index] > logZeroThreshold);
        }
        if (sameSupport) comparableReplicates.push_back(block);
      }

      for (std::size_t index = 0; index < numberOfMacrostates; ++index)
      {
        if (logPi[index] <= logZeroThreshold) continue;
        const double normalized = logPi[index] - logNormalization;

        std::vector<double> blockValues;
        blockValues.reserve(comparableReplicates.size());
        for (const std::size_t block : comparableReplicates)
        {
          blockValues.push_back(jackknifeLogPi[block][index] - blockLogNormalization[block]);
        }
        // (the text 'nan' is written out: a not-a-number is not formatted reliably under -ffast-math)
        const std::string error =
            comparableReplicates.size() >= 3uz
                ? std::format("{: .6e}", jackknifeErrorEstimate(blockValues, normalized, availableBlocks))
                : std::string(" nan");

        std::print(lnpiFile, "{:6d}   {: .10e} {}   {}   {: .4e} {}\n", minMacrostate + index, normalized, error,
                   totalHistogram[index], incrementError[index], incrementBlocks[index]);
      }
    }

    // the equilibrium, adsorption-branch and desorption-branch loadings at a given fugacity:
    // when the reweighted Pi(N) is bimodal the adsorption branch is the conditional average over
    // the low-density basin (N below the deepest valley; the metastable states followed on the
    // way up), the desorption branch the conditional average over the high-density basin, and
    // the equilibrium loading averages over both. Where Pi(N) is unimodal all three coincide.
    // branch order: 0 = equilibrium, 1 = adsorption, 2 = desorption
    auto branchLoadings = [&](const std::vector<double>& logPiInput,
                              double delta) -> std::pair<std::array<double, 3>, bool>
    {
      const std::vector<double> logProbability = reweightedDistribution(logPiInput, delta);
      const double equilibrium = averageMolecules(logProbability);
      const std::optional<std::pair<std::size_t, double>> split = findPhaseSplit(logProbability);
      if (!split.has_value())
      {
        return {{equilibrium, equilibrium, equilibrium}, false};
      }
      return {{equilibrium, conditionalAverageMolecules(logProbability, 0uz, split->first),
               conditionalAverageMolecules(logProbability, split->first, numberOfMacrostates)},
              true};
    };

    // A disconnected chain has no relative normalization across the gap. A
    // jackknife using that same truncated segment can have exactly zero scatter.
    const bool fullSupport = connected(logPi);
    const bool errorsAvailable =
        fullSupport && availableBlocks >= 3uz && std::ranges::all_of(jackknifeLogPi, connected);
    auto& validity = outputJson["output"]["tmmc"]["isothermSupport"][temperatureIndex];
    // (pairedIncrements: the increments of the global estimate before the integration, for the
    // comparison per increment below)
    PairedEstimate pairedPi, hops, pairedIncrements;
    if (localFugacity)
    {
      // Reconstruct the global control separately, without overwriting
      // primary support diagnostics or the selected isotherm.
      std::vector<double> controlWeights;
      pairedPi.global = pooledLogPi(temperatureIndex, std::nullopt, false, false, nullptr, {},
                                    compareChain ? &hops.global : nullptr, {}, &controlWeights, nullptr,
                                    &pairedIncrements.global);
      pairedIncrements.globalJackknife.resize(availableBlocks);
      for (std::size_t b = 0; b < availableBlocks; ++b)
        pairedPi.globalJackknife.push_back(pooledLogPi(temperatureIndex, b, true, false, nullptr, {},
                                                       compareChain ? &hops.globalJackknife.emplace_back() : nullptr,
                                                       {}, &controlWeights, nullptr,
                                                       &pairedIncrements.globalJackknife[b]));
      auto& report = outputJson["output"]["tmmc"]["localFugacity"][temperatureIndex];
      report = {{"temperature", temperature},
                {"connected", fullSupport},
                {"globalConnected", connected(pairedPi.global)},
                {"missingLoadingLimit", missingLoadingLimit(*this)},
                {"referenceFugacityPa", referenceFugacity * Units::PressureConversionFactor}};
      // Each hop has its own normalization, including the last-bin crossing.
      // Keep the existing integer report indexed by N, with the net log shift.
      for (std::size_t k = 0; k < chain.size(); ++k)
      {
        auto hop = hops.compare(chain, jackknifeChain,
                                [&](const auto& values) -> std::optional<double>
                                {
                                  if (values[k] <= logZeroThreshold) return std::nullopt;
                                  return values[k];
                                });
        hop["N"] = minMacrostate + k / nLambda;
        hop["lambdaBin"] = k % nLambda;
        hop["logReferenceRatio"] = shifts[k];
        report["lambdaIncrements"].push_back(std::move(hop));
      }
      // The two estimates of an increment are compared as they are measured. They were taken as
      // differences of the two integrated ln Pi, each cut to its own longest connected run: where
      // either estimate, or one of its replicates, had a gap elsewhere, a measured increment was
      // reported as missing or its error was left out.
      for (std::size_t i = 0; i + 1uz < logPi.size(); ++i)
      {
        auto link = pairedIncrements.compare(increments, jackknifeIncrements,
                                             [&](const auto& values) -> std::optional<double>
                                             {
                                               if (!measured(values, i)) return std::nullopt;
                                               return values[i];
                                             });
        link["N"] = minMacrostate + i;
        const auto path = std::span(shifts).subspan(i * nLambda, nLambda);
        link["logFugacityRatio"] = std::accumulate(path.begin(), path.end(), 0.0);
        report["increments"].push_back(std::move(link));
      }
    }
    validity = {{"temperature", temperature},
                {"connected", fullSupport},
                {"errorsAvailable", errorsAvailable},
                {"missingLoadingLimit", missingLoadingLimit(*this)}};
    if (!poorIncrements.empty())
    {
      validity["poorlyConvergedIncrements"] = poorIncrements;
      auto& bands = validity["poorlyConvergedPressuresPa"] = nlohmann::json::array();
      for (const auto& band : poorBands) bands.push_back({band.low, band.high});
      if (!poorBands.empty())
      {
        validity["poorlyConvergedLoadingChange"] = poorChange;
        validity["poorlyConvergedLoadingLimit"] = poorLimit;
      }
    }
    // The loadings above an end that production found are no part of the results (see updateProductionEnd). The limit
    // of what they could add stands in for the estimate of the missing loading, which needs a measured tail.
    if (top < maxMacrostate)
    {
      const double limit = outputJson["output"]["tmmc"]["productionEnd"][temperatureIndex].value("missingLoading", 1.0);
      validity["resultsEnd"] = top;
      validity["maxMissingLoading"] = limit;
      validity["missingLoadingError"] = 0.0;
      // (a run that stopped at its last cycle while this limit kept production going)
      if (limit > missingLoadingLimit(*this))
        std::print(stream, "WARNING: the results end at N = {}, and the loadings above could change the loading by "
                           "{:.2g} % (limit {:g} %). Run longer.\n",
                   top, 100.0 * limit, 100.0 * missingLoadingLimit(*this));
    }
    if (!fullSupport)
      std::print(stream, "WARNING: disconnected distribution at {} K. Isotherm loadings and errors are unavailable.\n",
                 temperature);
    else if (!errorsAvailable)
      std::print(stream, "WARNING: too few connected jackknife samples at {} K. Isotherm errors are unavailable.\n",
                 temperature);
    // reweighted isotherms <N>(f) on a log-spaced pressure grid (exact in the fugacity; the
    // fugacity coefficients from the Peng-Robinson equation of state at every point): the
    // equilibrium isotherm plus the adsorption and desorption branches (the hysteresis loop)
    {
      const std::array<std::string, 3> branchFileNames = {
          std::format("tmmc/equilibrium_isotherm_{}.parallel_tmmc.txt", temperature),
          std::format("tmmc/adsorption_isotherm_{}.parallel_tmmc.txt", temperature),
          std::format("tmmc/desorption_isotherm_{}.parallel_tmmc.txt", temperature)};
      const std::array<std::string_view, 3> branchDescriptions = {
          "equilibrium reweighted adsorption isotherm (averaged over both basins of Pi(N))",
          "adsorption branch (conditional average over the low-density basin of Pi(N);\n"
          "# the metastable states followed on adsorption - equals the equilibrium isotherm\n"
          "# where Pi(N) is unimodal)",
          "desorption branch (conditional average over the high-density basin of Pi(N);\n"
          "# the metastable states followed on desorption - equals the equilibrium isotherm\n"
          "# where Pi(N) is unimodal)"};

      std::array<std::ofstream, 3> branchFiles;
      for (std::size_t branch = 0; branch < 3uz; ++branch)
      {
        branchFiles[branch].open(branchFileNames[branch], std::ios::trunc);
        std::print(branchFiles[branch], "# Parallel TMMC: {} at {} [K] ({})\n", branchDescriptions[branch], temperature,
                   frontComponent.name);
        if (localFugacity)
          std::print(branchFiles[branch], "# local transition weights corrected to the reference fugacity\n");
        std::print(branchFiles[branch], "# jackknife errors over the blocks of production\n");
        std::print(branchFiles[branch], "# nan indicates disconnected support or an unavailable error estimate\n");
        std::print(branchFiles[branch],
                   "# the isotherm saturates artificially near the upper macrostate bound N = {}; points with\n"
                   "# <N> approaching the bound are truncated by the finite macrostate range\n",
                   top);
        std::print(branchFiles[branch], "# column 1: fugacity [Pa]\n");
        std::print(branchFiles[branch], "# column 2, 3: absolute loading, error [molecules/cell]\n");
        std::print(branchFiles[branch], "# column 4, 5: absolute loading, error [molecules/unit-cell]\n");
        std::print(branchFiles[branch], "# column 6, 7: absolute loading, error [mol/kg-framework]\n");
        std::print(branchFiles[branch], "# column 8, 9: absolute loading, error [mg/g-framework]\n");
        std::print(branchFiles[branch], "# column 10: pressure [Pa]\n");
        std::print(branchFiles[branch], "# column 11: bimodal (1 when Pi(N) has two basins at this pressure)\n\n");
      }

      TMMCIsotherm stored;
      stored.temperature = temperature;
      stored.equilibrium.reserve(reweightingNumberOfPressures);
      stored.adsorption.reserve(reweightingNumberOfPressures);
      stored.desorption.reserve(reweightingNumberOfPressures);

      for (std::size_t pressureIndex = 0; pressureIndex < reweightingNumberOfPressures; ++pressureIndex)
      {
        const double targetPressure =
            gridPressure(reweightingPressureRange, reweightingNumberOfPressures, pressureIndex);
        const double fugacityInternal = fugacityOfPressure(targetPressure);
        const double delta = logBetaFugacityToDelta(fugacityInternal);

        const auto [loadings, bimodal] = branchLoadings(logPi, delta);
        if (localFugacity)
        {
          auto point = pairedPi.compare(logPi, jackknifeLogPi,
                                        [&](const auto& pi) -> std::optional<double>
                                        {
                                          if (!connected(pi)) return std::nullopt;
                                          return meanAndCeiling(pi, delta, minMacrostate).first;
                                        });
          point["pressurePa"] = targetPressure;
          if (connected(pairedPi.global))
            point["globalCeilingProbability"] = meanAndCeiling(pairedPi.global, delta, minMacrostate).second;
          if (fullSupport) point["localCeilingProbability"] = meanAndCeiling(logPi, delta, minMacrostate).second;
          outputJson["output"]["tmmc"]["localFugacity"][temperatureIndex]["equilibrium"].push_back(std::move(point));
        }
        if (fullSupport && !closedCeiling(*this) && top == maxMacrostate)
        {
          // The same test as in production, with the error of the estimate where the blocks give one.
          const double gap = missingLoading(logPi, delta, minMacrostate);
          double gapError = 0.0;
          if (errorsAvailable)
          {
            std::vector<double> gaps(availableBlocks);
            for (std::size_t block = 0; block < availableBlocks; ++block)
              gaps[block] = missingLoading(jackknifeLogPi[block], delta, minMacrostate);
            gapError = jackknifeErrorEstimate(gaps, gap, availableBlocks);
          }
          if (!validity.contains("maxMissingLoading") || gap > validity["maxMissingLoading"].get<double>())
          {
            validity["maxMissingLoading"] = gap;
            validity["missingLoadingError"] = gapError;
          }
          if (missesLoading(gap, gapError, missingLoadingLimit(*this)))
            validity["ceilingPressuresPa"].push_back(targetPressure);
        }

        std::array<std::vector<double>, 3> blockValues;
        for (std::size_t branch = 0; branch < 3uz; ++branch)
        {
          blockValues[branch].reserve(availableBlocks);
        }
        for (std::size_t block = 0; block < availableBlocks; ++block)
        {
          const std::array<double, 3> blockLoadings = branchLoadings(jackknifeLogPi[block], delta).first;
          for (std::size_t branch = 0; branch < 3uz; ++branch)
          {
            blockValues[branch].push_back(blockLoadings[branch]);
          }
        }

        for (std::size_t branch = 0; branch < 3uz; ++branch)
        {
          const double missing = std::numeric_limits<double>::quiet_NaN();
          const double loading = fullSupport ? loadings[branch] : missing;
          const double loadingError =
              errorsAvailable ? jackknifeErrorEstimate(blockValues[branch], loading, availableBlocks) : missing;
          if (!fullSupport)
            std::print(branchFiles[branch], "{: .6e} nan nan nan nan nan nan nan nan {: .6e} 0\n",
                       fugacityInternal * Units::PressureConversionFactor, targetPressure);
          else if (!errorsAvailable)
            std::print(branchFiles[branch], "{: .6e} {: .6e} nan {: .6e} nan {: .6e} nan {: .6e} nan {: .6e} {}\n",
                       fugacityInternal * Units::PressureConversionFactor, loading, toMoleculesPerUnitCell * loading,
                       toMolePerKg * loading, toMgPerG * loading, targetPressure, bimodal ? 1 : 0);
          else
            std::print(branchFiles[branch],
                       "{: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e} {: .6e}   {: .6e}   "
                       "{}\n",
                       fugacityInternal * Units::PressureConversionFactor, loading, loadingError,
                       toMoleculesPerUnitCell * loading, toMoleculesPerUnitCell * loadingError, toMolePerKg * loading,
                       toMolePerKg * loadingError, toMgPerG * loading, toMgPerG * loadingError, targetPressure,
                       bimodal ? 1 : 0);

          const TMMCIsothermPoint point{.pressure = targetPressure,
                                        .fugacity = fugacityInternal * Units::PressureConversionFactor,
                                        .moleculesPerCell = loading,
                                        .moleculesPerCellError = loadingError,
                                        .valid = errorsAvailable,
                                        .bimodal = fullSupport && bimodal};
          if (branch == 0uz)
          {
            stored.equilibrium.push_back(point);
          }
          else if (branch == 1uz)
          {
            stored.adsorption.push_back(point);
          }
          else
          {
            stored.desorption.push_back(point);
          }
        }
      }
      reweightedIsotherms.push_back(std::move(stored));
    }
    if (validity.contains("ceilingPressuresPa"))
      std::print(stream, "WARNING: the loadings above N = {} would change the loading by more than {:g} % at {} "
                         "pressures, by {:.2g} +/- {:.2g} % at most. Increase the upper bound.\n",
                 top, 100.0 * missingLoadingLimit(*this), validity["ceilingPressuresPa"].size(),
                 100.0 * validity["maxMissingLoading"].get<double>(),
                 100.0 * validity["missingLoadingError"].get<double>());
    if (!fullSupport)
    {
      outputJson["output"]["tmmc"]["temperatures"].push_back(temperature);
      if (computeBET) std::print(stream, "BET extraction skipped for a disconnected distribution.\n");
      if (doVLE) std::print(coexistence, "# {} K: disconnected distribution\n", temperature);
      continue;
    }

    if (computeBET)
    {
      if (!front.framework.has_value())
      {
        if (temperatureIndex == 0uz)
        {
          std::print(stream, "BET extraction skipped: BET needs a framework (unit-cell mass and volume)\n\n");
        }
      }
      else if (front.components.empty())
      {
        if (temperatureIndex == 0uz)
        {
          std::print(stream, "BET extraction skipped: BET needs an adsorbate component\n\n");
        }
      }
      else if (temperatureIndex != 0uz)
      {
        // 'SaturationPressure' is P0 at one temperature, the front of the ladder (where the automatic pressure
        // placement put P0 as well): P / P0 means nothing at any other temperature
        std::print(stream,
                   "BET extraction at {} [K] skipped: 'SaturationPressure' P0 is taken at {} [K], the first "
                   "temperature of the ladder\n\n",
                   temperature, temperatures.front());
      }
      else
      {
        const BETProbeProperties probe = requireBETProbeProperties(frontComponent);
        bool liquid = false;
        const double stable = tmmcFugacity(windowFront, numberOfTemperatures, probe.saturationPressure, false, &liquid);
        const double vapor = tmmcFugacity(windowFront, numberOfTemperatures, probe.saturationPressure, true);
        outputJson["output"]["tmmc"]["saturationEOS"] = {
            {"temperature", temperature}, {"relativePressure", "P/P0"}, {"pressurePa", probe.saturationPressure},
            {"stableRootLiquid", liquid}, {"stableFugacityPa", stable * Units::PressureConversionFactor},
            {"vaporBranchFugacityPa", vapor * Units::PressureConversionFactor},
            {"selectedRoot", vaporRoot ? "Vapor" : "Stable"}};
        if (liquid)
          std::print(stream, "WARNING: stable Peng-Robinson root is liquid at P0 = {} Pa, {} K. "
                             "Check the supplied saturation pressure and reservoir branch.\n",
                     probe.saturationPressure, temperature);
        const int3 numberOfUnitCells = front.framework->numberOfUnitCells;
        const double cells =
            static_cast<double>(numberOfUnitCells.x * numberOfUnitCells.y * numberOfUnitCells.z);
        const double unitCellVolume = front.simulationBox.volume / cells;
        // (the mass the loadings per kg are counted against: the framework with its cations of a fixed number, see
        // System::frameworkMass. The bare unit cell left the cations out, and the gravimetric area of a
        // cation-exchanged zeolite was too large by their share of the mass.)
        const double unitCellMass = front.frameworkMass().value_or(front.framework->unitCellMass * cells) / cells;
        const TMMCIsotherm& storedIsotherm = reweightedIsotherms.back();

        auto pointsFromBranch = [&](const std::vector<TMMCIsothermPoint>& branch) -> std::vector<SimulatedIsothermPoint>
        {
          std::vector<SimulatedIsothermPoint> points;
          points.reserve(branch.size());
          for (const TMMCIsothermPoint& point : branch)
          {
            points.push_back(
                SimulatedIsothermPoint{point.pressure, toMoleculesPerUnitCell * point.moleculesPerCell});
          }
          return points;
        };

        const std::array<std::pair<std::string_view, const std::vector<TMMCIsothermPoint>*>, 3> branches = {
            {{"equilibrium", &storedIsotherm.equilibrium},
             {"adsorption", &storedIsotherm.adsorption},
             {"desorption", &storedIsotherm.desorption}}};

        std::print(stream, "BET extraction at {} [K]\n", temperature);
        nlohmann::json betJson;
        betJson["temperature"] = temperature;
        std::optional<std::pair<double, double>> window;
        for (std::size_t branchIndex = 0; branchIndex < branches.size(); ++branchIndex)
        {
          const auto& [branchName, branchPoints] = branches[branchIndex];
          BETSurfaceArea bet =
              fitNitrogenBET(pointsFromBranch(*branchPoints), unitCellMass, unitCellVolume, probe,
                             supportsNitrogenTPlot(frontComponent, temperature));
          if (localFugacity && branchIndex == 0uz && bet.monolayerPressureConsistent)
          {
            // Use the rule of the primary fit for both estimates.
            auto area = pairedPi.compare(
                logPi, jackknifeLogPi,
                [&](const auto& pi) -> std::optional<double>
                {
                  if (!connected(pi)) return std::nullopt;
                  std::vector<SimulatedIsothermPoint> points;
                  for (const auto& point : *branchPoints)
                  {
                    const double delta = logBetaFugacityToDelta(point.fugacity / Units::PressureConversionFactor);
                    points.push_back(
                        {point.pressure, toMoleculesPerUnitCell * meanAndCeiling(pi, delta, minMacrostate).first});
                  }
                  const auto fit = refitNitrogenBET(points, unitCellMass, unitCellVolume, bet, probe);
                  if (!(fit.gravimetricArea > 0.0)) return std::nullopt;
                  return fit.gravimetricArea;
                });
            area["window"] = {bet.windowLow, bet.windowHigh};
            outputJson["output"]["tmmc"]["localFugacity"][temperatureIndex]["betArea"] = std::move(area);
          }
          if (branchIndex == 0uz && bet.monolayerPressureConsistent)
            window = std::pair{bet.windowLow * probe.saturationPressure, bet.windowHigh * probe.saturationPressure};
          const FiniteLayerBETFit finiteLayer =
              fitNitrogenFiniteLayerBET(pointsFromBranch(*branchPoints), unitCellMass, unitCellVolume, probe);

          std::optional<double> areaError;
          std::optional<double> monolayerError;
          std::optional<double> cError;
          nlohmann::json blockAreas = nlohmann::json::array();
          nlohmann::json blockMonolayers = nlohmann::json::array();
          nlohmann::json blockCConstants = nlohmann::json::array();
          std::size_t betBlocksUsed = 0uz;
          std::size_t betBlocksFailed = 0uz;

          std::optional<double> finiteLayerAreaError;
          std::optional<double> finiteLayerMonolayerError;
          std::optional<double> finiteLayerCError;
          nlohmann::json finiteLayerBlockAreas = nlohmann::json::array();
          nlohmann::json finiteLayerBlockMonolayers = nlohmann::json::array();
          nlohmann::json finiteLayerBlockCConstants = nlohmann::json::array();
          std::size_t finiteLayerBlocksUsed = 0uz;
          std::size_t finiteLayerBlocksFailed = 0uz;

          // Repeat the fits only for connected leave-one-out distributions. Also for an isotherm that has valid
          // windows and no monolayer point: the mean capacity over those windows is reported for it, and its error
          // was worked out only where the finite-layer fit, which has nothing to do with it, happened to succeed.
          if ((bet.monolayerPressureConsistent || bet.validWindows || finiteLayer.ok) && errorsAvailable)
          {
            std::vector<double> blockAreaValues;
            std::vector<double> blockMonolayerValues;
            std::vector<double> blockCValues;
            std::vector<double> finiteLayerAreaValues;
            std::vector<double> finiteLayerMonolayerValues;
            std::vector<double> finiteLayerCValues;
            blockAreaValues.reserve(availableBlocks);
            blockMonolayerValues.reserve(availableBlocks);
            blockCValues.reserve(availableBlocks);
            finiteLayerAreaValues.reserve(availableBlocks);
            finiteLayerMonolayerValues.reserve(availableBlocks);
            finiteLayerCValues.reserve(availableBlocks);
            std::vector<std::vector<SimulatedIsothermPoint>> blockIsotherms;

            for (std::size_t block = 0; block < availableBlocks; ++block)
            {
              std::vector<SimulatedIsothermPoint> blockPoints;
              blockPoints.reserve(branchPoints->size());
              for (const TMMCIsothermPoint& point : *branchPoints)
              {
                const double fugacityInternal = point.fugacity / Units::PressureConversionFactor;
                const double delta = logBetaFugacityToDelta(fugacityInternal);
                const double loading = branchLoadings(jackknifeLogPi[block], delta).first[branchIndex];
                blockPoints.push_back(
                    SimulatedIsothermPoint{point.pressure, toMoleculesPerUnitCell * loading});
              }

              if (bet.monolayerPressureConsistent)
              {
                const BETSurfaceArea blockBet =
                    refitNitrogenBET(blockPoints, unitCellMass, unitCellVolume, bet, probe);
                if (!(blockBet.monolayerCapacity > 0.0) || !(blockBet.gravimetricArea > 0.0))
                {
                  ++betBlocksFailed;
                }
                else
                {
                  ++betBlocksUsed;
                  blockAreaValues.push_back(blockBet.gravimetricArea);
                  blockMonolayerValues.push_back(blockBet.monolayerCapacity);
                  blockCValues.push_back(blockBet.cConstant);
                  blockAreas.push_back(blockBet.gravimetricArea);
                  blockMonolayers.push_back(blockBet.monolayerCapacity);
                  blockCConstants.push_back(blockBet.cConstant);
                }
              }

              if (finiteLayer.ok)
              {
                const FiniteLayerBETFit blockFit = fitNitrogenFiniteLayerBETFixedLayers(
                    blockPoints, unitCellMass, unitCellVolume, finiteLayer.numberOfLayers, finiteLayer.windowLow,
                    finiteLayer.windowHigh, probe);
                if (!blockFit.ok || !(blockFit.gravimetricArea > 0.0))
                {
                  ++finiteLayerBlocksFailed;
                }
                else
                {
                  ++finiteLayerBlocksUsed;
                  finiteLayerAreaValues.push_back(blockFit.gravimetricArea);
                  finiteLayerMonolayerValues.push_back(blockFit.monolayerCapacity);
                  finiteLayerCValues.push_back(blockFit.cConstant);
                  finiteLayerBlockAreas.push_back(blockFit.gravimetricArea);
                  finiteLayerBlockMonolayers.push_back(blockFit.monolayerCapacity);
                  finiteLayerBlockCConstants.push_back(blockFit.cConstant);
                }
              }
              blockIsotherms.push_back(std::move(blockPoints));
            }
            if (bet.validWindows)
              bet.validWindows->meanCapacityError = validWindowsMeanError(bet, blockIsotherms, unitCellMass,
                                                                          unitCellVolume, probe, availableBlocks);

            if (betBlocksUsed >= 3uz)
            {
              areaError = jackknifeErrorEstimate(blockAreaValues, bet.gravimetricArea, availableBlocks);
              monolayerError = jackknifeErrorEstimate(blockMonolayerValues, bet.monolayerCapacity, availableBlocks);
              cError = jackknifeErrorEstimate(blockCValues, bet.cConstant, availableBlocks);
            }
            if (finiteLayerBlocksUsed >= 3uz)
            {
              finiteLayerAreaError = jackknifeErrorEstimate(finiteLayerAreaValues, finiteLayer.gravimetricArea, availableBlocks);
              finiteLayerMonolayerError =
                  jackknifeErrorEstimate(finiteLayerMonolayerValues, finiteLayer.monolayerCapacity, availableBlocks);
              finiteLayerCError = jackknifeErrorEstimate(finiteLayerCValues, finiteLayer.cConstant, availableBlocks);
            }
          }

          if (branchName == "equilibrium")
          {
            writeNitrogenBETSummary(stream, bet, probe, "    ", areaError, monolayerError, cError);
            if (betBlocksUsed > 0uz || betBlocksFailed > 0uz)
            {
              std::print(stream,
                         "    BET jackknife errors:   {} solutions with one block left out ({}); {} "
                         "refits failed{}\n",
                         betBlocksUsed,
                         bet.monolayerPoint ? "the monolayer point of each" : "fixed Rouquerol window",
                         betBlocksFailed,
                         areaError.has_value() ? "" : " — need ≥ 3 successful solutions for a CI");
            }
            std::print(stream, "\n");
            writeNitrogenFiniteLayerBETSummary(stream, finiteLayer, probe, "    ", finiteLayerAreaError,
                                               finiteLayerMonolayerError, finiteLayerCError);
            if (finiteLayerBlocksUsed > 0uz || finiteLayerBlocksFailed > 0uz)
            {
              std::print(stream,
                         "    Finite-layer jackknife errors: {} solutions with one block left out (frozen n, window); {} "
                         "refits failed{}\n",
                         finiteLayerBlocksUsed, finiteLayerBlocksFailed,
                         finiteLayerAreaError.has_value() ? "" : " — need ≥ 3 successful solutions for a CI");
            }
            std::print(stream, "\n");
          }
          const std::string betFile =
              std::format("tmmc/bet_{}_{}.parallel_tmmc.txt", branchName, temperature);
          std::ofstream table(betFile, std::ios::trunc);
          std::print(table, "# Parallel TMMC: BET plot of the {} isotherm at {} [K] ({})\n", branchName,
                     temperature, frontComponent.name);
          writeNitrogenBETTable(table, bet, probe);
          nlohmann::json entry = nitrogenBETJson(bet, probe);
          entry["file"] = betFile;
          // How the fits with one block left out were made (see 'refitNitrogenBET'): the monolayer point found again
          // in each, or the line through the window of the full fit. The first flag was set for both, also where no
          // window had been held fixed.
          entry["fixedWindowJackknifeErrors"] = bet.monolayerPressureConsistent && !bet.monolayerPoint.has_value();
          entry["monolayerPointJackknifeErrors"] = bet.monolayerPressureConsistent && bet.monolayerPoint.has_value();
          entry["betBlocksUsed"] = betBlocksUsed;
          entry["betBlocksFailed"] = betBlocksFailed;
          entry["leaveOneOutGravimetricAreas"] = std::move(blockAreas);
          entry["leaveOneOutMonolayerCapacities"] = std::move(blockMonolayers);
          entry["leaveOneOutCConstants"] = std::move(blockCConstants);
          if (areaError.has_value())
          {
            entry["gravimetricAreaError"] = *areaError;
            entry["monolayerCapacityError"] = *monolayerError;
            entry["cConstantError"] = *cError;
          }
          nlohmann::json finiteLayerEntry = nitrogenFiniteLayerBETJson(finiteLayer, probe);
          finiteLayerEntry["fixedLayerJackknifeErrors"] = true;
          finiteLayerEntry["betBlocksUsed"] = finiteLayerBlocksUsed;
          finiteLayerEntry["betBlocksFailed"] = finiteLayerBlocksFailed;
          finiteLayerEntry["leaveOneOutGravimetricAreas"] = std::move(finiteLayerBlockAreas);
          finiteLayerEntry["leaveOneOutMonolayerCapacities"] = std::move(finiteLayerBlockMonolayers);
          finiteLayerEntry["leaveOneOutCConstants"] = std::move(finiteLayerBlockCConstants);
          if (finiteLayerAreaError.has_value())
          {
            finiteLayerEntry["gravimetricAreaError"] = *finiteLayerAreaError;
            finiteLayerEntry["monolayerCapacityError"] = *finiteLayerMonolayerError;
            finiteLayerEntry["cConstantError"] = *finiteLayerCError;
          }
          entry["finiteLayer"] = std::move(finiteLayerEntry);
          betJson[std::string(branchName)] = std::move(entry);
        }
        if (window && errorsAvailable)
        {
          // (the fit window ends at points of the isotherm: rounding must not move them out of it)
          const auto [low, high] = *window;
          const auto precision =
              tmmcLoadingPrecision(storedIsotherm.equilibrium, low * (1.0 - 1.0e-9), high * (1.0 + 1.0e-9), 0.01);
          std::print(stream, "    Largest loading errors of the equilibrium isotherm\n");
          auto& report = betJson["loadingErrors"];
          report = {{"windowPa", {low, high}}, {"limit", precision.limit},
                    {"pointsAboveLimit", precision.numberAboveLimit}};
          for (const auto& [name, label, part] :
               {std::tuple{"insideWindow", std::format("in the BET window, {:.4g} -- {:.4g} Pa:", low, high),
                           precision.inside},
                std::tuple{"belowWindow", std::string("below the BET window:"), precision.below},
                std::tuple{"aboveWindow", std::string("above the BET window:"), precision.above}})
          {
            if (!(part.pressure > 0.0)) continue;
            std::print(stream, "        {:<44} {:.2g}% (at {:.4g} Pa)\n", label, 100.0 * part.error, part.pressure);
            report[name] = {{"relativeError", part.error}, {"pressurePa", part.pressure}};
          }
          if (precision.numberAboveLimit)
          {
            report["pressuresAboveLimitPa"] = {precision.lowestAboveLimit, precision.highestAboveLimit};
            std::print(stream, "        above {:.2g}% at {} of {} pressures, between {:.4g} and {:.4g} Pa\n",
                       100.0 * precision.limit, precision.numberAboveLimit, storedIsotherm.equilibrium.size(),
                       precision.lowestAboveLimit, precision.highestAboveLimit);
            if (targetRelativeBETAreaError && !targetRelativeLoadingError)
              std::print(stream,
                         "        Only the BET area had a precision target. Set 'TMMCTargetRelativeLoadingError' as\n"
                         "        well for the loadings at every pressure.\n");
          }
          if (!poorBands.empty())
          {
            if (poorChange > poorLimit)
              std::print(stream,
                         "    Pressures at which the poorly converged increments can change the loading by more than "
                         "{:.2g}%\n",
                         100.0 * poorLimit);
            else
              std::print(stream, "    Pressure at which the poorly converged increments change the loading most\n");
            for (const auto& band : poorBands)
            {
              const auto position = band.position(low, high);
              const bool below = position == TMMCPressureBand::Position::Below;
              const bool above = position == TMMCPressureBand::Position::Above;
              std::print(stream, "        {:<44} {}\n",
                         below ? "below the BET window:" : above ? "above the BET window:" : "in the BET window:",
                         bandText(band));
              report["poorlyConvergedIncrements"].push_back(
                  {{"pressuresPa", {band.low, band.high}},
                   {"position", below ? "belowWindow" : above ? "aboveWindow" : "insideWindow"}});
            }
          }
        }
        outputJson["output"]["tmmc"]["bet"].push_back(std::move(betJson));
        std::print(stream, "    BET plots written to tmmc/bet_{{branch}}_{}.parallel_tmmc.txt\n\n", temperature);
      }
    }

    outputJson["output"]["tmmc"]["temperatures"].push_back(temperature);

    // vapor-liquid coexistence (bulk boxes only) by the equal-weight criterion (Wilding): the
    // fugacity is bisected until the vapor peak (N < N_cut) and the liquid peak (N >= N_cut) of
    // the reweighted Pi(N) carry equal probability weight; the cut is placed at the deepest
    // valley of ln Pi(N) between the two peaks
    if (!doVLE) continue;

    auto solveCoexistence = [&](const std::vector<double>& logPiInput) -> std::optional<CoexistencePoint>
    {
      auto scanPoint = [&](double delta) -> MacrostateScanPoint
      {
        const std::vector<double> logProbability = reweightedDistribution(logPiInput, delta);
        const double logTotal = logSumExpRange(logProbability, 0uz, logProbability.size());
        double meanMolecules = 0.0;
        for (std::size_t index = 0; index < logProbability.size(); ++index)
        {
          if (logProbability[index] <= logZeroThreshold) continue;
          // (the number of molecules of the macrostate, not its index: a range that starts above zero was reported
          // short by its first macrostate)
          meanMolecules +=
              static_cast<double>(minMacrostate + index) * std::exp(logProbability[index] - logTotal);
        }
        const std::optional<std::pair<std::size_t, double>> split = findPhaseSplit(logProbability);
        if (!split.has_value()) return {std::nullopt, meanMolecules};
        const double logVaporWeight = logSumExpRange(logProbability, 0uz, split->first);
        const double logLiquidWeight = logSumExpRange(logProbability, split->first, logProbability.size());
        return {logLiquidWeight - logVaporWeight, meanMolecules};
      };

      // The search runs over the fugacity, the variable ln Pi is reweighted in. The scan ran over the pressure
      // and took the fugacity of each from the stable Peng-Robinson root: past the saturation pressure of that
      // equation of state the root switches to the liquid, whose fugacity hardly rises with the pressure, so the
      // scan stalled at the Peng-Robinson saturation fugacity. A model that coexists above it (the force field
      // and the equation of state rarely agree to better than a few percent) was never bracketed, at any
      // pressure range. The scan runs from the fugacity of the dilute end to the larger of the ideal-gas and the
      // Peng-Robinson fugacity of the upper end, evenly in ln f; see locateEqualWeightPoint for the bracket.
      constexpr std::size_t numberOfScanPoints = 200uz;
      const double scanLowerDelta = logBetaFugacityToDelta(fugacityOfPressure(std::exp(logPressureMinimum)));
      const double scanUpperDelta =
          std::max(logBetaFugacityToDelta(fugacityOfPressure(std::exp(logPressureMaximum))),
                   logBetaFugacityToDelta(frontComponent.molFraction * std::exp(logPressureMaximum) /
                                          Units::PressureConversionFactor));
      const std::optional<double> located =
          locateEqualWeightPoint(scanLowerDelta, scanUpperDelta, numberOfScanPoints, scanPoint);
      if (!located.has_value()) return std::nullopt;

      const double delta = located.value();
      const std::vector<double> logProbability = reweightedDistribution(logPiInput, delta);
      const std::optional<std::pair<std::size_t, double>> split = findPhaseSplit(logProbability);
      if (!split.has_value()) return std::nullopt;
      const std::size_t cut = split->first;

      const double logVaporWeight = logSumExpRange(logProbability, 0uz, cut);
      const double logLiquidWeight = logSumExpRange(logProbability, cut, logProbability.size());
      double vaporMolecules = 0.0;
      double liquidMolecules = 0.0;
      for (std::size_t index = 0; index < logProbability.size(); ++index)
      {
        if (logProbability[index] <= logZeroThreshold) continue;
        const double n = static_cast<double>(minMacrostate + index);
        if (index < cut)
        {
          vaporMolecules += n * std::exp(logProbability[index] - logVaporWeight);
        }
        else
        {
          liquidMolecules += n * std::exp(logProbability[index] - logLiquidWeight);
        }
      }

      const double coexistenceFugacityInternal = std::exp(referenceLogFugacity + delta);

      // Saturation pressure from beta p V = ln Xi. The absolute normalization of Xi is fixed by
      // the empty-box state (N = 0, weight exactly one) when the macrostate range starts at zero
      // and the state was visited; otherwise it is fixed approximately at the dilute end of the
      // scanned pressure range, where the vapor is nearly ideal and beta p V ~ beta f V.
      std::optional<double> saturationPressurePa;
      // The pressure of the coexisting phases is that of either pure phase: beta p V = ln Xi_vap, the grand
      // partition function restricted to the vapor basin (Errington, J. Chem. Phys. 118, 9915 (2003)). The sum over
      // all N is Xi_vap + Xi_liq = 2 Xi_vap at the equal-weight point and would add k_B T ln 2 / V to p_sat.
      const double logPartitionAtCoexistence = logVaporWeight;
      const bool saturationPressureFromEmptyBox = (minMacrostate == 0uz) && (logProbability[0] > logZeroThreshold);
      if (saturationPressureFromEmptyBox)
      {
        saturationPressurePa =
            ((logPartitionAtCoexistence - logProbability[0]) / (beta * volume)) * Units::PressureConversionFactor;
      }
      else
      {
        // The reference stands in for the full grand partition function only where the macrostates below the
        // lowest one of the range carry no weight. With <N> = beta f V of the reference below that N the sum
        // over the range is its truncated tail, ln Xi ~ N_min ln(beta f V) - ln N_min! in place of beta f V, and
        // the saturation pressure rose without bound as the dilute end of the range was lowered (megapascals
        // for five molecules at 100 Pa). The same holds for the vapor peak at coexistence. Where either
        // distribution still has more than a thousandth of its weight on the lowest macrostate there is no
        // state of known pressure in reach, and no saturation pressure is given.
        const std::size_t lowestSampled = static_cast<std::size_t>(
            std::ranges::find_if(logProbability, [&](double value) { return value > logZeroThreshold; }) -
            logProbability.begin());
        constexpr double logTruncatedShare = -6.907755278982137;  // ln 1e-3
        const double referenceFugacityDilute = fugacityOfPressure(std::exp(logPressureMinimum));
        const std::vector<double> referenceLogProbability =
            reweightedDistribution(logPiInput, logBetaFugacityToDelta(referenceFugacityDilute));
        const double logPartitionAtReference =
            logSumExpRange(referenceLogProbability, 0uz, referenceLogProbability.size());
        const bool truncated =
            lowestSampled >= logProbability.size() ||
            referenceLogProbability[lowestSampled] - logPartitionAtReference > logTruncatedShare ||
            logProbability[lowestSampled] - logPartitionAtCoexistence > logTruncatedShare;
        if (!truncated)
        {
          const double referenceBetaPressureVolume = beta * referenceFugacityDilute * volume;
          saturationPressurePa =
              ((logPartitionAtCoexistence - logPartitionAtReference + referenceBetaPressureVolume) /
               (beta * volume)) *
              Units::PressureConversionFactor;
        }
      }

      const double toKgPerCubicMeter = frontComponent.totalMass * Units::DensityConversionFactor / volume;
      return CoexistencePoint{.logBetaFugacity = std::log(beta * coexistenceFugacityInternal),
                              .fugacityPa = coexistenceFugacityInternal * Units::PressureConversionFactor,
                              .saturationPressurePa = saturationPressurePa,
                              .saturationPressureFromEmptyBox = saturationPressureFromEmptyBox,
                              .vaporDensity = vaporMolecules * toKgPerCubicMeter,
                              .liquidDensity = liquidMolecules * toKgPerCubicMeter,
                              .vaporMolecules = vaporMolecules,
                              .liquidMolecules = liquidMolecules,
                              .valleyDepth = split->second,
                              .cut = cut,
                              .logProbability = logProbability};
    };

    if (temperatureIndex == 0uz)
    {
      std::print(stream, "    vapor-liquid coexistence (equal-weight criterion)\n");
      std::print(stream,
                 "    temperature [K]    fugacity [Pa]        P_sat [Pa]           "
                 "rho_vap [kg/m^3]     rho_liq [kg/m^3]\n");
      std::print(stream,
                 "    -----------------------------------------------------------------"
                 "----------------------------------\n");
    }

    const std::optional<CoexistencePoint> point = solveCoexistence(logPi);
    if (!point.has_value())
    {
      std::print(coexistence,
                 "# {} [K]: no coexistence found (supercritical, pressure range does not bracket the\n"
                 "#   transition, or the macrostate range does not span both phases)\n",
                 temperature);
      std::print(stream, "    {:15.4f}    no coexistence found in the scanned pressure range\n", temperature);
      continue;
    }

    // Coexistence solves with one block left out, for the (jackknife) error bars. They are made
    // only where the isotherm errors are: at least three blocks, and the full estimate and every
    // replicate over all the macrostates. A replicate that has lost a link holds only its longest
    // connected run: it was solved all the same, and gave either no coexistence (dropped from the
    // error without a word) or that of a cut distribution. With fewer than three solutions the
    // error was printed as 0.0, as if the point were exact; it is 'nan' (null in the JSON) now.
    // The saturation pressure of a replicate is compared only when it is normalized as that of the
    // full estimate is: the empty-box and the ideal-gas reference differ by more than the scatter.
    std::vector<double> blockFugacities, blockPressures, blockVaporDensities, blockLiquidDensities;
    const bool hasSaturationPressure = point->saturationPressurePa.has_value();
    if (errorsAvailable)
    {
      for (std::size_t block = 0; block < availableBlocks; ++block)
      {
        const std::optional<CoexistencePoint> blockPoint = solveCoexistence(jackknifeLogPi[block]);
        if (!blockPoint.has_value()) continue;
        blockFugacities.push_back(blockPoint->fugacityPa);
        blockVaporDensities.push_back(blockPoint->vaporDensity);
        blockLiquidDensities.push_back(blockPoint->liquidDensity);
        if (hasSaturationPressure && blockPoint->saturationPressurePa.has_value() &&
            blockPoint->saturationPressureFromEmptyBox == point->saturationPressureFromEmptyBox)
        {
          blockPressures.push_back(blockPoint->saturationPressurePa.value());
        }
      }
    }
    const bool hasErrors = blockFugacities.size() >= 3uz;
    const bool hasPressureError = hasSaturationPressure && blockPressures.size() >= 3uz;
    const double fugacityError =
        hasErrors ? jackknifeErrorEstimate(blockFugacities, point->fugacityPa, availableBlocks) : 0.0;
    const double pressureError =
        hasPressureError ? jackknifeErrorEstimate(blockPressures, point->saturationPressurePa.value(), availableBlocks)
                         : 0.0;
    const double vaporDensityError =
        hasErrors ? jackknifeErrorEstimate(blockVaporDensities, point->vaporDensity, availableBlocks) : 0.0;
    const double liquidDensityError =
        hasErrors ? jackknifeErrorEstimate(blockLiquidDensities, point->liquidDensity, availableBlocks) : 0.0;
    // (the text 'nan' is written out: a not-a-number is not formatted reliably under -ffast-math)
    auto errorColumn = [](bool available, double value)
    { return available ? std::format("{: .6e}", value) : std::string(" nan"); };
    const std::string saturationPressureText =
        hasSaturationPressure ? std::format("{: .6e} {}", point->saturationPressurePa.value(),
                                            errorColumn(hasPressureError, pressureError))
                              : std::string(" nan nan");
    anyUnavailableSaturationPressure = anyUnavailableSaturationPressure || !hasSaturationPressure;
    anyUnavailableCoexistenceError =
        anyUnavailableCoexistenceError || !hasErrors || (hasSaturationPressure && !hasPressureError);

    anyApproximateNormalization =
        anyApproximateNormalization || (hasSaturationPressure && !point->saturationPressureFromEmptyBox);

    std::print(coexistence,
               "{:10.4f}   {: .6e} {}   {}   {: .6e} {}   {: .6e} {}   "
               "{: .6e} {: .6e}   {: .6e}   {}\n",
               temperature, point->fugacityPa, errorColumn(hasErrors, fugacityError), saturationPressureText,
               point->vaporDensity, errorColumn(hasErrors, vaporDensityError), point->liquidDensity,
               errorColumn(hasErrors, liquidDensityError), point->vaporMolecules,
               point->liquidMolecules, point->valleyDepth,
               point->saturationPressureFromEmptyBox ? 0 : (hasSaturationPressure ? 1 : 2));

    std::print(stream,
               "    {:15.4f}    {: .6e} ± {}   {}{}  {:9.4f} ± {}   "
               "{:9.4f} ± {}\n",
               temperature, point->fugacityPa,
               hasErrors ? std::format("{:.2e}", fugacityError) : std::format("{:>8}", "nan"),
               hasSaturationPressure
                   ? std::format("{: .6e} ± {}", point->saturationPressurePa.value(),
                                 hasPressureError ? std::format("{:.2e}", pressureError) : std::format("{:>8}", "nan"))
                   : std::format("{:>24}", "not available"),
               point->saturationPressureFromEmptyBox ? ' ' : (hasSaturationPressure ? '*' : '#'),
               point->vaporDensity,
               hasErrors ? std::format("{:7.4f}", vaporDensityError) : std::format("{:>7}", "nan"),
               point->liquidDensity,
               hasErrors ? std::format("{:7.4f}", liquidDensityError) : std::format("{:>7}", "nan"));

    // the coexistence molecule-number distribution (for inspection and finite-size scaling)
    std::ofstream distribution(std::format("output/vle_distribution_{}.parallel_tmmc.txt", temperature),
                               std::ios::trunc);
    std::print(distribution, "# Parallel TMMC: P(N) at coexistence, {} at {} [K]\n", frontComponent.name, temperature);
    std::print(distribution, "# coexistence fugacity {:.6e} [Pa], phase cut at N = {}\n", point->fugacityPa,
               minMacrostate + point->cut);
    std::print(distribution, "# column 1: N [molecules]\n");
    std::print(distribution, "# column 2: P(N) (normalized)\n");
    std::print(distribution, "# column 3: ln P(N)\n\n");
    const double logNormalization = logSumExpRange(point->logProbability, 0uz, point->logProbability.size());
    for (std::size_t index = 0; index < point->logProbability.size(); ++index)
    {
      if (point->logProbability[index] <= logZeroThreshold) continue;
      const double logNormalized = point->logProbability[index] - logNormalization;
      std::print(distribution, "{:6d}   {: .6e}   {: .6e}\n", minMacrostate + index, std::exp(logNormalized),
                 logNormalized);
    }

    nlohmann::json vleEntry;
    vleEntry["temperature"] = temperature;
    // (an error that is not available is null, as the saturation pressure without a normalization is)
    auto errorValue = [](bool available, double value) -> nlohmann::json
    {
      if (available) return value;
      return nullptr;
    };
    vleEntry["fugacity"] = point->fugacityPa;
    vleEntry["fugacityError"] = errorValue(hasErrors, fugacityError);
    if (hasSaturationPressure)
    {
      vleEntry["saturationPressure"] = point->saturationPressurePa.value();
      vleEntry["saturationPressureError"] = errorValue(hasPressureError, pressureError);
    }
    else
    {
      vleEntry["saturationPressure"] = nullptr;
      vleEntry["saturationPressureError"] = nullptr;
    }
    vleEntry["vaporDensity"] = point->vaporDensity;
    vleEntry["vaporDensityError"] = errorValue(hasErrors, vaporDensityError);
    vleEntry["liquidDensity"] = point->liquidDensity;
    vleEntry["liquidDensityError"] = errorValue(hasErrors, liquidDensityError);
    vleEntry["valleyDepth"] = point->valleyDepth;
    vleEntry["saturationPressureNormalization"] =
        point->saturationPressureFromEmptyBox ? "empty-box"
                                              : (hasSaturationPressure ? "ideal-gas reference" : "unavailable");
    outputJson["output"]["tmmc"]["vaporLiquidEquilibrium"].push_back(vleEntry);
  }

  if (doVLE)
  {
    std::print(stream, "\n");
    if (anyApproximateNormalization)
    {
      std::print(stream, "    (* saturation pressure normalized approximately by an ideal-gas reference at the\n");
      std::print(stream, "       dilute end of the pressure range; the empty-box state N = 0 was never sampled -\n");
      std::print(stream, "       set 'MacroStateMinimumNumberOfMolecules' to 0 for the exact normalization)\n");
    }
    if (anyUnavailableSaturationPressure)
    {
      std::print(stream, "    (# no saturation pressure: the macrostate range starts above the vapor, or above the\n");
      std::print(stream, "       loading at the dilute end of the pressure range, so no state of known pressure is in\n");
      std::print(stream, "       reach; set 'MacroStateMinimumNumberOfMolecules' to 0. The coexistence fugacity and\n");
      std::print(stream, "       densities do not depend on it)\n");
    }
    if (anyUnavailableCoexistenceError)
    {
      std::print(stream, "    (nan: no error estimate. It takes three solutions with one block of the production left\n");
      std::print(stream, "       out, each over all the macrostates and, for the saturation pressure, normalized as\n");
      std::print(stream, "       the full estimate is)\n");
    }
    std::print(stream, "    coexistence written to output/vle_coexistence.parallel_tmmc.txt\n");
    std::print(stream, "    coexistence P(N) written to output/vle_distribution_{{T}}.parallel_tmmc.txt\n\n");
  }

  std::print(stream, "    ln Pi(N) written to tmmc/lnpi_{{T}}.parallel_tmmc.txt\n");
  std::print(stream, "    equilibrium isotherms written to tmmc/equilibrium_isotherm_{{T}}.parallel_tmmc.txt\n");
  std::print(stream, "    adsorption/desorption branches (hysteresis loop) written to\n");
  std::print(stream,
             "    tmmc/adsorption_isotherm_{{T}}.parallel_tmmc.txt and "
             "tmmc/desorption_isotherm_{{T}}.parallel_tmmc.txt\n");
  if (computeBET && front.framework.has_value())
  {
    std::print(stream, "    BET plots written to tmmc/bet_{{branch}}_{{T}}.parallel_tmmc.txt\n");
  }
  std::print(stream, "\n\n");
  std::flush(stream);

  std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
  totalAnalysisTime += (t2 - t1);
}

void ParallelTMMC::writeWalkerFinalReports(std::vector<RunningEnergy>& recomputed)
{
  for (std::size_t walkerId = 0; walkerId < systems.size(); ++walkerId)
  {
    System& system = systems[walkerId];
    std::ostream walkerStream(walkerStreams[walkerId].rdbuf());

    std::print(walkerStream, "\n");
    std::print(walkerStream, "========================================================================================================================\n");
    std::print(walkerStream, "                             Simulation finished!\n");
    std::print(walkerStream, "========================================================================================================================\n");
    std::print(walkerStream, "\n");

    std::string status_line = std::format("Final state after {} cycles\n", stepsPerWalker[walkerId] / numberOfStepsPerCycle);
    std::print(walkerStream, "{}", system.writeProductionStatusReportMC(status_line));

    const RunningEnergy drift = system.runningEnergies - recomputed[walkerId];
    walkerStream << system.runningEnergies.printMCDiff(recomputed[walkerId]);
    std::print(walkerStream, "\n\n");

    std::print(walkerStream, "Monte-Carlo moves statistics\n");
    std::print(walkerStream, "========================================================================================================================\n\n");
    std::print(walkerStream, "{}", system.writeMCMoveStatistics());

    std::print(walkerStream, "Production run CPU timings of the MC moves of this walker\n");
    std::print(walkerStream, "========================================================================================================================\n\n");
    for (std::size_t componentId{0}; const Component& component : system.components)
    {
      std::print(walkerStream, "{}",
                 component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));
      ++componentId;
    }
    std::print(walkerStream, "{}", system.mc_moves_cputime.writeMCMoveCPUTimeStatistics());
    std::print(walkerStream, "\n\n");

    // under the fixed macrostate bias the direct averages are flat-histogram
    // averages, not grand-canonical ones; they are reported as diagnostics only
    std::print(walkerStream, "NOTE: the walker samples under the fixed macrostate bias; the\n");
    std::print(walkerStream, "      averages below are biased flat-histogram averages (diagnostics only).\n");
    std::print(walkerStream, "      The physical results are in the combined analysis files.\n\n");
    std::print(
        walkerStream, "{}",
        system.averageEnergies.writeAveragesStatistics(system.hasExternalField, system.framework, system.components, system.usesMBX()));
    if (!(system.framework.has_value() && !system.framework->hasMobileAtoms()))
    {
      std::print(walkerStream, "{}", system.averagePressure.writeAveragesStatistics());
    }
    std::print(walkerStream, "{}",
               system.averageLoadings.writeAveragesStatistics(
                   system.components, system.frameworkMass(),
                   system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));
    std::flush(walkerStream);

    // final flush of the analysis-property files (cycle 0 bypasses the 'writeEvery' gate)
    writeWalkerAnalysisOutputs(system, walkerId, 0uz);

    // final flush of the time-evolution files: the total cycle count is rounded up to a multiple
    // of the writer's own 'writeEvery' so its gate passes and all collected samples are written
    if (system.propertyNumberOfMoleculesEvolution.has_value() &&
        system.propertyNumberOfMoleculesEvolution->writeEvery.value_or(0uz) > 0uz)
    {
      const std::size_t writeEvery = system.propertyNumberOfMoleculesEvolution->writeEvery.value();
      system.propertyNumberOfMoleculesEvolution->writeOutput(
          walkerId, ((absoluteCycleOffset + writeEvery - 1uz) / writeEvery) * writeEvery);
    }
    if (system.propertyVolumeEvolution.has_value() && system.propertyVolumeEvolution->writeEvery.value_or(0uz) > 0uz)
    {
      const std::size_t writeEvery = system.propertyVolumeEvolution->writeEvery.value();
      system.propertyVolumeEvolution->writeOutput(walkerId,
                                                  ((absoluteCycleOffset + writeEvery - 1uz) / writeEvery) * writeEvery);
    }

    // per-walker json statistics
    walkerJsons[walkerId]["output"]["runningEnergies"] = system.runningEnergies.jsonMC();
    walkerJsons[walkerId]["output"]["recomputedEnergies"] = recomputed[walkerId].jsonMC();
    walkerJsons[walkerId]["output"]["drift"] = drift.jsonMC();
    walkerJsons[walkerId]["output"]["MCMoveStatistics"]["system"] = system.jsonMCMoveStatistics();
    walkerJsons[walkerId]["output"]["cpuTimings"]["system"] =
        system.mc_moves_cputime.jsonSystemMCMoveCPUTimeStatistics();
    for (const Component& component : system.components)
    {
      walkerJsons[walkerId]["output"]["cpuTimings"][component.name] =
          component.mc_moves_cputime.jsonComponentMCMoveCPUTimeStatistics();
    }
    walkerJsons[walkerId]["properties"]["averageEnergies"] =
        system.averageEnergies.jsonAveragesStatistics(system.hasExternalField, system.framework, system.components);
    walkerJsons[walkerId]["properties"]["averagePressure"] = system.averagePressure.jsonAveragesStatistics();
    walkerJsons[walkerId]["properties"]["averageLoadings"] = system.averageLoadings.jsonAveragesStatistics(
        system.components, system.frameworkMass(),
        system.framework.transform([](const Framework& f) { return f.numberOfUnitCells; }));

    std::ofstream json(walkerJsonFileNames[walkerId]);
    json << walkerJsons[walkerId].dump(4);
  }
}

void ParallelTMMC::writeBinaryRestartFile(std::size_t cyclesCompleted) noexcept
{
  cyclesCompletedThisStage = cyclesCompleted;

  for (auto& system : systems) WalkerEwaldWorkspace::clearTrialBuffers(system);
  for (auto* group : {&helpers, &equilibrationHelpers})
    for (auto& helper : *group) WalkerEwaldWorkspace::clearTrialBuffers(helper.system);
  for (auto& states : overlapStates)
    for (auto& state : states)
      if (state) WalkerEwaldWorkspace::clearTrialBuffers(*state);
  ::writeBinaryRestartFile(*this);
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const ParallelTMMC& ptmmc)
{
  archive << ptmmc.versionNumber;

  archive << ptmmc.random;

  archive << ptmmc.numberOfProductionCycles;
  archive << ptmmc.numberOfPreInitializationCycles;
  archive << ptmmc.numberOfInitializationCycles;
  archive << ptmmc.numberOfEquilibrationCycles;
  archive << ptmmc.automaticEquilibration;

  archive << ptmmc.printEvery;
  archive << ptmmc.optimizeMCMovesEvery;
  archive << ptmmc.rescaleWangLandauEvery;
  archive << ptmmc.writeBinaryRestartEvery;

  archive << ptmmc.numberOfBlocks;
  archive << ptmmc.betScoutMaximumCycles;

  archive << ptmmc.reweightingPressureRange;
  archive << ptmmc.reweightingNumberOfPressures;

  archive << ptmmc.simulationStage;
  archive << ptmmc.cyclesCompletedThisStage;

  archive << ptmmc.temperatures;
  archive << ptmmc.referencePressure;
  archive << ptmmc.numberOfTemperatures;
  archive << ptmmc.numberOfWindows;
  archive << ptmmc.numberOfWalkers;

  archive << ptmmc.minMacrostate;
  archive << ptmmc.maxMacrostate;
  archive << ptmmc.windowBoundaries;

  archive << ptmmc.systems;
  archive << ptmmc.randoms;

  archive << ptmmc.blockCollectionMatrices;
  archive << ptmmc.productionStartCollectionMatrices;
  archive << ptmmc.productionStartHistograms;

  archive << ptmmc.stepsPerWalker;
  archive << ptmmc.absoluteCycleOffset;

  archive << ptmmc.totalPreInitializationSimulationTime;
  archive << ptmmc.totalInitializationSimulationTime;
  archive << ptmmc.totalEquilibrationSimulationTime;
  archive << ptmmc.totalProductionSimulationTime;
  archive << ptmmc.totalAnalysisTime;
  archive << ptmmc.totalSimulationTime;

  // the BET auto-setup state (the scouts are not rerun on a restart)
  archive << ptmmc.computeBET;
  archive << ptmmc.autoReweightingPressureRange;
  archive << ptmmc.autoMacroStateMaximum;
  archive << ptmmc.nitrogenBETPressurePlan;
  archive << ptmmc.nitrogenBETFillingCeiling;

  // the JSON output of the run (its header and the initial conditions of the walkers), which a resumed run must not
  // rebuild from its mid-run state
  archive << ptmmc.outputJson.dump();
  {
    std::vector<std::string> jsons;
    for (const nlohmann::json& json : ptmmc.walkerJsons) jsons.push_back(json.dump());
    archive << jsons;
  }

  archive << ptmmc.wangLandauTarget;
  archive << ptmmc.equilibrationWangLandauSteps;

  archive << ptmmc.requiredWindowCrossings;
  archive << ptmmc.windowTestCycles;
  archive << ptmmc.windowTravelTests.size();
  for (const WindowTravelTest& test : ptmmc.windowTravelTests)
  {
    archive << test.biasHeld;
    archive << test.passed;
    archive << test.lastEnd;
    archive << test.crossings;
    archive << test.cycles;
    archive << test.testCycles;
    archive << test.failedTests;
    archive << test.pooledBias;
    archive << test.refining;
    archive << test.explorationAttempts;
    archive << test.heldSamples;
    archive << test.maxUp;
    archive << test.maxDown;
    archive << test.refinementStart;
    archive << test.batchCycle;
    archive << test.batchMembers;
    archive << test.batchTotals;
    archive << test.recoveryLink;
    archive << test.localMaxUp;
    archive << test.localMaxDown;
    archive << test.batchCounts;
    archive << test.batchDuration;
    archive << test.batchDisagreed;
    archive << test.localReferencesAdjusted;
    archive << test.lastCoverageCorrection;
    archive << test.bestCoverage;
    archive << test.lastCoverageProgress;
    archive << test.localAttemptStart;
    archive << test.recenteredWeakLinks;
    archive << test.squares << test.localSquares << test.savedBias << test.stabilityTotals;
    archive << test.stabilityCycle << test.stableIntervals;
    archive << test.coverageTrials;
    archive << test.failedSamples << test.failedCrossings << test.travelWait << test.testHelpers
            << test.helperCrossings << test.helperWalkers;
  }

  archive << ptmmc.automaticWindows;
  archive << ptmmc.automaticProduction;
  archive << ptmmc.minimumWalkersPerWindow;
  archive << ptmmc.swapEvery;
  archive << ptmmc.targetRelativeLoadingError;
  archive << ptmmc.targetRelativeBETAreaError;
  archive << ptmmc.optimizeLambda;
  archive << ptmmc.activeWalkers;
  archive << ptmmc.productionConverged;
  archive << ptmmc.exchangeAttempts;
  archive << ptmmc.exchangeAccepted;
  archive << ptmmc.productionTravel.size();
  for (const auto& test : ptmmc.productionTravel)
  {
    archive << test.lastEnd;
    archive << test.crossings;
  }

  archive << ptmmc.adaptiveWalkers;
  archive << ptmmc.numberOfThreads;
  archive << ptmmc.helperSteps;
  archive << ptmmc.helperWarmupSteps;
  archive << ptmmc.helperTargets;
  archive << ptmmc.helperBlocks;
  archive << ptmmc.helperHistograms;
  archive << ptmmc.helpers.size();
  for (const auto& helper : ptmmc.helpers)
  {
    archive << helper.slot;
    archive << helper.target;
    archive << helper.series;
    archive << helper.travel.lastEnd;
    archive << helper.travel.crossings;
    archive << helper.travel.cycles;
    archive << helper.travel.passed;
    archive << helper.rng;
    archive << helper.system;
  }

  archive << ptmmc.fractionalIdentityExchangeFraction;
  archive << ptmmc.adaptiveCeiling;
  archive << ptmmc.denseScoutDone;
  archive << ptmmc.ceilingFloor;
  archive << ptmmc.ceilingLimit;
  archive << ptmmc.previousCeilingProposal;
  archive << ptmmc.sharedBias;
  archive << ptmmc.previousSharedIncrements;
  archive << ptmmc.previousSharedMass;
  archive << ptmmc.stableCeilingSince;
  archive << ptmmc.stableCeilingChecks;
  archive << ptmmc.ceilingFinalized;
  archive << ptmmc.hybridTM;
  archive << ptmmc.vaporRoot;
  archive << ptmmc.lastCeilingProbability;
  archive << ptmmc.lastCeilingMass;
  archive << ptmmc.unsafeCeilingChecks;
  archive << ptmmc.productionRangeInsufficient;
  archive << ptmmc.equilibrationExchangeAttempts;
  archive << ptmmc.equilibrationExchangeAccepted;
  if (!ptmmc.systems.empty() && !ptmmc.systems.front().tmmc.directCBMC.empty())
    archive << ptmmc.combinePathways << ptmmc.directWeights;
  archive << ptmmc.localFugacity;
  archive << ptmmc.localFugacityRefinement;
  archive << ptmmc.refinementTolerances.linkDrift;
  archive << ptmmc.refinementTolerances.windowDrift;
  archive << ptmmc.refinementTolerances.biasChange;
  archive << ptmmc.seedProbes.size();
  for (const auto& probe : ptmmc.seedProbes) archive << probe.pressure << probe.moleculesPerCell;
  archive << ptmmc.equilibrationHelpers.size();
  for (const auto& helper : ptmmc.equilibrationHelpers)
  {
    archive << helper.slot << helper.target << helper.rng << helper.system;
    archive << helper.tested << helper.crossed << helper.travel.biasHeld << helper.travel.lastEnd;
  }
  archive << ptmmc.overlapStates.size();
  for (const auto& states : ptmmc.overlapStates)
    for (const auto& state : states)
    {
      archive << state.has_value();
      if (state) archive << *state;
    }
  archive << ptmmc.retainedLinks.size();
  for (const auto& links : ptmmc.retainedLinks)
  {
    archive << links.size();
    for (const auto& [counts, supportPerTrial] : links)
      archive << counts.up << counts.down << counts.forwardTotal << counts.reverseTotal << counts.maxUp
              << counts.maxDown << counts.fugacityRatio << counts.upSquares << counts.downSquares << supportPerTrial;
  }
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, ParallelTMMC& ptmmc)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber < 1 || versionNumber > ptmmc.versionNumber)
    throw std::runtime_error(std::format("ParallelTMMC restart format {} is incompatible with format {}.",
                                         versionNumber, ptmmc.versionNumber));

  archive >> ptmmc.random;

  archive >> ptmmc.numberOfProductionCycles;
  archive >> ptmmc.numberOfPreInitializationCycles;
  archive >> ptmmc.numberOfInitializationCycles;
  archive >> ptmmc.numberOfEquilibrationCycles;
  ptmmc.automaticEquilibration = false;
  if (versionNumber != 1) archive >> ptmmc.automaticEquilibration;

  archive >> ptmmc.printEvery;
  archive >> ptmmc.optimizeMCMovesEvery;
  archive >> ptmmc.rescaleWangLandauEvery;
  archive >> ptmmc.writeBinaryRestartEvery;

  archive >> ptmmc.numberOfBlocks;
  archive >> ptmmc.betScoutMaximumCycles;

  archive >> ptmmc.reweightingPressureRange;
  archive >> ptmmc.reweightingNumberOfPressures;

  archive >> ptmmc.simulationStage;
  archive >> ptmmc.cyclesCompletedThisStage;

  archive >> ptmmc.temperatures;
  archive >> ptmmc.referencePressure;
  archive >> ptmmc.numberOfTemperatures;
  archive >> ptmmc.numberOfWindows;
  archive >> ptmmc.numberOfWalkers;

  archive >> ptmmc.minMacrostate;
  archive >> ptmmc.maxMacrostate;
  archive >> ptmmc.windowBoundaries;

  archive >> ptmmc.systems;
  archive >> ptmmc.randoms;

  archive >> ptmmc.blockCollectionMatrices;
  archive >> ptmmc.productionStartCollectionMatrices;
  archive >> ptmmc.productionStartHistograms;

  if (versionNumber == 1)
  {
    // the test-insertion statistics of the removed Widom anchor: read past and dropped
    std::vector<std::vector<double>> weightSums;
    std::vector<std::vector<double>> weightSquaredSums;
    std::vector<std::vector<std::size_t>> insertions;
    archive >> weightSums;
    archive >> weightSquaredSums;
    archive >> insertions;
  }

  archive >> ptmmc.stepsPerWalker;
  archive >> ptmmc.absoluteCycleOffset;

  archive >> ptmmc.totalPreInitializationSimulationTime;
  archive >> ptmmc.totalInitializationSimulationTime;
  archive >> ptmmc.totalEquilibrationSimulationTime;
  archive >> ptmmc.totalProductionSimulationTime;
  archive >> ptmmc.totalAnalysisTime;
  archive >> ptmmc.totalSimulationTime;

  archive >> ptmmc.computeBET;
  archive >> ptmmc.autoReweightingPressureRange;
  archive >> ptmmc.autoMacroStateMaximum;
  archive >> ptmmc.nitrogenBETPressurePlan;
  archive >> ptmmc.nitrogenBETFillingCeiling;
  if (versionNumber == 1)
  {
    std::vector<std::vector<std::vector<double>>> blockWeightSums;
    std::vector<std::vector<std::vector<std::size_t>>> blockInsertions;
    archive >> blockWeightSums;
    archive >> blockInsertions;
  }
  std::string json;
  archive >> json;
  ptmmc.outputJson = nlohmann::json::parse(json);
  std::vector<std::string> jsons;
  archive >> jsons;
  ptmmc.walkerJsons.clear();
  for (const std::string& walkerJson : jsons) ptmmc.walkerJsons.push_back(nlohmann::json::parse(walkerJson));

  ptmmc.windowTravelTests.clear();
  ptmmc.productionTravel.clear();
  ptmmc.helpers.clear();
  ptmmc.equilibrationHelpers.clear();
  ptmmc.retainedLinks.clear();
  if (versionNumber == 1)
  {
    // RASPA 3.1.0 used fixed windows and run lengths. Keep the input's
    // Wang-Landau warning threshold, but discard any adaptive state.
    ptmmc.equilibrationWangLandauSteps.clear();
    ptmmc.automaticWindows = ptmmc.automaticProduction = false;
    ptmmc.minimumWalkersPerWindow = 1uz;
    ptmmc.swapEvery = 0uz;
    ptmmc.targetRelativeLoadingError = 0.01;
    ptmmc.targetRelativeBETAreaError.reset();
    ptmmc.optimizeLambda = ptmmc.adaptiveWalkers = false;
    ptmmc.activeWalkers.clear();
    ptmmc.productionConverged = ptmmc.productionRangeInsufficient = false;
    ptmmc.exchangeAttempts = ptmmc.exchangeAccepted = 0uz;
    ptmmc.equilibrationExchangeAttempts = ptmmc.equilibrationExchangeAccepted = 0uz;
    ptmmc.helperSteps = ptmmc.helperWarmupSteps = 0uz;
    ptmmc.helperTargets.clear();
    ptmmc.helperBlocks.clear();
    ptmmc.helperHistograms.clear();
    ptmmc.fractionalIdentityExchangeFraction = 0.0;
    ptmmc.adaptiveCeiling = ptmmc.denseScoutDone = ptmmc.ceilingFinalized = false;
    ptmmc.ceilingFloor = ptmmc.ceilingLimit = ptmmc.previousCeilingProposal = 0uz;
    ptmmc.stableCeilingSince = ptmmc.stableCeilingChecks = ptmmc.unsafeCeilingChecks = 0uz;
    ptmmc.lastCeilingProbability = -1.0;
    ptmmc.lastCeilingMass = 0.0;
    ptmmc.sharedBias = ptmmc.hybridTM = ptmmc.vaporRoot = false;
    ptmmc.previousSharedIncrements.clear();
    ptmmc.previousSharedMass.clear();
    ptmmc.combinePathways = false;
    ptmmc.directWeights.clear();
    ptmmc.localFugacity = ptmmc.localFugacityRefinement = false;
    ptmmc.refinementTolerances = {};
    ptmmc.seedProbes.clear();
  }
  else
  {
    archive >> ptmmc.wangLandauTarget;
    archive >> ptmmc.equilibrationWangLandauSteps;
    archive >> ptmmc.requiredWindowCrossings;
    archive >> ptmmc.windowTestCycles;
    std::size_t numberOfTests{};
    archive >> numberOfTests;
    if (numberOfTests > ptmmc.numberOfWalkers)
      throw std::runtime_error("ParallelTMMC: invalid window test count in restart");
    ptmmc.windowTravelTests.resize(numberOfTests);
    for (WindowTravelTest& test : ptmmc.windowTravelTests)
    {
      archive >> test.biasHeld;
      archive >> test.passed;
      archive >> test.lastEnd;
      archive >> test.crossings;
      archive >> test.cycles;
      archive >> test.testCycles;
      archive >> test.failedTests;
      archive >> test.pooledBias;
      archive >> test.refining;
      archive >> test.explorationAttempts;
      archive >> test.heldSamples;
      archive >> test.maxUp;
      archive >> test.maxDown;
      archive >> test.refinementStart;
      archive >> test.batchCycle;
      archive >> test.batchMembers;
      archive >> test.batchTotals;
      archive >> test.recoveryLink;
      archive >> test.localMaxUp;
      archive >> test.localMaxDown;
      archive >> test.batchCounts;
      archive >> test.batchDuration;
      archive >> test.batchDisagreed;
      archive >> test.localReferencesAdjusted;
      archive >> test.lastCoverageCorrection;
      archive >> test.bestCoverage;
      archive >> test.lastCoverageProgress;
      archive >> test.localAttemptStart;
      archive >> test.recenteredWeakLinks;
      archive >> test.squares >> test.localSquares >> test.savedBias >> test.stabilityTotals;
      archive >> test.stabilityCycle >> test.stableIntervals;
      archive >> test.coverageTrials;
      archive >> test.failedSamples >> test.failedCrossings >> test.travelWait >> test.testHelpers >>
          test.helperCrossings >> test.helperWalkers;
    }

    archive >> ptmmc.automaticWindows;
    archive >> ptmmc.automaticProduction;
    archive >> ptmmc.minimumWalkersPerWindow;
    archive >> ptmmc.swapEvery;
    archive >> ptmmc.targetRelativeLoadingError;
    archive >> ptmmc.targetRelativeBETAreaError;
    if (!validProductionTargets(ptmmc.targetRelativeLoadingError, ptmmc.targetRelativeBETAreaError) ||
        (ptmmc.targetRelativeBETAreaError &&
         (!ptmmc.automaticProduction || !ptmmc.computeBET || ptmmc.systems.empty() ||
          !ptmmc.systems.front().framework || !ptmmc.numberOfBlocks ||
          ptmmc.numberOfProductionCycles / ptmmc.numberOfBlocks < 2uz ||
          (!ptmmc.targetRelativeLoadingError && ptmmc.numberOfTemperatures > 1uz))))
      throw std::runtime_error("ParallelTMMC: invalid production targets in restart");
    archive >> ptmmc.optimizeLambda;
    archive >> ptmmc.activeWalkers;
    archive >> ptmmc.productionConverged;
    archive >> ptmmc.exchangeAttempts;
    archive >> ptmmc.exchangeAccepted;
    std::size_t productionCount{};
    archive >> productionCount;
    if ((productionCount != 0uz && productionCount != ptmmc.numberOfWalkers) || ptmmc.minimumWalkersPerWindow == 0uz ||
        ptmmc.numberOfTemperatures * ptmmc.walkersPerTemperature() != ptmmc.systems.size() ||
        ptmmc.numberOfWalkers != ptmmc.systems.size() ||
        (ptmmc.automaticProduction && ptmmc.simulationStage == ParallelTMMC::SimulationStage::Production &&
         (ptmmc.activeWalkers.size() != productionCount || productionCount != ptmmc.numberOfWalkers)))
      throw std::runtime_error("ParallelTMMC: inconsistent walker layout in restart");
    ptmmc.productionTravel.resize(productionCount);
    for (auto& test : ptmmc.productionTravel)
    {
      test.biasHeld = true;
      archive >> test.lastEnd;
      archive >> test.crossings;
    }

    archive >> ptmmc.adaptiveWalkers;
    std::size_t savedThreads{};
    archive >> savedThreads;
    // A restart may be scheduled on fewer cores than the original job.
    if (!ptmmc.numberOfThreads) ptmmc.numberOfThreads = savedThreads;
    archive >> ptmmc.helperSteps;
    archive >> ptmmc.helperWarmupSteps;
    archive >> ptmmc.helperTargets;
    archive >> ptmmc.helperBlocks;
    archive >> ptmmc.helperHistograms;
    std::size_t helperCount{};
    archive >> helperCount;
    if (helperCount > ptmmc.numberOfWalkers || ptmmc.helperBlocks.size() != ptmmc.helperTargets.size() ||
        (!ptmmc.helperHistograms.empty() && ptmmc.helperHistograms.size() != ptmmc.numberOfWalkers))
      throw std::runtime_error("ParallelTMMC: inconsistent helper layout in restart");
    for (std::size_t i = 0; i < ptmmc.helperBlocks.size(); ++i)
    {
      const auto id = ptmmc.helperTargets[i];
      if (id >= ptmmc.helperHistograms.size() || ptmmc.helperBlocks[i].empty())
        throw std::runtime_error("ParallelTMMC: invalid supplemental blocks in restart");
      const auto& m = ptmmc.systems[id].tmmc;
      for (const auto& rows : ptmmc.helperBlocks[i])
        if (rows.size() != productionRowCount(m))
          throw std::runtime_error("ParallelTMMC: invalid supplemental rows in restart");
    }
    for (std::size_t id = 0; id < ptmmc.helperHistograms.size(); ++id)
    {
      const auto& hist = ptmmc.helperHistograms[id];
      if (!hist.empty() && hist.size() != ptmmc.systems[id].tmmc.histogram.size())
        throw std::runtime_error("ParallelTMMC: invalid supplemental histogram in restart");
    }
    ptmmc.helpers.resize(helperCount);
    auto occupied = ptmmc.activeWalkers;
    for (auto& helper : ptmmc.helpers)
    {
      archive >> helper.slot;
      archive >> helper.target;
      archive >> helper.series;
      helper.travel.biasHeld = true;
      archive >> helper.travel.lastEnd;
      archive >> helper.travel.crossings;
      archive >> helper.travel.cycles;
      archive >> helper.travel.passed;
      archive >> helper.rng;
      archive >> helper.system;
      if (!ptmmc.automaticProduction || !ptmmc.adaptiveWalkers ||
          ptmmc.simulationStage != ParallelTMMC::SimulationStage::Production ||
          helper.slot >= occupied.size() || helper.target >= occupied.size() || occupied[helper.slot] ||
          !ptmmc.activeWalkers[helper.target] || helper.series > ptmmc.helperTargets.size() ||
          (helper.series && (!helper.travel.passed || ptmmc.helperTargets[helper.series - 1uz] != helper.target)) ||
          helper.slot / ptmmc.walkersPerTemperature() != helper.target / ptmmc.walkersPerTemperature())
        throw std::runtime_error("ParallelTMMC: invalid helper assignment in restart");
      occupied[helper.slot] = 1uz;
      const auto& m = helper.system.tmmc;
      const auto& parent = ptmmc.systems[helper.target].tmmc;
      if (m.minMacrostate != parent.minMacrostate || m.maxMacrostate != parent.maxMacrostate ||
          !m.wangLandauBiasIsFixed() || m.bias != parent.bias || m.lambdaGrid != parent.lambdaGrid ||
          m.localFugacityRatio != parent.localFugacityRatio ||
          m.directLocalFugacityRatio != parent.directLocalFugacityRatio ||
          m.localDirectCBMC.size() != parent.localDirectCBMC.size() || m.cmatrix.size() != parent.cmatrix.size() ||
          m.histogram.size() != parent.histogram.size() || m.lambdaAttempts.size() != parent.lambdaAttempts.size() ||
          m.directCBMC.size() != parent.directCBMC.size())
        throw std::runtime_error("ParallelTMMC: incompatible helper window in restart");
    }

    archive >> ptmmc.fractionalIdentityExchangeFraction;
    archive >> ptmmc.adaptiveCeiling;
    archive >> ptmmc.denseScoutDone;
    archive >> ptmmc.ceilingFloor;
    archive >> ptmmc.ceilingLimit;
    archive >> ptmmc.previousCeilingProposal;
    if (ptmmc.adaptiveCeiling && (!ptmmc.nitrogenBETFillingCeiling || !ptmmc.nitrogenBETPressurePlan ||
        ptmmc.numberOfTemperatures != 1uz || ptmmc.ceilingLimit < ptmmc.maxMacrostate ||
        ptmmc.ceilingFloor > ptmmc.maxMacrostate))
      throw std::runtime_error("ParallelTMMC: invalid adaptive ceiling in restart");

    archive >> ptmmc.sharedBias;
    archive >> ptmmc.previousSharedIncrements;
    if (ptmmc.sharedBias && (!ptmmc.automaticWindows || !ptmmc.automaticEquilibration ||
                             ptmmc.minimumWalkersPerWindow != 1uz ||
                             (!ptmmc.previousSharedIncrements.empty() &&
                              ptmmc.previousSharedIncrements.size() != ptmmc.numberOfTemperatures)))
      throw std::runtime_error("ParallelTMMC: invalid shared bias restart");

    archive >> ptmmc.previousSharedMass;
    archive >> ptmmc.stableCeilingSince;
    archive >> ptmmc.stableCeilingChecks;
    archive >> ptmmc.ceilingFinalized;
    if ((!ptmmc.previousSharedMass.empty() && ptmmc.previousSharedMass.size() != ptmmc.numberOfTemperatures) ||
        (ptmmc.ceilingFinalized && !(ptmmc.sharedBias && ptmmc.adaptiveCeiling)))
      throw std::runtime_error("ParallelTMMC: invalid pooled sampling history in restart");

    archive >> ptmmc.hybridTM;
    archive >> ptmmc.vaporRoot;
    archive >> ptmmc.lastCeilingProbability;
    archive >> ptmmc.lastCeilingMass;
    archive >> ptmmc.unsafeCeilingChecks;
    archive >> ptmmc.productionRangeInsufficient;
    archive >> ptmmc.equilibrationExchangeAttempts;
    archive >> ptmmc.equilibrationExchangeAccepted;
    if (ptmmc.hybridTM && !ptmmc.sharedBias)
      throw std::runtime_error("ParallelTMMC: invalid HybridTM restart");
    for (std::size_t id = 0; id < ptmmc.windowTravelTests.size(); ++id)
    {
      const auto& test = ptmmc.windowTravelTests[id];
      if (!test.batchTotals.empty() || !test.batchCounts.empty() || test.recoveryLink || !test.recenteredWeakLinks.empty())
      {
        if (id >= ptmmc.systems.size()) throw std::runtime_error("ParallelTMMC: missing refinement walker");
        const auto links = ptmmc.systems[id].tmmc.numberOfChainStates() - 1uz;
        if ((!test.recenteredWeakLinks.empty() && test.recenteredWeakLinks.size() != links) ||
            (!test.batchTotals.empty() && test.batchTotals.size() != linkFields * links) ||
            (!test.batchCounts.empty() &&
             (test.batchCounts.size() != linkFields * links || test.batchTotals.empty() || !test.batchDuration)) ||
            (test.recoveryLink && *test.recoveryLink >= links))
          throw std::runtime_error("ParallelTMMC: invalid refinement history");
      }
      const auto states = ptmmc.systems.at(id).tmmc.numberOfChainStates();
      if ((!test.squares.empty() && (test.squares.size() != states || test.maxUp.size() != states)) ||
          (!test.localSquares.empty() && (test.localSquares.size() != states || test.localMaxUp.size() != states)) ||
          (!test.savedBias.empty() && (test.savedBias.size() != states || !test.refining || test.biasHeld ||
                                       test.stabilityTotals.size() != linkFields * (states - 1uz))) ||
          (test.savedBias.empty() && (!test.stabilityTotals.empty() || test.stableIntervals)) ||
          (!test.coverageTrials.empty() && ((test.savedBias.empty() && !test.biasHeld) ||
                                            test.coverageTrials.size() != 2uz * (states - 1uz))) ||
          test.stableIntervals > 2uz)
        throw std::runtime_error("ParallelTMMC: invalid bias stability or moments in restart");
      if (test.localMaxUp.size() != test.localMaxDown.size() ||
          (!test.localMaxUp.empty() && (id >= ptmmc.systems.size() ||
                                        test.localMaxUp.size() != ptmmc.systems[id].tmmc.cmatrix.size())) ||
          test.maxUp.size() != test.maxDown.size() ||
          (!test.maxUp.empty() && (id >= ptmmc.systems.size() ||
                                   test.maxUp.size() != ptmmc.systems[id].tmmc.cmatrix.size())))
        throw std::runtime_error("ParallelTMMC: invalid link support in restart");
    }

    ptmmc.combinePathways = false;
    ptmmc.directWeights.clear();
    if (!ptmmc.systems.empty() && !ptmmc.systems.front().tmmc.directCBMC.empty())
      archive >> ptmmc.combinePathways >> ptmmc.directWeights;
    const bool combining = ptmmc.combinePathways && ptmmc.simulationStage == ParallelTMMC::SimulationStage::Production;
    if (ptmmc.directWeights.size() != (combining ? ptmmc.numberOfTemperatures : 0uz))
      throw std::runtime_error("ParallelTMMC: missing or unexpected pathway weights in restart");
    for (const auto& weights : ptmmc.directWeights)
      if (weights.size() != ptmmc.maxMacrostate - ptmmc.minMacrostate ||
          !std::ranges::all_of(weights, [](double w) { return isFiniteValue(w) && w >= 0.0 && w <= 1.0; }))
        throw std::runtime_error("ParallelTMMC: invalid pathway weight in restart");
    archive >> ptmmc.localFugacity;
    archive >> ptmmc.localFugacityRefinement;
    archive >> ptmmc.refinementTolerances.linkDrift;
    archive >> ptmmc.refinementTolerances.windowDrift;
    archive >> ptmmc.refinementTolerances.biasChange;
    ptmmc.refinementTolerances.validate();
    if (ptmmc.localFugacityRefinement && !ptmmc.hybridTM)
      throw std::runtime_error("ParallelTMMC: local refinement requires HybridTM in restart");
    const bool localProduction =
        ptmmc.localFugacity && ptmmc.simulationStage == ParallelTMMC::SimulationStage::Production;
    for (std::size_t id = 0; id < ptmmc.systems.size(); ++id)
    {
      const auto& matrix = ptmmc.systems[id].tmmc;
      const bool measuring =
          ptmmc.combinePathways && ptmmc.simulationStage == ParallelTMMC::SimulationStage::Equilibration;
      if ((ptmmc.combinePathways && (!matrix.lambdaChain() || matrix.directCBMC.empty())) ||
          measuring != !matrix.directSquares.empty())
        throw std::runtime_error("ParallelTMMC: incompatible mixed pathway statistics in restart");
      const bool localRefining = ptmmc.localFugacityRefinement &&
                                 ptmmc.simulationStage == ParallelTMMC::SimulationStage::Equilibration &&
                                 id < ptmmc.windowTravelTests.size() && ptmmc.windowTravelTests[id].refining;
      if ((localProduction || localRefining) == matrix.localCMatrix.empty() ||
          matrix.localDirectCBMC.size() != (localProduction ? matrix.directCBMC.size() : 0uz) ||
          (localRefining && ptmmc.windowTravelTests[id].localMaxUp.size() != matrix.cmatrix.size()))
        throw std::runtime_error("ParallelTMMC: inconsistent local fugacity restart");
      if (id < ptmmc.windowTravelTests.size())
      {
        const auto& start = ptmmc.windowTravelTests[id].localAttemptStart;
        if (!start.empty() && (!localRefining || start.size() != matrix.lambdaAttempts.size()))
          throw std::runtime_error("ParallelTMMC: invalid local trial baseline");
        for (std::size_t j = 0; j < start.size(); ++j)
          if (!(start[j].x >= 0.0 && start[j].x <= matrix.lambdaAttempts[j].x && start[j].z >= 0.0 &&
                start[j].z <= matrix.lambdaAttempts[j].z))
            throw std::runtime_error("ParallelTMMC: inconsistent local trial counts");
      }
    }

    std::size_t count{};
    archive >> count;
    if (count > 3uz) throw std::runtime_error("ParallelTMMC: invalid seed probe count");
    if (localProduction)
      for (std::size_t t = 0; t < ptmmc.numberOfTemperatures; ++t) (void)productionLogRatios(ptmmc, t);
    ptmmc.seedProbes.resize(count);
    for (auto& probe : ptmmc.seedProbes)
    {
      archive >> probe.pressure >> probe.moleculesPerCell;
      if (!isFiniteValue(probe.pressure) || !isFiniteValue(probe.moleculesPerCell) ||
          !(probe.pressure > 0.0 && probe.moleculesPerCell > 0.0))
        throw std::runtime_error("ParallelTMMC: invalid seed probe");
    }
    archive >> count;
    if (count > ptmmc.systems.size() ||
        (count && (!ptmmc.hybridTM || !ptmmc.adaptiveWalkers ||
                   ptmmc.simulationStage != ParallelTMMC::SimulationStage::Equilibration ||
                   ptmmc.windowTravelTests.size() != ptmmc.systems.size())))
      throw std::runtime_error("ParallelTMMC: invalid equilibration helper count");
    std::vector<bool> equilibrationSlots(ptmmc.systems.size());
    ptmmc.equilibrationHelpers.resize(count);
    for (auto& helper : ptmmc.equilibrationHelpers)
    {
      archive >> helper.slot >> helper.target >> helper.rng >> helper.system;
      archive >> helper.tested >> helper.crossed >> helper.travel.biasHeld >> helper.travel.lastEnd;
      if (helper.slot >= equilibrationSlots.size() || helper.target >= equilibrationSlots.size() || equilibrationSlots[helper.slot] ||
          !qualifiedForParking(ptmmc, helper.slot) ||
          (ptmmc.windowTravelTests[helper.target].biasHeld && !helper.tested) ||
          helper.slot / ptmmc.walkersPerTemperature() != helper.target / ptmmc.walkersPerTemperature())
        throw std::runtime_error("ParallelTMMC: invalid equilibration helper assignment");
      equilibrationSlots[helper.slot] = true;
      const auto& m = helper.system.tmmc;
      const auto& owner = ptmmc.systems[helper.target].tmmc;
      const auto id = helper.system.tmmcComponent();
      if (!sameBounds(m, owner) || m.bias != owner.bias || m.lambdaGrid != owner.lambdaGrid ||
          m.directSquares.size() != owner.directSquares.size() || m.chainSquares.size() != owner.chainSquares.size() ||
          !m.localDirectCBMC.empty() || m.localFugacityRatio != owner.localFugacityRatio ||
          m.lambdaAttempts.size() != owner.lambdaAttempts.size() || m.directCBMC.size() != owner.directCBMC.size() ||
          m.localCMatrix.size() != owner.localCMatrix.size() ||
          m.chainIndex(helper.system.numberOfIntegerMoleculesPerComponent.at(id),
                       helper.system.components.at(id).lambdaGC.currentBin) == TransitionMatrix::outsideChain)
        throw std::runtime_error("ParallelTMMC: invalid equilibration helper state");
    }
    // Older checkpoints can lend a slot now needed by an exchange donor.
    // Helper increments were already merged at the checkpoint barrier.
    std::erase_if(ptmmc.equilibrationHelpers, [&](const auto& helper) { return !parkedWalker(ptmmc, helper.slot); });
    ptmmc.overlapStates.clear();
    archive >> count;
    if (count && (count != ptmmc.systems.size() || count != ptmmc.windowTravelTests.size()))
      throw std::runtime_error("ParallelTMMC: invalid overlap state count");
    ptmmc.overlapStates.resize(count);
    for (auto& states : ptmmc.overlapStates)
      for (auto& state : states)
      {
        bool present{};
        archive >> present;
        if (present) archive >> state.emplace();
      }
    archive >> count;
    if (count && (!ptmmc.hybridTM || count != ptmmc.numberOfTemperatures))
      throw std::runtime_error("ParallelTMMC: invalid retained link count");
    ptmmc.retainedLinks.resize(count);
    for (auto& links : ptmmc.retainedLinks)
    {
      archive >> count;
      // A contracted ceiling leaves the records above it, and so does a final one, whose limit is the range itself.
      // With that limit as the bound a state that was saved between such a cut and the end of the equilibration
      // could not be read: for CBMC of argon in FAU those of all four runs that were tried, after their ranges had
      // gone from 133-144 to 132 atoms. The widest range that a run can have had is the one that the pore volume
      // allows.
      const auto widest =
          std::max({ptmmc.maxMacrostate, ptmmc.ceilingLimit,
                    ptmmc.nitrogenBETFillingCeiling ? ptmmc.nitrogenBETFillingCeiling->gurvichCap : 0uz});
      if (count > (widest - ptmmc.minMacrostate) * ptmmc.systems.front().tmmc.lambdaBinCount())
        throw std::runtime_error("ParallelTMMC: invalid retained link count");
      links.assign(count, {});
      for (auto& [counts, supportPerTrial] : links)
        for (double* x : {&counts.up, &counts.down, &counts.forwardTotal, &counts.reverseTotal, &counts.maxUp,
                          &counts.maxDown, &counts.fugacityRatio, &counts.upSquares, &counts.downSquares,
                          &supportPerTrial})
        {
          archive >> *x;
          if (!isFiniteValue(*x) || *x < 0.0) throw std::runtime_error("ParallelTMMC: invalid retained link");
        }
    }
  }
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error("ParallelTMMC: error in binary restart\n");
  }

  if (ptmmc.simulationStage != ParallelTMMC::SimulationStage::Uninitialized)
  {
    for (const System& system : ptmmc.systems)
    {
      const auto& counts = system.numberOfIntegerMoleculesPerComponent;
      const auto id = system.tmmcComponent();
      if (id >= counts.size() || id >= system.components.size() ||
          system.tmmc.chainIndex(counts[id], system.components[id].lambdaGC.currentBin) == TransitionMatrix::outsideChain)
        throw std::runtime_error("ParallelTMMC checkpoint population is outside its archived walker window");
    }
  }
  ptmmc.restoreProductionEnds();
  return archive;
}
