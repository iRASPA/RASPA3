module;
#include <cstdio>

#include "../../raspa27_profile.hpp"

module cbmc_chain_cbmc;

import std;
import forcefield;

import double3;
import double3x3;
import randomnumbers;
import component;
import molecule;
import atom;
import running_energy;
import intra_molecular_potentials;
import cbmc_util;
import cbmc_results;
import cbmc_grow_context;
import cbmc_grow_step;
import cbmc_operators;
import cbmc_external_energy;
import cbmc_chain_common;

namespace
{
struct ChainPhaseTimes
{
  using Clock = std::chrono::steady_clock;
  std::size_t grow{}, retrace{};
  double proposals{}, weights{};
  ~ChainPhaseTimes()
  {
    if (grow || retrace)
      std::fprintf(stderr, "RASPA_CBMC_CHAIN_PROFILE grow_steps=%zu retrace_steps=%zu proposal_s=%.9f weights_s=%.9f\n",
                   grow, retrace, proposals, weights);
  }
};
thread_local ChainPhaseTimes chainTimes;

/// A non-overlapping trial direction of a step: its positions, its energies, and the logarithm of the torsion
/// Rosenbluth weight accumulated while generating it.
struct EvaluatedTrial
{
  std::span<const Atom> positions;
  CBMC::StepTrialEnergy energy;
  double logTorsionWeight;
};

// A batch lives through selection and placement. Its views refer either to a
// single uniform-orientation array or to the general operator's owned trials.
struct TrialBatch
{
  std::vector<Atom> orientations{};
  std::vector<CBMC::StepTrial> generated{};
  std::vector<std::span<const Atom>> positions{};
  std::vector<EvaluatedTrial> survivors{};
  bool firstSurvived{};

  void generate(RandomNumber& random, const CBMC::GrowContext& context, const Component& component,
                std::vector<Atom>& chainAtoms, const CBMC::GrowStep& step, bool retrace)
  {
    const auto count = context.settings.numberOfTrialDirections;
    positions.clear();
    survivors.clear();
    firstSurvived = false;
    generated.clear();
    positions.reserve(count);
    survivors.reserve(count);
    const auto width = step.nextBeads.size();
    if (step.kind == CBMC::GrowStep::Kind::PlaceSeedFragment && step.rigidBody && !step.previousBead &&
        step.rigidTilt.chiralCenters.empty() && width &&
        !(width == 2 && CBMC::rigidCO2TrialBatchEnabled(context.forceField, component)))
    {
      // No junction, relaxation or parity rejection. Draw exactly one rotation
      // per new direction. Direction zero of a retrace is the existing pose.
      if (count > orientations.max_size() / width) throw std::length_error("Rigid trial batch too large");
      orientations.resize(count * width);
      const double3 anchor = chainAtoms[step.currentBead].position;
      const double3 origin = component.atoms[step.currentBead].position;
      for (std::size_t i = 0; i < count; ++i)
      {
        auto trial = std::span(orientations).subspan(i * width, width);
        for (std::size_t k = 0; k < width; ++k) trial[k] = chainAtoms[step.nextBeads[k]];
        if (!retrace || i)
        {
          const double3x3 rotation = random.randomRotationMatrix();
          for (std::size_t k = 0; k < width; ++k)
            trial[k].position = anchor + rotation * (component.atoms[step.nextBeads[k]].position - origin);
        }
        positions.push_back(trial);
      }
      return;
    }
    const auto generateStep = retrace ? CBMC::generateRetraceTrials : CBMC::generateGrowTrials;
    generated = generateStep(random, context.settings, context.beta, context.forceField, context.simulationBox,
                             component, chainAtoms, step, count);
    for (const auto& trial : generated) positions.push_back(trial.positions);
  }
};

thread_local TrialBatch trialBatch;

void evaluateTrials(const CBMC::GrowContext& context, const Component& component, const CBMC::GrowStep& step,
                    std::vector<Atom>& chainAtoms, TrialBatch& trials, const CBMC::StepTethers& tethersOfStep,
                    bool* oldGuestOverlap = nullptr)
{
  Raspa27Scope p27_cbmc_trial_generation_and_scoring("cbmc_trial_generation_and_scoring");
  const auto& trialSets = trials.positions;
  if (trialSets.empty()) return;
  const auto dead = [&](std::size_t i) { return !trials.generated.empty() && trials.generated[i].dead; };
  const auto accept = [&](std::size_t i, const CBMC::StepTrialEnergy& energy)
  {
    if (i == 0) trials.firstSurvived = true;
    trials.survivors.push_back(
        {trialSets[i], energy, trials.generated.empty() ? 0.0 : trials.generated[i].logTorsionWeight});
  };
  // Gather the shared background once for all directions around this anchor.
  thread_local Interactions::Neighbourhood neighbourhood{};
  thread_local Interactions::Neighbourhood frameworkNeighbourhood{};
  const bool rigidBatch = trialSets.size() >= 2 &&
                          CBMC::rigidCO2TrialEnergyBatchEnabled(context.forceField, component) &&
                          step.kind == CBMC::GrowStep::Kind::PlaceSeedFragment && step.rigidBody &&
                          step.nextBeads.size() + 1 == component.atoms.size() && step.rigidTilt.chiralCenters.empty() &&
                          context.crossLinkTethers.empty() && !step.nonBonded.external.hasNonBondedPairs();
  const bool deferred =
      rigidBatch && context.forceField.mbxCBMC.gpuReusePacking && context.forceField.mbxCBMC.gpuTrialEnergies;
  CBMC::GrowContext batchContext = context;
  if (!deferred)
  {
    CBMC::gatherNeighbourhood(context, neighbourhood, trialSets);
    batchContext.neighbourhood = &neighbourhood;
    if (CBMC::gatherFrameworkNeighbourhood(context, frameworkNeighbourhood, trialSets))
      batchContext.frameworkNeighbourhood = &frameworkNeighbourhood;
  }
  if (rigidBatch)
  {
    const auto batch =
        CBMC::scoreRigidCO2TrialBatch(batchContext, component, trialSets, false, oldGuestOverlap, deferred);
    for (std::size_t i = 0; i < batch.size(); ++i)
    {
      if (dead(i) || !batch[i]) continue;
      accept(i, {*batch[i], {}});
    }
    return;
  }

  for (std::size_t i = 0; i != trialSets.size(); ++i)
  {
    // a dead direction (every spin behind a chiral wall, see the torsion selection) is no trial at all
    if (dead(i)) continue;
    std::optional<CBMC::StepTrialEnergy> energy = CBMC::evaluateStepTrial(
        batchContext, component, step, chainAtoms, trialSets[i], tethersOfStep, i == 0 ? oldGuestOverlap : nullptr);
    if (energy) accept(i, *energy);
  }
}

struct StepWeight
{
  std::size_t selected;  ///< Index into the step's non-overlapping trials.
  double logWeight;      ///< Log of the step's Rosenbluth factor.
};

// The per-step Rosenbluth factor shared by grow and retrace,
//
//   w_torsion(selected) * sum_j exp(-beta u_j) / k * exp(-beta u_unsampled),
//
// with u_j the external energy of trial j plus the external-stage share of the step's intramolecular
// van der Waals and Coulomb pairs (the short-range pairs are weighted inside w_torsion, see
// GrowStep::NonBondedData) and k the number of trial directions. On the grow the selected trial is
// drawn with probability exp(-beta u_j) / sum; on the retrace it is trial 0, the old configuration.
// The selected trial's positions are left in 'chainAtoms'.
//
// A bridge-closure step (fixed-endpoint regrowth) couples the two stages instead: its directions carry
// individual base weights (each drew its own bond lengths, and an infeasible draw is missing from the
// list), so the direction is selected with probability w_j exp(-beta u_j) / sum and the factor is
// sum_j w_j exp(-beta u_j) / k, which is the same target/proposal ratio (see cbmc_bridge_closure).
// With a shared base the two forms coincide up to the common factor, so the coupled form is used only
// where it matters.
//
// The Boltzmann sum is evaluated as log-sum-exp so the log stays exact even where the raw factor or
// the running product of a long chain would underflow.
StepWeight stepWeight(RandomNumber &random, double beta, std::size_t numberOfTrialDirections,
                      const CBMC::GrowStep &step, std::vector<Atom> &chainAtoms,
                      const std::vector<EvaluatedTrial> &trials, bool retrace)
{
  Raspa27Scope p27_cbmc_trial_weight("cbmc_trial_weight");
  // (An anchored ring closure as well: its conformations carry the weight of the terms that reach a placed atom
  // outside the unit the ring closes onto, see 'GrowStep::RingSamplerData::outsidePotentials'. Selected on the
  // external energy alone, a conformation those terms forbid was drawn as often as one they favour.)
  const bool coupled = step.kind == CBMC::GrowStep::Kind::CloseBridge ||
                       (step.kind == CBMC::GrowStep::Kind::CloseRing && step.ring.anchored());

  thread_local std::vector<double> logBoltzmannFactors{};
  logBoltzmannFactors.clear();
  logBoltzmannFactors.reserve(trials.size());
  for (const EvaluatedTrial &trial : trials)
  {
    logBoltzmannFactors.push_back(-beta * trial.energy.potentialEnergy() + (coupled ? trial.logTorsionWeight : 0.0));
  }

  // the retrace keeps the old trial (index 0) and only needs the sum; the grow draws and gets the sum with it
  std::size_t selected = 0;
  double logRosenbluthSum;
  if (retrace)
  {
    const double maxLogBoltzmannFactor = *std::max_element(logBoltzmannFactors.begin(), logBoltzmannFactors.end());
    logRosenbluthSum =
        maxLogBoltzmannFactor +
        std::log(std::accumulate(logBoltzmannFactors.begin(), logBoltzmannFactors.end(), 0.0,
                                 [&](const double& acc, const double& logBoltzmannFactor)
                                 { return acc + std::exp(logBoltzmannFactor - maxLogBoltzmannFactor); }));
  }
  else
  {
    const CBMC::TrialSelection selection = CBMC::selectTrialPosition(random, logBoltzmannFactors);
    selected = selection.index;
    logRosenbluthSum = selection.logSum;
  }
  const EvaluatedTrial &selectedTrial = trials[selected];
  CBMC::placeStepBeads(chainAtoms, step, selectedTrial.positions);

  return {selected, (coupled ? 0.0 : selectedTrial.logTorsionWeight) + logRosenbluthSum -
                        std::log(static_cast<double>(numberOfTrialDirections)) +
                        CBMC::unsampledInternalLogFactor(beta, step, chainAtoms)};
}
}  // namespace

[[nodiscard]] std::optional<CBMC::GrowResult> CBMC::growChainCBMC(RandomNumber &random, const GrowContext &context,
                                                                  const Component &component,
                                                                  std::span<const Atom> moleculeAtoms,
                                                                  const std::vector<std::size_t> &beadsAlreadyPlaced)
{
  const GrowthSettings &settings = context.settings;
  const double beta = context.beta;

  std::vector<Atom> chainAtoms(moleculeAtoms.begin(), moleculeAtoms.end());
  ChainAccumulator chain{};

  // Deterministic growth plan over the fragment graph (flexible beads, hinged rigid bodies, and
  // ring-closure of cyclic clusters), shared with the retrace so grow and retrace are reversible.
  const std::vector<GrowStep> &plan = component.growthPlan(beadsAlreadyPlaced);
  const TetherSchedule tethers = scheduleTethers(context, component, plan);

  for (std::size_t seg = 0; seg != plan.size(); ++seg)
  {
    const GrowStep &step = plan[seg];

    // All trial directions of this step (the operator engine handles the seed / attach / ring-closure
    // cases, the rigid-body tilt, and the coupled-decoupled torsion selection).
    const bool timed = context.forceField.mbxCBMC.profile;
    auto tick = timed ? ChainPhaseTimes::Clock::now() : ChainPhaseTimes::Clock::time_point{};
    Raspa27Scope p27_gen("cbmc_generate_grow");
    trialBatch.generate(random, context, component, chainAtoms, step, false);
    p27_gen.stop();
    if (timed)
    {
      ++chainTimes.grow;
      chainTimes.proposals += std::chrono::duration<double>(ChainPhaseTimes::Clock::now() - tick).count();
    }
    evaluateTrials(context, component, step, chainAtoms, trialBatch, tethers.at(seg));
    const auto& trials = trialBatch.survivors;
    if (trials.empty()) return std::nullopt;

    if (timed) tick = ChainPhaseTimes::Clock::now();
    const StepWeight weight =
        stepWeight(random, beta, settings.numberOfTrialDirections, step, chainAtoms, trials, false);
    if (timed) chainTimes.weights += std::chrono::duration<double>(ChainPhaseTimes::Clock::now() - tick).count();
    if (!chain.addGrownStep(weight.logWeight, trials[weight.selected].energy.external,
                            settings.minimumRosenbluthFactor))
    {
      return std::nullopt;
    }
  }

  return finishGrownChain(context, component, std::move(chainAtoms), chain);
}

[[nodiscard]] CBMC::RetraceResult CBMC::retraceChainCBMC(
    RandomNumber &random, const GrowContext &context, const Component &component, std::span<const Atom> moleculeAtoms,
    const std::vector<std::size_t> &beadsAlreadyPlaced)
{
  const GrowthSettings &settings = context.settings;
  const double beta = context.beta;

  std::vector<Atom> chainAtoms(moleculeAtoms.begin(), moleculeAtoms.end());
  ChainAccumulator chain{};

  // Same deterministic growth plan as the insertion so grow and retrace are exactly reversible.
  const std::vector<GrowStep> &plan = component.growthPlan(beadsAlreadyPlaced);
  const TetherSchedule tethers = scheduleTethers(context, component, plan);

  for (std::size_t seg = 0; seg != plan.size(); ++seg)
  {
    const GrowStep &step = plan[seg];

    // The old positions of this step's beads are trial direction 0 of the retrace (read from
    // 'chainAtoms', which holds the old configuration of every bead at this point).
    bool oldGuestOverlap = false;
    const bool timed = context.forceField.mbxCBMC.profile;
    auto tick = timed ? ChainPhaseTimes::Clock::now() : ChainPhaseTimes::Clock::time_point{};
    Raspa27Scope p27_gen("cbmc_generate_retrace");
    trialBatch.generate(random, context, component, chainAtoms, step, true);
    p27_gen.stop();
    if (timed)
    {
      ++chainTimes.retrace;
      chainTimes.proposals += std::chrono::duration<double>(ChainPhaseTimes::Clock::now() - tick).count();
    }
    evaluateTrials(context, component, step, chainAtoms, trialBatch, tethers.at(seg), &oldGuestOverlap);

    // The old configuration must survive the overlap filter as trial direction 0.
    if (!trialBatch.firstSurvived) throwExistingConfigurationOverlaps("CBMC", component, seg, step, oldGuestOverlap);

    const auto& trials = trialBatch.survivors;
    if (timed) tick = ChainPhaseTimes::Clock::now();
    const StepWeight weight =
        stepWeight(random, beta, settings.numberOfTrialDirections, step, chainAtoms, trials, true);
    if (timed) chainTimes.weights += std::chrono::duration<double>(ChainPhaseTimes::Clock::now() - tick).count();
    chain.addRetracedStep(weight.logWeight, trials.front().energy.external);
  }

  return finishRetracedChain(context, component, moleculeAtoms, chain);
}
