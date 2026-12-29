module;

module cbmc_first_bead;

import std;

import cbmc_util;
import atom;
import randomnumbers;
import cbmc_results;
import cbmc_external_energy;
import cbmc_grow_context;
import energy_bias_grid;
import running_energy;
import component;

namespace
{
using namespace CBMC;

/// External energy of the existing first bead; throws when it overlaps (an accepted configuration can
/// not overlap, so a weight is undefined: see the error contract in the 'cbmc' module).
RunningEnergy existingFirstBeadEnergy(const GrowContext &context, const Component &component, const Atom &atom)
{
  bool guestOverlap = false;
  const std::optional<RunningEnergy> energy =
      computeExternalNonOverlappingEnergy(context, component, std::span<const Atom>(&atom, 1), {}, &guestOverlap);
  if (!energy.has_value())
  {
    throwRetraceOverlap(guestOverlap,
        std::format("CBMC retrace: the first bead of the existing molecule (component '{}', molecule {}) overlaps "
                    "with its environment; the configuration is inconsistent and has no Rosenbluth weight",
                    component.name, atom.moleculeId));
  }
  return energy.value();
}

/// log(sum_i exp(x_i)), shifted by the largest term. The Rosenbluth sums here are formed in log space: the
/// Boltzmann factor of a single bead at a strongly repulsive site (-beta U below about -745, well inside the
/// overlap criterion) is zero in double precision, and a sum of such terms, or of an existing bead alone, gave
/// log(0) = -infinity, an acceptance probability of 0/0 or x/0 in the move that used it. (The same helper
/// exists in the multi-trial module, which sits above this one in the module graph.) Precondition: not empty.
double logSumExp(std::span<const double> values)
{
  const double maximum = *std::ranges::max_element(values);
  double sum = 0.0;
  for (double value : values) sum += std::exp(value - maximum);
  return maximum + std::log(sum);
}

/// The log-Boltzmann factors -beta U (+ ln(rho_bar / rho(r)) when energy-biased) of a set of trial positions
/// (overlapping trials are not among them).
std::vector<double> logBoltzmannFactorsOf(const GrowContext &context, const std::vector<FirstBeadTrial> &trials,
                                          const EnergyBiasGrid *biasGrid)
{
  std::vector<double> logFactors(trials.size());
  std::transform(trials.begin(), trials.end(), logFactors.begin(),
                 [&](const FirstBeadTrial &trial)
                 {
                   const double logBias =
                       biasGrid ? biasGrid->logImportanceWeight(trial.position.position, context.simulationBox) : 0.0;
                   return -context.beta * trial.energy.potentialEnergy() + logBias;
                 });
  return logFactors;
}

/// When an orientation-averaged whole-molecule / root-fragment energy-bias grid is active for a multi-site component,
/// drawing a single anchor position (k1 = 1) directly from the alias table and spending the CBMC trial budget on
/// orientations / chain steps avoids re-ranking multiple first-bead draws by an uncompensated single-bead partial
/// charge (e.g. C_co2 +0.70e near Mg2+ open-metal sites), guaranteeing exact cancellation of U_1 between the
/// first-bead and chain stages on both insertion and deletion. Single-site components keep
/// 'numberOfFirstBeadPositions' unchanged.
std::size_t effectiveFirstBeadPositions(const GrowContext &context, const Component &component,
                                        const EnergyBiasGrid *biasGrid) noexcept
{
  if (biasGrid != nullptr && component.atoms.size() > 1uz)
  {
    return 1uz;
  }
  return std::max<std::size_t>(1uz, context.settings.numberOfFirstBeadPositions);
}

/// Rosenbluth selection among random (or energy-biased) trial positions: the selected trial, the logarithm of the
/// sum of the effective Boltzmann factors, and the log-sum of the remaining trials. std::nullopt when every trial
/// overlaps or the weight falls below 'minimumRosenbluthFactor'.
struct MultipleFirstBeadSelection
{
  FirstBeadTrial selected;
  double logRosenbluthSum;
  /// Log-sum of the Boltzmann factors of the trials other than the selected one; empty when there is none.
  std::optional<double> logRemainingSum;
};

std::optional<MultipleFirstBeadSelection> selectAmongRandomPositions(RandomNumber &random, const GrowContext &context,
                                                                     const Component &component, const Atom &atom)
{
  const EnergyBiasGrid *biasGrid = context.energyBiasGridFor(static_cast<std::size_t>(atom.componentId));
  const std::size_t k1 = effectiveFirstBeadPositions(context, component, biasGrid);
  std::vector<Atom> trialPositions(k1, atom);
  if (biasGrid)
  {
    for (Atom &trial : trialPositions)
    {
      trial.position = biasGrid->samplePosition(random, context.simulationBox).position;
    }
  }
  else
  {
    for (Atom &trial : trialPositions) trial.position = context.simulationBox.randomPosition(random);
  }

  const std::vector<FirstBeadTrial> trials = computeExternalNonOverlappingEnergies(context, component, trialPositions);
  if (trials.empty()) return std::nullopt;

  const std::vector<double> logBoltzmannFactors = logBoltzmannFactorsOf(context, trials, biasGrid);

  const auto [selected, logRosenbluthSum] = selectTrialPosition(random, logBoltzmannFactors);

  // (compared as logarithms: the exponential of the log-sum of a strongly attractive site overflows)
  // The floor is one on the Rosenbluth factor of the step, the sum over the number of trial positions, which is
  // the weight the callers make of the sum and what the steps of the chain hold to the same floor (see
  // 'ChainAccumulator::addGrownStep'). The sum itself was compared, so that a first bead passed with a factor up
  // to the number of positions below the floor that the next bead of the same grow was held to.
  if (context.settings.minimumRosenbluthFactor > 0.0 &&
      logRosenbluthSum - std::log(static_cast<double>(k1)) < std::log(context.settings.minimumRosenbluthFactor))
  {
    return std::nullopt;
  }

  // summed in log space over the other trials themselves: the sum minus the selected factor cancelled to zero when
  // the selected trial dominated, and the sum itself overflowed for a strongly attractive site
  std::vector<double> remaining{};
  remaining.reserve(logBoltzmannFactors.size());
  for (std::size_t i = 0; i != logBoltzmannFactors.size(); ++i)
  {
    if (i != selected) remaining.push_back(logBoltzmannFactors[i]);
  }
  std::optional<double> logRemainingSum{};
  if (!remaining.empty()) logRemainingSum = logSumExp(remaining);

  return MultipleFirstBeadSelection{trials[selected], logRosenbluthSum, logRemainingSum};
}

// --- Multiple first bead: 'numberOfFirstBeadPositions' random positions, weight = sum / number ------

std::optional<FirstBeadData> growMultipleFirstBead(RandomNumber &random, const GrowContext &context,
                                                   const Component &component, const Atom &atom)
{
  const EnergyBiasGrid *biasGrid = context.energyBiasGridFor(static_cast<std::size_t>(atom.componentId));
  const std::size_t k1 = effectiveFirstBeadPositions(context, component, biasGrid);
  const std::optional<MultipleFirstBeadSelection> selection = selectAmongRandomPositions(random, context, component, atom);
  if (!selection) return std::nullopt;

  return FirstBeadData(selection->selected.position, selection->selected.energy,
                       selection->logRosenbluthSum - std::log(static_cast<double>(k1)), std::nullopt);
}

FirstBeadData retraceMultipleFirstBead(RandomNumber &random, const GrowContext &context, const Component &component,
                                       const Atom &atom)
{
  // The existing bead is trial 0; the remaining positions are drawn from the same (uniform or energy-biased) proposal.
  const RunningEnergy oldEnergy = existingFirstBeadEnergy(context, component, atom);
  const EnergyBiasGrid *biasGrid = context.energyBiasGridFor(static_cast<std::size_t>(atom.componentId));
  const std::size_t k1 = effectiveFirstBeadPositions(context, component, biasGrid);

  std::vector<Atom> trialPositions(k1 - 1uz, atom);
  if (biasGrid)
  {
    for (Atom &trial : trialPositions)
    {
      trial.position = biasGrid->samplePosition(random, context.simulationBox).position;
    }
  }
  else
  {
    for (Atom &trial : trialPositions) trial.position = context.simulationBox.randomPosition(random);
  }

  const std::vector<FirstBeadTrial> trials = computeExternalNonOverlappingEnergies(context, component, trialPositions);

  // the existing bead is always among the terms: a sum of Boltzmann factors that underflows (a strongly
  // repulsive existing bead, every random trial overlapping) is kept in log space
  std::vector<double> logBoltzmannFactors = logBoltzmannFactorsOf(context, trials, biasGrid);
  const double oldLogBias = biasGrid ? biasGrid->logImportanceWeight(atom.position, context.simulationBox) : 0.0;
  logBoltzmannFactors.push_back(-context.beta * oldEnergy.potentialEnergy() + oldLogBias);

  return FirstBeadData(atom, oldEnergy, logSumExp(logBoltzmannFactors) - std::log(static_cast<double>(k1)),
                       std::nullopt);
}

// --- Multiple-first-bead reinsertion (Esselink et al.): retains the partial weight r ----------------

std::optional<FirstBeadData> growMultipleFirstBeadReinsertion(RandomNumber &random, const GrowContext &context,
                                                              const Component &component, const Atom &atom)
{
  const EnergyBiasGrid *biasGrid = context.energyBiasGridFor(static_cast<std::size_t>(atom.componentId));
  const std::size_t k1 = effectiveFirstBeadPositions(context, component, biasGrid);
  const std::optional<MultipleFirstBeadSelection> selection = selectAmongRandomPositions(random, context, component, atom);
  if (!selection) return std::nullopt;

  // r = w(n) - exp(-beta U[h_n]), Eq. 16 of Esselink et al.: the sum over the trials other than the selected one,
  // kept as its logarithm (see FirstBeadData::logStoredR), empty when there are none
  return FirstBeadData(selection->selected.position, selection->selected.energy,
                       selection->logRosenbluthSum - std::log(static_cast<double>(k1)), selection->logRemainingSum);
}

FirstBeadData retraceMultipleFirstBeadReinsertion(const GrowContext& context, const Component& component,
                                                  const Atom& atom, std::optional<double> logStoredR)
{
  const RunningEnergy oldEnergy = existingFirstBeadEnergy(context, component, atom);
  const EnergyBiasGrid *biasGrid = context.energyBiasGridFor(static_cast<std::size_t>(atom.componentId));
  const std::size_t k1 = effectiveFirstBeadPositions(context, component, biasGrid);
  const double oldLogBias = biasGrid ? biasGrid->logImportanceWeight(atom.position, context.simulationBox) : 0.0;

  // w(o) = tilde_w(o) + r, Eq. 18 of Esselink et al., in log space: the Boltzmann factor of a strongly
  // repulsive existing bead is zero in double precision, and with r = 0 (no other trial) the sum was log(0)
  std::vector<double> logTerms{-context.beta * oldEnergy.potentialEnergy() + oldLogBias};
  if (logStoredR.has_value()) logTerms.push_back(logStoredR.value());

  return FirstBeadData(atom, oldEnergy, logSumExp(logTerms) - std::log(static_cast<double>(k1)));
}

// --- Pinned first bead: a single trial at the given position, its Boltzmann factor as weight --------

std::optional<FirstBeadData> growPinnedFirstBead(const GrowContext &context, const Component &component,
                                                 const Atom &atom)
{
  const std::optional<RunningEnergy> energy =
      computeExternalNonOverlappingEnergy(context, component, std::span<const Atom>(&atom, 1));
  if (!energy) return std::nullopt;

  // A single trial: the weight is the Boltzmann factor itself, already available as its logarithm. It is not
  // held to 'minimumRosenbluthFactor', as the fixed bead below is not: the retrace has no such limit, so a
  // molecule another move had brought to a first bead below it could be changed away from that bead by a move
  // whose reverse was refused here.
  const double logBoltzmannFactor = -context.beta * energy->potentialEnergy();
  return FirstBeadData(atom, energy.value(), logBoltzmannFactor);
}

FirstBeadData retracePinnedFirstBead(const GrowContext &context, const Component &component, const Atom &atom)
{
  const RunningEnergy oldEnergy = existingFirstBeadEnergy(context, component, atom);
  return FirstBeadData(atom, oldEnergy, -context.beta * oldEnergy.potentialEnergy());
}

// --- Fixed first bead: a single trial at a position the caller proposed ------------------------------
// The weight is the Boltzmann factor of the bead. The caller accounts for the density the position was proposed
// with (the radial bias of a pair or group insertion), not for the energy of the bead: with a weight of one the
// external energy of the first bead of a satellite, all of the energy of a monoatomic one, was left out of the
// acceptance rule while the Fourier part of its Ewald energy was kept.

std::optional<FirstBeadData> growFixedFirstBead(const GrowContext &context, const Component &component,
                                                const Atom &atom)
{
  const std::optional<RunningEnergy> energy =
      computeExternalNonOverlappingEnergy(context, component, std::span<const Atom>(&atom, 1));
  if (!energy) return std::nullopt;

  return FirstBeadData(atom, energy.value(), -context.beta * energy->potentialEnergy());
}

FirstBeadData retraceFixedFirstBead(const GrowContext &context, const Component &component, const Atom &atom)
{
  const RunningEnergy oldEnergy = existingFirstBeadEnergy(context, component, atom);
  return FirstBeadData(atom, oldEnergy, -context.beta * oldEnergy.potentialEnergy());
}
}  // namespace

std::optional<CBMC::FirstBeadData> CBMC::growFirstBead(RandomNumber &random, const GrowContext &context,
                                                       const Component &component, const Atom &firstBead,
                                                       FirstBeadScheme scheme)
{
  switch (scheme)
  {
    case FirstBeadScheme::MultipleFirstBead:
      return growMultipleFirstBead(random, context, component, firstBead);
    case FirstBeadScheme::Reinsertion:
      return growMultipleFirstBeadReinsertion(random, context, component, firstBead);
    case FirstBeadScheme::Pinned:
      return growPinnedFirstBead(context, component, firstBead);
    case FirstBeadScheme::Fixed:
      return growFixedFirstBead(context, component, firstBead);
    case FirstBeadScheme::AlreadyPlaced:
      break;
  }
  throw std::invalid_argument("CBMC: no first-bead stage for FirstBeadScheme::AlreadyPlaced");
}

CBMC::FirstBeadData CBMC::retraceFirstBead(RandomNumber& random, const GrowContext& context, const Component& component,
                                           const Atom& firstBead, FirstBeadScheme scheme,
                                           std::optional<double> logStoredR)
{
  switch (scheme)
  {
    case FirstBeadScheme::MultipleFirstBead:
      return retraceMultipleFirstBead(random, context, component, firstBead);
    case FirstBeadScheme::Reinsertion:
      return retraceMultipleFirstBeadReinsertion(context, component, firstBead, logStoredR);
    case FirstBeadScheme::Pinned:
      return retracePinnedFirstBead(context, component, firstBead);
    case FirstBeadScheme::Fixed:
      return retraceFixedFirstBead(context, component, firstBead);
    case FirstBeadScheme::AlreadyPlaced:
      break;
  }
  throw std::invalid_argument("CBMC: no first-bead stage for FirstBeadScheme::AlreadyPlaced");
}
