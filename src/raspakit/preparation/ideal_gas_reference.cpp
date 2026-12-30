module;

module ideal_gas_reference;

import std;

import threadpool;
import component;
import atom;
import cbmc;
import randomnumbers;
import system;
import running_energy;
import forcefield;
import vdwparameters;
import simulationbox;
import mc_moves_move_types;
import mc_moves_probabilities;
import reaction;
import reactions;
import units;

namespace
{

// Grows of the isolated molecule at one temperature: ln of the weight of each (the Rosenbluth weight, with the
// Ewald compensation of the intramolecular pairs taken back out as in 'System::equilibratedIdealGasConformation')
// and its intramolecular energy, of which generation density times weight is exp(-beta U) / Z_b. A grow that
// fails has the weight zero: it is counted in 'attempts' only.
struct IdealGasGrows
{
  double beta{0.0};
  std::size_t attempts{0};
  std::vector<double> logWeight{};
  std::vector<double> energy{};
  // dU / dbeta of each grow, for a force field whose energy depends on the temperature (the Feynman-Hibbs pairs:
  // their quantum term is a constant over the temperature, so that U is linear in beta and U at another beta is
  // 'energy' + 'energySlope' (beta' - beta), exactly). Empty for an energy that does not depend on it.
  std::vector<double> energySlope{};
  // ln of the weight of each grow for the molecule with its charges decoupled (lambda = 0): filled on request only
  std::vector<double> logDecoupledWeight{};
  bool converged{false};

  // ln sum_j W_j exp(-(beta' U'_j - beta U_j)) for beta' = beta + betaShift, with U' the energy at beta': the
  // sum that takes the grows of this temperature to the Boltzmann distribution of the other one, with the
  // Hamiltonian of the other one. For an energy that does not depend on the temperature that is
  // ln sum_j W_j exp(-betaShift U_j), which was used for every force field: with Feynman-Hibbs pairs the ratio of
  // two partition functions came out as that of one Hamiltonian at two temperatures, which is neither of the two.
  // (beta' U' - beta U = betaShift (U + beta' dU/dbeta), U being linear in beta.)
  double logSum(double betaShift) const
  {
    const auto exponent = [&](std::size_t j)
    {
      const double shifted = energySlope.empty() ? energy[j] : energy[j] + (beta + betaShift) * energySlope[j];
      return logWeight[j] - betaShift * shifted;
    };
    double largest = -1e300;
    for (std::size_t j = 0; j < logWeight.size(); ++j)
    {
      largest = std::max(largest, exponent(j));
    }
    double sum = 0.0;
    for (std::size_t j = 0; j < logWeight.size(); ++j)
    {
      sum += std::exp(exponent(j) - largest);
    }
    return largest + std::log(sum);
  }

  double logMeanWeight() const { return logSum(0.0) - std::log(static_cast<double>(attempts)); }

  bool hasErrorEstimate() const { return !logWeight.empty() && attempts >= 2uz; }

  // the standard error of the mean weight over the mean weight (the grows are independent of each other): the
  // larger of the two when the weights of the decoupled molecule are asked for
  double relativeError() const
  {
    // (no error estimate from fewer than two grows: the largest number, not an infinity, which a comparison under
    // -ffast-math is free to call anything; 'hasErrorEstimate' is what the convergence test asks)
    if (!hasErrorEstimate()) return std::numeric_limits<double>::max();
    const double error = relativeErrorOf(logWeight);
    return logDecoupledWeight.empty() ? error : std::max(error, relativeErrorOf(logDecoupledWeight));
  }

  double relativeErrorOf(const std::vector<double>& logWeights) const
  {
    const double largest = *std::ranges::max_element(logWeights);
    double sum = 0.0, sumOfSquares = 0.0;
    for (const double value : logWeights)
    {
      const double weight = std::exp(value - largest);
      sum += weight;
      sumOfSquares += weight * weight;
    }
    const double n = static_cast<double>(attempts);
    const double mean = sum / n;
    const double variance = std::max(0.0, sumOfSquares / n - mean * mean);
    return std::sqrt(variance / (n - 1.0)) / mean;
  }

  // The spread, in the Boltzmann distribution (the grows weighted with W), of what a step of 'betaShift' is
  // perturbed by: the energy that 'logSum' has in its exponent, U + beta' dU/dbeta. It was the spread of U for
  // every force field; with Feynman-Hibbs pairs the second term can spread wider than the first at a low
  // temperature, and a step that is too wide was then taken in one.
  double energySpread(double betaShift) const
  {
    const double largest = *std::ranges::max_element(logWeight);
    double norm = 0.0, mean = 0.0, meanSquare = 0.0;
    for (std::size_t j = 0; j < logWeight.size(); ++j)
    {
      const double weight = std::exp(logWeight[j] - largest);
      const double perturbed = energySlope.empty() ? energy[j] : energy[j] + (beta + betaShift) * energySlope[j];
      norm += weight;
      mean += weight * perturbed;
      meanSquare += weight * perturbed * perturbed;
    }
    mean /= norm;
    return std::sqrt(std::max(0.0, meanSquare / norm - mean * mean));
  }
};

// the widest step of a free-energy perturbation, in standard deviations of beta U: wider, a temperature is put
// in between
constexpr double idealGasMaximumPerturbation = 1.0;
constexpr std::size_t idealGasMaximumBisections = 8;

// 'body(i)' for i in [0, count), on the threads of the pool and the calling thread. The first exception is thrown
// after every thread is done.
void forEachChunk(std::size_t count, const std::function<void(std::size_t)>& body)
{
  if (count == 0uz) return;
  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  const std::size_t helpers = pool.getThreadingType() == ThreadPool::ThreadingType::ThreadPool
                                  ? std::min(pool.getThreadCount(), count - 1uz)
                                  : 0uz;
  if (helpers == 0uz)
  {
    for (std::size_t i = 0; i < count; ++i) body(i);
    return;
  }

  std::atomic<std::size_t> next{0};
  std::atomic<bool> failed{false};
  auto drain = [&]()
  {
    for (;;)
    {
      const std::size_t i = next.fetch_add(1, std::memory_order_relaxed);
      if (i >= count || failed.load(std::memory_order_relaxed)) return;
      try
      {
        body(i);
      }
      catch (...)
      {
        failed.store(true, std::memory_order_relaxed);
        throw;
      }
    }
  };

  std::vector<std::future<void>> pending;
  pending.reserve(helpers);
  for (std::size_t i = 0; i != helpers; ++i) pending.push_back(pool.enqueue(drain));

  std::exception_ptr error{};
  try
  {
    drain();
  }
  catch (...)
  {
    error = std::current_exception();
  }
  for (std::future<void>& task : pending)
  {
    try
    {
      task.get();
    }
    catch (...)
    {
      if (!error) error = std::current_exception();
    }
  }
  if (error) std::rethrow_exception(error);
}

// Grows of the isolated molecule of component 'componentId' at the temperature of 'system' (whose growth plans and
// conformation reservoirs are those of that temperature).
//
// Every chunk has a generator of its own, seeded with 'seed' and the number of the chunk, and a copy of the
// component of its own (the growth fills caches of the component as it goes): what a chunk gives does not depend on
// the thread that makes it nor on the chunks made before it.
//
// 'weighDecoupled' asks for the weights of the molecule with decoupled charges as well ('logDecoupledWeight').
IdealGasGrows growIdealGas(const System& system, std::size_t componentId, std::size_t seed,
                           const Preparation::IdealGasSettings& settings, bool weighDecoupled = false)
{
  const CBMC::GrowContext context = system.makeIdealGasGrowContext();

  // the growth plans and the tables they are grown with are made once, in the component the chunks copy
  Component prototype = system.components[componentId];
  {
    RandomNumber random(seed);
    [[maybe_unused]] const std::optional<CBMC::GrowResult> growData =
        CBMC::growNewMolecule(random, context, prototype, {.componentId = componentId, .moleculeId = 0uz});
  }

  struct Chunk
  {
    std::vector<double> logWeight{};
    std::vector<double> energy{};
    std::vector<double> energySlope{};
    std::vector<double> logDecoupledWeight{};
  };

  // A force field with Feynman-Hibbs pairs has an energy that depends on the temperature: the energy of every grow
  // is taken at twice the temperature as well, which gives its slope in beta (see 'IdealGasGrows::energySlope').
  // (in either table: the 1-4 pairs can have Feynman-Hibbs parameters of their own where no other pair has, and
  // only the first table was asked)
  const auto isFeynmanHibbs = [](const VDWParameters& parameters)
  { return parameters.type == VDWParameters::Type::FeynmannHibbs; };
  const bool temperatureDependent = std::ranges::any_of(system.forceField.data, isFeynmanHibbs) ||
                                    std::ranges::any_of(system.forceField.data14, isFeynmanHibbs);
  std::optional<ForceField> atTwiceTheTemperature{};
  if (temperatureDependent)
  {
    atTwiceTheTemperature = system.forceField;
    atTwiceTheTemperature->temperature = 2.0 * system.forceField.temperature;
    atTwiceTheTemperature->preComputeDerivedParameters();
    atTwiceTheTemperature->preComputePotentialShift();
    atTwiceTheTemperature->preComputeTailCorrection();
  }
  const double betaOfTheForceField = 1.0 / (Units::KB * system.forceField.temperature);

  // the tolerance that was asked for the component ('IdealGasRosenbluthWeightTolerance') comes before the default
  const double relativeTolerance = prototype.idealGasRosenbluthWeightTolerance.value_or(settings.relativeTolerance);
  const std::size_t growsPerChunk = std::max(1uz, settings.growsPerChunk);
  const std::size_t maximum = std::max(settings.minimumNumberOfGrows, settings.maximumNumberOfGrows);

  IdealGasGrows grows;
  grows.beta = system.beta;

  std::size_t target = std::max(growsPerChunk, settings.minimumNumberOfGrows);
  std::size_t numberOfChunks = 0;
  for (;;)
  {
    const std::size_t wanted = (target + growsPerChunk - 1uz) / growsPerChunk;
    std::vector<Chunk> chunks(wanted - numberOfChunks);
    forEachChunk(chunks.size(), [&](std::size_t i)
    {
      Component component = prototype;
      RandomNumber random(seed * 1000003uz + numberOfChunks + i + 1uz);
      Chunk& chunk = chunks[i];
      chunk.logWeight.reserve(growsPerChunk);
      chunk.energy.reserve(growsPerChunk);
      for (std::size_t attempt = 0; attempt < growsPerChunk; ++attempt)
      {
        const std::optional<CBMC::GrowResult> growData =
            CBMC::growNewMolecule(random, context, component, {.componentId = componentId, .moleculeId = 0uz});
        if (!growData.has_value()) continue;
        const double compensation = system.ewaldIntraCoulombCompensationEnergy(componentId, growData->atoms);
        // the self term and the excluded pairs of a finite-cutoff charge method: energy of the isolated molecule
        // that the growth does not weigh and the box adds ('System::isolatedChargeCorrectionEnergy')
        const double correction = system.isolatedChargeCorrectionEnergy(growData->atoms);
        chunk.logWeight.push_back(growData->logRosenbluthWeight + system.beta * (compensation - correction));
        const double internalEnergy =
            component.intraMolecularPotentials
                .computeInternalEnergies(system.forceField, system.simulationBox, growData->atoms)
                .potentialEnergy();
        chunk.energy.push_back(internalEnergy - compensation + correction);
        if (atTwiceTheTemperature)
        {
          // U(beta) - U(beta / 2) over beta - beta / 2
          const double other =
              component.intraMolecularPotentials
                  .computeInternalEnergies(*atTwiceTheTemperature, system.simulationBox, growData->atoms)
                  .potentialEnergy();
          chunk.energySlope.push_back(2.0 * (internalEnergy - other) / betaOfTheForceField);
        }
        if (weighDecoupled)
        {
          // The energy at lambda = 0 minus the one at full coupling: the kernel of the non-excluded pairs changes
          // with the scaling, and the self term and the excluded pairs are gone.
          std::vector<Atom> decoupled = growData->atoms;
          for (Atom& atom : decoupled) atom.scalingCoulomb = 0.0;
          chunk.logDecoupledWeight.push_back(chunk.logWeight.back() -
                                             system.beta * system.intraCoulombScalingEnergy(decoupled));
        }
      }
    });
    for (const Chunk& chunk : chunks)
    {
      grows.logWeight.insert(grows.logWeight.end(), chunk.logWeight.begin(), chunk.logWeight.end());
      grows.energy.insert(grows.energy.end(), chunk.energy.begin(), chunk.energy.end());
      grows.energySlope.insert(grows.energySlope.end(), chunk.energySlope.begin(), chunk.energySlope.end());
      grows.logDecoupledWeight.insert(grows.logDecoupledWeight.end(), chunk.logDecoupledWeight.begin(),
                                      chunk.logDecoupledWeight.end());
    }
    numberOfChunks = wanted;
    grows.attempts = numberOfChunks * growsPerChunk;

    if (grows.logWeight.empty())
    {
      throw std::runtime_error(std::format(
          "[Ideal-gas reference]: no isolated molecule of component '{}' could be grown at {} K in {} attempts\n",
          prototype.name, system.temperature, grows.attempts));
    }
    if (grows.hasErrorEstimate() && grows.relativeError() <= relativeTolerance)
    {
      grows.converged = true;
      break;
    }
    if (target >= maximum) break;
    target = std::min(2uz * target, maximum);
  }
  return grows;
}

// brings 'scratch' to 'temperature': the growth plans and the conformation reservoirs (the seeds of the ring
// closures) are those of the temperature, and so are the pairs of the force field that depend on it. The force
// field was left at the temperature of the system the references were asked of: Feynman-Hibbs pairs were grown
// and weighed at every other temperature of a ladder with the quantum term of that one.
void setTemperature(System& scratch, double temperature)
{
  if (scratch.temperature == temperature && scratch.forceField.temperature == temperature) return;
  scratch.temperature = temperature;
  scratch.beta = 1.0 / (Units::KB * temperature);
  if (scratch.forceField.temperature != temperature)
  {
    scratch.forceField.temperature = temperature;
    scratch.forceField.preComputeDerivedParameters();
    scratch.forceField.preComputePotentialShift();
    scratch.forceField.preComputeTailCorrection();
  }
  scratch.buildConformationReservoirs();
}

// ln q(beta_b) / q(beta_a) and the disagreement of its two estimates
std::pair<double, double> logPartitionFunctionRatio(System& scratch, std::size_t componentId, const IdealGasGrows& a,
                                                    const IdealGasGrows& b, std::size_t& seed, std::size_t depth,
                                                    const Preparation::IdealGasSettings& settings)
{
  const double betaShift = b.beta - a.beta;
  if (depth < idealGasMaximumBisections &&
      std::abs(betaShift) * std::max(a.energySpread(betaShift), b.energySpread(-betaShift)) >
          idealGasMaximumPerturbation)
  {
    setTemperature(scratch, 1.0 / (Units::KB * 0.5 * (a.beta + b.beta)));
    const IdealGasGrows middle = growIdealGas(scratch, componentId, seed++, settings);
    const std::pair<double, double> lower =
        logPartitionFunctionRatio(scratch, componentId, a, middle, seed, depth + 1, settings);
    const std::pair<double, double> upper =
        logPartitionFunctionRatio(scratch, componentId, middle, b, seed, depth + 1, settings);
    return {lower.first + upper.first, lower.second + upper.second};
  }
  const double forward = a.logSum(betaShift) - a.logSum(0.0);
  const double backward = b.logSum(0.0) - b.logSum(-betaShift);
  return {0.5 * (forward + backward), std::abs(forward - backward)};
}

Preparation::IdealGasReference makeReference(double temperature, const IdealGasGrows& grows)
{
  return {.temperature = temperature,
          .logRosenbluthWeight = grows.logMeanWeight(),
          .relativeError = grows.relativeError(),
          .numberOfGrows = grows.attempts,
          .converged = grows.converged};
}

void setComputedWeight(Component& component, const Preparation::IdealGasReference& reference)
{
  component.idealGasRosenbluthWeight = std::exp(reference.logRosenbluthWeight);
  component.idealGasRosenbluthWeightEstimate =
      Component::IdealGasRosenbluthWeightEstimate{.temperature = reference.temperature,
                                                  .logRosenbluthWeight = reference.logRosenbluthWeight,
                                                  .relativeError = reference.relativeError,
                                                  .numberOfGrows = reference.numberOfGrows,
                                                  .converged = reference.converged};
}

// ln sum_j exp(logWeights_j)
double logSumOfWeights(const std::vector<double>& logWeights)
{
  const double largest = *std::ranges::max_element(logWeights);
  double sum = 0.0;
  for (const double value : logWeights) sum += std::exp(value - largest);
  return largest + std::log(sum);
}

// Whether the free energy of a lambda path of 'system' holds that of the charges of the isolated molecule of
// component 'componentId', and has to be told what it is: a flexible molecule with fractional molecules under a
// finite-cutoff charge method (that of a molecule of one conformation follows from its atoms).
bool needsIsolatedChargeFreeEnergy(const System& system, std::size_t componentId)
{
  const Component& component = system.components[componentId];
  if (component.rigid || component.atoms.size() <= 1uz || system.usesMBX()) return false;
  if (!system.forceField.useCharge || !system.forceField.usesRealSpaceChargeCorrections() ||
      system.forceField.omitInterInteractions)
  {
    return false;
  }
  if (std::ranges::all_of(component.atoms, [](const Atom& atom) { return atom.charge == 0.0; })) return false;
  return component.hasFractionalMolecule ||
         std::ranges::any_of(system.numberOfReactionFractionalMoleculesPerComponent_CFCMC,
                             [&](const std::vector<std::size_t>& counts)
                             { return componentId < counts.size() && counts[componentId] > 0uz; });
}

// Every component gets the value of its own system: one that was carried over from another temperature or another
// charge method is replaced, or put back to zero.
void setIsolatedChargeFreeEnergies(std::span<System> systems, const Preparation::IdealGasSettings& settings)
{
  struct Computed
  {
    std::size_t systemId;
    std::size_t componentId;
  };
  std::vector<Computed> computed;
  for (std::size_t systemId = 0; systemId < systems.size(); ++systemId)
  {
    System& system = systems[systemId];
    for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
    {
      double& value = system.components[componentId].isolatedChargeFreeEnergy;
      value = 0.0;
      if (!needsIsolatedChargeFreeEnergy(system, componentId)) continue;
      // Replicas that differ in lambda or in pressure only (those of a parallel thermodynamic integration) hold the
      // same isolated molecule: it is grown for the first of them.
      const auto same = std::ranges::find_if(
          computed,
          [&](const Computed& entry)
          {
            const System& other = systems[entry.systemId];
            return entry.componentId == componentId && other.temperature == system.temperature &&
                   other.soluteTemperingLambda == system.soluteTemperingLambda &&
                   other.soluteTemperingComponent == system.soluteTemperingComponent &&
                   other.forceField.chargeMethod == system.forceField.chargeMethod &&
                   other.forceField.cutOffCoulomb == system.forceField.cutOffCoulomb &&
                   other.forceField.EwaldAlpha == system.forceField.EwaldAlpha &&
                   other.components.size() == system.components.size() &&
                   other.components[componentId].name == system.components[componentId].name;
          });
      if (same != computed.end())
      {
        value = systems[same->systemId].components[componentId].isolatedChargeFreeEnergy;
        continue;
      }
      value = Preparation::isolatedChargeFreeEnergy(system, componentId, settings);
      computed.push_back({systemId, componentId});
    }
  }
}

// a weight that was computed at another temperature than that of the system is none
void dropStaleWeights(std::span<System> systems)
{
  for (System& system : systems)
  {
    for (Component& component : system.components)
    {
      if (component.idealGasRosenbluthWeightEstimate.has_value() &&
          component.idealGasRosenbluthWeightEstimate->temperature != system.temperature)
      {
        component.idealGasRosenbluthWeight.reset();
        component.idealGasRosenbluthWeightEstimate.reset();
      }
    }
  }
}

bool hasMove(const MCMoveProbabilities& probabilities, std::initializer_list<Move::Types> moves)
{
  return std::ranges::any_of(moves, [&](Move::Types move) { return probabilities.getProbability(move) > 0.0; });
}

// The moves that take other components along and grow the molecules of 'componentId', whichever component (or the
// system) they were asked for. The pair and the group swap grow their molecules without the name saying so, and
// divide by the weight as well. A move involves the component it was asked for and its partners: the components
// it changes into (identity change), its partner (pair swap), its satellites (group swap), and the components of
// the reactions it drives. A co-adsorbate that is none of these is inserted by its own moves only (all components
// were taken to divide by the weight once any of them had such a move).
bool hasSharedGrowingMove(const System& system, std::size_t componentId)
{
  auto enabled = [&](const Component& owner, std::initializer_list<Move::Types> moves)
  { return hasMove(owner.mc_moves_probabilities, moves) || hasMove(system.mc_moves_probabilities, moves); };
  auto lists = [componentId](const std::vector<std::size_t>& ids)
  { return std::ranges::find(ids, componentId) != ids.end(); };

  for (std::size_t ownerId = 0; ownerId < system.components.size(); ++ownerId)
  {
    const Component& owner = system.components[ownerId];
    // (the component that has the move enabled itself is taken to take part)
    if (enabled(owner, {Move::Types::IdentityChangeCBMC}) &&
        (ownerId == componentId || lists(owner.identityChanges)))
    {
      return true;
    }
    if (enabled(owner, {Move::Types::PairSwap, Move::Types::PairSwapCBMC, Move::Types::PairSwapCBCFCMC}) &&
        (ownerId == componentId || owner.pairComponentId == componentId))
    {
      return true;
    }
    if (enabled(owner, {Move::Types::GroupSwap, Move::Types::GroupSwapCBMC, Move::Types::GroupSwapCBCFCMC}) &&
        (ownerId == componentId || lists(owner.groupComponentIds)))
    {
      return true;
    }
  }

  // a reaction is driven by the move it declares, which a component (or the system) has to enable
  for (const Reaction& reaction : system.reactions.list)
  {
    if (reaction.reactionMove != Move::Types::ReactionCBMC &&
        reaction.reactionMove != Move::Types::ReactionConventionalCBCFCMC &&
        reaction.reactionMove != Move::Types::ReactionCBCFCMC)
    {
      continue;
    }
    const bool takesPart = (componentId < reaction.reactantStoichiometry.size() &&
                            reaction.reactantStoichiometry[componentId] > 0uz) ||
                           (componentId < reaction.productStoichiometry.size() &&
                            reaction.productStoichiometry[componentId] > 0uz);
    if (!takesPart) continue;
    if (hasMove(system.mc_moves_probabilities, {reaction.reactionMove}) ||
        std::ranges::any_of(system.components, [&](const Component& owner)
                            { return hasMove(owner.mc_moves_probabilities, {reaction.reactionMove}); }))
    {
      return true;
    }
  }
  return false;
}

}  // namespace

namespace
{
// The atoms of a molecule that has one conformation, as the box holds them.
std::vector<Atom> referenceAtoms(const Component& component, std::size_t componentId)
{
  std::vector<Atom> atoms(component.atoms.begin(), component.atoms.end());
  for (Atom& atom : atoms)
  {
    atom.componentId = static_cast<decltype(atom.componentId)>(componentId);
    atom.moleculeId = 0;
    atom.scalingCoulomb = 1.0;
    atom.groupId = 0;
  }
  return atoms;
}

// A molecule of one conformation has nothing to grow and its ideal-gas Rosenbluth weight is one, but for the energy
// a finite-cutoff charge method gives it in isolation ('System::isolatedChargeCorrectionEnergy'): the box adds
// that energy to every insertion, so the weight the insertions divide by is its Boltzmann factor. Nothing where
// there is no such energy (the Ewald summation, no charges), and a weight that was given is kept.
void setRigidChargeCorrectionWeights(System& system)
{
  // (not with MBX: the sampled energy has no isolated-charge energy of the classical proposal, and the weight
  // shifted the chemical potential of the growing insertions and of the Widom probe by it)
  if (system.usesMBX()) return;
  for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
  {
    Component& component = system.components[componentId];
    if (component.idealGasRosenbluthWeight.has_value()) continue;
    if (!(component.rigid || component.atoms.size() <= 1uz) || component.atoms.empty()) continue;
    const double correction = system.isolatedChargeCorrectionEnergy(referenceAtoms(component, componentId));
    if (correction == 0.0) continue;
    setComputedWeight(component, Preparation::IdealGasReference{.temperature = system.temperature,
                                                                .logRosenbluthWeight = -system.beta * correction,
                                                                .relativeError = 0.0,
                                                                .numberOfGrows = 0uz,
                                                                .converged = true});
  }
}

}  // namespace

bool Preparation::isFlexibleOpenComponent(const Component& component)
{
  return component.swappable && !component.rigid && component.atoms.size() > 1uz;
}

bool Preparation::insertionsDivideByIdealGasRosenbluthWeight(const System& system, std::size_t componentId)
{
  // the moves of the component itself
  if (hasMove(system.components[componentId].mc_moves_probabilities,
              {Move::Types::SwapCBMC, Move::Types::SwapMultiTrialCBMC, Move::Types::SwapCBCFCMC}))
  {
    return true;
  }

  return hasSharedGrowingMove(system, componentId);
}

bool Preparation::needsIdealGasRosenbluthWeight(const System& system, std::size_t componentId)
{
  const Component& component = system.components[componentId];
  if (component.rigid || component.atoms.size() <= 1uz) return false;

  // the moves of the component itself
  if (hasMove(component.mc_moves_probabilities,
              {Move::Types::SwapCBMC, Move::Types::SwapMultiTrialCBMC, Move::Types::SwapCBCFCMC, Move::Types::Widom}))
  {
    return true;
  }

  return hasSharedGrowingMove(system, componentId);
}

Preparation::IdealGasReference Preparation::idealGasRosenbluthWeight(const System& system, std::size_t componentId,
                                                                     const IdealGasSettings& settings)
{
  return makeReference(system.temperature, growIdealGas(system, componentId, 1500uz, settings));
}

double Preparation::isolatedChargeFreeEnergy(const System& system, std::size_t componentId,
                                             const IdealGasSettings& settings)
{
  const IdealGasGrows grows = growIdealGas(system, componentId, 1500uz, settings, true);
  return -(logSumOfWeights(grows.logWeight) - logSumOfWeights(grows.logDecoupledWeight)) / system.beta;
}

std::vector<Preparation::IdealGasReference> Preparation::idealGasReferences(const System& system,
                                                                            std::size_t componentId,
                                                                            std::span<const double> temperatures,
                                                                            const IdealGasSettings& settings)
{
  std::vector<double> sorted(temperatures.begin(), temperatures.end());
  std::ranges::sort(sorted);
  sorted.erase(std::unique(sorted.begin(), sorted.end()), sorted.end());

  std::vector<IdealGasReference> references(sorted.size());
  if (!sorted.empty())
  {
    // a copy: the temperature, the growth plans and the reservoirs of 'system' are left as they are
    System scratch = system;
    std::size_t seed = 1500uz;
    setTemperature(scratch, sorted.front());
    IdealGasGrows previous = growIdealGas(scratch, componentId, seed++, settings);
    references.front() = makeReference(sorted.front(), previous);
    for (std::size_t i = 1; i < sorted.size(); ++i)
    {
      setTemperature(scratch, sorted[i]);
      IdealGasGrows current = growIdealGas(scratch, componentId, seed++, settings);
      const auto [logRatio, disagreement] =
          logPartitionFunctionRatio(scratch, componentId, previous, current, seed, 0uz, settings);
      references[i] = makeReference(sorted[i], current);
      references[i].logPartitionFunction = references[i - 1].logPartitionFunction + logRatio;
      references[i].logPartitionFunctionError = references[i - 1].logPartitionFunctionError + disagreement;
      previous = std::move(current);
    }
  }

  std::vector<IdealGasReference> result;
  result.reserve(temperatures.size());
  for (const double temperature : temperatures)
  {
    result.push_back(references[static_cast<std::size_t>(
        std::distance(sorted.begin(), std::ranges::lower_bound(sorted, temperature)))]);
  }
  return result;
}

void Preparation::prepareIdealGasRosenbluthWeights(std::span<System> systems, const IdealGasSettings& settings)
{
  dropStaleWeights(systems);
  for (System& system : systems)
  {
    for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
    {
      Component& component = system.components[componentId];
      if (component.idealGasRosenbluthWeight.has_value()) continue;
      if (!needsIdealGasRosenbluthWeight(system, componentId)) continue;
      setComputedWeight(component, idealGasRosenbluthWeight(system, componentId, settings));
    }
    setRigidChargeCorrectionWeights(system);
  }
  setIsolatedChargeFreeEnergies(systems, settings);
}

void Preparation::prepareIdealGasEnergies(std::span<System> systems, std::span<const double> ladderTemperatures)
{
  if (systems.empty()) return;

  // the energy of each replica, from the list that was given for the ladder
  // The entry of a replica was looked up by its temperature. On a ladder that holds one temperature more than once
  // (the replicas of solute tempering are all at one, with a Hamiltonian each) that is the first entry for every
  // replica. Where there is one replica per entry, in the order of the ladder, a replica takes the entry of its own
  // place; a ladder of temperatures that is run at several pressures has several replicas per entry and is looked
  // up as before.
  bool onePerReplica = systems.size() == ladderTemperatures.size();
  for (std::size_t replicaId = 0; onePerReplica && replicaId < systems.size(); ++replicaId)
  {
    onePerReplica = systems[replicaId].temperature == ladderTemperatures[replicaId];
  }
  for (std::size_t replicaId = 0; replicaId < systems.size(); ++replicaId)
  {
    System& system = systems[replicaId];
    for (Component& component : system.components)
    {
      if (component.idealGasEnergyLadder.empty()) continue;
      if (component.idealGasEnergyLadder.size() != ladderTemperatures.size())
      {
        throw std::runtime_error(std::format(
            "[Ideal-gas reference]: component '{}' has {} values of 'IdealGasEnergy' for a ladder of {} "
            "temperatures; give one per temperature (or a single number for a rigid molecule)\n",
            component.name, component.idealGasEnergyLadder.size(), ladderTemperatures.size()));
      }
      std::size_t entry = replicaId;
      if (!onePerReplica)
      {
        const auto it = std::ranges::find(ladderTemperatures, system.temperature);
        if (it == ladderTemperatures.end()) continue;
        entry = static_cast<std::size_t>(std::distance(ladderTemperatures.begin(), it));
      }
      component.idealGasEnergy = component.idealGasEnergyLadder[entry];
    }
  }

  // One number, copied to every replica, is the energy of one temperature and one Hamiltonian: the mean
  // intramolecular energy of a flexible molecule in the ideal gas grows with the temperature (that of a rigid one
  // is a constant), and that of the molecule whose own Hamiltonian is scaled by solute tempering follows the
  // scaling. (Replicas of one temperature were passed without a look at their scalings.)
  if (ladderTemperatures.empty()) return;
  const System& first = systems.front();
  const bool severalTemperatures =
      std::ranges::any_of(systems, [&](const System& system) { return system.temperature != first.temperature; });
  for (std::size_t componentId = 0; componentId < first.components.size(); ++componentId)
  {
    const Component& reference = first.components[componentId];
    if (reference.rigid || reference.atoms.size() <= 1uz) continue;
    if (!reference.idealGasEnergy.has_value() || !reference.idealGasEnergyLadder.empty()) continue;
    const bool severalScalings = std::ranges::any_of(
        systems,
        [&](const System& system)
        {
          return (system.soluteTemperingComponent == componentId || first.soluteTemperingComponent == componentId) &&
                 system.soluteTemperingLambda != first.soluteTemperingLambda;
        });
    if (severalTemperatures)
    {
      throw std::runtime_error(std::format(
          "[Ideal-gas reference]: the 'IdealGasEnergy' of the flexible component '{}' is one number for a ladder of "
          "temperatures; the mean intramolecular energy of the ideal-gas molecule depends on the temperature: give a "
          "list with one value per temperature of the ladder\n",
          reference.name));
    }
    if (severalScalings)
    {
      throw std::runtime_error(std::format(
          "[Ideal-gas reference]: the 'IdealGasEnergy' of the flexible component '{}' is one number for replicas "
          "at several solute-tempering scalings of its Hamiltonian; the mean intramolecular energy of the ideal-gas "
          "molecule depends on the scaling: give a list with one value per replica\n",
          reference.name));
    }
  }
}

std::vector<std::vector<double>> Preparation::prepareIdealGasReferences(std::span<System> systems,
                                                                       std::span<const double> ladderTemperatures,
                                                                       std::span<const double> otherTemperatures,
                                                                       const IdealGasSettings& settings)
{
  const std::size_t numberOfComponents = systems.empty() ? 0uz : systems.front().components.size();
  std::vector<std::vector<double>> others(numberOfComponents, std::vector<double>(otherTemperatures.size(), 0.0));
  if (systems.empty()) return others;

  dropStaleWeights(systems);
  prepareIdealGasEnergies(systems, ladderTemperatures);

  // the weight of each replica, from the list that was given for the ladder
  for (System& system : systems)
  {
    for (Component& component : system.components)
    {
      if (component.idealGasRosenbluthWeightLadder.empty()) continue;
      if (component.idealGasRosenbluthWeightLadder.size() != ladderTemperatures.size())
      {
        throw std::runtime_error(std::format(
            "[Ideal-gas reference]: component '{}' has {} values of 'IdealGasRosenbluthWeight' for a ladder of {} "
            "temperatures; give one per temperature (or a single number for a rigid molecule)\n",
            component.name, component.idealGasRosenbluthWeightLadder.size(), ladderTemperatures.size()));
      }
      const auto it = std::ranges::find(ladderTemperatures, system.temperature);
      if (it == ladderTemperatures.end()) continue;
      const double weight = component.idealGasRosenbluthWeightLadder[static_cast<std::size_t>(
          std::distance(ladderTemperatures.begin(), it))];
      if (!(weight > 0.0))
      {
        throw std::runtime_error(std::format(
            "[Ideal-gas reference]: the 'IdealGasRosenbluthWeight' of component '{}' at {} K must be positive\n",
            component.name, system.temperature));
      }
      component.idealGasRosenbluthWeight = weight;
      component.idealGasRosenbluthWeightEstimate.reset();
    }
  }

  std::vector<double> temperatures;
  for (const System& system : systems) temperatures.push_back(system.temperature);
  const std::size_t numberOfSystems = temperatures.size();
  temperatures.insert(temperatures.end(), otherTemperatures.begin(), otherTemperatures.end());
  const bool oneTemperature =
      std::ranges::all_of(temperatures, [&](double T) { return T == temperatures.front(); });

  for (std::size_t componentId = 0; !oneTemperature && componentId < numberOfComponents; ++componentId)
  {
    const Component& reference = systems.front().components[componentId];
    if (!isFlexibleOpenComponent(reference))
    {
      // A rigid or single-site open component under a finite-cutoff charge method: the energy of the isolated
      // molecule ('System::isolatedChargeCorrectionEnergy', which the box adds to every insertion) is its
      // intramolecular energy, q(beta) = exp(-beta U), and its computed weight (setRigidChargeCorrectionWeights) is
      // exactly that. Its normalization L(beta) = -beta U enters the reweighting between the temperatures like the
      // one of a flexible molecule; left at zero, the reweighted states were biased by N (beta_k - beta) U.
      //
      // A flexible molecule that is not exchanged but probed (Widom) divides by the weight of the temperature of
      // its replica as well: one number given for the ladder is the weight of one temperature (it bypassed the
      // check of the swappable molecules below and was used at every temperature).
      if (!ladderTemperatures.empty() && !reference.rigid && reference.atoms.size() > 1uz &&
          reference.idealGasRosenbluthWeightLadder.empty() && reference.idealGasRosenbluthWeight.has_value() &&
          !reference.idealGasRosenbluthWeightEstimate.has_value() &&
          needsIdealGasRosenbluthWeight(systems.front(), componentId) &&
          std::ranges::any_of(systems, [&](const System& system) { return system.temperature != temperatures.front(); }))
      {
        throw std::runtime_error(std::format(
            "[Ideal-gas reference]: the 'IdealGasRosenbluthWeight' of the flexible component '{}' is one number for "
            "a ladder of temperatures; it depends on the temperature: give a list with one value per temperature, or "
            "leave it out to have it computed\n",
            reference.name));
      }
      if (!reference.swappable || reference.atoms.empty() || !(reference.rigid || reference.atoms.size() <= 1uz))
      {
        continue;
      }
      // A weight that was given is what the insertions that grow the molecule divide beta f by, at the replica it
      // was given for; the insertions that place the molecule whole take the energy of the isolated molecule off
      // their acceptance whatever the weight. (A weight that was given was skipped here, and the replicas were
      // reweighted as if they sampled beta f.)
      // (none with MBX, whose sampled energy does not hold the isolated-charge energy of the classical proposal)
      if (std::ranges::any_of(systems, [](const System& system) { return system.usesMBX(); })) continue;
      const double correction = systems.front().isolatedChargeCorrectionEnergy(referenceAtoms(reference, componentId));
      // Decided over all the replicas: the first one having no such energy (no charged pair within its cut-off)
      // ended this here, before the replicas whose own cut-off does give the molecule an energy were looked at, and
      // their normalizations were left unset. (A weight that is given does not by itself ask for a normalization:
      // without one the exchange takes the weight from the component.)
      std::vector<double> normalizations(numberOfSystems, 0.0);
      bool any = correction != 0.0;
      for (std::size_t i = 0; i < numberOfSystems; ++i)
      {
        const Component& component = systems[i].components[componentId];
        const bool dividesByGivenWeight = component.idealGasRosenbluthWeight.has_value() &&
                                          !component.idealGasRosenbluthWeightEstimate.has_value() &&
                                          insertionsDivideByIdealGasRosenbluthWeight(systems[i], componentId);
        normalizations[i] =
            dividesByGivenWeight
                ? component.logIdealGasRosenbluthWeight()
                // by the cut-off of the replica itself: an automatic cut-off follows the box of each replica
                : -systems[i].beta *
                      systems[i].isolatedChargeCorrectionEnergy(referenceAtoms(component, componentId));
        any = any || (!dividesByGivenWeight && normalizations[i] != 0.0);
      }
      if (!any) continue;
      for (std::size_t i = 0; i < numberOfSystems; ++i)
      {
        systems[i].components[componentId].logInsertionNormalization = normalizations[i];
      }
      for (std::size_t i = 0; i < otherTemperatures.size(); ++i)
      {
        others[componentId][i] = -correction / (Units::KB * otherTemperatures[i]);
      }
      continue;
    }
    // one number, copied to every replica of the ladder, is the weight of one temperature
    if (!ladderTemperatures.empty() && reference.idealGasRosenbluthWeightLadder.empty() &&
        reference.idealGasRosenbluthWeight.has_value() && !reference.idealGasRosenbluthWeightEstimate.has_value() &&
        std::ranges::any_of(systems, [&](const System& system) { return system.temperature != temperatures.front(); }))
    {
      throw std::runtime_error(std::format(
          "[Ideal-gas reference]: the 'IdealGasRosenbluthWeight' of the flexible component '{}' is one number for "
          "a ladder of temperatures; it depends on the temperature: give a list with one value per temperature, or "
          "leave it out to have it computed\n",
          reference.name));
    }

    const std::vector<IdealGasReference> references =
        idealGasReferences(systems.front(), componentId, temperatures, settings);
    for (std::size_t i = 0; i < numberOfSystems; ++i)
    {
      Component& component = systems[i].components[componentId];
      if (!component.idealGasRosenbluthWeight.has_value())
      {
        setComputedWeight(component, references[i]);
      }
      // ln(W_used Z_b) with Z_b = q / <W>: what the insertions of this replica divide beta f by. The insertions
      // that draw the conformation instead of growing it do not divide by the weight and sample beta f / q,
      // whatever weight was given.
      component.logInsertionNormalization = references[i].logPartitionFunction;
      if (insertionsDivideByIdealGasRosenbluthWeight(systems[i], componentId))
      {
        component.logInsertionNormalization.value() +=
            component.logIdealGasRosenbluthWeight() - references[i].logRosenbluthWeight;
      }
    }
    for (std::size_t i = 0; i < otherTemperatures.size(); ++i)
    {
      others[componentId][i] = references[numberOfSystems + i].logPartitionFunction;
    }
  }

  // What is still without a weight: every component on a ladder of one temperature, and the components that are
  // not exchanged with a reservoir but probed or converted. The systems are replicas: those of one temperature
  // share the weight.
  for (std::size_t componentId = 0; componentId < numberOfComponents; ++componentId)
  {
    // (of one temperature and one solute-tempering scaling: the replicas of a solute-tempering ladder are at one
    // temperature with intramolecular potentials and charges scaled by their own lambda, and took the weight of
    // the unscaled first replica)
    std::map<std::pair<double, double>, IdealGasReference> computed;
    for (System& system : systems)
    {
      Component& component = system.components[componentId];
      if (component.idealGasRosenbluthWeight.has_value()) continue;
      if (!needsIdealGasRosenbluthWeight(system, componentId)) continue;
      const std::pair<double, double> key{system.temperature, system.soluteTemperingLambda};
      auto it = computed.find(key);
      if (it == computed.end())
      {
        it = computed.emplace(key, idealGasRosenbluthWeight(system, componentId, settings)).first;
      }
      setComputedWeight(component, it->second);
    }
  }
  for (System& system : systems) setRigidChargeCorrectionWeights(system);
  setIsolatedChargeFreeEnergies(systems, settings);
  return others;
}
