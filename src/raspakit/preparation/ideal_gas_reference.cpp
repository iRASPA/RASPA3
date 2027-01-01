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
  // the energy of each grow with the Hamiltonian of another system, minus 'energy': filled on request only
  std::vector<double> energyDifference{};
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

  // ln of the weight of each grow for the Hamiltonian that is the given part of the way to that of the other system
  // (one: the other Hamiltonian itself)
  std::vector<double> logWeightTowardsOther(double part) const
  {
    std::vector<double> result(logWeight);
    for (std::size_t j = 0; j < result.size(); ++j) result[j] -= part * beta * energyDifference[j];
    return result;
  }

  double logMeanWeight() const { return logSum(0.0) - std::log(static_cast<double>(attempts)); }

  bool hasErrorEstimate() const { return !logWeight.empty() && attempts >= 2uz; }

  // the standard error of the mean weight over the mean weight (the grows are independent of each other): the
  // larger of the two when the weights of the decoupled molecule, or those halfway to the Hamiltonian of another
  // system, are asked for
  double relativeError() const
  {
    // (no error estimate from fewer than two grows: the largest number, not an infinity, which a comparison under
    // -ffast-math is free to call anything; 'hasErrorEstimate' is what the convergence test asks)
    if (!hasErrorEstimate()) return std::numeric_limits<double>::max();
    double error = relativeErrorOf(logWeight);
    if (!logDecoupledWeight.empty()) error = std::max(error, relativeErrorOf(logDecoupledWeight));
    if (!energyDifference.empty()) error = std::max(error, relativeErrorOf(logWeightTowardsOther(0.5)));
    return error;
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
// 'weighDecoupled' asks for the weights of the molecule with decoupled charges as well ('logDecoupledWeight'), and
// 'otherSystem' for the energies of the same conformations with the Hamiltonian of that system, at the same
// temperature ('energyDifference').
IdealGasGrows growIdealGas(const System& system, std::size_t componentId, std::size_t seed,
                           const Preparation::IdealGasSettings& settings, bool weighDecoupled = false,
                           const System* otherSystem = nullptr)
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
    std::vector<double> energyDifference{};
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
        if (otherSystem)
        {
          // (the atoms of a molecule carry its charges: those of the other system are its own, which solute tempering
          // scales. With the charges of the grown molecule the energy was that of neither of the two)
          const Component& otherComponent = otherSystem->components[componentId];
          std::vector<Atom> otherAtoms = growData->atoms;
          for (std::size_t j = 0; j < otherAtoms.size(); ++j)
          {
            otherAtoms[j].charge = otherComponent.atoms[j].charge;
            otherAtoms[j].type = otherComponent.atoms[j].type;
          }
          const double otherEnergy =
              otherComponent.intraMolecularPotentials
                  .computeInternalEnergies(otherSystem->forceField, otherSystem->simulationBox, otherAtoms)
                  .potentialEnergy() -
              otherSystem->ewaldIntraCoulombCompensationEnergy(componentId, otherAtoms) +
              otherSystem->isolatedChargeCorrectionEnergy(otherAtoms);
          chunk.energyDifference.push_back(otherEnergy - chunk.energy.back());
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
      grows.energyDifference.insert(grows.energyDifference.end(), chunk.energyDifference.begin(),
                                    chunk.energyDifference.end());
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

// ln sum_j exp(logWeights_j)
double logSumOfWeights(const std::vector<double>& logWeights)
{
  const double largest = *std::ranges::max_element(logWeights);
  double sum = 0.0;
  for (const double value : logWeights) sum += std::exp(value - largest);
  return largest + std::log(sum);
}

struct HamiltonianRatio
{
  double logRatio{0.0};
  // the disagreement of the ratios that the conformations of either Hamiltonian give alone
  double disagreement{0.0};
  double relativeError{0.0};
  bool converged{true};
};

// ln q / q_other at 'temperature', of the isolated molecule with the Hamiltonian of 'system' and that of 'other'
//
// From grows of both, each weighted with the mean of the two energies: the ratio of the two integrals to that of the
// mean is a step of half the width from either side. (Taken from the conformations of one of them in a step of the
// whole width, those that matter to the other can all be missing, and nothing tells.)
HamiltonianRatio hamiltonianRatio(const System& system, const System& other, std::size_t componentId,
                                  double temperature, const Preparation::IdealGasSettings& settings)
{
  // (systems of different molecules are no replicas of each other: nothing is exchanged between them)
  if (system.components[componentId].atoms.size() != other.components[componentId].atoms.size()) return {};
  System scratch = system;
  System scratchOther = other;
  setTemperature(scratch, temperature);
  setTemperature(scratchOther, temperature);
  const IdealGasGrows own = growIdealGas(scratch, componentId, 1500uz, settings, false, &scratchOther);
  const IdealGasGrows others = growIdealGas(scratchOther, componentId, 1501uz, settings, false, &scratch);
  const auto step = [](const IdealGasGrows& grows, double part)
  { return logSumOfWeights(grows.logWeightTowardsOther(part)) - logSumOfWeights(grows.logWeight); };
  return {.logRatio = step(others, 0.5) - step(own, 0.5),
          .disagreement = std::abs(step(others, 1.0) + step(own, 1.0)),
          .relativeError = std::max(own.relativeError(), others.relativeError()),
          .converged = own.converged && others.converged};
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

// Whether the isolated molecule of component 'componentId' has the same Hamiltonian in two systems, whatever their
// temperatures. The bonded terms are those of one definition, but for the scaling of solute tempering. The pairs that
// are not excluded are cut off as those between molecules are. Under the full Ewald summation a pair within the
// cut-off has the bare Coulomb energy; without its Fourier part, and under a finite-cutoff charge method, the energy
// depends on the damping as well, and under the latter that of the excluded pairs and of each charge does too.
bool sameIsolatedMolecule(const System& a, const System& b, std::size_t componentId)
{
  if (a.components.size() != b.components.size()) return false;
  const Component& componentA = a.components[componentId];
  const Component& componentB = b.components[componentId];
  const ForceField& fieldA = a.forceField;
  const ForceField& fieldB = b.forceField;
  const auto scaling = [componentId](const System& system)
  { return system.soluteTemperingComponent == componentId ? system.soluteTemperingLambda : 1.0; };
  if (componentA.name != componentB.name || componentA.rigid != componentB.rigid || scaling(a) != scaling(b) ||
      !std::ranges::equal(componentA.atoms, componentB.atoms, [](const Atom& atomA, const Atom& atomB)
                          { return atomA.type == atomB.type && atomA.charge == atomB.charge; }) ||
      fieldA.numberOfPseudoAtoms != fieldB.numberOfPseudoAtoms ||
      fieldA.cutOffMoleculeVDW != fieldB.cutOffMoleculeVDW || fieldA.data14.size() != fieldB.data14.size())
  {
    return false;
  }

  if (std::ranges::any_of(componentA.atoms, [](const Atom& atom) { return atom.charge != 0.0; }))
  {
    if (fieldA.useCharge != fieldB.useCharge || fieldA.chargeMethod != fieldB.chargeMethod ||
        fieldA.omitEwaldFourier != fieldB.omitEwaldFourier ||
        fieldA.omitInterInteractions != fieldB.omitInterInteractions)
    {
      return false;
    }
    if (fieldA.useCharge)
    {
      // (without the corrections of a finite-cutoff method the cut-off is that of the pairs that are not excluded)
      if (fieldA.cutOffCoulomb != fieldB.cutOffCoulomb)
      {
        bool cutOffMatters = fieldA.usesRealSpaceChargeCorrections();
        if (!cutOffMatters)
        {
          componentA.intraMolecularPotentials.forEachCoulombPair([&](std::size_t A, std::size_t B, double factor)
          {
            const double product = componentA.atoms[A].charge * componentA.atoms[B].charge;
            cutOffMatters = cutOffMatters || factor * product != 0.0;
          });
        }
        if (cutOffMatters) return false;
      }
      if (!fieldA.usesEwaldFourier() && (fieldA.EwaldAlpha != fieldB.EwaldAlpha ||
                                         fieldA.modifiedShiftedForceBeta != fieldB.modifiedShiftedForceBeta))
      {
        return false;
      }
    }
  }

  // The pairs of the types of the molecule: by the parameters that were given, and by whether the pair is shifted to
  // zero at its cut-off. (The quantum term of a Feynman-Hibbs pair, and with it the shift, follows the temperature.)
  const auto samePair = [&](std::size_t index, std::size_t typeA, std::size_t typeB, const VDWParameters& pairA,
                            const VDWParameters& pairB)
  {
    if (pairA.type != pairB.type || !(pairA.parameters == pairB.parameters) ||
        fieldA.shiftPotentials[index] != fieldB.shiftPotentials[index])
    {
      return false;
    }
    if (pairA.type == VDWParameters::Type::FeynmannHibbs)
    {
      return !fieldA.shiftPotentials[index] || fieldA.cutOffVDW(typeA, typeB) == fieldB.cutOffVDW(typeA, typeB);
    }
    return pairA.parameters2 == pairB.parameters2 && pairA.shift == pairB.shift;
  };
  std::set<std::size_t> types;
  for (const Atom& atom : componentA.atoms) types.insert(static_cast<std::size_t>(atom.type));
  for (const std::size_t typeA : types)
  {
    for (const std::size_t typeB : types)
    {
      const std::size_t index = typeA * fieldA.numberOfPseudoAtoms + typeB;
      if (!samePair(index, typeA, typeB, fieldA.data[index], fieldB.data[index])) return false;
      if (!fieldA.data14.empty() && !samePair(index, typeA, typeB, fieldA.data14[index], fieldB.data14[index]))
      {
        return false;
      }
    }
  }
  return true;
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
                   sameIsolatedMolecule(other, system, componentId);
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
// A molecule of one conformation (a rigid one, or a single site) has nothing to grow: its ideal-gas Rosenbluth weight
// is known, the Boltzmann factor of its energy in isolation. That is one, but for the energy a finite-cutoff charge
// method gives its charges, which the box adds to every insertion ('System::logIsolatedChargeWeightOfRigidComponent';
// none with the Ewald summation, without charges, or with MBX, whose sampled energy has none). A weight that was given
// does not change it: taken at its word, as it was, it only moved the activity that the growing insertions sample, and
// the loading belonged to another fugacity than the one reported. That holds for the 1.0 that is right with the Ewald
// summation under a finite cut-off as well.
void setWeightsOfOneConformation(std::span<System> systems)
{
  // what the rounding of a weight that was copied from an output changes its logarithm by is not worth a warning
  constexpr double rounding = 1.0e-4;
  std::set<std::size_t> told;
  for (System& system : systems)
  {
    for (std::size_t componentId = 0; componentId < system.components.size(); ++componentId)
    {
      Component& component = system.components[componentId];
      if (!(component.rigid || component.atoms.size() <= 1uz) || component.atoms.empty()) continue;
      const double logWeight = system.logIsolatedChargeWeightOfRigidComponent(componentId);
      // (without a weight the moves take it as one)
      if (component.logIdealGasRosenbluthWeight() == logWeight) continue;
      const bool given =
          component.idealGasRosenbluthWeight.has_value() && !component.idealGasRosenbluthWeightEstimate.has_value();
      // (once for the replicas of a component)
      if (given && std::abs(component.logIdealGasRosenbluthWeight() - logWeight) > rounding &&
          told.insert(componentId).second)
      {
        std::print(std::cerr,
                   "[Ideal-gas reference]: warning: the 'IdealGasRosenbluthWeight' of {} for component '{}' is not "
                   "used: the weight of a {} is known, {}\n",
                   component.idealGasRosenbluthWeight.value(), component.name,
                   component.atoms.size() <= 1uz ? "single atom" : "rigid molecule",
                   logWeight == 0.0 ? std::string("one")
                                    : std::format("exp({:.8g}) at {} K for its charges with a finite cut-off",
                                                  logWeight, system.temperature));
      }
      setComputedWeight(component, Preparation::IdealGasReference{.temperature = system.temperature,
                                                                  .logRosenbluthWeight = logWeight,
                                                                  .relativeError = 0.0,
                                                                  .numberOfGrows = 0uz,
                                                                  .converged = true});
    }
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
  }
  setWeightsOfOneConformation(systems);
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
            "temperatures; give one per temperature (or none for a rigid molecule, whose weight is known)\n",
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
  setWeightsOfOneConformation(systems);

  std::vector<double> temperatures;
  for (const System& system : systems) temperatures.push_back(system.temperature);
  const std::size_t numberOfSystems = temperatures.size();
  temperatures.insert(temperatures.end(), otherTemperatures.begin(), otherTemperatures.end());
  const bool oneTemperature =
      std::ranges::all_of(temperatures, [&](double T) { return T == temperatures.front(); });
  // one number that was given for a molecule with conformations, on a ladder that holds several temperatures
  const bool severalTemperatures =
      !ladderTemperatures.empty() &&
      std::ranges::any_of(systems, [&](const System& system) { return system.temperature != temperatures.front(); });
  const auto hasOneGivenWeight = [](const Component& component)
  {
    return !component.rigid && component.atoms.size() > 1uz && component.idealGasRosenbluthWeightLadder.empty() &&
           component.idealGasRosenbluthWeight.has_value() && !component.idealGasRosenbluthWeightEstimate.has_value();
  };

  for (std::size_t componentId = 0; !oneTemperature && componentId < numberOfComponents; ++componentId)
  {
    // Decided over all the replicas: with a first one that does not exchange the molecule, none of them got a
    // normalization, and every exchange between the temperatures of the others was refused without a word.
    const auto open = std::ranges::find_if(systems, [&](const System& system)
                                           { return isFlexibleOpenComponent(system.components[componentId]); });
    const Component& reference = (open != systems.end() ? *open : systems.front()).components[componentId];
    if (open == systems.end())
    {
      // A rigid or single-site open component under a finite-cutoff charge method: the energy of the isolated
      // molecule ('System::isolatedChargeCorrectionEnergy', which the box adds to every insertion) is its
      // intramolecular energy, q(beta) = exp(-beta U), and its weight ('setWeightsOfOneConformation') is
      // exactly that. Its normalization L(beta) = -beta U enters the reweighting between the temperatures like the
      // one of a flexible molecule; left at zero, the reweighted states were biased by N (beta_k - beta) U.
      //
      // A flexible molecule that is not exchanged but probed (Widom) divides by the weight of the temperature of
      // its replica as well: one number given for the ladder is the weight of one temperature (it bypassed the
      // check of the swappable molecules below and was used at every temperature).
      if (severalTemperatures && std::ranges::any_of(systems, [&](const System& system)
      {
        return hasOneGivenWeight(system.components[componentId]) && needsIdealGasRosenbluthWeight(system, componentId);
      }))
      {
        throw std::runtime_error(std::format(
            "[Ideal-gas reference]: the 'IdealGasRosenbluthWeight' of the flexible component '{}' is one number for "
            "a ladder of temperatures; it depends on the temperature: give a list with one value per temperature, or "
            "leave it out to have it computed\n",
            reference.name));
      }
      const auto exchanged = std::ranges::find_if(
          systems, [&](const System& system) { return system.components[componentId].swappable; });
      if (exchanged == systems.end() || reference.atoms.empty() || !(reference.rigid || reference.atoms.size() <= 1uz))
      {
        continue;
      }
      // (The insertions that grow the molecule divide by the weight, and those that place it whole take the energy of
      // the isolated molecule off their acceptance: the same factor. None with MBX, whose sampled energy does not hold
      // the isolated-charge energy of the classical proposal.)
      if (std::ranges::any_of(systems, [](const System& system) { return system.usesMBX(); })) continue;
      // Decided over all the replicas: the first one having no such energy (no charged pair within its cut-off)
      // ended this here, before the replicas whose own cut-off does give the molecule an energy were looked at, and
      // their normalizations were left unset. The energy at the other temperatures is that of the first replica that
      // exchanges the molecule, as it is for a flexible one.
      std::vector<double> normalizations(numberOfSystems, 0.0);
      bool any = false;
      for (std::size_t i = 0; i < numberOfSystems; ++i)
      {
        // by the cut-off of the replica itself: an automatic cut-off follows the box of each replica
        normalizations[i] = systems[i].logIsolatedChargeWeightOfRigidComponent(componentId);
        any = any || normalizations[i] != 0.0;
      }
      if (!any) continue;
      const double correction =
          -exchanged->logIsolatedChargeWeightOfRigidComponent(componentId) / exchanged->beta;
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
    if (severalTemperatures && std::ranges::any_of(systems, [&](const System& system)
    {
      const Component& component = system.components[componentId];
      return hasOneGivenWeight(component) &&
             (isFlexibleOpenComponent(component) || needsIdealGasRosenbluthWeight(system, componentId));
    }))
    {
      throw std::runtime_error(std::format(
          "[Ideal-gas reference]: the 'IdealGasRosenbluthWeight' of the flexible component '{}' is one number for "
          "a ladder of temperatures; it depends on the temperature: give a list with one value per temperature, or "
          "leave it out to have it computed\n",
          reference.name));
    }

    // The replicas by the Hamiltonian their isolated molecule has: systems that were declared one by one can differ in
    // their cut-offs, and an automatic cut-off follows the box of each. The references of the first replica were
    // given to all of them, which is another weight (by several k_B T under a finite-cutoff charge method).
    std::vector<std::size_t> representative(numberOfSystems);
    for (std::size_t i = 0; i < numberOfSystems; ++i)
    {
      while (representative[i] < i && !sameIsolatedMolecule(systems[representative[i]], systems[i], componentId))
        ++representative[i];
    }
    const std::size_t scale = representative[static_cast<std::size_t>(std::distance(systems.begin(), open))];
    std::map<std::size_t, std::vector<double>> temperaturesOf;
    for (std::size_t i = 0; i < numberOfSystems; ++i) temperaturesOf[representative[i]].push_back(temperatures[i]);

    // The configuration integrals of all of them are on one scale, that of the first one that is open: its own at
    // the temperatures of its replicas and at the others, and the ratio to it at the lowest temperature of each of
    // the others, by the weight that the conformations of one have with the Hamiltonian of the other.
    std::vector<double> scaleTemperatures = temperaturesOf[scale];
    scaleTemperatures.insert(scaleTemperatures.end(), otherTemperatures.begin(), otherTemperatures.end());
    for (const auto& [id, own] : temperaturesOf)
    {
      if (id != scale) scaleTemperatures.push_back(std::ranges::min(own));
    }
    const std::vector<IdealGasReference> scaleReferences =
        idealGasReferences(systems[scale], componentId, scaleTemperatures, settings);
    std::size_t next = temperaturesOf[scale].size();
    for (std::size_t i = 0; i < otherTemperatures.size(); ++i)
    {
      others[componentId][i] = scaleReferences[next++].logPartitionFunction;
    }

    for (const auto& [id, own] : temperaturesOf)
    {
      std::vector<IdealGasReference> references = scaleReferences;
      if (id != scale)
      {
        references = idealGasReferences(systems[id], componentId, own, settings);
        const IdealGasReference& onTheScale = scaleReferences[next++];
        const HamiltonianRatio ratio =
            hamiltonianRatio(systems[id], systems[scale], componentId, std::ranges::min(own), settings);
        for (IdealGasReference& value : references)
        {
          value.logPartitionFunction += onTheScale.logPartitionFunction + ratio.logRatio;
          value.logPartitionFunctionError += onTheScale.logPartitionFunctionError + ratio.disagreement;
          value.relativeError = std::max(value.relativeError, ratio.relativeError);
          value.converged = value.converged && ratio.converged;
        }
      }
      std::size_t member = 0;
      for (std::size_t i = 0; i < numberOfSystems; ++i)
      {
        if (representative[i] != id) continue;
        const IdealGasReference& value = references[member++];
        Component& component = systems[i].components[componentId];
        if (!component.idealGasRosenbluthWeight.has_value())
        {
          setComputedWeight(component, value);
        }
        // ln(W_used Z_b) with Z_b = q / <W>: what the insertions of this replica divide beta f by. The insertions
        // that draw the conformation instead of growing it do not divide by the weight and sample beta f / q,
        // whatever weight was given.
        component.logInsertionNormalization = value.logPartitionFunction;
        if (insertionsDivideByIdealGasRosenbluthWeight(systems[i], componentId))
        {
          component.logInsertionNormalization.value() +=
              component.logIdealGasRosenbluthWeight() - value.logRosenbluthWeight;
        }
      }
    }
  }

  // What is still without a weight: every component on a ladder of one temperature, and the components that are
  // not exchanged with a reservoir but probed or converted. The systems are replicas: those of one temperature and
  // one Hamiltonian of the isolated molecule share the weight.
  for (std::size_t componentId = 0; componentId < numberOfComponents; ++componentId)
  {
    // (the replicas of a solute-tempering ladder are at one temperature, with intramolecular potentials and charges
    // scaled by their own lambda, and systems that were declared one by one have cut-offs of their own: they took
    // the weight of the first replica at their temperature)
    std::vector<std::pair<const System*, IdealGasReference>> computed;
    for (System& system : systems)
    {
      Component& component = system.components[componentId];
      if (component.idealGasRosenbluthWeight.has_value()) continue;
      if (!needsIdealGasRosenbluthWeight(system, componentId)) continue;
      auto it = std::ranges::find_if(computed,
                                     [&](const auto& entry)
                                     {
                                       return entry.first->temperature == system.temperature &&
                                              sameIsolatedMolecule(*entry.first, system, componentId);
                                     });
      if (it == computed.end())
      {
        it = computed.emplace(computed.end(), &system, idealGasRosenbluthWeight(system, componentId, settings));
      }
      setComputedWeight(component, it->second);
    }
  }
  setIsolatedChargeFreeEnergies(systems, settings);
  return others;
}
