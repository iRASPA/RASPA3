module;

module mbx_monte_carlo;

import std;

import json;
import randomnumbers;
import averages;
import system;
import framework;
import component;
import atom;
import double3;
import units;
import finite_double;
import running_energy;
import property_lambda_probability_histogram;
import transition_matrix;
import move_statistics;
import mc_moves;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import mc_moves_acceptance;
import mbx_engine;
import mbx_state;
import mbx_block_clock;
import mbx_proposal_performance;

namespace
{
std::size_t readStepCount(const char* option)
{
  const char* value = std::getenv(option);
  if (!value) return 0;
  const std::string_view text(value);
  std::size_t steps{};
  const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), steps);
  if (text.empty() || error != std::errc{} || end != text.data() + text.size())
    throw std::invalid_argument(std::format("{} requires a non-negative integer", option));
  return steps;
}
}  // namespace

std::size_t configuredMBXBlockLength(const System& system)
{
  return system.mbx.cbmcBlockLength ? *system.mbx.cbmcBlockLength : readStepCount("RASPA_MBX_CBMC_BLOCK");
}

namespace
{
void validateGrandBlock(const std::vector<System>& systems)
{
  if (systems.size() != 1) throw std::invalid_argument("MBX CBMC blocks require one box");
  const auto& s = systems.front();
  if (!s.usesMBX() || s.components.empty() || (s.framework && s.framework->hasMobileAtoms()) ||
      std::ranges::any_of(s.components, [](const Component& c) { return !c.rigid || c.hasFractionalMolecule; }) ||
      std::ranges::any_of(s.numberOfFractionalMoleculesPerComponent, [](std::size_t n) { return n != 0; }) ||
      s.tmmc.doTMMC || s.tmmc.joint)
    throw std::invalid_argument(
        "MBX blocks require rigid integer molecules in one bulk box or fixed framework without transition-matrix sampling");
  // (a block length of RASPA_MBX_CBMC_BLOCK is not the option that 'System::validateMBX' tests: what is refused
  // there with the option, and not covered above, is refused here for both)
  if (!s.forceField.orientationRows.empty())
    throw std::invalid_argument("MBX blocks are unsupported with orientational host terms");
  if (!s.mbx.mutualInduction)
    throw std::invalid_argument("MBX blocks need the mutual induction: they are unsupported with "
                                "'MBXMutualInduction' false");

  if (s.mbx.blockClassicalReference.value_or(false) && s.mbx.blockGuestEwald.value_or(false))
    throw std::invalid_argument("MBXBlockClassicalReference and MBXBlockGuestEwald are mutually exclusive");
  if (s.mbx.blockClassicalReference.value_or(false) &&
      (s.components.size() != 1 || s.components.front().atoms.size() != 3 ||
       (s.components[0].name != "co2" && (s.components[0].name != "h2o" || s.framework))))
    throw std::invalid_argument("The classical MBX block reference supports one rigid CO2 component or bulk rigid water");
  bool volume{}, exchange{};
  for (const Component& component : s.components)
  {
    const auto& probabilities = component.mc_moves_probabilities.probabilities;
    for (std::size_t i = 0; i < probabilities.size(); ++i)
    {
      if (probabilities[i] == 0.0) continue;
      switch (static_cast<Move::Types>(i))
      {
        case Move::Types::VolumeChange: volume = true; break;
        case Move::Types::SwapCBMC: exchange = true; break;
        case Move::Types::Translation:
        case Move::Types::Rotation:
        case Move::Types::ReinsertionCBMC: break;
        default: throw std::invalid_argument(
            "MBX blocks support translation, rotation, CBMC insertion/deletion and reinsertion, and bulk isotropic volume moves");
      }
    }
  }
  if (volume && (s.framework || s.hasExternalField || exchange))
    throw std::invalid_argument("MBX block volume moves require a fixed-composition bulk box without an external field");
}

// The ordinary driver draws uniformly over movable components, then draws from the selected component's
// own move table. Condition that joint distribution on volume or on molecular moves; weights from
// different component tables must first be normalized separately.
struct GrandBlockMoves
{
  explicit GrandBlockMoves(const System& s)
  {
    const auto vol = std::to_underlying(Move::Types::VolumeChange);
    if (std::ranges::none_of(s.components, [](const Component& c) {
          return c.mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0;
        })) return;

    for (std::size_t k = 0; k < s.components.size(); ++k)
    {
      const auto weights = s.components[k].mc_moves_probabilities.normalizedMap();
      volumeWeights.push_back(weights[vol]);
      volumeMass += weights[vol];
      for (std::size_t i = 0; i < weights.size(); ++i)
      {
        if (i == vol || weights[i] == 0.0) continue;
        molecularMoves.emplace_back(k, static_cast<Move::Types>(i));
        molecularWeights.push_back(weights[i]);
        molecularMass += weights[i];
      }
    }
  }

  bool chooseVolume(RandomNumber& random, std::size_t m) const
  {
    if (volumeWeights.empty()) return false;
    if (molecularMoves.empty()) return true;
    // A volume transition costs one attempt, a molecular block m. Keep the configured fraction of
    // elementary attempts that change the volume, independently of the physical state.
    const double volume = static_cast<double>(m) * volumeMass;
    return random.uniform() < volume / (volume + molecularMass);
  }

  std::vector<std::pair<std::size_t, Move::Types>> molecularMoves;
  std::vector<double> molecularWeights, volumeWeights;
  double volumeMass{}, molecularMass{};
};

void performBlockMove(RandomNumber& random, System& s, std::size_t component, std::optional<Move::Types> move,
                      std::size_t currentBin, std::size_t& fractionalSystem, bool production)
{
  if (production)
    MC_Moves::performRandomMoveProduction(random, s, s, component, fractionalSystem, currentBin, move);
  else
  {
    MC_Moves::performRandomMoveEquilibration(random, s, s, component, fractionalSystem, move);
    s.components[component].lambdaGC.sampleOccupancy(false);
  }
}

double mbxStateEnergy(const System& s, std::array<double, 7>* terms = nullptr)
{
  return s.mbxEnergy(0, {}, {}, terms);
}

std::uint64_t blockPositionHash(const System& s)
{
  std::uint64_t h = 14695981039346656037ULL;
  for (const Atom& atom : s.spanOfMoleculeAtoms())
    for (double c : {atom.position.x, atom.position.y, atom.position.z})
    {
      h ^= std::bit_cast<std::uint64_t>(c);
      h *= 1099511628211ULL;
    }
  return h;
}

bool useGuestEwaldReference(const System& s)
{
  if (!s.mbx.blockGuestEwald.value_or(false)) return false;
  const std::string reason = s.mbxGuestEwaldIneligibility();
  if (reason.empty()) return true;
  static std::atomic_flag reported;
  if (!reported.test_and_set()) std::println(std::cerr, "MBX block guest Ewald reference is not used: {}", reason);
  return false;
}

class BlockSurrogateScope
{
 public:
  BlockSurrogateScope(System& s, bool guestEwald = false, bool classical = false)
      : system(s),
        logEnabled(s.writeEnergyLog),
        surrogate(s.mbx.blockSurrogate),
        classicalActive(s.mbx.blockClassicalActive),
        guestEwaldActive(s.mbx.blockGuestEwaldActive)
  {
    system.writeEnergyLog = false;  // Inner moves use the reference potential of the block.
    system.mbx.blockClassicalActive = classical;
    system.mbx.blockSurrogate = !classical;
    system.mbx.blockGuestEwaldActive = guestEwald;
  }
  ~BlockSurrogateScope()
  {
    system.mbx.blockGuestEwaldActive = guestEwaldActive;
    system.mbx.blockSurrogate = surrogate;
    system.mbx.blockClassicalActive = classicalActive;
    system.writeEnergyLog = logEnabled;
  }
  BlockSurrogateScope(const BlockSurrogateScope&) = delete;
  BlockSurrogateScope& operator=(const BlockSurrogateScope&) = delete;
 private:
  System& system;
  bool logEnabled;
  bool surrogate;
  bool classicalActive;
  bool guestEwaldActive;
};

// Save the original configuration while generating the block proposal.
void exchangeGrandBlockState(System& s, MBXGrandBlockClock::PhysicalState& saved)
{
  std::apply([&](auto&... live) {
    std::apply([&](auto&... fields) { (std::swap(live, fields), ...); }, saved);
  }, grandBlockState(s));
  // In a bulk open ensemble the COM constraint changes when the integer population crosses one.
  s.updateCenterOfMassConstraint();
  // The cell list caches indices and positions even for moves that preserve N.
  s.invalidateCellList();
}

void performGrandBlockSegment(System& s, RandomNumber& random, MBXGrandBlockClock& clock,
                              std::size_t length, std::size_t steps, std::size_t currentBin,
                              std::size_t& fractionalSystem, bool production, const GrandBlockMoves& moves)
{
  // Propose with the block reference and correct to the mutually polarizable target at its endpoint.
  if (!s.mbx.mutualInduction)
    throw std::runtime_error("An MBX polarization block needs the mutual induction ('MBXMutualInduction')");
  const bool trace = std::getenv("RASPA_MBX_TRACE_BLOCKS") != nullptr;
  const bool collectWasteRecycling = production && clock.wasteRecycling.enabled && clock.attempted + steps == length;
  std::vector<std::size_t> oldCounts, trialCounts;
  if (collectWasteRecycling) oldCounts = s.numberOfIntegerMoleculesPerComponent;
  const auto oldN = s.numberOfMolecules();
  const auto oldHash = trace ? blockPositionHash(s) : 0;
  const bool continuing = clock.candidate.has_value();
  if (!continuing)
  {
    clock.classicalReference = s.mbx.blockClassicalReference.value_or(false);
    clock.guestEwaldReference = !clock.classicalReference && useGuestEwaldReference(s);
    clock.pendingGPUPME = s.mbx.useGPUPME;
    clock.pendingHostField = s.mbxBlockUsesHostField();
  }
  else if (clock.guestEwaldReference)
  {
    if (const auto reason = s.mbxGuestEwaldIneligibility(); !reason.empty())
      throw std::runtime_error(std::format(
          "The pending MBX block uses the guest Ewald reference, but the system is not eligible now: {}", reason));
  }
  // Earlier archives only recorded device choices on System. Preserve the existing
  // restart checks for those runs, then pin the effective choices on the pending block.
  if (continuing)
  {
    if (!clock.pendingGPUPME) clock.pendingGPUPME = s.mbx.useGPUPME;
    if (!clock.pendingHostField) clock.pendingHostField = s.mbxBlockUsesHostField();
    if (*clock.pendingGPUPME != s.mbx.useGPUPME || *clock.pendingHostField != s.mbxBlockUsesHostField())
      throw std::runtime_error("A pending MBX block requires the original PME device and framework field mode");
  }
  const bool guestEwald = clock.guestEwaldReference;
  const bool classical = clock.classicalReference;
  if (!continuing && !clock.retainedInduction)
  {
    std::array<double, 7> retainedTerms{};
    if (classical)
      s.runningEnergies = s.computeMBXEnergies(nullptr, retainedTerms);
    else
      s.runningEnergies.mbxEnergy = mbxStateEnergy(s, &retainedTerms);
    clock.retainedInduction = retainedTerms[6] / Units::EnergyToKCalPerMol;
  }
  if (!continuing && guestEwald && !clock.retainedGap)
    clock.retainedGap = s.mbxGuestEwaldGap().gap / Units::EnergyToKCalPerMol;
  const auto oldEnergy = s.runningEnergies;
  if (continuing)
    exchangeGrandBlockState(s, *clock.candidate);
  else
  {
    clock.candidate.emplace(grandBlockState(s));
    clock.length = length;
    clock.attempted = clock.insertions = clock.deletions = 0;
  }

  // The ordinary reference includes direct polarization. The incremental Ewald reference uses permanent charges.
  // Their endpoint corrections are the mutual induction and the full target-minus-reference gap, respectively.
  double candidateInduction{}, candidateMutual{}, logRatio{}, uniform{}, trialPotentialEnergy{};
  MBXGuestEwaldGap gap{};
  double candidateGap{}, gapError{}, candidateTarget{}, candidateReference{}, referenceDrift{};
  std::size_t candidateN{};
  std::uint64_t candidateHash{};
  bool accepted{};
  std::array<double, 7> exactTerms{};
  try
  {
    {
      BlockSurrogateScope surrogate(s, guestEwald, classical);
      if (!continuing && classical)
      {
        s.runningEnergies = s.computeClassicalEnergies();
        clock.oldGap = oldEnergy.potentialEnergy() - s.runningEnergies.potentialEnergy();
        clock.oldInduction = *clock.retainedInduction;
      }
      else if (!continuing)
      {
        std::array<double, 7> referenceTerms{};
        s.runningEnergies.mbxEnergy = mbxStateEnergy(s, &referenceTerms);
        clock.oldInduction = *clock.retainedInduction;
        clock.oldDirect = referenceTerms[6] / Units::EnergyToKCalPerMol;
        if (guestEwald) clock.oldGap = *clock.retainedGap;
      }
      else if (std::exchange(clock.restoredGuestEwaldCandidate, false))
      {
        const double fresh = mbxStateEnergy(s);
        clock.restoredCorrection = fresh - s.runningEnergies.mbxEnergy;
        const double scale = std::max({1.0, std::abs(fresh), std::abs(s.runningEnergies.mbxEnergy)});
        if (!isFiniteDouble(clock.restoredCorrection) || std::abs(clock.restoredCorrection) > 1e-8 * scale)
          throw std::runtime_error("Guest Ewald reference energy in the checkpoint disagrees with a fresh evaluation");
      }
      for (std::size_t j = 0; j < steps; ++j)
      {
        const auto beforeN = s.numberOfMolecules();
        // Rejections and moves unavailable in an empty box count toward the block length.
        if (moves.volumeWeights.empty())
        {
          // Preserve the single-component production sequence; mixtures use the ordinary component draw.
          const auto component = production && s.components.size() == 1 ? 0uz : s.randomComponent(random);
          performBlockMove(random, s, component, std::nullopt, currentBin, fractionalSystem, production);
        }
        else
        {
          if (moves.molecularMoves.empty())
            throw std::runtime_error("A pending MBX block can not continue: the moves of the molecules are gone");
          const auto [component, move] = moves.molecularMoves[random.categoricalDistribution(moves.molecularWeights)];
          performBlockMove(random, s, component, move, currentBin, fractionalSystem, production);
        }
        const auto afterN = s.numberOfMolecules();
        clock.insertions += afterN > beforeN;
        clock.deletions += afterN < beforeN;
        ++clock.attempted;
      }
    }
    if (clock.attempted < clock.length)
    {
      exchangeGrandBlockState(s, *clock.candidate);
      return;
    }
    candidateN = s.numberOfMolecules();
    if (trace) candidateHash = blockPositionHash(s);
    const double candidateSurrogate = s.runningEnergies.mbxEnergy + clock.restoredCorrection;
    double candidateMBX{};
    if (classical)
    {
      // Compare the sum of all accepted inner differences with an independent full classical evaluation.
      // The classical grand-canonical moves use the same fugacity, volume, ideal reference weight and
      // reverse Rosenbluth sampling as the target. Only the difference of potential energies remains.
      const double incremental = s.runningEnergies.potentialEnergy();
      candidateReference = s.computeClassicalEnergies().potentialEnergy();
      referenceDrift = incremental - candidateReference;
      if (!isFiniteDouble(referenceDrift) ||
          std::abs(referenceDrift) > 1e-8 * std::max({1.0, std::abs(incremental), std::abs(candidateReference)}))
        throw std::runtime_error(std::format("Classical MBX block reference energy drift: {}", referenceDrift));
      // In this single-component rigid-molecule block the cell and site parameters are fixed.
      // Compare every position, including N through the range length, before reusing a self-transition.
      const bool unchanged = std::ranges::equal(s.atomData, std::get<0>(*clock.candidate), [](const Atom& a, const Atom& b)
      {
        return a.position.x == b.position.x && a.position.y == b.position.y && a.position.z == b.position.z;
      });
      if (unchanged)
      {
        s.runningEnergies = oldEnergy;
        candidateInduction = clock.oldInduction;
        if (s.writeEnergyLog) (void)mbxStateEnergy(s, &exactTerms);
      }
      else
      {
        s.runningEnergies = s.computeMBXEnergies(nullptr, exactTerms);
        candidateInduction = exactTerms[6] / Units::EnergyToKCalPerMol;
      }
      candidateTarget = s.runningEnergies.potentialEnergy();
      candidateGap = unchanged ? clock.oldGap : candidateTarget - candidateReference;
      logRatio = -s.beta * (candidateGap - clock.oldGap);
    }
    else
    {
      candidateMBX = mbxStateEnergy(s, &exactTerms);
      candidateInduction = exactTerms[6] / Units::EnergyToKCalPerMol;
    }
    if (guestEwald)
    {
      // The memo gives the full terms of the evaluation above. The reference terms are recalculated from the
      // coordinates, independently of the incremental state of the inner moves.
      gap = s.mbxGuestEwaldGap();
      candidateGap = gap.gap / Units::EnergyToKCalPerMol;
      gapError = (candidateMBX - candidateSurrogate) - candidateGap;
      const double scale = std::max({1.0, std::abs(candidateSurrogate), std::abs(candidateMBX)});
      if (!isFiniteDouble(gapError) || std::abs(gapError) > 1e-8 * scale)
        throw std::runtime_error(std::format(
            "MBX energy mismatch at the proposed configuration (full minus guest Ewald reference minus gap): {}",
            gapError));
      // Both host-guest values come from the framework field cache, thus they agree to round-off (kcal/mol).
      // With MBX_GPU_FRAMEWORK_FIELD the device samples that field for MBX, and a device in single precision
      // (Metal, OpenCL without doubles) has it to some 1e-5 of the energy: the two then agree to its rounding.
      // The acceptance does not use this difference: the gap has the term of MBX in both of its energies.
      const double hostTolerance = s.mbx.engine.statistics.gpuFrameworkCalls > 0 ? 1e-4 : 1e-8;
      const double hostError = gap.hostGuestMBX - gap.hostGuestReference;
      if (!isFiniteDouble(hostError) ||
          std::abs(hostError) > hostTolerance * std::max(1.0, std::abs(gap.hostGuestMBX)))
        throw std::runtime_error(std::format(
            "MBX host-guest permanent energy mismatch at the proposed configuration (MBX minus field cache): {} "
            "kcal/mol",
            hostError));
      // candidateGap and clock.oldGap come from direct evaluations, not from the running reference energy. Thus
      // restoredCorrection applies only to the check above, and not to the ratio.
      logRatio = -s.beta * (candidateGap - clock.oldGap);
    }
    else if (!classical)
    {
      std::array<double, 7> referenceTerms{};
      {
        // (the reference energy of the proposed configuration is that of its last accepted inner move: remembered)
        BlockSurrogateScope surrogate(s);
        (void)mbxStateEnergy(s, &referenceTerms);
      }
      candidateMutual = candidateInduction - referenceTerms[6] / Units::EnergyToKCalPerMol;
      const double error = (candidateMBX - candidateSurrogate) - candidateMutual;
      const double scale = std::max({1.0, std::abs(candidateSurrogate), std::abs(candidateMBX)});
      if (!isFiniteDouble(error) || std::abs(error) > 1e-8 * scale)
        throw std::runtime_error(std::format(
            "MBX energy mismatch at the proposed configuration (full minus reference minus mutual induction): {}",
            error));
      logRatio = -s.beta * (candidateMutual - (clock.oldInduction - clock.oldDirect));
    }
    if (!isFiniteDouble(logRatio)) throw std::runtime_error("Nonfinite log Metropolis ratio for the MBX block proposal");
    uniform = random.uniform();
    // (not log(uniform): the uniform number can be zero, and the infinity of its logarithm is not defined under
    // the fast-math flags)
    accepted = uniform < MC_Moves::boundedExp(logRatio);
    if (!classical) s.runningEnergies.mbxEnergy = candidateMBX;
    if (collectWasteRecycling)
    {
      trialPotentialEnergy = s.runningEnergies.potentialEnergy();
      trialCounts = s.numberOfIntegerMoleculesPerComponent;
    }
    if (!accepted) exchangeGrandBlockState(s, *clock.candidate);
  }
  catch (...)
  {
    exchangeGrandBlockState(s, *clock.candidate);
    clock.candidate.reset();
    clock.restoredCorrection = 0.0;
    clock.length = clock.attempted = 0;
    throw;
  }
  if (collectWasteRecycling)
  {
    // Average the observables of the two configurations using the block acceptance probability.
    const double alpha = std::exp(std::min(0.0, logRatio));
    const double oldPotentialEnergy = oldEnergy.potentialEnergy();
    clock.wasteRecycling.observe(alpha, oldCounts, trialCounts, oldPotentialEnergy, trialPotentialEnergy);
    if (trace && oldCounts.size() > 1)
      for (std::size_t i = 0; i < oldCounts.size(); ++i)
        std::println(std::cout, "MBX_BLOCK_WR_COMPONENT,{},{},{},{},{:.17g}", clock.completed, i, oldCounts[i],
                     trialCounts[i], alpha);
    if (trace)
      std::println(std::cout, "MBX_BLOCK_WR,{},{},{},{:.17g},{:.17g},{:.17g}", clock.completed, oldN, candidateN,
                   oldPotentialEnergy, trialPotentialEnergy, alpha);
  }
  if (production && accepted)
  {
    const auto component = s.components.size() == 1 ? 0uz : std::numeric_limits<std::size_t>::max();
    const auto label = classical ? "cbmc_classical_block" : guestEwald ? "cbmc_guest_ewald_block" : "cbmc_induction_block";
    s.writeAcceptedEnergyLog(label, component, s.runningEnergies, exactTerms,
                             s.runningEnergies.potentialEnergy() - oldEnergy.potentialEnergy(),
                             std::exp(std::min(0.0, logRatio)));
  }
  if (trace)
    std::println(std::cout,
                 "{},{},{},{},{},{},{},{},{:.17g},{:.17g},{:.17g},{:.17g},{},{},{},{},{:.17g},{:.17g},{:.17g}",
                 production ? "MBX_BLOCK" : "MBX_EQUIL_BLOCK", clock.completed, clock.length, oldN, candidateN, s.numberOfMolecules(), clock.insertions, clock.deletions,
                 clock.oldInduction, candidateInduction, logRatio, uniform, accepted ? 1 : 0,
                 oldHash, candidateHash, blockPositionHash(s), s.runningEnergies.potentialEnergy(),
                 guestEwald || classical ? clock.oldGap : clock.oldInduction - clock.oldDirect,
                 guestEwald || classical ? candidateGap : candidateMutual);
  if (trace && classical)
    std::println(std::cout, "MBX_FF_BLOCK,{},{},{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{},{:.17g}",
                 clock.completed, production ? 1 : 0, oldEnergy.potentialEnergy(), oldEnergy.potentialEnergy() - clock.oldGap,
                 candidateTarget, candidateReference, s.beta, logRatio, uniform, accepted ? 1 : 0, referenceDrift);
  // Gaps, beta and the error in internal units; the energy terms in kcal/mol.
  if (trace && guestEwald)
    std::println(std::cout,
                 "MBX_GE_BLOCK,{},{},{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{},{:.17g},{:.17g},{:.17g},{:.17g},"
                 "{:.17g},{:.17g}",
                 clock.completed, production ? 1 : 0, clock.oldGap, candidateGap, s.beta, logRatio, uniform,
                 accepted ? 1 : 0, gap.induction, gap.hostGuestMBX, gap.hostGuestReference, gap.guestGuestPME,
                 gap.guestGuestDirect, gapError);
  clock.retainedInduction = accepted ? candidateInduction : clock.oldInduction;
  if (guestEwald)
    clock.retainedGap = accepted ? candidateGap : clock.oldGap;
  else
    clock.retainedGap.reset();
  clock.restoredCorrection = 0.0;
  if (auto* meter = mbxProposalMeterFor(&s))
  {
    ++meter->outerTrials;
    meter->outerAccepted += accepted;
  }
  ++clock.completed;
  clock.candidate.reset();
  clock.length = clock.attempted = 0;
}
}  // namespace

void validateMBXMonteCarloRun(const std::vector<System>& systems, const MBXGrandBlockClock& clock)
{
  if (clock.wasteRecycling.enabled && (systems.empty() || !configuredMBXBlockLength(systems.front())))
    throw std::invalid_argument("MBXBlockWasteRecycling requires a positive MBXCBMCBlockLength");
  for (const System& system : systems)
  {
    if (system.mbx.blockClassicalReference.value_or(false) && !configuredMBXBlockLength(system))
      throw std::invalid_argument("MBXBlockClassicalReference requires a positive MBXCBMCBlockLength");
    if (system.mbx.blockDuringEquilibration.value_or(false) && !configuredMBXBlockLength(system))
      throw std::invalid_argument("MBXBlockDuringEquilibration requires a positive MBXCBMCBlockLength");
    const auto framePolicy = system.mbx.acceleration.requested.find("MBXWriteProductionFrames");
    if (framePolicy != system.mbx.acceleration.requested.end() && framePolicy->second &&
        (configuredMBXBlockLength(system) || clock.candidate))
      throw std::invalid_argument("MBXWriteProductionFrames requires a resolved, unblocked Monte Carlo state");
    system.validateMBXMonteCarloConfiguration();
  }
  if (!systems.empty() && (clock.candidate || configuredMBXBlockLength(systems.front())))
    validateGrandBlock(systems);
}

MBXCycle::MBXCycle(std::vector<System>& systems, MBXGrandBlockClock& clock, RandomNumber& random,
                   std::size_t currentCycle, bool production, bool equilibration)
    : systems(systems),
      clock(clock),
      random(random),
      currentCycle(currentCycle),
      production(production),
      equilibration(equilibration),
      completedAtStart(clock.completed)
{
}

MBXCycle::~MBXCycle()
{
  if (trialWindow) trialWindow->endMBXTrialWindow();
}

std::size_t MBXCycle::performBlocks(std::size_t& numberOfStepsPerCycle, std::size_t& numberOfSteps,
                                    std::size_t& fractionalMoleculeSystem, const BlockErrorEstimation& estimation,
                                    bool finishBeforeBoundary,
                                    const std::function<void(std::size_t)>& sampleProduction)
{
  const bool equilibrationBlocks = equilibration && systems.front().mbx.blockDuringEquilibration.value_or(false);
  if (production || equilibrationBlocks || (equilibration && clock.candidate))
  {
    const auto blockLength = production || equilibrationBlocks ? configuredMBXBlockLength(systems.front()) : 0uz;
    if (production)
    {
      const auto fixedSteps = readStepCount("RASPA_MBX_STEPS_PER_CYCLE");
      if (fixedSteps) numberOfStepsPerCycle = fixedSteps;
    }
    if (blockLength || clock.candidate)
    {
      validateGrandBlock(systems);
      const GrandBlockMoves moves(systems.front());
      while (selectedInBlocks < numberOfStepsPerCycle && (clock.candidate || blockLength))
      {
        // A checkpointed proposal always finishes with its original length, including
        // when the input selects a new length or disables subsequent blocks.
        const auto length = clock.candidate ? clock.length : blockLength;
        if (!clock.candidate && moves.chooseVolume(random, length))
        {
          const auto component = moves.volumeWeights.size() == 1 ? 0uz : random.categoricalDistribution(moves.volumeWeights);
          performBlockMove(random, systems.front(), component, Move::Types::VolumeChange, estimation.currentBin,
                           fractionalMoleculeSystem, production);
          clock.retainedInduction.reset();  // The next block needs the full induction at the new cell.
          clock.retainedGap.reset();
          ++clock.volumeAttempts;
          ++selectedInBlocks;
          ++numberOfSteps;
          if (production) sampleProduction(clock.completed + clock.volumeAttempts - 1);
          continue;
        }
        const auto remaining = length - clock.attempted;
        const auto scheduled = std::min(numberOfStepsPerCycle - selectedInBlocks, remaining);
        const auto steps = finishBeforeBoundary ? remaining : scheduled;
        performGrandBlockSegment(systems.front(), random, clock, length, steps,
                                 estimation.currentBin, fractionalMoleculeSystem, production, moves);
        numberOfSteps += steps;
        selectedInBlocks += scheduled;
        extraSelections += steps - scheduled;
        if (production && !clock.candidate)
          sampleProduction(clock.completed + clock.volumeAttempts - 1);
      }
    }
  }

  if (selectedInBlocks < numberOfStepsPerCycle)
  {
    clock.retainedInduction.reset();
    clock.retainedGap.reset();
  }
  return selectedInBlocks;
}

void MBXCycle::beginMoves()
{
  if ((production || equilibration) && systems.size() == 1 && systems.front().mbx.acceleration.localMonomerEnergy &&
      selectedInBlocks == 0 && !clock.candidate && configuredMBXBlockLength(systems.front()) == 0 &&
      systems.front().beginMBXTrialWindow())
    trialWindow = &systems.front();
  // Opt-in replay diagnostic for single-component, two-stage GCMC. The probe
  // records the existing second draw without evaluating an extra trial or RNG.
  const char* traceFlag = std::getenv("RASPA_MBX_TRACE_GCMC");
  traceMoves = (production || equilibration) && traceFlag && std::string_view(traceFlag) == "1";
  if (traceMoves && (systems.size() != 1 || systems.front().components.size() != 1 || !systems.front().usesMBX() ||
                    !systems.front().mbx.delayedAcceptance || selectedInBlocks || systems.front().tmmc.doTMMC))
    throw std::runtime_error("RASPA_MBX_TRACE_GCMC requires single-component, unblocked delayed-acceptance MBX MC");
}

void MBXCycle::startTrace(System& system, std::size_t component)
{
  moleculesBefore = system.numberOfIntegerMolecules();
  const auto& stats = system.components[component].mc_moves_statistics;
  insertionsBefore = std::get<MoveStatistics<double3>>(stats[Move::Types::SwapCBMC]).totalCounts.x;
  auto& probe = system.mbx.acceleration;
  probe.probing = true;
  probe.probeDelta.reset();
  probe.probeDraw.reset();
  probe.probeAcceptance.reset();
}

void MBXCycle::writeTrace(System& system, std::size_t component, Move::Types move, std::size_t step,
                          std::size_t numberOfStepsPerCycle)
{
  auto& probe = system.mbx.acceleration;
  probe.probing = false;
  const auto& stats = system.components[component].mc_moves_statistics;
  std::string_view kind;
  switch (move)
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
      kind = std::get<MoveStatistics<double3>>(stats[move]).totalCounts.x > insertionsBefore ? "insertion_cbmc"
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
             step, kind, moleculesBefore, system.numberOfIntegerMolecules(), random.count, int(stage2),
             int(accepted));
  if (stage2)
    std::print(trace, "{:.17g},{:.17g},{:.17g},", probe.probeDelta.value(), *probe.probeDraw,
               probe.probeAcceptance.value());
  else
    trace << ",,,";
  std::println(trace, "{:.17g}", system.runningEnergies.potentialEnergy() * Units::EnergyToKCalPerMol);
  if (step == numberOfStepsPerCycle) trace.flush();
}

void MBXCycle::finish(std::size_t numberOfStepsPerCycle, std::size_t numberOfSteps,
                      const std::function<void(std::size_t)>& sampleProduction) const
{
  if (!selectedInBlocks) return;
  // If the restart disables block proposals, finish the saved block and use the full
  // potential for each remaining move in the cycle.
  if (production && selectedInBlocks < numberOfStepsPerCycle) sampleProduction(currentCycle);
  if (std::getenv("RASPA_MBX_TRACE_BLOCKS"))
  {
    if (production)
      std::println(std::cout, "MBX_BLOCK_CLOCK,{},{},{},{},{},{}", currentCycle, numberOfStepsPerCycle, numberOfSteps,
                   clock.completed - completedAtStart, clock.completed, clock.attempted);
    else
      std::println(std::cout, "MBX_EQUIL_BLOCK_CLOCK,{},{},{},{},{},{},{}", currentCycle,
                   selectedInBlocks + extraSelections, numberOfSteps, clock.completed - completedAtStart,
                   clock.completed, clock.attempted, extraSelections);
  }
}

bool tracksMBXInductionFraction(const System& system, const MBXInductionFraction& fraction)
{
  return system.usesMBX() && fraction.enabled.value_or(configuredMBXBlockLength(system) > 0);
}

std::string sampleMBXInductionFraction(const System& system, const MBXGrandBlockClock& clock,
                                       MBXInductionFraction& fraction, std::size_t currentCycle)
{
  if (!tracksMBXInductionFraction(system, fraction)) return {};
  double induction{};
  if (clock.candidate)
  {
    // Until the block acceptance test, sample the configuration at the start of the block.
    induction = clock.oldInduction;
  }
  else if (clock.retainedInduction)
  {
    induction = *clock.retainedInduction;
  }
  else
  {
    // Ordinary per-move MC can request the same estimator at its reporting cycles.
    std::array<double, 7> terms{};
    mbxStateEnergy(system, &terms);
    induction = terms[6] / Units::EnergyToKCalPerMol;
  }
  const double inductionKelvin = induction * Units::EnergyToKelvin;
  if (fraction.samples == 0) fraction.firstCycle = currentCycle;
  ++fraction.samples;
  fraction.lastCycle = currentCycle;
  fraction.sumInductionKelvin += inductionKelvin;
  fraction.sumInteractionKelvin += system.runningEnergies.potentialEnergy() * Units::EnergyToKelvin;
  const auto percent = fraction.percent();
  return std::format("MBX induction [K]: {:.17g}  interaction energy [K]: {:.17g}  cumulative share [%]: {}  samples: {}\n",
                     inductionKelvin, system.runningEnergies.potentialEnergy() * Units::EnergyToKelvin,
                     percent ? std::format("{:.12g}", *percent) : "undefined", fraction.samples);
}

void reportMBXBlocks(nlohmann::json& output, const System& system, const MBXGrandBlockClock& clock,
                     const MBXInductionFraction& fraction, std::size_t numberOfSteps, std::size_t printEvery)
{
  if (clock.completed || clock.candidate || configuredMBXBlockLength(system))
    output["MBXBlockClock"] = {
        {"selectedMoves", numberOfSteps}, {"completedBlocks", clock.completed},
        {"fullVolumeAttempts", clock.volumeAttempts},
        {"pendingAttempts", clock.attempted}, {"activeBlockLength", clock.length}};

  if (tracksMBXInductionFraction(system, fraction) || fraction.samples > 0)
  {
    const auto& stats = fraction;
    auto& report = output["MBXInductionFraction"];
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
  const auto& wr = clock.wasteRecycling;
  if (wr.enabled || wr.samples)
  {
    auto& report = output["MBXBlockWasteRecycling"];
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
}

void reportMBXFinalState(nlohmann::json& output, System& system)
{
  if (!system.usesMBX()) return;
  output["pressureEstimator"] = system.mbxPressureEstimator();
  if (system.usesIsotropicMBXPressure() && !system.mbx.lastFlexiblePressureBackend.empty())
    output["lastPressureSampleBackend"] = system.mbx.lastFlexiblePressureBackend;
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
  output["mbxMutualInduction"] = system.mbxPolarizationEnabled() && system.mbx.mutualInduction;
}
