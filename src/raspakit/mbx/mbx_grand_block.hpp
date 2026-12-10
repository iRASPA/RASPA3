// Included in the implementation unit of module monte_carlo after imports.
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

std::size_t configuredGrandBlockLength(const System& system)
{
  return system.mbxCBMCBlockLength ? *system.mbxCBMCBlockLength : readStepCount("RASPA_MBX_CBMC_BLOCK");
}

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
  // (a block length of RASPA_MBX_CBMC_BLOCK is not the option that 'System::validateMBX' tests)
  if (!s.mbxMutualInduction)
    throw std::invalid_argument("MBX blocks need the mutual induction: they are unsupported with "
                                "'MBXMutualInduction' false");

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
  if (!s.mbxBlockGuestEwald.value_or(false)) return false;
  const std::string reason = s.mbxGuestEwaldIneligibility();
  if (reason.empty()) return true;
  static std::atomic_flag reported;
  if (!reported.test_and_set()) std::println(std::cerr, "MBX block guest Ewald reference is not used: {}", reason);
  return false;
}

class BlockSurrogateScope
{
 public:
  BlockSurrogateScope(System& s, bool guestEwald = false)
      : system(s),
        logEnabled(s.writeEnergyLog),
        surrogate(s.mbxBlockSurrogate),
        guestEwaldActive(s.mbxBlockGuestEwaldActive)
  {
    system.writeEnergyLog = false;  // Inner moves use the reference potential of the block.
    system.mbxBlockSurrogate = true;
    system.mbxBlockGuestEwaldActive = guestEwald;
  }
  ~BlockSurrogateScope()
  {
    system.mbxBlockGuestEwaldActive = guestEwaldActive;
    system.mbxBlockSurrogate = surrogate;
    system.writeEnergyLog = logEnabled;
  }
  BlockSurrogateScope(const BlockSurrogateScope&) = delete;
  BlockSurrogateScope& operator=(const BlockSurrogateScope&) = delete;
 private:
  System& system;
  bool logEnabled;
  bool surrogate;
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
  if (!s.mbxMutualInduction)
    throw std::runtime_error("An MBX polarization block needs the mutual induction ('MBXMutualInduction')");
  const bool trace = std::getenv("RASPA_MBX_TRACE_BLOCKS") != nullptr;
  const bool collectWasteRecycling = production && clock.wasteRecycling.enabled && clock.attempted + steps == length;
  std::vector<std::size_t> oldCounts, trialCounts;
  if (collectWasteRecycling) oldCounts = s.numberOfIntegerMoleculesPerComponent;
  const auto oldN = s.numberOfMolecules();
  const auto oldHash = trace ? blockPositionHash(s) : 0;
  const bool continuing = clock.candidate.has_value();
  if (!continuing)
    clock.guestEwaldReference = useGuestEwaldReference(s);
  else if (clock.guestEwaldReference)
  {
    if (const auto reason = s.mbxGuestEwaldIneligibility(); !reason.empty())
      throw std::runtime_error(std::format(
          "The pending MBX block uses the guest Ewald reference, but the system is not eligible now: {}", reason));
  }
  const bool guestEwald = clock.guestEwaldReference;
  if (!continuing && !clock.retainedInduction)
  {
    std::array<double, 7> retainedTerms{};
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
  System::MBXGuestEwaldGap gap{};
  double candidateGap{}, gapError{};
  std::size_t candidateN{};
  std::uint64_t candidateHash{};
  bool accepted{};
  std::array<double, 7> exactTerms{};
  try
  {
    {
      BlockSurrogateScope surrogate(s, guestEwald);
      if (!continuing)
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
    const double candidateMBX = mbxStateEnergy(s, &exactTerms);
    candidateInduction = exactTerms[6] / Units::EnergyToKCalPerMol;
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
      const double hostTolerance = s.mbx.statistics.gpuFrameworkCalls > 0 ? 1e-4 : 1e-8;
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
    else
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
    s.runningEnergies.mbxEnergy = candidateMBX;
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
    s.writeAcceptedEnergyLog(guestEwald ? "cbmc_guest_ewald_block" : "cbmc_induction_block", component, s.runningEnergies, exactTerms,
                             s.runningEnergies.potentialEnergy() - oldEnergy.potentialEnergy(),
                             std::exp(std::min(0.0, logRatio)));
  }
  if (trace)
    std::println(std::cout,
                 "{},{},{},{},{},{},{},{},{:.17g},{:.17g},{:.17g},{:.17g},{},{},{},{},{:.17g},{:.17g},{:.17g}",
                 production ? "MBX_BLOCK" : "MBX_EQUIL_BLOCK", clock.completed, clock.length, oldN, candidateN, s.numberOfMolecules(), clock.insertions, clock.deletions,
                 clock.oldInduction, candidateInduction, logRatio, uniform, accepted ? 1 : 0,
                 oldHash, candidateHash, blockPositionHash(s), s.runningEnergies.potentialEnergy(),
                 guestEwald ? clock.oldGap : clock.oldInduction - clock.oldDirect,
                 guestEwald ? candidateGap : candidateMutual);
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
