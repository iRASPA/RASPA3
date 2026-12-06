// Included in the implementation unit of module monte_carlo after imports.
namespace
{
std::size_t readStepCount(const char* option)
{
  const char* value = std::getenv(option);
  if (!value) return 0;
  const std::string_view text(value);
  std::size_t steps{};
  const auto [end, error] = std::from_chars(text.begin(), text.end(), steps);
  if (text.empty() || error != std::errc{} || end != text.end())
    throw std::invalid_argument(std::format("{} requires a non-negative integer", option));
  return steps;
}

#ifdef BUILD_MBX
void validateGrandBlock(const std::vector<System>& systems)
{
  if (systems.size() != 1) throw std::invalid_argument("MBX CBMC blocks require one box");
  const auto& s = systems.front();
  if (!s.useMBX || s.components.size() != 1 || !s.components[0].rigid ||
      !s.framework || !s.framework->rigid || s.framework->mixed ||
      s.numberOfFractionalMoleculesPerComponent.at(0) != 0 || s.tmmc.doTMMC || s.tmmc.joint)
    throw std::invalid_argument("MBX CBMC blocks require one rigid guest species, a fixed framework, and ordinary integer-molecule MC");
  const auto& probabilities = s.components[0].mc_moves_probabilities.probabilities;
  for (std::size_t i = 0; i < probabilities.size(); ++i)
  {
    const auto move = static_cast<Move::Types>(i);
    if (probabilities[i] != 0.0 && move != Move::Types::Translation && move != Move::Types::Rotation &&
        move != Move::Types::SwapCBMC && move != Move::Types::ReinsertionCBMC)
      throw std::invalid_argument("MBX CBMC blocks support translation, rotation, CBMC swap and CBMC reinsertion");
  }
}

// All physical state changed by the four supported native moves is transactional.
// Move statistics and timers intentionally count all inner trials, including rejected blocks.
// Histograms and thermodynamic observables are sampled by the caller at the retained endpoint.
auto grandBlockState(System& s)
{
  return std::tie(s.atomData, s.atomDynamics, s.moleculeData, s.electricPotential, s.electricField, s.electricFieldNew,
                  s.numberOfMoleculesPerComponent, s.numberOfIntegerMoleculesPerComponent,
                  s.numberOfPseudoAtoms, s.totalNumberOfPseudoAtoms, s.effectiveNumberOfPseudoAtomsVDW,
                  s.fractionalPseudoAtomCountsPerGroup, s.netCharge, s.netChargeAdsorbates, s.netChargePerComponent,
                  s.translationalDegreesOfFreedom, s.rotationalDegreesOfFreedom,
                  s.storedEik, s.trialEik, s.eik_x, s.eik_y, s.eik_z, s.eik_xy, s.runningEnergies);
}

double mbxStateEnergy(const System& s, std::span<double> terms = {})
{
  return Interactions::computeMBXEnergySystem(s, s.components, s.simulationBox, s.framework, s.spanOfFrameworkAtoms(),
                                               s.spanOfMoleculeAtoms(), terms).mbxEnergy;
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

class BlockSurrogateScope
{
 public:
  BlockSurrogateScope(System& s) : system(s), logEnabled(s.writeEnergyLog)
  {
    system.writeEnergyLog = false;  // Inner states are samples of the surrogate only.
    Interactions::setMBXBlockSurrogate(true);
  }
  ~BlockSurrogateScope()
  {
    Interactions::setMBXBlockSurrogate(false);
    system.writeEnergyLog = logEnabled;
  }
  BlockSurrogateScope(const BlockSurrogateScope&) = delete;
  BlockSurrogateScope& operator=(const BlockSurrogateScope&) = delete;
 private:
  System& system;
  bool logEnabled;
};

void performGrandBlock(System& s, RandomNumber& random, std::size_t steps, std::size_t cycle,
                       std::size_t currentBin, std::size_t& fractionalSystem)
{
  auto live = grandBlockState(s);
  auto saved = std::apply([](const auto&... fields) { return std::make_tuple(fields...); }, live);
  const bool trace = std::getenv("RASPA_MBX_TRACE_BLOCKS") != nullptr;
  const auto oldN = s.numberOfMolecules();
  const auto oldHash = trace ? blockPositionHash(s) : 0;
  const auto oldEnergy = s.runningEnergies;
  std::size_t innerInsertions{}, innerDeletions{};
  double oldInduction{}, candidateInduction{}, logRatio{}, uniform{};
  std::size_t candidateN{};
  std::uint64_t candidateHash{};
  bool accepted{};
  std::array<double, 7> exactTerms{};
  try
  {
    {
      BlockSurrogateScope surrogate(s);
      s.runningEnergies.mbxEnergy = mbxStateEnergy(s);
      oldInduction = oldEnergy.mbxEnergy - s.runningEnergies.mbxEnergy;
      for (std::size_t j = 0; j < steps; ++j)
      {
        const auto beforeN = s.numberOfMolecules();
        // Sample the same constant-weight native kernel at every step. Its swap move
        // includes the usual zV/(N+1), reverse deletion and Rosenbluth factors.
        MC_Moves::performRandomMoveProduction(random, s, s, 0, fractionalSystem, currentBin);
        const auto afterN = s.numberOfMolecules();
        innerInsertions += afterN > beforeN;
        innerDeletions += afterN < beforeN;
      }
    }
    candidateN = s.numberOfMolecules();
    if (trace) candidateHash = blockPositionHash(s);
    const double candidateSurrogate = s.runningEnergies.mbxEnergy;
    const double candidateMBX = mbxStateEnergy(s, exactTerms);
    candidateInduction = exactTerms[6] / Units::EnergyToKCalPerMol;
    const double error = (candidateMBX - candidateSurrogate) - candidateInduction;
    const double scale = std::max({1.0, std::abs(candidateSurrogate), std::abs(candidateMBX)});
    if (!std::isfinite(error) || std::abs(error) > 1e-8 * scale)
      throw std::runtime_error(std::format("CBMC block surrogate/full endpoint energy mismatch: {}", error));
    logRatio = -s.beta * (candidateInduction - oldInduction);
    if (!std::isfinite(logRatio)) throw std::runtime_error("Nonfinite MBX block acceptance ratio");
    uniform = random.uniform();
    accepted = std::log(uniform) < std::min(0.0, logRatio);
    if (accepted)
      s.runningEnergies.mbxEnergy = candidateMBX;
    else
      live = std::move(saved);
  }
  catch (...)
  {
    live = std::move(saved);
    throw;
  }
  if (accepted)
    s.writeAcceptedEnergyLog("cbmc_induction_block", 0, s.runningEnergies, exactTerms,
                             s.runningEnergies.potentialEnergy() - oldEnergy.potentialEnergy(),
                             std::exp(std::min(0.0, logRatio)));
  if (trace)
    std::println(std::cout,
                 "MBX_BLOCK,{},{},{},{},{},{},{},{:.17g},{:.17g},{:.17g},{:.17g},{},{},{},{},{:.17g}",
                 cycle, steps, oldN, candidateN, s.numberOfMolecules(), innerInsertions, innerDeletions,
                 oldInduction, candidateInduction, logRatio, uniform, accepted ? 1 : 0,
                 oldHash, candidateHash, blockPositionHash(s), s.runningEnergies.potentialEnergy());
}
#endif
}  // namespace
