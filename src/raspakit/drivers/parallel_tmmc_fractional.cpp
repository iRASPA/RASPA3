module;

module parallel_tmmc;

import std;
import atom;
import component;
import double3;
import double3x3;
import forcefield;
import mc_moves;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import move_statistics;
import property_lambda_probability_histogram;
import randomnumbers;
import simulationbox;
import system;
import transition_matrix;

namespace
{
enum Event : std::uint32_t
{
  Start = 0,
  Other = 1,
  ReinsertionRejected = 2,
  ReinsertionAccepted = 3,
  ExchangeRejected = 4,
  ExchangeAccepted = 5
};
}  // namespace

void ParallelTMMC::validateFractionalOptions() const
{
  if (!traceFractionalMolecule && fractionalIdentityExchangeFraction == 0.0) return;
  const auto& system = systems.front();
  const auto id = system.tmmcComponent();
  const auto& component = system.components[id];
  if (!system.tmmc.lambdaChain() || system.numberOfFractionalMoleculesPerComponent[id] != 1uz)
    throw std::runtime_error(
        "ParallelTMMC: fractional diagnostics and identity exchange require one fractional adsorbate");
  if (fractionalIdentityExchangeFraction == 0.0) return;
  if (!(fractionalIdentityExchangeFraction > 0.0 && fractionalIdentityExchangeFraction <= 1.0) ||
      !(component.mc_moves_probabilities.getProbability(Move::Types::FractionalReinsertionCBMC) > 0.0))
    throw std::runtime_error("ParallelTMMC: identity exchange requires a fraction in (0,1] and fractional reinsertion");
  if (component.mc_moves_probabilities.getProbability(Move::Types::FractionalIdentityExchange) > 0.0)
    throw std::runtime_error("ParallelTMMC: cannot combine the legacy exchange fraction and independent weight");
}

void ParallelTMMC::startFractionalTraces()
{
  // Use a separate segment on resume. Mark the initial state and each
  // accepted inter-window swap so it cannot count as a pocket transition.
  fractionalTraces.reserve(numberOfWalkers);
  for (std::size_t id = 0; id < numberOfWalkers; ++id)
  {
    auto& out = fractionalTraces.emplace_back();
    out.exceptions(std::ios::badbit | std::ios::failbit);
    out.open(std::format("tmmc/fractional_w{}_from{}.bin", id, stepsPerWalker[id]), std::ios::binary);
    recordFractionalState(id, Start);
  }
}

void ParallelTMMC::recordFractionalState(std::size_t id, std::uint32_t event)
{
  auto& system = systems[id];
  const auto component = system.tmmcComponent();
  // Native uint32 N, k, event, followed by three float32 reduced box coordinates.
  const auto xyz = system.simulationBox.inverseCell * system.spanOfMolecule(component, 0uz).front().position;
  const std::array<std::uint32_t, 6> record{
      static_cast<std::uint32_t>(system.numberOfIntegerMoleculesPerComponent[component]),
      static_cast<std::uint32_t>(system.components[component].lambdaGC.currentBin),
      event,
      std::bit_cast<std::uint32_t>(static_cast<float>(xyz.x)),
      std::bit_cast<std::uint32_t>(static_cast<float>(xyz.y)),
      std::bit_cast<std::uint32_t>(static_cast<float>(xyz.z))};
  fractionalTraces[id].write(reinterpret_cast<const char*>(record.data()), sizeof(record));
}

bool ParallelTMMC::performSamplingMove(System& system, RandomNumber& rng, std::size_t selected,
                                       std::size_t& fractionalSystem, std::size_t block, bool production,
                                       std::optional<std::size_t> primary)
{
  if (swapModel) return swapModel(system, rng);
  const bool trace = production && primary && !fractionalTraces.empty();
  const auto dispatch = [&](std::optional<Move::Types> move)
  {
    if (production)
      MC_Moves::performRandomMoveProduction(rng, system, system, selected, fractionalSystem, block, move);
    else
      MC_Moves::performRandomMoveEquilibration(rng, system, system, selected, fractionalSystem, move);
  };
  if (!trace && fractionalIdentityExchangeFraction == 0.0 && (!hybridTM || production))
  {
    dispatch(std::nullopt);
    return false;
  }
  auto& component = system.components[selected];
  auto move = component.mc_moves_probabilities.sample(rng);
  const bool tracked = selected == system.tmmcComponent();
  // Preserve the extra random draw of the original ParallelTMMC split for old decks and checkpoints.
  if (tracked && move == Move::Types::FractionalReinsertionCBMC && fractionalIdentityExchangeFraction > 0.0 &&
      rng.uniform() < fractionalIdentityExchangeFraction)
    move = Move::Types::FractionalIdentityExchange;

  // The direct CBMC kernel is defined only at the decoupled bin. Keep
  // the dispatcher's no-op draw, but do not advance the exploration clock.
  const bool skipped = tracked && move == Move::Types::SwapCBMC && !system.tmmc.directCBMC.empty() &&
                       system.tmmcTracks(selected) && component.lambdaGC.currentBin != 0uz;
  Event event = Other;
  if (trace && tracked &&
      (move == Move::Types::FractionalReinsertionCBMC || move == Move::Types::FractionalIdentityExchange))
  {
    const auto& stats = std::get<MoveStatistics<double>>(component.mc_moves_statistics[move]);
    const auto before = stats.totalAccepted;
    dispatch(move);
    const bool accepted = stats.totalAccepted > before;
    if (move == Move::Types::FractionalIdentityExchange)
      event = accepted ? ExchangeAccepted : ExchangeRejected;
    else
      event = accepted ? ReinsertionAccepted : ReinsertionRejected;
  }
  else
    dispatch(move);
  if (trace) recordFractionalState(*primary, event);
  return tracked && !skipped &&
         (move == Move::Types::Swap || move == Move::Types::SwapCBMC || move == Move::Types::SwapMultiTrialCBMC ||
          move == Move::Types::SwapCFCMC || move == Move::Types::SwapCBCFCMC);
}
