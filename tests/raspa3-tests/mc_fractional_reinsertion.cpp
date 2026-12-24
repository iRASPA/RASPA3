#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "molecule_fixtures.hpp"

import std;

import archive;
import atom;
import forcefield;
import component;
import system;
import monte_carlo;
import simulationbox;
import running_energy;
import randomnumbers;
import mc_moves;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_statistics;
import move_statistics;
import mc_moves_cputime;

// 'FractionalReinsertionCBMC' reinserts a fractional molecule at its current lambda. The ordinary single-molecule
// moves pick any molecule of the component, so in a loaded system the fractional molecule was hardly ever moved:
// it stayed where it was created at lambda = 0, usually on top of other atoms, while lambda was changed.

namespace
{

Component makeButane(const ForceField& forceField, const MCMoveProbabilities& probabilities)
{
  TemporaryFile file("butane.json", molecule_fixtures::kButaneJson);
  Component butane(Component::Type::Adsorbate, 0, forceField, "butane", file.stemPath().string(), 5, 21, probabilities,
                   std::nullopt, false);
  butane.lnPartitionFunction = 1.0;
  return butane;
}

ForceField makeForceField()
{
  return ForceField({{"CH3", false, 15.04, 0.25, 0.0, 6, false}, {"CH2", false, 14.03, -0.25, 0.0, 6, false}},
                    {{98.0, 3.75}, {46.0, 3.95}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                    false, true);
}

System makeSystem(const MCMoveProbabilities& probabilities, std::size_t numberOfMolecules)
{
  const ForceField forceField = makeForceField();
  return System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {},
                {makeButane(forceField, probabilities)}, {}, {numberOfMolecules}, 5);
}

double trials(const System& system, Move::Types move)
{
  return static_cast<double>(
      std::get<MoveStatistics<double>>(system.components[0].mc_moves_statistics[move]).totalCounts);
}

double accepted(const System& system, Move::Types move)
{
  return static_cast<double>(
      std::get<MoveStatistics<double>>(system.components[0].mc_moves_statistics[move]).totalAccepted);
}

bool samePositions(std::span<const Atom> a, std::span<const Atom> b)
{
  return std::ranges::equal(a, b,
                            [](const Atom& p, const Atom& q)
                            {
                              return p.position.x == q.position.x && p.position.y == q.position.y &&
                                     p.position.z == q.position.z;
                            });
}

}  // namespace

// Only the fractional molecule is displaced, with the molecule counts, lambda and the scaling of its atoms kept,
// and the running energy follows the full recomputation. The attempts are counted as this move, not as the
// ordinary reinsertion.
TEST(MC_FRACTIONAL_REINSERTION, moves_only_the_fractional_molecule_at_its_lambda)
{
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::SwapCBCFCMC, 1.0);  // gives the component its fractional molecule
  System system = makeSystem(probabilities, 6);
  ASSERT_EQ(system.numberOfFractionalMoleculesPerComponent[0], 1uz);

  Component& component = system.components[0];
  const std::size_t bin = component.lambdaGC.numberOfSamplePoints / 3uz;
  component.lambdaGC.setCurrentBin(bin);
  const double lambda = component.lambdaGC.lambdaValue();
  for (Atom& atom : system.spanOfMolecule(0, 0))
  {
    atom.setScalingToFractional(lambda, component.lambdaGC.dUdlambdaGroupId);
  }
  // only now the move itself: the swap would change lambda
  component.mc_moves_probabilities = MCMoveProbabilities{};
  component.mc_moves_probabilities.setProbability(Move::Types::FractionalReinsertionCBMC, 1.0);
  system.precomputeTotalRigidEnergy();
  system.runningEnergies = system.computeTotalEnergies();

  const std::vector<Atom> before(system.spanOfMoleculeAtoms().begin(), system.spanOfMoleculeAtoms().end());
  const std::size_t size = system.spanOfMolecule(0, 0).size();

  RandomNumber random(12);
  std::size_t fractionalMoleculeSystem = 0;
  for (std::size_t step = 0; step < 200; ++step)
  {
    MC_Moves::performRandomMoveProduction(random, system, system, 0, fractionalMoleculeSystem, 0);
    ASSERT_NEAR((system.runningEnergies - system.computeTotalEnergies()).potentialEnergy(), 0.0, 1e-6);
  }

  EXPECT_EQ(trials(system, Move::Types::FractionalReinsertionCBMC), 200.0);
  EXPECT_GT(accepted(system, Move::Types::FractionalReinsertionCBMC), 0.0);
  EXPECT_EQ(trials(system, Move::Types::ReinsertionCBMC), 0.0);

  EXPECT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 6uz);
  EXPECT_EQ(system.numberOfFractionalMoleculesPerComponent[0], 1uz);
  EXPECT_EQ(component.lambdaGC.currentBin, bin);

  const std::span<const Atom> after = system.spanOfMoleculeAtoms();
  ASSERT_EQ(after.size(), before.size());
  EXPECT_FALSE(samePositions(after.first(size), std::span(before).first(size)));
  EXPECT_TRUE(samePositions(after.subspan(size), std::span(before).subspan(size)));
  for (std::size_t i = 0; i < after.size(); ++i)
  {
    EXPECT_EQ(after[i].scalingVDW, before[i].scalingVDW) << i;
    EXPECT_EQ(after[i].scalingCoulomb, before[i].scalingCoulomb) << i;
    EXPECT_EQ(after[i].isFractional, before[i].isFractional) << i;
    EXPECT_EQ(after[i].groupId, before[i].groupId) << i;
  }
}

// Without a fractional molecule there is nothing to reinsert: no attempt, and above all no integer molecule moved.
TEST(MC_FRACTIONAL_REINSERTION, does_nothing_without_a_fractional_molecule)
{
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::FractionalReinsertionCBMC, 1.0);
  System system = makeSystem(probabilities, 4);
  ASSERT_EQ(system.numberOfFractionalMoleculesPerComponent[0], 0uz);
  const std::vector<Atom> before(system.spanOfMoleculeAtoms().begin(), system.spanOfMoleculeAtoms().end());

  RandomNumber random(3);
  std::size_t fractionalMoleculeSystem = 0;
  for (std::size_t step = 0; step < 50; ++step)
  {
    MC_Moves::performRandomMoveProduction(random, system, system, 0, fractionalMoleculeSystem, 0);
  }
  EXPECT_EQ(trials(system, Move::Types::FractionalReinsertionCBMC), 0.0);
  EXPECT_TRUE(samePositions(system.spanOfMoleculeAtoms(), before));
}

TEST(MC_FRACTIONAL_IDENTITY_EXCHANGE, exchanges_whole_configurations_at_fixed_coupling)
{
  constexpr auto move = Move::Types::FractionalIdentityExchange;
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::SwapCBCFCMC, 1.0);
  System system = makeSystem(probabilities, 6);
  auto& component = system.components[0];
  component.mc_moves_probabilities = MCMoveProbabilities{};
  component.mc_moves_probabilities.setProbability(move, 1.0);
  system.precomputeTotalRigidEnergy();
  RandomNumber random(45);
  std::size_t owner = 0;
  for (bool polar : {false, true})
  {
    system.forceField.computePolarization = polar;
    for (const auto bin : {6uz, 14uz, 20uz})
    {
      SCOPED_TRACE(std::format("polarization {}, bin {}", polar, bin));
      component.lambdaGC.setCurrentBin(bin);
      const auto lambda = component.lambdaGC.lambdaValue();
      for (Atom& atom : system.spanOfMolecule(0, 0)) atom.setScalingToFractional(lambda, 1);
      system.runningEnergies = system.computeTotalEnergies();
      const auto initial = accepted(system, move);
      for (int step = 0; step < 30; ++step)
      {
        const auto all = system.spanOfMoleculeAtoms();
        const std::vector<Atom> before(all.begin(), all.end());
        const auto previous = accepted(system, move);
        EXPECT_EQ(MC_Moves::performRandomMoveProduction(random, system, system, 0, owner, 0), move);
        ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 6uz);
        ASSERT_EQ(system.numberOfFractionalMoleculesPerComponent[0], 1uz);
        EXPECT_EQ(component.lambdaGC.currentBin, bin);
        const auto size = component.atoms.size();
        std::size_t changed = 0;
        for (std::size_t i = 0; i < 7; ++i)
        {
          const auto now = system.spanOfMolecule(0, i);
          const auto was = std::span(before).subspan(i * size, size);
          if (!samePositions(now, was))
          {
            ++changed;
            if (i != 0)
            {
              EXPECT_TRUE(samePositions(now, std::span(before).first(size)));
              EXPECT_TRUE(samePositions(system.spanOfMolecule(0, 0), was));
            }
          }
          for (std::size_t j = 0; j < size; ++j)
          {
            EXPECT_EQ(now[j].moleculeId, was[j].moleculeId);
            EXPECT_EQ(now[j].scalingVDW, was[j].scalingVDW);
            EXPECT_EQ(now[j].scalingCoulomb, was[j].scalingCoulomb);
            EXPECT_EQ(now[j].isFractional, was[j].isFractional);
            EXPECT_EQ(now[j].groupId, was[j].groupId);
          }
        }
        EXPECT_EQ(changed, accepted(system, move) > previous ? 2uz : 0uz);
        const auto reference = system.computeTotalEnergies();
        ASSERT_NEAR(system.runningEnergies.intraCoul, reference.intraCoul, 1e-6);
        ASSERT_NEAR(system.runningEnergies.ewald_fourier, reference.ewald_fourier, 1e-6);
        ASSERT_NEAR((system.runningEnergies - reference).potentialEnergy(), 0.0, 1e-6);
        ASSERT_NEAR(system.runningEnergies.dudlambda(lambda), reference.dudlambda(lambda), 1e-6);
      }
      EXPECT_GT(accepted(system, move), initial);
    }
  }
  EXPECT_EQ(trials(system, move), 180.0);
  EXPECT_EQ(trials(system, Move::Types::FractionalReinsertionCBMC), 0.0);
  EXPECT_GT(system.mc_moves_cputime[move][Move::Timing::Total].count(), 0.0);
}

TEST(MC_FRACTIONAL_IDENTITY_EXCHANGE, requires_an_active_fractional_and_an_integer_partner)
{
  constexpr auto move = Move::Types::FractionalIdentityExchange;
  MCMoveProbabilities probabilities;
  probabilities.setProbability(move, 1.0);
  RandomNumber random(12);
  System ordinary = makeSystem(probabilities, 2);
  EXPECT_FALSE(MC_Moves::fractionalIdentityExchangeMove(random, ordinary, 0));
  EXPECT_EQ(trials(ordinary, move), 0.0);
  probabilities.setProbability(Move::Types::SwapCFCMC, 1.0);
  System empty = makeSystem(probabilities, 0);
  EXPECT_FALSE(MC_Moves::fractionalIdentityExchangeMove(random, empty, 0));
  EXPECT_EQ(accepted(empty, move), 0.0);
  probabilities.setProbability(Move::Types::SwapCFCMC, 0.0);
  probabilities.setProbability(Move::Types::GibbsSwapCFCMC, 1.0);
  System inactive = makeSystem(probabilities, 2);
  ASSERT_EQ(inactive.numberOfFractionalMoleculesPerComponent[0], 1uz);
  inactive.setContainsTheFractionalMolecules(false);
  EXPECT_FALSE(MC_Moves::fractionalIdentityExchangeMove(random, inactive, 0));
  EXPECT_EQ(trials(inactive, move), 0.0);
}

// Together with the moves that change lambda, in one box and in the two boxes of a Gibbs ensemble (where a box can
// be without the fractional molecule).
TEST(MC_FRACTIONAL_REINSERTION, no_energy_drift_with_the_cfcmc_swaps)
{
  for (const Move::Types swap : {Move::Types::SwapCFCMC, Move::Types::SwapCBCFCMC, Move::Types::GibbsSwapCFCMC,
                                 Move::Types::GibbsSwapCBCFCMC, Move::Types::GibbsConventionalCFCMC})
  {
    SCOPED_TRACE(Move::moveNames[std::to_underlying(swap)]);
    const bool gibbs = swap != Move::Types::SwapCFCMC && swap != Move::Types::SwapCBCFCMC;
    MCMoveProbabilities probabilities;
    probabilities.setProbability(Move::Types::Translation, 1.0);
    probabilities.setProbability(Move::Types::FractionalReinsertionCBMC, 1.0);
    probabilities.setProbability(Move::Types::FractionalIdentityExchange, 1.0);
    probabilities.setProbability(swap, 1.0);
    std::vector<System> systems{makeSystem(probabilities, 5)};
    if (gibbs) systems.push_back(makeSystem(probabilities, 5));

    MonteCarlo mc({20, 0, 3, 3, 1000, 10000, 5000, 5000}, systems, 41uz, 5, false);
    mc.run();

    double attempts = 0.0;
    double exchanges = 0.0;
    for (System& system : mc.systems)
    {
      attempts += trials(system, Move::Types::FractionalReinsertionCBMC);
      exchanges += trials(system, Move::Types::FractionalIdentityExchange);
      EXPECT_NEAR((system.runningEnergies - system.computeTotalEnergies()).potentialEnergy(), 0.0, 1e-6);
    }
    EXPECT_GT(attempts, 0.0);
    EXPECT_GT(exchanges, 0.0);
  }
}

// RASPA 3.1.0 used shorter arrays. Verify the stream remains aligned after each one.
TEST(MC_FRACTIONAL_REINSERTION, reads_the_per_move_arrays_of_older_restart_files)
{
  constexpr std::uint64_t version = 1;
  constexpr auto oldCount = Move::countBeforeFractionalReinsertion;
  constexpr std::uint64_t marker = 0x1234567890abcdefULL;
  ASSERT_LT(oldCount, std::to_underlying(Move::Types::Count));

  MCMoveStatistics statistics;
  for (int i = 0; i < 3; ++i) statistics.addTrial(Move::Types::ReinsertionCBMC);
  for (int i = 0; i < 2; ++i) statistics.addTrial(Move::Types::GibbsSwapMultiTrialCBMC);
  std::vector<double> oldProbabilities(oldCount, 0.0);
  oldProbabilities[std::to_underlying(Move::Types::GibbsSwapMultiTrialCBMC)] = 0.75;

  TemporaryFile file("old_moves.bin", "");
  {
    std::ofstream stream(file.path(), std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << version << oldProbabilities << marker;

    archive << version;
    for (const auto& stat : statistics.stats | std::views::take(oldCount)) archive << stat;
    for (const SubMoveStatistics& sub : statistics.subMoves | std::views::take(oldCount))
    {
      archive << sub.trials << sub.constructed << sub.accepted;
    }
    archive << marker;

    MCMoveCpuTime times;
    times[Move::Types::GibbsSwapMultiTrialCBMC][Move::Timing::Total] = std::chrono::duration<double>(2.5);
    // The release predates the MBX and polarization columns.
    archive << version;
    for (const auto& row : times.timingMap | std::views::take(oldCount))
    {
      std::array<std::chrono::duration<double>, std::to_underlying(Move::Timing::MBX)> oldRow{};
      std::ranges::copy(row | std::views::take(oldRow.size()), oldRow.begin());
      archive << oldRow;
    }
    for (int i = 0; i < 7; ++i) archive << std::chrono::duration<double>(1.0 + i);
    archive << marker;
  }

  std::ifstream stream(file.path(), std::ios::binary);
  Archive<std::ifstream> archive(stream);
  std::uint64_t read{};

  MCMoveProbabilities probabilities;
  archive >> probabilities >> read;
  EXPECT_EQ(read, marker);
  EXPECT_EQ(probabilities.getProbability(Move::Types::GibbsSwapMultiTrialCBMC), 0.75);
  EXPECT_EQ(probabilities.probabilities.size(), std::to_underlying(Move::Types::Count));
  EXPECT_EQ(probabilities.getProbability(Move::Types::FractionalReinsertionCBMC), 0.0);

  MCMoveStatistics readStatistics;
  archive >> readStatistics >> read;
  EXPECT_EQ(read, marker);
  EXPECT_EQ(readStatistics, statistics);

  MCMoveCpuTime readTimes;
  archive >> readTimes >> read;
  EXPECT_EQ(read, marker);
  EXPECT_EQ(readTimes[Move::Types::GibbsSwapMultiTrialCBMC][Move::Timing::Total].count(), 2.5);
  EXPECT_EQ(readTimes[Move::Types::FractionalReinsertionCBMC][Move::Timing::Total].count(), 0.0);
  EXPECT_EQ(probabilities.getProbability(Move::Types::FractionalIdentityExchange), 0.0);
  EXPECT_EQ(readTimes[Move::Types::FractionalIdentityExchange][Move::Timing::Total].count(), 0.0);
}

TEST(MC_FRACTIONAL_REINSERTION, format_two_preserves_fractional_moves_and_polarization_timers)
{
  TemporaryFile file("move_timings.bin", "");
  constexpr auto move = Move::Types::FractionalIdentityExchange;
  MCMoveProbabilities probabilities;
  probabilities.setProbability(move, 0.75);
  MCMoveStatistics statistics;
  statistics.addTrial(move);
  MCMoveCpuTime times;
  times[move][Move::Timing::MBX] = std::chrono::duration<double>(2.5);
  times[move][Move::Timing::LambdaPolarization] = std::chrono::duration<double>(1.25);
  {
    std::ofstream stream(file.path(), std::ios::binary);
    Archive<std::ofstream> archive(stream);
    archive << probabilities << statistics << times;
  }
  std::ifstream stream(file.path(), std::ios::binary);
  Archive<std::ifstream> archive(stream);
  MCMoveProbabilities restoredProbabilities;
  MCMoveStatistics restoredStatistics;
  MCMoveCpuTime restoredTimes;
  archive >> restoredProbabilities >> restoredStatistics >> restoredTimes;
  EXPECT_EQ(restoredProbabilities.getProbability(move), 0.75);
  EXPECT_EQ(restoredStatistics, statistics);
  EXPECT_EQ(restoredTimes[move][Move::Timing::MBX].count(), 2.5);
  EXPECT_EQ(restoredTimes[move][Move::Timing::LambdaPolarization].count(), 1.25);
}
