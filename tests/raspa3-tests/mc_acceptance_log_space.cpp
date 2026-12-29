#include <gtest/gtest.h>

import std;

import double3;
import finite_double;
import randomnumbers;
import atom;
import forcefield;
import component;
import system;
import simulationbox;
import running_energy;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_deletion;
import mc_moves_deletion_cbmc;
import mc_moves_insertion;
import mc_moves_insertion_cbmc;
import mc_moves_swap_multi_trial_cbmc;
import mc_moves_swap_cfcmc;
import mc_moves_swap_cfcmc_cbmc;
import cbmc;
import mc_moves_acceptance;

// The Ewald, tail and polarization energy differences of the swap-type moves enter the acceptance rule in
// log space. Their separate Boltzmann factor is not representable when |beta dU| exceeds ~709 (it becomes
// 0 or +inf and its logarithm -inf or +inf), while the complete exponent of the acceptance rule is of a
// normal size when the other factors (the Rosenbluth weight, the fugacity prefactor) compensate. This is
// arranged here with a single Lennard-Jones atom whose (absurdly large) epsilon gives a tail correction of
// beta dU ~ -900 on deletion, compensated by a tiny fugacity in the prefactor; with an intermediate
// Boltzmann factor the acceptance probability collapses to zero instead of exp(-200).
TEST(MC_ACCEPTANCE_LOG_SPACE, deletion_with_an_enormous_tail_correction_keeps_the_acceptance_finite)
{
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 6, false}}, {{6.0e8, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false, true, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  const Component x(forceField, "X", 190.0, 4.5e6, 0.01, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)},
                    {}, {}, 5, 21, probabilities, std::nullopt, false);

  System system(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {x}, {}, {1}, 5);
  system.runningEnergies = system.computeTotalEnergies();

  // the tail energy of the lone atom (its self term) is removed by the deletion: dU_tail = -U_tail > 0
  const double betaTail = system.beta * system.runningEnergies.tail;
  ASSERT_LT(betaTail, -750.0);   // the Boltzmann factor exp(-beta dU_tail) alone underflows to zero
  ASSERT_GT(betaTail, -1300.0);  // but the complete exponent below is representable

  // prefactor N / (beta f V) of the deletion with N = 1: choose the fugacity such that its logarithm is +700
  const double volume = system.simulationBox.volume;
  system.pressure = std::exp(-700.0) / (system.beta * volume);
  const Component& component = system.components[0];
  // Use the imposed pressure analytically. The intermediate beta * fugacity is subnormal in this box.
  const double logPrefactor = 700.0 - std::log(component.molFraction * component.fugacityCoefficient.value_or(1.0));
  ASSERT_NEAR(logPrefactor, 700.0, 1e-2);  // the fugacity coefficient of the equation of state is close to one

  // the retrace in the otherwise empty box sees zero energy at every trial position: log W = 0
  {
    RandomNumber retraceRandom(5);
    const CBMC::RetraceResult retrace = CBMC::retraceMolecule(retraceRandom, system.makeGrowContext(),
                                                              system.components[0], system.spanOfMolecule(0, 0));
    ASSERT_EQ(retrace.logRosenbluthWeight, 0.0);
  }
  const double expectedLogPacc = betaTail + logPrefactor;
  ASSERT_LT(expectedLogPacc, -100.0);
  ASSERT_GT(expectedLogPacc, -300.0);

  RandomNumber random(5);
  const auto [energy, acceptance] = MC_Moves::deletionMoveCBMC(random, system, 0, 0);
  const double Pacc = acceptance.x;
  ASSERT_GT(Pacc, 0.0);
  EXPECT_TRUE(isFiniteDouble(Pacc));
  EXPECT_NEAR(std::log(Pacc), expectedLogPacc, 1e-6);
  EXPECT_FALSE(energy.has_value());  // exp(-200) is never accepted

  // The reverse insertion has the reciprocal physical weight, including the same tail term.
  System empty(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {x}, {}, {0}, 5);
  empty.pressure = system.pressure;
  empty.runningEnergies = empty.computeTotalEnergies();
  const auto [inserted, reverse] = MC_Moves::insertionMoveCBMC(random, empty, 0);
  ASSERT_TRUE(inserted.has_value());
  ASSERT_GT(reverse.z, 0.0);
  EXPECT_TRUE(isFiniteDouble(reverse.z));
  EXPECT_NEAR(std::log(reverse.z), -expectedLogPacc, 1e-6);
}

// Even when molFraction * pressure underflows IEEE-754 double to 0.0 on its own, both CBMC and conventional
// single-molecule swaps keep the exact log prefactor instead of jumping to the vacuum limit.
TEST(MC_ACCEPTANCE_LOG_SPACE, trace_mole_fraction_and_conventional_swaps_avoid_intermediate_underflow)
{
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 6, false}}, {{6.0e8, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, false, true, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Swap, 1.0);
  probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  Component x(forceField, "X", 190.0, 4.5e6, 0.01, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5,
              21, probabilities, std::nullopt, false);
  x.molFraction = 1.0e-20;
  x.fugacityCoefficient = 1.0;

  System occupied(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {x}, {}, {1}, 5);
  occupied.components[0].molFraction = 1.0e-20;
  occupied.components[0].fugacityCoefficient = 1.0;
  occupied.pressure = std::exp(-700.0) / (occupied.beta * occupied.simulationBox.volume);
  occupied.runningEnergies = occupied.computeTotalEnergies();

  const double expectedLogDeletion =
      occupied.beta * occupied.runningEnergies.tail + 700.0 - std::log(occupied.components[0].molFraction);
  ASSERT_LT(expectedLogDeletion, -100.0);
  ASSERT_GT(expectedLogDeletion, -300.0);

  RandomNumber random(11);
  const auto [delCbmcEnergy, delCbmcAcc] = MC_Moves::deletionMoveCBMC(random, occupied, 0, 0);
  EXPECT_FALSE(delCbmcEnergy.has_value());
  ASSERT_GT(delCbmcAcc.x, 0.0);
  EXPECT_TRUE(isFiniteDouble(delCbmcAcc.x));
  EXPECT_NEAR(std::log(delCbmcAcc.x), expectedLogDeletion, 1e-6);

  const auto [delConvEnergy, delConvAcc] = MC_Moves::deletionMove(random, occupied, 0, 0);
  EXPECT_FALSE(delConvEnergy.has_value());
  ASSERT_GT(delConvAcc.x, 0.0);
  EXPECT_TRUE(isFiniteDouble(delConvAcc.x));
  EXPECT_NEAR(std::log(delConvAcc.x), expectedLogDeletion, 1e-6);

  const auto [delMultiEnergy, delMultiAcc] = MC_Moves::deletionMoveMultiTrialCBMC(random, occupied, 0, 0);
  EXPECT_FALSE(delMultiEnergy.has_value());
  ASSERT_GT(delMultiAcc.x, 0.0);
  EXPECT_TRUE(isFiniteDouble(delMultiAcc.x));
  EXPECT_NEAR(std::log(delMultiAcc.x), expectedLogDeletion, 1e-6);

  auto makeEmpty = [&]()
  {
    System sys(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {x}, {}, {0}, 5);
    sys.components[0].molFraction = 1.0e-20;
    sys.components[0].fugacityCoefficient = 1.0;
    sys.pressure = occupied.pressure;
    sys.runningEnergies = sys.computeTotalEnergies();
    return sys;
  };

  System emptyMulti = makeEmpty();
  const auto [insMultiEnergy, insMultiAcc] = MC_Moves::insertionMoveMultiTrialCBMC(random, emptyMulti, 0);
  ASSERT_TRUE(insMultiEnergy.has_value());
  ASSERT_GT(insMultiAcc.z, 0.0);
  EXPECT_TRUE(isFiniteDouble(insMultiAcc.z));
  EXPECT_NEAR(std::log(insMultiAcc.z), -expectedLogDeletion, 1e-6);

  System emptyConv = makeEmpty();
  const auto [insConvEnergy, insConvAcc] = MC_Moves::insertionMove(random, emptyConv, 0);
  ASSERT_TRUE(insConvEnergy.has_value());
  ASSERT_GT(insConvAcc.z, 0.0);
  EXPECT_TRUE(isFiniteDouble(insConvAcc.z));
  EXPECT_NEAR(std::log(insConvAcc.z), -expectedLogDeletion, 1e-6);

  // 1-bin CFCMC and CBCFCMC swaps perform direct endpoint crossings and must preserve the same log prefactor.
  MCMoveProbabilities cfcmcProbs;
  cfcmcProbs.setProbability(Move::Types::SwapCFCMC, 1.0);
  cfcmcProbs.setProbability(Move::Types::SwapCBCFCMC, 1.0);
  Component xCfcmc(forceField, "X", 190.0, 4.5e6, 0.01, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {},
                   {}, 5, 1, cfcmcProbs, 1.0, false);
  xCfcmc.molFraction = 1.0e-20;
  System cfcmcOccupied(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {xCfcmc}, {}, {1}, 5);
  cfcmcOccupied.components[0].molFraction = 1.0e-20;
  cfcmcOccupied.components[0].fugacityCoefficient = 1.0;
  cfcmcOccupied.pressure = occupied.pressure;
  cfcmcOccupied.runningEnergies = cfcmcOccupied.computeTotalEnergies();

  bool sawCfcmcDel = false, sawCbCfcmcDel = false;
  for (int attempt = 0; attempt < 40 && (!sawCfcmcDel || !sawCbCfcmcDel); ++attempt)
  {
    if (!sawCfcmcDel)
    {
      const auto [e, acc] = MC_Moves::swapMove_CFCMC(random, cfcmcOccupied, 0, true, false);
      if (acc.x > 0.0)
      {
        EXPECT_FALSE(e.has_value());
        EXPECT_NEAR(std::log(acc.x), expectedLogDeletion, 1e-6);
        sawCfcmcDel = true;
      }
    }
    if (!sawCbCfcmcDel)
    {
      const auto [e, acc] = MC_Moves::swapMove_CFCMC_CBMC(random, cfcmcOccupied, 0, true, false);
      if (acc.x > 0.0)
      {
        EXPECT_FALSE(e.has_value());
        EXPECT_NEAR(std::log(acc.x), expectedLogDeletion, 1e-6);
        sawCbCfcmcDel = true;
      }
    }
  }
  EXPECT_TRUE(sawCfcmcDel);
  EXPECT_TRUE(sawCbCfcmcDel);

  auto makeCfcmcEmpty = [&]()
  {
    System sys(forceField, SimulationBox(20.0, 20.0, 20.0), false, 300.0, 1e4, 1.0, {}, {xCfcmc}, {}, {0}, 5);
    sys.components[0].molFraction = 1.0e-20;
    sys.components[0].fugacityCoefficient = 1.0;
    sys.pressure = occupied.pressure;
    sys.runningEnergies = sys.computeTotalEnergies();
    return sys;
  };

  bool sawCfcmcIns = false, sawCbCfcmcIns = false;
  for (int attempt = 0; attempt < 40 && (!sawCfcmcIns || !sawCbCfcmcIns); ++attempt)
  {
    if (!sawCfcmcIns)
    {
      System cfcmcEmpty = makeCfcmcEmpty();
      const auto [e, acc] = MC_Moves::swapMove_CFCMC(random, cfcmcEmpty, 0, false, true);
      if (acc.z > 0.0)
      {
        EXPECT_TRUE(e.has_value());
        EXPECT_NEAR(std::log(acc.z), -expectedLogDeletion, 1e-6);
        sawCfcmcIns = true;
      }
    }
    if (!sawCbCfcmcIns)
    {
      System cfcmcEmpty = makeCfcmcEmpty();
      const auto [e, acc] = MC_Moves::swapMove_CFCMC_CBMC(random, cfcmcEmpty, 0, false, true);
      if (acc.z > 0.0)
      {
        EXPECT_TRUE(e.has_value());
        EXPECT_NEAR(std::log(acc.z), -expectedLogDeletion, 1e-6);
        sawCbCfcmcIns = true;
      }
    }
  }
  EXPECT_TRUE(sawCfcmcIns);
  EXPECT_TRUE(sawCbCfcmcIns);
}

// A reservoir of no fugacity (an external pressure of zero, a desorption into vacuum, or a mole fraction of zero): an
// insertion from it is never accepted, a deletion into it always. The logarithm of the prefactor beta f V / (N + 1)
// was log(0) and the prefactor N / (beta f V) of the deletion a division by zero, infinities the fast-math flags of
// the build assume never occur. (NaN read off the printed value: the fast-math build folds the comparisons.)
TEST(MC_ACCEPTANCE_LOG_SPACE, swap_moves_with_a_reservoir_of_no_fugacity)
{
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 6, false}}, {{100.0, 3.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 9.0, 9.0, 9.0, false, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  const Component x(forceField, "X", 190.0, 4.5e6, 0.01, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {},
                    {}, 5, 21, probabilities, std::nullopt, false);
  System system(forceField, SimulationBox(25.0, 25.0, 25.0), false, 300.0, 1e4, 1.0, {}, {x}, {}, {3}, 5);
  system.pressure = 0.0;
  system.runningEnergies = system.computeTotalEnergies();

  RandomNumber random(7);
  for (std::size_t attempt = 0; attempt < 20; ++attempt)
  {
    const auto [energy, acceptance] = MC_Moves::insertionMoveCBMC(random, system, 0);
    EXPECT_FALSE(energy.has_value());
    EXPECT_EQ(std::to_string(acceptance.z), std::to_string(0.0));
  }
  const auto [energy, acceptance] = MC_Moves::deletionMoveCBMC(random, system, 0, 0);
  EXPECT_TRUE(energy.has_value());
  EXPECT_EQ(std::to_string(acceptance.x).find("nan"), std::string::npos);
  EXPECT_EQ(std::to_string(acceptance.x).find("inf"), std::string::npos);
  EXPECT_GE(acceptance.x, 1.0);
}

// The prefactor of a swap is the difference of two logarithms: the quotient of a small and a large number leaves the
// range of a double where the numbers themselves do not. An exponent that is not a number belongs to no acceptance
// probability, and is rejected. One that a sum took to an infinity has the sign of that sum.
TEST(MC_ACCEPTANCE_LOG_SPACE, prefactors_outside_the_range_of_a_quotient_and_exponents_that_are_no_number)
{
  volatile double small = 1.0e-200;
  volatile double large = 1.0e200;
  const double expected = 400.0 * std::numbers::ln10;
  EXPECT_NEAR(MC_Moves::logSwapPrefactor(small, large), -expected, 1.0e-9);
  EXPECT_NEAR(MC_Moves::logSwapPrefactor(large, small), expected, 1.0e-9);
  EXPECT_NEAR(MC_Moves::logSwapPrefactor(6.0, 2.0), std::log(3.0), 1.0e-14);

  volatile std::uint64_t bits = 0x7FF8'0000'0000'0000u;
  EXPECT_EQ(MC_Moves::boundedExp(std::bit_cast<double>(static_cast<std::uint64_t>(bits))), 0.0);
  bits = 0xFFF8'0000'0000'0001u;
  EXPECT_EQ(MC_Moves::boundedExp(std::bit_cast<double>(static_cast<std::uint64_t>(bits))), 0.0);
  bits = 0xFFF0'0000'0000'0000u;
  EXPECT_EQ(MC_Moves::boundedExp(std::bit_cast<double>(static_cast<std::uint64_t>(bits))), 0.0);
  bits = 0x7FF0'0000'0000'0000u;
  EXPECT_EQ(MC_Moves::boundedExp(std::bit_cast<double>(static_cast<std::uint64_t>(bits))), std::exp(700.0));
  EXPECT_DOUBLE_EQ(MC_Moves::boundedExp(-1.0), std::exp(-1.0));
}

// The occupied side of a swap is empty (a deletion from N = 0): never accepted, whatever the reservoir, also one of no
// fugacity (which accepts every other deletion). A box or temperature that is not finite and positive, or a reservoir
// state that is no number, is refused instead of being read as a reservoir of no fugacity.
TEST(MC_ACCEPTANCE_LOG_SPACE, empty_occupied_side_and_states_that_are_no_state)
{
  EXPECT_GE(MC_Moves::logInsertionPrefactor(1.0, 1.0, 1.0, 1.0e4, 100.0, 0), 1.0e299);
  EXPECT_GE(MC_Moves::logInsertionPrefactor(1.0, 1.0, 1.0, 0.0, 100.0, 0), 1.0e299);
  EXPECT_LE(MC_Moves::logInsertionPrefactor(1.0, 1.0, 1.0, 0.0, 100.0, 3), -1.0e299);
  EXPECT_LE(MC_Moves::logInsertionPrefactor(1.0, 0.0, 1.0, 1.0e4, 100.0, 3), -1.0e299);
  EXPECT_NEAR(MC_Moves::logInsertionPrefactor(0.5, 0.25, 2.0, 8.0, 3.0, 2), std::log(0.5 * 0.25 * 2.0 * 8.0 * 3.0 / 2.0),
              1.0e-14);

  volatile std::uint64_t bits = 0x7FF8'0000'0000'0000u;
  const double notANumber = std::bit_cast<double>(static_cast<std::uint64_t>(bits));
  EXPECT_THROW(MC_Moves::logInsertionPrefactor(0.0, 1.0, 1.0, 1.0e4, 100.0, 1), std::invalid_argument);
  EXPECT_THROW(MC_Moves::logInsertionPrefactor(1.0, 1.0, 1.0, 1.0e4, -1.0, 1), std::invalid_argument);
  EXPECT_THROW(MC_Moves::logInsertionPrefactor(notANumber, 1.0, 1.0, 1.0e4, 100.0, 1), std::invalid_argument);
  EXPECT_THROW(MC_Moves::logInsertionPrefactor(1.0, 1.0, 1.0, notANumber, 100.0, 1), std::invalid_argument);
}
