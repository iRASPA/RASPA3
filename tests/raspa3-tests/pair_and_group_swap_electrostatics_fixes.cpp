#include <gtest/gtest.h>

import std;

import int3;
import double3;
import atom;
import molecule;
import forcefield;
import simulationbox;
import framework;
import component;
import system;
import input_reader;
import randomnumbers;
import running_energy;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_group_swap;
import mc_moves_pair_deletion_cbmc;
import mc_moves_pair_insertion_cbmc;

// The swaps of a pair and of a group of ions (PairSwap, PairSwapCBMC, GroupSwap, GroupSwapCBMC) and the hop of a
// tethered proton put their electrostatics together by hand. Two things are held here:
//
// - their acceptance takes the factor beta f V / N of every molecule as a logarithm of its own, so that a pair or a
//   group whose members have very unequal fugacities (the sum of the logarithms is an ordinary number) is not read
//   as a reservoir of no fugacity because the product of one member is below the range of a double;
//
// - the terms their electrostatics does not have (the real-space part of bond dipoles, the reciprocal field of the
//   guests of UseEwaldGuestPolarization, the reciprocal field of mobile framework atoms) can not be asked of them:
//   the system refuses these five moves in each of those cases, with the move named.

namespace
{

ForceField makeNonInteractingForceField()
{
  return ForceField({{"A", false, 1.0, 0.0, 0.0, 1, false}, {"B", false, 1.0, 0.0, 0.0, 1, false}},
                    {{0.0, 1.0}, {0.0, 1.0}}, ForceField::MixingRule::Lorentz_Berthelot, 4.0, 4.0, 4.0, false, false,
                    false);
}

Component makeIonComponent(const ForceField& forceField, std::size_t componentId, std::string_view name,
                           std::size_t type, const MCMoveProbabilities& probabilities)
{
  Component component = Component::makeIon(forceField, componentId, name, type, 0.0);
  component.mc_moves_probabilities = probabilities;
  component.fugacityCoefficient = 1.0;
  component.idealGasRosenbluthWeight = 1.0;
  return component;
}

// Two species of ions without any interaction (every energy is nought and every Rosenbluth ratio one) that are
// swapped as a pair, with the molecules of each at the given positions.
System makePairSystem(const std::vector<double3>& positionsA, const std::vector<double3>& positionsB,
                      double maximumPairDistance, double pressure)
{
  const ForceField forceField = makeNonInteractingForceField();
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::PairSwap, 1.0);

  Component componentA = makeIonComponent(forceField, 0, "A", 0, probabilities);
  Component componentB = makeIonComponent(forceField, 1, "B", 1, {});
  componentA.pairComponentId = 1;
  componentB.pairComponentId = 0;
  componentA.maximumPairDistance = maximumPairDistance;
  componentB.maximumPairDistance = maximumPairDistance;

  return System(forceField, SimulationBox(10.0, 10.0, 10.0), false, 300.0, pressure, 1.0, {}, {componentA, componentB},
                {positionsA, positionsB}, {0, 0}, 5);
}

// The same two species swapped as a group: one A with two B within 2 Angstrom of it.
System makeGroupSystem(double pressure)
{
  const ForceField forceField = makeNonInteractingForceField();
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::GroupSwap, 1.0);

  Component componentA = makeIonComponent(forceField, 0, "A", 0, probabilities);
  Component componentB = makeIonComponent(forceField, 1, "B", 1, {});
  componentA.groupComponentIds = {1, 1};
  componentA.maximumGroupDistance = 2.0;

  const std::vector<std::vector<double3>> positions(2);
  return System(forceField, SimulationBox(10.0, 10.0, 10.0), false, 300.0, pressure, 1.0, {},
                {componentA, componentB}, positions, {0, 0}, 5);
}

// The logarithm of the product of the mole fraction and the fugacity coefficient of the first species below: 1e-30
// times 1e-295 is 1e-325, which no double holds (the smallest is 4.9e-324), so that the product is nought.
constexpr double logSmallFugacityFactor = -325.0 * std::numbers::ln10;

// A reservoir in which the first species has next to no fugacity and the second makes up for it: the sum of the
// logarithms of a neutral pair or group is an ordinary number.
void setUnequalReservoir(System& system, double largeFugacityCoefficient)
{
  system.components[0].molFraction = 1.0e-30;
  system.components[0].fugacityCoefficient = 1.0e-295;
  system.components[1].molFraction = 1.0;
  system.components[1].fugacityCoefficient = largeFugacityCoefficient;
}

System makeCO2InFAU()
{
  const ForceField forceField = ForceField::makeZeoliteForceField(12.0, true, false, true);
  const Framework framework = Framework::makeFAU(forceField, int3(1, 1, 1));
  Component co2 = Component::makeCO2(forceField, 0, true);
  co2.mc_moves_probabilities.setProbability(Move::Types::Translation, 1.0);
  return System(forceField, std::nullopt, false, 300.0, 1e5, 1.0, {framework}, {co2}, {}, {4}, 5);
}

void switchOnPolarization(System& system)
{
  system.forceField.computePolarization = true;
  system.forceField.omitInterPolarization = false;
  system.forceField.omitInterInteractions = false;
  system.forceField.omitEwaldFourier = false;
}

// What the system says when it refuses: empty when it does not.
std::string refusal(const System& system)
{
  try
  {
    system.validateBondDipoles();
  }
  catch (const std::runtime_error& error)
  {
    return error.what();
  }
  return {};
}

// The same through the check that the input reader and the drivers run before a simulation.
std::string refusalOfTheDrivers(const System& system)
{
  try
  {
    InputReader::validateElectrostatics(system, InputReader::SimulationType::MonteCarlo);
  }
  catch (const std::runtime_error& error)
  {
    return error.what();
  }
  return {};
}

}  // namespace

// The acceptance of the insertion of a pair is (beta f_A V / (N_A + 1)) (beta f_B V_s b / k), that of its deletion the
// reciprocal. With x phi of A at 1e-325 the product beta f_A V was nought, and the logarithm that was taken of it
// that of a reservoir of no fugacity: the pair was never inserted. Each factor is a logarithm of its own now. (The
// pressure is one chosen for the arithmetic and not a state point: the pair is to be accepted, so that the distance
// of the two, which the radial bias of the CBMC move needs, can be read from their positions.)
TEST(PAIR_AND_GROUP_SWAP_PREFACTORS, a_pair_of_very_unequal_fugacities_is_inserted_by_the_sum_of_its_logarithms)
{
  constexpr double R_max = 2.0;
  const double sphereVolume = (4.0 / 3.0) * std::numbers::pi * R_max * R_max * R_max;

  const auto check = [&](auto insertionMove, auto deletionMove, bool radialBias)
  {
    System system = makePairSystem({}, {}, R_max, 1.0e45);
    setUnequalReservoir(system, 1.0e260);

    RandomNumber insertionRandom(918);
    const auto [insertionEnergy, insertionAcceptance] = insertionMove(insertionRandom, system);
    ASSERT_TRUE(insertionEnergy.has_value());
    ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 1uz);
    ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[1], 1uz);

    const double3 dr = system.simulationBox.applyPeriodicBoundaryConditions(
        system.spanOfMolecule(0, 0).front().position - system.spanOfMolecule(1, 0).front().position);
    const double r = dr.length();
    const double logBias = radialBias ? std::log(3.0 * r * r / (R_max * R_max)) : 0.0;
    const double expected = std::log(system.beta * system.pressure * system.simulationBox.volume) +
                            logSmallFugacityFactor + std::log(system.beta * system.pressure * sphereVolume) +
                            260.0 * std::numbers::ln10 + logBias;
    ASSERT_GT(insertionAcceptance.z, 0.0);
    EXPECT_NEAR(std::log(insertionAcceptance.z), expected, 1.0e-9);

    // the deletion of the same pair, in the same configuration, is the reciprocal
    RandomNumber deletionRandom(41);
    const auto [deletionEnergy, deletionAcceptance] = deletionMove(deletionRandom, system);
    EXPECT_FALSE(deletionEnergy.has_value());
    ASSERT_GT(deletionAcceptance.x, 0.0);
    EXPECT_NEAR(std::log(deletionAcceptance.x), -expected, 1.0e-9);
  };

  check([](RandomNumber& random, System& system) { return MC_Moves::pairInsertionMove(random, system, 0); },
        [](RandomNumber& random, System& system) { return MC_Moves::pairDeletionMove(random, system, 0, 0); }, false);
  check([](RandomNumber& random, System& system) { return MC_Moves::pairInsertionMoveCBMC(random, system, 0); },
        [](RandomNumber& random, System& system) { return MC_Moves::pairDeletionMoveCBMC(random, system, 0, 0); },
        true);
}

// The deletion read the product of nought as a reservoir that takes every deletion (an acceptance beyond the range
// of the exponential, exp(700) here), and the box was emptied of its pairs. One A with one B at 1 Angstrom, within
// the pair distance of 1.5 Angstrom, and two B out of range: N_A = 1, k = 1, and for the CBMC move the reverse
// radial bias R_max^2 / (3 r^2) = 0.75.
TEST(PAIR_AND_GROUP_SWAP_PREFACTORS, a_pair_of_very_unequal_fugacities_is_deleted_by_the_sum_of_its_logarithms)
{
  constexpr double R_max = 1.5;
  const double sphereVolume = (4.0 / 3.0) * std::numbers::pi * R_max * R_max * R_max;

  const auto check = [&](auto deletionMove, double logBias)
  {
    System system = makePairSystem({double3(0.5, 5.0, 5.0)},
                                   {double3(9.5, 5.0, 5.0), double3(5.0, 5.0, 5.0), double3(5.0, 8.0, 5.0)}, R_max,
                                   1.0e12);
    setUnequalReservoir(system, 1.0e300);

    RandomNumber random(91);
    const auto [energy, acceptance] = deletionMove(random, system);
    const double expected = -(std::log(system.beta * system.pressure * system.simulationBox.volume) +
                              logSmallFugacityFactor + std::log(system.beta * system.pressure * sphereVolume) +
                              300.0 * std::numbers::ln10) +
                            logBias;
    ASSERT_GT(acceptance.x, 0.0);
    EXPECT_NEAR(std::log(acceptance.x), expected, 1.0e-9);
  };

  check([](RandomNumber& random, System& system) { return MC_Moves::pairDeletionMove(random, system, 0, 0); }, 0.0);
  check([](RandomNumber& random, System& system) { return MC_Moves::pairDeletionMoveCBMC(random, system, 0, 0); },
        std::log(0.75));
}

// The same for a group of one A and two B: (beta f_A V / 1) (beta f_B V_s b_1 / 2) (beta f_B V_s b_2 / 1) for the
// insertion into an empty box (the reverse deletion picks the first satellite among two, the second among one),
// and the reciprocal for the deletion of that group.
TEST(PAIR_AND_GROUP_SWAP_PREFACTORS, a_group_of_very_unequal_fugacities_is_swapped_by_the_sum_of_its_logarithms)
{
  constexpr double R_max = 2.0;
  const double sphereVolume = (4.0 / 3.0) * std::numbers::pi * R_max * R_max * R_max;

  const auto check = [&](auto insertionMove, auto deletionMove, bool radialBias)
  {
    System system = makeGroupSystem(1.0e45);
    setUnequalReservoir(system, 1.0e125);

    RandomNumber insertionRandom(918);
    const auto [insertionEnergy, insertionAcceptance] = insertionMove(insertionRandom, system);
    ASSERT_TRUE(insertionEnergy.has_value());
    ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[0], 1uz);
    ASSERT_EQ(system.numberOfIntegerMoleculesPerComponent[1], 2uz);

    double logBias = 0.0;
    if (radialBias)
    {
      for (std::size_t satellite = 0; satellite < 2; ++satellite)
      {
        const double3 dr = system.simulationBox.applyPeriodicBoundaryConditions(
            system.spanOfMolecule(0, 0).front().position - system.spanOfMolecule(1, satellite).front().position);
        const double r = dr.length();
        logBias += std::log(3.0 * r * r / (R_max * R_max));
      }
    }
    const double logSatellite =
        std::log(system.beta * system.pressure * sphereVolume) + 125.0 * std::numbers::ln10;
    const double expected = std::log(system.beta * system.pressure * system.simulationBox.volume) +
                            logSmallFugacityFactor + 2.0 * logSatellite - std::log(2.0) + logBias;
    ASSERT_GT(insertionAcceptance.z, 0.0);
    EXPECT_NEAR(std::log(insertionAcceptance.z), expected, 1.0e-9);

    RandomNumber deletionRandom(41);
    const auto [deletionEnergy, deletionAcceptance] = deletionMove(deletionRandom, system);
    EXPECT_FALSE(deletionEnergy.has_value());
    ASSERT_GT(deletionAcceptance.x, 0.0);
    EXPECT_NEAR(std::log(deletionAcceptance.x), -expected, 1.0e-9);
  };

  check([](RandomNumber& random, System& system) { return MC_Moves::groupInsertionMove(random, system, 0); },
        [](RandomNumber& random, System& system) { return MC_Moves::groupDeletionMove(random, system, 0, 0); },
        false);
  check([](RandomNumber& random, System& system) { return MC_Moves::groupInsertionMoveCBMC(random, system, 0); },
        [](RandomNumber& random, System& system) { return MC_Moves::groupDeletionMoveCBMC(random, system, 0, 0); },
        true);
}

// The electrostatics of these five moves has no real-space part of bond dipoles, no reciprocal field of the guests
// and none of mobile framework atoms. That is right as long as the system refuses them wherever one of the three
// is there: with bond dipoles on a guest or on the framework, with UseEwaldGuestPolarization, and with the
// polarization by a framework that has mobile atoms. A system with only the translation is taken in each case;
// with one of the five it is refused with the move named, by the system itself and by the check of the drivers.
TEST(PAIR_AND_GROUP_SWAP_ELECTROSTATICS, moves_with_electrostatics_by_hand_are_refused_where_a_term_would_be_missing)
{
  struct Case
  {
    std::string name;
    std::string feature;
    std::function<void(System&)> prepare;
  };
  const std::vector<Case> cases{
      {"bond dipoles of a guest", "BondDipoles",
       [](System& system) { system.components.front().bondDipoles = {{0, 1, 0.1}}; }},
      {"bond dipoles of the framework", "BondDipoles",
       [](System& system) { system.framework->setBondDipoles({{0, 1, 0.1}}); }},
      {"the reciprocal field of the guests", "Reciprocal polarization",
       [](System& system)
       {
         switchOnPolarization(system);
         system.forceField.useEwaldGuestPolarization = true;
       }},
      {"the reciprocal field of mobile framework atoms", "Reciprocal polarization", [](System& system)
       {
         switchOnPolarization(system);
         system.framework->rigid = false;
       }}};
  const std::array moves{Move::Types::PairSwap, Move::Types::PairSwapCBMC, Move::Types::GroupSwap,
                         Move::Types::GroupSwapCBMC, Move::Types::TetheredProtonHop};

  // (without any of the four the moves are taken)
  {
    System system = makeCO2InFAU();
    for (const Move::Types move : moves) system.components.front().mc_moves_probabilities.setProbability(move, 1.0);
    EXPECT_TRUE(refusal(system).empty()) << refusal(system);
  }

  for (const Case& test : cases)
  {
    System system = makeCO2InFAU();
    test.prepare(system);
    ASSERT_TRUE(system.hasBondDipoles() || system.usesLivePolarization()) << test.name;
    EXPECT_TRUE(refusal(system).empty()) << test.name << ": " << refusal(system);

    for (const Move::Types move : moves)
    {
      const std::string expected =
          std::format("{} does not support the {} move", test.feature, Move::moveNames[std::to_underlying(move)]);
      system.components.front().mc_moves_probabilities.setProbability(move, 1.0);
      EXPECT_EQ(refusal(system), expected) << test.name;
      EXPECT_EQ(refusalOfTheDrivers(system), expected) << test.name;
      system.components.front().mc_moves_probabilities.setProbability(move, 0.0);
    }
  }
}
