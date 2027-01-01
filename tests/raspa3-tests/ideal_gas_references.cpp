#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "molecule_fixtures.hpp"

import std;

import units;
import atom;
import double3;
import forcefield;
import vdwparameters;
import component;
import simulationbox;
import system;
import mc_moves_move_types;
import mc_moves_probabilities;
import mc_moves_parallel_tempering_swap;
import system_preparation;
import mc_moves;
import randomnumbers;
import threadpool;
import archive;
import running_energy;
import reweighted_histogram;
import monte_carlo;

// The ideal-gas references of a flexible molecule: the Rosenbluth weight of the temperature of each replica, and the
// ratio of the intramolecular configuration integrals of two temperatures that an exchange of configurations with
// different molecule counts (and a reweighting) between them needs.

namespace
{

constexpr std::string_view kHarmonicDimerJson =
    R"({
  "CriticalTemperature" : 305.32,
  "CriticalPressure" : 4872000.0,
  "AcentricFactor" : 0.099,
  "pseudoAtoms" :
    [
      ["CH3", [0.0, 0.0, 0.0]],
      ["CH3", [0.0, 0.0, 0.0]]
    ],
  "Connectivity" : [
    [0, 1]
  ],
  "Bonds" : [
    [["CH3", "CH3"], "HARMONIC", [96500.0, 1.54]]
  ]
}
)";

ForceField makeForceField()
{
  return ForceField({{"CH3", false, 15.0, 0.0, 0.0, 6, false}, {"CH2", false, 14.0, 0.0, 0.0, 6, false}},
                    {{108.0, 3.76}, {56.0, 3.96}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                    true, false);
}

System makeSystem(const ForceField& forceField, std::string_view name, std::string_view json, double temperature,
                  std::size_t numberOfMolecules = 0)
{
  const TemporaryFile file{std::format("ideal-gas-{}.json", name), json};
  Component component{Component::Type::Adsorbate, 0, forceField, std::string(name), file.stemPath().string(), 5, 21,
                      MCMoveProbabilities(), std::nullopt, false};
  component.mc_moves_probabilities.setProbability(Move::Types::Translation, 1.0);
  component.mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, temperature, 1e5, 1.0, {}, {component}, {},
                {numberOfMolecules}, 5);
  system.components[0].swappable = true;
  return system;
}

// ln int w(x) exp(-u(x) / T) dx by the midpoint rule
double logIntegral(double lower, double upper, auto&& integrand)
{
  constexpr std::size_t steps = 200000;
  const double width = (upper - lower) / static_cast<double>(steps);
  double sum = 0.0;
  for (std::size_t i = 0; i < steps; ++i)
  {
    sum += integrand(lower + (static_cast<double>(i) + 0.5) * width);
  }
  return std::log(sum * width);
}

}  // namespace

// One harmonic bond: the growth draws its length from the normalized r^2 exp(-beta u(r)), so that the Rosenbluth
// weight is one at every temperature, while the configuration integral is int r^2 exp(-beta u(r)) dr.
TEST(IDEAL_GAS_REFERENCES, harmonic_dimer_has_unit_weight_and_the_integral_of_its_bond)
{
  const ForceField forceField = makeForceField();
  const System system = makeSystem(forceField, "dimer", kHarmonicDimerJson, 300.0);
  const std::vector<double> temperatures{600.0, 300.0, 400.0};
  const std::vector<Preparation::IdealGasReference> references = Preparation::idealGasReferences(system, 0, temperatures);

  auto exact = [](double T)
  {
    return logIntegral(0.5, 3.0, [&](double r)
                       { return r * r * std::exp(-0.5 * 96500.0 * (r - 1.54) * (r - 1.54) / T); });
  };
  ASSERT_EQ(references.size(), 3uz);
  for (std::size_t i = 0; i < 3; ++i)
  {
    EXPECT_EQ(references[i].temperature, temperatures[i]);
    EXPECT_NEAR(references[i].logRosenbluthWeight, 0.0, 1e-6);
    // relative to the lowest temperature
    EXPECT_NEAR(references[i].logPartitionFunction, exact(temperatures[i]) - exact(300.0), 0.02);
    EXPECT_LT(references[i].logPartitionFunctionError, 0.05);
  }
  EXPECT_EQ(references[1].logPartitionFunction, 0.0);
}

// Propane with fixed bonds: one harmonic bend, int sin(theta) exp(-beta u(theta)) dtheta.
TEST(IDEAL_GAS_REFERENCES, propane_has_the_integral_of_its_bend)
{
  const ForceField forceField = makeForceField();
  const System system = makeSystem(forceField, "propane", molecule_fixtures::kPropaneJson, 300.0);
  const std::vector<double> temperatures{300.0, 500.0};
  const std::vector<Preparation::IdealGasReference> references = Preparation::idealGasReferences(system, 0, temperatures);

  auto exact = [](double T)
  {
    const double theta0 = 114.0 * std::numbers::pi / 180.0;
    return logIntegral(0.0, std::numbers::pi, [&](double theta)
                       { return std::sin(theta) * std::exp(-0.5 * 62500.0 * (theta - theta0) * (theta - theta0) / T); });
  };
  EXPECT_NEAR(references[1].logPartitionFunction - references[0].logPartitionFunction, exact(500.0) - exact(300.0),
              0.02);
}

// The replicas of a ladder: each gets the weight of its temperature and the normalization of its insertions, and
// the exchange of configurations with different molecule counts has the ratio of the two in its acceptance.
TEST(IDEAL_GAS_REFERENCES, replicas_of_a_ladder_exchange_a_flexible_molecule)
{
  const ForceField forceField = makeForceField();
  const std::vector<double> temperatures{300.0, 400.0};
  std::vector<System> systems;
  systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0, 2));
  systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 400.0, 5));
  for (System& system : systems) system.buildConformationReservoirs();

  // not prepared: the ratio of the configuration integrals is not known, and the pair is refused
  EXPECT_FALSE(MC_Moves::parallelTemperingUnsupportedReason(systems[0], false).has_value());
  EXPECT_TRUE(MC_Moves::parallelTemperingUnsupportedReason(systems[0], true).has_value());
  EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(systems[0], systems[1]).has_value());

  const std::vector<double> other{350.0};
  const std::vector<std::vector<double>> others = Preparation::prepareIdealGasReferences(systems, temperatures, other);
  const std::vector<double> all{300.0, 400.0, 350.0};
  const std::vector<Preparation::IdealGasReference> references = Preparation::idealGasReferences(systems[0], 0, all);

  for (std::size_t i = 0; i < 2; ++i)
  {
    const Component& component = systems[i].components[0];
    ASSERT_TRUE(component.idealGasRosenbluthWeight.has_value());
    ASSERT_TRUE(component.logInsertionNormalization.has_value());
    // no weight was given: the computed one, and the normalization is the ln of the configuration integral
    EXPECT_NEAR(std::log(component.idealGasRosenbluthWeight.value()), references[i].logRosenbluthWeight, 1e-12);
    EXPECT_NEAR(component.logInsertionNormalization.value(), references[i].logPartitionFunction, 1e-12);
  }
  EXPECT_NEAR(others[0][0], references[2].logPartitionFunction, 1e-12);
  // between the two, as the integral grows with the temperature
  EXPECT_GT(others[0][0], references[0].logPartitionFunction);
  EXPECT_LT(others[0][0], references[1].logPartitionFunction);

  const std::optional<double> logAcceptance = MC_Moves::ParallelTemperingLogAcceptance(systems[0], systems[1]);
  ASSERT_TRUE(logAcceptance.has_value());
  auto logActivity = [](const System& system)
  {
    const Component& component = system.components[0];
    return std::log(system.beta * component.molFraction * component.fugacityCoefficient.value_or(1.0) *
                    system.pressure) -
           component.logInsertionNormalization.value();
  };
  const double expected = (systems[1].beta - systems[0].beta) * (systems[1].runningEnergies.potentialEnergy() -
                                                                 systems[0].runningEnergies.potentialEnergy()) +
                          3.0 * (logActivity(systems[0]) - logActivity(systems[1]));
  EXPECT_NEAR(logAcceptance.value(), expected, 1e-9);
}

// A list of weights is one per temperature of the ladder; one number for a flexible molecule on several
// temperatures is the weight of one of them.
TEST(IDEAL_GAS_REFERENCES, weights_of_a_ladder_are_given_per_temperature)
{
  const ForceField forceField = makeForceField();
  const std::vector<double> temperatures{300.0, 400.0};
  auto makeLadder = [&]()
  {
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 400.0));
    for (System& system : systems) system.buildConformationReservoirs();
    return systems;
  };
  {
    std::vector<System> systems = makeLadder();
    for (System& system : systems) system.components[0].idealGasRosenbluthWeightLadder = {0.11, 0.22};
    Preparation::prepareIdealGasReferences(systems, temperatures);
    EXPECT_EQ(systems[0].components[0].idealGasRosenbluthWeight.value(), 0.11);
    EXPECT_EQ(systems[1].components[0].idealGasRosenbluthWeight.value(), 0.22);
    // ln(W_used Z_b): the normalization follows the weight the replica is run with
    std::vector<System> computed = makeLadder();
    Preparation::prepareIdealGasReferences(computed, temperatures);
    for (std::size_t i = 0; i < 2; ++i)
    {
      EXPECT_NEAR(systems[i].components[0].logInsertionNormalization.value() -
                      std::log(systems[i].components[0].idealGasRosenbluthWeight.value()),
                  computed[i].components[0].logInsertionNormalization.value() -
                      std::log(computed[i].components[0].idealGasRosenbluthWeight.value()),
                  1e-12);
    }
  }
  {
    std::vector<System> systems = makeLadder();
    for (System& system : systems) system.components[0].idealGasRosenbluthWeightLadder = {0.11, 0.22, 0.33};
    EXPECT_THROW(Preparation::prepareIdealGasReferences(systems, temperatures), std::runtime_error);
  }
  {
    std::vector<System> systems = makeLadder();
    for (System& system : systems) system.components[0].idealGasRosenbluthWeight = 0.11;
    EXPECT_THROW(Preparation::prepareIdealGasReferences(systems, temperatures), std::runtime_error);
    // systems that were declared one by one have a weight each
    EXPECT_NO_THROW(Preparation::prepareIdealGasReferences(systems));
  }
  {
    // at one temperature there is no configuration integral to compare; the replicas share the computed weight
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    const std::vector<double> one{300.0};
    Preparation::prepareIdealGasReferences(systems, one);
    ASSERT_TRUE(systems[0].components[0].idealGasRosenbluthWeight.has_value());
    EXPECT_EQ(systems[0].components[0].idealGasRosenbluthWeight.value(),
              systems[1].components[0].idealGasRosenbluthWeight.value());
    EXPECT_FALSE(systems[0].components[0].logInsertionNormalization.has_value());
  }
}

// A weight that was given is in the activity of a replica only where the insertions divide by it: a molecule that
// is inserted without growth samples beta f over its configuration integral (beta f when it is rigid), whatever
// the weight, and the exchange compares the replicas with that.
TEST(IDEAL_GAS_REFERENCES, given_weight_is_in_the_exchange_only_where_the_insertions_divide_by_it)
{
  const ForceField forceField = makeForceField();
  const std::vector<double> temperatures{300.0, 400.0};
  {
    auto makeLadder = [&](bool grown)
    {
      std::vector<System> systems;
      for (const double temperature : temperatures)
      {
        systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, temperature));
        systems.back().buildConformationReservoirs();
        if (!grown)
        {
          systems.back().components[0].mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 0.0);
          systems.back().components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
        }
      }
      return systems;
    };
    std::vector<System> computed = makeLadder(false);
    Preparation::prepareIdealGasReferences(computed, temperatures);
    std::vector<System> given = makeLadder(false);
    for (System& system : given) system.components[0].idealGasRosenbluthWeightLadder = {0.11, 0.22};
    Preparation::prepareIdealGasReferences(given, temperatures);
    std::vector<System> grown = makeLadder(true);
    for (System& system : grown) system.components[0].idealGasRosenbluthWeightLadder = {0.11, 0.22};
    Preparation::prepareIdealGasReferences(grown, temperatures);
    for (std::size_t i = 0; i < 2; ++i)
    {
      EXPECT_FALSE(Preparation::insertionsDivideByIdealGasRosenbluthWeight(given[i], 0));
      EXPECT_TRUE(Preparation::insertionsDivideByIdealGasRosenbluthWeight(grown[i], 0));
      // without growth: the ln of the configuration integral, as when no weight is given
      EXPECT_NEAR(given[i].components[0].logInsertionNormalization.value(),
                  computed[i].components[0].logInsertionNormalization.value(), 1e-12);
      // with growth: the weight that was given in the place of the computed one
      EXPECT_NEAR(grown[i].components[0].logInsertionNormalization.value() -
                      std::log(grown[i].components[0].idealGasRosenbluthWeight.value()),
                  computed[i].components[0].logInsertionNormalization.value() -
                      std::log(computed[i].components[0].idealGasRosenbluthWeight.value()),
                  1e-12);
    }
  }
  {
    // a rigid molecule: its weight is one, whatever was given, and no normalization is prepared
    constexpr std::string_view rigidDimerJson =
        R"({
  "CriticalTemperature" : 305.32,
  "CriticalPressure" : 4872000.0,
  "AcentricFactor" : 0.099,
  "pseudoAtoms" :
    [
      ["CH3", [0.0, 0.0, 0.0]],
      ["CH3", [1.54, 0.0, 0.0]]
    ]
}
)";
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "rigid-dimer", rigidDimerJson, 300.0, 2));
    systems.push_back(makeSystem(forceField, "rigid-dimer", rigidDimerJson, 400.0, 5));
    ASSERT_TRUE(systems[0].components[0].rigid);
    systems[0].components[0].idealGasRosenbluthWeight = 0.5;
    systems[1].components[0].idealGasRosenbluthWeight = 0.25;
    Preparation::prepareIdealGasReferences(systems);
    EXPECT_FALSE(systems[0].components[0].logInsertionNormalization.has_value());

    auto logBetaFugacity = [](const System& system)
    {
      const Component& component = system.components[0];
      return std::log(system.beta * component.molFraction * component.fugacityCoefficient.value_or(1.0) *
                      system.pressure);
    };
    const double withoutWeights =
        (systems[1].beta - systems[0].beta) *
            (systems[1].runningEnergies.potentialEnergy() - systems[0].runningEnergies.potentialEnergy()) +
        3.0 * (logBetaFugacity(systems[0]) - logBetaFugacity(systems[1]));

    const std::optional<double> grown = MC_Moves::ParallelTemperingLogAcceptance(systems[0], systems[1]);
    ASSERT_TRUE(grown.has_value());
    EXPECT_NEAR(grown.value(), withoutWeights, 1e-9);

    for (System& system : systems)
    {
      system.components[0].mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 0.0);
      system.components[0].mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
    }
    const std::optional<double> placed = MC_Moves::ParallelTemperingLogAcceptance(systems[0], systems[1]);
    ASSERT_TRUE(placed.has_value());
    EXPECT_NEAR(placed.value(), withoutWeights, 1e-9);
  }
}

// The exchange itself: two replicas of harmonic dimers at 300 and 600 K, each sampling its own grand-canonical
// distribution with insertions and deletions. Exchanges of their configurations leave both distributions as they
// are when the acceptance has the ratio of the configuration integrals, here sqrt(T_B / T_A) per molecule of
// difference to a good approximation; without it the mean loading of the two replicas is pulled apart.
TEST(IDEAL_GAS_REFERENCES, exchanges_between_temperatures_leave_the_loadings_as_they_are)
{
  const ForceField forceField = makeForceField();
  const std::vector<double> temperatures{300.0, 600.0};

  enum class Exchange { None, Prepared, WithoutTheIntegrals };
  auto meanLoadings = [&](Exchange exchange) -> std::array<double, 2>
  {
    std::vector<System> systems;
    for (const double temperature : temperatures)
    {
      systems.push_back(makeSystem(forceField, "dimer", kHarmonicDimerJson, temperature));
      systems.back().buildConformationReservoirs();
      systems.back().precomputeTotalRigidEnergy();
      systems.back().runningEnergies = systems.back().computeTotalEnergies();
    }
    Preparation::prepareIdealGasReferences(systems, temperatures);
    if (exchange == Exchange::WithoutTheIntegrals)
    {
      // the weights alone (both are one): what the acceptance had before
      for (System& system : systems) system.components[0].logInsertionNormalization = 0.0;
    }

    RandomNumber random(11);
    std::size_t fractionalMoleculeSystem = 0;
    std::array<double, 2> sum{0.0, 0.0};
    constexpr std::size_t numberOfSteps = 400000;
    for (std::size_t step = 0; step < numberOfSteps; ++step)
    {
      for (std::size_t i = 0; i < 2; ++i)
      {
        MC_Moves::performRandomMoveProduction(random, systems[i], systems[i], 0, fractionalMoleculeSystem, 0);
      }
      if (exchange != Exchange::None && step % 2 == 0)
      {
        (void)MC_Moves::ParallelTemperingSwap(random, systems[0], systems[1]);
      }
      for (std::size_t i = 0; i < 2; ++i)
      {
        sum[i] += static_cast<double>(systems[i].numberOfIntegerMoleculesPerComponent[0]);
      }
    }
    return {sum[0] / static_cast<double>(numberOfSteps), sum[1] / static_cast<double>(numberOfSteps)};
  };

  const std::array<double, 2> reference = meanLoadings(Exchange::None);
  const std::array<double, 2> prepared = meanLoadings(Exchange::Prepared);
  const std::array<double, 2> without = meanLoadings(Exchange::WithoutTheIntegrals);
  EXPECT_NEAR(prepared[0], reference[0], 0.02);
  EXPECT_NEAR(prepared[1], reference[1], 0.02);
  EXPECT_GT(std::abs(without[0] - reference[0]) + std::abs(without[1] - reference[1]), 0.05);
}

// The reweighting driver takes a flexible adsorbate across temperatures (it was refused): the replicas carry the
// normalization of their temperature, which the reduced potentials and the configuration swaps use.
TEST(IDEAL_GAS_REFERENCES, reweighted_histogram_takes_a_flexible_adsorbate_across_temperatures)
{
  const ForceField forceField = makeForceField();
  System system = makeSystem(forceField, "dimer", kHarmonicDimerJson, 300.0);
  system.tmmc.maxMacrostate = 20;
  ReweightedHistogramParameters parameters;
  parameters.numberOfInitializationCycles = 0;
  parameters.numberOfProductionCycles = 10;
  parameters.writeBinaryRestartEvery = 0;
  const ReweightedHistogram driver(system, {300.0, 600.0}, {1e4}, parameters);
  ASSERT_EQ(driver.systems.size(), 2uz);
  const std::optional<double> cold = driver.systems[0].components[0].logInsertionNormalization;
  const std::optional<double> hot = driver.systems[1].components[0].logInsertionNormalization;
  ASSERT_TRUE(cold.has_value() && hot.has_value());
  // one harmonic bond: the configuration integral goes as sqrt(T) to a good approximation
  EXPECT_NEAR(hot.value() - cold.value(), 0.5 * std::log(2.0), 0.03);

  // one number for the two temperatures is the weight of one of them
  system.components[0].idealGasRosenbluthWeight = 0.5;
  EXPECT_THROW(ReweightedHistogram(system, {300.0, 600.0}, {1e4}, parameters), std::runtime_error);
  system.components[0].idealGasRosenbluthWeightLadder = {0.5, 0.25};
  EXPECT_NO_THROW(ReweightedHistogram(system, {300.0, 600.0}, {1e4}, parameters));
}

// A system on its own: the weight of a flexible molecule that is inserted with configurational bias and was given
// none is computed at the temperature of the system, to the tolerance, and a second estimate from other grows
// agrees with it.
TEST(IDEAL_GAS_REFERENCES, weight_of_a_single_system_is_computed_when_not_given)
{
  const ForceField forceField = makeForceField();
  std::vector<System> systems;
  systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
  Preparation::prepareSystems(systems);

  const Component& component = systems[0].components[0];
  ASSERT_TRUE(component.idealGasRosenbluthWeight.has_value());
  ASSERT_TRUE(component.idealGasRosenbluthWeightEstimate.has_value());
  EXPECT_EQ(component.idealGasRosenbluthWeightEstimate->temperature, 300.0);
  EXPECT_TRUE(component.idealGasRosenbluthWeightEstimate->converged);
  EXPECT_LE(component.idealGasRosenbluthWeightEstimate->relativeError, 5.0e-3);
  EXPECT_GE(component.idealGasRosenbluthWeightEstimate->numberOfGrows, 20000uz);
  // nothing is compared across temperatures
  EXPECT_FALSE(component.logInsertionNormalization.has_value());
  // said in the status of the component
  EXPECT_NE(systems[0].writeComponentStatus().find("grows of the isolated molecule"), std::string::npos);

  // other chunks are other grows: an independent estimate
  const Preparation::IdealGasReference other = Preparation::idealGasRosenbluthWeight(
      systems[0], 0, {.growsPerChunk = 1999, .minimumNumberOfGrows = 80000, .maximumNumberOfGrows = 80000});
  const double error = std::hypot(component.idealGasRosenbluthWeightEstimate->relativeError, other.relativeError);
  EXPECT_NEAR(std::log(component.idealGasRosenbluthWeight.value()), other.logRosenbluthWeight, 5.0 * error);
  EXPECT_NE(std::log(component.idealGasRosenbluthWeight.value()), other.logRosenbluthWeight);

  // prepared again, it is left as it is
  const double weight = component.idealGasRosenbluthWeight.value();
  Preparation::prepareSystems(systems);
  EXPECT_EQ(systems[0].components[0].idealGasRosenbluthWeight.value(), weight);
}

// What is not computed: a weight that was given, a molecule without conformations, and a flexible molecule that no
// move grows against its ideal gas.
TEST(IDEAL_GAS_REFERENCES, weight_is_not_computed_where_it_is_given_or_not_needed)
{
  const ForceField forceField = makeForceField();
  {
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    systems[0].components[0].idealGasRosenbluthWeight = 0.25;
    Preparation::prepareSystems(systems);
    EXPECT_EQ(systems[0].components[0].idealGasRosenbluthWeight.value(), 0.25);
    EXPECT_FALSE(systems[0].components[0].idealGasRosenbluthWeightEstimate.has_value());
  }
  {
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    systems[0].components[0].mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 0.0);
    EXPECT_FALSE(Preparation::needsIdealGasRosenbluthWeight(systems[0], 0));
    Preparation::prepareSystems(systems);
    EXPECT_FALSE(systems[0].components[0].idealGasRosenbluthWeight.has_value());

    // a Widom probe divides by the weight as an insertion does
    systems[0].components[0].mc_moves_probabilities.setProbability(Move::Types::Widom, 1.0);
    EXPECT_TRUE(Preparation::needsIdealGasRosenbluthWeight(systems[0], 0));

    // the pair and the group swap grow their molecules (the plain ones too)
    for (const Move::Types move : {Move::Types::GroupSwap, Move::Types::PairSwap})
    {
      systems[0].components[0].mc_moves_probabilities.setProbability(Move::Types::Widom, 0.0);
      EXPECT_FALSE(Preparation::needsIdealGasRosenbluthWeight(systems[0], 0));
      systems[0].components[0].mc_moves_probabilities.setProbability(move, 1.0);
      EXPECT_TRUE(Preparation::needsIdealGasRosenbluthWeight(systems[0], 0));
      systems[0].components[0].mc_moves_probabilities.setProbability(move, 0.0);
    }
  }
  {
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    systems[0].components[0].rigid = true;
    EXPECT_FALSE(Preparation::needsIdealGasRosenbluthWeight(systems[0], 0));
  }
}

// A computed weight belongs to its temperature: at another state point it is computed again, where a given one is
// kept.
TEST(IDEAL_GAS_REFERENCES, computed_weight_follows_the_temperature)
{
  const ForceField forceField = makeForceField();
  std::vector<System> systems;
  systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
  Preparation::prepareSystems(systems);
  const double cold = systems[0].components[0].idealGasRosenbluthWeight.value();

  systems[0].temperature = 500.0;
  systems[0].beta = 1.0 / (Units::KB * 500.0);
  Preparation::prepareStatePoint(systems[0]);
  ASSERT_TRUE(systems[0].components[0].idealGasRosenbluthWeightEstimate.has_value());
  EXPECT_EQ(systems[0].components[0].idealGasRosenbluthWeightEstimate->temperature, 500.0);
  const double hot = systems[0].components[0].idealGasRosenbluthWeight.value();
  // the torsion and the 1-4 pair are less of a hindrance at the higher temperature
  EXPECT_GT(hot, cold * 1.05);

  // the same as that of a system made at 500 K
  std::vector<System> made;
  made.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 500.0));
  Preparation::prepareSystems(made);
  // (to rounding: the two agreed to the last bit until 'double3::rotateAroundAxis' turned the other way, and
  // differ by 4e-16 since)
  EXPECT_NEAR(made[0].components[0].idealGasRosenbluthWeight.value(), hot, 1.0e-12 * hot);
}

// The chunks of grows are independent of the thread that makes them: the weight is the same number on one thread
// and on four.
TEST(IDEAL_GAS_REFERENCES, weight_does_not_depend_on_the_number_of_threads)
{
  const ForceField forceField = makeForceField();
  const System system = makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0);
  const Preparation::IdealGasSettings settings{.minimumNumberOfGrows = 40000, .maximumNumberOfGrows = 40000};

  auto& pool = ThreadPool::ThreadPool<ThreadPool::details::default_function_type, std::jthread>::instance();
  const ThreadPool::ThreadingType before = pool.getThreadingType();
  pool.init(1uz, ThreadPool::ThreadingType::Serial);
  const Preparation::IdealGasReference serial = Preparation::idealGasRosenbluthWeight(system, 0, settings);
  pool.init(4uz, ThreadPool::ThreadingType::ThreadPool);
  const Preparation::IdealGasReference threaded = Preparation::idealGasRosenbluthWeight(system, 0, settings);
  pool.init(1uz, before);

  EXPECT_EQ(serial.logRosenbluthWeight, threaded.logRosenbluthWeight);
  EXPECT_EQ(serial.relativeError, threaded.relativeError);
  EXPECT_EQ(serial.numberOfGrows, threaded.numberOfGrows);
}

// How a weight was computed is kept in a restart: the resumed run does not compute it again.
TEST(IDEAL_GAS_REFERENCES, computed_weight_is_kept_in_the_archive)
{
  const ForceField forceField = makeForceField();
  std::vector<System> systems;
  systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
  Preparation::prepareSystems(systems);
  const Component& component = systems[0].components[0];

  const std::filesystem::path path = std::filesystem::temp_directory_path() / "ideal-gas-weight-component.bin";
  {
    std::ofstream file(path, std::ios::binary);
    Archive<std::ofstream> archive(file);
    archive << component;
  }
  Component read;
  {
    std::ifstream file(path, std::ios::binary);
    Archive<std::ifstream> archive(file);
    archive >> read;
  }
  std::filesystem::remove(path);

  ASSERT_TRUE(read.idealGasRosenbluthWeight.has_value());
  ASSERT_TRUE(read.idealGasRosenbluthWeightEstimate.has_value());
  EXPECT_EQ(read.idealGasRosenbluthWeight.value(), component.idealGasRosenbluthWeight.value());
  EXPECT_EQ(read.idealGasRosenbluthWeightEstimate->temperature, 300.0);
  EXPECT_EQ(read.idealGasRosenbluthWeightEstimate->numberOfGrows,
            component.idealGasRosenbluthWeightEstimate->numberOfGrows);
  EXPECT_EQ(read.idealGasRosenbluthWeightEstimate->relativeError,
            component.idealGasRosenbluthWeightEstimate->relativeError);
  EXPECT_EQ(read.idealGasRosenbluthWeightEstimate->converged, component.idealGasRosenbluthWeightEstimate->converged);
}

// The tolerance of a component ('IdealGasRosenbluthWeightTolerance') comes before the default: a tighter one takes
// more grows, and one that the maximum number of grows does not reach is told.
TEST(IDEAL_GAS_REFERENCES, tolerance_of_the_component_sets_the_number_of_grows)
{
  const ForceField forceField = makeForceField();
  auto prepared = [&](std::optional<double> tolerance, const Preparation::IdealGasSettings& settings)
  {
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    systems[0].components[0].idealGasRosenbluthWeightTolerance = tolerance;
    Preparation::prepareSystems(systems, settings);
    return systems[0].components[0].idealGasRosenbluthWeightEstimate.value();
  };

  const Component::IdealGasRosenbluthWeightEstimate loose = prepared(std::nullopt, {});
  const Component::IdealGasRosenbluthWeightEstimate tight = prepared(1.0e-3, {});
  EXPECT_TRUE(loose.converged);
  EXPECT_TRUE(tight.converged);
  EXPECT_LE(tight.relativeError, 1.0e-3);
  EXPECT_GT(tight.numberOfGrows, loose.numberOfGrows);

  const Component::IdealGasRosenbluthWeightEstimate capped = prepared(1.0e-6, {.maximumNumberOfGrows = 40000});
  EXPECT_FALSE(capped.converged);
  EXPECT_EQ(capped.numberOfGrows, 40000uz);
}

// A rigid or single-site molecule under a finite-cutoff charge method has the energy of the isolated molecule (the
// self term of its charges), which the box adds to every insertion and the computed weight exp(-beta U) divides
// out: its configuration integral is exp(-beta U), and the normalization of its insertions L(beta) = -beta U enters
// the reweighting between the temperatures like that of a flexible molecule. It was left at zero for these
// components, which biased the reweighted states by N (beta_k - beta) U.
TEST(IDEAL_GAS_REFERENCES, charged_single_site_molecule_has_the_normalization_of_its_charge_correction)
{
  ForceField forceField({{"Na", false, 22.99, 0.8, 0.0, 11, false}}, {{50.0, 2.5}},
                        ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, true);
  forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  forceField.EwaldAlpha = 0.2;
  constexpr std::string_view ionJson = R"({
  "CriticalTemperature" : 300.0,
  "CriticalPressure" : 4000000.0,
  "AcentricFactor" : 0.0,
  "pseudoAtoms" : [["Na", [0.0, 0.0, 0.0]]]
}
)";
  const std::vector<double> temperatures{300.0, 400.0};
  std::vector<System> systems;
  systems.push_back(makeSystem(forceField, "ion", ionJson, 300.0));
  systems.push_back(makeSystem(forceField, "ion", ionJson, 400.0));
  const double correction = systems[0].isolatedChargeCorrectionEnergy(systems[0].components[0].atoms);
  ASSERT_NE(correction, 0.0);

  const std::vector<double> other{350.0};
  const std::vector<std::vector<double>> others = Preparation::prepareIdealGasReferences(systems, temperatures, other);
  for (const System& system : systems)
  {
    const Component& component = system.components[0];
    ASSERT_TRUE(component.idealGasRosenbluthWeight.has_value());
    EXPECT_NEAR(std::log(component.idealGasRosenbluthWeight.value()), -system.beta * correction,
                1e-12 * std::abs(system.beta * correction));
    ASSERT_TRUE(component.logInsertionNormalization.has_value());
    EXPECT_NEAR(component.logInsertionNormalization.value(), -system.beta * correction,
                1e-12 * std::abs(system.beta * correction));
  }
  EXPECT_NEAR(others[0][0], -correction / (Units::KB * 350.0), 1e-12 * std::abs(correction / (Units::KB * 350.0)));
}

namespace
{
// A system of several components, each read from its own json; no moves but translation.
System makeMixture(const ForceField& forceField, double temperature,
                   std::vector<std::pair<std::string, std::string_view>> definitions,
                   std::vector<std::size_t> numberOfMolecules)
{
  std::vector<Component> components;
  for (std::size_t id = 0; id < definitions.size(); ++id)
  {
    const TemporaryFile file{std::format("ideal-gas-{}.json", definitions[id].first), definitions[id].second};
    components.emplace_back(Component::Type::Adsorbate, id, forceField, definitions[id].first,
                            file.stemPath().string(), 5, 21, MCMoveProbabilities(), std::nullopt, false);
    components.back().mc_moves_probabilities.setProbability(Move::Types::Translation, 1.0);
  }
  return System(forceField, SimulationBox(30.0, 30.0, 30.0), false, temperature, 1e5, 1.0, {}, components, {},
                numberOfMolecules, 5);
}

constexpr std::string_view kRigidDimerJson =
    R"({
  "CriticalTemperature" : 305.32,
  "CriticalPressure" : 4872000.0,
  "AcentricFactor" : 0.099,
  "pseudoAtoms" :
    [
      ["CH3", [0.0, 0.0, 0.0]],
      ["CH3", [1.54, 0.0, 0.0]]
    ]
}
)";

constexpr std::string_view kMethylJson =
    R"({
  "CriticalTemperature" : 190.56,
  "CriticalPressure" : 4599000.0,
  "AcentricFactor" : 0.011,
  "pseudoAtoms" : [["CH3", [0.0, 0.0, 0.0]]]
}
)";
}  // namespace

// Two replicas of a fixed-N semi-grand ensemble (identity changes, no insertions) run without an external pressure,
// which the identity change leaves out of its ratio of fugacities. The exchange of two configurations of the same
// total count but another composition has the ratio of the activities of the components without the pressure,
// which is a factor of every one of them; ln 0 refused every such exchange.
TEST(IDEAL_GAS_REFERENCES, semi_grand_replicas_exchange_compositions_without_an_external_pressure)
{
  const ForceField forceField = makeForceField();
  auto make = [&](double temperature, std::size_t numberOfDimers, std::size_t numberOfMethyls, double fraction)
  {
    System system = makeMixture(forceField, temperature, {{"rigid-dimer", kRigidDimerJson}, {"methyl", kMethylJson}},
                                {numberOfDimers, numberOfMethyls});
    system.components[0].molFraction = fraction;
    system.components[1].molFraction = 1.0 - fraction;
    system.pressure = 0.0;
    return system;
  };
  System a = make(300.0, 2, 3, 0.4);
  System b = make(400.0, 3, 2, 0.7);
  ASSERT_EQ(a.numberOfIntegerMoleculesPerComponent[0], 2uz);
  ASSERT_EQ(b.numberOfIntegerMoleculesPerComponent[0], 3uz);

  auto logActivity = [](const System& system, std::size_t componentId)
  {
    const Component& component = system.components[componentId];
    return std::log(system.beta * component.molFraction * component.fugacityCoefficient.value_or(1.0));
  };
  const double expected =
      (b.beta - a.beta) * (b.runningEnergies.potentialEnergy() - a.runningEnergies.potentialEnergy()) +
      (logActivity(a, 0) - logActivity(b, 0)) - (logActivity(a, 1) - logActivity(b, 1));
  const std::optional<double> withoutPressure = MC_Moves::ParallelTemperingLogAcceptance(a, b);
  ASSERT_TRUE(withoutPressure.has_value());
  EXPECT_NEAR(withoutPressure.value(), expected, 1e-9);

  // at a pressure the same: it cancels between the components
  a.pressure = 1e5;
  b.pressure = 2e5;
  const std::optional<double> withPressure = MC_Moves::ParallelTemperingLogAcceptance(a, b);
  ASSERT_TRUE(withPressure.has_value());
  EXPECT_NEAR(withPressure.value(), expected, 1e-9);

  // a change of the total count is an exchange with the reservoir, which has no activity at a pressure of zero
  a.pressure = 0.0;
  const System c = make(400.0, 3, 3, 0.7);
  EXPECT_FALSE(MC_Moves::ParallelTemperingLogAcceptance(a, c).has_value());
}

// A move that takes other components along counts for the components it takes, not for every component of the
// system: a co-adsorbate that is inserted by its own conventional swap does not divide by its weight because two
// others change into each other with configurational bias (it was taken to, which put a weight that was given into
// its activity in the exchange and in the reweighting).
TEST(IDEAL_GAS_REFERENCES, a_shared_growing_move_counts_for_the_components_it_takes)
{
  const ForceField forceField = makeForceField();
  System system =
      makeMixture(forceField, 300.0,
                  {{"butane-a", molecule_fixtures::kButaneJson},
                   {"butane-b", molecule_fixtures::kButaneJson},
                   {"butane-c", molecule_fixtures::kButaneJson}},
                  {0, 0, 0});
  for (Component& component : system.components) component.mc_moves_probabilities.setProbability(Move::Types::Swap, 1.0);
  system.components[1].mc_moves_probabilities.setProbability(Move::Types::IdentityChangeCBMC, 1.0);
  system.components[1].identityChanges = {2};

  EXPECT_FALSE(Preparation::insertionsDivideByIdealGasRosenbluthWeight(system, 0));
  EXPECT_TRUE(Preparation::insertionsDivideByIdealGasRosenbluthWeight(system, 1));
  EXPECT_TRUE(Preparation::insertionsDivideByIdealGasRosenbluthWeight(system, 2));
  EXPECT_FALSE(Preparation::needsIdealGasRosenbluthWeight(system, 0));
  EXPECT_TRUE(Preparation::needsIdealGasRosenbluthWeight(system, 2));

  // the partner of a pair swap is taken along
  system.components[2].mc_moves_probabilities.setProbability(Move::Types::PairSwap, 1.0);
  system.components[2].pairComponentId = 0;
  EXPECT_TRUE(Preparation::insertionsDivideByIdealGasRosenbluthWeight(system, 0));
  system.components[2].mc_moves_probabilities.setProbability(Move::Types::PairSwap, 0.0);
  EXPECT_FALSE(Preparation::insertionsDivideByIdealGasRosenbluthWeight(system, 0));

  // and a satellite of a group swap
  system.components[1].mc_moves_probabilities.setProbability(Move::Types::GroupSwapCBMC, 1.0);
  system.components[1].groupComponentIds = {0, 0};
  EXPECT_TRUE(Preparation::insertionsDivideByIdealGasRosenbluthWeight(system, 0));
}

// A molecule of one conformation has a known ideal-gas Rosenbluth weight: one, and with charges under a finite cut-off
// the Boltzmann factor of the energy that the charge method gives it in isolation. A weight that was given was taken in
// its place by the insertions that grow the molecule, also the 1.0 that is right with the Ewald summation, and they
// sampled another fugacity than the one asked for.
TEST(IDEAL_GAS_REFERENCES, weight_of_a_molecule_of_one_conformation_is_known_whatever_is_given)
{
  constexpr std::string_view ionJson = R"({
  "CriticalTemperature" : 300.0,
  "CriticalPressure" : 4000000.0,
  "AcentricFactor" : 0.0,
  "pseudoAtoms" : [["Na", [0.0, 0.0, 0.0]]]
}
)";
  constexpr std::string_view dipoleJson = R"({
  "CriticalTemperature" : 300.0,
  "CriticalPressure" : 4000000.0,
  "AcentricFactor" : 0.0,
  "pseudoAtoms" : [["Na", [0.0, 0.0, 0.0]], ["Cl", [1.2, 0.0, 0.0]]]
}
)";
  const std::vector<double> temperatures{300.0, 400.0};
  using ChargeMethod = ForceField::ChargeMethod;
  for (const ChargeMethod method : {ChargeMethod::Ewald, ChargeMethod::Wolf})
  {
    ForceField forceField({{"Na", false, 22.99, 0.8, 0.0, 11, false}, {"Cl", false, 35.45, -0.8, 0.0, 17, false}},
                          {{50.0, 2.5}, {50.0, 3.5}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                          false, true);
    forceField.chargeMethod = method;
    forceField.EwaldAlpha = 0.2;
    for (const auto& [name, json] : {std::pair{"ion", ionJson}, std::pair{"dipole", dipoleJson}})
    {
      for (const Move::Types swap : {Move::Types::SwapCBMC, Move::Types::Swap})
      {
        for (const std::optional<double> weight : {std::optional<double>{}, std::optional(1.0), std::optional(0.5)})
        {
          const std::string label = std::format("{} {} {} {}", method == ChargeMethod::Wolf ? "Wolf" : "Ewald", name,
                                                std::to_underlying(swap), weight.value_or(0.0));
          auto makeLadder = [&]
          {
            std::vector<System> systems;
            for (const double temperature : temperatures)
            {
              systems.push_back(makeSystem(forceField, name, json, temperature));
              Component& component = systems.back().components[0];
              component.idealGasRosenbluthWeight = weight;
              component.mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 0.0);
              component.mc_moves_probabilities.setProbability(swap, 1.0);
            }
            return systems;
          };
          const double energy = makeLadder()[0].isolatedChargeCorrectionEnergy(makeLadder()[0].components[0].atoms);
          ASSERT_EQ(energy != 0.0, method == ChargeMethod::Wolf) << label;
          const auto expectKnown = [&](double value, double temperature)
          {
            const double known = -energy / (Units::KB * temperature);
            EXPECT_NEAR(value, known, 1e-12 * std::abs(known)) << label;
          };

          // each on its own, as grand-canonical Monte Carlo and TMMC prepare them
          std::vector<System> alone = makeLadder();
          Preparation::prepareSystems(alone);
          for (const System& system : alone)
            expectKnown(system.components[0].logIdealGasRosenbluthWeight(), system.temperature);

          // as replicas of a ladder, also with one weight given per temperature
          for (const bool list : {false, true})
          {
            std::vector<System> ladder = makeLadder();
            if (list && !weight.has_value()) continue;
            if (list)
            {
              for (System& system : ladder)
                system.components[0].idealGasRosenbluthWeightLadder = {weight.value(), 2.0 * weight.value()};
            }
            const std::vector<std::vector<double>> others =
                Preparation::prepareIdealGasReferences(ladder, temperatures, std::vector<double>{350.0});
            for (const System& system : ladder)
            {
              expectKnown(system.components[0].logIdealGasRosenbluthWeight(), system.temperature);
              expectKnown(system.components[0].logInsertionNormalization.value_or(0.0), system.temperature);
            }
            expectKnown(others[0][0], 350.0);
          }
        }
      }
    }
  }
}

// It is told once for the replicas of a ladder, and not where the weight that was given is the known one.
TEST(IDEAL_GAS_REFERENCES, a_weight_that_is_not_used_is_told_once)
{
  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  constexpr std::string_view atomJson = R"({
  "CriticalTemperature" : 300.0,
  "CriticalPressure" : 4000000.0,
  "AcentricFactor" : 0.0,
  "pseudoAtoms" : [["X", [0.0, 0.0, 0.0]]]
}
)";
  const auto told = [&](std::optional<double> weight)
  {
    std::vector<System> systems;
    for (const double temperature : {300.0, 350.0, 400.0})
    {
      systems.push_back(makeSystem(forceField, "atom", atomJson, temperature));
      systems.back().components[0].idealGasRosenbluthWeight = weight;
    }
    std::ostringstream captured;
    std::streambuf* const before = std::cerr.rdbuf(captured.rdbuf());
    Preparation::prepareSystems(systems);
    std::cerr.rdbuf(before);
    return captured.str();
  };
  EXPECT_EQ(told(std::nullopt), "");
  EXPECT_EQ(told(1.0), "");
  const std::string warning = told(2.0);
  EXPECT_NE(warning.find("'atom' is not used"), std::string::npos) << warning;
  EXPECT_EQ(std::ranges::count(warning, '\n'), 1) << warning;
}

// An ideal gas of single atoms in grand-canonical Monte Carlo: the loading is beta f V, also with a weight in the
// input. The insertions with configurational bias divided by it, and a weight of two gave half the loading.
TEST(IDEAL_GAS_REFERENCES, a_given_weight_does_not_change_the_loading_of_single_atoms)
{
  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{0.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  Component atom(forceField, "atom", 1.0, 1.0, 0.0, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5,
                 21);
  atom.mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 1.0);
  atom.swappable = true;
  atom.fugacityCoefficient = 1.0;
  atom.idealGasRosenbluthWeight = 2.0;
  const double pressure = 3.0e6;
  const System system(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, pressure, 1.0, {}, {atom}, {}, {20},
                      5);
  const double expected = system.beta * system.pressure * system.simulationBox.volume;
  ASSERT_GT(expected, 15.0);

  MonteCarlo simulation({8000, 0, 500, 0, 1000000, 10000000, 500, 5000}, {system}, 12uz, 5, false);
  simulation.run();
  const double loading = simulation.systems[0].averageLoadings.averageLoadingNumberOfMolecules(0).first;
  EXPECT_NEAR(loading, expected, 0.05 * expected);
}

// A flexible molecule that is probed (Widom) and not exchanged divides by the weight of the temperature and the
// Hamiltonian of its replica: one number given for a ladder of temperatures, or for replicas whose solute
// Hamiltonian is scaled differently, is the weight of one of them, and is refused (it was used at every one).
TEST(IDEAL_GAS_REFERENCES, one_weight_for_a_probed_flexible_molecule_on_several_states_is_refused)
{
  const ForceField forceField = makeForceField();
  auto makeReplicas = [&](std::vector<double> temperatures)
  {
    std::vector<System> systems;
    for (const double temperature : temperatures)
    {
      systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, temperature));
      Component& component = systems.back().components[0];
      component.swappable = false;
      component.mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 0.0);
      component.mc_moves_probabilities.setProbability(Move::Types::Widom, 1.0);
      component.idealGasRosenbluthWeight = 0.11;
    }
    return systems;
  };
  {
    const std::vector<double> temperatures{300.0, 400.0};
    std::vector<System> systems = makeReplicas(temperatures);
    ASSERT_TRUE(Preparation::needsIdealGasRosenbluthWeight(systems[0], 0));
    EXPECT_THROW(Preparation::prepareIdealGasReferences(systems, temperatures), std::runtime_error);
    // a list, one per temperature, is the weight of each
    for (System& system : systems) system.components[0].idealGasRosenbluthWeightLadder = {0.11, 0.22};
    EXPECT_NO_THROW(Preparation::prepareIdealGasReferences(systems, temperatures));
    EXPECT_EQ(systems[1].components[0].idealGasRosenbluthWeight.value(), 0.22);
  }
  {
    // solute tempering: one temperature, the Hamiltonian of the molecule scaled per replica
    const std::vector<double> temperatures{300.0, 300.0};
    std::vector<System> systems = makeReplicas(temperatures);
    for (System& system : systems) system.soluteTemperingComponent = 0uz;
    systems[1].soluteTemperingLambda = 0.8;
    EXPECT_THROW(Preparation::prepareReplicas(systems, {.ladderTemperatures = temperatures, .acrossTemperatures = false}),
                 std::runtime_error);
  }
}

// The ideal-gas energy (the mean intramolecular energy of the molecule in the ideal gas) of a flexible molecule
// depends on the temperature: on a ladder each replica takes the entry of the list for its own temperature, and
// one number for replicas at several temperatures is refused (it was used at every one). A rigid molecule has one.
TEST(IDEAL_GAS_REFERENCES, ideal_gas_energies_of_a_ladder_are_given_per_temperature)
{
  const ForceField forceField = makeForceField();
  const std::vector<double> temperatures{300.0, 400.0};
  auto makeLadder = [&](std::string_view json)
  {
    std::vector<System> systems;
    for (const double temperature : temperatures)
    {
      systems.push_back(makeSystem(forceField, "ideal-gas-energy", json, temperature));
    }
    return systems;
  };
  {
    std::vector<System> systems = makeLadder(molecule_fixtures::kButaneJson);
    for (System& system : systems) system.components[0].idealGasEnergyLadder = {1.0, 2.0};
    Preparation::prepareIdealGasEnergies(systems, temperatures);
    EXPECT_EQ(systems[0].components[0].idealGasEnergy.value(), 1.0);
    EXPECT_EQ(systems[1].components[0].idealGasEnergy.value(), 2.0);
    for (System& system : systems) system.components[0].idealGasEnergyLadder = {1.0, 2.0, 3.0};
    EXPECT_THROW(Preparation::prepareIdealGasEnergies(systems, temperatures), std::runtime_error);
  }
  {
    std::vector<System> systems = makeLadder(molecule_fixtures::kButaneJson);
    for (System& system : systems) system.components[0].idealGasEnergy = 1.0;
    EXPECT_THROW(Preparation::prepareIdealGasEnergies(systems, temperatures), std::runtime_error);
    EXPECT_THROW(Preparation::prepareIdealGasReferences(systems, temperatures), std::runtime_error);
    // systems that were declared one by one have an energy each
    EXPECT_NO_THROW(Preparation::prepareIdealGasEnergies(systems, {}));
  }
  {
    std::vector<System> systems = makeLadder(kRigidDimerJson);
    ASSERT_TRUE(systems[0].components[0].rigid);
    for (System& system : systems) system.components[0].idealGasEnergy = 1.0;
    EXPECT_NO_THROW(Preparation::prepareIdealGasEnergies(systems, temperatures));
  }
}

// The free energy a finite-cutoff charge method gives an isolated flexible molecule when its charges are switched on:
// a lambda path has it between its ends, and the excess chemical potential refers to a molecule that has it already.
// Left in, mu_ex of a flexible charged molecule was off by it. For two charges on a soft spring it is a ratio of two
// integrals over their distance, with the energy of the box as the integrand.
TEST(IDEAL_GAS_REFERENCES, a_flexible_charged_molecule_has_the_free_energy_of_its_own_charges)
{
  constexpr std::string_view json = R"({
  "CriticalTemperature" : 300.0,
  "CriticalPressure" : 4000000.0,
  "AcentricFactor" : 0.0,
  "pseudoAtoms" : [["P", [0.0, 0.0, 0.0]], ["M", [2.0, 0.0, 0.0]]],
  "Connectivity" : [[0, 1]],
  "Bonds" : [[["P", "M"], "HARMONIC", [2000.0, 2.0]]]
}
)";
  ForceField forceField({{"P", false, 15.0, 0.6, 0.0, 6, false}, {"M", false, 15.0, -0.6, 0.0, 6, false}},
                        {{50.0, 3.0}, {50.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                        false, true);
  forceField.EwaldAlpha = 0.2;
  for (const ForceField::ChargeMethod method : {ForceField::ChargeMethod::Wolf, ForceField::ChargeMethod::Ewald})
  {
    forceField.chargeMethod = method;
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "ion-pair", json, 300.0));
    systems[0].components[0].hasFractionalMolecule = true;
    Preparation::prepareIdealGasRosenbluthWeights(systems);
    const double computed = systems[0].isolatedChargeFreeEnergy(0);
    if (method == ForceField::ChargeMethod::Ewald)
    {
      EXPECT_EQ(computed, 0.0);
      continue;
    }

    // one molecule in the box, stretched to every distance, with its charges and without
    System box = makeSystem(forceField, "ion-pair", json, 300.0, 1);
    const double beta = box.beta;
    std::span<Atom> atoms = box.spanOfMoleculeAtoms();
    ASSERT_EQ(atoms.size(), 2uz);
    const auto energy = [&](double r, double scaling)
    {
      atoms[0].position = double3(10.0, 10.0, 10.0);
      atoms[1].position = double3(10.0 + r, 10.0, 10.0);
      for (Atom& atom : atoms) atom.scalingCoulomb = scaling;
      return box.computeTotalEnergies().potentialEnergy();
    };
    constexpr std::size_t steps = 2000;
    const double offset = energy(2.0, 1.0);
    double coupled = 0.0, decoupled = 0.0;
    for (std::size_t i = 0; i != steps; ++i)
    {
      const double r = 4.5 * (static_cast<double>(i) + 0.5) / static_cast<double>(steps);
      coupled += r * r * std::exp(-beta * (energy(r, 1.0) - offset));
      decoupled += r * r * std::exp(-beta * energy(r, 0.0));
    }
    const double expected = offset - std::log(coupled / decoupled) / beta;
    ASSERT_GT(std::abs(beta * expected), 0.1);
    EXPECT_NEAR(beta * computed, beta * expected, 0.02) << "beta F " << beta * expected;

    // no fractional molecule, no path: the component is told of none
    systems[0].components[0].hasFractionalMolecule = false;
    Preparation::prepareIdealGasRosenbluthWeights(systems);
    EXPECT_EQ(systems[0].isolatedChargeFreeEnergy(0), 0.0);
  }
}

// Systems that were declared one by one exchange their configurations as replicas do. With a first one that does not
// exchange its molecules, none of them was given the ratio of the configuration integrals, and every exchange between
// the temperatures of the others was refused.
TEST(IDEAL_GAS_REFERENCES, a_closed_first_replica_leaves_the_exchange_of_the_open_ones)
{
  const ForceField forceField = makeForceField();
  std::vector<System> systems;
  systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0, 2));
  systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0, 2));
  systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 400.0, 5));
  systems[0].components[0].mc_moves_probabilities.setProbability(Move::Types::SwapCBMC, 0.0);
  systems[0].components[0].swappable = false;
  for (System& system : systems) system.buildConformationReservoirs();
  Preparation::prepareIdealGasReferences(systems);

  const std::vector<double> temperatures{300.0, 400.0};
  const std::vector<Preparation::IdealGasReference> references =
      Preparation::idealGasReferences(systems[1], 0, temperatures);
  ASSERT_TRUE(systems[1].components[0].logInsertionNormalization.has_value());
  ASSERT_TRUE(systems[2].components[0].logInsertionNormalization.has_value());
  EXPECT_NEAR(systems[2].components[0].logInsertionNormalization.value() -
                  systems[1].components[0].logInsertionNormalization.value(),
              references[1].logPartitionFunction - references[0].logPartitionFunction, 0.02);
  EXPECT_TRUE(MC_Moves::ParallelTemperingLogAcceptance(systems[1], systems[2]).has_value());
}

// Under a finite-cutoff charge method the energy of a charged molecule in isolation depends on the cut-off, which
// replicas that were declared one by one (or whose automatic cut-off follows their box) have each for themselves. The
// weight and the configuration integral of the first replica were given to all of them.
TEST(IDEAL_GAS_REFERENCES, replicas_with_cut_offs_of_their_own_have_the_references_of_their_own_molecule)
{
  constexpr std::string_view json = R"({
  "CriticalTemperature" : 300.0,
  "CriticalPressure" : 4000000.0,
  "AcentricFactor" : 0.0,
  "pseudoAtoms" : [["P", [0.0, 0.0, 0.0]], ["M", [2.0, 0.0, 0.0]]],
  "Connectivity" : [[0, 1]],
  "Bonds" : [[["P", "M"], "HARMONIC", [40000.0, 2.0]]]
}
)";
  ForceField forceField({{"P", false, 15.0, 0.6, 0.0, 6, false}, {"M", false, 15.0, -0.2, 0.0, 6, false}},
                        {{50.0, 3.0}, {50.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                        false, true);
  forceField.EwaldAlpha = 0.2;
  forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  auto makeReplica = [&](double temperature, double cutOff, std::size_t numberOfMolecules = 0)
  {
    ForceField own = forceField;
    own.cutOffCoulomb = cutOff;
    return makeSystem(own, "ion-pair", json, temperature, numberOfMolecules);
  };
  // ln int r^2 exp(-beta U(r)) dr of one molecule in the box
  auto logConfigurationIntegral = [&](double temperature, double cutOff)
  {
    System box = makeReplica(temperature, cutOff, 1);
    std::span<Atom> atoms = box.spanOfMoleculeAtoms();
    constexpr std::size_t steps = 2000;
    std::vector<double> exponents(steps);
    for (std::size_t i = 0; i != steps; ++i)
    {
      const double r = 1.0 + 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(steps);
      atoms[0].position = double3(10.0, 10.0, 10.0);
      atoms[1].position = double3(10.0 + r, 10.0, 10.0);
      exponents[i] = 2.0 * std::log(r) - box.beta * box.computeTotalEnergies().potentialEnergy();
    }
    const double largest = std::ranges::max(exponents);
    double sum = 0.0;
    for (const double value : exponents) sum += std::exp(value - largest);
    return largest + std::log(sum);
  };
  auto ownWeight = [&](const System& replica)
  {
    std::vector<System> alone{replica};
    alone[0].components[0].idealGasRosenbluthWeight.reset();
    alone[0].components[0].idealGasRosenbluthWeightEstimate.reset();
    Preparation::prepareIdealGasRosenbluthWeights(alone);
    return alone[0].components[0].logIdealGasRosenbluthWeight();
  };

  // one temperature: the weight is all a replica needs
  {
    std::vector<System> systems{makeReplica(300.0, 12.0), makeReplica(300.0, 5.0), makeReplica(300.0, 12.0)};
    Preparation::prepareIdealGasReferences(systems);
    for (const System& system : systems)
    {
      EXPECT_FALSE(system.components[0].logInsertionNormalization.has_value());
      EXPECT_NEAR(system.components[0].logIdealGasRosenbluthWeight(), ownWeight(system), 1e-12);
    }
    EXPECT_GT(std::abs(systems[1].components[0].logIdealGasRosenbluthWeight() -
                       systems[0].components[0].logIdealGasRosenbluthWeight()),
              0.5);
  }

  // several temperatures: the weights, and the configuration integrals on one scale
  const std::vector<std::pair<double, double>> states{{300.0, 12.0}, {400.0, 5.0}, {300.0, 5.0}, {400.0, 12.0}};
  std::vector<System> systems;
  for (const auto& [temperature, cutOff] : states) systems.push_back(makeReplica(temperature, cutOff));
  const std::vector<double> other{350.0};
  const std::vector<std::vector<double>> others = Preparation::prepareIdealGasReferences(systems, {}, other);
  const double zero = logConfigurationIntegral(300.0, 12.0);
  for (std::size_t i = 0; i < states.size(); ++i)
  {
    const Component& component = systems[i].components[0];
    const double expected = logConfigurationIntegral(states[i].first, states[i].second) - zero;
    ASSERT_TRUE(component.logInsertionNormalization.has_value());
    EXPECT_NEAR(component.logInsertionNormalization.value() -
                    systems[0].components[0].logInsertionNormalization.value(),
                expected, 0.03)
        << states[i].first << " K, " << states[i].second;
    EXPECT_NEAR(component.logIdealGasRosenbluthWeight(), ownWeight(systems[i]), 0.03)
        << states[i].first << " K, " << states[i].second;
  }
  EXPECT_NEAR(others[0][0] - systems[0].components[0].logInsertionNormalization.value(),
              logConfigurationIntegral(350.0, 12.0) - zero, 0.03);
}

// Two replicas whose molecules have other charges: the conformations of one are weighed with the energy that the other
// molecule has in them, by its own charges. They were weighed with the charges of the molecule that was grown, and the
// configuration integrals of the two replicas were not on one scale.
TEST(IDEAL_GAS_REFERENCES, replicas_with_charges_of_their_own_are_weighed_by_their_own_charges)
{
  constexpr std::string_view json = R"({
  "CriticalTemperature" : 300.0,
  "CriticalPressure" : 4000000.0,
  "AcentricFactor" : 0.0,
  "pseudoAtoms" : [["P", [0.0, 0.0, 0.0]], ["M", [2.0, 0.0, 0.0]]],
  "Connectivity" : [[0, 1]],
  "Bonds" : [[["P", "M"], "HARMONIC", [40000.0, 2.0]]]
}
)";
  ForceField forceField({{"P", false, 15.0, 0.6, 0.0, 6, false}, {"M", false, 15.0, -0.2, 0.0, 6, false}},
                        {{50.0, 3.0}, {50.0, 3.0}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true,
                        false, true);
  forceField.EwaldAlpha = 0.2;
  forceField.chargeMethod = ForceField::ChargeMethod::Wolf;
  const auto makeReplica = [&](double temperature, double scaling, std::size_t numberOfMolecules = 0)
  {
    System system = makeSystem(forceField, "ion-pair", json, temperature, numberOfMolecules);
    if (scaling != 1.0) system.scaleSoluteHamiltonian(0, scaling);
    return system;
  };
  const auto logConfigurationIntegral = [&](double temperature, double scaling)
  {
    System box = makeReplica(temperature, scaling, 1);
    std::span<Atom> atoms = box.spanOfMoleculeAtoms();
    constexpr std::size_t steps = 2000;
    std::vector<double> exponents(steps);
    for (std::size_t i = 0; i != steps; ++i)
    {
      const double r = 1.0 + 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(steps);
      atoms[0].position = double3(10.0, 10.0, 10.0);
      atoms[1].position = double3(10.0 + r, 10.0, 10.0);
      exponents[i] = 2.0 * std::log(r) - box.beta * box.computeTotalEnergies().potentialEnergy();
    }
    const double largest = std::ranges::max(exponents);
    double sum = 0.0;
    for (const double value : exponents) sum += std::exp(value - largest);
    return largest + std::log(sum);
  };

  const std::vector<std::pair<double, double>> states{{300.0, 1.0}, {400.0, 0.5}, {300.0, 0.5}, {400.0, 1.0}};
  std::vector<System> systems;
  for (const auto& [temperature, scaling] : states) systems.push_back(makeReplica(temperature, scaling));
  Preparation::prepareIdealGasReferences(systems);
  const double zero = logConfigurationIntegral(300.0, 1.0);
  for (std::size_t i = 0; i < states.size(); ++i)
  {
    const Component& component = systems[i].components[0];
    ASSERT_TRUE(component.logInsertionNormalization.has_value());
    EXPECT_NEAR(component.logInsertionNormalization.value() -
                    systems[0].components[0].logInsertionNormalization.value(),
                logConfigurationIntegral(states[i].first, states[i].second) - zero, 0.03)
        << states[i].first << " K, " << states[i].second;
  }
}

// Everything that the energy of the isolated molecule depends on tells two replicas apart, whichever comes first. The
// Fourier part of the Ewald summation was looked at in the first of the two only, and the cut-off of the charges under
// that summation, the shift of a pair and the charges of the molecule were not looked at: the second replica got the
// weight of the first.
TEST(IDEAL_GAS_REFERENCES, replicas_share_a_weight_only_when_their_isolated_molecules_are_the_same)
{
  constexpr std::string_view json = R"({
  "CriticalTemperature" : 300.0,
  "CriticalPressure" : 4000000.0,
  "AcentricFactor" : 0.0,
  "Intra14VanDerWaalsScalingValue" : 1.0,
  "Intra14ChargeChargeScalingValue" : 1.0,
  "pseudoAtoms" : [["P", [0.0, 0.0, 0.0]], ["N", [0.0, 0.0, 0.0]], ["N", [0.0, 0.0, 0.0]], ["M", [0.0, 0.0, 0.0]]],
  "Connectivity" : [[0, 1], [1, 2], [2, 3]],
  "Bonds" : [[["P", "N"], "FIXED", [1.54]], [["N", "N"], "FIXED", [1.54]], [["N", "M"], "FIXED", [1.54]]],
  "Bends" : [[["P", "N", "N"], "HARMONIC", [62500.0, 114]], [["N", "N", "M"], "HARMONIC", [62500.0, 114]]],
  "Torsions" : [[["P", "N", "N", "M"], "TRAPPE", [0.0, 355.03, -68.19, 791.32]]]
}
)";
  const auto makeReplica = [&](auto&& change, double charge = 0.3, bool shifted = true)
  {
    ForceField forceField({{"P", false, 15.0, charge, 0.0, 6, false},
                           {"N", false, 14.0, 0.0, 0.0, 6, false},
                           {"M", false, 15.0, -charge, 0.0, 6, false}},
                          {{100.0, 3.4}, {60.0, 3.4}, {100.0, 3.4}}, ForceField::MixingRule::Lorentz_Berthelot, 12.0,
                          5.0, 12.0, shifted, false, true);
    change(forceField);
    return makeSystem(forceField, "zwitterion", json, 400.0);
  };
  const auto nothing = [](ForceField&) {};
  const System reference = makeReplica(nothing);
  const std::vector<std::pair<std::string, System>> others{
      {"no Fourier part", makeReplica([](ForceField& field) { field.omitEwaldFourier = true; })},
      {"cut-off of the charges", makeReplica([](ForceField& field) { field.cutOffCoulomb = 3.3; })},
      {"no shift", makeReplica(nothing, 0.3, false)},
      {"charges", makeReplica(nothing, 0.25)}};
  // (few grows: the same grows give the same weight, whatever its error is)
  const Preparation::IdealGasSettings few{
      .growsPerChunk = 500, .minimumNumberOfGrows = 2000, .maximumNumberOfGrows = 2000};
  const auto weightAlone = [&](const System& replica)
  {
    std::vector<System> alone{replica};
    Preparation::prepareIdealGasRosenbluthWeights(alone, few);
    return alone[0].components[0].logIdealGasRosenbluthWeight();
  };
  const double weightOfReference = weightAlone(reference);
  for (const auto& [what, other] : others)
  {
    const double weightOfOther = weightAlone(other);
    EXPECT_GT(std::abs(weightOfOther - weightOfReference), 1e-3) << what;
    for (const bool otherFirst : {false, true})
    {
      std::vector<System> systems{otherFirst ? other : reference, otherFirst ? reference : other};
      Preparation::prepareIdealGasReferences(systems, {}, {}, few);
      EXPECT_NEAR(systems[otherFirst ? 1 : 0].components[0].logIdealGasRosenbluthWeight(), weightOfReference, 1e-12)
          << what << ", other first: " << otherFirst;
      EXPECT_NEAR(systems[otherFirst ? 0 : 1].components[0].logIdealGasRosenbluthWeight(), weightOfOther, 1e-12)
          << what << ", other first: " << otherFirst;
    }
  }
}

// The replicas of solute tempering are at one temperature, each with a Hamiltonian of its own. The list of weights
// that is given for a ladder, one value per replica, was only taken by the replicas that are compared across
// temperatures: here it was not looked at (neither its length nor its values), and every replica ran with a weight
// that was computed instead.
TEST(IDEAL_GAS_REFERENCES, weights_of_a_ladder_of_scaled_hamiltonians_are_given_per_replica)
{
  const ForceField forceField = makeForceField();
  const std::vector<double> temperatures{300.0, 300.0};
  auto makeLadder = [&]()
  {
    std::vector<System> systems;
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    return systems;
  };
  {
    std::vector<System> systems = makeLadder();
    for (System& system : systems) system.components[0].idealGasRosenbluthWeightLadder = {0.11, 0.22};
    Preparation::prepareReplicas(systems, {.ladderTemperatures = temperatures, .acrossTemperatures = false});
    ASSERT_TRUE(systems[0].components[0].idealGasRosenbluthWeight.has_value());
    ASSERT_TRUE(systems[1].components[0].idealGasRosenbluthWeight.has_value());
    EXPECT_EQ(systems[0].components[0].idealGasRosenbluthWeight.value(), 0.11);
    EXPECT_EQ(systems[1].components[0].idealGasRosenbluthWeight.value(), 0.22);
    // (given, not computed)
    EXPECT_FALSE(systems[0].components[0].idealGasRosenbluthWeightEstimate.has_value());
    EXPECT_FALSE(systems[1].components[0].idealGasRosenbluthWeightEstimate.has_value());
  }
  {
    // a list of another length than the ladder, and a value that is no weight
    std::vector<System> systems = makeLadder();
    for (System& system : systems) system.components[0].idealGasRosenbluthWeightLadder = {0.11, 0.22, 0.33};
    EXPECT_THROW(
        Preparation::prepareReplicas(systems, {.ladderTemperatures = temperatures, .acrossTemperatures = false}),
        std::runtime_error);
    for (System& system : systems) system.components[0].idealGasRosenbluthWeightLadder = {0.11, 0.0};
    EXPECT_THROW(
        Preparation::prepareReplicas(systems, {.ladderTemperatures = temperatures, .acrossTemperatures = false}),
        std::runtime_error);
  }
}

// The ideal-gas energy of a replica was looked up in the list by its temperature: the replicas of solute tempering
// are all at one temperature, and all took the first entry. And one number for the molecule whose own Hamiltonian
// is scaled differently on the replicas, which is the energy of one of them, was passed because the temperatures
// are the same.
TEST(IDEAL_GAS_REFERENCES, energies_of_a_ladder_of_one_temperature_are_given_per_replica)
{
  const ForceField forceField = makeForceField();
  const std::vector<double> temperatures{300.0, 300.0, 300.0};
  auto makeLadder = [&]()
  {
    std::vector<System> systems;
    for (std::size_t i = 0; i < 3; ++i)
    {
      systems.push_back(makeSystem(forceField, "butane", molecule_fixtures::kButaneJson, 300.0));
    }
    return systems;
  };
  {
    std::vector<System> systems = makeLadder();
    for (System& system : systems) system.components[0].idealGasEnergyLadder = {1.0, 2.0, 3.0};
    Preparation::prepareIdealGasEnergies(systems, temperatures);
    for (std::size_t i = 0; i < 3; ++i)
    {
      ASSERT_TRUE(systems[i].components[0].idealGasEnergy.has_value());
      EXPECT_EQ(systems[i].components[0].idealGasEnergy.value(), static_cast<double>(i + 1));
    }
  }
  {
    // a ladder of temperatures that is run at several pressures has several replicas per entry: by the temperature
    std::vector<System> systems = makeLadder();
    systems[2].temperature = 400.0;
    const std::vector<double> two{300.0, 400.0};
    for (System& system : systems) system.components[0].idealGasEnergyLadder = {1.0, 2.0};
    Preparation::prepareIdealGasEnergies(systems, two);
    EXPECT_EQ(systems[0].components[0].idealGasEnergy.value(), 1.0);
    EXPECT_EQ(systems[1].components[0].idealGasEnergy.value(), 1.0);
    EXPECT_EQ(systems[2].components[0].idealGasEnergy.value(), 2.0);
  }
  {
    // one number: fine for replicas of one temperature and one Hamiltonian, refused where that of the molecule
    // itself is scaled differently on them
    std::vector<System> systems = makeLadder();
    for (System& system : systems) system.components[0].idealGasEnergy = 1.0;
    EXPECT_NO_THROW(Preparation::prepareIdealGasEnergies(systems, temperatures));
    for (std::size_t i = 0; i < 3; ++i)
    {
      systems[i].soluteTemperingComponent = 0uz;
      systems[i].soluteTemperingLambda = 1.0 - 0.25 * static_cast<double>(i);
    }
    EXPECT_THROW(Preparation::prepareIdealGasEnergies(systems, temperatures), std::runtime_error);
    // (a list has an entry for each)
    for (System& system : systems)
    {
      system.components[0].idealGasEnergy.reset();
      system.components[0].idealGasEnergyLadder = {1.0, 2.0, 3.0};
    }
    EXPECT_NO_THROW(Preparation::prepareIdealGasEnergies(systems, temperatures));
  }
}

namespace
{

constexpr std::string_view kButaneWithItsEndsInteractingJson =
    R"({
  "CriticalTemperature" : 425.125,
  "CriticalPressure" : 3796000.0,
  "AcentricFactor" : 0.201,
  "pseudoAtoms" :
    [
      ["CH3", [0.0, 0.0, 0.0]],
      ["CH2", [0.0, 0.0, 0.0]],
      ["CH2", [0.0, 0.0, 0.0]],
      ["CH3", [0.0, 0.0, 0.0]]
    ],
  "Connectivity" : [
    [0, 1],
    [1, 2],
    [2, 3]
  ],
  "Bonds" : [
    [["CH3", "CH2"], "FIXED", [1.54]],
    [["CH2", "CH2"], "FIXED", [1.54]]
  ],
  "Bends" : [
    [["CH3", "CH2", "CH2"], "HARMONIC", [62500.0, 114]]
  ],
  "Torsions" : [
    [["CH3", "CH2", "CH2", "CH3"], "TRAPPE", [0.0, 355.03, -68.19, 791.32]]
  ],
  "Intra14VanDerWaalsScalingValue" : 1.0
}
)";

// the pairs with the Feynman-Hibbs correction of a light particle (a reduced mass of one): at 100 K the two ends
// of the butane above, in the trans conformation, repel each other by some 35 K more than at 300 K
ForceField makeFeynmanHibbsForceField()
{
  return ForceField({{"CH3", false, 15.0, 0.0, 0.0, 6, false}, {"CH2", false, 14.0, 0.0, 0.0, 6, false}},
                    {VDWParameters(VDWParameters::Type::FeynmannHibbs, {108.0, 3.76, 1.0}),
                     VDWParameters(VDWParameters::Type::FeynmannHibbs, {56.0, 3.96, 1.0})},
                    ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, true, false);
}

// ln of int sin(theta1) sin(theta2) exp(-beta U) dtheta1 dtheta2 dphi of the butane of 'system', with U the
// intramolecular energy as the system has it (its force field at its temperature), by the midpoint rule
double logConfigurationIntegralOfButane(const System& system)
{
  const Component& component = system.components[0];
  std::vector<Atom> atoms(component.atoms.begin(), component.atoms.end());
  constexpr double bond = 1.54;
  const double theta0 = 114.0 * std::numbers::pi / 180.0;
  constexpr std::size_t bendSteps = 60;
  constexpr std::size_t torsionSteps = 240;
  constexpr double halfRange = 0.45;
  const double bendWidth = 2.0 * halfRange / static_cast<double>(bendSteps);
  const double torsionWidth = 2.0 * std::numbers::pi / static_cast<double>(torsionSteps);
  atoms[1].position = double3(0.0, 0.0, 0.0);
  atoms[2].position = double3(bond, 0.0, 0.0);
  double sum = 0.0;
  for (std::size_t i = 0; i < bendSteps; ++i)
  {
    const double theta1 = theta0 - halfRange + (static_cast<double>(i) + 0.5) * bendWidth;
    atoms[0].position = bond * double3(std::cos(theta1), std::sin(theta1), 0.0);
    for (std::size_t j = 0; j < bendSteps; ++j)
    {
      const double theta2 = theta0 - halfRange + (static_cast<double>(j) + 0.5) * bendWidth;
      for (std::size_t k = 0; k < torsionSteps; ++k)
      {
        const double phi = (static_cast<double>(k) + 0.5) * torsionWidth;
        atoms[3].position = atoms[2].position + bond * double3(-std::cos(theta2), std::sin(theta2) * std::cos(phi),
                                                               std::sin(theta2) * std::sin(phi));
        const double energy = component.intraMolecularPotentials
                                  .computeInternalEnergies(system.forceField, system.simulationBox, atoms)
                                  .potentialEnergy();
        sum += std::sin(theta1) * std::sin(theta2) * std::exp(-system.beta * energy);
      }
    }
  }
  return std::log(sum * bendWidth * bendWidth * torsionWidth);
}

}  // namespace

// The pairs of a Feynman-Hibbs force field are those of the temperature: the references of a ladder are grown and
// weighed with the pairs of each of its temperatures. The force field was left at the temperature of the system
// the references were asked of, and the weight at 100 K was that of the pairs of 300 K.
TEST(IDEAL_GAS_REFERENCES, feynman_hibbs_pairs_are_weighed_at_each_temperature_of_a_ladder)
{
  const ForceField forceField = makeFeynmanHibbsForceField();
  const System warm = makeSystem(forceField, "butane-fh", kButaneWithItsEndsInteractingJson, 300.0);
  const System cold = makeSystem(forceField, "butane-fh", kButaneWithItsEndsInteractingJson, 100.0);
  ASSERT_EQ(warm.forceField.temperature, 300.0);
  ASSERT_EQ(cold.forceField.temperature, 100.0);

  const std::vector<double> ladder{300.0, 100.0};
  const std::vector<Preparation::IdealGasReference> swept = Preparation::idealGasReferences(warm, 0, ladder);
  const std::vector<double> one{100.0};
  const std::vector<Preparation::IdealGasReference> direct = Preparation::idealGasReferences(cold, 0, one);
  ASSERT_EQ(swept.size(), 2uz);
  ASSERT_EQ(direct.size(), 1uz);
  EXPECT_NEAR(swept[1].logRosenbluthWeight, direct[0].logRosenbluthWeight, 0.03);
  // the system the references were asked of is left as it was
  EXPECT_EQ(warm.forceField.temperature, 300.0);
}

// The ratio of the configuration integrals of two temperatures, each with the pairs of its own temperature: the
// perturbation from one to the other is between two Hamiltonians. It was that of one Hamiltonian at two
// temperatures.
TEST(IDEAL_GAS_REFERENCES, feynman_hibbs_pairs_have_the_ratio_of_the_integrals_of_their_own_temperatures)
{
  const ForceField forceField = makeFeynmanHibbsForceField();
  const System warm = makeSystem(forceField, "butane-fh", kButaneWithItsEndsInteractingJson, 300.0);
  const System cold = makeSystem(forceField, "butane-fh", kButaneWithItsEndsInteractingJson, 100.0);

  const std::vector<double> ladder{100.0, 300.0};
  const std::vector<Preparation::IdealGasReference> references = Preparation::idealGasReferences(warm, 0, ladder);
  const double exact = logConfigurationIntegralOfButane(warm) - logConfigurationIntegralOfButane(cold);
  EXPECT_NEAR(references[1].logPartitionFunction - references[0].logPartitionFunction, exact, 0.03);

  // (the correction is not small here: the ratio of the same molecule with pairs that do not depend on the
  // temperature is apart from it by more than the tolerance)
  const ForceField plain = makeForceField();
  const System plainWarm = makeSystem(plain, "butane-lj", kButaneWithItsEndsInteractingJson, 300.0);
  const System plainCold = makeSystem(plain, "butane-lj", kButaneWithItsEndsInteractingJson, 100.0);
  const double plainExact = logConfigurationIntegralOfButane(plainWarm) - logConfigurationIntegralOfButane(plainCold);
  EXPECT_GT(std::abs(exact - plainExact), 0.1);
}

// The same where the Feynman-Hibbs pair is in the table of the 1-4 pairs alone, the other pairs being plain: the
// force field was asked for such pairs in its first table only, and the ratio was that of one Hamiltonian again.
TEST(IDEAL_GAS_REFERENCES, feynman_hibbs_pairs_of_the_1_4_table_alone_are_weighed_at_their_own_temperatures)
{
  ForceField forceField = makeForceField();
  forceField.setPair14SelfInteraction(0, VDWParameters(VDWParameters::Type::FeynmannHibbs, {108.0, 3.76, 1.0}));
  ASSERT_TRUE(forceField.hasPair14Parameters());
  ASSERT_TRUE(std::ranges::none_of(forceField.data, [](const VDWParameters& parameters)
                                   { return parameters.type == VDWParameters::Type::FeynmannHibbs; }));
  const System warm = makeSystem(forceField, "butane-fh14", kButaneWithItsEndsInteractingJson, 300.0);
  const System cold = makeSystem(forceField, "butane-fh14", kButaneWithItsEndsInteractingJson, 100.0);

  const std::vector<double> ladder{100.0, 300.0};
  const std::vector<Preparation::IdealGasReference> references = Preparation::idealGasReferences(warm, 0, ladder);
  const double exact = logConfigurationIntegralOfButane(warm) - logConfigurationIntegralOfButane(cold);
  EXPECT_NEAR(references[1].logPartitionFunction - references[0].logPartitionFunction, exact, 0.03);

  // (the pair is the one the ends of the butane meet in, and the correction is that of the test above)
  const ForceField plain = makeForceField();
  const System plainWarm = makeSystem(plain, "butane-lj", kButaneWithItsEndsInteractingJson, 300.0);
  const System plainCold = makeSystem(plain, "butane-lj", kButaneWithItsEndsInteractingJson, 100.0);
  const double plainExact = logConfigurationIntegralOfButane(plainWarm) - logConfigurationIntegralOfButane(plainCold);
  EXPECT_GT(std::abs(exact - plainExact), 0.1);
}
