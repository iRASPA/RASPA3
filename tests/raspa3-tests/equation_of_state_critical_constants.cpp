#include <gtest/gtest.h>

import std;

import atom;
import component;
import equation_of_states;
import forcefield;
import isotherm_bet;
import mc_moves_move_types;
import mc_moves_probabilities;
import parallel_tmmc;
import simulationbox;
import system;
import units;
import double3;
import interactions_external_field;

// A cubic equation of state is built from a component's critical temperature and pressure. They are optional
// in a molecule file and nought when left out, and a component without them has no equation of state of its
// own: it is an ideal gas, with a fugacity coefficient of one unless the input gives it another. Dividing by
// the noughts instead made the coefficient, the compressibility and everything computed with them not a
// number, in an ordinary Monte Carlo run and in the drivers that recompute the coefficient at every state
// point alike.

namespace
{

constexpr double methaneCriticalTemperature = 190.564;
constexpr double methaneCriticalPressure = 4599200.0;
constexpr double methaneAcentricFactor = 0.01142;

// One swappable particle in an empty box, with the critical constants given, and with a fugacity coefficient
// of its own or none.
System makeSystem(double criticalTemperature, double criticalPressure, std::optional<double> fugacityCoefficient)
{
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 1, false}}, {{150.0, 3.7}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Swap, 1.0);
  const Component particle(forceField, "particle", criticalTemperature, criticalPressure, methaneAcentricFactor,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities,
                           fugacityCoefficient);
  return System(forceField, SimulationBox(30.0, 30.0, 30.0), false, 300.0, 1e5, 1.0, {}, {particle}, {}, {0}, 5);
}

// A number, and one a fugacity coefficient or a compressibility of a gas can be. A comparison is what tells
// a value that is not a number here: the build is one that may assume there are none.
bool sensible(double value) { return value > 0.1 && value < 10.0; }

}  // namespace

TEST(EQUATION_OF_STATE, a_component_without_critical_constants_is_an_ideal_gas)
{
  const std::vector<EquationOfState::FluidInput> alone = {{0.0, 0.0, 0.0, 1.0, true}};
  for (double pressure : {1.0, 1.0e5, 1.0e7})
  {
    const std::vector<EquationOfState::FluidResult> result = EquationOfState::computeFluidProperties(
        300.0, pressure, alone, EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals);
    ASSERT_EQ(result.size(), 1uz);
    ASSERT_TRUE(result.front().fugacityCoefficient.has_value());
    EXPECT_DOUBLE_EQ(result.front().fugacityCoefficient.value(), 1.0) << "at " << pressure << " Pa";
    EXPECT_DOUBLE_EQ(result.front().compressibility, 1.0) << "at " << pressure << " Pa";
  }

  // One constant without the other is no equation of state either.
  for (const auto& [criticalTemperature, criticalPressure] :
       std::vector<std::pair<double, double>>{{methaneCriticalTemperature, 0.0}, {0.0, methaneCriticalPressure}})
  {
    const std::vector<EquationOfState::FluidInput> half = {{criticalTemperature, criticalPressure, 0.0, 1.0, true}};
    const std::vector<EquationOfState::FluidResult> result = EquationOfState::computeFluidProperties(
        300.0, 1.0e5, half, EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals);
    ASSERT_TRUE(result.front().fugacityCoefficient.has_value());
    EXPECT_DOUBLE_EQ(result.front().fugacityCoefficient.value(), 1.0);
  }
}

// In a mixture it takes no part in the attraction and has no volume of its own, and leaves the component
// that has an equation of state with a coefficient that is a number.
TEST(EQUATION_OF_STATE, an_ideal_component_does_not_spoil_the_mixture_it_is_in)
{
  const std::vector<EquationOfState::FluidInput> mixture = {
      {methaneCriticalTemperature, methaneCriticalPressure, methaneAcentricFactor, 0.5, true},
      {0.0, 0.0, 0.0, 0.5, true}};
  const std::vector<EquationOfState::FluidResult> result = EquationOfState::computeFluidProperties(
      300.0, 1.0e6, mixture, EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals);
  ASSERT_EQ(result.size(), 2uz);
  for (const EquationOfState::FluidResult& component : result)
  {
    ASSERT_TRUE(component.fugacityCoefficient.has_value());
    EXPECT_TRUE(sensible(component.fugacityCoefficient.value())) << component.fugacityCoefficient.value();
    EXPECT_TRUE(sensible(component.compressibility)) << component.compressibility;
  }

  // And methane by itself is what it was: a little under one at room temperature and a bar.
  const std::vector<EquationOfState::FluidInput> methane = {
      {methaneCriticalTemperature, methaneCriticalPressure, methaneAcentricFactor, 1.0, true}};
  const std::vector<EquationOfState::FluidResult> pure = EquationOfState::computeFluidProperties(
      300.0, 1.0e5, methane, EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals);
  EXPECT_NEAR(pure.front().fugacityCoefficient.value(), 0.998, 0.001);
}

// A system is given its fugacity coefficients as it is built. Without critical constants the coefficient is
// one, or what the input gave; with them it is Peng-Robinson's, or what the input gave.
TEST(EQUATION_OF_STATE, a_system_without_critical_constants_has_a_coefficient_that_is_a_number)
{
  const System ideal = makeSystem(0.0, 0.0, std::nullopt);
  ASSERT_TRUE(ideal.components.front().swappable);
  ASSERT_TRUE(ideal.components.front().fugacityCoefficient.has_value());
  EXPECT_DOUBLE_EQ(ideal.components.front().fugacityCoefficient.value(), 1.0);
  EXPECT_DOUBLE_EQ(ideal.components.front().compressibility, 1.0);
  EXPECT_GT(ideal.components.front().bulkFluidDensity, 0.0);

  const System given = makeSystem(0.0, 0.0, 0.9);
  EXPECT_DOUBLE_EQ(given.components.front().fugacityCoefficient.value(), 0.9);
  EXPECT_DOUBLE_EQ(given.components.front().compressibility, 1.0);

  const System real = makeSystem(methaneCriticalTemperature, methaneCriticalPressure, std::nullopt);
  EXPECT_NEAR(real.components.front().fugacityCoefficient.value(), 0.998, 0.001);
}

// The drivers that run one system at many state points take the coefficient from Peng-Robinson at each of
// them. One that was given, in the input or to the constructor of the component, is kept at all of them, as
// the parallel-tempering driver keeps it; a component without critical constants and without a given one is
// an ideal gas on its own, with a coefficient of one at every state point, where it used to be thrown away
// and replaced by something that was not a number.
TEST(EQUATION_OF_STATE, a_driver_keeps_the_coefficient_of_a_component_it_cannot_recompute)
{
  for (std::optional<double> givenCoefficient : {std::optional<double>{}, std::optional<double>{0.9}})
  {
    const double expected = givenCoefficient.value_or(1.0);

    System pinned = makeSystem(0.0, 0.0, givenCoefficient);
    for (double pressure : {1.0e3, 1.0e6})
    {
      pinSystemPengRobinsonPressure(pinned, pressure);
      ASSERT_TRUE(pinned.components.front().fugacityCoefficient.has_value());
      EXPECT_DOUBLE_EQ(pinned.components.front().fugacityCoefficient.value(), expected);
    }

    System walkerTemplate = makeSystem(0.0, 0.0, givenCoefficient);
    walkerTemplate.tmmc.minMacrostate = 0;
    walkerTemplate.tmmc.maxMacrostate = 20;
    ParallelTMMCParameters parameters;
    parameters.numberOfWindows = 2;
    parameters.randomSeed = 7;
    const ParallelTMMC simulation(std::move(walkerTemplate), {250.0, 350.0}, parameters);
    ASSERT_EQ(simulation.systems.size(), 4uz);
    for (const System& walker : simulation.systems)
    {
      ASSERT_TRUE(walker.components.front().fugacityCoefficient.has_value());
      EXPECT_DOUBLE_EQ(walker.components.front().fugacityCoefficient.value(), expected);
    }
  }

  // With critical constants a given coefficient is kept all the same (the constructor used to leave it
  // unmarked, and the first state point of a driver replaced it)
  System given = makeSystem(methaneCriticalTemperature, methaneCriticalPressure, 0.9);
  EXPECT_TRUE(given.components.front().fugacityCoefficientGiven);
  for (double pressure : {1.0e3, 1.0e6})
  {
    pinSystemPengRobinsonPressure(given, pressure);
    EXPECT_DOUBLE_EQ(given.components.front().fugacityCoefficient.value(), 0.9);
  }

  // Without a given one it is computed at each state point: a megapascal gives another than a kilopascal does.
  System real = makeSystem(methaneCriticalTemperature, methaneCriticalPressure, std::nullopt);
  EXPECT_FALSE(real.components.front().fugacityCoefficientGiven);
  pinSystemPengRobinsonPressure(real, 1.0e3);
  const double dilute = real.components.front().fugacityCoefficient.value();
  pinSystemPengRobinsonPressure(real, 1.0e6);
  const double dense = real.components.front().fugacityCoefficient.value();
  EXPECT_NEAR(dilute, 1.0, 1.0e-4);
  EXPECT_LT(dense, 0.99);
  EXPECT_GT(dense, 0.95);
}

// In the three-root regime the mixture is one bulk phase: every component takes the same root, the one with the
// lower molar Gibbs energy of the mixture. Methane with n-butane at 260 K and 5 bar: methane alone would prefer
// the vapor root and butane the liquid root, and the mixture's choice depends on the composition.
TEST(EQUATION_OF_STATE, a_mixture_takes_one_compressibility_root_for_all_its_components)
{
  constexpr double butaneCriticalTemperature = 425.125;
  constexpr double butaneCriticalPressure = 3796000.0;
  constexpr double butaneAcentricFactor = 0.2002;
  constexpr double temperature = 260.0;
  constexpr double pressure = 5.0e5;

  auto mixture = [&](double methaneFraction)
  {
    const std::vector<EquationOfState::FluidInput> inputs = {
        {methaneCriticalTemperature, methaneCriticalPressure, methaneAcentricFactor, methaneFraction, true},
        {butaneCriticalTemperature, butaneCriticalPressure, butaneAcentricFactor, 1.0 - methaneFraction, true}};
    return EquationOfState::computeFluidProperties(temperature, pressure, inputs, EquationOfState::Type::PengRobinson,
                                                   EquationOfState::MixingRules::VanDerWaals);
  };

  // butane-rich: the liquid root for both
  {
    const std::vector<EquationOfState::FluidResult> results = mixture(0.1);
    ASSERT_EQ(results.size(), 2uz);
    EXPECT_DOUBLE_EQ(results[0].compressibility, results[1].compressibility);
    EXPECT_EQ(results[0].fluidState, results[1].fluidState);
    EXPECT_EQ(results[0].fluidState, EquationOfState::FluidState::Liquid);
    EXPECT_LT(results[0].compressibility, 0.1);
  }
  // half methane: the vapor root for both
  {
    const std::vector<EquationOfState::FluidResult> results = mixture(0.5);
    ASSERT_EQ(results.size(), 2uz);
    EXPECT_DOUBLE_EQ(results[0].compressibility, results[1].compressibility);
    EXPECT_EQ(results[0].fluidState, results[1].fluidState);
    EXPECT_EQ(results[0].fluidState, EquationOfState::FluidState::Vapor);
    EXPECT_GT(results[0].compressibility, 0.5);
  }
}

// A fluid with one root is classified from the critical point of the whole fluid. Methane at 300 K and 1 bar is above
// its critical temperature and below its critical pressure: a gas, which was left unknown. A fluid without critical
// constants is an ideal gas, which was taken for a supercritical fluid (T > 0 and P > 0).
// The two ions of a pair swap are one species of the fluid, the salt, and both carry its mole fraction. The mixture
// counted it for either ion: a salt by itself had twice its co-volume and four times its attraction, and a gas with a
// salt next to it was a vapor at pressures where it is a liquid. The salt is counted once, with the constants of the
// driver of its moves, and its partner has the same coefficient. The driver is the ion with the lower index, also of a
// pair whose moves are named on both ions, which was still counted twice.
TEST(EQUATION_OF_STATE, the_two_ions_of_a_pair_swap_are_one_species_of_the_fluid)
{
  struct Species
  {
    double criticalTemperature, criticalPressure, acentricFactor, fraction;
    std::optional<std::size_t> pair{};
    bool driver{false};
  };
  const ForceField forceField({{"X", false, 16.0, 0.0, 0.0, 1, false}}, {{150.0, 3.7}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  const auto fluidOf = [&](double temperature, double pressure, const std::vector<Species>& species)
  {
    std::vector<Component> components;
    for (std::size_t i = 0; i < species.size(); ++i)
    {
      MCMoveProbabilities probabilities;
      if (species[i].driver)
        probabilities.setProbability(Move::Types::PairSwap, 1.0);
      else if (!species[i].pair)
        probabilities.setProbability(Move::Types::Swap, 1.0);
      Component component(forceField, std::format("species{}", i), species[i].criticalTemperature,
                          species[i].criticalPressure, species[i].acentricFactor,
                          {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, static_cast<std::uint8_t>(i), 0, false, false)}, {}, {},
                          5, 21, probabilities, std::nullopt);
      component.swappable = true;
      component.molFraction = species[i].fraction;
      component.pairComponentId = species[i].pair;
      components.push_back(component);
    }
    EquationOfState equationOfState;
    equationOfState.computeComponentFluidProperties(EquationOfState::Type::PengRobinson,
                                                    EquationOfState::MixingRules::VanDerWaals, temperature, pressure,
                                                    SimulationBox(30.0, 30.0, 30.0), 1.0, components);
    return components;
  };

  const double tc = methaneCriticalTemperature, pc = methaneCriticalPressure, omega = methaneAcentricFactor;
  const std::vector<Component> alone = fluidOf(300.0, 5.0e6, {{tc, pc, omega, 1.0}});
  ASSERT_NEAR(alone[0].compressibility, 0.90183, 1.0e-4);
  ASSERT_NEAR(alone[0].fugacityCoefficient.value(), 0.90137, 1.0e-4);
  for (const bool namedOnBoth : {false, true})
  {
    SCOPED_TRACE(namedOnBoth);
    const std::vector<Component> salt =
        fluidOf(300.0, 5.0e6, {{tc, pc, omega, 1.0, 1uz, true}, {tc, pc, omega, 1.0, 0uz, namedOnBoth}});
    for (const Component& ion : salt)
    {
      EXPECT_NEAR(ion.compressibility, alone[0].compressibility, 1.0e-10);
      EXPECT_NEAR(ion.fugacityCoefficient.value(), alone[0].fugacityCoefficient.value(), 1.0e-10);
    }
    // the constants of the partner play no part, given or not
    for (const auto& [temperature, pressure] : {std::pair{500.0, 1.0e6}, std::pair{0.0, 0.0}})
    {
      const std::vector<Component> other =
          fluidOf(300.0, 5.0e6,
                  {{tc, pc, omega, 1.0, 1uz, true}, {temperature, pressure, omega, 1.0, 0uz, namedOnBoth}});
      for (const Component& ion : other)
        EXPECT_NEAR(ion.fugacityCoefficient.value(), alone[0].fugacityCoefficient.value(), 1.0e-10);
    }
  }

  // Carbon dioxide with a tenth of a salt without critical constants, at 240 K: a liquid at both pressures.
  for (const auto& [pressure, coefficient] : {std::pair{2.4e6, 0.4764}, std::pair{2.8e6, 0.4114}})
  {
    const std::vector<Component> mixture =
        fluidOf(240.0, pressure, {{0.0, 0.0, 0.0, 0.1, 1uz, true}, {0.0, 0.0, 0.0, 0.1, 0uz, false},
                                  {304.1282, 7377300.0, 0.22394, 0.9}});
    EXPECT_NEAR(mixture[2].fugacityCoefficient.value(), coefficient, 2.0e-4) << pressure;
    EXPECT_EQ(mixture[0].fugacityCoefficient.value(), mixture[1].fugacityCoefficient.value());
  }
}

TEST(EQUATION_OF_STATE, a_single_root_fluid_is_classified_as_a_whole)
{
  auto state = [](double criticalTemperature, double criticalPressure, double temperature, double pressure)
  {
    const std::vector<EquationOfState::FluidInput> inputs = {
        {criticalTemperature, criticalPressure, methaneAcentricFactor, 1.0, true}};
    return EquationOfState::computeFluidProperties(temperature, pressure, inputs, EquationOfState::Type::PengRobinson,
                                                   EquationOfState::MixingRules::VanDerWaals)
        .front()
        .fluidState;
  };
  EXPECT_EQ(state(methaneCriticalTemperature, methaneCriticalPressure, 300.0, 1.0e5), EquationOfState::FluidState::Gas);
  EXPECT_EQ(state(methaneCriticalTemperature, methaneCriticalPressure, 300.0, 1.0e7),
            EquationOfState::FluidState::SuperCriticalFluid);
  EXPECT_EQ(state(0.0, 0.0, 300.0, 1.0e5), EquationOfState::FluidState::Gas);
}


// In reduced units the temperature, the pressure and the volume are reduced already, and the molecules of the bulk
// fluid in the excess volume are y P* V* / (Z T*). The gas constant, the Avogadro constant and the cubic Angstrom of
// the SI expression were in it all the same: 1.4e7 times too few molecules, so that the excess loading was the
// absolute loading, and a density 8314 times too small.
TEST(EQUATION_OF_STATE, the_excess_molecules_in_reduced_units_are_those_of_the_reduced_ideal_gas)
{
  struct Reduced
  {
    Reduced() { Units::setUnits(Units::System::ReducedUnits); }
    ~Reduced() { Units::setUnits(Units::System::RASPA); }
  } reduced;

  const double temperature = 2.0, pressure = 0.1, edge = 30.0;
  const ForceField forceField({{"X", false, 1.0, 0.0, 0.0, 1, false}}, {{1.0, 1.0}},
                              ForceField::MixingRule::Lorentz_Berthelot, 3.0, 3.0, 3.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  probabilities.setProbability(Move::Types::Swap, 1.0);
  // no critical constants: an ideal gas, a compressibility of one
  const Component particle(forceField, "particle", 0.0, 0.0, 0.0,
                           {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21, probabilities);
  const System system(forceField, SimulationBox(edge, edge, edge), false, temperature, pressure, 1.0, {}, {particle},
                      {}, {0}, 5);

  const Component& component = system.components.front();
  const double numberDensity = pressure / temperature;
  EXPECT_NEAR(component.amountOfExcessMolecules, numberDensity * edge * edge * edge, 1.0e-9 * numberDensity * 27000.0);
  EXPECT_NEAR(component.bulkFluidDensity, numberDensity * component.totalMass,
              1.0e-9 * numberDensity * component.totalMass);
}

// The rectangular channel along a cell vector that is not along its Cartesian axis (b of a hexagonal cell): the
// cross-section is the rectangle perpendicular to the channel, of the given half-width and half-height, at every
// point along it. Measured along the fixed Cartesian axes, it was a parallelogram sheared with the cell.
TEST(EQUATION_OF_STATE, a_rectangular_channel_along_a_skewed_cell_vector_has_a_rectangular_cross_section)
{
  const double3 begin(0.0, 0.0, 0.0);
  const double3 end(-5.0, 5.0 * std::sqrt(3.0), 0.0);
  const double3 along = (end - begin) * (1.0 / (end - begin).length());
  // (z, x) for a channel along y: the width across the channel in the plane of a and b, the height along z
  const double3 width(0.5 * std::sqrt(3.0), 0.5, 0.0);
  const double3 height(0.0, 0.0, 1.0);
  ASSERT_NEAR(double3::dot(width, along), 0.0, 1.0e-12);
  for (const double fraction : {0.1, 0.5, 0.9})
  {
    const double3 onAxis = begin + (end - begin) * fraction;
    for (const double sign : {-1.0, 1.0})
    {
      EXPECT_TRUE(Interactions::insideRectangularChannel(onAxis + width * (sign * 1.95), begin, end, 2, 0, 2.0, 1.0));
      EXPECT_FALSE(Interactions::insideRectangularChannel(onAxis + width * (sign * 2.05), begin, end, 2, 0, 2.0, 1.0));
      EXPECT_TRUE(Interactions::insideRectangularChannel(onAxis + height * (sign * 0.95), begin, end, 2, 0, 2.0, 1.0));
      EXPECT_FALSE(Interactions::insideRectangularChannel(onAxis + height * (sign * 1.05), begin, end, 2, 0, 2.0, 1.0));
      // the corners of the rectangle
      EXPECT_TRUE(Interactions::insideRectangularChannel(onAxis + width * (sign * 1.95) + height * 0.95, begin, end, 2,
                                                         0, 2.0, 1.0));
    }
  }
}
