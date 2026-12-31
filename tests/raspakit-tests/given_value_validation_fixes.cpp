#include <gtest/gtest.h>

import std;

import atom;
import component;
import equation_of_states;
import forcefield;
import mc_moves_move_types;
import mc_moves_probabilities;
import property_energy_histogram;
import pseudo_atom;
import simulationbox;
import vdwparameters;

// What an object is constructed from is checked where it comes in: a value that is not a finite number, a
// strength, size or mass that is negative, and a state point at which no fluid exists are refused, instead of
// going on into every energy and every acceptance rule computed with them.

namespace
{

// Made from their bits: the build may assume that no value is one of these, and fold away an expression that
// would compute them.
const double notANumber = std::bit_cast<double>(std::uint64_t{0x7FF8000000000000ull});
const double infinity = std::bit_cast<double>(std::uint64_t{0x7FF0000000000000ull});
const double minusInfinity = std::bit_cast<double>(std::uint64_t{0xFFF0000000000000ull});

constexpr double methaneCriticalTemperature = 190.564;
constexpr double methaneCriticalPressure = 4599200.0;
constexpr double methaneAcentricFactor = 0.01142;

constexpr EquationOfState::FluidInput methane{methaneCriticalTemperature, methaneCriticalPressure,
                                              methaneAcentricFactor, 1.0, true};

std::vector<EquationOfState::FluidResult> fluid(double temperature, double pressure,
                                                const std::vector<EquationOfState::FluidInput>& components)
{
  return EquationOfState::computeFluidProperties(temperature, pressure, components,
                                                 EquationOfState::Type::PengRobinson,
                                                 EquationOfState::MixingRules::VanDerWaals);
}

// One methane particle, exchanged with a reservoir or not, its fugacity coefficient left to the equation of state.
std::vector<Component> methaneComponent(bool swappable)
{
  const ForceField forceField({{"CH4", false, 16.04246, 0.0, 0.0, 6, false}}, {{158.5, 3.72}},
                              ForceField::MixingRule::Lorentz_Berthelot, 12.0, 12.0, 12.0, true, false, false);
  MCMoveProbabilities probabilities;
  probabilities.setProbability(Move::Types::Translation, 1.0);
  if (swappable) probabilities.setProbability(Move::Types::Swap, 1.0);
  Component component(forceField, "methane", methaneCriticalTemperature, methaneCriticalPressure,
                      methaneAcentricFactor, {Atom({0.0, 0.0, 0.0}, 0.0, 1.0, 0, 0, 0, false, false)}, {}, {}, 5, 21,
                      probabilities);
  component.swappable = swappable;
  component.molFraction = 1.0;
  return {component};
}

// What an equation of state writes to a component.
struct FluidOfComponent
{
  std::optional<double> fugacityCoefficient;
  double partialPressure;
  double amountOfExcessMolecules;
  double bulkFluidDensity;
  double compressibility;

  explicit FluidOfComponent(const Component& component)
      : fugacityCoefficient(component.fugacityCoefficient),
        partialPressure(component.partialPressure),
        amountOfExcessMolecules(component.amountOfExcessMolecules),
        bulkFluidDensity(component.bulkFluidDensity),
        compressibility(component.compressibility)
  {
  }

  bool operator==(const FluidOfComponent&) const = default;
};

EquationOfState pengRobinson(double temperature, double pressure, double heliumVoidFraction,
                             std::vector<Component>& components)
{
  return EquationOfState(EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals, temperature,
                         pressure, SimulationBox(30.0, 30.0, 30.0), heliumVoidFraction, components);
}

}  // namespace

// A temperature that is not positive divided by zero and read the roots of the cubic past their end; one that is
// not a number went through every comparison to the same end.
TEST(GIVEN_VALUE_VALIDATION_FIXES, fluid_properties_refuse_a_temperature_that_is_not_positive_and_finite)
{
  for (double temperature : {0.0, -300.0, notANumber, infinity, minusInfinity})
  {
    EXPECT_THROW(fluid(temperature, 1.0e5, {methane}), std::invalid_argument);
  }
}

// A negative pressure gave a co-volume term that is not positive, which was taken for an ideal gas: a fugacity
// coefficient and a compressibility of one, and a negative density.
TEST(GIVEN_VALUE_VALIDATION_FIXES, fluid_properties_refuse_a_pressure_that_is_negative_or_not_finite)
{
  for (double pressure : {-1.0e5, -1.0, notANumber, infinity, minusInfinity})
  {
    EXPECT_THROW(fluid(300.0, pressure, {methane}), std::invalid_argument);
  }
}

TEST(GIVEN_VALUE_VALIDATION_FIXES, fluid_properties_refuse_a_component_that_is_not_made_of_finite_numbers)
{
  for (double value : {notANumber, infinity, minusInfinity})
  {
    EXPECT_THROW(fluid(300.0, 1.0e5, {{value, methaneCriticalPressure, methaneAcentricFactor, 1.0, true}}),
                 std::invalid_argument);
    EXPECT_THROW(fluid(300.0, 1.0e5, {{methaneCriticalTemperature, value, methaneAcentricFactor, 1.0, true}}),
                 std::invalid_argument);
    EXPECT_THROW(fluid(300.0, 1.0e5, {{methaneCriticalTemperature, methaneCriticalPressure, value, 1.0, true}}),
                 std::invalid_argument);
    EXPECT_THROW(
        fluid(300.0, 1.0e5,
              {{methaneCriticalTemperature, methaneCriticalPressure, methaneAcentricFactor, value, true}}),
        std::invalid_argument);
  }
  // a negative mole fraction, alone and next to a component that is in order
  const EquationOfState::FluidInput negative{methaneCriticalTemperature, methaneCriticalPressure,
                                             methaneAcentricFactor, -0.5, true};
  EXPECT_THROW(fluid(300.0, 1.0e5, {negative}), std::invalid_argument);
  EXPECT_THROW(fluid(300.0, 1.0e5, {methane, negative}), std::invalid_argument);
}

// What is not a fluid state is told from what is one at its edge: no pressure, a component without critical
// constants (an ideal gas), a negative acentric factor, and a component that is not exchanged with the reservoir,
// which is not looked at.
TEST(GIVEN_VALUE_VALIDATION_FIXES, fluid_properties_take_the_states_at_the_edge_of_what_a_fluid_is)
{
  const std::vector<EquationOfState::FluidResult> withoutPressure = fluid(300.0, 0.0, {methane});
  ASSERT_TRUE(withoutPressure.front().fugacityCoefficient.has_value());
  EXPECT_DOUBLE_EQ(withoutPressure.front().fugacityCoefficient.value(), 1.0);

  const std::vector<EquationOfState::FluidResult> ideal = fluid(300.0, 1.0e5, {{0.0, 0.0, 0.0, 1.0, true}});
  ASSERT_TRUE(ideal.front().fugacityCoefficient.has_value());
  EXPECT_DOUBLE_EQ(ideal.front().fugacityCoefficient.value(), 1.0);

  // (hydrogen)
  const std::vector<EquationOfState::FluidResult> negativeAcentricFactor =
      fluid(300.0, 1.0e5, {{33.19, 1313000.0, -0.216, 1.0, true}});
  ASSERT_TRUE(negativeAcentricFactor.front().fugacityCoefficient.has_value());
  EXPECT_GT(negativeAcentricFactor.front().fugacityCoefficient.value(), 0.9);
  EXPECT_LT(negativeAcentricFactor.front().fugacityCoefficient.value(), 1.1);

  const EquationOfState::FluidInput closed{notANumber, notANumber, notANumber, -1.0, false};
  const std::vector<EquationOfState::FluidResult> alone = fluid(300.0, 1.0e5, {methane});
  const std::vector<EquationOfState::FluidResult> nextToClosed = fluid(300.0, 1.0e5, {methane, closed});
  ASSERT_TRUE(nextToClosed.front().fugacityCoefficient.has_value());
  EXPECT_DOUBLE_EQ(nextToClosed.front().fugacityCoefficient.value(), alone.front().fugacityCoefficient.value());
  EXPECT_FALSE(nextToClosed.back().fugacityCoefficient.has_value());

  // with nothing that is exchanged there is no fluid whose pressure could be negative; the temperature and a
  // pressure that is a number are those of the mixture all the same
  EXPECT_NO_THROW(fluid(300.0, -1.0e5, {closed}));
  EXPECT_THROW(fluid(0.0, 1.0e5, {closed}), std::invalid_argument);
  EXPECT_THROW(fluid(300.0, notANumber, {closed}), std::invalid_argument);
  EXPECT_THROW(fluid(300.0, infinity, {closed}), std::invalid_argument);
}

// The equation of state of a system writes its results to the components it is given. What is refused is refused
// before the first of them is written.
TEST(GIVEN_VALUE_VALIDATION_FIXES, an_equation_of_state_that_is_refused_leaves_its_components_as_they_were)
{
  std::vector<Component> components = methaneComponent(true);
  pengRobinson(300.0, 5.0e6, 1.0, components);
  const FluidOfComponent computed(components.front());
  ASSERT_TRUE(computed.fugacityCoefficient.has_value());
  EXPECT_GT(computed.fugacityCoefficient.value(), 0.8);
  EXPECT_LT(computed.fugacityCoefficient.value(), 0.95);

  const std::vector<std::tuple<double, double, double>> refused = {
      {0.0, 5.0e6, 1.0},        {-300.0, 5.0e6, 1.0},       {notANumber, 5.0e6, 1.0}, {infinity, 5.0e6, 1.0},
      {300.0, -1.0e5, 1.0},     {300.0, notANumber, 1.0},   {300.0, infinity, 1.0},   {300.0, 5.0e6, notANumber},
      {300.0, 5.0e6, infinity}, {300.0, 5.0e6, minusInfinity}};
  for (const auto& [temperature, pressure, heliumVoidFraction] : refused)
  {
    EXPECT_THROW(pengRobinson(temperature, pressure, heliumVoidFraction, components), std::invalid_argument);
    EXPECT_TRUE(FluidOfComponent(components.front()) == computed);
  }

  components.front().molFraction = -0.5;
  EXPECT_THROW(pengRobinson(300.0, 5.0e6, 1.0, components), std::invalid_argument);
  components.front().molFraction = 1.0;
  components.front().criticalTemperature = notANumber;
  EXPECT_THROW(pengRobinson(300.0, 5.0e6, 1.0, components), std::invalid_argument);
  EXPECT_TRUE(FluidOfComponent(components.front()) == computed);
}

// A system that exchanges nothing with a reservoir has no fluid to compute: its pressure may be a tension, of a
// box that is stretched.
TEST(GIVEN_VALUE_VALIDATION_FIXES, an_equation_of_state_of_a_closed_system_takes_a_negative_pressure)
{
  std::vector<Component> components = methaneComponent(false);
  EXPECT_NO_THROW(pengRobinson(300.0, -1.0e5, 1.0, components));
  EXPECT_FALSE(components.front().fugacityCoefficient.has_value());
  // and no pressure is the state of a system that was given none
  std::vector<Component> exchanged = methaneComponent(true);
  EXPECT_NO_THROW(pengRobinson(300.0, 0.0, 1.0, exchanged));
  ASSERT_TRUE(exchanged.front().fugacityCoefficient.has_value());
  EXPECT_DOUBLE_EQ(exchanged.front().fugacityCoefficient.value(), 1.0);
}

// A pressure that is a finite number can still be one at which the coefficients of the cubic are not (they have the
// cube of the co-volume, which is proportional to the pressure). The cubic then has no root, and the results were
// read out of an empty list.
TEST(GIVEN_VALUE_VALIDATION_FIXES, a_state_point_beyond_the_range_of_the_numbers_has_no_fluid)
{
  for (EquationOfState::Type type : {EquationOfState::Type::PengRobinson, EquationOfState::Type::PengRobinsonGasem,
                                     EquationOfState::Type::SoaveRedlichKwong})
  {
    for (double pressure : {1.0e200, 1.0e300})
    {
      EXPECT_THROW(EquationOfState::computeFluidProperties(300.0, pressure, {methane, methane}, type,
                                                           EquationOfState::MixingRules::VanDerWaals),
                   std::invalid_argument);
    }
  }

  std::vector<Component> components = methaneComponent(true);
  pengRobinson(300.0, 5.0e6, 1.0, components);
  const FluidOfComponent computed(components.front());
  EXPECT_THROW(pengRobinson(300.0, 1.0e200, 1.0, components), std::invalid_argument);
  EXPECT_TRUE(FluidOfComponent(components.front()) == computed);

  // at the highest pressures and the lowest temperatures that do have coefficients there is a root: denser than the
  // ideal gas by far, and a compressibility above the co-volume
  for (const auto& [temperature, pressure] :
       {std::pair{300.0, 1.0e12}, std::pair{300.0, 1.0e60}, std::pair{1.0e-3, 1.0e5}, std::pair{1.0e6, 1.0e-300}})
  {
    const std::vector<EquationOfState::FluidResult> result = fluid(temperature, pressure, {methane});
    EXPECT_GT(result.front().compressibility, 0.0) << temperature << " K, " << pressure << " Pa";
  }
}

TEST(GIVEN_VALUE_VALIDATION_FIXES, pair_parameters_from_a_list_are_finite_numbers)
{
  for (double value : {notANumber, infinity, minusInfinity})
  {
    EXPECT_THROW(VDWParameters(VDWParameters::Type::LennardJones, {value, 3.0}), std::runtime_error);
    EXPECT_THROW(VDWParameters(VDWParameters::Type::LennardJones, {100.0, value}), std::runtime_error);
    EXPECT_THROW(VDWParameters(VDWParameters::Type::BuckingHam, {1.0e7, value, 2.0e5}), std::runtime_error);
    EXPECT_THROW(VDWParameters(VDWParameters::Type::Morse, {150.0, 1.4, value}), std::runtime_error);
  }
}

// The mixing rules take the root of the product of two strengths: not a number for a negative strength next to a
// positive one, and that of the magnitudes for two negative ones.
TEST(GIVEN_VALUE_VALIDATION_FIXES, an_epsilon_or_a_sigma_from_a_list_is_not_negative)
{
  for (VDWParameters::Type type :
       {VDWParameters::Type::LennardJones, VDWParameters::Type::LennardJonesShiftedForce,
        VDWParameters::Type::WeeksChandlerAndersen, VDWParameters::Type::MM3, VDWParameters::Type::CFFEpsilonSigma})
  {
    EXPECT_THROW(VDWParameters(type, {-100.0, 3.0}), std::runtime_error);
    EXPECT_THROW(VDWParameters(type, {100.0, -3.0}), std::runtime_error);
  }
  EXPECT_THROW(VDWParameters(VDWParameters::Type::FeynmannHibbs, {-100.0, 3.0, 2.0}), std::runtime_error);

  // the parameters of a form without a strength and a size have the signs they are given
  EXPECT_NO_THROW(VDWParameters(VDWParameters::Type::Potential12_6_2_0, {9.0e8, -6.0e5, 40.0, 5.0}));
}

// A strength or a size of zero is a site without an interaction, and the entries past those of the form are not
// read: a force-field file gives the form of no interaction two zeros.
TEST(GIVEN_VALUE_VALIDATION_FIXES, pair_parameters_from_a_list_take_zeros_and_what_is_past_the_form)
{
  EXPECT_NO_THROW(VDWParameters(VDWParameters::Type::LennardJones, {0.0, 3.0}));
  EXPECT_NO_THROW(VDWParameters(VDWParameters::Type::LennardJones, {100.0, 0.0}));
  EXPECT_NO_THROW(VDWParameters(VDWParameters::Type::None, {0.0, 0.0}));
  EXPECT_NO_THROW(VDWParameters(VDWParameters::Type::None, {}));
  const VDWParameters withASpareEntry(VDWParameters::Type::LennardJones, {100.0, 3.0, notANumber});
  const VDWParameters without(VDWParameters::Type::LennardJones, {100.0, 3.0});
  EXPECT_DOUBLE_EQ(withASpareEntry.parameters.x, without.parameters.x);
  EXPECT_DOUBLE_EQ(withASpareEntry.parameters.y, without.parameters.y);
}

// A negative mass or polarizability, and a value that is not a finite number, went into every kinetic energy,
// charge sum and induced dipole of the atoms of the type.
TEST(GIVEN_VALUE_VALIDATION_FIXES, a_pseudo_atom_has_a_finite_mass_charge_and_polarizability)
{
  for (double value : {-1.0, notANumber, infinity, minusInfinity})
  {
    EXPECT_THROW(PseudoAtom("A", false, value, 0.0, 0.0, 6, false), std::runtime_error);
    EXPECT_THROW(PseudoAtom("A", false, 16.0, 0.0, value, 6, false), std::runtime_error);
  }
  for (double value : {notANumber, infinity, minusInfinity})
  {
    EXPECT_THROW(PseudoAtom("A", false, 16.0, value, 0.0, 6, false), std::runtime_error);
  }
  // a massless site and a negative charge are what force fields have
  EXPECT_NO_THROW(PseudoAtom("A", false, 0.0, -0.8, 1.2, 6, false));
}

// An infinite upper limit lies above every lower one: it passed the check on the order of the limits, and gave
// bins of an infinite width.
TEST(GIVEN_VALUE_VALIDATION_FIXES, an_energy_histogram_has_finite_limits)
{
  const std::vector<std::pair<double, double>> refused = {
      {0.0, infinity}, {minusInfinity, 0.0}, {minusInfinity, infinity}, {notANumber, 0.0}, {0.0, notANumber}};
  for (const std::pair<double, double>& range : refused)
  {
    EXPECT_THROW(PropertyEnergyHistogram::checkedValueRange(range), std::invalid_argument);
    EXPECT_THROW(PropertyEnergyHistogram(5, 10, range, 1, std::nullopt), std::invalid_argument);
  }
  EXPECT_NO_THROW(PropertyEnergyHistogram(5, 10, {-100.0, 100.0}, 1, std::nullopt));
}
