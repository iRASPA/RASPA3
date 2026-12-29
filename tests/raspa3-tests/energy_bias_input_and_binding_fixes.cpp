#include <gtest/gtest.h>

#include "../test_support.hpp"
#include "input_reader_fixtures.hpp"
#include "molecule_fixtures.hpp"

import std;

import double4;
import json;
import input_reader;
import system;
import component;
import forcefield;
import vdwparameters;
import potential_coulomb_real_space;

// What the input gives a component and a force field and what they then hold: the choice of a component for the
// energy-biased insertion, a pair that is given without a size or a strength, and an alpha of zero for the charge
// methods with a cut-off.

namespace
{
// a directory with a force field and two molecules of one bead, made the working directory for as long as it lives
class BoxWorkspace
{
 public:
  BoxWorkspace() : original(std::filesystem::current_path())
  {
    directory.write("force_field.json", input_reader_fixtures::kBoxForceFieldJson);
    directory.write("methane.json", molecule_fixtures::kMethaneJson);
    directory.write("methane_b.json", molecule_fixtures::kMethaneJson);
    std::filesystem::current_path(directory.path());
  }
  ~BoxWorkspace() { std::filesystem::current_path(original); }
  BoxWorkspace(const BoxWorkspace&) = delete;
  BoxWorkspace& operator=(const BoxWorkspace&) = delete;

  void writeInput(const nlohmann::json& input) const { directory.write("simulation.json", input.dump(2)); }

 private:
  TemporaryDirectory directory;
  std::filesystem::path original;
};

// the molecular-dynamics box of the fixtures with a second component next to the first, and few molecules
nlohmann::json twoComponentInput()
{
  nlohmann::json input = nlohmann::json::parse(input_reader_fixtures::kNvtSimulationJson);
  input["Components"][0]["CreateNumberOfMolecules"] = 2;
  nlohmann::json second = input["Components"][0];
  second["Name"] = "methane_b";
  input["Components"].push_back(second);
  return input;
}

std::string forceFieldJson(std::string_view extraOptions)
{
  return std::format(R"({{
  "PseudoAtoms": [
    {{
      "name": "CH4", "framework": false, "print_to_output": true,
      "element": "C", "print_as": "C", "mass": 16.04246, "charge": 0.0
    }}
  ],
  "SelfInteractions": [
    {{
      "name": "CH4", "type": "lennard-jones", "parameters": [158.5, 3.72]
    }}
  ],
  "MixingRule": "Lorentz-Berthelot",
  "TruncationMethod": "shifted",
  "TailCorrections": false,
  "CutOffVDW": 11.8,
  "CutOffCoulomb": 10.0{}{}
}})",
                     extraOptions.empty() ? "" : ",\n  ", extraOptions);
}

std::optional<ForceField> parseForceField(std::string_view extraOptions)
{
  TemporaryDirectory directory;
  directory.write("force_field.json", forceFieldJson(extraOptions));
  return ForceField::readForceField(directory.path().string(), "force_field.json");
}
}  // namespace

// "UseEnergyBias" of a component overrides that of its system. It was put in the component before the component
// was constructed, and the construction replaced it by a component without a choice: every component followed its
// system, whatever its own key said.
TEST(ENERGY_BIAS_INPUT_AND_BINDING_FIXES, the_energy_bias_of_a_component_is_the_one_of_its_input)
{
  BoxWorkspace workspace;

  {
    // a component that asks for it in a system that does not
    nlohmann::json input = twoComponentInput();
    input["Components"][0]["UseEnergyBias"] = true;
    workspace.writeInput(input);
    InputReader reader("simulation.json");
    ASSERT_EQ(reader.systems.size(), 1uz);
    const System& system = reader.systems[0];
    ASSERT_EQ(system.components.size(), 2uz);
    ASSERT_EQ(system.componentEnergyBiasEnabled.size(), 2uz);
    EXPECT_EQ(system.components[0].useEnergyBias, std::optional<bool>(true));
    EXPECT_EQ(system.componentEnergyBiasEnabled[0], std::optional<bool>(true));
    EXPECT_FALSE(system.componentEnergyBiasEnabled[1].has_value());
    EXPECT_FALSE(system.energyBiasSettings.enabled);
    EXPECT_TRUE(system.componentUsesEnergyBias(0));
    EXPECT_FALSE(system.componentUsesEnergyBias(1));
    EXPECT_TRUE(system.hasCustomEnergyBiasConfig());
  }
  {
    // a component that declines it in a system that asks for it
    nlohmann::json input = twoComponentInput();
    input["Systems"][0]["UseEnergyBias"] = true;
    input["Components"][1]["UseEnergyBias"] = false;
    workspace.writeInput(input);
    InputReader reader("simulation.json");
    const System& system = reader.systems[0];
    ASSERT_EQ(system.componentEnergyBiasEnabled.size(), 2uz);
    EXPECT_TRUE(system.energyBiasSettings.enabled);
    EXPECT_FALSE(system.componentEnergyBiasEnabled[0].has_value());
    EXPECT_EQ(system.componentEnergyBiasEnabled[1], std::optional<bool>(false));
    EXPECT_TRUE(system.componentUsesEnergyBias(0));
    EXPECT_FALSE(system.componentUsesEnergyBias(1));
  }
  {
    // without the key a component has no choice of its own
    workspace.writeInput(twoComponentInput());
    InputReader reader("simulation.json");
    const System& system = reader.systems[0];
    EXPECT_FALSE(system.components[0].useEnergyBias.has_value());
    EXPECT_FALSE(system.components[1].useEnergyBias.has_value());
    EXPECT_FALSE(system.hasCustomEnergyBiasConfig());
  }
  {
    // (the message named the component before it was constructed: an empty name)
    nlohmann::json input = twoComponentInput();
    input["Components"][1]["UseEnergyBias"] = "yes";
    workspace.writeInput(input);
    std::string message;
    try
    {
      InputReader reader("simulation.json");
    }
    catch (const std::exception& error)
    {
      message = error.what();
    }
    EXPECT_NE(message.find("'UseEnergyBias' of component 'methane_b' must be a boolean"), std::string::npos)
        << message;
  }
}

// A pair that is given with a zero epsilon or sigma has no interaction, in every form that has the two. The
// constructor of the Python interface still took the Lennard-Jones forms only and changed their type alone; it now
// uses the function of the binary interactions of a file.
TEST(ENERGY_BIAS_INPUT_AND_BINDING_FIXES, a_given_pair_of_a_zero_epsilon_or_sigma_is_one_without_interaction)
{
  using Type = VDWParameters::Type;
  const std::vector<std::pair<Type, std::vector<double>>> forms = {
      {Type::LennardJones, {}},
      {Type::LennardJonesShiftedForce, {}},
      {Type::WeeksChandlerAndersen, {}},
      {Type::MM3, {}},
      {Type::FeynmannHibbs, {8.0}},
      {Type::CFFEpsilonSigma, {}},
  };
  for (const auto& [type, further] : forms)
  {
    for (const auto& [epsilon, sigma] : std::vector<std::pair<double, double>>{{0.0, 0.0}, {0.0, 3.2}, {50.0, 0.0}})
    {
      std::vector<double> values = {epsilon, sigma};
      values.insert(values.end(), further.begin(), further.end());
      const VDWParameters pair = ForceField::withoutInteractionIfZero(VDWParameters(type, values));
      EXPECT_EQ(pair.type, Type::None) << std::to_underlying(type) << " " << epsilon << " " << sigma;
      EXPECT_EQ(pair.parameters.x, 0.0);
      // (a sigma of one: nothing that divides by it has a zero there)
      EXPECT_EQ(pair.parameters.y, 1.0);
    }
    std::vector<double> values = {50.0, 3.2};
    values.insert(values.end(), further.begin(), further.end());
    const VDWParameters given(type, values);
    const VDWParameters kept = ForceField::withoutInteractionIfZero(given);
    EXPECT_EQ(kept.type, type);
    EXPECT_EQ(kept.parameters.x, given.parameters.x);
    EXPECT_EQ(kept.parameters.y, given.parameters.y);
  }
  // a form without an epsilon and a sigma is left as it is, whatever its first two parameters
  const VDWParameters buckingham(Type::BuckingHam, std::vector<double>{0.0, 3.5, 2.0e5});
  EXPECT_EQ(ForceField::withoutInteractionIfZero(buckingham).type, Type::BuckingHam);
}

// An alpha of zero in 'EwaldParameters' is the undamped form of a charge method with a cut-off and no reciprocal
// part. It was read for the Wolf and the damped shifted-force method and refused for the modified shifted force and
// the zero-dipole method, whose pair terms are as regular without damping.
TEST(ENERGY_BIAS_INPUT_AND_BINDING_FIXES, an_alpha_of_zero_is_read_for_every_charge_method_with_a_cutoff)
{
  const double cutoff = 10.0;
  const double r = 4.0;
  const double beta = 0.3;  // (the default of the modified shifted force)

  const std::vector<std::pair<std::string, double>> methods = {
      {"Wolf", 1.0 / r - 1.0 / cutoff},
      {"DampedShiftedForce", 1.0 / r - 1.0 / cutoff + (r - cutoff) / (cutoff * cutoff)},
      {"ModifiedShiftedForce",
       1.0 / r - 1.0 / cutoff + std::expm1(beta * (r - cutoff)) / (beta * cutoff * cutoff)},
      {"ZeroDipole", 1.0 / r - 1.0 / cutoff + 0.5 * (r * r / (cutoff * cutoff) - 1.0) / cutoff},
  };
  for (const auto& [method, expected] : methods)
  {
    std::optional<ForceField> forceField;
    ASSERT_NO_THROW(forceField = parseForceField(
                        std::format(R"("ChargeMethod": "{}", "EwaldParameters": [0.0, 0, 0, 0])", method)))
        << method;
    ASSERT_TRUE(forceField.has_value()) << method;
    EXPECT_EQ(forceField->EwaldAlpha, 0.0) << method;
    EXPECT_FALSE(forceField->automaticEwald) << method;
    ASSERT_DOUBLE_EQ(forceField->cutOffCoulomb, cutoff);
    ASSERT_DOUBLE_EQ(forceField->modifiedShiftedForceBeta, beta);

    const Potentials::CoulombRealSpaceFactors factors = Potentials::coulombRealSpaceFactors(*forceField, r);
    EXPECT_NEAR(factors.potential, expected, 1.0e-13) << method;
    EXPECT_TRUE(std::abs(factors.firstDerivativeFactor) < 1.0) << method;
    EXPECT_TRUE(std::abs(factors.secondDerivativeFactor) < 1.0) << method;
    // the pair term ends at the cut-off, and the term of an atom with itself is a number
    EXPECT_NEAR(Potentials::coulombRealSpaceFactors(*forceField, cutoff).potential, 0.0, 1.0e-14) << method;
    const double self = Potentials::coulombSelfEnergyPrefactor(*forceField);
    EXPECT_TRUE(self < 0.0 && self > -1.0) << method << " " << self;
  }

  // the Ewald summation and the plain Coulomb interaction have no use for it: refused as before
  EXPECT_THROW(parseForceField(R"("ChargeMethod": "Ewald", "EwaldParameters": [0.0, 6, 6, 6])"), std::runtime_error);
  EXPECT_THROW(parseForceField(R"("ChargeMethod": "Coulomb", "EwaldParameters": [0.0, 0, 0, 0])"),
               std::runtime_error);
  EXPECT_THROW(parseForceField(R"("ChargeMethod": "None", "EwaldParameters": [0.0, 0, 0, 0])"), std::runtime_error);
  // and a negative alpha for every method
  EXPECT_THROW(parseForceField(R"("ChargeMethod": "ZeroDipole", "EwaldParameters": [-0.1, 0, 0, 0])"),
               std::runtime_error);
}
