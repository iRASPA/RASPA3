#include <gtest/gtest.h>

#include "../test_support.hpp"

import std;

import component;
import equation_of_states;
import system;
import input_reader;
import hyper_parallel_tempering;

// What the drivers that run one system at many state points do with the state point of each replica.

namespace
{
class ScopedCurrentPath
{
 public:
  explicit ScopedCurrentPath(const std::filesystem::path& path) : original_(std::filesystem::current_path())
  {
    std::filesystem::current_path(path);
  }
  ~ScopedCurrentPath() { std::filesystem::current_path(original_); }

 private:
  std::filesystem::path original_;
};

constexpr std::string_view kForceFieldJson =
    R"({
  "PseudoAtoms" : [
    {"name" : "CH4", "framework" : false, "print_to_output" : true, "element" : "C", "print_as" : "C",
     "mass" : 16.04246, "charge" : 0.0}
  ],
  "SelfInteractions" : [
    {"name" : "CH4", "type" : "lennard-jones", "parameters" : [148.0, 3.73]}
  ],
  "MixingRule" : "Lorentz-Berthelot",
  "TruncationMethod" : "truncated",
  "TailCorrections" : false
}
)";

// with critical constants, and so with a Peng-Robinson of its own
constexpr std::string_view kMethaneJson =
    R"({
  "CriticalTemperature" : 190.564,
  "CriticalPressure" : 4599200.0,
  "AcentricFactor" : 0.01142,
  "pseudoAtoms" : [ ["CH4",[0.0, 0.0, 1.0]] ]
}
)";

// without: an ideal gas by itself
constexpr std::string_view kInertJson =
    R"({
  "pseudoAtoms" : [ ["CH4",[0.0, 0.0, 1.0]] ]
}
)";

constexpr std::string_view kHyperParallelTemperingJson =
    R"({
  "SimulationType" : "HyperParallelTempering",
  "NumberOfProductionCycles" : 0,
  "NumberOfInitializationCycles" : 0,
  "PrintEvery" : 5000,
  "RandomSeed" : 7,
  "Systems" : [
    {
      "Type" : "Box",
      "BoxLengths" : [30.0, 30.0, 30.0],
      "ExternalTemperatures" : [150.0, 300.0],
      "ExternalPressures" : [1.0e5, 3.0e6],
      "ChargeMethod" : "None"
    }
  ],
  "Components" : [
    {"Name" : "methane", "MoleculeDefinition" : "local", "MolFraction" : 0.5, "TranslationProbability" : 1.0,
     "SwapProbability" : 1.0, "CreateNumberOfMolecules" : 0},
    {"Name" : "inert", "MoleculeDefinition" : "local", "MolFraction" : 0.5, "TranslationProbability" : 1.0,
     "SwapProbability" : 1.0, "CreateNumberOfMolecules" : 0}
  ]
}
)";
}  // namespace

// A component without critical constants is an ideal gas by itself, and in a mixture with a component that has them
// the mixing rule gives it a fugacity coefficient of its own, which depends on the temperature and the pressure.
// The replicas of the grid kept the coefficient of the state point of the input for such a component (1.0044 at all
// four points here), where the one of the other component was computed again at each of them.
TEST(HYPER_PARALLEL_TEMPERING, a_component_without_critical_constants_takes_the_coefficient_of_each_state_point)
{
  TemporaryDirectory workspace;
  workspace.write("force_field.json", kForceFieldJson);
  workspace.write("methane.json", kMethaneJson);
  workspace.write("inert.json", kInertJson);
  workspace.write("simulation.json", kHyperParallelTemperingJson);
  ScopedCurrentPath currentPath(workspace.path());

  InputReader reader("simulation.json");
  HyperParallelTempering driver(reader);
  ASSERT_EQ(driver.systems.size(), 4uz);
  ASSERT_EQ(driver.numberOfTemperatures, 2uz);
  ASSERT_EQ(driver.numberOfPressures, 2uz);

  std::vector<double> coefficientsOfTheInertComponent;
  for (std::size_t t = 0; t < 2uz; ++t)
  {
    for (std::size_t p = 0; p < 2uz; ++p)
    {
      const System& system = driver.systems[driver.replicaIndex(t, p)];
      ASSERT_EQ(system.components.size(), 2uz);
      std::vector<EquationOfState::FluidInput> fluid;
      for (const Component& component : system.components)
      {
        ASSERT_FALSE(component.fugacityCoefficientGiven);
        fluid.push_back({component.criticalTemperature, component.criticalPressure, component.acentricFactor,
                         component.molFraction, component.swappable});
      }
      const std::vector<EquationOfState::FluidResult> expected = EquationOfState::computeFluidProperties(
          driver.temperatures[t], driver.pressures[p], fluid, EquationOfState::Type::PengRobinson,
          EquationOfState::MixingRules::VanDerWaals);
      for (std::size_t c = 0; c < 2uz; ++c)
      {
        ASSERT_TRUE(system.components[c].fugacityCoefficient.has_value());
        ASSERT_TRUE(expected[c].fugacityCoefficient.has_value());
        EXPECT_NEAR(system.components[c].fugacityCoefficient.value(), expected[c].fugacityCoefficient.value(), 1e-10)
            << "component " << c << " at " << driver.temperatures[t] << " K and " << driver.pressures[p] << " Pa";
      }
      coefficientsOfTheInertComponent.push_back(system.components[1].fugacityCoefficient.value());
    }
  }
  // (thirty bar is not one bar for it either)
  EXPECT_GT(std::abs(coefficientsOfTheInertComponent[1] - coefficientsOfTheInertComponent[0]), 1e-3);
  EXPECT_GT(std::abs(coefficientsOfTheInertComponent[3] - coefficientsOfTheInertComponent[2]), 1e-3);
}
