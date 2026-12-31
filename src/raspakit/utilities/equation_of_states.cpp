module;

module equation_of_states;

import std;

import archive;
import units;
import cubic;
import component;
import simulationbox;
import finite_value;

EquationOfState::EquationOfState(EquationOfState::Type type, EquationOfState::MixingRules rules,
                                 double temperature, double pressure, const SimulationBox &simulationBox,
                                 double heliumVoidFraction, std::vector<Component> &components, bool vaporRoot)
    : equationOfState(type), multiComponentMixingRules(rules)
{
  computeComponentFluidProperties(equationOfState, multiComponentMixingRules, temperature, pressure, simulationBox,
                                  heliumVoidFraction, components, vaporRoot);
}

// T in Kelvin
// p in Pascal
// The stable bulk phase of a mixture in the three-root regime (vapor root compressibility[0], liquid root
// compressibility[2]): one root for every component, the one with the lower molar Gibbs energy of the mixture,
// sum_i y_i ln phi_i. Choosing per component, as was done, could hand the volatile component the vapor root and
// the heavy component the liquid root in the same reservoir. Equal Gibbs energies are coexistence.
struct StableRootSelection
{
  std::size_t root;
  EquationOfState::FluidState state;
};

// A root of the cubic is a fluid when its molar volume exceeds the co-volume, Z > B. The cubic always has one
// such root (it is -2 B^2 at Z = B for Peng-Robinson and Soave-Redlich-Kwong alike), but it has three real roots
// with two of them below B whenever A < B + B^2: a supercritical light gas at ambient conditions (hydrogen at
// 298 K and 1 bar: Z = 1.000277, 0.000238, -0.000170 with B = 0.000660), and any gas at a high enough pressure.
// The fugacity coefficient of those two is the exponential of ln(Z - B) of a negative number; they were worked
// out for every root, and a positive lowest root below B was taken for a liquid.
static bool isFluidRoot(double compressibility, double Bmix) { return compressibility > Bmix; }

template <typename MolFractionOf>
static StableRootSelection selectStableRoot(const std::vector<std::vector<double>>& fugacityCoefficients,
                                            std::size_t numberOfComponents, MolFractionOf molFractionOf)
{
  double gibbsDifference = 0.0;  // vapor minus liquid, in units of RT
  for (std::size_t i = 0; i < numberOfComponents; ++i)
  {
    const double y = molFractionOf(i);
    if (!(y > 0.0)) continue;
    gibbsDifference += y * (std::log(fugacityCoefficients[i][0]) - std::log(fugacityCoefficients[i][2]));
  }
  if (gibbsDifference < 0.0) return {0uz, EquationOfState::FluidState::Vapor};
  if (gibbsDifference > 0.0) return {2uz, EquationOfState::FluidState::Liquid};
  return {0uz, EquationOfState::FluidState::VaporLiquid};
}

// The state of a fluid with a single root, from the (pseudo-)critical point of the whole fluid: one state for the
// mixture, as with three roots. Above the critical temperature and below the critical pressure the fluid is a gas
// (methane, nitrogen, hydrogen, helium, argon at 300 K and 1 bar), which was left unknown; a fluid without critical
// constants is an ideal gas, which was taken for a supercritical fluid (0 > 0 holds for neither temperature nor
// pressure, and T > 0 and P > 0 for both); and each component was classified by its own critical point.
// The pseudo-critical point is Kay's rule, the critical constants averaged over the mole fractions of the
// components that have them.
template <typename PropertiesOf>
static EquationOfState::FluidState singleRootFluidState(double temperature, double pressure,
                                                        std::size_t numberOfComponents, PropertiesOf propertiesOf)
{
  double weight = 0.0, criticalTemperature = 0.0, criticalPressure = 0.0;
  for (std::size_t i = 0; i < numberOfComponents; ++i)
  {
    const auto [y, Tc, Pc] = propertiesOf(i);
    if (!(y > 0.0) || !EquationOfState::hasCriticalConstants(Tc, Pc)) continue;
    weight += y;
    criticalTemperature += y * Tc;
    criticalPressure += y * Pc;
  }
  if (!(weight > 0.0)) return EquationOfState::FluidState::Gas;
  criticalTemperature /= weight;
  criticalPressure /= weight;
  if (temperature > criticalTemperature)
    return pressure > criticalPressure ? EquationOfState::FluidState::SuperCriticalFluid
                                       : EquationOfState::FluidState::Gas;
  return pressure > criticalPressure ? EquationOfState::FluidState::Liquid : EquationOfState::FluidState::Vapor;
}

// What a fluid is computed from is checked before anything is computed, and so before a component is written to.
// A temperature that is not positive divided by zero or took the root of a negative reduced temperature; a negative
// pressure or mole fraction gave a co-volume that is not positive, which the test for an ideal gas below takes for
// one, of a negative density; and a value that is not a finite number went through every comparison (with
// -ffast-math a comparison says nothing of a NaN or an infinity) and ended in a count of roots of the cubic that
// the compressibilities were read past. Finiteness is read off the bits.
//
// The temperature and the finiteness of the pressure are those of the mixture, which is computed whatever the
// components are. The rest is checked of the components that are exchanged with a reservoir only: the others take
// no part, and the pressure of a system without a reservoir may be the tension of its box. A pressure of zero is
// no pressure given, an ideal gas without molecules. Critical constants that are not positive are not refused
// either: they are those of a component without an equation of state ('hasCriticalConstants'), and the acentric
// factor of a real fluid may be negative.
template <typename PropertiesOf>
static void requireFluid(double temperature, double pressure, std::size_t numberOfComponents, PropertiesOf propertiesOf)
{
  if (!isFiniteValue(temperature) || !(temperature > 0.0))
  {
    throw std::invalid_argument("[EquationOfState]: the temperature must be positive and finite\n");
  }
  if (!isFiniteValue(pressure))
  {
    throw std::invalid_argument("[EquationOfState]: the pressure must be finite\n");
  }
  bool hasFluidComponent = false;
  for (std::size_t i = 0; i < numberOfComponents; ++i)
  {
    const EquationOfState::FluidInput properties = propertiesOf(i);
    if (!properties.swappable) continue;
    hasFluidComponent = true;
    if (!isFiniteValue(properties.criticalTemperature) || !isFiniteValue(properties.criticalPressure) ||
        !isFiniteValue(properties.acentricFactor))
    {
      throw std::invalid_argument(std::format(
          "[EquationOfState]: the critical temperature, the critical pressure and the acentric factor of component "
          "{} must be finite\n",
          i));
    }
    if (!isFiniteValue(properties.molFraction) || !(properties.molFraction >= 0.0))
    {
      throw std::invalid_argument(
          std::format("[EquationOfState]: the mole fraction of component {} must be finite and not negative\n", i));
    }
  }
  if (hasFluidComponent && !(pressure >= 0.0))
  {
    throw std::invalid_argument("[EquationOfState]: the pressure of a fluid can not be negative\n");
  }
}

// The roots of the cubic of the compressibility, of which there are one or three. A state point of finite numbers can
// still give coefficients that are not finite (at a pressure of 1e200 Pa the cube of the co-volume of the mixture is
// beyond the range of a double). 'cubic' then returns no root at all: a compressibility of zero was taken for one
// all the same, and its fugacity coefficient was read out of a list without entries. 'cubic' also leaves out a root
// that is beyond the range of a double, which would leave two; that does not occur here, since the leading
// coefficient is one and no root of finite coefficients is then anywhere near the end of the range. Either way the
// entries past the count are no roots, and only a count of one or three is taken.
static int compressibilities(double temperature, double pressure, std::vector<double> &coefficients,
                             std::vector<double> &compressibility)
{
  int numberOfSolutions = 0;
  cubic(coefficients.data(), compressibility.data(), &numberOfSolutions);
  if (numberOfSolutions != 1 && numberOfSolutions != 3)
  {
    throw std::invalid_argument(std::format(
        "[EquationOfState]: the equation of state has no solution within the range of the numbers at {} K and {} Pa\n",
        temperature, pressure));
  }
  return numberOfSolutions;
}

void EquationOfState::computeComponentFluidProperties(EquationOfState::Type type,
                                                      EquationOfState::MixingRules rules,
                                                      double temperature, double pressure,
                                                      const SimulationBox &simulationBox, double heliumVoidFraction,
                                                      std::vector<Component> &components, bool vaporRoot)
{
  requireFluid(temperature, pressure, components.size(), [&](std::size_t i)
               {
                 return FluidInput{components[i].criticalTemperature, components[i].criticalPressure,
                                   components[i].acentricFactor, components[i].molFraction, components[i].swappable};
               });
  // (the volume the excess molecules of the fluid are counted in)
  if (std::ranges::any_of(components, [](const Component &component) { return component.swappable; }) &&
      (!isFiniteValue(heliumVoidFraction) || !isFiniteValue(simulationBox.volume)))
  {
    throw std::invalid_argument(
        "[EquationOfState]: the helium void fraction and the volume of the box must be finite\n");
  }

  // The mole fractions of the species of the fluid. The two ions of a pair swap are one species, the salt, and both
  // carry its fraction (System::rescaleMolarFractions, where the fractions with the salt counted once add up to one).
  // The salt is in the mixture once, with the critical constants of the driver of its moves; its partner ion has no
  // fraction here. Counted for both ions, the fractions of the mixture added up to more than one: a salt by itself
  // had twice its co-volume and four times its attraction (methane's constants at 300 K and 5 MPa: Z = 0.230 instead
  // of 0.902), and a gas next to a salt was taken for the wrong phase.
  const std::vector<std::optional<std::size_t>> pairDriverOf = Component::pairSwapDriverOf(components);
  std::vector<double> y(components.size());
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    y[i] = components[i].swappable && !pairDriverOf[i].has_value() ? components[i].molFraction : 0.0;
  }

  std::vector<double> a(components.size());
  std::vector<double> b(components.size());
  std::vector<double> A(components.size());
  std::vector<double> B(components.size());

  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (components[i].swappable)
    {
      double Tc = components[i].criticalTemperature;
      double Pc = components[i].criticalPressure;
      double w = components[i].acentricFactor;
      // no critical constants, no equation of state: the component is an ideal gas, with no attraction and
      // no volume of its own (its a and b stay zero)
      if (!hasCriticalConstants(Tc, Pc)) continue;
      double Tr = temperature / Tc;
      double temp = 0.0;
      double kappa, alpha;
      switch (type)
      {
        case EquationOfState::Type::SoaveRedlichKwong:
          kappa = 0.480 + 1.574 * w - 0.176 * w * w;
          temp = (1.0 + kappa * (1.0 - std::sqrt(Tr)));
          alpha = temp * temp;
          temp = Units::MolarGasConstant * Tc;
          a[i] = 0.42748 * alpha * temp * temp / Pc;
          b[i] = 0.08664 * temp / Pc;
          temp = Units::MolarGasConstant * temperature;
          A[i] = a[i] * pressure / (temp * temp);
          B[i] = b[i] * pressure / temp;
          break;
        case EquationOfState::Type::PengRobinsonGasem:
          kappa = 0.134 + 0.508 * w - 0.0467 * w * w;
          alpha = std::exp((2.0 + 0.836 * Tr) * (1.0 - std::pow(Tr, kappa)));
          temp = Units::MolarGasConstant * Tc;
          a[i] = 0.45724 * alpha * temp * temp / Pc;
          b[i] = 0.07780 * temp / Pc;
          temp = Units::MolarGasConstant * temperature;
          A[i] = a[i] * pressure / (temp * temp);
          B[i] = b[i] * pressure / temp;
          break;
        case EquationOfState::Type::PengRobinson:
          kappa = 0.37464 + 1.54226 * w - 0.26992 * w * w;
          temp = 1.0 + kappa * (1.0 - std::sqrt(Tr));
          alpha = temp * temp;
          temp = Units::MolarGasConstant * Tc;
          a[i] = 0.45724 * alpha * temp * temp / Pc;
          b[i] = 0.07780 * temp / Pc;
          temp = Units::MolarGasConstant * temperature;
          A[i] = a[i] * pressure / (temp * temp);
          B[i] = b[i] * pressure / temp;
          break;
      }
    }
  }

  double Amix = 0.0;
  double Bmix = 0.0;
  std::vector<std::vector<double>> binaryInteractionParameter(components.size(),
                                                              std::vector<double>(components.size()));
  std::vector<std::vector<double>> aij(components.size(), std::vector<double>(components.size()));
  std::vector<std::vector<double>> Aij(components.size(), std::vector<double>(components.size()));
  switch (rules)
  {
    default:
    case MixingRules::VanDerWaals:
      for (std::size_t i = 0; i < components.size(); i++)
        for (std::size_t j = 0; j < components.size(); j++)
        {
          if (components[i].swappable && components[j].swappable)
          {
            aij[i][j] = (1.0 - binaryInteractionParameter[i][j]) * std::sqrt(a[i] * a[j]);
            Aij[i][j] = (1.0 - binaryInteractionParameter[i][j]) * std::sqrt(A[i] * A[j]);
          }
        }
      Amix = 0.0;
      Bmix = 0.0;
      for (std::size_t i = 0; i < components.size(); ++i)
      {
        if (components[i].swappable)
        {
          Bmix += y[i] * b[i];
          for (std::size_t j = 0; j < components.size(); ++j)
          {
            if (components[j].swappable)
            {
              Amix += y[i] * y[j] * aij[i][j];
            }
          }
        }
      }
      double temp = Units::MolarGasConstant * temperature;
      Amix *= pressure / (temp * temp);
      Bmix *= pressure / temp;
      break;
  }

  std::vector<double> coefficients(4);
  switch (type)
  {
    case EquationOfState::Type::SoaveRedlichKwong:
      coefficients[3] = 1.0;
      coefficients[2] = -1.0;
      coefficients[1] = Amix - Bmix - Bmix * Bmix;
      coefficients[0] = -Amix * Bmix;
      break;
    case EquationOfState::Type::PengRobinsonGasem:
    case EquationOfState::Type::PengRobinson:
    default:
      coefficients[3] = 1.0;
      coefficients[2] = Bmix - 1.0;
      coefficients[1] = Amix - 3.0 * Bmix * Bmix - 2.0 * Bmix;
      coefficients[0] = -(Amix * Bmix - Bmix * Bmix - Bmix * Bmix * Bmix);
      break;
  }

  // solve equation-of-state; with no component that has one the mixture is an ideal gas, whose
  // compressibility is one and whose fugacity coefficients are one (the general expressions divide by the
  // co-volume of the mixture, which is then zero)
  const bool idealGas = !(Bmix > 0.0);
  std::vector<double> compressibility(3);
  int numberOfSolutions = 0;
  if (idealGas)
  {
    compressibility[0] = 1.0;
    numberOfSolutions = 1;
  }
  else
  {
    numberOfSolutions = compressibilities(temperature, pressure, coefficients, compressibility);
  }

  // sort the compressibilities, Compressibility[0] the highest, Compressibility[2] the lowest
  if (compressibility[0] < compressibility[1])
  {
    double temp = compressibility[0];
    compressibility[0] = compressibility[1];
    compressibility[1] = temp;
  }
  if (compressibility[1] < compressibility[2])
  {
    double temp = compressibility[1];
    compressibility[1] = compressibility[2];
    compressibility[2] = temp;
  }
  if (compressibility[0] < compressibility[1])
  {
    double temp = compressibility[0];
    compressibility[0] = compressibility[1];
    compressibility[1] = temp;
  }

  // In cases where three roots are obtained, the highest value corresponds to the solution for vapour phase,
  // and the lowest value corresponds to the solution for liquid phase. (The intermediate solution has no
  // physical meaning). Note that the solutions in this case don't imply that the liquid and vapour phases
  // are in equilibrium with each other. Rather, one of the phases will be stable and the other will be a
  // metastable state. Only at the special condition that T = Tsat and P = Psat are vapour and liquid in
  // equilibrium with each other.

  // In other cases, only a single root is obtained. This may correspond to liquid, vapour or supercritical fluid,
  // depending on the relative magnitudes of P and Pc, and T and Tc.

  std::vector<std::vector<double>> fugacityCoefficients(
      components.size(), std::vector<double>(static_cast<std::size_t>(numberOfSolutions)));
  switch (type)
  {
    case EquationOfState::Type::SoaveRedlichKwong:
      for (std::size_t i = 0; i < components.size(); i++)
      {
        if (components[i].swappable)
        {
          for (std::size_t j = 0; j < static_cast<std::size_t>(numberOfSolutions); ++j)
          {
            double temp = 0.0;
            for (std::size_t k = 0; k < components.size(); k++) temp += 2.0 * y[k] * Aij[i][k];

            // (a root at or below the co-volume is not a fluid: see 'isFluidRoot')
            fugacityCoefficients[i][j] =
                (idealGas || !isFluidRoot(compressibility[j], Bmix))
                    ? 1.0
                    : std::exp((B[i] / Bmix) * (compressibility[j] - 1.0) - std::log(compressibility[j] - Bmix) -
                               (temp - Amix * (B[i] / Bmix)) * std::log(1.0 + Bmix / compressibility[j]) / Bmix);
          }
        }
      }
      break;
    case EquationOfState::Type::PengRobinsonGasem:
    case EquationOfState::Type::PengRobinson:
    default:
      for (std::size_t i = 0; i < components.size(); ++i)
      {
        if (components[i].swappable)
        {
          for (std::size_t j = 0; j < static_cast<std::size_t>(numberOfSolutions); ++j)
          {
            double temp = 0.0;
            for (std::size_t k = 0; k < components.size(); ++k) temp += 2.0 * y[k] * Aij[i][k];

            // (a root at or below the co-volume is not a fluid: see 'isFluidRoot')
            fugacityCoefficients[i][j] =
                (idealGas || !isFluidRoot(compressibility[j], Bmix))
                    ? 1.0
                    : std::exp((B[i] / Bmix) * (compressibility[j] - 1.0) - std::log(compressibility[j] - Bmix) -
                               ((temp - Amix * (B[i] / Bmix)) / (2.0 * std::sqrt(2.0) * Bmix)) *
                                   std::log((compressibility[j] + (1.0 + std::sqrt(2.0)) * Bmix) /
                                            (compressibility[j] + (1.0 - std::sqrt(2)) * Bmix)));
          }
        }
      }
      break;
  }

  /*
  if(ExcessVolume[CurrentSystem]>0.0)
    excess_volume=ExcessVolume[CurrentSystem]*heliumVoidFraction[CurrentSystem];
  else
    excess_volume=Volume[CurrentSystem]*heliumVoidFraction[CurrentSystem];
    */
  double excess_volume = simulationBox.volume * heliumVoidFraction;

  StableRootSelection stableRoot =
      (numberOfSolutions != 1 && isFluidRoot(compressibility[2], Bmix))
          ? selectStableRoot(fugacityCoefficients, components.size(), [&](std::size_t i) { return y[i]; })
          : StableRootSelection{0uz, FluidState::Unknown};
  if (vaporRoot && numberOfSolutions != 1 && isFluidRoot(compressibility[0], Bmix))
    stableRoot = {0uz, FluidState::Vapor};
  const FluidState singleRootState = singleRootFluidState(
      temperature, pressure, components.size(),
      [&](std::size_t i)
      { return std::tuple{y[i], components[i].criticalTemperature, components[i].criticalPressure}; });

  // The molecules of the bulk fluid in the excess volume, and the density of that fluid. The gas constant, the
  // Avogadro constant and the cubic Angstrom are SI numbers and belong to the RASPA units only: in reduced units
  // the temperature, the pressure and the volume are reduced already (k_B = 1), and the number of molecules is
  // y P* V* / (Z T*). With the SI numbers there, the excess molecules came out 1.4e7 times too small, so that the
  // excess loading was the absolute loading, and the density 8314 times too small.
  const bool reducedUnits = Units::unitSystem == Units::System::ReducedUnits;
  auto excessMolecules = [&](const Component &component, double Z)
  {
    if (reducedUnits) return component.molFraction * excess_volume * pressure / (Z * temperature);
    return component.molFraction * Units::AvogadroConstant * excess_volume * Units::AngstromCubed * pressure /
           (Z * Units::MolarGasConstant * temperature);
  };
  auto bulkDensity = [&](const Component &component, double Z)
  {
    // reduced units: mass per volume, the number density times the mass of the molecule
    if (reducedUnits) return (component.molFraction * pressure / (Z * temperature)) * component.totalMass;
    return (component.molFraction * pressure / (Z * Units::MolarGasConstant * temperature)) * component.totalMass /
           1000.0;
  };

  // The partner ion of a pair swap has the coefficient of its salt: the one given for the driver, or else the one
  // computed for it. (Its own critical constants would describe a second fluid that is not in the mixture.) One given
  // for the partner itself is kept below, as everywhere. The excess molecules and the density are per ion: the number
  // of the salt, and the mass of the ion.
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (!components[i].swappable || !pairDriverOf[i].has_value()) continue;
    const std::size_t driver = pairDriverOf[i].value();
    fugacityCoefficients[i] = fugacityCoefficients[driver];
    if (!components[i].fugacityCoefficient.has_value() && components[driver].fugacityCoefficient.has_value())
      components[i].fugacityCoefficient = components[driver].fugacityCoefficient;
  }

  // get the gas-phase fugacity coefficient
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (components[i].swappable)
    {
      if (numberOfSolutions == 1)
      {
        if (!components[i].fugacityCoefficient.has_value())
        {
          components[i].fugacityCoefficient = fugacityCoefficients[i][0];
        }
        components[i].amountOfExcessMolecules = excessMolecules(components[i], compressibility[0]);
        components[i].excessReferenceVolume = simulationBox.volume;
        components[i].bulkFluidDensity = bulkDensity(components[i], compressibility[0]);
        components[i].compressibility = compressibility[0];
        fluidState = singleRootState;
      }
      else
      {
        if (isFluidRoot(compressibility[2], Bmix))
        {
          // one root for the whole mixture (see selectStableRoot above the function)
          const std::size_t root = stableRoot.root;
          fluidState = stableRoot.state;
          if (!components[i].fugacityCoefficient.has_value())
          {
            components[i].fugacityCoefficient = fugacityCoefficients[i][root];
          }
          components[i].amountOfExcessMolecules = excessMolecules(components[i], compressibility[root]);
          components[i].excessReferenceVolume = simulationBox.volume;
          components[i].bulkFluidDensity = bulkDensity(components[i], compressibility[root]);
          components[i].compressibility = compressibility[root];
        }
        else
        {
          if (!components[i].fugacityCoefficient.has_value())
          {
            components[i].fugacityCoefficient = fugacityCoefficients[i][0];
          }
          components[i].amountOfExcessMolecules = excessMolecules(components[i], compressibility[0]);
          components[i].excessReferenceVolume = simulationBox.volume;
          components[i].bulkFluidDensity = bulkDensity(components[i], compressibility[0]);
          components[i].compressibility = compressibility[0];
          fluidState = singleRootState;
        }
      }
    }
    else
    {
      components[i].fugacityCoefficient = std::nullopt;
      components[i].partialPressure = -1.0;
    }
  }
}



std::vector<EquationOfState::FluidResult> EquationOfState::computeFluidProperties(
                                                      double temperature, double pressure,
                                                      const std::vector<EquationOfState::FluidInput> &equationOfStateProperties,
                                                      EquationOfState::Type type,
                                                      EquationOfState::MixingRules rules, bool vaporRoot)
{
  requireFluid(temperature, pressure, equationOfStateProperties.size(),
               [&](std::size_t i) { return equationOfStateProperties[i]; });

  std::vector<double> a(equationOfStateProperties.size());
  std::vector<double> b(equationOfStateProperties.size());
  std::vector<double> A(equationOfStateProperties.size());
  std::vector<double> B(equationOfStateProperties.size());

  std::vector<FluidResult> result(equationOfStateProperties.size());

  for (std::size_t i = 0; i < equationOfStateProperties.size(); ++i)
  {
    double Tc = equationOfStateProperties[i].criticalTemperature;
    double Pc = equationOfStateProperties[i].criticalPressure;
    double w = equationOfStateProperties[i].acentricFactor;

    // no critical constants, no equation of state: the component is an ideal gas, with no attraction and
    // no volume of its own (its a and b stay zero)
    if (equationOfStateProperties[i].swappable && hasCriticalConstants(Tc, Pc))
    {
      double Tr = temperature / Tc;
      double temp = 0.0;
      double kappa, alpha;
      switch (type)
      {
        case EquationOfState::Type::SoaveRedlichKwong:
          kappa = 0.480 + 1.574 * w - 0.176 * w * w;
          temp = (1.0 + kappa * (1.0 - std::sqrt(Tr)));
          alpha = temp * temp;
          temp = Units::MolarGasConstant * Tc;
          a[i] = 0.42748 * alpha * temp * temp / Pc;
          b[i] = 0.08664 * temp / Pc;
          temp = Units::MolarGasConstant * temperature;
          A[i] = a[i] * pressure / (temp * temp);
          B[i] = b[i] * pressure / temp;
          break;
        case EquationOfState::Type::PengRobinsonGasem:
          kappa = 0.134 + 0.508 * w - 0.0467 * w * w;
          alpha = std::exp((2.0 + 0.836 * Tr) * (1.0 - std::pow(Tr, kappa)));
          temp = Units::MolarGasConstant * Tc;
          a[i] = 0.45724 * alpha * temp * temp / Pc;
          b[i] = 0.07780 * temp / Pc;
          temp = Units::MolarGasConstant * temperature;
          A[i] = a[i] * pressure / (temp * temp);
          B[i] = b[i] * pressure / temp;
          break;
        case EquationOfState::Type::PengRobinson:
          kappa = 0.37464 + 1.54226 * w - 0.26992 * w * w;
          temp = 1.0 + kappa * (1.0 - std::sqrt(Tr));
          alpha = temp * temp;
          temp = Units::MolarGasConstant * Tc;
          a[i] = 0.45724 * alpha * temp * temp / Pc;
          b[i] = 0.07780 * temp / Pc;
          temp = Units::MolarGasConstant * temperature;
          A[i] = a[i] * pressure / (temp * temp);
          B[i] = b[i] * pressure / temp;
          break;
      }
    }
  }

  double Amix = 0.0;
  double Bmix = 0.0;
  std::vector<std::vector<double>> binaryInteractionParameter(equationOfStateProperties.size(),
                                                              std::vector<double>(equationOfStateProperties.size()));
  std::vector<std::vector<double>> aij(equationOfStateProperties.size(), std::vector<double>(equationOfStateProperties.size()));
  std::vector<std::vector<double>> Aij(equationOfStateProperties.size(), std::vector<double>(equationOfStateProperties.size()));
  switch (rules)
  {
    default:
    case MixingRules::VanDerWaals:
      for (std::size_t i = 0; i < equationOfStateProperties.size(); i++)
      {
        for (std::size_t j = 0; j < equationOfStateProperties.size(); j++)
        {
          if (equationOfStateProperties[i].swappable && equationOfStateProperties[j].swappable)
          {
            aij[i][j] = (1.0 - binaryInteractionParameter[i][j]) * std::sqrt(a[i] * a[j]);
            Aij[i][j] = (1.0 - binaryInteractionParameter[i][j]) * std::sqrt(A[i] * A[j]);
          }
        }
      }
      Amix = 0.0;
      Bmix = 0.0;
      for (std::size_t i = 0; i < equationOfStateProperties.size(); ++i)
      {
        if (equationOfStateProperties[i].swappable)
        {
          Bmix += equationOfStateProperties[i].molFraction * b[i];
          for (std::size_t j = 0; j < equationOfStateProperties.size(); ++j)
          {
            if (equationOfStateProperties[j].swappable)
            {
              Amix += equationOfStateProperties[i].molFraction * equationOfStateProperties[j].molFraction * aij[i][j];
            }
          }
        }
      }
      double temp = Units::MolarGasConstant * temperature;
      Amix *= pressure / (temp * temp);
      Bmix *= pressure / temp;
      break;
  }

  std::vector<double> coefficients(4);
  switch (type)
  {
    case EquationOfState::Type::SoaveRedlichKwong:
      coefficients[3] = 1.0;
      coefficients[2] = -1.0;
      coefficients[1] = Amix - Bmix - Bmix * Bmix;
      coefficients[0] = -Amix * Bmix;
      break;
    case EquationOfState::Type::PengRobinsonGasem:
    case EquationOfState::Type::PengRobinson:
    default:
      coefficients[3] = 1.0;
      coefficients[2] = Bmix - 1.0;
      coefficients[1] = Amix - 3.0 * Bmix * Bmix - 2.0 * Bmix;
      coefficients[0] = -(Amix * Bmix - Bmix * Bmix - Bmix * Bmix * Bmix);
      break;
  }

  // solve equation-of-state; with no component that has one the mixture is an ideal gas, whose
  // compressibility is one and whose fugacity coefficients are one (the general expressions divide by the
  // co-volume of the mixture, which is then zero)
  const bool idealGas = !(Bmix > 0.0);
  std::vector<double> compressibility(3);
  int numberOfSolutions = 0;
  if (idealGas)
  {
    compressibility[0] = 1.0;
    numberOfSolutions = 1;
  }
  else
  {
    numberOfSolutions = compressibilities(temperature, pressure, coefficients, compressibility);
  }

  // sort the compressibilities, Compressibility[0] the highest, Compressibility[2] the lowest
  if (compressibility[0] < compressibility[1])
  {
    double temp = compressibility[0];
    compressibility[0] = compressibility[1];
    compressibility[1] = temp;
  }
  if (compressibility[1] < compressibility[2])
  {
    double temp = compressibility[1];
    compressibility[1] = compressibility[2];
    compressibility[2] = temp;
  }
  if (compressibility[0] < compressibility[1])
  {
    double temp = compressibility[0];
    compressibility[0] = compressibility[1];
    compressibility[1] = temp;
  }

  // In cases where three roots are obtained, the highest value corresponds to the solution for vapour phase,
  // and the lowest value corresponds to the solution for liquid phase. (The intermediate solution has no
  // physical meaning). Note that the solutions in this case don't imply that the liquid and vapour phases
  // are in equilibrium with each other. Rather, one of the phases will be stable and the other will be a
  // metastable state. Only at the special condition that T = Tsat and P = Psat are vapour and liquid in
  // equilibrium with each other.

  // In other cases, only a single root is obtained. This may correspond to liquid, vapour or supercritical fluid,
  // depending on the relative magnitudes of P and Pc, and T and Tc.

  std::vector<std::vector<double>> fugacityCoefficients(
      equationOfStateProperties.size(), std::vector<double>(static_cast<std::size_t>(numberOfSolutions)));
  switch (type)
  {
    case EquationOfState::Type::SoaveRedlichKwong:
      for (std::size_t i = 0; i < equationOfStateProperties.size(); i++)
      {
        if (equationOfStateProperties[i].swappable)
        {
          for (std::size_t j = 0; j < static_cast<std::size_t>(numberOfSolutions); ++j)
          {
            double temp = 0.0;
            for (std::size_t k = 0; k < equationOfStateProperties.size(); k++) 
            {
              temp += 2.0 * equationOfStateProperties[k].molFraction * Aij[i][k];
            }

            // (a root at or below the co-volume is not a fluid: see 'isFluidRoot')
            fugacityCoefficients[i][j] =
                (idealGas || !isFluidRoot(compressibility[j], Bmix))
                    ? 1.0
                    : std::exp((B[i] / Bmix) * (compressibility[j] - 1.0) - std::log(compressibility[j] - Bmix) -
                               (temp - Amix * (B[i] / Bmix)) * std::log(1.0 + Bmix / compressibility[j]) / Bmix);
          }
        }
      }
      break;
    case EquationOfState::Type::PengRobinsonGasem:
    case EquationOfState::Type::PengRobinson:
    default:
      for (std::size_t i = 0; i < equationOfStateProperties.size(); ++i)
      {
        if (equationOfStateProperties[i].swappable)
        {
          for (std::size_t j = 0; j < static_cast<std::size_t>(numberOfSolutions); ++j)
          {
            double temp = 0.0;
            for (std::size_t k = 0; k < equationOfStateProperties.size(); ++k) 
            {
              temp += 2.0 * equationOfStateProperties[k].molFraction * Aij[i][k];
            }

            // (a root at or below the co-volume is not a fluid: see 'isFluidRoot')
            fugacityCoefficients[i][j] =
                (idealGas || !isFluidRoot(compressibility[j], Bmix))
                    ? 1.0
                    : std::exp((B[i] / Bmix) * (compressibility[j] - 1.0) - std::log(compressibility[j] - Bmix) -
                               ((temp - Amix * (B[i] / Bmix)) / (2.0 * std::sqrt(2.0) * Bmix)) *
                                   std::log((compressibility[j] + (1.0 + std::sqrt(2.0)) * Bmix) /
                                            (compressibility[j] + (1.0 - std::sqrt(2)) * Bmix)));
          }
        }
      }
      break;
  }

  /*
  if(ExcessVolume[CurrentSystem]>0.0)
    excess_volume=ExcessVolume[CurrentSystem]*heliumVoidFraction[CurrentSystem];
  else
    excess_volume=Volume[CurrentSystem]*heliumVoidFraction[CurrentSystem];
    */
  //double excess_volume = simulationBox.volume * heliumVoidFraction;

  StableRootSelection stableRoot =
      (numberOfSolutions != 1 && isFluidRoot(compressibility[2], Bmix))
          ? selectStableRoot(
                fugacityCoefficients, equationOfStateProperties.size(), [&](std::size_t i)
                { return equationOfStateProperties[i].swappable ? equationOfStateProperties[i].molFraction : 0.0; })
          : StableRootSelection{0uz, FluidState::Unknown};
  if (vaporRoot && numberOfSolutions != 1 && isFluidRoot(compressibility[0], Bmix))
    stableRoot = {0uz, FluidState::Vapor};
  const FluidState singleRootState = singleRootFluidState(
      temperature, pressure, equationOfStateProperties.size(),
      [&](std::size_t i)
      {
        return std::tuple{equationOfStateProperties[i].swappable ? equationOfStateProperties[i].molFraction : 0.0,
                          equationOfStateProperties[i].criticalTemperature,
                          equationOfStateProperties[i].criticalPressure};
      });

  // get the gas-phase fugacity coefficient
  for (std::size_t i = 0; i < equationOfStateProperties.size(); ++i)
  {
    if (equationOfStateProperties[i].swappable)
    {
      if (numberOfSolutions == 1)
      {
        if (!result[i].fugacityCoefficient.has_value())
        {
          result[i].fugacityCoefficient = fugacityCoefficients[i][0];
        }
        //result[i].amountOfExcessMolecules = components[i].molFraction * Units::AvogadroConstant * excess_volume *
        //                                        Units::AngstromCubed * pressure /
        //                                        (compressibility[0] * Units::MolarGasConstant * temperature);
        //result[i].bulkFluidDensity =
        //    (mol_fraction_i * pressure / (compressibility[0] * Units::MolarGasConstant * temperature)) *
        //    components[i].totalMass / 1000.0;
        result[i].compressibility = compressibility[0];
        result[i].fluidState = singleRootState;
      }
      else
      {
        if (isFluidRoot(compressibility[2], Bmix))
        {
          // one root for the whole mixture (see selectStableRoot above computeComponentFluidProperties)
          const std::size_t root = stableRoot.root;
          result[i].fluidState = stableRoot.state;
          if (!result[i].fugacityCoefficient.has_value())
          {
            result[i].fugacityCoefficient = fugacityCoefficients[i][root];
          }
          result[i].compressibility = compressibility[root];
        }
        else
        {
          if (!result[i].fugacityCoefficient.has_value())
          {
            result[i].fugacityCoefficient = fugacityCoefficients[i][0];
          }
          //components[i].amountOfExcessMolecules = components[i].molFraction * Units::AvogadroConstant * excess_volume *
          //                                        Units::AngstromCubed * pressure /
          //                                        (compressibility[0] * Units::MolarGasConstant * temperature);
          //components[i].bulkFluidDensity =
          //    (components[i].molFraction * pressure / (compressibility[0] * Units::MolarGasConstant * temperature)) *
          //    components[i].totalMass / 1000.0;
          result[i].compressibility = compressibility[0];
          result[i].fluidState = singleRootState;
        }
      }
    }
    else
    {
      result[i].fugacityCoefficient = std::nullopt;
    }
  }

  return result;
}

Archive<std::ofstream> &operator<<(Archive<std::ofstream> &archive, const EquationOfState &s)
{
  archive << s.versionNumber;

  archive << s.fluidState;
  archive << s.equationOfState;
  archive << s.multiComponentMixingRules;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream> &operator>>(Archive<std::ifstream> &archive, EquationOfState &s)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > s.versionNumber)
  {
    const std::source_location &location = std::source_location::current();
    throw std::runtime_error(std::format("Invalid version reading 'EquationOfState' at line {} in file {}\n",
                                         location.line(), location.file_name()));
  }

  archive >> s.fluidState;
  archive >> s.equationOfState;
  archive >> s.multiComponentMixingRules;

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("EquationOfState: Error in binary restart\n"));
  }
#endif

  return archive;
}
