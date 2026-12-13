module;

module system;

import std;

import build_info;
import double3;
import double3x3;
import atom;
import framework;
import component;
import simulationbox;
import forcefield;
import units;
import property_loading;
import averages;
import property_enthalpy;
import property_pressure;
import energy_status;
import energy_status_inter;
import mc_cell_list;
import property_simulationbox;
import average_energy_type;
import property_energy;
import property_lambda_probability_histogram;
import property_widom;
import property_temperature;
import reaction;
import reactions;
import running_energy;
import move_statistics;
import mc_moves_move_types;
import mc_moves_statistics;
import mc_moves_cputime;
import json;
import integrators;
import integrators_compute;
import minimization_cell_layout;

// System output: status reports and JSON/text formatting for simulation results.

std::string System::writeOutputHeader() const
{
  std::ostringstream stream;

  if (usesMBX())
    std::print(stream, "MBX rigid-molecule potential enabled. Reported pressure tensors hold the gradients and virial of MBX.\n");
  std::print(stream, "Compiler and run-time data\n");
  std::print(stream, "========================================================================================================================\n");

  // The same build identification as 'raspa3 --version', so that a result can be traced back to the commit
  // that produced it.
  std::print(stream, "RASPA {}\n", BuildInfo::version());
  std::print(stream, "  commit:   {} ({}){}\n", BuildInfo::commit(), BuildInfo::commitDate(),
             BuildInfo::treeState());
  std::print(stream, "  compiled: {}\n\n", BuildInfo::compileDate());

  return stream.str();
}

std::string System::writeNumberOfPseudoAtoms() const
{
  std::ostringstream stream;

  std::print(stream, "Number of pseudo-atoms\n");
  std::print(stream, "========================================================================================================================\n\n");

  for (std::size_t componentId = 0; const Component& c : components)
  {
    std::print(stream, "Component {:3d} ({})\n", componentId, c.name);
    std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
    for (std::size_t index = 0; const std::size_t number_of_pseudo_atoms : numberOfPseudoAtoms[componentId])
    {
      std::print(stream, "    index {:3d} ({}): {} atoms\n", index, forceField.pseudoAtoms[index].name,
                 number_of_pseudo_atoms);
      ++index;
    }
    std::print(stream, "\n");
    ++componentId;
  }

  std::print(stream, "Total number of pseudo-atoms:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t index = 0; const std::size_t number_of_pseudo_atoms : totalNumberOfPseudoAtoms)
  {
    std::print(stream, "    index {:3d} ({}): {} atoms\n", index, forceField.pseudoAtoms[index].name,
               number_of_pseudo_atoms);
    ++index;
  }

  std::print(stream, "\n\n\n\n");

  return stream.str();
}

std::string System::writePreInitializationStatusReport(std::size_t currentCycle,
                                                       std::size_t numberOfProductionCycles) const
{
  std::ostringstream stream;

  std::print(stream, "Pre-initialization: Current cycle: {} out of {}\n", currentCycle, numberOfProductionCycles);
  std::print(stream, "========================================================================================================================\n\n");
  {
    const std::string progressLine = writeProgressLine(currentCycle, numberOfProductionCycles);
    if (!progressLine.empty()) std::print(stream, "{}\n", progressLine);
  }
  std::print(stream, "{}", writeMoveStatisticsSummary());

  std::print(stream, "{}\n", simulationBox.printStatus());
  std::print(stream, "Net charge: {:12.8f}\n", netCharge);
  std::print(stream, "{}", forceField.printCutOffAutoStatus());
  std::print(stream, "\n");

  for (std::size_t componentId{0}; const Component& c : components)
  {
    std::print(stream, "component {:3d} ({})\n", componentId, c.name);
    std::print(stream, "    net charge: {:12.8f} [e]\n", netChargePerComponent[componentId]);
    ++componentId;
  }

  std::print(stream, "Amount of molecules per component:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t componentId{0}; const Component& c : components)
  {
    std::print(stream, "{}",
               loadings.printStatus(componentId, c.name, c.totalMass,
                                    averageLoadings.excessMolecules(c.amountOfExcessMolecules, loadings), frameworkMass(),
                                    framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));
    ++componentId;
  }
  if (crossLinks.enabled()) std::print(stream, "Number of cross-links: {}\n", crossLinks.links.size());
  std::print(stream, "\n");

  stream << runningEnergies.printMC();

  std::print(stream, "\n");

  return stream.str();
}

std::string System::writeCellListStatus() const
{
  auto describe = [](std::string_view name, const MCCellList& list, double cutOff) -> std::string
  {
    if (!list.enabled)
    {
      return std::format(
          "{}: disabled (every box direction is shorter than {:.1f} A, 8/3 of the {:.2f} A cut-off; "
          "the trial energies gather from all atoms)\n",
          name, 8.0 / 3.0 * cutOff, cutOff);
    }
    const double neighbourhood = list.averageNeighbourhoodSize();
    const double fraction = list.numberOfAtoms > 0 ? neighbourhood / static_cast<double>(list.numberOfAtoms) : 1.0;
    return std::format(
        "{}: {}x{}x{} cells ({:.2f} A cut-off, {} cells per cut-off), {} atoms, a query's stencil holds "
        "{:.0f} atoms ({:.1f}%), {} rebuilds\n",
        name, list.numberOfCells.x, list.numberOfCells.y, list.numberOfCells.z, list.cutOff, list.subdivision,
        list.numberOfAtoms, neighbourhood, 100.0 * fraction, list.numberOfBuilds);
  };

  std::string status = describe("MC cell list", cellList(), cellListCutOff());
  if (numberOfFrameworkAtoms > 0)
  {
    if (numberOfRigidFrameworkAtoms != numberOfFrameworkAtoms)
    {
      status += "MC framework cell list: not used (the framework has mobile atoms)\n";
    }
    else
    {
      status += describe("MC framework cell list", frameworkCellList(), frameworkCellListCutOff());
    }
  }
  return status;
}

std::string System::writeInitializationStatusReport(std::size_t currentCycle, std::size_t numberOfProductionCycles) const
{
  std::ostringstream stream;

  std::print(stream, "Initialization: Current cycle: {} out of {}\n", currentCycle, numberOfProductionCycles);
  std::print(stream, "========================================================================================================================\n\n");
  {
    const std::string progressLine = writeProgressLine(currentCycle, numberOfProductionCycles);
    if (!progressLine.empty()) std::print(stream, "{}\n", progressLine);
  }
  std::print(stream, "{}", writeMoveStatisticsSummary());

  std::print(stream, "{}\n", simulationBox.printStatus());
  std::print(stream, "Net charge: {:12.8f}\n", netCharge);
  std::print(stream, "{}", forceField.printCutOffAutoStatus());
  std::print(stream, "{}", writeCellListStatus());
  std::print(stream, "\n");

  for (std::size_t componentId{0}; const Component& c : components)
  {
    double occupancy = static_cast<double>(gcFractionalMoleculeIsActive(componentId));
    // a fixed lambda-bin (thermodynamic integration at constant lambda) may pin the pair- or
    // group-swap lambda instead of the grand-canonical one; report the pinned coordinate
    const PropertyLambdaProbabilityHistogram& histogram =
        c.fixedLambdaBin.has_value() ? c.fixedLambdaHistogram() : c.lambdaGC;
    double averageOccupancy = histogram.occupancy();
    double lambda = histogram.lambdaValue();

    if (histogram.computeDUdlambda)
    {
      std::print(stream, "component {:3d} ({}) lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", componentId,
                 c.name, lambda, currentDUdlambda(lambda, histogram.dUdlambdaGroupId), occupancy, averageOccupancy);
    }
    else
    {
      std::print(stream, "component {:3d} ({}) lambda: {: g} occupancy: {: g} ({:3f})\n", componentId, c.name, lambda,
                 occupancy, averageOccupancy);
    }
    std::print(stream, "    net charge: {:12.8f} [e]\n", netChargePerComponent[componentId]);
    ++componentId;
  }

  if (usesReactionConventionalCFCMC())
  {
    for (const Reaction& reaction : reactions.list)
    {
      const double lambda = reaction.currentLambda;
      if (reaction.isSerialRxCFC())
      {
        std::print(stream,
                   "reaction {:3d} lambda: {: g} dUdlambda: {: g} fractional side: {} "
                   "occupancy reactants: ({:3f}) products: ({:3f})\n",
                   reaction.id, lambda, reactionDUdlambda(reaction),
                   reaction.fractionalSideIsReactants ? "reactants" : "products", reaction.lambda.occupancy(),
                   reaction.lambdaProductSide.occupancy());
        continue;
      }
      const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
      const double averageOccupancy = histogram.occupancy();
      std::print(stream, "reaction {:3d} lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", reaction.id,
                 lambda, reactionDUdlambda(reaction), static_cast<double>(hasReactionFractionalMolecules()),
                 averageOccupancy);
    }
    std::print(stream, "\n");
  }

  std::print(stream, "Amount of molecules per component:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t componentId{0}; const Component& c : components)
  {
    std::print(stream, "{}",
               loadings.printStatus(componentId, c.name, c.totalMass,
                                    averageLoadings.excessMolecules(c.amountOfExcessMolecules, loadings), frameworkMass(),
                                    framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));
    ++componentId;
  }
  if (crossLinks.enabled()) std::print(stream, "Number of cross-links: {}\n", crossLinks.links.size());
  std::print(stream, "\n");

  stream << runningEnergies.printMC();

  std::print(stream, "\n");

  return stream.str();
}

std::string System::writeEquilibrationStatusReportMC(std::size_t currentCycle,
                                                     std::size_t numberOfProductionCycles) const
{
  std::ostringstream stream;

  std::print(stream, "Equilibration: Current cycle: {} out of {}\n", currentCycle, numberOfProductionCycles);
  std::print(stream, "========================================================================================================================\n\n");
  {
    const std::string progressLine = writeProgressLine(currentCycle, numberOfProductionCycles);
    if (!progressLine.empty()) std::print(stream, "{}\n", progressLine);
  }
  std::print(stream, "{}", writeMoveStatisticsSummary());

  std::print(stream, "{}\n", simulationBox.printStatus());
  std::print(stream, "Net charge: {:12.8f}\n", netCharge);
  std::print(stream, "{}", forceField.printCutOffAutoStatus());
  std::print(stream, "{}", writeCellListStatus());
  std::print(stream, "\n");

  for (std::size_t componentId = 0; const Component& c : components)
  {
    double occupancy = static_cast<double>(gcFractionalMoleculeIsActive(componentId));
    // a fixed lambda-bin (thermodynamic integration at constant lambda) may pin the pair- or
    // group-swap lambda instead of the grand-canonical one; report the pinned coordinate
    const PropertyLambdaProbabilityHistogram& histogram =
        c.fixedLambdaBin.has_value() ? c.fixedLambdaHistogram() : c.lambdaGC;
    double averageOccupancy = histogram.occupancy();
    double lambda = histogram.lambdaValue();

    if (histogram.computeDUdlambda)
    {
      std::print(stream, "component {} ({}) lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", componentId,
                 c.name, lambda, currentDUdlambda(lambda, histogram.dUdlambdaGroupId), occupancy, averageOccupancy);
    }
    else
    {
      std::print(stream, "component {} ({}) lambda: {: g} occupancy: {: g} ({:3f})\n", componentId, c.name, lambda,
                 occupancy, averageOccupancy);
    }
    std::print(stream, "    net charge: {:12.8f} [e]\n", netChargePerComponent[componentId]);
    ++componentId;
  }

  if (usesReactionConventionalCFCMC())
  {
    for (const Reaction& reaction : reactions.list)
    {
      const double lambda = reaction.currentLambda;
      if (reaction.isSerialRxCFC())
      {
        std::print(stream,
                   "reaction {:3d} lambda: {: g} dUdlambda: {: g} fractional side: {} "
                   "occupancy reactants: ({:3f}) products: ({:3f})\n",
                   reaction.id, lambda, reactionDUdlambda(reaction),
                   reaction.fractionalSideIsReactants ? "reactants" : "products", reaction.lambda.occupancy(),
                   reaction.lambdaProductSide.occupancy());
        continue;
      }
      const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
      const double averageOccupancy = histogram.occupancy();
      std::print(stream, "reaction {:3d} lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", reaction.id,
                 lambda, reactionDUdlambda(reaction), static_cast<double>(hasReactionFractionalMolecules()),
                 averageOccupancy);
    }
    std::print(stream, "\n");
  }

  std::print(stream, "Amount of molecules per component:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t componentId{0}; const Component& c : components)
  {
    std::print(stream, "{}",
               loadings.printStatus(componentId, c.name, c.totalMass,
                                    averageLoadings.excessMolecules(c.amountOfExcessMolecules, loadings), frameworkMass(),
                                    framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));
    ++componentId;
  }
  if (crossLinks.enabled()) std::print(stream, "Number of cross-links: {}\n", crossLinks.links.size());
  std::print(stream, "\n");

  stream << runningEnergies.printMC();

  std::print(stream, "\n");

  return stream.str();
}

std::tuple<double3, double3, double3> System::totalMomentumAndCenterOfMass() const
{
  double totalMass{};
  double3 momentum{};
  double3 weightedPosition{};
  for (const Molecule& molecule : moleculeData)
  {
    totalMass += molecule.mass;
    momentum += molecule.mass * molecule.velocity;
    weightedPosition += molecule.mass * molecule.centerOfMassPosition;
  }
  if (framework.has_value() && framework->hasMobileAtoms())
  {
    std::size_t rigidRank{};
    for (const FrameworkGroup& group : framework->groups)
    {
      if (!group.isRigidBody()) continue;
      if (rigidRank < frameworkGroupData.size())
      {
        totalMass += group.mass;
        momentum += group.mass * frameworkGroupData[rigidRank].velocity;
        weightedPosition += group.mass * frameworkGroupData[rigidRank].centerOfMassPosition;
      }
      ++rigidRank;
    }
    const std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
    const std::span<const AtomDynamics> frameworkDynamics = spanOfFrameworkDynamics();
    for (std::size_t i = 0; i < frameworkAtoms.size() && i < frameworkDynamics.size(); ++i)
    {
      if (!framework->isFlexibleAtom(i)) continue;
      const double mass = forceField.pseudoAtoms[static_cast<std::size_t>(frameworkAtoms[i].type)].mass;
      totalMass += mass;
      momentum += mass * frameworkDynamics[i].velocity;
      weightedPosition += mass * frameworkAtoms[i].position;
    }
  }
  if (!(totalMass > 0.0)) return {momentum, double3{}, double3{}};
  return {momentum, momentum / totalMass, weightedPosition / totalMass};
}

std::string System::writeEquilibrationStatusReportMD(std::size_t currentCycle, std::size_t numberOfProductionCycles) const
{
  std::ostringstream stream;

  double conv = Units::EnergyToKelvin;

  std::print(stream, "Equilibration: Current cycle: {} out of {}\n", currentCycle, numberOfProductionCycles);
  std::print(stream, "========================================================================================================================\n\n");
  {
    const std::string progressLine = writeProgressLine(currentCycle, numberOfProductionCycles);
    if (!progressLine.empty()) std::print(stream, "{}\n", progressLine);
  }

  std::print(stream, "{}\n", simulationBox.printStatus());
  // (of everything that moves: the molecules, and the flexible atoms and rigid groups of a mobile framework, as
  // the removal of the drift counts them; over the molecules alone a momentum-conserving run with a flexible
  // framework reported a drift it does not have)
  const auto [linear_momentum, com_velocity, com] = totalMomentumAndCenterOfMass();
  std::print(stream, "Linear momentum: {:12.8f} {:12.8f} {:12.8f}\n", linear_momentum.x, linear_momentum.y,
             linear_momentum.z);
  std::print(stream, "Center of mass velocity: {:12.8f} {:12.8f} {:12.8f}\n", com_velocity.x, com_velocity.y,
             com_velocity.z);
  std::print(stream, "Center of mass: {:12.8f} {:12.8f} {:12.8f}\n", com.x, com.y, com.z);
  std::print(stream, "Net charge: {:12.8f}\n", netCharge);
  std::print(stream, "\n");

  double translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
      moleculeData, spanOfMoleculeAtoms(), spanOfMoleculeDynamics(), components, framework, spanOfFrameworkAtoms(),
      spanOfFrameworkDynamics(), &forceField, spanOfGroupData(), spanOfFrameworkGroupData());
  const std::size_t freeTranslationalDegreesOfFreedom =
      translationalDegreesOfFreedom > translationalCenterOfMassConstraint
          ? translationalDegreesOfFreedom - translationalCenterOfMassConstraint
          : 0uz;
  double translationalTemperature =
      freeTranslationalDegreesOfFreedom > 0
          ? 2.0 * translationalKineticEnergy / (Units::KB * static_cast<double>(freeTranslationalDegreesOfFreedom))
          : 0.0;
  double rotationalKineticEnergy = Integrators::computeRotationalKineticEnergy(
      moleculeData, components, spanOfGroupData(), framework, spanOfFrameworkGroupData());
  double rotationalTemperature =
      rotationalDegreesOfFreedom > 0
          ? 2.0 * rotationalKineticEnergy / (Units::KB * static_cast<double>(rotationalDegreesOfFreedom))
          : 0.0;
  double overallTemperature =
      freeTranslationalDegreesOfFreedom + rotationalDegreesOfFreedom > 0
          ? 2.0 * (translationalKineticEnergy + rotationalKineticEnergy) /
                (Units::KB * static_cast<double>(freeTranslationalDegreesOfFreedom + rotationalDegreesOfFreedom))
          : 0.0;
  std::print(stream, "Temperature: {: .6e}\n", overallTemperature);
  std::print(stream, "Translational temperature: {: .6e}\n", translationalTemperature);
  std::print(stream, "Rotational temperature: {: .6e}\n\n", rotationalTemperature);

  std::print(stream, "Translational constraint degrees of freedom center of mass: {}\n",
             translationalCenterOfMassConstraint);
  std::print(stream, "Translational degrees of freedom molecules: {}\n", translationalDegreesOfFreedom);
  std::print(stream, "Total translational degrees of freedom molecules: {}\n", freeTranslationalDegreesOfFreedom);
  std::print(stream, "Rotational degrees of freedom molecules: {}\n\n", rotationalDegreesOfFreedom);

  std::print(stream, "Potential energy:   {: .6e}\n", conv * runningEnergies.potentialEnergy());
  std::print(stream, "Kinetic energy:     {: .6e}\n",
             conv * (runningEnergies.translationalKineticEnergy + runningEnergies.rotationalKineticEnergy));
  std::print(stream, "Nose-Hoover energy: {: .6e}\n", conv * runningEnergies.NoseHooverEnergy);
  std::print(stream, "Conserved energy:   {: .6e}\n", conv * runningEnergies.conservedEnergy());
  // (no relative drift against a reference of zero, an ideal gas at rest: 0 / 0 was printed as NaN)
  double drift = referenceEnergy != 0.0 ? std::abs((conservedEnergy - referenceEnergy) / referenceEnergy) : 0.0;
  std::print(stream, "Drift: {:.6e} Average drift: {:.6e}\n", drift,
             accumulatedDrift / static_cast<double>(std::max(currentCycle, 1uz)));
  if (polymerLinks.activated)
  {
    // the work of the force ramps (excluded from the drift): the change of the conserved energy at the reactions
    // (the terms that switch without a ramp) and over the ramps, per reaction event
    std::size_t reactions = 0;
    for (std::size_t count : polymerLinks.reactionCounts) reactions += count;
    std::print(stream,
               "Polymer ramp work:  {: .6e} ({: .6e} per reaction; at the reactions {: .6e}, over the ramps "
               "{: .6e}; excluded from the drift)\n",
               conv * polymerRampWork, conv * polymerRampWork / static_cast<double>(std::max(reactions, 1uz)),
               conv * polymerReactionJumps, conv * (polymerRampWork - polymerReactionJumps));
  }
  std::print(stream, "\n");

  std::print(stream, "\n");

  for (std::size_t componentId{0}; const Component& c : components)
  {
    double occupancy = static_cast<double>(gcFractionalMoleculeIsActive(componentId));
    // a fixed lambda-bin (thermodynamic integration at constant lambda) may pin the pair- or
    // group-swap lambda instead of the grand-canonical one; report the pinned coordinate
    const PropertyLambdaProbabilityHistogram& histogram =
        c.fixedLambdaBin.has_value() ? c.fixedLambdaHistogram() : c.lambdaGC;
    double averageOccupancy = histogram.occupancy();
    double lambda = histogram.lambdaValue();

    if (histogram.computeDUdlambda)
    {
      std::print(stream, "component {} ({}) lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", componentId,
                 c.name, lambda, currentDUdlambda(lambda, histogram.dUdlambdaGroupId), occupancy, averageOccupancy);
    }
    else
    {
      std::print(stream, "component {} ({}) lambda: {: g} occupancy: {: g} ({:3f})\n", componentId, c.name, lambda,
                 occupancy, averageOccupancy);
    }
    std::print(stream, "    net charge: {:12.8f} [e]\n", netChargePerComponent[componentId]);
    ++componentId;
  }

  if (usesReactionConventionalCFCMC())
  {
    for (const Reaction& reaction : reactions.list)
    {
      const double lambda = reaction.currentLambda;
      if (reaction.isSerialRxCFC())
      {
        std::print(stream,
                   "reaction {:3d} lambda: {: g} dUdlambda: {: g} fractional side: {} "
                   "occupancy reactants: ({:3f}) products: ({:3f})\n",
                   reaction.id, lambda, reactionDUdlambda(reaction),
                   reaction.fractionalSideIsReactants ? "reactants" : "products", reaction.lambda.occupancy(),
                   reaction.lambdaProductSide.occupancy());
        continue;
      }
      const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
      const double averageOccupancy = histogram.occupancy();
      std::print(stream, "reaction {:3d} lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", reaction.id,
                 lambda, reactionDUdlambda(reaction), static_cast<double>(hasReactionFractionalMolecules()),
                 averageOccupancy);
    }
    std::print(stream, "\n");
  }

  std::print(stream, "Amount of molecules per component:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  for (std::size_t componentId{0}; const Component& c : components)
  {
    std::print(stream, "{}",
               loadings.printStatus(componentId, c.name, c.totalMass,
                                    averageLoadings.excessMolecules(c.amountOfExcessMolecules, loadings), frameworkMass(),
                                    framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));
    ++componentId;
  }
  if (crossLinks.enabled()) std::print(stream, "Number of cross-links: {}\n", crossLinks.links.size());
  std::print(stream, "\n");

  return stream.str();
}

namespace
{
// one row of the compact move-statistics table, summed over the directions of a move
struct MoveSummaryRow
{
  double windowAttempts{};
  double windowAccepted{};
  double totalAttempts{};
  double totalAccepted{};
  double totalConstructed{};
  std::size_t allCounts{};
  std::string maxChange;
};

double sumDirections(double value) { return value; }
double sumDirections(const double3& value) { return value.x + value.y + value.z; }

std::string formatMaxChange(const MoveStatistics<double>& s, bool hasStep)
{
  return hasStep ? std::format("{:.4g}", s.maxChange) : std::string("-");
}

std::string formatMaxChange(const MoveStatistics<double3>& s, bool hasStep)
{
  if (!hasStep) return "-";
  // show only the directions that are in use (pinned or unused channels have no attempts)
  std::string text;
  for (std::size_t direction = 0; direction < 3; ++direction)
  {
    if (s.totalCounts[direction] > 0.0 || (text.empty() && direction == 2))
    {
      if (!text.empty()) text += ' ';
      text += std::format("{:.4g}", s.maxChange[direction]);
    }
  }
  return text.empty() ? std::format("{:.4g}", s.maxChange.x) : text;
}

template <typename T>
MoveSummaryRow makeRow(const MoveStatistics<T>& s)
{
  MoveSummaryRow row;
  row.windowAttempts = sumDirections(s.windowCounts());
  row.windowAccepted = sumDirections(s.windowAccepted());
  row.totalAttempts = sumDirections(s.totalCounts);
  row.totalAccepted = sumDirections(s.totalAccepted);
  row.totalConstructed = sumDirections(s.totalConstructed);
  row.allCounts = s.allCounts;
  const bool hasStep = s.optimize && sumDirections(s.lowerLimit) != sumDirections(s.upperLimit);
  row.maxChange = formatMaxChange(s, hasStep);
  return row;
}

void appendMoveRows(std::ostringstream& stream, const std::string& owner, const MCMoveStatistics& statistics,
                    const MCMoveCpuTime& cputime, std::chrono::duration<double> totalCpuTime)
{
  constexpr std::size_t warnAfterAttempts = 1000;
  for (std::size_t i = 0; i != statistics.stats.size(); ++i)
  {
    const MoveSummaryRow row = std::visit([](auto&& s) { return makeRow(s); }, statistics.stats[i]);
    if (row.allCounts == 0uz && row.totalAttempts == 0.0) continue;

    // Widom insertions are sampled, not accepted or rejected: no acceptance ratio exists
    const Move::Types moveType = static_cast<Move::Types>(i);
    const bool hasAcceptance =
        moveType != Move::Types::Widom && moveType != Move::Types::WidomCFCMC && moveType != Move::Types::WidomCBCFCMC;

    // (no NaN sentinel: the code is compiled with -ffast-math, which makes std::isnan unreliable)
    const auto acceptanceText = [hasAcceptance](double attempts, double accepted) -> std::string
    {
      if (!hasAcceptance || attempts <= 0.0) return "     -";
      return std::format("{:6.1f}", 100.0 * accepted / attempts);
    };
    const double cpuShare =
        totalCpuTime.count() > 0.0
            ? 100.0 * cputime.timingMap[i][std::to_underlying(Move::Timing::Total)].count() / totalCpuTime.count()
            : 0.0;

    const std::string windowAcceptanceText = acceptanceText(row.windowAttempts, row.windowAccepted);
    const std::string totalAcceptanceText = acceptanceText(row.totalAttempts, row.totalAccepted);

    std::print(stream, "    {:<26} {:<14} {:10.0f} {} | {:11.0f} {} | {:<20} | {:6.1f}", Move::moveNames[i], owner,
               row.windowAttempts, windowAcceptanceText, row.totalAttempts, totalAcceptanceText, row.maxChange,
               cpuShare);

    if (hasAcceptance && row.totalAttempts >= static_cast<double>(warnAfterAttempts) && row.totalAccepted == 0.0)
    {
      std::print(stream, "  <-- never accepted");
    }
    else if (row.totalAttempts >= static_cast<double>(warnAfterAttempts) && row.totalConstructed > 0.0 &&
             row.totalConstructed < 0.9 * row.totalAttempts)
    {
      // CBMC-type moves: trial growth failed for the missing fraction (never reached the Metropolis test)
      std::print(stream, "  ({:.0f} % constructed)", 100.0 * row.totalConstructed / row.totalAttempts);
    }
    std::print(stream, "\n");
  }
}

// The lambda coordinates of the Gibbs, ion-pair and group CFCMC moves the component drives, as sampled in
// System::samplePropertiesMC.
std::vector<std::pair<std::string, const PropertyLambdaProbabilityHistogram*>> sampledMoveLambdaHistograms(
    const System& system, std::size_t componentId)
{
  const Component& component = system.components[componentId];
  std::vector<std::pair<std::string, const PropertyLambdaProbabilityHistogram*>> histograms;
  if (component.usesGibbsConventionalCFCMC()) histograms.push_back({"GibbsCFCMC", &component.lambdaGibbs});
  if (system.componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCFCMC))
    histograms.push_back({"PairSwapCFCMC", &component.lambdaPairSwap});
  if (system.componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCBCFCMC))
    histograms.push_back({"PairSwapCBCFCMC", &component.lambdaPairSwapCB});
  if (system.componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCFCMC))
    histograms.push_back({"GroupSwapCFCMC", &component.lambdaGroupSwap});
  if (system.componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCBCFCMC))
    histograms.push_back({"GroupSwapCBCFCMC", &component.lambdaGroupSwapCB});
  return histograms;
}
}  // namespace

std::string System::writeMoveStatisticsSummary() const
{
  if (!printMoveStatistics) return {};

  // denominator of the CPU share: the system timings already aggregate the component moves (every component move
  // is booked in both), plus the time spent on property sampling and energy/pressure computation, which is
  // reported as one 'other' line below the table
  const std::chrono::duration<double> totalCpuTime = mc_moves_cputime.total();
  const std::chrono::duration<double> otherCpuTime =
      mc_moves_cputime.propertySampling + mc_moves_cputime.energyPressureComputation;

  std::ostringstream body;
  appendMoveRows(body, "system", mc_moves_statistics, mc_moves_cputime, totalCpuTime);
  for (const Component& component : components)
  {
    appendMoveRows(body, component.name, component.mc_moves_statistics, component.mc_moves_cputime, totalCpuTime);
  }

  // start the next 'since last report' window
  for (const auto& stat : mc_moves_statistics.stats)
  {
    std::visit([](auto&& s) { s.markReported(); }, stat);
  }
  for (const Component& component : components)
  {
    for (const auto& stat : component.mc_moves_statistics.stats)
    {
      std::visit([](auto&& s) { s.markReported(); }, stat);
    }
  }

  if (body.str().empty()) return {};

  std::ostringstream stream;
  std::print(stream, "{:<46}{:>17} | {:^18} | {:20} | {:>6}\n", "Move statistics", "since last report", "cumulative",
             "", "CPU");
  std::print(stream, "    {:<26} {:<14} {:>10} {:>6} | {:>11} {:>6} | {:<20} | {:>6}\n", "move", "component",
             "attempts", "acc.%", "attempts", "acc.%", "max-change", "[%]");
  std::print(stream, "    {:-<112}\n", "");
  std::print(stream, "{}", body.str());
  if (totalCpuTime.count() > 0.0)
  {
    std::print(stream, "    {:<41} {:>10} {:>6} | {:>11} {:>6} | {:<20} | {:6.1f}\n",
               "property sampling, energy/pressure", "", "", "", "", "",
               100.0 * otherCpuTime.count() / totalCpuTime.count());
  }
  std::print(stream, "\n");
  return stream.str();
}

std::string System::writeProgressLine(std::size_t currentCycle, std::size_t numberOfCycles) const
{
  const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
  std::string text;

  if (previousStatusReport.has_value() && currentCycle > previousStatusReport->first)
  {
    const double elapsedSeconds = std::chrono::duration<double>(now - previousStatusReport->second).count();
    const double cycles = static_cast<double>(currentCycle - previousStatusReport->first);
    if (elapsedSeconds > 0.0)
    {
      const double rate = cycles / elapsedSeconds;
      const double remainingSeconds =
          currentCycle < numberOfCycles ? static_cast<double>(numberOfCycles - currentCycle) / rate : 0.0;
      const auto hms = [](double seconds)
      {
        const std::size_t total = static_cast<std::size_t>(std::llround(seconds));
        return std::format("{:02d}:{:02d}:{:02d}", total / 3600uz, (total / 60uz) % 60uz, total % 60uz);
      };
      text = std::format("Progress: {:.2f} s since last report, {:.3g} cycles/s, estimated time to end of stage {}\n",
                         elapsedSeconds, rate, hms(remainingSeconds));
    }
  }

  previousStatusReport = std::make_pair(currentCycle, now);
  return text;
}

void System::writeSampledPropertiesMC(std::size_t systemId, std::size_t currentCycle)
{
  if (propertyConventionalRadialDistributionFunction.has_value())
  {
    propertyConventionalRadialDistributionFunction->writeOutput(forceField, systemId, simulationBox.volume,
                                                                totalNumberOfPseudoAtoms, currentCycle);
  }
  if (propertyRadialDistributionFunction.has_value())
  {
    propertyRadialDistributionFunction->writeOutput(forceField, systemId, simulationBox.volume,
                                                    totalNumberOfPseudoAtoms, currentCycle);
  }
  if (propertyDensityGrid.has_value())
  {
    // the framework atoms as they are now: those of the framework are those of the start, which a flexible one left
    propertyDensityGrid->writeOutput(systemId, simulationBox, forceField, framework, components, currentCycle,
                                     spanOfFrameworkAtoms());
  }
  if (averageEnergyHistogram.has_value())
  {
    averageEnergyHistogram->writeOutput(systemId, currentCycle);
  }
  if (averageNumberOfMoleculesHistogram.has_value())
  {
    averageNumberOfMoleculesHistogram->writeOutput(systemId, components, currentCycle);
  }
  if (propertyMoleculeProperties.has_value())
  {
    propertyMoleculeProperties->writeOutput(systemId, components, currentCycle);
  }
  if (propertyEndToEndACF.has_value())
  {
    propertyEndToEndACF->writeOutput(systemId, components, currentCycle);
  }
  if (propertyMoleculeShape.has_value())
  {
    propertyMoleculeShape->writeOutput(systemId, components, currentCycle);
  }
  if (propertyMoleculeBackbone.has_value())
  {
    propertyMoleculeBackbone->writeOutput(systemId, components, currentCycle);
  }
  // sampled every cycle in Monte Carlo as well, and written only by the molecular-dynamics drivers
  if (propertyMSD.has_value())
  {
    propertyMSD->writeOutput(systemId, components, currentCycle);
  }
}

void System::writePropertiesEvolution(std::size_t systemId, std::size_t absoluteCurrentCycle, bool lastWrite)
{
  if (propertyNumberOfMoleculesEvolution.has_value())
  {
    propertyNumberOfMoleculesEvolution->writeOutput(systemId, absoluteCurrentCycle, lastWrite);
  }
  if (propertyVolumeEvolution.has_value())
  {
    propertyVolumeEvolution->writeOutput(systemId, absoluteCurrentCycle, lastWrite);
  }
  if (propertyConservedEnergyEvolution.has_value())
  {
    propertyConservedEnergyEvolution->writeOutput(systemId, absoluteCurrentCycle, lastWrite);
  }
}

std::string System::writeProductionStatusReportMC(const std::string& statusLine,
                                                  std::optional<std::pair<std::size_t, std::size_t>> progress) const
{
  std::ostringstream stream;

  std::print(stream, "{}", statusLine);
  std::print(stream, "========================================================================================================================\n\n");
  if (progress.has_value())
  {
    const std::string progressLine = writeProgressLine(progress->first, progress->second);
    if (!progressLine.empty()) std::print(stream, "{}\n", progressLine);
  }
  std::print(stream, "{}", writeMoveStatisticsSummary());

  auto [simulation_box, average_simulation_box] = averageSimulationBox.average();
  std::print(stream, "{}\n", simulationBox.printStatus(simulation_box, average_simulation_box));

  std::print(stream, "Net charge: {:12.8f}\n", netCharge);
  std::print(stream, "{}", forceField.printCutOffAutoStatus());
  std::print(stream, "{}", writeCellListStatus());
  std::print(stream, "\n");

  for (std::size_t componentId{0}; const Component& c : components)
  {
    double occupancy = static_cast<double>(gcFractionalMoleculeIsActive(componentId));
    // a fixed lambda-bin (thermodynamic integration at constant lambda) may pin the pair- or
    // group-swap lambda instead of the grand-canonical one; report the pinned coordinate
    const PropertyLambdaProbabilityHistogram& histogram =
        c.fixedLambdaBin.has_value() ? c.fixedLambdaHistogram() : c.lambdaGC;
    double averageOccupancy = histogram.occupancy();
    double lambda = histogram.lambdaValue();

    if (histogram.computeDUdlambda)
    {
      std::print(stream, "component {} ({}) lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", componentId,
                 c.name, lambda, currentDUdlambda(lambda, histogram.dUdlambdaGroupId), occupancy, averageOccupancy);
    }
    else
    {
      std::print(stream, "component {} ({}) lambda: {: g} occupancy: {: g} ({:3f})\n", componentId, c.name, lambda,
                 occupancy, averageOccupancy);
    }
    std::print(stream, "    net charge: {:12.8f} [e]\n", netChargePerComponent[componentId]);
    ++componentId;
  }

  if (usesReactionConventionalCFCMC())
  {
    for (const Reaction& reaction : reactions.list)
    {
      const double lambda = reaction.currentLambda;
      if (reaction.isSerialRxCFC())
      {
        std::print(stream,
                   "reaction {:3d} lambda: {: g} dUdlambda: {: g} fractional side: {} "
                   "occupancy reactants: ({:3f}) products: ({:3f})\n",
                   reaction.id, lambda, reactionDUdlambda(reaction),
                   reaction.fractionalSideIsReactants ? "reactants" : "products", reaction.lambda.occupancy(),
                   reaction.lambdaProductSide.occupancy());
        continue;
      }
      const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
      const double averageOccupancy = histogram.occupancy();
      std::print(stream, "reaction {:3d} lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", reaction.id,
                 lambda, reactionDUdlambda(reaction), static_cast<double>(hasReactionFractionalMolecules()),
                 averageOccupancy);
    }
    std::print(stream, "\n");
  }

  std::print(stream, "Amount of molecules per component:\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  std::pair<LoadingData, LoadingData> loadingData = averageLoadings.average();
  for (std::size_t componentId{0}; const Component& c : components)
  {
    std::print(stream, "{}",
               loadings.printStatus(componentId, c.name, c.totalMass,
                                    averageLoadings.excessMolecules(c.amountOfExcessMolecules, loadingData.first),
                                    loadingData.first, loadingData.second, frameworkMass(),
                                    framework.transform([](const Framework& f) { return f.numberOfUnitCells; }),
                                    averageLoadings.averageMoleFraction(componentId),
                                    averageLoadings.excessMolecules(c.amountOfExcessMolecules, loadings),
                                    averageLoadings.averageExcessLoadingNumberOfMolecules(
                                        componentId, c.amountOfExcessMolecules)));
    ++componentId;
  }
  if (crossLinks.enabled()) std::print(stream, "Number of cross-links: {}\n", crossLinks.links.size());
  std::print(stream, "\n");
  double conv = Units::EnergyToKelvin;

  if (!(framework.has_value() && framework->rigid))
  {
    if (usesMBX())
    {
      std::print(stream, "Pressure estimator: {}.\n", mbxPressureEstimator());
    }
    std::pair<PressureData, PressureData> average_pressure = averagePressure.average();

    switch (Units::unitSystem)
    {
      case Units::System::RASPA:
      {
        if (!usesIsotropicMBXPressure())
        {
          double3x3 pressureTensor =
              1e-5 * Units::PressureConversionFactor * average_pressure.first.totalPressureTensor;
          double3x3 pressureTensorError =
              1e-5 * Units::PressureConversionFactor * average_pressure.second.totalPressureTensor;
          std::print(stream, "Average pressure tensor: \n");
          std::print(stream,
                     "-------------------------------------------------------------------------------------------------"
                     "-----------------------\n");
          std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [bar]\n", pressureTensor.ax,
                     pressureTensor.bx, pressureTensor.cx, pressureTensorError.ax, pressureTensorError.bx,
                     pressureTensorError.cx);
          std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [bar]\n", pressureTensor.ay,
                     pressureTensor.by, pressureTensor.cy, pressureTensorError.ay, pressureTensorError.by,
                     pressureTensorError.cy);
          std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [bar]\n", pressureTensor.az,
                     pressureTensor.bz, pressureTensor.cz, pressureTensorError.az, pressureTensorError.bz,
                     pressureTensorError.cz);
        }
        std::print(stream, "Ideal-gas pressure:  {: .6e} +/ {:.6e} [bar]\n",
                   1e-5 * Units::PressureConversionFactor * average_pressure.first.idealGasPressure,
                   1e-5 * Units::PressureConversionFactor * average_pressure.second.idealGasPressure);
        std::print(stream, "Excess pressure:     {: .6e} +/ {:.6e} [bar]\n",
                   1e-5 * Units::PressureConversionFactor * average_pressure.first.excessPressure,
                   1e-5 * Units::PressureConversionFactor * average_pressure.second.excessPressure);
        std::print(stream, "Pressure:            {: .6e} +/ {:.6e} [bar]\n\n",
                   1e-5 * Units::PressureConversionFactor * average_pressure.first.totalPressure,
                   1e-5 * Units::PressureConversionFactor * average_pressure.second.totalPressure);
      }
      break;
      case Units::System::ReducedUnits:
      {
        if (!usesIsotropicMBXPressure())
        {
          double3x3 pressureTensor = average_pressure.first.totalPressureTensor;
          double3x3 pressureTensorError = average_pressure.second.totalPressureTensor;
          std::print(stream, "Average pressure tensor: \n");
          std::print(stream,
                     "-------------------------------------------------------------------------------------------------"
                     "-----------------------\n");
          std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [{}]\n", pressureTensor.ax,
                     pressureTensor.bx, pressureTensor.cx, pressureTensorError.ax, pressureTensorError.bx,
                     pressureTensorError.cx, Units::unitOfPressureString);
          std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [{}]\n", pressureTensor.ay,
                     pressureTensor.by, pressureTensor.cy, pressureTensorError.ay, pressureTensorError.by,
                     pressureTensorError.cy, Units::unitOfPressureString);
          std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [{}]\n", pressureTensor.az,
                     pressureTensor.bz, pressureTensor.cz, pressureTensorError.az, pressureTensorError.bz,
                     pressureTensorError.cz, Units::unitOfPressureString);
        }
        std::print(stream, "Ideal-gas pressure:  {: .6e} +/ {:.6e} [{}]\n", average_pressure.first.idealGasPressure,
                   average_pressure.second.idealGasPressure, Units::unitOfPressureString);
        std::print(stream, "Excess pressure:     {: .6e} +/ {:.6e} [{}]\n", average_pressure.first.excessPressure,
                   average_pressure.second.excessPressure, Units::unitOfPressureString);
        std::print(stream, "Pressure:            {: .6e} +/ {:.6e} [{}]\n\n", average_pressure.first.totalPressure,
                   average_pressure.second.totalPressure, Units::unitOfPressureString);
      }
      break;
    }
  }

  std::pair<EnergyStatus, EnergyStatus> energyData = averageEnergies.average();
  std::print(stream, "Total potential energy{}  {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString, conv * currentEnergyStatus.totalEnergy.energy,
             conv * energyData.first.totalEnergy.energy, conv * energyData.second.totalEnergy.energy,
             Units::displayedUnitOfEnergyString);
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "ExternalField-molecule\n");
  std::print(stream, "    Van der Waals{}       {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString,
             conv * currentEnergyStatus.externalFieldMoleculeEnergy.VanDerWaals.energy,
             conv * energyData.first.externalFieldMoleculeEnergy.VanDerWaals.energy,
             conv * energyData.second.externalFieldMoleculeEnergy.VanDerWaals.energy,
             Units::displayedUnitOfEnergyString);
  std::print(stream, "Framework-molecule\n");
  std::print(stream, "    Van der Waals{}       {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString,
             conv * currentEnergyStatus.frameworkMoleculeEnergy.VanDerWaals.energy,
             conv * energyData.first.frameworkMoleculeEnergy.VanDerWaals.energy,
             conv * energyData.second.frameworkMoleculeEnergy.VanDerWaals.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Van der Waals (Tail){}{: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString,
             conv * currentEnergyStatus.frameworkMoleculeEnergy.VanDerWaalsTailCorrection.energy,
             conv * energyData.first.frameworkMoleculeEnergy.VanDerWaalsTailCorrection.energy,
             conv * energyData.second.frameworkMoleculeEnergy.VanDerWaalsTailCorrection.energy,
             Units::displayedUnitOfEnergyString);
  std::print(stream, "    Coulombic Real{}      {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString,
             conv * currentEnergyStatus.frameworkMoleculeEnergy.CoulombicReal.energy,
             conv * energyData.first.frameworkMoleculeEnergy.CoulombicReal.energy,
             conv * energyData.second.frameworkMoleculeEnergy.CoulombicReal.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Coulombic Fourier{}   {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString,
             conv * currentEnergyStatus.frameworkMoleculeEnergy.CoulombicFourier.energy,
             conv * energyData.first.frameworkMoleculeEnergy.CoulombicFourier.energy,
             conv * energyData.second.frameworkMoleculeEnergy.CoulombicFourier.energy,
             Units::displayedUnitOfEnergyString);
  std::print(stream, "Molecule-molecule\n");
  std::print(stream, "    Van der Waals{}       {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString, conv * currentEnergyStatus.interEnergy.VanDerWaals.energy,
             conv * energyData.first.interEnergy.VanDerWaals.energy,
             conv * energyData.second.interEnergy.VanDerWaals.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Van der Waals (Tail){}{: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString,
             conv * currentEnergyStatus.interEnergy.VanDerWaalsTailCorrection.energy,
             conv * energyData.first.interEnergy.VanDerWaalsTailCorrection.energy,
             conv * energyData.second.interEnergy.VanDerWaalsTailCorrection.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Coulombic Real{}      {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString, conv * currentEnergyStatus.interEnergy.CoulombicReal.energy,
             conv * energyData.first.interEnergy.CoulombicReal.energy,
             conv * energyData.second.interEnergy.CoulombicReal.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Coulombic Fourier{}   {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString,
             conv * currentEnergyStatus.interEnergy.CoulombicFourier.energy,
             conv * energyData.first.interEnergy.CoulombicFourier.energy,
             conv * energyData.second.interEnergy.CoulombicFourier.energy, Units::displayedUnitOfEnergyString);
  std::print(stream, "    Molecule Intra{}      {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString, conv * currentEnergyStatus.intraEnergy.total().energy,
             conv * energyData.first.intraEnergy.total().energy, conv * energyData.second.intraEnergy.total().energy,
             Units::displayedUnitOfEnergyString);
  std::print(stream, "Polarization energy{}     {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString, conv * currentEnergyStatus.polarizationEnergy.energy,
             conv * energyData.first.polarizationEnergy.energy, conv * energyData.second.polarizationEnergy.energy,
             Units::displayedUnitOfEnergyString);
  std::print(stream, "Cross-link energy{}       {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString, conv * currentEnergyStatus.crossLinkEnergy.energy,
             conv * energyData.first.crossLinkEnergy.energy, conv * energyData.second.crossLinkEnergy.energy,
             Units::displayedUnitOfEnergyString);
  std::print(stream, "Framework energy{}        {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
             Units::displayedUnitOfEnergyConversionString, conv * currentEnergyStatus.frameworkEnergy.energy,
             conv * energyData.first.frameworkEnergy.energy, conv * energyData.second.frameworkEnergy.energy,
             Units::displayedUnitOfEnergyString);
  // (part of the total above: without this line the terms did not add up to it)
  if (usesMBX())
  {
    std::print(stream, "MBX energy{}              {: .6e} ({: .6e} +/- {:.6e}) [{}]\n",
               Units::displayedUnitOfEnergyConversionString, conv * currentEnergyStatus.mbxEnergy.energy,
               conv * energyData.first.mbxEnergy.energy, conv * energyData.second.mbxEnergy.energy,
               Units::displayedUnitOfEnergyString);
  }

  std::print(stream, "\n");

  return stream.str();
}

std::string System::writeProductionStatusReportMD(std::size_t currentCycle, std::size_t numberOfProductionCycles) const
{
  std::ostringstream stream;

  double conv = Units::EnergyToKelvin;

  std::print(stream, "Current cycle: {} out of {}\n", currentCycle, numberOfProductionCycles);
  std::print(stream, "========================================================================================================================\n\n");
  {
    const std::string progressLine = writeProgressLine(currentCycle, numberOfProductionCycles);
    if (!progressLine.empty()) std::print(stream, "{}\n", progressLine);
  }

  std::pair<SimulationBox, SimulationBox> simulationBoxData = averageSimulationBox.average();
  std::print(stream, "{}", simulationBox.printStatus(simulationBoxData.first, simulationBoxData.second));
  std::print(stream, "\n");

  // (of everything that moves: the molecules, and the flexible atoms and rigid groups of a mobile framework, as
  // the removal of the drift counts them; over the molecules alone a momentum-conserving run with a flexible
  // framework reported a drift it does not have)
  const auto [linear_momentum, com_velocity, com] = totalMomentumAndCenterOfMass();
  std::print(stream, "Linear momentum: {:12.8f} {:12.8f} {:12.8f}\n", linear_momentum.x, linear_momentum.y,
             linear_momentum.z);
  std::print(stream, "Center of mass velocity: {:12.8f} {:12.8f} {:12.8f}\n", com_velocity.x, com_velocity.y,
             com_velocity.z);
  std::print(stream, "Center of mass: {:12.8f} {:12.8f} {:12.8f}\n", com.x, com.y, com.z);
  std::print(stream, "Net charge: {:12.8f}\n", netCharge);
  std::print(stream, "Time run: {:g} [ps]  {:g} [ns]\n\n", static_cast<double>(currentCycle) * timeStep,
             static_cast<double>(currentCycle) * timeStep / 1000.0);

  double translational_kinetic_energy = Integrators::computeTranslationalKineticEnergy(
      moleculeData, spanOfMoleculeAtoms(), spanOfMoleculeDynamics(), components, framework, spanOfFrameworkAtoms(),
      spanOfFrameworkDynamics(), &forceField, spanOfGroupData(), spanOfFrameworkGroupData());
  const std::size_t free_translational_degrees_of_freedom =
      translationalDegreesOfFreedom > translationalCenterOfMassConstraint
          ? translationalDegreesOfFreedom - translationalCenterOfMassConstraint
          : 0uz;
  double translational_temperature = free_translational_degrees_of_freedom > 0
                                         ? 2.0 * translational_kinetic_energy /
                                               (Units::KB * static_cast<double>(free_translational_degrees_of_freedom))
                                         : 0.0;
  double rotational_kinetic_energy = Integrators::computeRotationalKineticEnergy(
      moleculeData, components, spanOfGroupData(), framework, spanOfFrameworkGroupData());
  double rotational_temperature =
      rotationalDegreesOfFreedom > 0
          ? 2.0 * rotational_kinetic_energy / (Units::KB * static_cast<double>(rotationalDegreesOfFreedom))
          : 0.0;
  double overall_temperature =
      free_translational_degrees_of_freedom + rotationalDegreesOfFreedom > 0
          ? 2.0 * (translational_kinetic_energy + rotational_kinetic_energy) /
                (Units::KB * static_cast<double>(free_translational_degrees_of_freedom + rotationalDegreesOfFreedom))
          : 0.0;
  std::pair<double, double> average_temperature = averageTemperature.average();
  std::pair<double, double> average_translational_temperature = averageTranslationalTemperature.average();
  std::pair<double, double> average_rotational_temperature = averageRotationalTemperature.average();

  std::print(stream, "Temperature: {: .6e} ({: .6e} +/- {:.6e})\n", overall_temperature, average_temperature.first,
             average_temperature.second);
  std::print(stream, "Translational temperature: {: .6e} ({: .6e} +/- {:.6e})\n", translational_temperature,
             average_translational_temperature.first, average_translational_temperature.second);
  std::print(stream, "Rotational temperature: {: .6e} ({: .6e} +/- {:.6e})\n\n", rotational_temperature,
             average_rotational_temperature.first, average_rotational_temperature.second);

  std::print(stream, "Translational constraint degrees of freedom center of mass: {}\n",
             translationalCenterOfMassConstraint);
  std::print(stream, "Translational degrees of freedom molecules: {}\n", translationalDegreesOfFreedom);
  std::print(stream, "Total translational degrees of freedom molecules: {}\n", free_translational_degrees_of_freedom);
  std::print(stream, "Rotational degrees of freedom molecules: {}\n\n", rotationalDegreesOfFreedom);

  std::print(stream, "Potential energy:   {: .6e}\n", conv * runningEnergies.potentialEnergy());
  std::print(stream, "Kinetic energy:     {: .6e}\n",
             conv * (runningEnergies.translationalKineticEnergy + runningEnergies.rotationalKineticEnergy));
  std::print(stream, "Nose-Hoover energy: {: .6e}\n", conv * runningEnergies.NoseHooverEnergy);
  std::print(stream, "Conserved energy:   {: .6e}\n", conv * runningEnergies.conservedEnergy());
  // (no relative drift against a reference of zero, an ideal gas at rest: 0 / 0 was printed as NaN)
  double drift = referenceEnergy != 0.0 ? std::abs((conservedEnergy - referenceEnergy) / referenceEnergy) : 0.0;
  std::print(stream, "Drift: {:.6e} Average drift: {:.6e}\n", drift,
             accumulatedDrift / static_cast<double>(std::max(currentCycle, 1uz)));
  if (polymerLinks.activated)
  {
    // the work of the force ramps (excluded from the drift): the change of the conserved energy at the reactions
    // (the terms that switch without a ramp) and over the ramps, per reaction event
    std::size_t reactions = 0;
    for (std::size_t count : polymerLinks.reactionCounts) reactions += count;
    std::print(stream,
               "Polymer ramp work:  {: .6e} ({: .6e} per reaction; at the reactions {: .6e}, over the ramps "
               "{: .6e}; excluded from the drift)\n",
               conv * polymerRampWork, conv * polymerRampWork / static_cast<double>(std::max(reactions, 1uz)),
               conv * polymerReactionJumps, conv * (polymerRampWork - polymerReactionJumps));
  }
  std::print(stream, "\n");

  std::pair<EnergyStatus, EnergyStatus> energyData = averageEnergies.average();
  std::print(stream, "Total potential energy:   {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.totalEnergy.energy, conv * energyData.first.totalEnergy.energy,
             conv * energyData.second.totalEnergy.energy);
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  std::print(stream, "ExternalField-molecule\n");
  std::print(stream, "    Van der Waals:        {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.externalFieldMoleculeEnergy.VanDerWaals.energy,
             conv * energyData.first.externalFieldMoleculeEnergy.VanDerWaals.energy,
             conv * energyData.second.externalFieldMoleculeEnergy.VanDerWaals.energy);
  std::print(stream, "Framework-molecule\n");
  std::print(stream, "    Van der Waals:        {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.frameworkMoleculeEnergy.VanDerWaals.energy,
             conv * energyData.first.frameworkMoleculeEnergy.VanDerWaals.energy,
             conv * energyData.second.frameworkMoleculeEnergy.VanDerWaals.energy);
  std::print(stream, "    Van der Waals (Tail): {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.frameworkMoleculeEnergy.VanDerWaalsTailCorrection.energy,
             conv * energyData.first.frameworkMoleculeEnergy.VanDerWaalsTailCorrection.energy,
             conv * energyData.second.frameworkMoleculeEnergy.VanDerWaalsTailCorrection.energy);
  std::print(stream, "    Coulombic Real:       {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.frameworkMoleculeEnergy.CoulombicReal.energy,
             conv * energyData.first.frameworkMoleculeEnergy.CoulombicReal.energy,
             conv * energyData.second.frameworkMoleculeEnergy.CoulombicReal.energy);
  std::print(stream, "    Coulombic Fourier:    {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.frameworkMoleculeEnergy.CoulombicFourier.energy,
             conv * energyData.first.frameworkMoleculeEnergy.CoulombicFourier.energy,
             conv * energyData.second.frameworkMoleculeEnergy.CoulombicFourier.energy);
  std::print(stream, "Molecule-molecule\n");
  std::print(stream, "    Van der Waals:        {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.interEnergy.VanDerWaals.energy,
             conv * energyData.first.interEnergy.VanDerWaals.energy,
             conv * energyData.second.interEnergy.VanDerWaals.energy);
  std::print(stream, "    Van der Waals (Tail): {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.interEnergy.VanDerWaalsTailCorrection.energy,
             conv * energyData.first.interEnergy.VanDerWaalsTailCorrection.energy,
             conv * energyData.second.interEnergy.VanDerWaalsTailCorrection.energy);
  std::print(stream, "    Coulombic Real:       {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.interEnergy.CoulombicReal.energy,
             conv * energyData.first.interEnergy.CoulombicReal.energy,
             conv * energyData.second.interEnergy.CoulombicReal.energy);
  std::print(stream, "    Coulombic Fourier:    {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.interEnergy.CoulombicFourier.energy,
             conv * energyData.first.interEnergy.CoulombicFourier.energy,
             conv * energyData.second.interEnergy.CoulombicFourier.energy);
  std::print(stream, "    Molecule Intra:       {: .6e} ({: .6e} +/- {:.6e}) [K]\n",
             conv * currentEnergyStatus.intraEnergy.total().energy, conv * energyData.first.intraEnergy.total().energy,
             conv * energyData.second.intraEnergy.total().energy);

  std::print(stream, "\n");
  for (std::size_t componentId = 0; const Component& c : components)
  {
    double occupancy = static_cast<double>(gcFractionalMoleculeIsActive(componentId));
    // a fixed lambda-bin (thermodynamic integration at constant lambda) may pin the pair- or
    // group-swap lambda instead of the grand-canonical one; report the pinned coordinate
    const PropertyLambdaProbabilityHistogram& histogram =
        c.fixedLambdaBin.has_value() ? c.fixedLambdaHistogram() : c.lambdaGC;
    double averageOccupancy = histogram.occupancy();
    double lambda = histogram.lambdaValue();

    if (histogram.computeDUdlambda)
    {
      std::print(stream, "component {} ({}) lambda: {: g} dUdlambda: {: g} occupancy: {: g} ({:3f})\n", componentId,
                 c.name, lambda, currentDUdlambda(lambda, histogram.dUdlambdaGroupId), occupancy, averageOccupancy);
    }
    else
    {
      std::print(stream, "component {} ({}) lambda: {: g} occupancy: {: g} ({:3f})\n", componentId, c.name, lambda,
                 occupancy, averageOccupancy);
    }
    std::print(stream, "    net charge: {:12.8f} [e]\n", netChargePerComponent[componentId]);
    ++componentId;
  }
  std::print(stream, "\n");

  std::print(stream, "Amount of molecules per component :\n");
  std::print(stream, "------------------------------------------------------------------------------------------------------------------------\n");
  std::pair<LoadingData, LoadingData> loadingData = averageLoadings.average();
  for (std::size_t componentId{0}; const Component& c : components)
  {
    std::print(stream, "{}",
               loadings.printStatus(componentId, c.name, c.totalMass,
                                    averageLoadings.excessMolecules(c.amountOfExcessMolecules, loadingData.first),
                                    loadingData.first, loadingData.second, frameworkMass(),
                                    framework.transform([](const Framework& f) { return f.numberOfUnitCells; }),
                                    averageLoadings.averageMoleFraction(componentId),
                                    averageLoadings.excessMolecules(c.amountOfExcessMolecules, loadings),
                                    averageLoadings.averageExcessLoadingNumberOfMolecules(
                                        componentId, c.amountOfExcessMolecules)));
    ++componentId;
  }
  if (crossLinks.enabled()) std::print(stream, "Number of cross-links: {}\n", crossLinks.links.size());
  std::print(stream, "\n");

  std::pair<PressureData, PressureData> average_pressure = averagePressure.average();

  if (!usesIsotropicMBXPressure())
  {
    double3x3 pressureTensor = 1e-5 * Units::PressureConversionFactor * average_pressure.first.totalPressureTensor;
    double3x3 pressureTensorError =
        1e-5 * Units::PressureConversionFactor * average_pressure.second.totalPressureTensor;

    std::print(stream, "Average pressure tensor: \n");
    std::print(stream,
               "-------------------------------------------------------------------------------------------------------"
               "-----------------\n");
    std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [bar]\n", pressureTensor.ax, pressureTensor.bx,
               pressureTensor.cx, pressureTensorError.ax, pressureTensorError.bx, pressureTensorError.cx);
    std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [bar]\n", pressureTensor.ay, pressureTensor.by,
               pressureTensor.cy, pressureTensorError.ay, pressureTensorError.by, pressureTensorError.cy);
    std::print(stream, "{: .4e} {: .4e} {: .4e} +/- {:.4e} {:.4e} {:.4e} [bar]\n", pressureTensor.az, pressureTensor.bz,
               pressureTensor.cz, pressureTensorError.az, pressureTensorError.bz, pressureTensorError.cz);
  }

  std::print(stream, "Ideal-gas pressure:  {: .6e} +/ {:.6e} [bar]\n",
             1e-5 * Units::PressureConversionFactor * average_pressure.first.idealGasPressure,
             1e-5 * Units::PressureConversionFactor * average_pressure.second.idealGasPressure);
  std::print(stream, "Excess pressure:     {: .6e} +/ {:.6e} [bar]\n",
             1e-5 * Units::PressureConversionFactor * average_pressure.first.excessPressure,
             1e-5 * Units::PressureConversionFactor * average_pressure.second.excessPressure);
  std::print(stream, "Pressure:            {: .6e} +/ {:.6e} [bar]\n\n",
             1e-5 * Units::PressureConversionFactor * average_pressure.first.totalPressure,
             1e-5 * Units::PressureConversionFactor * average_pressure.second.totalPressure);

  return stream.str();
}

std::string System::writeSystemStatus() const
{
  std::ostringstream stream;

  std::print(stream, "System definitions\n");
  std::print(stream, "========================================================================================================================\n\n");

  std::print(stream, "Temperature:          {} [{}]\n", temperature, Units::unitOfTemperatureString);
  std::print(stream, "Beta:                 {} [-]\n", beta);
  std::print(stream, "Pressure:             {} [{}]\n", pressure * Units::PressureConversionFactor,
             Units::unitOfPressureString);
  const CellMinimizationLayout cellLayout = makeCellMinimizationLayout(cellMinimizationType, monoclinicAngleType);
  std::print(stream, "Cell minimization:    {}", cellLayout.name());
  if (cellLayout.isCompatibilityAlias())
  {
    std::print(stream, " (symmetric-strain compatibility alias for {})",
               cellMinimizationType == CellMinimizationType::RegularUpperTriangle ? "Regular" : "Monoclinic");
  }
  std::print(stream, "\n");
  if (cellMinimizationType == CellMinimizationType::Monoclinic ||
      cellMinimizationType == CellMinimizationType::MonoclinicUpperTriangle)
  {
    std::print(stream, "Monoclinic angle:     {}\n", monoclinicAngleTypeName(monoclinicAngleType));
  }
  std::print(stream, "Helium void fraction: {} [-]\n\n", heliumVoidFraction);

  stream << simulationBox.printStatus();
  std::print(stream, "\n\n\n");

  stream << writeMBXStatus();

  std::print(stream, "Property measurement settings\n");
  std::print(stream, "========================================================================================================================\n\n");
  if (averageEnergyHistogram.has_value())
  {
    stream << averageEnergyHistogram->printSettings();
  }
  if (propertyMoleculeProperties.has_value())
  {
    stream << propertyMoleculeProperties->printSettings();
  }
  if (propertyMoleculeShape.has_value())
  {
    stream << propertyMoleculeShape->printSettings();
  }
  if (propertyMoleculeBackbone.has_value())
  {
    stream << propertyMoleculeBackbone->printSettings();
  }
  if (propertyEndToEndACF.has_value())
  {
    stream << propertyEndToEndACF->printSettings();
  }
  std::print(stream, "\n\n\n");

  return stream.str();
}

nlohmann::json System::jsonMBXMCExecution() const
{
  nlohmann::json result = {{"MBXMCInputOverrides", mbxMCAcceleration.requested},
          {"MBXGPUWaterPairTensorReuse", mbxMCAcceleration.gpuWaterPairTensorReuse},
          {"MBXGPUWaterPermanentPairReuse", mbxMCAcceleration.gpuWaterPermanentPairReuse},
          {"MBXWaterOneBodyDA", mbxMCAcceleration.waterOneBodyDA},
          {"MBXWaterCBMCSharedNeighbors", mbxMCAcceleration.waterCBMCSharedNeighbors},
          {"MBXGPUWaterTwoBody", mbxMCAcceleration.gpuWaterTwoBody},
          {"MBXGPUWaterTwoBodyRebuilds", mbxMCAcceleration.gpuWaterTwoBodyRebuilds},
          {"MBXWaterTrimerCache", mbxMCAcceleration.waterTrimerCache},
          {"MBXLocalCO2Clusters", mbxMCAcceleration.localCO2Clusters},
          {"MBXAcceptedDimerCache", mbxMCAcceleration.acceptedDimerCache},
          {"MBXGPUAcceptedDimerCache", mbxMCAcceleration.gpuAcceptedDimerCache},
          {"MBXLocalRealSpaceDispersion", mbxMCAcceleration.localRealDispersion},
          {"MBXGPULocalRealSpaceDispersion", mbxMCAcceleration.gpuLocalRealDispersion},
          {"MBXGPURigidWaterDispersionRebuilds", mbxMCAcceleration.gpuRigidWaterDispersionRebuilds},
          {"MBXProfileRealSpaceDispersion", mbxMCAcceleration.profileRealDispersion},
          {"MBXVerifyLocalRealSpaceDispersion", mbxMCAcceleration.verifyLocalRealDispersion},
          {"MBXGPUReciprocalDispersion", mbxMCAcceleration.gpuReciprocalDispersion},
          {"MBXGPUCO2Trimers", mbxMCAcceleration.gpuCO2Trimers},
          {"MBXDimerModelCutoff", mbxMCAcceleration.dimerModelCutoff},
          {"MBXDimerLinearSearch", mbxMCAcceleration.dimerLinearSearch},
          {"MBXGPUDimerList", mbxMCAcceleration.gpuDimerList},
          {"MBXGPUIncrementalDimerSum", mbxMCAcceleration.gpuIncrementalDimerSum},
          {"MBXProfileCBMC", mbxMCAcceleration.profileCBMC},
          {"MBXDimerSkipHostPairRecords", mbxMCAcceleration.dimerSkipHostPairRecords},
          {"MBXGPUCompactDimerList", mbxMCAcceleration.gpuCompactDimerList},
          {"MBXGPUInductionMolecularPCG", mbxMCAcceleration.gpuInductionMolecularPCG},
          {"MBXGPUFP32DefectCorrection", mbxMCAcceleration.gpuFP32DefectCorrection},
          {"MBXGPUHylleraasEnergy", mbxMCAcceleration.gpuHylleraasEnergy},
          {"MBXESPValidationEvery", mbxMCAcceleration.espValidationEvery},
          {"MBXPCGLogEvery", mbxMCAcceleration.pcgLogEvery},
          {"MBXESPWarningThreshold", mbxMCAcceleration.espWarningThreshold},
          {"MBXGPUInductionStreamOverlap", mbxMCAcceleration.gpuInductionStreamOverlap},
          {"MBXGPUInductionGraph", mbxMCAcceleration.gpuInductionGraph},
          {"MBXGPUInductionPollInterval", mbxMCAcceleration.gpuInductionPollInterval},
          {"MBXGPUWaterTrimers", mbxMCAcceleration.gpuWaterTrimers},
          {"MBXGPUCO2ESP", mbxMCAcceleration.gpuCO2ESP},
          {"MBXGPUCO2PairTensorReuse", mbxMCAcceleration.gpuCO2PairTensorReuse},
          {"MBXGPUCO2PermanentPairReuse", mbxMCAcceleration.gpuCO2PermanentPairReuse},
          {"MBXGPUCO2PCGFusion", mbxMCAcceleration.gpuCO2PCGFusion},
          {"MBXGPUCO2DampingTable", mbxMCAcceleration.gpuCO2DampingTable},
          {"MBXGPUBulkCO2Electrostatics", mbxMCAcceleration.gpuBulkCO2Electrostatics},
          {"MBXGPUWaterDampingTable", mbxMCAcceleration.gpuWaterDampingTable},
          {"MBXGPUPrelayoutInfluence", mbxMCAcceleration.gpuPrelayoutInfluence},
          {"MBXGPUInductionGraphReuse", mbxMCAcceleration.gpuInductionGraphReuse},
          {"MBXWaterTrimerIncidentList", mbxMCAcceleration.waterTrimerIncidentList},
          {"MBXGPUWaterTrimerParallelPIP", mbxMCAcceleration.gpuWaterTrimerParallelPIP},
          {"MBXGPUPackedTermResults", mbxMCAcceleration.gpuPackedTermResults},
          {"MBXGPUFusedDimerRows", mbxMCAcceleration.gpuFusedDimerRows},
          {"MBXKeepCacheOnCheckpointWrite", mbxMCAcceleration.keepCacheOnCheckpointWrite},
          {"MBXBufferedEnergyLog", mbxMCAcceleration.bufferedEnergyLog},
          {"MBXLocalMonomerEnergy", mbxMCAcceleration.localMonomerEnergy},
          {"MBXGPUFrameworkPairDifference", mbxMCAcceleration.gpuFrameworkPairDifference},
          {"MBXGPUCBMCReusePacking", mbxMCAcceleration.gpuCBMCReusePacking},
          {"MBXGPUCBMCTrialGeometry", mbxMCAcceleration.mbxGPUCBMCTrialGeometry},
          {"MBXGPUCBMCInlineRotations", forceField.mbxGPUCBMCInlineRotations},
          {"MBXGPUInductionWarmStart", mbxMCAcceleration.gpuInductionWarmStart},
          {"MBXGPUInductionDeviceConvergence", mbxMCAcceleration.gpuInductionDeviceConvergence},
          {"MBXGPUInductionBlockCache", mbxMCAcceleration.gpuInductionBlockCache},
          {"MBXGPUWaterElectrostaticNeighborList", mbxMCAcceleration.gpuWaterElectrostaticNeighborList},
          {"MBXGPUOptimizedPMEInterpolation", mbxMCAcceleration.gpuOptimizedPMEInterpolation},
          {"MBXGPUWaterPMEFirst", mbxMCAcceleration.gpuWaterPMEFirst},
          {"MBXGPUWaterPolarizableSitesOnly", mbxMCAcceleration.gpuWaterPolarizableSitesOnly},
          {"MBXGPUWaterConcurrentPIP", mbxMCAcceleration.gpuWaterConcurrentPIP},
          {"MBXGPUWaterPCGFusion", mbxMCAcceleration.gpuWaterPCGFusion},
          {"MBXGPUWaterDimerWarps", mbxMCAcceleration.gpuWaterDimerWarps},
          {"MBXGPUResidentWaterState", mbxMCAcceleration.gpuResidentWaterState},
          {"MBXGPUWaterEvaluationGraph", mbxMCAcceleration.gpuWaterEvaluationGraph},
          {"MBXGPUWaterTrialRollback", mbxMCAcceleration.gpuWaterTrialRollback},
          {"MBXGPUWaterIncrementalField", mbxMCAcceleration.gpuWaterIncrementalField},
          {"MBXGPUWaterESP", mbxMCAcceleration.gpuWaterESP},
          {"MBXGPUInductionConditionalGraph", mbxMCAcceleration.gpuInductionConditionalGraph},
          {"MBXGPUWaterPermanentFieldOverlap", mbxMCAcceleration.gpuWaterPermanentFieldOverlap},
          {"MBXGPUInductionNeighborPreconditioner", mbxMCAcceleration.gpuInductionNeighborPreconditioner},
          {"MBXGPUWaterCuFFTDx", mbxMCAcceleration.gpuWaterCuFFTDx},
          {"MBXGPUWaterMixedGuess", mbxMCAcceleration.gpuWaterMixedGuess},
          {"MBXGPUWaterESPGuess", mbxMCAcceleration.gpuWaterESPGuess},
          {"MBXGPURealSpaceCellList", mbxMCAcceleration.gpuRealSpaceCellList},
          {"MBXGPUOverlapNonElectrostatics", mbxMCAcceleration.overlapPolicySpecified
              ? mbxMCAcceleration.gpuOverlapNonElectrostatics : mbxMCAcceleration.gpuPackedTermResults},
          {"OverlapPolicyExplicit", mbxMCAcceleration.overlapPolicySpecified},
          {"MBXGPUInductionGeometryGuess", mbxMCAcceleration.gpuInductionGeometryGuess},
          {"MBXLocalWaterClusters", mbxMCAcceleration.localWaterClusters},
          {"MBXGPUInductionBatchedChecks", mbxMCAcceleration.gpuInductionBatchedChecks},
          {"MBXGPUCO2SplineReuse", mbxMCAcceleration.gpuCO2SplineReuse},
          {"MBXAutoTunePressure", mbxMCAcceleration.autoTunePressure},
          {"MBXAutoTuneStartupSeconds", mbxMCAcceleration.tuneElapsedSeconds},
          {"MBXEffectiveTwoBodyRoute", mbxEffectiveTwoBodyRoute()},
          {"MBXLifetimeDiagnostics", jsonMBXW512Diagnostics(mbx.statistics, mbxPressureTotals)},
          {"MBXGPUCBMCTrialEnergies", forceField.mbxGPUCBMCTrialEnergies},
          {"MBXGPUCBMCBufferedTransfers", forceField.mbxGPUCBMCBufferedTransfers},
          {"MBXGPUCBMCResidentGuests", forceField.mbxGPUCBMCResidentGuests},
          {"MBXParallelCO2CBMC", forceField.mbxParallelCO2CBMC.value_or(false)}};
  for (const auto& [intKey, intVal] : mbxMCAcceleration.requestedInts)
  {
    result["MBXMCInputOverrides"][intKey] = intVal;
  }
  if (!mbxMCAcceleration.planNotes.empty()) result["MBXPlanNotes"] = mbxMCAcceleration.planNotes;
  const auto& diagnostics = mbx.statistics;
  if (const auto& sink = energyTermsLogSink; sink.numerical)
  {
    result["MBXNumericalDiagnostics"]["trial_log"] = {{"file", sink.numericalPath}, {"rows", sink.rows},
        {"da2_replayed", sink.compared}, {"da2_decision_differences", sink.flips}};
  }
  if (mbxMCAcceleration.gpuFP32DefectCorrection || mbxMCAcceleration.gpuHylleraasEnergy)
  {
    auto& solver = result["MBXNumericalDiagnostics"]["molecular_pcg_run"];
    solver = {{"solves", diagnostics.experimentalPCGSolves},
              {"fp32_inner_steps", diagnostics.fp32InnerSteps},
              {"corrections", diagnostics.fp32Corrections},
              {"fp64_fallbacks", diagnostics.fp32Fallbacks}};
    if (diagnostics.experimentalPCGSolves)
    {
      solver["max_true_residual_squared"] = diagnostics.experimentalMaxResidual2;
      solver["max_abs_hylleraas_correction_kcal_mol"] = diagnostics.maxAbsHylleraasCorrection;
    }
  }
  if (mbxMCAcceleration.espValidationEvery)
  {
    const auto values = [](const auto& d)
    {
      nlohmann::json row = {{"samples", d.samples}, {"above_threshold", d.aboveThreshold}};
      if (d.samples)
      {
        row["signed_mean"] = d.mean();
        row["rms"] = d.rms();
        row["max_abs"] = d.maximum;
      }
      return row;
    };
    result["MBXNumericalDiagnostics"]["esp_validation_run"] = {
        {"difference", "ESP minus native CPU PME, kcal/mol of box"},
        {"every", mbxMCAcceleration.espValidationEvery},
        {"threshold_kcal_mol", mbxMCAcceleration.espWarningThreshold},
        {"eligible", diagnostics.espEligible},
        {"reference_failures", diagnostics.espReferenceFailures},
        {"reference_seconds", diagnostics.espReferenceSeconds},
        {"retained_energy", values(diagnostics.espEnergy)},
        {"permanent_electrostatics", values(diagnostics.espPermanent)},
        {"induced_electrostatics", values(diagnostics.espInduced)},
        {"molecular_trial_delta_u", values(diagnostics.espDeltaU)}};
  }
  if (!mbxMCAcceleration.accelerationPlan.empty() || mbxMCAcceleration.genericLocalClusters ||
      mbxMCAcceleration.mixedMolecularPCG || mbxMCAcceleration.generatedPIPs || mbxMCAcceleration.generatedPIPGradients)
  {
    result["MBXAccelerationPlan"] = mbxMCAcceleration.accelerationPlan;
    if (mbxMCAcceleration.tuneReport) result["MBXAutoTune"] = *mbxMCAcceleration.tuneReport;
    result["MBXAutomaticOptions"] = mbxMCAcceleration.automaticOptions;
    result["MBXGPUPackedTermCalls"] = mbx.statistics.packedTermCalls;
    result["MBXGPUGeneratedPIPs"] = mbxMCAcceleration.generatedPIPs;
    result["MBXGPUGeneratedPIPGradients"] = mbxMCAcceleration.generatedPIPGradients;
    result["MBXMolecularPCG"] = mbxMCAcceleration.mixedMolecularPCG;
    result["MBXGPUMixedDipoleField"] = mbxMCAcceleration.gpuMixedDipoleField;
    result["MBXLocalUpdatesNative"] = mbxMCAcceleration.genericLocalClusters;
    result["MBXUseGPUPME"] = mbxUseGPUPME;
    result["MBXNativeClusterTotals"] = {{"reused_2b_3b", mbx.statistics.genericReused},
                                         {"evaluated_2b_3b", mbx.statistics.genericEvaluated},
                                         {"generated_2b_3b", mbx.statistics.genericGenerated},
                                         {"generated_gradient_calls", mbx.statistics.generatedGradientCalls},
                                         {"mixed_pcg_calls", mbx.statistics.mixedPCGCalls},
                                         {"mixed_pcg_fallbacks", mbx.statistics.mixedPCGFallbacks},
                                         {"mixed_pcg_iterations", mbx.statistics.mixedPCGIterations},
                                         {"mixed_pcg_gpu_matvecs", mbx.statistics.mixedGPUCalls},
                                         {"mixed_pcg_gpu_fallbacks", mbx.statistics.mixedGPUFallbacks},
                                         {"fallbacks_2b_3b", mbx.statistics.genericFallbacks}};
    for (const auto& flag : mbxMCAcceleration.automaticOptions) result["MBXMCInputOverrides"].erase(flag);
  }
  return result;
}

nlohmann::json System::jsonSystemStatus() const
{
  nlohmann::json system;
  system["temperature"] = temperature;
  system["beta"] = beta;
  system["pressure"] = pressure * Units::PressureConversionFactor;
  system["cellMinimizationType"] = cellMinimizationTypeName(cellMinimizationType);
  system["monoclinicAngleType"] = monoclinicAngleTypeName(monoclinicAngleType);
  system["useMBX"] = usesMBX();
  if (mbxBlockDuringEquilibration) system["MBXBlockDuringEquilibration"] = *mbxBlockDuringEquilibration;
  system["printEnergyTerms"] = writeEnergyLog;
  system["computeZeroLoadingHeatOfAdsorption"] = computeZeroLoadingHeatOfAdsorption;
  if (writeEnergyLog && !energyTermsLogSink.filePath.empty())
  {
    system["energyTermsLogFile"] = energyTermsLogSink.filePath;
  }
  if (writeEnergyLog && !energyTermsLogSink.widomFilePath.empty())
  {
    system["widomEnergyTermsLogFile"] = energyTermsLogSink.widomFilePath;
  }
  if (usesMBX())
  {
    system["pressureEstimator"] = mbxPressureEstimator();
    system["pressureIsImposedInput"] = true;
    system["mbxSettingsFile"] = mbxSettingsFilePath;
    system["MBXUseGPUPME"] = mbxUseGPUPME;
    system.update(jsonMBXMCExecution());
    if (mbxBlockGuestEwald) system["MBXBlockGuestEwald"] = *mbxBlockGuestEwald;
    if (mbxBlockClassicalReference) system["MBXBlockClassicalReference"] = *mbxBlockClassicalReference;
    // The MBX PME settings of simulation.json. Only the values that are set are reported.
    if (mbxSettingOverrides.ewaldAlphaElectrostatics)
      system["MBXEwaldAlphaElectrostatics"] = *mbxSettingOverrides.ewaldAlphaElectrostatics;
    if (mbxSettingOverrides.gridDensityElectrostatics)
      system["MBXGridDensityElectrostatics"] = *mbxSettingOverrides.gridDensityElectrostatics;
    if (mbxSettingOverrides.splineOrderElectrostatics)
      system["MBXSplineOrderElectrostatics"] = *mbxSettingOverrides.splineOrderElectrostatics;
    if (mbxSettingOverrides.ewaldAlphaDispersion)
      system["MBXEwaldAlphaDispersion"] = *mbxSettingOverrides.ewaldAlphaDispersion;
    if (mbxSettingOverrides.gridDensityDispersion)
      system["MBXGridDensityDispersion"] = *mbxSettingOverrides.gridDensityDispersion;
    if (mbxSettingOverrides.splineOrderDispersion)
      system["MBXSplineOrderDispersion"] = *mbxSettingOverrides.splineOrderDispersion;
    if (mbxCacheFrameworkField) system["MBXCacheFrameworkField"] = *mbxCacheFrameworkField;
    if (mbxReuseStateEnergy) system["MBXReuseStateEnergy"] = *mbxReuseStateEnergy;
    if (mbxReuseFrameworkSiteFields) system["MBXReuseFrameworkSiteFields"] = *mbxReuseFrameworkSiteFields;
    if (mbxCBMCBlockLength) system["MBXCBMCBlockLength"] = *mbxCBMCBlockLength;
    system["MBXDelayedAcceptance"] = mbxDelayedAcceptance;
    system["MBXVolumeDelayedAcceptance"] = mbxDelayedAcceptance && mbxVolumeDelayedAcceptance.value_or(false);
    system["MBXFlexibleWater"] = mbxFlexibleWater;
    if (mbxFlexibleWater || mbxGPUFlexibleWaterPressureVirial)
      system["MBXGPUFlexibleWaterPressureVirial"] = mbxGPUFlexibleWaterPressureVirial;
    if (mbxGPURigidWaterPressureVirial) system["MBXGPURigidWaterPressureVirial"] = true;
    if (mbxFlexibleWater) system["MBXGPUFlexibleWaterElectrostatics"] = mbxGPUFlexibleWaterElectrostatics;
    system["mbxEnergy [K]"] = runningEnergies.mbxEnergy * Units::EnergyToKelvin;
  }

  system.merge_patch(simulationBox.jsonStatus());
  return system;
}

std::string System::writeComponentStatus() const
{
  std::ostringstream stream;

  std::print(stream, "Component definitions\n");
  std::print(stream, "========================================================================================================================\n\n");
  if (framework.has_value())
  {
    std::print(stream, "{}", framework->printStatus(forceField));
  }
  for (std::size_t componentId{0}; const Component& component : components)
  {
    std::print(stream, "{}", component.printStatus(componentId, forceField, input_pressure));

    ++componentId;
  }
  std::print(stream, "\n\n\n\n");

  return stream.str();
}

nlohmann::json System::jsonComponentStatus() const
{
  nlohmann::json status;
  if (framework.has_value())
  {
    status[framework->name] = framework->jsonStatus();
  }
  for (const Component& component : components)
  {
    status[component.name] = component.jsonStatus();
  }

  return status;
}

void System::writeComponentFittingStatus(std::ostream& stream,
                                         const std::vector<std::pair<double, double>>& rawData) const
{
  std::print(stream, "Found {} data points\n", rawData.size());
  for (const std::pair<double, double>& data : rawData)
  {
    std::print(stream, "pressure: {:.8e}  loading: {}\n", data.first, data.second);
  }
  std::print(stream, "\n");

  if (!rawData.empty())
  {
    std::pair<double, double> pressureRange = std::make_pair(rawData.front().first, rawData.back().first);
    std::print(stream, "Lowest pressure:     {:.8e}\n", pressureRange.first);
    std::print(stream, "Highest pressure:    {:.8e}\n", pressureRange.second);
  }
  std::print(stream, "\n\n");
}
void System::writeCPUTimeStatistics(std::ostream& stream) const
{
  std::print(stream, "Sampling properties:        {:14f} [s]\n", mc_moves_cputime.propertySampling.count());
  std::print(stream, "Pressure computation:       {:14f} [s]\n\n", mc_moves_cputime.energyPressureComputation.count());

  for (std::size_t componentId = 0; const Component& component : components)
  {
    std::print(stream, "{}", component.mc_moves_cputime.writeMCMoveCPUTimeStatistics(componentId, component.name));
    ++componentId;  // (every component was printed as component 0)
  }
}
std::string System::writeMCMoveStatistics() const
{
  std::ostringstream stream;

  std::print(stream, "{}", mc_moves_statistics.writeMCMoveStatistics());
  for (std::size_t componentId = 0; const Component& component : components)
  {
    std::print(stream, "Component {} [{}]\n", componentId, component.name);

    std::print(stream, "{}", component.mc_moves_statistics.writeMCMoveStatistics());
    std::print(stream, "{}", component.writeSubMoveStatistics());

    // the GC lambda statistics, of a component that has that coordinate (a pair, group or conventional Gibbs
    // fractional molecule alone does not: its histograms are written below)
    // (not on an (N, lambda) TMMC chain: the matrix flattens that walk with the histogram's own bias at zero, and
    // the excess chemical potential read from it came out as zero; it is in ln Pi of the chain)
    if (component.hasFractionalMolecule && usesGCLambda(componentId) && tmmcOwnsGCLambda(componentId))
    {
      std::print(stream, "    Lambda statistics: the lambda of this component is part of the TMMC (N, lambda) chain;\n"
                         "    its free energy is in ln Pi of the transition matrix ({})\n\n",
                 tmmc.statisticsFileName);
    }
    else if (component.hasFractionalMolecule && usesGCLambda(componentId))
    {
      // (no imposed fugacity, a zero pressure or mole fraction as in NVT: no imposed chemical potential, rather
      // than the minus infinity of log(0))
      const double fugacity = component.fugacityCoefficient.value_or(1.0) * component.molFraction * pressure;
      const std::optional<double> imposedFugacity =
          fugacity > 0.0 ? std::optional<double>(fugacity) : std::nullopt;
      const std::optional<double> imposedChemicalPotential =
          fugacity > 0.0 ? std::optional<double>(std::log(beta * fugacity) / beta) : std::nullopt;

      std::print(stream, "{}",
                 component.lambdaGC.writeAveragesStatistics(beta, imposedChemicalPotential, imposedFugacity));
      std::print(stream, "{}",
                 component.lambdaGC.writeDUdLambdaStatistics(beta, imposedChemicalPotential, imposedFugacity));
    }

    for (const auto& [label, histogram] : sampledMoveLambdaHistograms(*this, componentId))
    {
      std::print(stream, "{} lambda statistics:\n", label);
      std::print(stream, "{}", histogram->writeAveragesStatistics(beta, std::nullopt, std::nullopt));
      std::print(stream, "{}", histogram->writeDUdLambdaStatistics(beta, std::nullopt, std::nullopt));
    }

    if (component.mc_moves_probabilities.getProbability(Move::Types::Widom) > 0.0)
    {
      // (no imposed fugacity, a zero pressure or mole fraction as in NVT: no imposed chemical potential, rather
      // than the minus infinity of log(0))
      const double fugacity = component.fugacityCoefficient.value_or(1.0) * component.molFraction * pressure;
      const std::optional<double> imposedFugacity =
          fugacity > 0.0 ? std::optional<double>(fugacity) : std::nullopt;
      const std::optional<double> imposedChemicalPotential =
          fugacity > 0.0 ? std::optional<double>(std::log(beta * fugacity) / beta) : std::nullopt;
      std::print(stream, "{}",
                 component.averageRosenbluthWeights.writeAveragesRosenbluthWeightStatistics(
                     temperature, simulationBox.volume, frameworkMass(),
                     framework.transform([](const Framework& f) { return f.numberOfUnitCells; })));
      std::print(stream, "{}",
                 component.averageRosenbluthWeights.writeAveragesChemicalPotentialStatistics(
                     beta, imposedChemicalPotential, imposedFugacity));
      if (computeZeroLoadingHeatOfAdsorption)
      {
        std::print(stream, "{}",
                   component.averageRosenbluthWeights.writeAveragesZeroLoadingHeatOfAdsorptionStatistics(beta));
      }
    }

    for (std::size_t i = 0; i != component.atoms.size(); ++i)
    {
      std::print(stream, "{}", component.cbmcMoveStatistics[i].writeMCMoveStatistics());
    }
    std::print(stream, "{}",
               component.recoilGrowthStatistics.writeStatistics(forceField.settings.recoilGrowthNumberOfTrialDirections));

    ++componentId;
  }

  if (usesReactionConventionalCFCMC())
  {
    for (const Reaction& reaction : reactions.list)
    {
      if (reaction.isSerialRxCFC())
      {
        std::print(stream, "reaction {} lambda statistics (reactant side, occupancy {:.6f}):\n", reaction.id,
                   reaction.lambda.occupancy());
        std::print(stream, "{}", reaction.lambda.writeAveragesStatistics(beta, std::nullopt, std::nullopt));
        std::print(stream, "{}", reaction.lambda.writeDUdLambdaStatistics(beta, std::nullopt, std::nullopt));

        std::print(stream, "reaction {} lambda statistics (product side, occupancy {:.6f}):\n", reaction.id,
                   reaction.lambdaProductSide.occupancy());
        std::print(stream, "{}", reaction.lambdaProductSide.writeAveragesStatistics(beta, std::nullopt, std::nullopt));
        std::print(stream, "{}", reaction.lambdaProductSide.writeDUdLambdaStatistics(beta, std::nullopt, std::nullopt));
        continue;
      }
      const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
      std::print(stream, "reaction {} lambda statistics:\n", reaction.id);
      std::print(stream, "{}", histogram.writeAveragesStatistics(beta, std::nullopt, std::nullopt));
      std::print(stream, "{}", histogram.writeDUdLambdaStatistics(beta, std::nullopt, std::nullopt));
    }
  }

  std::print(stream, "\n\n");

  return stream.str();
}
nlohmann::json System::jsonMCMoveStatistics() const
{
  nlohmann::json status;

  status["system"] = mc_moves_statistics.jsonMCMoveStatistics();
  for (std::size_t componentId = 0; const Component& component : components)
  {
    status[component.name] = component.mc_moves_statistics.jsonMCMoveStatistics();
    nlohmann::json subMoves = component.jsonSubMoveStatistics();
    if (!subMoves.empty()) status[component.name]["subMoves"] = subMoves;

    if (component.hasFractionalMolecule && usesGCLambda(componentId) && !tmmcOwnsGCLambda(componentId))
    {
      // (no imposed fugacity, a zero pressure or mole fraction as in NVT: no imposed chemical potential, rather
      // than the minus infinity of log(0))
      const double fugacity = component.fugacityCoefficient.value_or(1.0) * component.molFraction * pressure;
      const std::optional<double> imposedFugacity =
          fugacity > 0.0 ? std::optional<double>(fugacity) : std::nullopt;
      const std::optional<double> imposedChemicalPotential =
          fugacity > 0.0 ? std::optional<double>(std::log(beta * fugacity) / beta) : std::nullopt;

      status[component.name]["lambdaStatistics"]["CFCMC"] =
          component.lambdaGC.jsonAveragesStatistics(beta, imposedChemicalPotential, imposedFugacity);
      status[component.name]["lambdaStatistics"]["thermodynamicIntegration"] =
          component.lambdaGC.jsonDUdLambdaStatistics(beta, imposedChemicalPotential, imposedFugacity);
    }

    for (const auto& [label, histogram] : sampledMoveLambdaHistograms(*this, componentId))
    {
      status[component.name]["lambdaStatistics"][label]["CFCMC"] =
          histogram->jsonAveragesStatistics(beta, std::nullopt, std::nullopt);
      status[component.name]["lambdaStatistics"][label]["thermodynamicIntegration"] =
          histogram->jsonDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
    }

    if (component.mc_moves_probabilities.getProbability(Move::Types::Widom) > 0.0)
    {
      // (no imposed fugacity, a zero pressure or mole fraction as in NVT: no imposed chemical potential, rather
      // than the minus infinity of log(0))
      const double fugacity = component.fugacityCoefficient.value_or(1.0) * component.molFraction * pressure;
      const std::optional<double> imposedFugacity =
          fugacity > 0.0 ? std::optional<double>(fugacity) : std::nullopt;
      const std::optional<double> imposedChemicalPotential =
          fugacity > 0.0 ? std::optional<double>(std::log(beta * fugacity) / beta) : std::nullopt;
      status[component.name]["widom"]["rosenbluthWeight"] =
          component.averageRosenbluthWeights.jsonAveragesRosenbluthWeightStatistics(
              temperature, simulationBox.volume, frameworkMass(),
              framework.transform([](const Framework& f) { return f.numberOfUnitCells; }));
      status[component.name]["widom"]["chemicalPotential"] =
          component.averageRosenbluthWeights.jsonAveragesChemicalPotentialStatistics(beta, imposedChemicalPotential,
                                                                                     imposedFugacity);
    }

    nlohmann::json cbmcStatistics;
    for (std::size_t i = 0; i != component.atoms.size(); ++i)
    {
      nlohmann::json beadStatistics = component.cbmcMoveStatistics[i].jsonMCMoveStatistics();
      if (!beadStatistics.empty()) cbmcStatistics[std::to_string(i)] = beadStatistics;
    }
    if (!cbmcStatistics.empty()) status[component.name]["cbmcMoveStatistics"] = cbmcStatistics;

    nlohmann::json recoilGrowth =
        component.recoilGrowthStatistics.jsonStatistics(forceField.settings.recoilGrowthNumberOfTrialDirections);
    if (!recoilGrowth.empty()) status[component.name]["recoilGrowth"] = recoilGrowth;
    ++componentId;
  }

  if (usesReactionConventionalCFCMC())
  {
    for (const Reaction& reaction : reactions.list)
    {
      nlohmann::json reactionStatus;
      if (reaction.isSerialRxCFC())
      {
        reactionStatus["reactantSide"]["occupancy"] = reaction.lambda.occupancy();
        reactionStatus["reactantSide"]["CFCMC"] = reaction.lambda.jsonAveragesStatistics(beta, std::nullopt, std::nullopt);
        reactionStatus["reactantSide"]["thermodynamicIntegration"] =
            reaction.lambda.jsonDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
        reactionStatus["productSide"]["occupancy"] = reaction.lambdaProductSide.occupancy();
        reactionStatus["productSide"]["CFCMC"] =
            reaction.lambdaProductSide.jsonAveragesStatistics(beta, std::nullopt, std::nullopt);
        reactionStatus["productSide"]["thermodynamicIntegration"] =
            reaction.lambdaProductSide.jsonDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
      }
      else
      {
        const PropertyLambdaProbabilityHistogram& histogram = activeReactionLambdaHistogram(reaction);
        reactionStatus["CFCMC"] = histogram.jsonAveragesStatistics(beta, std::nullopt, std::nullopt);
        reactionStatus["thermodynamicIntegration"] = histogram.jsonDUdLambdaStatistics(beta, std::nullopt, std::nullopt);
      }
      status["reactions"][std::to_string(reaction.id)]["lambdaStatistics"] = reactionStatus;
    }
  }

  return status;
}
