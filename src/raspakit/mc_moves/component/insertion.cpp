module;

module mc_moves_insertion;

import std;
import mbx_trial;

import component;
import molecule;
import atom;
import double3;
import double3x3;
import simd_quatd;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import energy_status;
import energy_status_inter;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import running_energy;
import forcefield;
import transition_matrix;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_external_field;
import mc_moves_electrostatics;
import interactions_phast;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;
import intra_molecular_potentials;

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::insertionMove(RandomNumber& random, System& system,
                                                                         std::size_t selectedComponent)
{
  Move::Types move = Move::Types::Swap;
  MBXTrial mbxTrial(system, move, selectedComponent, MBXTrial::SwapBranch::Insertion);
  Component& component = system.components[selectedComponent];

  // Set trial moleculeId to something that does not overlap with the current molecules
  // The 'insertMolecule' routine will place it after the last molecule of the component
  std::size_t selectedMolecule = system.numberOfMolecules();

  // Update swap insertion move counts.
  component.mc_moves_statistics.addTrial(move, 0);

  // Generate a trial molecule inside the simulation box (drawn from the energy-bias grid when enabled).
  auto [placedMolecule, placedAtoms, logPositionalBias] =
      system.equilibratedIdealGasMoleculeBiasedInBox(random, selectedComponent);
  std::pair<Molecule, std::vector<Atom>> trialMolecule{std::move(placedMolecule), std::move(placedAtoms)};

  PairFieldTrial fields(system, trialMolecule.second, {});

  // Check if the trial molecule is inside blocked pockets; reject if true.
  if (system.insideBlockedPockets(component, trialMolecule.second))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  // Assign molecule ID, component ID, group ID, and set scaling factors for each atom.
  std::for_each(std::begin(trialMolecule.second), std::end(trialMolecule.second),
                [selectedComponent, selectedMolecule](Atom& atom)
                {
                  atom.moleculeId = static_cast<std::uint32_t>(selectedMolecule);
                  atom.componentId = static_cast<std::uint8_t>(selectedComponent);
                  atom.groupId = static_cast<std::uint8_t>(0);
                  atom.setScaling(1.0);
                });

  // Update constructed counts for swap insertion moves.
  component.mc_moves_statistics.addConstructed(move, 0);

  // compute external field energy contribution
  std::optional<RunningEnergy> externalFieldMolecule = Interactions::computeExternalFieldEnergyDifference(
      system.hasExternalField, system.forceField, system.simulationBox, system.externalFieldInterpolationGrid,
      trialMolecule.second, {});
  if (!externalFieldMolecule.has_value()) return {std::nullopt, double3(0.0, 1.0, 0.0)};

  // compute framework-molecule energy contribution
  std::optional<RunningEnergy> frameworkMolecule;
  if (system.forceField.computePolarization)
  {
    frameworkMolecule = Interactions::computeFrameworkMoleculeEnergyDifference(
        system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
        system.spanOfFrameworkAtoms(), fields.newField, {}, trialMolecule.second, {});
  }
  else
  {
    frameworkMolecule = Interactions::computeFrameworkMoleculeEnergyDifference(
        system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
        system.frameworkCellList(), system.spanOfFrameworkAtoms(), trialMolecule.second, {});
  }
  if (!frameworkMolecule.has_value()) return {std::nullopt, double3(0.0, 1.0, 0.0)};

  const auto interMolecule = fields.pairs();
  if (!interMolecule) return {std::nullopt, double3(0.0, 1.0, 0.0)};
  const auto correction = fields.correction(component, move);

  // Compute tail energy difference and update CPU time statistics.
  RunningEnergy tailEnergyDifference = timed(
      system, component, move, Move::Timing::Tail,
      [&]
      {
        return Interactions::computeInterMolecularTailEnergyDifference(
                   system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), trialMolecule.second, {}) +
               Interactions::computeFrameworkMoleculeTailEnergyDifference(
                   system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), trialMolecule.second, {});
      });

  RunningEnergy polarizationDifference;
  if (system.forceField.phastMBD)
  {
    auto delta = Interactions::phastDispersionDifference(system.forceField, system.simulationBox,
                                                         system.spanOfFrameworkAtoms(), system.spanOfMoleculeAtoms(),
                                                         trialMolecule.second, {}, system.runningEnergies.phastMBD);
    if (!delta) return {std::nullopt, double3(0.0, 1.0, 0.0)};
    polarizationDifference.phastMBD = *delta;
  }
  if (system.forceField.phastMutualPolarization)
  {
    auto delta = Interactions::phastInductionDifference(system.forceField, system.simulationBox,
                                                        system.spanOfFrameworkAtoms(), system.spanOfMoleculeAtoms(),
                                                        trialMolecule.second, {}, system.runningEnergies.polarization);
    if (!delta) return {std::nullopt, double3(0.0, 1.0, 0.0)};
    polarizationDifference.polarization = *delta;
  }

  RunningEnergy energyDifference = *externalFieldMolecule + *frameworkMolecule + *interMolecule + correction +
                                   tailEnergyDifference + polarizationDifference;
  if (mbxTrial.singleTest)
    energyDifference =
        mbxTrial.singleDifference(std::nullopt, trialMolecule.second, *externalFieldMolecule + *frameworkMolecule);

  // The intra-molecular energy of the inserted conformation enters the running energies but not the
  // acceptance rule: the conformation is drawn from the ideal-gas Boltzmann distribution
  // exp(-beta * U_intra), so its intra energy cancels against the generation probability (zero for
  // rigid molecules).
  RunningEnergy internalEnergyNew = system.usesMBX()
                                        ? RunningEnergy{}
                                        : component.intraMolecularPotentials.computeInternalEnergies(
                                              system.forceField, system.simulationBox, trialMolecule.second);

  const std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[selectedComponent];
  const std::size_t newN = oldN == std::numeric_limits<std::size_t>::max() ? oldN : oldN + 1;
  const double logPreFactor =
      MC_Moves::logInsertionPrefactor(system.beta, component.molFraction, component.fugacityCoefficient.value_or(1.0),
                                      system.pressure, system.simulationBox.volume, newN);
  // the conformation is a sample of the molecule's own ideal-gas distribution: the Ewald compensation of its
  // intramolecular pairs is not part of the generation probability (see 'System::intraCoulombScalingEnergy')
  // The exponent is added to the logarithm of the prefactor and held to the range of a double: the Boltzmann
  // factor of a strongly bound ion overflowed on its own, and a prefactor of zero times that is not a number.
  const double intraCorrection = mbxTrial.singleTest ? 0.0 : system.intraCoulombScalingEnergy(trialMolecule.second);
  const double acceptanceEnergy = energyDifference.potentialEnergy() + intraCorrection;
  const double logPhysical =
      logPreFactor <= -1.0e300 ? logPreFactor : (logPreFactor - system.beta * acceptanceEnergy + logPositionalBias);
  double Pacc = MC_Moves::biasedAcceptance(logPhysical, 0.0).physical;

  // Calculate acceptance probability and bias from the transition matrix.
  if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN >= system.tmmc.maxMacrostate)
  {
    return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
  }

  double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : system.tmmcIntegerSwapBiasFactor(selectedComponent, newN, oldN);

  // apply acceptance/rejection rule
  double acceptanceProbability = Pacc;
  if (mbxTrial.accept(MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc), random, std::nullopt,
                      trialMolecule.second, *externalFieldMolecule + *frameworkMolecule, acceptanceEnergy,
                      energyDifference, acceptanceProbability) &&
      fields.secondStage(random, energyDifference, &acceptanceProbability))
  {
    component.mc_moves_statistics.addAccepted(move, 0);

    fields.accept();
    if (system.forceField.computePolarization)
      system.insertMoleculePolarization(selectedComponent, trialMolecule.first, trialMolecule.second, fields.newField);
    else
      system.insertMolecule(selectedComponent, trialMolecule.first, trialMolecule.second);

    if (system.writeEnergyLog)
    {
      const RunningEnergy difference = energyDifference + internalEnergyNew;
      system.writeAcceptedEnergyLog("insertion", selectedComponent, system.runningEnergies + difference,
                                    mbxTrial.logTerms(), difference.potentialEnergy(), acceptanceProbability);
    }
    return {energyDifference + internalEnergyNew, double3(0.0, 1.0 - Pacc, Pacc)};
  };

  return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
}
