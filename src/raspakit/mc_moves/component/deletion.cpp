module;

module mc_moves_deletion;

import std;
import mbx_proposal_performance;

import double3;
import double3x3;
import simd_quatd;
import component;
import atom;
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
import interactions_ewald;
import interactions_external_field;
import interactions_polarization;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;
import intra_molecular_potentials;

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::deletionMove(RandomNumber& random, System& system,
                                                                        std::size_t selectedComponent,
                                                                        std::size_t selectedMolecule)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  Move::Types move = Move::Types::Swap;
  MBXStageOneScope stageOne(
      &system, move, [&] { return system.usesMBX() && !system.mbxSingleTest(move, selectedComponent); }, 1);
  Component& component = system.components[selectedComponent];

  // Increment swap deletion move counts for the selected component
  component.mc_moves_statistics.addTrial(move, 1);

  if (system.numberOfIntegerMoleculesPerComponent[selectedComponent] > 0)
  {
    // A cross-linked molecule can not leave the system while it is bonded to another molecule.
    if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
    {
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    std::span<Atom> molecule = system.spanOfMolecule(selectedComponent, selectedMolecule);

    // Copy the current electric field if polarization is computed
    std::vector<double3> electricFieldMoleculeOld(molecule.size());
    std::vector<double3> electricFieldNeighborDelta;

    // Compute external field energy contribution
    std::optional<RunningEnergy> externalFieldMolecule = Interactions::computeExternalFieldEnergyDifference(
        system.hasExternalField, system.forceField, system.simulationBox, system.externalFieldInterpolationGrid, {},
        molecule);
    if (!externalFieldMolecule.has_value()) return {std::nullopt, double3(0.0, 1.0, 0.0)};

    // Compute framework-molecule energy contribution
    std::optional<RunningEnergy> frameworkMolecule;
    if (system.forceField.computePolarization)
    {
      frameworkMolecule = Interactions::computeFrameworkMoleculeEnergyDifference(
          system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
          system.spanOfFrameworkAtoms(), {}, electricFieldMoleculeOld, {}, molecule);
    }
    else
    {
      frameworkMolecule = Interactions::computeFrameworkMoleculeEnergyDifference(
          system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
          system.frameworkCellList(), system.spanOfFrameworkAtoms(), {}, molecule);
    }
    if (!frameworkMolecule.has_value()) return {std::nullopt, double3(0.0, 1.0, 0.0)};

    // Compute molecule-molecule energy contribution (and, for molecule-molecule polarization, the electric field
    // on the deleted molecule as well as the change of the field on every remaining molecule)
    std::optional<RunningEnergy> interMolecule;
    // With MBX the classical force field proposes and MBX decides on what it accepts ('System::acceptMBX'), unless
    // the move is tested once on the MBX energy (a swap the transition matrix records): the classical energy
    // between the molecules is then not needed.
    const bool mbxSingleTest = system.mbxSingleTest(move, selectedComponent);
    if (mbxSingleTest)
    {
      interMolecule = RunningEnergy{};
    }
    else if (system.forceField.computePolarization && !system.forceField.omitInterPolarization)
    {
      electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));
      interMolecule = Interactions::computeInterMolecularPolarizationElectricFieldDifference(
          system.forceField, system.simulationBox, electricFieldNeighborDelta, std::span<double3>{},
          electricFieldMoleculeOld, system.spanOfMoleculeAtoms(), {}, molecule);
    }
    else
    {
      interMolecule = Interactions::computeInterMolecularEnergyDifference(
          system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), {}, molecule);
    }
    if (!interMolecule.has_value()) return {std::nullopt, double3(0.0, 1.0, 0.0)};

    // Compute Ewald Fourier energy difference
    time_begin = std::chrono::steady_clock::now();
    RunningEnergy energyFourierDifference;
    if (system.forceField.computePolarization)
    {
      energyFourierDifference = Interactions::energyDifferenceEwaldFourier(
          system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
          system.trialEik, system.forceField, system.simulationBox, system.components, {}, electricFieldMoleculeOld, {},
          molecule, system.ewaldMoveNetCharge(), system.ewaldMoveChargeDerivative(molecule));
    }
    else
    {
      energyFourierDifference = Interactions::energyDifferenceEwaldFourier(
          system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
          system.simulationBox, system.components, {}, molecule, system.ewaldMoveNetCharge(),
          system.ewaldMoveChargeDerivative(molecule));
    }
    time_end = std::chrono::steady_clock::now();

    // Update CPU time statistics for Ewald calculations
    component.mc_moves_cputime[move][Move::Timing::Ewald] += (time_end - time_begin);
    system.mc_moves_cputime[move][Move::Timing::Ewald] += (time_end - time_begin);

    // Compute tail correction energy difference
    [[maybe_unused]] RunningEnergy tailEnergyDifference =
        timed(system, component, move, Move::Timing::Tail,
              [&]
              {
                return Interactions::computeInterMolecularTailEnergyDifference(
                           system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), {}, molecule) +
                       Interactions::computeFrameworkMoleculeTailEnergyDifference(
                           system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), {}, molecule);
              });

    RunningEnergy polarizationDifference;
    if (system.forceField.computePolarization)
    {
      // Polarization energy of the deleted molecule
      polarizationDifference = Interactions::computePolarizationEnergyDifference(
          system.forceField, {}, electricFieldMoleculeOld, {}, molecule);

      // Polarization energy change of all remaining molecules whose field changes due to the deletion
      if (!system.forceField.omitInterPolarization)
      {
        polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
            system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
            system.spanOfMoleculeAtoms());
      }
    }

    // Get the total difference in energy
    RunningEnergy energyDifference = externalFieldMolecule.value() + frameworkMolecule.value() + interMolecule.value() +
                                     energyFourierDifference + tailEnergyDifference + polarizationDifference;
    std::array<double, 7> terms{};
    if (mbxSingleTest)
      energyDifference = timed(system, component, move, Move::Timing::MBX,
          [&]
          {
            return system.mbxTrialDifference(selectedComponent, selectedMolecule, {}, *externalFieldMolecule + *frameworkMolecule,
                                             system.writeEnergyLog ? &terms : nullptr);
          });

    // Upon acceptance the conformation of the deleted molecule leaves the system, so its intra-molecular
    // energy is removed from the running energies. It does not enter the acceptance rule: the reverse
    // (insertion) move draws the conformation from the ideal-gas Boltzmann distribution, so the intra
    // energy cancels against that generation probability (zero for rigid molecules).
    RunningEnergy internalEnergyOld = system.usesMBX() ? RunningEnergy{}
                                                       : component.intraMolecularPotentials.computeInternalEnergies(
                                                             system.forceField, system.simulationBox, molecule);

    // Increment constructed swap deletion move counts
    component.mc_moves_statistics.addConstructed(move, 1);

    // Calculate the acceptance probability
    double fugacity = component.molFraction * component.fugacityCoefficient.value_or(1.0) * system.pressure;
    // (a reservoir of no fugacity takes every deletion: see 'logSwapPrefactor')
    const double logPreFactor =
        MC_Moves::logSwapPrefactor(double(system.numberOfIntegerMoleculesPerComponent[selectedComponent]),
                                   system.beta * fugacity * system.simulationBox.volume);
    // the reverse insertion draws the conformation from the molecule's own ideal-gas distribution: the Ewald
    // compensation of its intramolecular pairs is not part of that generation probability (see
    // 'System::intraCoulombScalingEnergy')
    // The exponent is added to the logarithm of the prefactor and held to the range of a double: the Boltzmann
    // factor of a strongly bound ion underflowed to zero before the prefactor could bring it back.
    const double intraCorrection = mbxSingleTest ? 0.0 : system.intraCoulombScalingEnergy(molecule);
    const double acceptanceEnergy = energyDifference.potentialEnergy() - intraCorrection;
    const double logPhysical = logPreFactor - system.beta * acceptanceEnergy;
    const double Pacc = MC_Moves::biasedAcceptance(logPhysical, 0.0).physical;
    std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[selectedComponent];

    // Check if TMMC is enabled and if new state is below minimum macrostate
    if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN <= system.tmmc.minMacrostate)
    {
      return {std::nullopt, double3(Pacc, 1.0 - Pacc, 0.0)};
    }

    const std::size_t newN = oldN == 0 ? 0 : oldN - 1;
    double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : system.tmmcIntegerSwapBiasFactor(selectedComponent, newN, oldN);

    // Apply acceptance/rejection rule
    double acceptanceProbability = Pacc;
    if (stageOne.decision(MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc)) &&
        stageOne.secondDecision(system.acceptMBX(
            random, move, selectedComponent, selectedMolecule, {}, *externalFieldMolecule + *frameworkMolecule,
            acceptanceEnergy, energyDifference, system.writeEnergyLog ? &terms : nullptr, &acceptanceProbability)))
    {
      // Move accepted; update acceptance statistics
      component.mc_moves_statistics.addAccepted(move, 1);

      // Accept Ewald move and delete molecule from system
      Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);

      // Apply the field changes on the remaining molecules before the deleted molecule (and its field) is removed.
      if (system.forceField.computePolarization && !system.forceField.omitInterPolarization)
      {
        std::span<double3> storedElectricField = system.spanOfMoleculeElectricField();
        for (std::size_t i = 0; i < storedElectricField.size(); ++i)
        {
          storedElectricField[i] += electricFieldNeighborDelta[i];
        }
      }

      system.deleteMolecule(selectedComponent, selectedMolecule, molecule);

      // The caller subtracts the returned energy from the running energies.
      if (system.writeEnergyLog)
      {
        const RunningEnergy difference = energyDifference - internalEnergyOld;
        system.writeAcceptedEnergyLog("deletion", selectedComponent, system.runningEnergies + difference,
                                      system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{},
                                      difference.potentialEnergy(), acceptanceProbability);
      }
      return {-(energyDifference - internalEnergyOld), double3(Pacc, 1.0 - Pacc, 0.0)};
    };
    return {std::nullopt, double3(Pacc, 1.0 - Pacc, 0.0)};
  }

  // No molecules to delete; return default values
  return {std::nullopt, double3(0.0, 1.0, 0.0)};
}
