module;

module mc_moves_insertion;

import std;
import mbx_proposal_performance;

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
import interactions_ewald;
import interactions_external_field;
import interactions_polarization;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;
import intra_molecular_potentials;

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::insertionMove(RandomNumber& random, System& system,
                                                                         std::size_t selectedComponent)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  Move::Types move = Move::Types::Swap;
  MBXStageOneScope stageOne(
      &system, move, [&] { return system.usesMBX() && !system.mbxSingleTest(move, selectedComponent); }, 0);
  Component& component = system.components[selectedComponent];

  // Set trial moleculeId to something that does not overlap with the current molecules
  // The 'insertMolecule' routine will place it after the last molecule of the component
  std::size_t selectedMolecule = system.numberOfMolecules();

  // Update swap insertion move counts.
  component.mc_moves_statistics.addTrial(move, 0);

  // Generate a trial molecule with a random position inside the simulation box.
  std::pair<Molecule, std::vector<Atom>> trialMolecule =
      system.equilibratedIdealGasMoleculeRandomInBox(random, selectedComponent);

  std::vector<double3> electricFieldMoleculeNew(trialMolecule.second.size());
  std::vector<double3> electricFieldNeighborDelta;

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
        system.spanOfFrameworkAtoms(), electricFieldMoleculeNew, {}, trialMolecule.second, {});
  }
  else
  {
    frameworkMolecule = Interactions::computeFrameworkMoleculeEnergyDifference(
        system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
        system.frameworkCellList(), system.spanOfFrameworkAtoms(), trialMolecule.second, {});
  }
  if (!frameworkMolecule.has_value()) return {std::nullopt, double3(0.0, 1.0, 0.0)};

  // compute molecule-molecule energy contribution (and, for molecule-molecule polarization, the electric field on
  // the inserted molecule as well as the change of the field on every existing molecule)
  std::optional<RunningEnergy> interMolecule;
  // With MBX the classical force field proposes and MBX decides on what it accepts ('System::acceptMBX'), unless
  // the move is tested once on the MBX energy (a swap the transition matrix records): of the classical energy
  // between the molecules only the overlap is then used, which keeps a trial out of the short distances the
  // polynomials of MBX were not fitted for.
  const bool mbxSingleTest = system.mbxSingleTest(move, selectedComponent);
  if (system.forceField.computePolarization && !system.forceField.omitInterPolarization)
  {
    electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));
    interMolecule = Interactions::computeInterMolecularPolarizationElectricFieldDifference(
        system.forceField, system.simulationBox, electricFieldNeighborDelta, electricFieldMoleculeNew,
        std::span<double3>{}, system.spanOfMoleculeAtoms(), trialMolecule.second, {});
  }
  else
  {
    interMolecule = Interactions::computeInterMolecularEnergyDifference(
        system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), trialMolecule.second,
        {});
  }
  if (!interMolecule.has_value()) return {std::nullopt, double3(0.0, 1.0, 0.0)};

  // Compute Ewald Fourier energy difference and update CPU time statistics.
  time_begin = std::chrono::steady_clock::now();
  RunningEnergy energyFourierDifference;
  if (system.forceField.computePolarization)
  {
    energyFourierDifference = Interactions::energyDifferenceEwaldFourier(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, system.components, electricFieldMoleculeNew, {},
        trialMolecule.second, {}, system.ewaldMoveNetCharge(), system.ewaldMoveChargeDerivative({}));
  }
  else
  {
    energyFourierDifference = Interactions::energyDifferenceEwaldFourier(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
        system.simulationBox, system.components, trialMolecule.second, {}, system.ewaldMoveNetCharge(),
        system.ewaldMoveChargeDerivative({}));
  }
  time_end = std::chrono::steady_clock::now();

  component.mc_moves_cputime[move][Move::Timing::Ewald] += (time_end - time_begin);
  system.mc_moves_cputime[move][Move::Timing::Ewald] += (time_end - time_begin);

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
  if (system.forceField.computePolarization)
  {
    // Polarization energy of the inserted molecule
    polarizationDifference = Interactions::computePolarizationEnergyDifference(
        system.forceField, electricFieldMoleculeNew, {}, trialMolecule.second, {});

    // Polarization energy change of all existing molecules whose field changes due to the insertion
    if (!system.forceField.omitInterPolarization)
    {
      polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
          system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
          system.spanOfMoleculeAtoms());
    }
  }

  // get the total difference in energy
  RunningEnergy energyDifference = externalFieldMolecule.value() + frameworkMolecule.value() + interMolecule.value() +
                                   energyFourierDifference + tailEnergyDifference + polarizationDifference;
  std::array<double, 7> terms{};
  if (mbxSingleTest)
    energyDifference = timed(system, component, move, Move::Timing::MBX,
        [&]
        {
          return system.mbxTrialDifference(selectedComponent, std::nullopt, trialMolecule.second, *externalFieldMolecule + *frameworkMolecule,
                                           system.writeEnergyLog ? &terms : nullptr);
        });

  // The intra-molecular energy of the inserted conformation enters the running energies but not the
  // acceptance rule: the conformation is drawn from the ideal-gas Boltzmann distribution
  // exp(-beta * U_intra), so its intra energy cancels against the generation probability (zero for
  // rigid molecules).
  RunningEnergy internalEnergyNew = system.usesMBX()
                                        ? RunningEnergy{}
                                        : component.intraMolecularPotentials.computeInternalEnergies(
                                              system.forceField, system.simulationBox, trialMolecule.second);

  double fugacity = component.molFraction * component.fugacityCoefficient.value_or(1.0) * system.pressure;
  double preFactor = system.beta * fugacity * system.simulationBox.volume /
                     double(1 + system.numberOfIntegerMoleculesPerComponent[selectedComponent]);
  // the conformation is a sample of the molecule's own ideal-gas distribution: the Ewald compensation of its
  // intramolecular pairs is not part of the generation probability (see 'System::intraCoulombScalingEnergy')
  // The exponent is added to the logarithm of the prefactor and held to the range of a double: the Boltzmann
  // factor of a strongly bound ion overflowed on its own, and a prefactor of zero times that is not a number.
  const double intraCorrection = mbxSingleTest ? 0.0 : system.intraCoulombScalingEnergy(trialMolecule.second);
  const double acceptanceEnergy = energyDifference.potentialEnergy() + intraCorrection;
  double Pacc = MC_Moves::biasedAcceptance(preFactor, -system.beta * acceptanceEnergy, 0.0).physical;
  std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[selectedComponent];

  // Calculate acceptance probability and bias from the transition matrix.
  if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN >= system.tmmc.maxMacrostate)
  {
    return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
  }

  const std::size_t newN = oldN == std::numeric_limits<std::size_t>::max() ? oldN : oldN + 1;
  double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : system.tmmcIntegerSwapBiasFactor(selectedComponent, newN, oldN);

  // apply acceptance/rejection rule
  double acceptanceProbability = Pacc;
  if (stageOne.decision(MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc)) &&
      stageOne.secondDecision(system.acceptMBX(random, move, selectedComponent, std::nullopt, trialMolecule.second,
                                               *externalFieldMolecule + *frameworkMolecule, acceptanceEnergy,
                                               energyDifference, system.writeEnergyLog ? &terms : nullptr,
                                               &acceptanceProbability)))
  {
    component.mc_moves_statistics.addAccepted(move, 0);

    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);

    if (system.forceField.computePolarization)
    {
      // Apply the field changes on the existing molecules before the new molecule (and its field) is appended.
      if (!system.forceField.omitInterPolarization)
      {
        std::span<double3> storedElectricField = system.spanOfMoleculeElectricField();
        for (std::size_t i = 0; i < storedElectricField.size(); ++i)
        {
          storedElectricField[i] += electricFieldNeighborDelta[i];
        }
      }

      system.insertMoleculePolarization(selectedComponent, trialMolecule.first, trialMolecule.second,
                                        electricFieldMoleculeNew);
    }
    else
    {
      system.insertMolecule(selectedComponent, trialMolecule.first, trialMolecule.second);
    }

    if (system.writeEnergyLog)
    {
      const RunningEnergy difference = energyDifference + internalEnergyNew;
      system.writeAcceptedEnergyLog("insertion", selectedComponent, system.runningEnergies + difference,
                                    system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{},
                                    difference.potentialEnergy(), acceptanceProbability);
    }
    return {energyDifference + internalEnergyNew, double3(0.0, 1.0 - Pacc, Pacc)};
  };

  return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
}
