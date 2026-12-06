module;

module mc_moves_reinsertion;

import std;

import mc_moves_acceptance;

import component;
import atom;
import molecule;
import double3;
import double3x3;
import simd_quatd;
import simulationbox;
import cbmc;
import cross_links;
import randomnumbers;
import system;
import energy_status;
import energy_status_inter;
import running_energy;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import forcefield;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_external_field;
import interactions_polarization;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::reinsertionMove(RandomNumber &random, System &system,
                                                       std::size_t selectedComponent, std::size_t selectedMolecule)
{
  Move::Types move = Move::Types::ReinsertionCBMC;
  Component &component = system.components[selectedComponent];

  // Increment move counts for reinsertion CBMC statistics.
  component.mc_moves_statistics.addTrial(move);

  // If no molecules of selected component are present, exit the move.
  if (system.numberOfMoleculesPerComponent[selectedComponent] == 0)
  {
    return std::nullopt;
  }

  // only now: with no molecule of the component the span and the molecule index read past the molecule data
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule& molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  // A cross-linked molecule is held by its links: it is regrown in place with its linked sites kept
  // fixed (a partial regrowth whose placed set is the linked sites), with the links' terms entering
  // the Rosenbluth weights through the tethers of the grow context. Nothing to regrow when every atom
  // is a linked site.
  std::optional<std::vector<std::size_t>> linkedPlacedSet{};
  std::vector<CrossLinkTether> tethers{};
  if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
  {
    linkedPlacedSet = system.crossLinkRegrowthPlacedSet(selectedComponent, selectedMolecule);
    if (!linkedPlacedSet.has_value()) return std::nullopt;
    tethers = system.crossLinkTethers(selectedComponent, selectedMolecule);
  }
  const CBMC::GrowContext context = system.makeGrowContext().withCrossLinkTethers(tethers);
  const CBMC::FirstBeadScheme scheme =
      linkedPlacedSet.has_value() ? CBMC::FirstBeadScheme::AlreadyPlaced : CBMC::FirstBeadScheme::Reinsertion;
  const std::vector<std::size_t> &beadsAlreadyPlaced =
      linkedPlacedSet.has_value() ? linkedPlacedSet.value() : CBMC::noBeadsAlreadyPlaced;

  // Attempt to grow the molecule using CBMC reinsertion.
  std::optional<CBMC::GrowResult> growData =
      timed(system, component, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::regrowMolecule(random, context, component, molecule, molecule_atoms,
                                          {.firstBead = scheme, .beadsAlreadyPlaced = beadsAlreadyPlaced});
            });

  // If growth was unsuccessful, exit the move.
  if (!growData) return std::nullopt;

  // Get the new molecule configuration.
  std::span<const Atom> newMolecule = std::span(growData->atoms.begin(), growData->atoms.end());

  std::vector<Atom> old_molecule = std::vector(molecule_atoms.begin(), molecule_atoms.end());
  std::vector<double3> old_electric_field = std::vector<double3>(old_molecule.size());
  std::vector<double3> new_electric_field = std::vector<double3>(old_molecule.size());

  // Increment the constructed moves count.
  component.mc_moves_statistics.addConstructed(move);

  // Retrace the old molecule configuration using CBMC retracing.
  CBMC::RetraceResult retraceData = timed(system, component, move, Move::Timing::NonEwald,
                                          [&]
                                          {
                                            return CBMC::retraceMolecule(random, context, component, molecule_atoms,
                                                                         {.firstBead = scheme,
                                                                          .logStoredR = growData->firstBeadLogStoredR,
                                                                          .beadsAlreadyPlaced = beadsAlreadyPlaced});
                                          });

  // Compute the energy difference in the Fourier space due to Ewald summation.
  RunningEnergy energyFourierDifference =
      timed(system, component, move, Move::Timing::Ewald,
            [&]
            {
              return Interactions::energyDifferenceEwaldFourier(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                                system.storedEik, system.trialEik, system.forceField,
                                                                system.simulationBox, system.components, newMolecule, molecule_atoms);
            });

  std::vector<double3> electricFieldNeighborDelta;
  RunningEnergy polarizationDifference;
  if (system.forceField.computePolarization)
  {
    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), new_electric_field,
                                                                  old_electric_field, growData->atoms, old_molecule);

    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, new_electric_field, old_electric_field,
        growData->atoms, old_molecule);

    // Molecule-molecule polarization: add the inter-molecular field on the reinserted molecule and the change of
    // the field on every other molecule (the inter-molecular energy is already accounted for through CBMC, so the
    // returned energy is intentionally discarded here).
    if (!system.forceField.omitInterPolarization)
    {
      electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));
      [[maybe_unused]] std::optional<RunningEnergy> interPolarizationEnergy =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, electricFieldNeighborDelta, new_electric_field,
              old_electric_field, system.spanOfMoleculeAtoms(), growData->atoms, old_molecule);
    }

    // Compute polarization energy difference
    polarizationDifference = Interactions::computePolarizationEnergyDifference(
        system.forceField, new_electric_field, old_electric_field, growData->atoms, old_molecule);

    if (!system.forceField.omitInterPolarization)
    {
      polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
          system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
          system.spanOfMoleculeAtoms());
    }
  }

  // Metropolis acceptance with the weight ratio evaluated in log space: the raw Rosenbluth weights of a
  // long chain underflow to zero (their product spans hundreds of exp(-beta u) factors), which turns the
  // raw quotient into 0/0 = NaN (silent reject) or x/0 = inf (unconditional accept). The log difference
  // is exact for any chain length.
  double logAcceptance =
      -system.beta * (energyFourierDifference.potentialEnergy() + polarizationDifference.potentialEnergy()) +
      growData->logRosenbluthWeight - retraceData.logRosenbluthWeight;
  RunningEnergy targetDifference;
  std::array<double, 7> terms{};
  if (system.usesMBX())
  {
    const RunningEnergy proposalDifference = growData->energies - retraceData.energies;
    targetDifference = timed(system, component, move, Move::Timing::MBX,
        [&]
        {
          return system.mbxTrialDifference(selectedComponent, selectedMolecule, newMolecule, proposalDifference,
                                           system.writeEnergyLog ? &terms : nullptr);
        });
    logAcceptance = growData->logRosenbluthWeight - retraceData.logRosenbluthWeight -
                    system.beta * (targetDifference.potentialEnergy() - proposalDifference.potentialEnergy());
  }

  // Apply Metropolis acceptance criterion.
  // the exponent held to the range of a double: a regrowth out of a high-energy state overflowed to infinity
  if (random.uniform() < MC_Moves::boundedExp(logAcceptance))
  {
    // Move is accepted; update statistics and state.
    component.mc_moves_statistics.addAccepted(move);

    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    std::copy(newMolecule.begin(), newMolecule.end(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);

    if (system.forceField.computePolarization)
    {
      if (!system.forceField.omitInterPolarization)
      {
        std::span<double3> storedElectricField = system.spanOfMoleculeElectricField();
        for (std::size_t i = 0; i < storedElectricField.size(); ++i)
        {
          storedElectricField[i] += electricFieldNeighborDelta[i];
        }
      }

      std::span<double3> electricFieldMolecule = system.spanElectricFieldOld(selectedComponent, selectedMolecule);
      std::copy(new_electric_field.begin(), new_electric_field.end(), electricFieldMolecule.begin());
    }

    // the grown record carries the new center of mass and orientation; the position of the molecule in the atom
    // array is unchanged and is not part of a grow result
    const std::size_t atomIndex = molecule.atomIndex;
    molecule = growData->molecule;
    molecule.atomIndex = atomIndex;

    if (system.writeEnergyLog)
    {
      const RunningEnergy difference = system.usesMBX()
                   ? targetDifference
                   : (growData->energies - retraceData.energies) + energyFourierDifference + polarizationDifference;
      system.writeAcceptedEnergyLog("reinsertion", selectedComponent, system.runningEnergies + difference,
                                    system.usesMBX() ? std::span<const double>(terms) : std::span<const double>{},
                                    difference.potentialEnergy(), MC_Moves::boundedExp(logAcceptance));
    }
    return system.usesMBX()
               ? targetDifference
               : (growData->energies - retraceData.energies) + energyFourierDifference + polarizationDifference;
  };

  // Move is rejected.
  return std::nullopt;
}
