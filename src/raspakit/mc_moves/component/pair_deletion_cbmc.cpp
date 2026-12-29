module;

module mc_moves_pair_deletion_cbmc;

import std;

import double3;
import component;
import atom;
import cbmc;
import randomnumbers;
import system;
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

// Polarization energy change when the pair (molecule A, molecule B) is removed. The two removed molecules lose their
// own polarization energy (evaluated with their full stored field, which already contains the framework, reciprocal
// and inter-molecular contributions) and, when inter-molecular polarization is active, the field on all remaining
// molecules changes because A and B disappear. The resulting field change on the remaining molecules is returned in
// \p electricFieldNeighborDelta so the caller can commit it on acceptance.
//
// The fields worked out here are those of the fixed framework (in real space and from its own spectrum) and of the
// molecules among each other in real space. The real-space part of bond dipoles, the reciprocal field of the guests
// (UseEwaldGuestPolarization) and that of mobile framework atoms ('fixedFrameworkStoredEik' holds the fixed atoms
// only) are not in them, as they are not in the Fourier steps of the two moves below, which do not go through
// MC_Moves::ElectrostaticTrial. None of the three can be asked
// of a pair deletion: System::validateBondDipoles (run by the constructor of a system and, through
// InputReader::validateElectrostatics, by the input reader and the set-up of the drivers) refuses PairSwap and
// PairSwapCBMC for a system with bond dipoles and for one whose polarization follows the live reciprocal field
// ('usesLivePolarization': UseEwaldGuestPolarization, or a framework with mobile atoms). For the polarization by a
// fixed framework that remains, 'frameworkFieldEik()' is 'fixedFrameworkStoredEik'.
static RunningEnergy pairDeletionPolarizationDifference(System& system, std::size_t selectedComponent,
                                                        std::size_t selectedMolecule, std::size_t componentB,
                                                        std::size_t selectedMoleculeB, std::span<Atom> moleculeA,
                                                        std::span<Atom> moleculeB, std::span<const Atom> oldMoleculeA,
                                                        std::span<const Atom> oldMoleculeB,
                                                        std::vector<double3>& electricFieldNeighborDelta)
{
  RunningEnergy polarizationDifference;
  if (!system.forceField.computePolarization) return polarizationDifference;

  if (!system.forceField.omitInterPolarization)
  {
    std::span<double3> storedFieldA = system.spanElectricFieldOld(selectedComponent, selectedMolecule);
    std::span<double3> storedFieldB = system.spanElectricFieldOld(componentB, selectedMoleculeB);
    polarizationDifference =
        Interactions::computePolarizationEnergyDifference(system.forceField, {}, storedFieldA, {}, moleculeA) +
        Interactions::computePolarizationEnergyDifference(system.forceField, {}, storedFieldB, {}, moleculeB);

    electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));
    std::vector<double3> removedFieldA(moleculeA.size());
    std::vector<double3> removedFieldB(moleculeB.size());
    [[maybe_unused]] std::optional<RunningEnergy> eA =
        Interactions::computeInterMolecularPolarizationElectricFieldDifference(
            system.forceField, system.simulationBox, electricFieldNeighborDelta, std::span<double3>{}, removedFieldA,
            system.spanOfMoleculeAtoms(), {}, oldMoleculeA);
    [[maybe_unused]] std::optional<RunningEnergy> eB =
        Interactions::computeInterMolecularPolarizationElectricFieldDifference(
            system.forceField, system.simulationBox, electricFieldNeighborDelta, std::span<double3>{}, removedFieldB,
            system.spanOfMoleculeAtoms(), {}, oldMoleculeB);

    // The two removed molecules must not appear in the neighbor sum; their own change is already accounted for above.
    std::span<Atom> allAtoms = system.spanOfMoleculeAtoms();
    std::size_t offsetA = static_cast<std::size_t>(moleculeA.data() - allAtoms.data());
    for (std::size_t k = 0; k < moleculeA.size(); ++k) electricFieldNeighborDelta[offsetA + k] = double3(0.0, 0.0, 0.0);
    std::size_t offsetB = static_cast<std::size_t>(moleculeB.data() - allAtoms.data());
    for (std::size_t k = 0; k < moleculeB.size(); ++k) electricFieldNeighborDelta[offsetB + k] = double3(0.0, 0.0, 0.0);

    polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
        system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
        system.spanOfMoleculeAtoms());
  }
  else
  {
    std::vector<double3> oldElectricFieldA = std::vector<double3>(moleculeA.size());
    std::vector<double3> oldElectricFieldB = std::vector<double3>(moleculeB.size());

    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), {}, oldElectricFieldA,
                                                                  {}, oldMoleculeA);
    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, {}, oldElectricFieldA, {}, oldMoleculeA);
    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), {}, oldElectricFieldB,
                                                                  {}, oldMoleculeB);
    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, {}, oldElectricFieldB, {}, oldMoleculeB);

    polarizationDifference =
        Interactions::computePolarizationEnergyDifference(system.forceField, {}, oldElectricFieldA, {}, moleculeA) +
        Interactions::computePolarizationEnergyDifference(system.forceField, {}, oldElectricFieldB, {}, moleculeB);
  }

  return polarizationDifference;
}

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::pairDeletionMoveCBMC(RandomNumber& random, System& system,
                                                                                std::size_t selectedComponent,
                                                                                std::size_t selectedMolecule)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  Component& componentA = system.components[selectedComponent];

  if (!componentA.pairComponentId.has_value() || !componentA.maximumPairDistance.has_value())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  const std::size_t componentB = componentA.pairComponentId.value();
  // an out-of-range partner is refused as in the pair insertion (the partner was indexed unchecked)
  if (selectedComponent >= componentB || componentB >= system.components.size())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }
  // the member of the pair whose count is the TMMC macrostate, the driving component or its partner: the pair
  // changes that count by one either way, the ordinary step of the matrix (System::pairSwapTMMCMember)
  const std::optional<std::size_t> tmmcMember = system.pairSwapTMMCMember(selectedComponent);

  Component& componentBRef = system.components[componentB];
  const double R_max = componentA.maximumPairDistance.value();
  // a sphere wider than the box wraps onto itself: the insertion would propose images the deletion counts once
  if (R_max <= 0.0 || !system.pairSphereFitsBox(R_max))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  componentA.mc_moves_statistics.addTrial(Move::Types::PairSwapCBMC, 1);

  if (system.numberOfIntegerMoleculesPerComponent[selectedComponent] == 0)
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  if (system.numberOfIntegerMoleculesPerComponent[componentB] == 0)
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  // A cross-linked molecule can not leave the system while it is bonded to another molecule.
  if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  std::span<Atom> moleculeAAtoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  const double3 positionA = moleculeAAtoms[system.components[selectedComponent].startingBead].position;

  // integer molecules are stored after the fractional molecules of a component
  const std::size_t firstIntegerMoleculeB = system.numberOfFractionalMoleculesPerComponent[componentB];

  // Select uniformly from all integer partners within R_max, using minimum-image distances.
  std::vector<std::size_t> partnerMolecules;
  for (std::size_t moleculeB = firstIntegerMoleculeB; moleculeB < system.numberOfMoleculesPerComponent[componentB];
       ++moleculeB)
  {
    std::span<Atom> moleculeBAtoms = system.spanOfMolecule(componentB, moleculeB);
    const double3 dr = system.simulationBox.applyPeriodicBoundaryConditions(
        positionA - moleculeBAtoms[system.components[componentB].startingBead].position);
    if (dr.length() <= R_max)
    {
      partnerMolecules.push_back(moleculeB);
    }
  }

  if (partnerMolecules.empty())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  const std::size_t numberOfPartners = partnerMolecules.size();
  const std::size_t selectedMoleculeB = partnerMolecules[random.uniform_integer(0, numberOfPartners - 1)];
  if (system.crossLinks.moleculeIsLinked(componentB, selectedMoleculeB))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }
  std::span<Atom> moleculeA = system.spanOfMolecule(selectedComponent, selectedMolecule);
  std::span<Atom> moleculeB = system.spanOfMolecule(componentB, selectedMoleculeB);

  const double3 dr = system.simulationBox.applyPeriodicBoundaryConditions(
      moleculeA[componentA.startingBead].position - moleculeB[componentBRef.startingBead].position);
  const double r = dr.length();
  if (r <= 0.0 || r > R_max)
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  std::vector<Atom> backgroundWithoutPair;
  backgroundWithoutPair.reserve(system.spanOfMoleculeAtoms().size());

  for (std::size_t component = 0; component < system.components.size(); ++component)
  {
    // include all molecules (fractional ones as well) except the pair that is being deleted
    for (std::size_t molecule = 0; molecule < system.numberOfMoleculesPerComponent[component]; ++molecule)
    {
      if ((component == selectedComponent && molecule == selectedMolecule) ||
          (component == componentB && molecule == selectedMoleculeB))
      {
        continue;
      }
      std::span<Atom> atoms = system.spanOfMolecule(component, molecule);
      backgroundWithoutPair.insert(backgroundWithoutPair.end(), atoms.begin(), atoms.end());
    }
  }

  std::vector<Atom> backgroundForB = backgroundWithoutPair;
  backgroundForB.insert(backgroundForB.end(), moleculeA.begin(), moleculeA.end());

  const CBMC::GrowContext retraceContextB = system.makeGrowContext(backgroundForB);

  const CBMC::GrowContext retraceContextA = system.makeGrowContext(backgroundWithoutPair);

  CBMC::RetraceResult retraceDataB =
      timed(system, componentA, Move::Types::PairSwapCBMC, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::retraceMolecule(random, retraceContextB, componentBRef, moleculeB,
                                           {.firstBead = CBMC::FirstBeadScheme::Fixed});
            });

  CBMC::RetraceResult retraceDataA =
      timed(system, componentA, Move::Types::PairSwapCBMC, Move::Timing::NonEwald,
            [&] { return CBMC::retraceMolecule(random, retraceContextA, componentA, moleculeA); });
  const std::span<const Atom> oldMoleculeA = std::span<const Atom>(moleculeA.data(), moleculeA.size());
  const std::span<const Atom> oldMoleculeB = std::span<const Atom>(moleculeB.data(), moleculeB.size());

  // (the electrostatics of the pair is put together by hand, as in the pair insertion: see the note there, and at
  // 'pairDeletionPolarizationDifference' above, for the terms it leaves out and why none of them can be asked of
  // this move)
  const auto savedStoredEik = system.storedEik;
  const auto savedTrialEik = system.trialEik;

  time_begin = std::chrono::steady_clock::now();
  RunningEnergy energyFourierDifferenceB = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, {}, oldMoleculeB, system.ewaldMoveNetCharge(),
      system.ewaldMoveChargeDerivative(oldMoleculeB));
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  RunningEnergy energyFourierDifferenceA = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, {}, oldMoleculeA,
      system.ewaldMoveNetCharge() -
          (system.forceField.omitInterInteractions ? 0.0 : system.components[componentB].netCharge),
      // the dU/dlambda-tagged charge besides A and B (B was taken out by step B)
      system.ewaldMoveChargeDerivative(std::array<std::span<const Atom>, 2>{std::span<const Atom>(oldMoleculeA),
                                                                            std::span<const Atom>(oldMoleculeB)},
                                       {}));
  system.storedEik = savedStoredEik;
  system.trialEik = savedTrialEik;
  RunningEnergy energyFourierDifference = energyFourierDifferenceA + energyFourierDifferenceB;
  time_end = std::chrono::steady_clock::now();
  system.mc_moves_cputime[Move::Types::PairSwapCBMC][Move::Timing::Ewald] += (time_end - time_begin);
  componentA.mc_moves_cputime[Move::Types::PairSwapCBMC][Move::Timing::Ewald] += (time_end - time_begin);

  RunningEnergy tailEnergyDifference =
      timed(system, componentA, Move::Types::PairSwapCBMC, Move::Timing::Tail,
            [&]
            {
              // Each molecule against the background it was retraced against: A against the molecules without the
              // pair, B against those plus A, so the A-B tail cross term is removed exactly once (the full molecule
              // span still contains both and would subtract it twice).
              return Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, backgroundWithoutPair, {}, oldMoleculeA) +
                     Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, backgroundForB, {}, oldMoleculeB) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), {}, oldMoleculeA) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), {}, oldMoleculeB);
            });

  std::vector<double3> electricFieldNeighborDelta;
  RunningEnergy polarizationDifference =
      pairDeletionPolarizationDifference(system, selectedComponent, selectedMolecule, componentB, selectedMoleculeB,
                                         moleculeA, moleculeB, oldMoleculeA, oldMoleculeB, electricFieldNeighborDelta);

  // Ewald, tail and polarization energy differences in log space (see the pair insertion)
  const double logCorrectionFactorEwald =
      -system.beta * (energyFourierDifference.potentialEnergy() + tailEnergyDifference.potentialEnergy() +
                      polarizationDifference.potentialEnergy());

  // Reverse of the insertion's radial proposal (r uniform in [0, R_max]): bias R_max^2 / (3 r^2)
  // relative to the sphere-volume factor V_s, as a logarithm (r is above nought here).
  const double logDistanceBias = -(std::log(3.0) + 2.0 * std::log(r / R_max));
  const double sphereVolume = (4.0 / 3.0) * std::numbers::pi * R_max * R_max * R_max;

  const double logIdealGasA = componentA.logIdealGasRosenbluthWeight();
  const double logIdealGasB = componentBRef.logIdealGasRosenbluthWeight();

  const std::size_t N_A = system.numberOfIntegerMoleculesPerComponent[selectedComponent];
  // Rosenbluth weights through their exact logarithms (raw weights of long chains underflow to zero,
  // which would turn the quotient below into +inf).
  const double logRosenbluthWeight = retraceDataA.logRosenbluthWeight + retraceDataB.logRosenbluthWeight;

  // Exact reciprocal of the insertion prefactor: N_A/(beta*f_A*V) for A and k/(beta*f_B*V_s) for B.
  // (a reservoir of no fugacity takes every deletion: see 'logInsertionPrefactor')
  // Each factor is taken as a logarithm of its own, by the function the swap of a single molecule uses, and the
  // radial bias is added as a logarithm. The products beta * f_A * V and beta * f_B * V_s were formed first: for
  // the fugacity of an ion far below that of its partner the product of the small one is below the range of a
  // double, nought in a build that flushes such numbers, and read as a reservoir of no fugacity, which takes every
  // deletion: the box was emptied of its pairs.
  const double logPreFactor =
      -MC_Moves::logInsertionPrefactor(system.beta, componentA.molFraction,
                                       componentA.fugacityCoefficient.value_or(1.0), system.pressure,
                                       system.simulationBox.volume, N_A) -
      MC_Moves::logInsertionPrefactor(system.beta, componentBRef.molFraction,
                                      componentBRef.fugacityCoefficient.value_or(1.0), system.pressure, sphereVolume,
                                      numberOfPartners) +
      logDistanceBias;

  const double Pacc = MC_Moves::boundedExp(logCorrectionFactorEwald + logPreFactor + logIdealGasA + logIdealGasB -
                                           logRosenbluthWeight);

  const std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[tmmcMember.value_or(selectedComponent)];

  // the retrace is done: it is counted as constructed before the window of the transition matrix can turn it down
  componentA.mc_moves_statistics.addConstructed(Move::Types::PairSwapCBMC, 1);

  if (tmmcMember.has_value() && system.tmmc.rejectOutOfBound && oldN <= system.tmmc.minMacrostate)
  {
    return {std::nullopt, double3(Pacc, 1.0 - Pacc, 0.0)};
  }

  const std::size_t newN = oldN == 0 ? 0 : oldN - 1;
  const double biasTransitionMatrix =
      tmmcMember.has_value() ? system.tmmcIntegerSwapBiasFactor(tmmcMember.value(), newN, oldN) : 1.0;

  if (MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc))
  {
    componentA.mc_moves_statistics.addAccepted(Move::Types::PairSwapCBMC, 1);

    // Commit the field changes on the remaining molecules (the removed molecules' own entries were zeroed).
    if (system.forceField.computePolarization && !system.forceField.omitInterPolarization)
    {
      std::span<double3> storedElectricField = system.spanOfMoleculeElectricField();
      for (std::size_t i = 0; i < storedElectricField.size(); ++i)
      {
        storedElectricField[i] += electricFieldNeighborDelta[i];
      }
    }

    Interactions::energyDifferenceEwaldFourier(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                               system.storedEik, system.trialEik, system.forceField,
                                               system.simulationBox, system.components, {}, oldMoleculeB);
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    system.deleteMolecule(componentB, selectedMoleculeB, moleculeB);

    Interactions::energyDifferenceEwaldFourier(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                               system.storedEik, system.trialEik, system.forceField,
                                               system.simulationBox, system.components, {}, oldMoleculeA);
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    system.deleteMolecule(selectedComponent, selectedMolecule, moleculeA);

    return {retraceDataA.energies + retraceDataB.energies - energyFourierDifference - tailEnergyDifference -
                polarizationDifference,
            double3(Pacc, 1.0 - Pacc, 0.0)};
  }

  return {std::nullopt, double3(Pacc, 1.0 - Pacc, 0.0)};
}

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::pairDeletionMove(RandomNumber& random, System& system,
                                                                            std::size_t selectedComponent,
                                                                            std::size_t selectedMolecule)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  Component& componentA = system.components[selectedComponent];

  if (!componentA.pairComponentId.has_value() || !componentA.maximumPairDistance.has_value())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  const std::size_t componentB = componentA.pairComponentId.value();
  // an out-of-range partner is refused as in the pair insertion (the partner was indexed unchecked)
  if (selectedComponent >= componentB || componentB >= system.components.size())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }
  // the member of the pair whose count is the TMMC macrostate, the driving component or its partner: the pair
  // changes that count by one either way, the ordinary step of the matrix (System::pairSwapTMMCMember)
  const std::optional<std::size_t> tmmcMember = system.pairSwapTMMCMember(selectedComponent);

  Component& componentBRef = system.components[componentB];
  const double R_max = componentA.maximumPairDistance.value();
  // a sphere wider than the box wraps onto itself: the insertion would propose images the deletion counts once
  if (R_max <= 0.0 || !system.pairSphereFitsBox(R_max))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  componentA.mc_moves_statistics.addTrial(Move::Types::PairSwap, 1);

  if (system.numberOfIntegerMoleculesPerComponent[selectedComponent] == 0)
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  if (system.numberOfIntegerMoleculesPerComponent[componentB] == 0)
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  // A cross-linked molecule can not leave the system while it is bonded to another molecule.
  if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  std::span<Atom> moleculeAAtoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  const double3 positionA = moleculeAAtoms[system.components[selectedComponent].startingBead].position;

  // integer molecules are stored after the fractional molecules of a component
  const std::size_t firstIntegerMoleculeB = system.numberOfFractionalMoleculesPerComponent[componentB];

  // Select uniformly from all integer partners within R_max, using minimum-image distances.
  std::vector<std::size_t> partnerMolecules;
  for (std::size_t moleculeB = firstIntegerMoleculeB; moleculeB < system.numberOfMoleculesPerComponent[componentB];
       ++moleculeB)
  {
    std::span<Atom> moleculeBAtoms = system.spanOfMolecule(componentB, moleculeB);
    const double3 dr = system.simulationBox.applyPeriodicBoundaryConditions(
        positionA - moleculeBAtoms[system.components[componentB].startingBead].position);
    if (dr.length() <= R_max)
    {
      partnerMolecules.push_back(moleculeB);
    }
  }

  if (partnerMolecules.empty())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  const std::size_t numberOfPartners = partnerMolecules.size();
  const std::size_t selectedMoleculeB = partnerMolecules[random.uniform_integer(0, numberOfPartners - 1)];
  if (system.crossLinks.moleculeIsLinked(componentB, selectedMoleculeB))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }
  std::span<Atom> moleculeA = system.spanOfMolecule(selectedComponent, selectedMolecule);
  std::span<Atom> moleculeB = system.spanOfMolecule(componentB, selectedMoleculeB);

  const double3 dr = system.simulationBox.applyPeriodicBoundaryConditions(
      moleculeA[componentA.startingBead].position - moleculeB[componentBRef.startingBead].position);
  const double r = dr.length();
  if (r <= 0.0 || r > R_max)
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  std::vector<Atom> backgroundWithoutPair;
  backgroundWithoutPair.reserve(system.spanOfMoleculeAtoms().size());

  for (std::size_t component = 0; component < system.components.size(); ++component)
  {
    // include all molecules (fractional ones as well) except the pair that is being deleted
    for (std::size_t molecule = 0; molecule < system.numberOfMoleculesPerComponent[component]; ++molecule)
    {
      if ((component == selectedComponent && molecule == selectedMolecule) ||
          (component == componentB && molecule == selectedMoleculeB))
      {
        continue;
      }
      std::span<Atom> atoms = system.spanOfMolecule(component, molecule);
      backgroundWithoutPair.insert(backgroundWithoutPair.end(), atoms.begin(), atoms.end());
    }
  }

  std::vector<Atom> backgroundForB = backgroundWithoutPair;
  backgroundForB.insert(backgroundForB.end(), moleculeA.begin(), moleculeA.end());

  const CBMC::GrowContext retraceContextB = system.makeGrowContext(backgroundForB);

  const CBMC::GrowContext retraceContextA = system.makeGrowContext(backgroundWithoutPair);

  CBMC::RetraceResult retraceDataB =
      timed(system, componentA, Move::Types::PairSwap, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::retraceMolecule(random, retraceContextB, componentBRef, moleculeB,
                                           {.firstBead = CBMC::FirstBeadScheme::Fixed});
            });

  CBMC::RetraceResult retraceDataA =
      timed(system, componentA, Move::Types::PairSwap, Move::Timing::NonEwald,
            [&] { return CBMC::retraceMolecule(random, retraceContextA, componentA, moleculeA); });
  const std::span<const Atom> oldMoleculeA = std::span<const Atom>(moleculeA.data(), moleculeA.size());
  const std::span<const Atom> oldMoleculeB = std::span<const Atom>(moleculeB.data(), moleculeB.size());

  // (the electrostatics of the pair is put together by hand, as in the pair insertion: see the note there, and at
  // 'pairDeletionPolarizationDifference' above, for the terms it leaves out and why none of them can be asked of
  // this move)
  const auto savedStoredEik = system.storedEik;
  const auto savedTrialEik = system.trialEik;

  time_begin = std::chrono::steady_clock::now();
  RunningEnergy energyFourierDifferenceB = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, {}, oldMoleculeB, system.ewaldMoveNetCharge(),
      system.ewaldMoveChargeDerivative(oldMoleculeB));
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  RunningEnergy energyFourierDifferenceA = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, {}, oldMoleculeA,
      system.ewaldMoveNetCharge() -
          (system.forceField.omitInterInteractions ? 0.0 : system.components[componentB].netCharge),
      // the dU/dlambda-tagged charge besides A and B (B was taken out by step B)
      system.ewaldMoveChargeDerivative(std::array<std::span<const Atom>, 2>{std::span<const Atom>(oldMoleculeA),
                                                                            std::span<const Atom>(oldMoleculeB)},
                                       {}));
  system.storedEik = savedStoredEik;
  system.trialEik = savedTrialEik;
  RunningEnergy energyFourierDifference = energyFourierDifferenceA + energyFourierDifferenceB;
  time_end = std::chrono::steady_clock::now();
  system.mc_moves_cputime[Move::Types::PairSwap][Move::Timing::Ewald] += (time_end - time_begin);
  componentA.mc_moves_cputime[Move::Types::PairSwap][Move::Timing::Ewald] += (time_end - time_begin);

  RunningEnergy tailEnergyDifference =
      timed(system, componentA, Move::Types::PairSwap, Move::Timing::Tail,
            [&]
            {
              // Each molecule against the background it was retraced against: A against the molecules without the
              // pair, B against those plus A, so the A-B tail cross term is removed exactly once (the full molecule
              // span still contains both and would subtract it twice).
              return Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, backgroundWithoutPair, {}, oldMoleculeA) +
                     Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, backgroundForB, {}, oldMoleculeB) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), {}, oldMoleculeA) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), {}, oldMoleculeB);
            });

  std::vector<double3> electricFieldNeighborDelta;
  RunningEnergy polarizationDifference =
      pairDeletionPolarizationDifference(system, selectedComponent, selectedMolecule, componentB, selectedMoleculeB,
                                         moleculeA, moleculeB, oldMoleculeA, oldMoleculeB, electricFieldNeighborDelta);

  // Ewald, tail and polarization energy differences in log space (see the pair insertion)
  const double logCorrectionFactorEwald =
      -system.beta * (energyFourierDifference.potentialEnergy() + tailEnergyDifference.potentialEnergy() +
                      polarizationDifference.potentialEnergy());

  // Reverse of the insertion's uniform-in-sphere proposal: no radial bias.
  const double sphereVolume = (4.0 / 3.0) * std::numbers::pi * R_max * R_max * R_max;

  const double logIdealGasA = componentA.logIdealGasRosenbluthWeight();
  const double logIdealGasB = componentBRef.logIdealGasRosenbluthWeight();

  const std::size_t N_A = system.numberOfIntegerMoleculesPerComponent[selectedComponent];
  // Rosenbluth weights through their exact logarithms (raw weights of long chains underflow to zero,
  // which would turn the quotient below into +inf).
  const double logRosenbluthWeight = retraceDataA.logRosenbluthWeight + retraceDataB.logRosenbluthWeight;

  // Exact reciprocal of the insertion prefactor: N_A/(beta*f_A*V) for A and k/(beta*f_B*V_s) for B.
  // (a reservoir of no fugacity takes every deletion: see 'logInsertionPrefactor'; each factor as a logarithm of
  // its own and not of the product beta * f * V, which is below the range of a double for a small fugacity: see
  // the CBMC move above)
  const double logPreFactor =
      -MC_Moves::logInsertionPrefactor(system.beta, componentA.molFraction,
                                       componentA.fugacityCoefficient.value_or(1.0), system.pressure,
                                       system.simulationBox.volume, N_A) -
      MC_Moves::logInsertionPrefactor(system.beta, componentBRef.molFraction,
                                      componentBRef.fugacityCoefficient.value_or(1.0), system.pressure, sphereVolume,
                                      numberOfPartners);

  const double Pacc = MC_Moves::boundedExp(logCorrectionFactorEwald + logPreFactor + logIdealGasA + logIdealGasB -
                                           logRosenbluthWeight);

  const std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[tmmcMember.value_or(selectedComponent)];

  // the retrace is done: it is counted as constructed before the window of the transition matrix can turn it down
  componentA.mc_moves_statistics.addConstructed(Move::Types::PairSwap, 1);

  if (tmmcMember.has_value() && system.tmmc.rejectOutOfBound && oldN <= system.tmmc.minMacrostate)
  {
    return {std::nullopt, double3(Pacc, 1.0 - Pacc, 0.0)};
  }

  const std::size_t newN = oldN == 0 ? 0 : oldN - 1;
  const double biasTransitionMatrix =
      tmmcMember.has_value() ? system.tmmcIntegerSwapBiasFactor(tmmcMember.value(), newN, oldN) : 1.0;

  if (MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc))
  {
    componentA.mc_moves_statistics.addAccepted(Move::Types::PairSwap, 1);

    // Commit the field changes on the remaining molecules (the removed molecules' own entries were zeroed).
    if (system.forceField.computePolarization && !system.forceField.omitInterPolarization)
    {
      std::span<double3> storedElectricField = system.spanOfMoleculeElectricField();
      for (std::size_t i = 0; i < storedElectricField.size(); ++i)
      {
        storedElectricField[i] += electricFieldNeighborDelta[i];
      }
    }

    Interactions::energyDifferenceEwaldFourier(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                               system.storedEik, system.trialEik, system.forceField,
                                               system.simulationBox, system.components, {}, oldMoleculeB);
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    system.deleteMolecule(componentB, selectedMoleculeB, moleculeB);

    Interactions::energyDifferenceEwaldFourier(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                               system.storedEik, system.trialEik, system.forceField,
                                               system.simulationBox, system.components, {}, oldMoleculeA);
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    system.deleteMolecule(selectedComponent, selectedMolecule, moleculeA);

    return {retraceDataA.energies + retraceDataB.energies - energyFourierDifference - tailEnergyDifference -
                polarizationDifference,
            double3(Pacc, 1.0 - Pacc, 0.0)};
  }

  return {std::nullopt, double3(Pacc, 1.0 - Pacc, 0.0)};
}
