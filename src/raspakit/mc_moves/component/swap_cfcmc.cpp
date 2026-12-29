module;

module mc_moves_swap_cfcmc;

import std;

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
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_external_field;
import interactions_polarization;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;
import scaling;
import intra_molecular_potentials;

namespace
{
bool recordsLambdaChain(const System& system, std::size_t selectedComponent, bool insertionDisabled,
                        bool deletionDisabled)
{
  return system.tmmcTracks(selectedComponent) && system.tmmc.lambdaChain() && !insertionDisabled && !deletionDisabled;
}

double3 lambdaHopTMMCPacc(const System& system, std::size_t selectedComponent, bool insertionDisabled,
                          bool deletionDisabled, std::size_t newBin, std::size_t oldBin, double physicalPacc)
{
  if (!recordsLambdaChain(system, selectedComponent, insertionDisabled, deletionDisabled))
    return double3(0.0, 0.0, 0.0);
  if (newBin >= oldBin) return double3(0.0, 1.0 - physicalPacc, physicalPacc);
  return double3(physicalPacc, 1.0 - physicalPacc, 0.0);
}
}  // namespace

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::swapMove_CFCMC(RandomNumber& random, System& system,
                                                                          std::size_t selectedComponent,
                                                                          bool insertionDisabled, bool deletionDisabled,
                                                                          LambdaTrial* trial)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  Move::Types move = Move::Types::SwapCFCMC;
  Component& component = system.components[selectedComponent];

  // Retrieve lambda parameters and select a new lambda bin for the move
  PropertyLambdaProbabilityHistogram& lambda = component.lambdaGC;

  // A plain N chain (the matrix has no lambda dimension) under a lambda with several bins: the hops inside a
  // macrostate are flattened by the Wang-Landau factors of the histogram, which the matrix does not see, and the
  // endpoint crossings alone were recorded as the N -> N +/- 1 transitions. Their ratio then carries
  // exp(eta_last - eta_0), the excess chemical potential itself, which was so erased from ln Pi. The input
  // reader gives such a run the (N, lambda) chain; a system put together in code without it is refused here,
  // as the CFCMC pair and group swaps are (System::cfcmcSwapFitsTMMC). The Widom form of the move (no
  // insertion, no deletion) never crosses an endpoint and records nothing: it stays.
  if (!system.tmmc.joint && !system.tmmc.lambdaChain() && !(insertionDisabled && deletionDisabled) &&
      !system.cfcmcSwapFitsTMMC(selectedComponent, lambda))
  {
    return {std::nullopt, double3(0.0, 0.0, 0.0)};
  }
  std::size_t oldBin = lambda.currentBin;
  const auto coupling = [&](std::size_t bin)
  {
    // A BET occupancy scout can retain physical couplings with TMMC disabled.
    if (!system.tmmc.lambdaGrid.empty() && selectedComponent == system.tmmcComponent())
      return system.tmmc.coupling(bin, lambda.delta);
    return lambda.delta * static_cast<double>(bin);
  };
  double maxChange = component.mc_moves_statistics.getMaxChange(move, 2);
  std::make_signed_t<std::size_t> selectedNewBin = lambda.selectNewBin(random, trial ? 0.0 : maxChange);
  if (recordsLambdaChain(system, selectedComponent, insertionDisabled, deletionDisabled))
  {
    const bool up = random.uniform() < 0.5;
    selectedNewBin = static_cast<std::make_signed_t<std::size_t>>(oldBin) + (up ? 1 : -1);
    system.tmmc.recordLambdaAttempt(system.numberOfIntegerMoleculesPerComponent[selectedComponent], oldBin, up);
  }
  // Register before any overlap or empty-box rejection. Both directions have probability 1/2. The direction is
  // that of the step that is made: it was taken from the first draw, which a recorded (N, lambda) chain replaces
  // above. The two do not meet today (the observer is the reweighted-histogram driver, which refuses a transition
  // matrix), so this changed no result.
  if (trial) *trial = {oldBin, selectedNewBin > static_cast<std::make_signed_t<std::size_t>>(oldBin) ? 1 : -1, 0.0};
  std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[selectedComponent];

  // The Widom form of the move (lambda moves only) is tuned through the lambda channel of the swap statistics and
  // reported under its own name as well: its trials and acceptances were booked on the swap move alone, which a
  // run with only the Widom move does not list, and a step past either end was left out of the trials.
  const bool widomForm = insertionDisabled && deletionDisabled;
  const auto countWidomWallRejection = [&]
  {
    if (!widomForm) return;
    component.mc_moves_statistics.addTrial(move, 2);
    component.mc_moves_statistics.addTrial(Move::Types::WidomCFCMC);
  };

  std::size_t indexFractionalMolecule =
      system.indexOfFractionalMoleculeForMove(Move::Types::SwapCFCMC, selectedComponent);

  if (selectedNewBin >= std::make_signed_t<std::size_t>(lambda.numberOfSamplePoints))  // Insertion move
  {
    if (insertionDisabled)
    {
      // a step of the Widom form past the end of the lambda path: a refused lambda move, counted as one
      countWidomWallRejection();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Steps for insertion Lambda_new = 1 + epsilon
    // ===================================================================
    // (1) Unbiased: the fractional molecule with lambda=lambda_old is made integer (lambda=1) and deltaU is computed
    // (2) Unbiased: a new fractional molecule is inserted with lambda_new = epsilon

    std::size_t newBin =
        static_cast<std::size_t>(selectedNewBin - std::make_signed_t<std::size_t>(lambda.numberOfSamplePoints));
    double newLambda = coupling(newBin);

    // Update counts for insertion move
    component.mc_moves_statistics.addTrial(move, 0);

    std::span<Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, indexFractionalMolecule);

    // Make copy of old fractional molecule for reference and restoring
    std::vector<Atom> oldFractionalMolecule(fractionalMolecule.begin(), fractionalMolecule.end());
    auto restore = [&]()
    {
      std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
      system.cellListAtomsMoved(fractionalMolecule);
    };

    // Fractional particle becomes integer (lambda=1.0). The cell list caches the scaling of every atom: the molecule
    // is refreshed in it, or the new fractional molecule of step 2 meets this one at its old lambda.
    for (Atom& atom : fractionalMolecule)
    {
      atom.setScalingToInteger();
    }
    system.cellListAtomsMoved(fractionalMolecule);

    if ((system.insideBlockedPockets(component, fractionalMolecule)))
    {
      // Reject, set fractional molecule back to old state
      restore();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute external field energy contribution
    std::optional<RunningEnergy> externalFieldDifferenceStep1 =
        timed(system, component, move, Move::Timing::InsertionExternalField,
              [&]
              {
                return Interactions::computeExternalFieldEnergyDifference(
                    system.hasExternalField, system.forceField, system.simulationBox,
                    system.externalFieldInterpolationGrid, fractionalMolecule, oldFractionalMolecule);
              });
    if (!externalFieldDifferenceStep1.has_value())
    {
      // Reject, set fractional molecule back to old state
      restore();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute framework-molecule energy contribution
    std::optional<RunningEnergy> frameworkDifferenceStep1 = timed(
        system, component, move, Move::Timing::InsertionFramework,
        [&]
        {
          return Interactions::computeFrameworkMoleculeEnergyDifference(
              system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
              system.frameworkCellList(), system.spanOfFrameworkAtoms(), fractionalMolecule, oldFractionalMolecule);
        });
    if (!frameworkDifferenceStep1.has_value())
    {
      // Reject, set fractional molecule back to old state
      restore();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute molecule-molecule energy contribution
    std::optional<RunningEnergy> moleculeDifferenceStep1 =
        timed(system, component, move, Move::Timing::InsertionMolecule,
              [&]
              {
                return Interactions::computeInterMolecularEnergyDifference(system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(),
                                                                           fractionalMolecule, oldFractionalMolecule);
              });
    if (!moleculeDifferenceStep1.has_value())
    {
      // Reject, set fractional molecule back to old state
      restore();

      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    MC_Moves::FractionalElectrostatics electrostatics({system, component, move}, Move::Timing::InsertionEwald);
    RunningEnergy EwaldEnergyDifferenceStep1 = electrostatics.step(fractionalMolecule, oldFractionalMolecule);
    EwaldEnergyDifferenceStep1 += system.intraCoulombRescaleDifference(fractionalMolecule, oldFractionalMolecule);

    // Compute tail-correction energy contribution (Brick-CFCMC-style aggregated accounting).
    time_begin = std::chrono::steady_clock::now();
    RunningEnergy tailEnergyDifference1 = system.tailEnergyDifference(fractionalMolecule, oldFractionalMolecule);
    time_end = std::chrono::steady_clock::now();
    component.mc_moves_cputime[move][Move::Timing::InsertionTail] += (time_end - time_begin);
    system.mc_moves_cputime[move][Move::Timing::InsertionTail] += (time_end - time_begin);

    RunningEnergy energyDifferenceStep1 = externalFieldDifferenceStep1.value() + frameworkDifferenceStep1.value() +
                                          moleculeDifferenceStep1.value() + EwaldEnergyDifferenceStep1 +
                                          tailEnergyDifference1;

    // Generate trial molecule for insertion
    std::pair<Molecule, std::vector<Atom>> trialMolecule =
        system.equilibratedIdealGasMoleculeRandomInBox(random, selectedComponent);

    // Copy atoms from the old fractional molecule, including the groupIds
    std::size_t upcomingMoleculeId = system.numberOfMolecules();

    std::uint8_t groupId = system.components[selectedComponent].lambdaGC.dUdlambdaGroupId;
    std::for_each(std::begin(trialMolecule.second), std::end(trialMolecule.second),
                  [selectedComponent, upcomingMoleculeId, groupId, newLambda](Atom& atom)
                  {
                    atom.moleculeId = static_cast<std::uint32_t>(upcomingMoleculeId);
                    atom.componentId = static_cast<std::uint8_t>(selectedComponent);
                    atom.setScalingToFractional(newLambda, groupId);
                  });

    // the pockets act on a coupled molecule only: the new fractional molecule is tested at its own coupling
    // (newLambda), the same test the reverse crossing applies to the molecule it demotes
    if ((system.insideBlockedPockets(component, trialMolecule.second)))
    {
      // Reject, set fractional molecule back to old state
      restore();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute external field energy contribution
    std::optional<RunningEnergy> externalFieldDifferenceStep2 =
        timed(system, component, move, Move::Timing::InsertionExternalField,
              [&]
              {
                return Interactions::computeExternalFieldEnergyDifference(
                    system.hasExternalField, system.forceField, system.simulationBox,
                    system.externalFieldInterpolationGrid, trialMolecule.second, {});
              });
    if (!externalFieldDifferenceStep2.has_value())
    {
      // Reject, set fractional molecule back to old state
      restore();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute framework-molecule energy contribution
    std::optional<RunningEnergy> frameworkDifferenceStep2 =
        timed(system, component, move, Move::Timing::InsertionFramework,
              [&]
              {
                return Interactions::computeFrameworkMoleculeEnergyDifference(
                    system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                    system.frameworkCellList(), system.spanOfFrameworkAtoms(), trialMolecule.second, {});
              });
    if (!frameworkDifferenceStep2.has_value())
    {
      // Reject, set fractional molecule back to old state
      restore();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute molecule-molecule energy contribution
    std::optional<RunningEnergy> moleculeDifferenceStep2 =
        timed(system, component, move, Move::Timing::InsertionMolecule,
              [&]
              {
                return Interactions::computeInterMolecularEnergyDifference(
                    system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), trialMolecule.second, {});
              });

    if (!moleculeDifferenceStep2.has_value())
    {
      // Reject, set fractional molecule back to old state
      restore();

      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    RunningEnergy EwaldEnergyDifferenceStep2 = electrostatics.step(trialMolecule.second, {});

    // Compute tail-correction energy contribution (threaded effective counts already include the step-1 change).
    RunningEnergy tailEnergyDifference2 = timed(
        system, component, move, Move::Timing::InsertionTail, [&]
        { return system.tailEnergyDifference(trialMolecule.second, {}, fractionalMolecule, oldFractionalMolecule); });

    component.mc_moves_statistics.addConstructed(move, 0);

    RunningEnergy energyDifferenceStep2 = externalFieldDifferenceStep2.value() + frameworkDifferenceStep2.value() +
                                          moleculeDifferenceStep2.value() + EwaldEnergyDifferenceStep2 +
                                          tailEnergyDifference2;

    // The intra-molecular energy of the inserted conformation enters the running energies but not the
    // acceptance rule: the conformation is drawn from the ideal-gas Boltzmann distribution
    // exp(-beta * U_intra), so its intra energy cancels against the generation probability (zero for
    // rigid molecules).
    RunningEnergy internalEnergyNew = component.intraMolecularPotentials.computeInternalEnergies(system.forceField, system.simulationBox, trialMolecule.second);

    // Polarization: (step 1) making the fractional molecule integer changes the field it produces on the other
    // molecules and rescales its own polarization coupling from scalingCoulomb(lambda_old) to 1 (its own field is
    // position-independent and therefore unchanged); (step 2) inserting the new fractional molecule adds its own
    // (lambda-scaled) polarization energy and again changes the field on the other molecules.
    Interactions::TrialField trialElectricField;
    RunningEnergy polarizationDifference{};
    if (system.forceField.computePolarization)
    {
      polarizationDifference = timed(system, component, move, Move::Timing::InsertionPolarization, [&]
      {
        return electrostatics.insertionPolarization(
            fractionalMolecule, oldFractionalMolecule, trialMolecule.second, trialElectricField);
      });
    }

    // Calculate acceptance probability in log space so subnormal intermediate fugacity products cannot flush to zero
    const std::size_t newN = oldN == std::numeric_limits<std::size_t>::max() ? oldN : oldN + 1;
    const double logPreFactor =
        MC_Moves::logInsertionPrefactor(system.beta, component.molFraction, component.fugacityCoefficient.value_or(1.0),
                                        system.pressure, system.simulationBox.volume, newN);
    // On a TMMC (N, lambda) chain the transition matrix biases the whole chain, the endpoint jumps
    // included, and the lambda Wang-Landau bias is off, as it is for the lambda hops.
    double biasTerm = (system.tmmcTracks(selectedComponent) && system.tmmc.lambdaChain())
                          ? 0.0
                          : lambda.biasFactor[newBin] - lambda.biasFactor[oldBin];
    // the conformation was drawn at full coupling and is placed at the new lambda: the change of its intramolecular
    // Coulomb kernel with the scaling is not part of the generation probability
    // ln P and the bias are added before the exponential is taken (see 'biasedAcceptance')
    const MC_Moves::BiasedAcceptance acceptance =
        logPreFactor <= -1.0e300
            ? MC_Moves::BiasedAcceptance{0.0, 0.0}
            : MC_Moves::biasedAcceptance(
                  logPreFactor -
                      system.beta * (energyDifferenceStep1.potentialEnergy() + energyDifferenceStep2.potentialEnergy() +
                                     polarizationDifference.potentialEnergy() +
                                     system.intraCoulombScalingEnergy(trialMolecule.second)),
                  biasTerm);
    const double physicalPacc = acceptance.physical;
    if (trial) trial->probability = std::min(1.0, physicalPacc);
    const double samplingPacc = acceptance.sampling;

    if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN >= system.tmmc.maxMacrostate)
    {
      // Evaluating the boundary transition temporarily made the fractional slot integer.
      // Keep the physical probability for C, but leave the sampled configuration untouched.
      restore();
      return {std::nullopt, double3(0.0, 1.0 - physicalPacc, physicalPacc)};
    }

    double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : system.tmmcBiasFactor(selectedComponent, newN, oldN);

    // Apply acceptance/rejection rule
    if (MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, samplingPacc))
    {
      electrostatics.accept();
      component.lambdaGC.setCurrentBin(newBin);

      // Note: inserting invalidates iterators and spans (the vector could reallocate memory)
      if (system.forceField.computePolarization)
      {
        system.insertMoleculePolarization(selectedComponent, trialMolecule.first, trialMolecule.second,
                                          trialElectricField.values());
      }
      else
      {
        system.insertMolecule(selectedComponent, trialMolecule.first, trialMolecule.second);
      }

      // Swap molecules to maintain fractional molecule index
      system.swapMolecules(selectedComponent, indexFractionalMolecule,
                           system.numberOfMoleculesPerComponent[selectedComponent] - 1);
      system.computeTailCorrectionCounts();

      component.mc_moves_statistics.addAccepted(move, 0);

      return {energyDifferenceStep1 + energyDifferenceStep2 + internalEnergyNew + polarizationDifference,
              double3(0.0, 1.0 - physicalPacc, physicalPacc)};
    };

    // Restore old lambda
    restore();

    return {std::nullopt, double3(0.0, 1.0 - physicalPacc, physicalPacc)};
  }
  else if (selectedNewBin < 0)  // Deletion move
  {
    if (deletionDisabled)
    {
      countWidomWallRejection();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }
    // Steps for deletion Lambda_new = -epsilon
    // ===================================================================
    // (1) Unbiased: the existing fractional molecule with lambda=lambda_o is removed.
    // (2) Unbiased: A new fractional molecule is chosen with lambda_new = 1 - epsilon, deltaU is computed.

    component.mc_moves_statistics.addTrial(move, 1);

    if (oldN > 0)
    {
      std::size_t selectedMolecule = system.randomIntegerMoleculeOfComponent(random, selectedComponent);

      // A cross-linked molecule can not become the fractional molecule (the fractional molecule leaves the system
      // when lambda reaches zero, and only integer molecules carry links).
      if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
      {
        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      std::span<Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, indexFractionalMolecule);
      std::span<Atom> newFractionalMolecule = system.spanOfMolecule(selectedComponent, selectedMolecule);

      // Make copies of molecules for restoring if needed
      std::vector<Atom> oldFractionalMolecule(fractionalMolecule.begin(), fractionalMolecule.end());
      std::vector<Atom> oldNewFractionalMolecule(newFractionalMolecule.begin(), newFractionalMolecule.end());
      auto restore = [&]()
      {
        std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
        std::copy(oldNewFractionalMolecule.begin(), oldNewFractionalMolecule.end(), newFractionalMolecule.begin());
        system.cellListAtomsMoved(fractionalMolecule);
        system.cellListAtomsMoved(newFractionalMolecule);
      };

      // Set scaling to zero for deletion; the molecule remains the (parked) fractional slot. The cell list caches
      // the scaling of every atom: the molecule is refreshed in it, or the demoted molecule of step 2 still meets it.
      for (Atom& atom : fractionalMolecule)
      {
        atom.setScalingToInactiveFractional();
      }
      system.cellListAtomsMoved(fractionalMolecule);

      // Compute external field energy contribution
      std::optional<RunningEnergy> externalFieldDifferenceStep1 =
          timed(system, component, move, Move::Timing::DeletionExternalField,
                [&]
                {
                  return Interactions::computeExternalFieldEnergyDifference(
                      system.hasExternalField, system.forceField, system.simulationBox,
                      system.externalFieldInterpolationGrid, fractionalMolecule, oldFractionalMolecule);
                });
      if (!externalFieldDifferenceStep1.has_value())
      {
        // Reject, set fractional molecule back to old state
        restore();
        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Compute framework-molecule energy contribution
      std::optional<RunningEnergy> frameworkDifferenceStep1 = timed(
          system, component, move, Move::Timing::DeletionFramework,
          [&]
          {
            return Interactions::computeFrameworkMoleculeEnergyDifference(
                system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                system.frameworkCellList(), system.spanOfFrameworkAtoms(), fractionalMolecule, oldFractionalMolecule);
          });
      if (!frameworkDifferenceStep1.has_value())
      {
        // Reject, set fractional molecule back to old state
        restore();
        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Compute molecule-molecule energy contribution
      std::optional<RunningEnergy> moleculeDifferenceStep1 =
          timed(system, component, move, Move::Timing::DeletionMolecule,
                [&]
                {
                  return Interactions::computeInterMolecularEnergyDifference(system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(),
                                                                             fractionalMolecule, oldFractionalMolecule);
                });
      if (!moleculeDifferenceStep1.has_value())
      {
        // Reject, set fractional molecule back to old state
        restore();

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      MC_Moves::FractionalElectrostatics electrostatics({system, component, move}, Move::Timing::DeletionEwald);
      RunningEnergy EwaldEnergyDifferenceStep1 = electrostatics.step(fractionalMolecule, oldFractionalMolecule);

      // Compute tail-correction energy contribution (Brick-CFCMC-style aggregated accounting).
      time_begin = std::chrono::steady_clock::now();
      RunningEnergy tailEnergyDifference1 = system.tailEnergyDifference(fractionalMolecule, oldFractionalMolecule);
      time_end = std::chrono::steady_clock::now();
      component.mc_moves_cputime[move][Move::Timing::DeletionTail] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::DeletionTail] += (time_end - time_begin);

      RunningEnergy energyDifferenceStep1 = externalFieldDifferenceStep1.value() + frameworkDifferenceStep1.value() +
                                            moleculeDifferenceStep1.value() + EwaldEnergyDifferenceStep1 +
                                            tailEnergyDifference1;

      // (2) Unbiased: A new fractional molecule is chosen with lambda_new = 1 - epsilon, deltaU is computed.
      std::size_t newBin =
          static_cast<std::size_t>(selectedNewBin + std::make_signed_t<std::size_t>(lambda.numberOfSamplePoints));
      double newLambda = coupling(newBin);

      // Update new fractional molecule with new lambda
      std::uint8_t groupId = system.components[selectedComponent].lambdaGC.dUdlambdaGroupId;
      for (Atom& atom : newFractionalMolecule)
      {
        atom.setScalingToFractional(newLambda, groupId);
      }
      system.cellListAtomsMoved(newFractionalMolecule);

      // The demoted molecule at its new coupling is what the reverse crossing (an insertion at newLambda)
      // tests against the pockets; testing the deleted molecule at scaling zero, as was done, tested nothing
      // (the pockets do not act on a decoupled molecule), which broke the reversibility of the two crossings.
      if ((system.insideBlockedPockets(component, newFractionalMolecule)))
      {
        // Restore molecules and reject
        restore();

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Compute external field energy contribution
      std::optional<RunningEnergy> externalFieldDifferenceStep2 =
          timed(system, component, move, Move::Timing::DeletionExternalField,
                [&]
                {
                  return Interactions::computeExternalFieldEnergyDifference(
                      system.hasExternalField, system.forceField, system.simulationBox,
                      system.externalFieldInterpolationGrid, newFractionalMolecule, oldNewFractionalMolecule);
                });
      if (!externalFieldDifferenceStep2.has_value())
      {
        // Restore molecules and reject
        restore();

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Compute framework-molecule energy contribution
      std::optional<RunningEnergy> frameworkDifferenceStep2 =
          timed(system, component, move, Move::Timing::DeletionFramework,
                [&]
                {
                  return Interactions::computeFrameworkMoleculeEnergyDifference(
                      system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                      system.frameworkCellList(), system.spanOfFrameworkAtoms(), newFractionalMolecule,
                      oldNewFractionalMolecule);
                });
      if (!frameworkDifferenceStep2.has_value())
      {
        // Restore molecules and reject
        restore();

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Compute molecule-molecule energy contribution
      std::optional<RunningEnergy> moleculeDifferenceStep2 =
          timed(system, component, move, Move::Timing::DeletionMolecule,
                [&]
                {
                  return Interactions::computeInterMolecularEnergyDifference(
                      system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), newFractionalMolecule,
                      oldNewFractionalMolecule);
                });
      if (!moleculeDifferenceStep2.has_value())
      {
        // Restore molecules and reject
        restore();

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      RunningEnergy EwaldEnergyDifferenceStep2 = electrostatics.step(newFractionalMolecule, oldNewFractionalMolecule);
      EwaldEnergyDifferenceStep2 += system.intraCoulombRescaleDifference(newFractionalMolecule, oldNewFractionalMolecule);

      // Compute tail-correction energy contribution (threaded effective counts already include the step-1 change).
      RunningEnergy tailEnergyDifferenceStep2 =
          timed(system, component, move, Move::Timing::DeletionTail,
                [&]
                {
                  return system.tailEnergyDifference(newFractionalMolecule, oldNewFractionalMolecule,
                                                     fractionalMolecule, oldFractionalMolecule);
                });

      RunningEnergy energyDifferenceStep2 = externalFieldDifferenceStep2.value() + frameworkDifferenceStep2.value() +
                                            moleculeDifferenceStep2.value() + EwaldEnergyDifferenceStep2 +
                                            tailEnergyDifferenceStep2;

      // Upon acceptance the conformation of the (former) fractional molecule leaves the system, so its
      // intra-molecular energy is removed from the running energies. It does not enter the acceptance
      // rule: the reverse (insertion) move draws the conformation from the ideal-gas Boltzmann
      // distribution, so the intra energy cancels against that generation probability.
      RunningEnergy internalEnergyOld =
          component.intraMolecularPotentials.computeInternalEnergies(system.forceField, system.simulationBox, oldFractionalMolecule);

      component.mc_moves_statistics.addConstructed(move, 1);

      // Polarization: the removed fractional molecule loses its own (lambda-scaled) polarization energy (evaluated
      // with its stored field and its old scaling), the newly chosen fractional molecule's polarization coupling is
      // rescaled from 1 to scalingCoulomb(lambda_new) (its own field is unchanged), and the field on all remaining
      // molecules changes both because the removed molecule disappears (step 1) and because the newly chosen
      // fractional molecule is scaled down (step 2).
      RunningEnergy polarizationDifference{};
      if (system.forceField.computePolarization)
      {
        polarizationDifference = timed(system, component, move, Move::Timing::DeletionPolarization, [&]
        {
          return electrostatics.deletionPolarization(
              selectedComponent, indexFractionalMolecule, selectedMolecule, oldFractionalMolecule, oldNewFractionalMolecule);
        });
      }

      // Calculate acceptance probability
      // (a reservoir of no fugacity takes every deletion: see 'logInsertionPrefactor')
      const double logPreFactor = -MC_Moves::logInsertionPrefactor(system.beta, component.molFraction,
                                                                   component.fugacityCoefficient.value_or(1.0),
                                                                   system.pressure, system.simulationBox.volume, oldN);
      // On a TMMC (N, lambda) chain the transition matrix biases the whole chain, the endpoint jumps
      // included, and the lambda Wang-Landau bias is off, as it is for the lambda hops.
      double biasTerm = (system.tmmcTracks(selectedComponent) && system.tmmc.lambdaChain())
                            ? 0.0
                            : lambda.biasFactor[newBin] - lambda.biasFactor[oldBin];
      // the reverse insertion draws the removed conformation at full coupling and places it at the old lambda
      // ln P and the bias are added before the exponential is taken (see 'biasedAcceptance')
      const MC_Moves::BiasedAcceptance acceptance =
          logPreFactor >= 1.0e300
              ? MC_Moves::BiasedAcceptance{MC_Moves::boundedExp(1.0e300), MC_Moves::boundedExp(1.0e300)}
              : MC_Moves::biasedAcceptance(
                    logPreFactor + (-system.beta *
                                    (energyDifferenceStep1.potentialEnergy() + energyDifferenceStep2.potentialEnergy() +
                                     polarizationDifference.potentialEnergy() -
                                     system.intraCoulombScalingEnergy(oldFractionalMolecule))),
                    biasTerm);
      const double physicalPacc = acceptance.physical;
      if (trial) trial->probability = std::min(1.0, physicalPacc);
      const double samplingPacc = acceptance.sampling;

      if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN <= system.tmmc.minMacrostate)
      {
        // Restore both molecules modified while evaluating the forbidden deletion.
        restore();
        return {std::nullopt, double3(physicalPacc, 1.0 - physicalPacc, 0.0)};
      }

      const std::size_t newN = oldN == 0 ? 0 : oldN - 1;
      double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : system.tmmcBiasFactor(selectedComponent, newN, oldN);

      // Apply acceptance/rejection rule
      if (MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, samplingPacc))
      {
        electrostatics.accept();
        component.lambdaGC.setCurrentBin(newBin);

        // Swap molecules (and their fields) to maintain fractional molecule index
        system.swapMolecules(selectedComponent, selectedMolecule, indexFractionalMolecule);

        system.deleteMolecule(selectedComponent, selectedMolecule, newFractionalMolecule);
        system.computeTailCorrectionCounts();

        component.mc_moves_statistics.addAccepted(move, 1);

        return {energyDifferenceStep1 + energyDifferenceStep2 - internalEnergyOld + polarizationDifference,
                double3(physicalPacc, 1.0 - physicalPacc, 0.0)};
      };

      // Restore the old and the newly chosen fractional molecule
      restore();

      return {std::nullopt, double3(physicalPacc, 1.0 - physicalPacc, 0.0)};
    }
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }
  else  // Lambda-move
  {
    // 1D-N TMMC skips lambda hops (integer N is unchanged). On the (N, λ) chain a hop is a
    // real ±1 step: record the unbiased Metropolis Pacc, and sample with the TMMC bias
    // instead of the component lambda Wang-Landau (that WL is off when the chain is on).
    const double3 skipTMMC{};
    const bool chain = recordsLambdaChain(system, selectedComponent, insertionDisabled, deletionDisabled);
    const double3 hopReject = chain ? double3(0.0, 1.0, 0.0) : skipTMMC;

    std::size_t newBin = static_cast<std::size_t>(selectedNewBin);
    double newLambda = coupling(newBin);

    component.mc_moves_statistics.addTrial(move, 2);
    if (widomForm) component.mc_moves_statistics.addTrial(Move::Types::WidomCFCMC);

    std::span<Atom> molecule = system.spanOfMolecule(selectedComponent, indexFractionalMolecule);

    // Update molecule with new lambda
    MC_Moves::LambdaTrialAtoms buffer;
    auto trialPositions = buffer.prepare(molecule, newLambda);

    if (system.insideBlockedPockets(component, trialPositions))
    {
      return {std::nullopt, hopReject};
    }

    // Compute external field energy contribution
    time_begin = std::chrono::steady_clock::now();
    std::optional<RunningEnergy> externalFieldEnergyDifference = Interactions::computeExternalFieldEnergyDifference(
        system.hasExternalField, system.forceField, system.simulationBox, system.externalFieldInterpolationGrid,
        trialPositions, molecule);
    time_end = std::chrono::steady_clock::now();
    if (insertionDisabled || deletionDisabled)
    {
      component.mc_moves_cputime[Move::Types::WidomCFCMC][Move::Timing::ExternalField] += (time_end - time_begin);
      system.mc_moves_cputime[Move::Types::WidomCFCMC][Move::Timing::ExternalField] += (time_end - time_begin);
    }
    else
    {
      component.mc_moves_cputime[move][Move::Timing::LambdaExternalField] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::LambdaExternalField] += (time_end - time_begin);
    }
    if (!externalFieldEnergyDifference.has_value()) return {std::nullopt, hopReject};

    // Compute framework-molecule energy contribution
    time_begin = std::chrono::steady_clock::now();
    std::optional<RunningEnergy> frameworkEnergyDifference = Interactions::computeFrameworkMoleculeEnergyDifference(
        system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
        system.frameworkCellList(), system.spanOfFrameworkAtoms(), trialPositions, molecule);
    time_end = std::chrono::steady_clock::now();
    if (insertionDisabled || deletionDisabled)
    {
      component.mc_moves_cputime[Move::Types::WidomCFCMC][Move::Timing::Framework] += (time_end - time_begin);
      system.mc_moves_cputime[Move::Types::WidomCFCMC][Move::Timing::Framework] += (time_end - time_begin);
    }
    else
    {
      component.mc_moves_cputime[move][Move::Timing::LambdaFramework] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::LambdaFramework] += (time_end - time_begin);
    }
    if (!frameworkEnergyDifference.has_value()) return {std::nullopt, hopReject};

    // Compute molecule-molecule energy contribution
    time_begin = std::chrono::steady_clock::now();
    std::optional<RunningEnergy> interEnergyDifference = Interactions::computeInterMolecularEnergyDifference(
        system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), trialPositions, molecule);
    time_end = std::chrono::steady_clock::now();
    if (insertionDisabled || deletionDisabled)
    {
      component.mc_moves_cputime[Move::Types::WidomCFCMC][Move::Timing::Molecule] += (time_end - time_begin);
      system.mc_moves_cputime[Move::Types::WidomCFCMC][Move::Timing::Molecule] += (time_end - time_begin);
    }
    else
    {
      component.mc_moves_cputime[move][Move::Timing::LambdaMolecule] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::LambdaMolecule] += (time_end - time_begin);
    }
    if (!interEnergyDifference.has_value()) return {std::nullopt, hopReject};

    // Compute Ewald energy contribution
    MC_Moves::ElectrostaticTrial electrostatics;
    const auto timer = insertionDisabled || deletionDisabled ? Move::Types::WidomCFCMC : move;
    const auto electrostaticDifference =
        electrostatics.timedRescale({system, component, timer}, trialPositions, molecule);

    // Compute tail-correction energy contribution (Brick-CFCMC-style aggregated accounting).
    time_begin = std::chrono::steady_clock::now();
    RunningEnergy tailEnergyDifference = system.tailEnergyDifference(trialPositions, molecule);
    time_end = std::chrono::steady_clock::now();
    if (insertionDisabled || deletionDisabled)
    {
      component.mc_moves_cputime[Move::Types::WidomCFCMC][Move::Timing::Tail] += (time_end - time_begin);
      system.mc_moves_cputime[Move::Types::WidomCFCMC][Move::Timing::Tail] += (time_end - time_begin);
    }
    else
    {
      component.mc_moves_cputime[move][Move::Timing::LambdaTail] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::LambdaTail] += (time_end - time_begin);
    }

    RunningEnergy energyDifference = externalFieldEnergyDifference.value() + frameworkEnergyDifference.value() +
                                     interEnergyDifference.value() + electrostaticDifference + tailEnergyDifference;

    component.mc_moves_statistics.addConstructed(move, 2);
    if (widomForm) component.mc_moves_statistics.addConstructed(Move::Types::WidomCFCMC);

    const double energyTerm = -system.beta * energyDifference.potentialEnergy();
    const double biasTerm = chain ? 0.0 : (lambda.biasFactor[newBin] - lambda.biasFactor[oldBin]);
    // the exponents are held to the range of a double (see 'biasedAcceptance'): the decoupled fractional molecule
    // of bin 0 overlaps freely, and coupling it one bin can gain more energy than an exponential holds
    const MC_Moves::BiasedAcceptance hopAcceptance = MC_Moves::biasedAcceptance(energyTerm, biasTerm);
    // The local reference rescales the raw ratio. Both matrices clip independently in updateMatrix.
    const double physicalPacc = hopAcceptance.physical;
    if (trial) trial->probability = std::min(1.0, physicalPacc);
    const double tmmcBias = chain ? system.tmmc.biasFactor(oldN, oldN, newBin, oldBin) : 1.0;
    const double3 hopPacc =
        lambdaHopTMMCPacc(system, selectedComponent, insertionDisabled, deletionDisabled, newBin, oldBin, physicalPacc);

    // Apply acceptance/rejection rule
    if (MC_Moves::acceptedWithBias(random.uniform(), tmmcBias, hopAcceptance.sampling))
    {
      electrostatics.accept(system);
      component.mc_moves_statistics.addAccepted(move, 2);
      if (widomForm) component.mc_moves_statistics.addAccepted(Move::Types::WidomCFCMC);

      std::copy(trialPositions.begin(), trialPositions.end(), molecule.begin());
      system.cellListAtomsMoved(molecule);
      system.computeTailCorrectionCounts();

      component.lambdaGC.setCurrentBin(newBin);

      return {energyDifference, hopPacc};
    };
    return {std::nullopt, hopPacc};
  }
}
