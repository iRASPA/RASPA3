module;

module mc_moves_swap_cfcmc_cbmc;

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

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::swapMove_CFCMC_CBMC(RandomNumber& random, System& system,
                                                                               std::size_t selectedComponent,
                                                                               bool insertionDisabled,
                                                                               bool deletionDisabled,
                                                                               LambdaTrial* trial)
{
  // Initialize time points for performance measurement
  std::chrono::steady_clock::time_point time_begin, time_end;
  Move::Types move = Move::Types::SwapCBCFCMC;
  Component& component = system.components[selectedComponent];

  // Reference to the lambda histogram for the selected component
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

  // Store old lambda values and bin index
  std::size_t oldBin = lambda.currentBin;
  const auto coupling = [&](std::size_t bin)
  {
    // A BET occupancy scout can retain physical couplings with TMMC disabled.
    if (!system.tmmc.lambdaGrid.empty() && selectedComponent == system.tmmcComponent())
      return system.tmmc.coupling(bin, lambda.delta);
    return lambda.delta * static_cast<double>(bin);
  };

  // Get maximum allowed change in lambda for this move
  double maxChange = component.mc_moves_statistics.getMaxChange(move, 2);

  // Select a new bin based on the maximum change
  std::make_signed_t<std::size_t> selectedNewBin = lambda.selectNewBin(random, trial ? 0.0 : maxChange);
  // A 2D (N, λ) collection matrix is a nearest-neighbour chain: jumps of more than one bin
  // would skip states and break the three-neighbor C recursion.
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

  // Store the current number of integer molecules
  std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[selectedComponent];

  // The Widom form of the move (lambda moves only) is tuned through the lambda channel of the swap statistics and
  // reported under its own name as well: its trials and acceptances were booked on the swap move alone, which a
  // run with only the Widom move does not list, and a step past either end was left out of the trials.
  const bool widomForm = insertionDisabled && deletionDisabled;
  const auto countWidomWallRejection = [&]
  {
    if (!widomForm) return;
    component.mc_moves_statistics.addTrial(move, 2);
    component.mc_moves_statistics.addTrial(Move::Types::WidomCBCFCMC);
  };

  // Get index of the fractional molecule for the component
  std::size_t indexFractionalMolecule =
      system.indexOfFractionalMoleculeForMove(Move::Types::SwapCBCFCMC, selectedComponent);

  if (selectedNewBin >= std::make_signed_t<std::size_t>(lambda.numberOfSamplePoints))  // Insertion move
  {
    if (insertionDisabled)
    {
      // a step of the Widom form past an end of the lambda path: a refused lambda move, counted as one
      countWidomWallRejection();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Steps for insertion Lambda_new = 1 + epsilon
    // ===================================================================
    // (1) Unbiased: the fractional molecule with lambda=lambda_old is made integer (lambda=1) and deltaU is
    // computed
    // (2) Biased: a new fractional molecule is grown with lambda_new = epsilon

    // Calculate the new bin index and lambda value
    std::size_t newBin =
        static_cast<std::size_t>(selectedNewBin - std::make_signed_t<std::size_t>(lambda.numberOfSamplePoints));
    double newLambda = coupling(newBin);

    // Update move statistics for insertion move
    component.mc_moves_statistics.addTrial(move, 0);

    // Get the fractional molecule for the component
    std::span<Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, indexFractionalMolecule);

    // Make a copy of the old fractional molecule for possible restoration
    std::vector<Atom> oldFractionalMolecule(fractionalMolecule.begin(), fractionalMolecule.end());

    // Fractional particle becomes integer (lambda=1.0)
    // Before: lambda and fractional computed fully
    // After: 1.0 and integer computed using grids (or fully if without grids)
    for (Atom& atom : fractionalMolecule)
    {
      atom.setScalingToInteger();
    }
    // The cell list caches the scaling of every atom: refresh the edited molecule, or the CBMC grow below sees the
    // fractional molecule at its old scaling.
    system.cellListAtomsMoved(fractionalMolecule);

    // Check if the molecule is inside blocked pockets
    if ((system.insideBlockedPockets(component, fractionalMolecule)))
    {
      // Reject move and restore the fractional molecule
      std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
      system.cellListAtomsMoved(fractionalMolecule);

      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute external field energy contribution
    std::optional<RunningEnergy> externalFieldDifference =
        timed(system, component, move, Move::Timing::InsertionExternalField,
              [&]
              {
                return Interactions::computeExternalFieldEnergyDifference(
                    system.hasExternalField, system.forceField, system.simulationBox,
                    system.externalFieldInterpolationGrid, fractionalMolecule, oldFractionalMolecule);
              });
    if (!externalFieldDifference.has_value())
    {
      // Reject move and restore the fractional molecule
      std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
      system.cellListAtomsMoved(fractionalMolecule);
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute framework-molecule energy contribution
    std::optional<RunningEnergy> frameworkDifference = timed(
        system, component, move, Move::Timing::InsertionFramework,
        [&]
        {
          return Interactions::computeFrameworkMoleculeEnergyDifference(
              system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
              system.frameworkCellList(), system.spanOfFrameworkAtoms(), fractionalMolecule, oldFractionalMolecule);
        });
    if (!frameworkDifference.has_value())
    {
      // Reject move and restore the fractional molecule
      std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
      system.cellListAtomsMoved(fractionalMolecule);
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    // Compute molecule-molecule energy contribution
    std::optional<RunningEnergy> moleculeDifference =
        timed(system, component, move, Move::Timing::InsertionMolecule,
              [&]
              {
                return Interactions::computeInterMolecularEnergyDifference(system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(),
                                                                           fractionalMolecule, oldFractionalMolecule);
              });
    if (!moleculeDifference.has_value())
    {
      // Reject move and restore the fractional molecule
      std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
      system.cellListAtomsMoved(fractionalMolecule);

      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    MC_Moves::FractionalElectrostatics electrostatics({system, component, move}, Move::Timing::InsertionEwald);
    RunningEnergy EwaldEnergyDifference = electrostatics.step(fractionalMolecule, oldFractionalMolecule);
    EwaldEnergyDifference += system.intraCoulombRescaleDifference(fractionalMolecule, oldFractionalMolecule);

    // Compute tail-correction energy contribution (Brick-CFCMC-style aggregated accounting).
    time_begin = std::chrono::steady_clock::now();
    RunningEnergy tailEnergyDifference = system.tailEnergyDifference(fractionalMolecule, oldFractionalMolecule);
    time_end = std::chrono::steady_clock::now();
    component.mc_moves_cputime[move][Move::Timing::InsertionTail] += (time_end - time_begin);
    system.mc_moves_cputime[move][Move::Timing::InsertionTail] += (time_end - time_begin);

    // Sum up all energy differences
    RunningEnergy energyDifference = externalFieldDifference.value() + frameworkDifference.value() +
                                     moleculeDifference.value() + EwaldEnergyDifference + tailEnergyDifference;

    // Grow molecule with newLambda (trial global molecule id, not a storage index)
    std::size_t newMolecule = system.numberOfMolecules();

    const CBMC::GrowContext growContext = system.makeGrowContext();

    std::optional<CBMC::GrowResult> growData =
        timed(system, component, move, Move::Timing::InsertionNonEwald,
              [&]
              {
                return CBMC::growNewMolecule(random, growContext, component,
                                             {.componentId = selectedComponent,
                                              .moleculeId = newMolecule,
                                              .scaling = newLambda,
                                              .groupId = system.components[selectedComponent].lambdaGC.dUdlambdaGroupId,
                                              .isFractional = true});
              });

    if (!growData)
    {
      // Reject move and restore the fractional molecule
      std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
      system.cellListAtomsMoved(fractionalMolecule);

      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }

    component.mc_moves_statistics.addConstructed(move, 0);

    RunningEnergy energyFourierDifference = electrostatics.step(growData->atoms, {});

    // Compute tail-correction energy contribution for the new molecule (threaded counts include the step-1 change).
    RunningEnergy tailEnergyDifferenceGrow =
        timed(system, component, move, Move::Timing::InsertionTail, [&]
              { return system.tailEnergyDifference(growData->atoms, {}, fractionalMolecule, oldFractionalMolecule); });

    // Polarization: (step 1) making the fractional molecule integer changes the field it produces on the other
    // molecules and rescales its own polarization coupling from scalingCoulomb(lambda_old) to 1; (step 2) growing the
    // new fractional molecule adds its own (lambda-scaled) polarization energy and again changes the field on the
    // other molecules (its inter-molecular energy is already accounted for through CBMC).
    Interactions::TrialField grownElectricField;
    RunningEnergy polarizationDifference{};
    if (system.forceField.computePolarization)
    {
      polarizationDifference = timed(system, component, move, Move::Timing::InsertionPolarization, [&]
      {
        return electrostatics.insertionPolarization(
            fractionalMolecule, oldFractionalMolecule, growData->atoms, grownElectricField);
      });
    }

    // Ewald, tail and polarization energy differences in log space (the Boltzmann factor of the Fourier/self
    // terms of charged molecules overflows or underflows on its own)
    double logCorrectionFactorEwald =
        -system.beta * (energyFourierDifference.potentialEnergy() + tailEnergyDifferenceGrow.potentialEnergy() +
                        polarizationDifference.potentialEnergy());

    // Compute acceptance probability in log space so subnormal intermediate fugacity products cannot flush to zero
    const double logIdealGasRosenbluthWeight = component.logIdealGasRosenbluthWeight();
    const std::size_t newN = oldN == std::numeric_limits<std::size_t>::max() ? oldN : oldN + 1;
    const double logPreFactor =
        MC_Moves::logInsertionPrefactor(system.beta, component.molFraction, component.fugacityCoefficient.value_or(1.0),
                                        system.pressure, system.simulationBox.volume, newN);
    // On a TMMC (N, lambda) chain the transition matrix biases the whole chain, the endpoint jumps
    // included, and the lambda Wang-Landau bias is off, as it is for the lambda hops.
    double biasTerm = (system.tmmcTracks(selectedComponent) && system.tmmc.lambdaChain())
                          ? 0.0
                          : lambda.biasFactor[newBin] - lambda.biasFactor[oldBin];
    // Rosenbluth weight through its exact logarithm (raw weights of long chains underflow to zero).
    // ln P and the bias are added before the exponential is taken (see 'biasedAcceptance')
    const MC_Moves::BiasedAcceptance acceptance =
        logPreFactor <= -1.0e300
            ? MC_Moves::BiasedAcceptance{0.0, 0.0}
            : MC_Moves::biasedAcceptance(logPreFactor + logCorrectionFactorEwald + growData->logRosenbluthWeight -
                                             logIdealGasRosenbluthWeight -
                                             system.beta * energyDifference.potentialEnergy(),
                                         biasTerm);
    const double physicalPacc = acceptance.physical;
    if (trial) trial->probability = std::min(1.0, physicalPacc);
    const double samplingPacc = acceptance.sampling;

    // Retrieve bias from transition matrix
    if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN >= system.tmmc.maxMacrostate)
    {
      // The trial temporarily made the fractional slot integer. The collection matrix still
      // records the physical insertion probability at a window wall, but the sampled
      // configuration must remain exactly unchanged.
      std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
      system.cellListAtomsMoved(fractionalMolecule);
      return {std::nullopt, double3(0.0, 1.0 - physicalPacc, physicalPacc)};
    }

    double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : system.tmmcBiasFactor(selectedComponent, newN, oldN);

    // Apply acceptance/rejection rule
    if (MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, samplingPacc))
    {
      // Accept the move and update Ewald sums
      electrostatics.accept();
      component.lambdaGC.setCurrentBin(newBin);

      // Insert the new molecule into the system
      if (system.forceField.computePolarization)
      {
        system.insertMoleculePolarization(selectedComponent, growData->molecule, growData->atoms, grownElectricField.values());
      }
      else
      {
        system.insertMolecule(selectedComponent, growData->molecule, growData->atoms);
      }

      // Swap molecules to keep the fractional molecule at a fixed index
      system.swapMolecules(selectedComponent, indexFractionalMolecule,
                           system.numberOfMoleculesPerComponent[selectedComponent] - 1);
      system.computeTailCorrectionCounts();

      component.mc_moves_statistics.addAccepted(move, 0);

      return {energyDifference + growData->energies + energyFourierDifference + tailEnergyDifferenceGrow +
                  polarizationDifference,
              double3(0.0, 1.0 - physicalPacc, physicalPacc)};
    };

    // Reject move and restore the fractional molecule
    std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
    system.cellListAtomsMoved(fractionalMolecule);

    return {std::nullopt, double3(0.0, 1.0 - physicalPacc, physicalPacc)};
  }
  else if (selectedNewBin < 0)  // Deletion move
  {
    if (deletionDisabled)
    {
      // a step of the Widom form past an end of the lambda path: a refused lambda move, counted as one
      countWidomWallRejection();
      return {std::nullopt, double3(0.0, 1.0, 0.0)};
    }
    // Steps for deletion Lambda_new = -epsilon
    // ===================================================================
    // (1) Biased: the existing fractional molecule is retraced using CBMC with lambda=lambda_o,
    //             fractional molecule is removed.
    // (2) Unbiased: A new fractional molecule is chosen with lambda_new = 1 - epsilon, deltaU is computed.

    component.mc_moves_statistics.addTrial(move, 1);

    if (system.numberOfIntegerMoleculesPerComponent[selectedComponent] > 0)
    {
      // Select a random integer molecule to be fractional
      std::size_t selectedMolecule = system.randomIntegerMoleculeOfComponent(random, selectedComponent);

      // A cross-linked molecule can not become the fractional molecule (the fractional molecule leaves the system
      // when lambda reaches zero, and only integer molecules carry links).
      if (system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule))
      {
        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Get spans for fractional and new fractional molecules
      std::span<Atom> fractionalMolecule = system.spanOfMolecule(selectedComponent, indexFractionalMolecule);
      std::span<Atom> newFractionalMolecule = system.spanOfMolecule(selectedComponent, selectedMolecule);

      // Make copies of the old molecules for restoration if needed
      std::vector<Atom> oldFractionalMolecule(fractionalMolecule.begin(), fractionalMolecule.end());
      std::vector<Atom> oldNewFractionalMolecule(newFractionalMolecule.begin(), newFractionalMolecule.end());

      const CBMC::GrowContext retraceContext = system.makeGrowContext();

      // Retrace the existing fractional molecule
      CBMC::RetraceResult retraceData =
          timed(system, component, move, Move::Timing::DeletionNonEwald,
                [&] { return CBMC::retraceMolecule(random, retraceContext, component, fractionalMolecule); });
      MC_Moves::FractionalElectrostatics electrostatics({system, component, move}, Move::Timing::DeletionEwald);
      RunningEnergy energyFourierDifference = electrostatics.step({}, fractionalMolecule);

      // Compute tail-correction energy difference for the retraced molecule (Brick-CFCMC-style aggregated accounting).
      time_begin = std::chrono::steady_clock::now();
      RunningEnergy tailEnergyDifferenceRetrace = system.tailEnergyDifference({}, fractionalMolecule);
      time_end = std::chrono::steady_clock::now();
      component.mc_moves_cputime[move][Move::Timing::DeletionTail] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::DeletionTail] += (time_end - time_begin);

      // Ewald and tail energy differences in log space (see the insertion branch)
      double logCorrectionFactorEwald =
          -system.beta * (energyFourierDifference.potentialEnergy() + tailEnergyDifferenceRetrace.potentialEnergy());

      // Deactivate scaling for the fractional molecule; it remains the (parked) fractional slot
      // Before: lambda and fractional computed fully
      // After: 0.0 and integer computed using grids (or fully if without grids)
      for (Atom& atom : fractionalMolecule)
      {
        atom.setScalingToInactiveFractional();
      }
      system.cellListAtomsMoved(fractionalMolecule);

      // Calculate new bin and lambda value
      std::size_t newBin =
          static_cast<std::size_t>(selectedNewBin + std::make_signed_t<std::size_t>(lambda.numberOfSamplePoints));
      double newLambda = coupling(newBin);

      // Update the new fractional molecule with the new lambda
      std::uint8_t groupId = system.components[selectedComponent].lambdaGC.dUdlambdaGroupId;
      for (Atom& atom : newFractionalMolecule)
      {
        atom.setScalingToFractional(newLambda, groupId);
      }
      system.cellListAtomsMoved(newFractionalMolecule);

      // Check if the new fractional molecule is inside blocked pockets
      if ((system.insideBlockedPockets(component, newFractionalMolecule)))
      {
        // Restore old molecules
        std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
        std::copy(oldNewFractionalMolecule.begin(), oldNewFractionalMolecule.end(), newFractionalMolecule.begin());
        system.cellListAtomsMoved(fractionalMolecule);
        system.cellListAtomsMoved(newFractionalMolecule);

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Compute external field energy contribution
      std::optional<RunningEnergy> externalFieldDifference =
          timed(system, component, move, Move::Timing::DeletionExternalField,
                [&]
                {
                  return Interactions::computeExternalFieldEnergyDifference(
                      system.hasExternalField, system.forceField, system.simulationBox,
                      system.externalFieldInterpolationGrid, newFractionalMolecule, oldNewFractionalMolecule);
                });
      if (!externalFieldDifference.has_value())
      {
        // Restore old molecules
        std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
        std::copy(oldNewFractionalMolecule.begin(), oldNewFractionalMolecule.end(), newFractionalMolecule.begin());
        system.cellListAtomsMoved(fractionalMolecule);
        system.cellListAtomsMoved(newFractionalMolecule);

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Compute framework-molecule energy contribution
      std::optional<RunningEnergy> frameworkDifference =
          timed(system, component, move, Move::Timing::DeletionFramework,
                [&]
                {
                  return Interactions::computeFrameworkMoleculeEnergyDifference(
                      system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                      system.frameworkCellList(), system.spanOfFrameworkAtoms(), newFractionalMolecule,
                      oldNewFractionalMolecule);
                });
      if (!frameworkDifference.has_value())
      {
        // Restore old molecules
        std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
        std::copy(oldNewFractionalMolecule.begin(), oldNewFractionalMolecule.end(), newFractionalMolecule.begin());
        system.cellListAtomsMoved(fractionalMolecule);
        system.cellListAtomsMoved(newFractionalMolecule);

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      // Compute molecule-molecule energy contribution
      std::optional<RunningEnergy> moleculeDifference =
          timed(system, component, move, Move::Timing::DeletionMolecule,
                [&]
                {
                  return Interactions::computeInterMolecularEnergyDifference(
                      system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), newFractionalMolecule,
                      oldNewFractionalMolecule);
                });
      if (!moleculeDifference.has_value())
      {
        // Restore old molecules
        std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
        std::copy(oldNewFractionalMolecule.begin(), oldNewFractionalMolecule.end(), newFractionalMolecule.begin());
        system.cellListAtomsMoved(fractionalMolecule);
        system.cellListAtomsMoved(newFractionalMolecule);

        return {std::nullopt, double3(0.0, 1.0, 0.0)};
      }

      RunningEnergy EwaldEnergyDifference = electrostatics.step(newFractionalMolecule, oldNewFractionalMolecule);
      EwaldEnergyDifference += system.intraCoulombRescaleDifference(newFractionalMolecule, oldNewFractionalMolecule);

      // Compute tail-correction energy contribution for the new fractional molecule (include the prior removal).
      RunningEnergy tailEnergyDifference =
          timed(system, component, move, Move::Timing::DeletionTail,
                [&]
                {
                  return system.tailEnergyDifference(newFractionalMolecule, oldNewFractionalMolecule, {},
                                                     oldFractionalMolecule);
                });

      // Sum up all energy differences
      RunningEnergy energyDifference = externalFieldDifference.value() + frameworkDifference.value() +
                                       moleculeDifference.value() + EwaldEnergyDifference + tailEnergyDifference;

      component.mc_moves_statistics.addConstructed(move, 1);

      // Polarization: the removed fractional molecule loses its own (lambda-scaled) polarization energy (evaluated
      // with its stored field and its old scaling), the newly chosen fractional molecule's polarization coupling is
      // rescaled from 1 to scalingCoulomb(lambda_new) (its own field is unchanged), and the field on all remaining
      // molecules changes because the removed molecule disappears and because the newly chosen fractional molecule
      // is scaled down.
      RunningEnergy polarizationDifference{};
      if (system.forceField.computePolarization)
      {
        polarizationDifference = timed(system, component, move, Move::Timing::DeletionPolarization, [&]
        {
          return electrostatics.deletionPolarization(
              selectedComponent, indexFractionalMolecule, selectedMolecule, oldFractionalMolecule, oldNewFractionalMolecule);
        });
      }

      // Compute acceptance probability
      const double logIdealGasRosenbluthWeight = component.logIdealGasRosenbluthWeight();
      // (a reservoir of no fugacity takes every deletion: see 'logInsertionPrefactor')
      const double logPreFactor = -MC_Moves::logInsertionPrefactor(
          system.beta, component.molFraction, component.fugacityCoefficient.value_or(1.0), system.pressure,
          system.simulationBox.volume, system.numberOfIntegerMoleculesPerComponent[selectedComponent]);
      // On a TMMC (N, lambda) chain the transition matrix biases the whole chain, the endpoint jumps
      // included, and the lambda Wang-Landau bias is off, as it is for the lambda hops.
      double biasTerm = (system.tmmcTracks(selectedComponent) && system.tmmc.lambdaChain())
                            ? 0.0
                            : lambda.biasFactor[newBin] - lambda.biasFactor[oldBin];
      // Rosenbluth weight through its exact logarithm (raw weights of long chains underflow to zero,
      // which would turn this quotient into +inf).
      // ln P and the bias are added before the exponential is taken (see 'biasedAcceptance')
      const MC_Moves::BiasedAcceptance acceptance =
          logPreFactor >= 1.0e300
              ? MC_Moves::BiasedAcceptance{MC_Moves::boundedExp(1.0e300), MC_Moves::boundedExp(1.0e300)}
              : MC_Moves::biasedAcceptance(
                    logPreFactor +
                        (logCorrectionFactorEwald + logIdealGasRosenbluthWeight - retraceData.logRosenbluthWeight -
                         system.beta * (energyDifference.potentialEnergy() + polarizationDifference.potentialEnergy())),
                    biasTerm);
      const double physicalPacc = acceptance.physical;
      if (trial) trial->probability = std::min(1.0, physicalPacc);
      const double samplingPacc = acceptance.sampling;

      // Retrieve bias from transition matrix
      if (!system.tmmc.joint && system.tmmcTracks(selectedComponent) && system.tmmc.rejectOutOfBound && oldN <= system.tmmc.minMacrostate)
      {
        // Constructing the deletion trial deactivated the fractional slot and made the
        // selected integer molecule fractional. Neither mutation may survive a window-wall
        // rejection.
        std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
        std::copy(oldNewFractionalMolecule.begin(), oldNewFractionalMolecule.end(), newFractionalMolecule.begin());
        system.cellListAtomsMoved(fractionalMolecule);
        system.cellListAtomsMoved(newFractionalMolecule);
        return {std::nullopt, double3(physicalPacc, 1.0 - physicalPacc, 0.0)};
      }

      const std::size_t newN = oldN == 0 ? 0 : oldN - 1;
      double biasTransitionMatrix = system.tmmc.joint
          ? system.tmmc.exchangeBias(system.numberOfIntegerMoleculesPerComponent, selectedComponent, newN > oldN)
          : system.tmmcBiasFactor(selectedComponent, newN, oldN);

      // Apply acceptance/rejection rule
      if (MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, samplingPacc))
      {
        // Accept the move and update Ewald sums
        electrostatics.accept();
        component.lambdaGC.setCurrentBin(newBin);

        // Swap molecules (and their fields) to keep the fractional molecule at a fixed index
        system.swapMolecules(selectedComponent, selectedMolecule, indexFractionalMolecule);

        // Delete the selected molecule
        system.deleteMolecule(selectedComponent, selectedMolecule, newFractionalMolecule);
        system.computeTailCorrectionCounts();

        component.mc_moves_statistics.addAccepted(move, 1);

        return {energyDifference + energyFourierDifference + tailEnergyDifferenceRetrace - retraceData.energies +
                    polarizationDifference,
                double3(physicalPacc, 1.0 - physicalPacc, 0.0)};
      };

      // Restore the old molecules
      std::copy(oldFractionalMolecule.begin(), oldFractionalMolecule.end(), fractionalMolecule.begin());
      std::copy(oldNewFractionalMolecule.begin(), oldNewFractionalMolecule.end(), newFractionalMolecule.begin());
      system.cellListAtomsMoved(fractionalMolecule);
      system.cellListAtomsMoved(newFractionalMolecule);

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

    // Calculate new bin and lambda value
    std::size_t newBin = static_cast<std::size_t>(selectedNewBin);
    double newLambda = coupling(newBin);

    component.mc_moves_statistics.addTrial(move, 2);
    if (widomForm) component.mc_moves_statistics.addTrial(Move::Types::WidomCBCFCMC);

    // Get the fractional molecule
    std::span<Atom> molecule = system.spanOfMolecule(selectedComponent, indexFractionalMolecule);

    // Create trial positions with new lambda scaling
    MC_Moves::LambdaTrialAtoms buffer;
    auto trialPositions = buffer.prepare(molecule, newLambda);

    // Check if the trial positions are inside blocked pockets
    if (system.insideBlockedPockets(component, trialPositions))
    {
      return {std::nullopt, hopReject};
    }

    // Compute external field energy difference
    time_begin = std::chrono::steady_clock::now();
    std::optional<RunningEnergy> externalFieldEnergyDifference = Interactions::computeExternalFieldEnergyDifference(
        system.hasExternalField, system.forceField, system.simulationBox, system.externalFieldInterpolationGrid,
        trialPositions, molecule);
    time_end = std::chrono::steady_clock::now();
    if (insertionDisabled || deletionDisabled)
    {
      component.mc_moves_cputime[Move::Types::WidomCBCFCMC][Move::Timing::ExternalField] += (time_end - time_begin);
      system.mc_moves_cputime[Move::Types::WidomCBCFCMC][Move::Timing::ExternalField] += (time_end - time_begin);
    }
    else
    {
      component.mc_moves_cputime[move][Move::Timing::LambdaExternalField] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::LambdaExternalField] += (time_end - time_begin);
    }
    if (!externalFieldEnergyDifference.has_value()) return {std::nullopt, hopReject};

    // Compute framework-molecule energy difference
    time_begin = std::chrono::steady_clock::now();
    std::optional<RunningEnergy> frameworkEnergyDifference = Interactions::computeFrameworkMoleculeEnergyDifference(
        system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
        system.frameworkCellList(), system.spanOfFrameworkAtoms(), trialPositions, molecule);
    time_end = std::chrono::steady_clock::now();
    if (insertionDisabled || deletionDisabled)
    {
      component.mc_moves_cputime[Move::Types::WidomCBCFCMC][Move::Timing::Framework] += (time_end - time_begin);
      system.mc_moves_cputime[Move::Types::WidomCBCFCMC][Move::Timing::Framework] += (time_end - time_begin);
    }
    else
    {
      component.mc_moves_cputime[move][Move::Timing::LambdaFramework] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::LambdaFramework] += (time_end - time_begin);
    }
    if (!frameworkEnergyDifference.has_value())
    {
      return {std::nullopt, hopReject};
    }

    // Compute molecule-molecule energy difference
    time_begin = std::chrono::steady_clock::now();
    std::optional<RunningEnergy> interEnergyDifference = Interactions::computeInterMolecularEnergyDifference(
        system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), trialPositions, molecule);
    time_end = std::chrono::steady_clock::now();
    if (insertionDisabled || deletionDisabled)
    {
      component.mc_moves_cputime[Move::Types::WidomCBCFCMC][Move::Timing::Molecule] += (time_end - time_begin);
      system.mc_moves_cputime[Move::Types::WidomCBCFCMC][Move::Timing::Molecule] += (time_end - time_begin);
    }
    else
    {
      component.mc_moves_cputime[move][Move::Timing::LambdaMolecule] += (time_end - time_begin);
      system.mc_moves_cputime[move][Move::Timing::LambdaMolecule] += (time_end - time_begin);
    }
    if (!interEnergyDifference.has_value())
    {
      return {std::nullopt, hopReject};
    }

    // Compute Ewald energy difference
    MC_Moves::ElectrostaticTrial electrostatics;
    const auto timer = insertionDisabled || deletionDisabled ? Move::Types::WidomCBCFCMC : move;
    const auto electrostaticDifference =
        electrostatics.timedRescale({system, component, timer}, trialPositions, molecule);

    // Compute tail-correction energy difference (Brick-CFCMC-style aggregated accounting)
    // (timed like the other terms of the hop: under the Widom move when the insertions or deletions are off)
    [[maybe_unused]] RunningEnergy tailEnergyDifference =
        timed(system, component, timer, timer == move ? Move::Timing::LambdaTail : Move::Timing::Tail,
              [&] { return system.tailEnergyDifference(trialPositions, molecule); });

    // Sum up all energy differences
    RunningEnergy energyDifference = externalFieldEnergyDifference.value() + frameworkEnergyDifference.value() +
                                     interEnergyDifference.value() + electrostaticDifference + tailEnergyDifference;

    component.mc_moves_statistics.addConstructed(move, 2);
    if (widomForm) component.mc_moves_statistics.addConstructed(Move::Types::WidomCBCFCMC);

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
      // Accept the move and update Ewald sums
      electrostatics.accept(system);
      component.mc_moves_statistics.addAccepted(move, 2);
      if (widomForm) component.mc_moves_statistics.addAccepted(Move::Types::WidomCBCFCMC);

      std::copy(trialPositions.begin(), trialPositions.end(), molecule.begin());
      system.cellListAtomsMoved(molecule);
      system.computeTailCorrectionCounts();

      component.lambdaGC.setCurrentBin(newBin);

      return {energyDifference, hopPacc};
    };

    return {std::nullopt, hopPacc};
  }
}
