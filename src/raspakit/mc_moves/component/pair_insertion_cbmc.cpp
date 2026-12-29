module;

module mc_moves_pair_insertion_cbmc;

import std;

import double3;
import component;
import molecule;
import atom;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import energy_status;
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

static std::size_t reversePairDeletionPartnerCount(const System& system, std::size_t componentB,
                                                   const double3& positionA,
                                                   [[maybe_unused]] std::span<const Atom> trialMoleculeB,
                                                   double maximumPairDistance)
{
  const std::size_t startingBeadB = system.components[componentB].startingBead;
  const double maximumPairDistanceSquared = maximumPairDistance * maximumPairDistance;
  std::size_t count = 0;

  const std::size_t firstIntegerMoleculeB = system.numberOfFractionalMoleculesPerComponent[componentB];
  for (std::size_t moleculeB = firstIntegerMoleculeB; moleculeB < system.numberOfMoleculesPerComponent[componentB];
       ++moleculeB)
  {
    const std::span<const Atom> moleculeBAtoms = system.spanOfMolecule(componentB, moleculeB);
    const double3 dr =
        system.simulationBox.applyPeriodicBoundaryConditions(positionA - moleculeBAtoms[startingBeadB].position);
    if (dr.length_squared() <= maximumPairDistanceSquared) ++count;
  }

  // The trial partner was placed inside the pair sphere and is counted as such. Tested against the radius again,
  // a partner placed within rounding of it could fall outside: with no other partner in range the count was
  // zero, the prefactor infinite, and the pair accepted whatever its energy.
  ++count;

  return count;
}

// The logarithm of the radial bias 3 r^2 / R_max^2 of a partner that is proposed with r uniform in [0, R_max] and
// not uniform in the volume of the pair sphere. A partner on top of the first molecule (r = 0) is a proposal of no
// density: its logarithm is held far beyond the range of the exponential, as 'logInsertionPrefactor' holds that of a
// reservoir of no fugacity.
static double logRadialProposalBias(double r, double maximumPairDistance)
{
  if (!(r > 0.0)) return -1.0e300;
  return std::log(3.0) + 2.0 * std::log(r / maximumPairDistance);
}

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::pairInsertionMoveCBMC(RandomNumber& random, System& system,
                                                                                 std::size_t selectedComponent)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  Component& componentA = system.components[selectedComponent];

  if (!componentA.pairComponentId.has_value() || !componentA.maximumPairDistance.has_value())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  const std::size_t componentB = componentA.pairComponentId.value();
  if (componentB >= system.components.size())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }
  // the member of the pair whose count is the TMMC macrostate, the driving component or its partner: the pair
  // changes that count by one either way, the ordinary step of the matrix (System::pairSwapTMMCMember)
  const std::optional<std::size_t> tmmcMember = system.pairSwapTMMCMember(selectedComponent);

  // Only the strictly lower-index component performs pair moves (avoids double counting and
  // ill-defined self-pairing).
  if (selectedComponent >= componentB)
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  Component& componentBRef = system.components[componentB];
  const double R_max = componentA.maximumPairDistance.value();
  // a sphere wider than the box wraps onto itself: the insertion would propose images the deletion counts once
  if (R_max <= 0.0 || !system.pairSphereFitsBox(R_max))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  componentA.mc_moves_statistics.addTrial(Move::Types::PairSwapCBMC, 0);

  const std::size_t selectedMoleculeA = system.numberOfMolecules();
  const std::size_t selectedMoleculeB = system.numberOfMolecules() + 1;

  const CBMC::GrowContext growContextA = system.makeGrowContext();

  std::optional<CBMC::GrowResult> growDataA =
      timed(system, componentA, Move::Types::PairSwapCBMC, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(random, growContextA, componentA,
                                           {.componentId = selectedComponent, .moleculeId = selectedMoleculeA});
            });

  if (!growDataA) return {std::nullopt, double3(0.0, 1.0, 0.0)};

  const double r = R_max * random.uniform();
  const double3 direction = random.UnitSphere();
  const double3 firstBeadPositionA = growDataA->atoms[componentA.startingBead].position;
  const double3 fixedFirstBeadPositionB = firstBeadPositionA + r * direction;

  std::vector<Atom> moleculeAtomDataWithTrialA(system.spanOfMoleculeAtoms().begin(),
                                               system.spanOfMoleculeAtoms().end());
  moleculeAtomDataWithTrialA.insert(moleculeAtomDataWithTrialA.end(), growDataA->atoms.begin(), growDataA->atoms.end());

  const CBMC::GrowContext growContextB = system.makeGrowContext(moleculeAtomDataWithTrialA);

  std::optional<CBMC::GrowResult> growDataB =
      timed(system, componentA, Move::Types::PairSwapCBMC, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(
                  random, growContextB, componentBRef, {.componentId = componentB, .moleculeId = selectedMoleculeB},
                  {.firstBead = CBMC::FirstBeadScheme::Fixed, .firstBeadPosition = fixedFirstBeadPositionB});
            });

  if (!growDataB) return {std::nullopt, double3(0.0, 1.0, 0.0)};
  componentA.mc_moves_statistics.addConstructed(Move::Types::PairSwapCBMC, 0);

  const std::span<const Atom> newMoleculeA = std::span(growDataA->atoms.begin(), growDataA->atoms.end());
  const std::span<const Atom> newMoleculeB = std::span(growDataB->atoms.begin(), growDataB->atoms.end());
  std::vector<double3> newElectricFieldA = std::vector<double3>(newMoleculeA.size());
  std::vector<double3> newElectricFieldB = std::vector<double3>(newMoleculeB.size());

  // The electrostatics of the pair is put together here by hand (the Fourier sum in two steps, and further down
  // the field of the fixed framework and of the other molecules at the two new ones) and not through
  // MC_Moves::ElectrostaticTrial. Three terms are not in it: the real-space part of bond dipoles
  // ('bondDipoleRealDifference'), the reciprocal field of the guests of UseEwaldGuestPolarization (the two spectra
  // are put back to what they were before the polarization is worked out) and the reciprocal field of mobile
  // framework atoms ('fixedFrameworkStoredEik' holds the fixed atoms only). None of the three can be asked of this
  // move: System::validateBondDipoles, which the constructor of a system runs and, through
  // InputReader::validateElectrostatics, the input reader and the set-up of the drivers, refuses PairSwap and
  // PairSwapCBMC for a system with bond dipoles (of a guest or of the framework) and for one whose polarization
  // follows the live reciprocal field ('usesLivePolarization': UseEwaldGuestPolarization, or a framework with
  // mobile atoms). What remains is the polarization by a fixed framework without the guest field, where
  // 'frameworkFieldEik()' is 'fixedFrameworkStoredEik' and the terms below are all there are. The two moves are to
  // stay off the list of that function until they carry these terms (PairSwapCFCMC and PairSwapCBCFCMC, which are
  // on it, do: 'bondDipoleRealDifference' and Interactions::fractionalInsertionPolarization).
  const auto savedStoredEik = system.storedEik;
  const auto savedTrialEik = system.trialEik;

  time_begin = std::chrono::steady_clock::now();
  RunningEnergy energyFourierDifferenceA = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, newMoleculeA, {}, system.ewaldMoveNetCharge(),
      system.ewaldMoveChargeDerivative({}));
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  RunningEnergy energyFourierDifferenceB = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, newMoleculeB, {},
      system.ewaldMoveNetCharge() +
          (system.forceField.omitInterInteractions ? 0.0 : system.components[selectedComponent].netCharge),
      // the dU/dlambda-tagged charge besides B: the system's, and that of A, which step A added
      system.ewaldMoveChargeDerivative({}, std::array<std::span<const Atom>, 1>{std::span<const Atom>(newMoleculeA)}));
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
              // Each molecule against the background it was grown against: A against the existing molecules, B
              // against the existing molecules plus A, so the A-B tail cross term is counted exactly once.
              return Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), newMoleculeA, {}) +
                     Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, moleculeAtomDataWithTrialA, newMoleculeB, {}) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), newMoleculeA, {}) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), newMoleculeB, {});
            });

  std::vector<double3> electricFieldNeighborDelta;
  RunningEnergy polarizationDifference;
  if (system.forceField.computePolarization)
  {
    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), newElectricFieldA, {},
                                                                  growDataA->atoms, {});

    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, newElectricFieldA, {}, growDataA->atoms, {});

    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), newElectricFieldB, {},
                                                                  growDataB->atoms, {});

    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, newElectricFieldB, {}, growDataB->atoms, {});

    if (!system.forceField.omitInterPolarization)
    {
      electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));

      // Field on the two inserted molecules from the existing molecules, and the reciprocal field change on those
      // existing molecules (the inter-molecular energy is already captured by the CBMC growth).
      [[maybe_unused]] std::optional<RunningEnergy> eA =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, electricFieldNeighborDelta, newElectricFieldA,
              std::span<double3>{}, system.spanOfMoleculeAtoms(), growDataA->atoms, {});
      [[maybe_unused]] std::optional<RunningEnergy> eB =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, electricFieldNeighborDelta, newElectricFieldB,
              std::span<double3>{}, system.spanOfMoleculeAtoms(), growDataB->atoms, {});

      // Mutual A-B field (their interaction energy is already included through CBMC growth of B in the presence of A).
      std::vector<double3> fieldOnAfromB(growDataA->atoms.size());
      std::vector<double3> fieldOnBfromA(growDataB->atoms.size());
      [[maybe_unused]] std::optional<RunningEnergy> eAB =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, fieldOnAfromB, fieldOnBfromA, std::span<double3>{},
              growDataA->atoms, growDataB->atoms, {});
      for (std::size_t i = 0; i < newElectricFieldA.size(); ++i) newElectricFieldA[i] += fieldOnAfromB[i];
      for (std::size_t i = 0; i < newElectricFieldB.size(); ++i) newElectricFieldB[i] += fieldOnBfromA[i];
    }

    polarizationDifference =
        Interactions::computePolarizationEnergyDifference(system.forceField, newElectricFieldA, {}, growDataA->atoms) +
        Interactions::computePolarizationEnergyDifference(system.forceField, newElectricFieldB, {}, growDataB->atoms);

    if (!system.forceField.omitInterPolarization)
    {
      polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
          system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
          system.spanOfMoleculeAtoms());
    }
  }

  // Ewald, tail and polarization energy differences in log space (the Boltzmann factor of the Fourier/self
  // terms of charged molecules overflows or underflows on its own)
  const double logCorrectionFactorEwald =
      -system.beta * (energyFourierDifference.potentialEnergy() + tailEnergyDifference.potentialEnergy() +
                      polarizationDifference.potentialEnergy());

  // Molecule B is proposed with r uniform in [0, R_max] instead of uniform in the sphere volume,
  // giving the radial bias 3 r^2 / R_max^2 relative to the sphere-volume factor V_s.
  const double logDistanceBias = logRadialProposalBias(r, R_max);
  const double sphereVolume = (4.0 / 3.0) * std::numbers::pi * R_max * R_max * R_max;

  const double logIdealGasA = componentA.logIdealGasRosenbluthWeight();
  const double logIdealGasB = componentBRef.logIdealGasRosenbluthWeight();

  const std::size_t N_A = system.numberOfIntegerMoleculesPerComponent[selectedComponent];
  const std::size_t k_new = reversePairDeletionPartnerCount(
      system, componentB, growDataA->atoms[componentA.startingBead].position, growDataB->atoms, R_max);

  // One factor beta*f*V per molecule: the box volume V for A (placed anywhere) and the sphere
  // volume V_s for B (confined to the pair sphere); the reverse deletion selects A among N_A+1
  // integer molecules and B among the k_new in-range partners.
  // (a reservoir of no fugacity gives no insertion: see 'logInsertionPrefactor')
  // Each factor is taken as a logarithm of its own, by the function the swap of a single molecule uses, and the
  // radial bias is added as a logarithm. The products beta * f_A * V and beta * f_B * V_s * bias were formed
  // first and their logarithms taken after: for the fugacity of an ion far below that of its partner (the two
  // logarithms add up to an ordinary number) the product of the small one is below the range of a double, nought
  // in a build that flushes such numbers, and the pair was never inserted.
  const double logPreFactor =
      MC_Moves::logInsertionPrefactor(system.beta, componentA.molFraction,
                                      componentA.fugacityCoefficient.value_or(1.0), system.pressure,
                                      system.simulationBox.volume, N_A + 1uz) +
      MC_Moves::logInsertionPrefactor(system.beta, componentBRef.molFraction,
                                      componentBRef.fugacityCoefficient.value_or(1.0), system.pressure, sphereVolume,
                                      k_new) +
      logDistanceBias;

  // Rosenbluth weights through their exact logarithms (raw weights of long chains underflow to zero).
  const double Pacc = MC_Moves::boundedExp(logCorrectionFactorEwald + logPreFactor + growDataA->logRosenbluthWeight -
                                           logIdealGasA + growDataB->logRosenbluthWeight - logIdealGasB);

  const std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[tmmcMember.value_or(selectedComponent)];

  if (tmmcMember.has_value() && system.tmmc.rejectOutOfBound && oldN >= system.tmmc.maxMacrostate)
  {
    return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
  }

  const std::size_t newN = oldN == std::numeric_limits<std::size_t>::max() ? oldN : oldN + 1;
  const double biasTransitionMatrix =
      tmmcMember.has_value() ? system.tmmcIntegerSwapBiasFactor(tmmcMember.value(), newN, oldN) : 1.0;

  if (MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc))
  {
    componentA.mc_moves_statistics.addAccepted(Move::Types::PairSwapCBMC, 0);

    // Commit the field changes on the existing molecules before appending the two new molecules (and their fields).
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
                                               system.simulationBox, system.components, newMoleculeA, {});
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    system.insertMoleculePolarization(selectedComponent, growDataA->molecule, growDataA->atoms, newElectricFieldA);

    Interactions::energyDifferenceEwaldFourier(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                               system.storedEik, system.trialEik, system.forceField,
                                               system.simulationBox, system.components, newMoleculeB, {});
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    system.insertMoleculePolarization(componentB, growDataB->molecule, growDataB->atoms, newElectricFieldB);

    return {growDataA->energies + growDataB->energies + energyFourierDifference + tailEnergyDifference +
                polarizationDifference,
            double3(0.0, 1.0 - Pacc, Pacc)};
  }

  return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
}

std::pair<std::optional<RunningEnergy>, double3> MC_Moves::pairInsertionMove(RandomNumber& random, System& system,
                                                                             std::size_t selectedComponent)
{
  std::chrono::steady_clock::time_point time_begin, time_end;
  Component& componentA = system.components[selectedComponent];

  if (!componentA.pairComponentId.has_value() || !componentA.maximumPairDistance.has_value())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  const std::size_t componentB = componentA.pairComponentId.value();
  if (componentB >= system.components.size())
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }
  // the member of the pair whose count is the TMMC macrostate, the driving component or its partner: the pair
  // changes that count by one either way, the ordinary step of the matrix (System::pairSwapTMMCMember)
  const std::optional<std::size_t> tmmcMember = system.pairSwapTMMCMember(selectedComponent);

  // Only the strictly lower-index component performs pair moves (avoids double counting and
  // ill-defined self-pairing).
  if (selectedComponent >= componentB)
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  Component& componentBRef = system.components[componentB];
  const double R_max = componentA.maximumPairDistance.value();
  // a sphere wider than the box wraps onto itself: the insertion would propose images the deletion counts once
  if (R_max <= 0.0 || !system.pairSphereFitsBox(R_max))
  {
    return {std::nullopt, double3(0.0, 1.0, 0.0)};
  }

  componentA.mc_moves_statistics.addTrial(Move::Types::PairSwap, 0);

  const std::size_t selectedMoleculeA = system.numberOfMolecules();
  const std::size_t selectedMoleculeB = system.numberOfMolecules() + 1;

  const CBMC::GrowContext growContextA = system.makeGrowContext();

  std::optional<CBMC::GrowResult> growDataA =
      timed(system, componentA, Move::Types::PairSwap, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(random, growContextA, componentA,
                                           {.componentId = selectedComponent, .moleculeId = selectedMoleculeA});
            });

  if (!growDataA) return {std::nullopt, double3(0.0, 1.0, 0.0)};

  const double r = R_max * std::cbrt(random.uniform());
  const double3 direction = random.UnitSphere();
  const double3 firstBeadPositionA = growDataA->atoms[componentA.startingBead].position;
  const double3 fixedFirstBeadPositionB = firstBeadPositionA + r * direction;

  std::vector<Atom> moleculeAtomDataWithTrialA(system.spanOfMoleculeAtoms().begin(),
                                               system.spanOfMoleculeAtoms().end());
  moleculeAtomDataWithTrialA.insert(moleculeAtomDataWithTrialA.end(), growDataA->atoms.begin(), growDataA->atoms.end());

  const CBMC::GrowContext growContextB = system.makeGrowContext(moleculeAtomDataWithTrialA);

  std::optional<CBMC::GrowResult> growDataB =
      timed(system, componentA, Move::Types::PairSwap, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(
                  random, growContextB, componentBRef, {.componentId = componentB, .moleculeId = selectedMoleculeB},
                  {.firstBead = CBMC::FirstBeadScheme::Fixed, .firstBeadPosition = fixedFirstBeadPositionB});
            });

  if (!growDataB) return {std::nullopt, double3(0.0, 1.0, 0.0)};
  componentA.mc_moves_statistics.addConstructed(Move::Types::PairSwap, 0);

  const std::span<const Atom> newMoleculeA = std::span(growDataA->atoms.begin(), growDataA->atoms.end());
  const std::span<const Atom> newMoleculeB = std::span(growDataB->atoms.begin(), growDataB->atoms.end());
  std::vector<double3> newElectricFieldA = std::vector<double3>(newMoleculeA.size());
  std::vector<double3> newElectricFieldB = std::vector<double3>(newMoleculeB.size());

  // (the electrostatics by hand, as in the CBMC move above: see there for the terms it leaves out and why none of
  // them can be asked of this move)
  const auto savedStoredEik = system.storedEik;
  const auto savedTrialEik = system.trialEik;

  time_begin = std::chrono::steady_clock::now();
  RunningEnergy energyFourierDifferenceA = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, newMoleculeA, {}, system.ewaldMoveNetCharge(),
      system.ewaldMoveChargeDerivative({}));
  Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
  RunningEnergy energyFourierDifferenceB = Interactions::energyDifferenceEwaldFourier(
      system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik, system.forceField,
      system.simulationBox, system.components, newMoleculeB, {},
      system.ewaldMoveNetCharge() +
          (system.forceField.omitInterInteractions ? 0.0 : system.components[selectedComponent].netCharge),
      // the dU/dlambda-tagged charge besides B: the system's, and that of A, which step A added
      system.ewaldMoveChargeDerivative({}, std::array<std::span<const Atom>, 1>{std::span<const Atom>(newMoleculeA)}));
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
              // Each molecule against the background it was grown against: A against the existing molecules, B
              // against the existing molecules plus A, so the A-B tail cross term is counted exactly once.
              return Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfMoleculeAtoms(), newMoleculeA, {}) +
                     Interactions::computeInterMolecularTailEnergyDifference(
                         system.forceField, system.simulationBox, moleculeAtomDataWithTrialA, newMoleculeB, {}) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), newMoleculeA, {}) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(
                         system.forceField, system.simulationBox, system.spanOfFrameworkAtoms(), newMoleculeB, {});
            });

  std::vector<double3> electricFieldNeighborDelta;
  RunningEnergy polarizationDifference;
  if (system.forceField.computePolarization)
  {
    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), newElectricFieldA, {},
                                                                  growDataA->atoms, {});

    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, newElectricFieldA, {}, growDataA->atoms, {});

    Interactions::computeFrameworkMoleculeElectricFieldDifference(system.forceField, system.simulationBox,
                                                                  system.spanOfFrameworkAtoms(), newElectricFieldB, {},
                                                                  growDataB->atoms, {});

    Interactions::computeEwaldFourierElectricFieldDifference(
        system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik, system.storedEik,
        system.trialEik, system.forceField, system.simulationBox, newElectricFieldB, {}, growDataB->atoms, {});

    if (!system.forceField.omitInterPolarization)
    {
      electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));

      // Field on the two inserted molecules from the existing molecules, and the reciprocal field change on those
      // existing molecules (the inter-molecular energy is already captured by the CBMC growth).
      [[maybe_unused]] std::optional<RunningEnergy> eA =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, electricFieldNeighborDelta, newElectricFieldA,
              std::span<double3>{}, system.spanOfMoleculeAtoms(), growDataA->atoms, {});
      [[maybe_unused]] std::optional<RunningEnergy> eB =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, electricFieldNeighborDelta, newElectricFieldB,
              std::span<double3>{}, system.spanOfMoleculeAtoms(), growDataB->atoms, {});

      // Mutual A-B field (their interaction energy is already included through CBMC growth of B in the presence of A).
      std::vector<double3> fieldOnAfromB(growDataA->atoms.size());
      std::vector<double3> fieldOnBfromA(growDataB->atoms.size());
      [[maybe_unused]] std::optional<RunningEnergy> eAB =
          Interactions::computeInterMolecularPolarizationElectricFieldDifference(
              system.forceField, system.simulationBox, fieldOnAfromB, fieldOnBfromA, std::span<double3>{},
              growDataA->atoms, growDataB->atoms, {});
      for (std::size_t i = 0; i < newElectricFieldA.size(); ++i) newElectricFieldA[i] += fieldOnAfromB[i];
      for (std::size_t i = 0; i < newElectricFieldB.size(); ++i) newElectricFieldB[i] += fieldOnBfromA[i];
    }

    polarizationDifference =
        Interactions::computePolarizationEnergyDifference(system.forceField, newElectricFieldA, {}, growDataA->atoms) +
        Interactions::computePolarizationEnergyDifference(system.forceField, newElectricFieldB, {}, growDataB->atoms);

    if (!system.forceField.omitInterPolarization)
    {
      polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
          system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
          system.spanOfMoleculeAtoms());
    }
  }

  // Ewald, tail and polarization energy differences in log space (the Boltzmann factor of the Fourier/self
  // terms of charged molecules overflows or underflows on its own)
  const double logCorrectionFactorEwald =
      -system.beta * (energyFourierDifference.potentialEnergy() + tailEnergyDifference.potentialEnergy() +
                      polarizationDifference.potentialEnergy());

  // Molecule B is proposed uniformly in the sphere volume (r = R_max * cbrt(u)), so there is no
  // radial bias.
  const double sphereVolume = (4.0 / 3.0) * std::numbers::pi * R_max * R_max * R_max;

  const double logIdealGasA = componentA.logIdealGasRosenbluthWeight();
  const double logIdealGasB = componentBRef.logIdealGasRosenbluthWeight();

  const std::size_t N_A = system.numberOfIntegerMoleculesPerComponent[selectedComponent];
  const std::size_t k_new = reversePairDeletionPartnerCount(
      system, componentB, growDataA->atoms[componentA.startingBead].position, growDataB->atoms, R_max);

  // One factor beta*f*V per molecule: the box volume V for A (placed anywhere) and the sphere
  // volume V_s for B (confined to the pair sphere); the reverse deletion selects A among N_A+1
  // integer molecules and B among the k_new in-range partners.
  // (a reservoir of no fugacity gives no insertion: see 'logInsertionPrefactor'; each factor as a logarithm of
  // its own and not of the product beta * f * V, which is below the range of a double for a small fugacity: see
  // the CBMC move above)
  const double logPreFactor =
      MC_Moves::logInsertionPrefactor(system.beta, componentA.molFraction,
                                      componentA.fugacityCoefficient.value_or(1.0), system.pressure,
                                      system.simulationBox.volume, N_A + 1uz) +
      MC_Moves::logInsertionPrefactor(system.beta, componentBRef.molFraction,
                                      componentBRef.fugacityCoefficient.value_or(1.0), system.pressure, sphereVolume,
                                      k_new);

  // Rosenbluth weights through their exact logarithms (raw weights of long chains underflow to zero).
  const double Pacc = MC_Moves::boundedExp(logCorrectionFactorEwald + logPreFactor + growDataA->logRosenbluthWeight -
                                           logIdealGasA + growDataB->logRosenbluthWeight - logIdealGasB);

  const std::size_t oldN = system.numberOfIntegerMoleculesPerComponent[tmmcMember.value_or(selectedComponent)];

  if (tmmcMember.has_value() && system.tmmc.rejectOutOfBound && oldN >= system.tmmc.maxMacrostate)
  {
    return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
  }

  const std::size_t newN = oldN == std::numeric_limits<std::size_t>::max() ? oldN : oldN + 1;
  const double biasTransitionMatrix =
      tmmcMember.has_value() ? system.tmmcIntegerSwapBiasFactor(tmmcMember.value(), newN, oldN) : 1.0;

  if (MC_Moves::acceptedWithBias(random.uniform(), biasTransitionMatrix, Pacc))
  {
    componentA.mc_moves_statistics.addAccepted(Move::Types::PairSwap, 0);

    // Commit the field changes on the existing molecules before appending the two new molecules (and their fields).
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
                                               system.simulationBox, system.components, newMoleculeA, {});
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    system.insertMoleculePolarization(selectedComponent, growDataA->molecule, growDataA->atoms, newElectricFieldA);

    Interactions::energyDifferenceEwaldFourier(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                               system.storedEik, system.trialEik, system.forceField,
                                               system.simulationBox, system.components, newMoleculeB, {});
    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);
    system.insertMoleculePolarization(componentB, growDataB->molecule, growDataB->atoms, newElectricFieldB);

    return {growDataA->energies + growDataB->energies + energyFourierDifference + tailEnergyDifference +
                polarizationDifference,
            double3(0.0, 1.0 - Pacc, Pacc)};
  }

  return {std::nullopt, double3(0.0, 1.0 - Pacc, Pacc)};
}
