module;

module mc_moves_volume;

import std;
import units;
import mbx_trial;
import finite_double;
import finite_value;

import mc_moves_acceptance;

import component;
import atom;
import molecule;
import int3;
import double3;
import double3x3;
import simd_quatd;
import simulationbox;
import cbmc;
import randomnumbers;
import system;
import energy_status;
import energy_status_inter;
import running_energy;
import property_lambda_probability_histogram;
import property_widom;
import averages;
import forcefield;
import ewald_structure_factor;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_polarization_operator;
import mc_moves_move_types;
import mc_moves_cputime;

MC_Moves::SavedVolumeState MC_Moves::saveVolumeState(const System& system)
{
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  SavedVolumeState saved{.box = system.simulationBox,
                         .molecules = system.moleculeData,
                         .atoms = std::vector<Atom>(atoms.begin(), atoms.end()),
                         .storedEik = system.storedEik,
                         .fixedFrameworkStoredEik = system.fixedFrameworkStoredEik,
                         .electricField = {},
                         .cutOffFrameworkVDW = system.forceField.cutOffFrameworkVDW,
                         .cutOffMoleculeVDW = system.forceField.cutOffMoleculeVDW,
                         .cutOffCoulomb = system.forceField.cutOffCoulomb,
                         .ewaldAlpha = system.forceField.EwaldAlpha,
                         .numberOfWaveVectors = system.forceField.numberOfWaveVectors,
                         .reciprocalIntegerCutOffSquared = system.forceField.reciprocalIntegerCutOffSquared,
                         .reciprocalCutOffSquared = system.forceField.reciprocalCutOffSquared};
  if (system.forceField.computePolarization)
  {
    const std::span<const double3> electricField = system.spanOfMoleculeElectricField();
    saved.electricField.assign(electricField.begin(), electricField.end());
  }
  return saved;
}

namespace
{
bool mbxVolumeEndpointPassesOverlapScreen(const System& system)
{
  if (!system.usesMBX()) return true;
  // The overlap criterion is the energy of one pair. Compare each pair with it, not the sum of all pairs.
  // The sum increases with the number of molecules. For a water model with a positive mean VDW energy, the sum
  // exceeds the criterion in a large box and then each volume trial is rejected.
  const auto screening = Interactions::computeInterMolecularEnergyWithOverlapCheck(
      system.forceField, system.simulationBox, system.spanOfMoleculeAtoms());
  return screening.has_value() && isFiniteDouble(screening->moleculeMoleculeVDW);
}
}  // namespace

std::optional<RunningEnergy> MC_Moves::applyTrialVolume(System& system, const SimulationBox& newBox,
                                                        bool classicalEnergy, std::span<double> mbxTerms)
{
  // The conventional overlap energy is a proposal filter, not part of the MBX target.
  // Screen both endpoints using each endpoint's own cell and cutoffs so that this
  // volume proposal and its reverse always have the same support.
  if (!mbxVolumeEndpointPassesOverlapScreen(system)) return std::nullopt;

  // Scale molecules by their centre of mass: only the centre-of-mass fractional position is kept fixed while
  // each molecule is translated rigidly. This preserves the internal geometry of both rigid and flexible
  // molecules. The framework atoms are untouched.
  std::pair<std::vector<Molecule>, std::vector<Atom>> newPositions =
      system.scaledCenterOfMassPositions(system.simulationBox, newBox);

  system.simulationBox = newBox;
  std::copy(newPositions.first.begin(), newPositions.first.end(), system.moleculeData.begin());
  std::copy(newPositions.second.begin(), newPositions.second.end(), system.spanOfMoleculeAtoms().begin());

  system.forceField.initializeAutomaticCutOff(newBox);
  system.forceField.initializeEwaldParameters(newBox);
  // The stored structure factor of the rigid framework belongs to the old box: its reciprocal vectors, Ewald
  // alpha and wave-vector count all change with the cell (the atoms stay where they are). The total energy
  // only computes it when it is absent, so it is rebuilt here for the trial box.
  if (!system.spanOfRigidFrameworkAtoms().empty()) system.precomputeTotalRigidEnergy();

  // (the MBX energy of a whole configuration screens the pairs itself, 'System::computeMBXEnergies')
  if (classicalEnergy && !mbxVolumeEndpointPassesOverlapScreen(system)) return std::nullopt;
  bool overlap = false;
  const RunningEnergy trialEnergy =
      classicalEnergy ? system.computeClassicalEnergies(&overlap) : system.computeTotalEnergies(&overlap, mbxTerms);
  if (overlap) return std::nullopt;
  return trialEnergy;
}

void MC_Moves::restoreVolumeState(System& system, const SavedVolumeState& saved)
{
  system.simulationBox = saved.box;
  system.moleculeData = saved.molecules;
  std::copy(saved.atoms.begin(), saved.atoms.end(), system.spanOfMoleculeAtoms().begin());
  system.storedEik = saved.storedEik;
  system.fixedFrameworkStoredEik = saved.fixedFrameworkStoredEik;
  system.mobileFrameworkFieldEik.clear();
  if (system.forceField.computePolarization)
  {
    std::copy(saved.electricField.begin(), saved.electricField.end(), system.spanOfMoleculeElectricField().begin());
  }

  const bool vdwCutOffChanged = system.forceField.cutOffFrameworkVDW != saved.cutOffFrameworkVDW ||
                                system.forceField.cutOffMoleculeVDW != saved.cutOffMoleculeVDW;
  system.forceField.cutOffFrameworkVDW = saved.cutOffFrameworkVDW;
  system.forceField.cutOffMoleculeVDW = saved.cutOffMoleculeVDW;
  // the shifts and tail corrections follow an automatic VDW cut-off (see ForceField::initializeAutomaticCutOff)
  if (vdwCutOffChanged) system.forceField.preComputeCutOffDependentParameters();
  system.forceField.cutOffCoulomb = saved.cutOffCoulomb;
  system.forceField.EwaldAlpha = saved.ewaldAlpha;
  system.forceField.numberOfWaveVectors = saved.numberOfWaveVectors;
  system.forceField.reciprocalIntegerCutOffSquared = saved.reciprocalIntegerCutOffSquared;
  system.forceField.reciprocalCutOffSquared = saved.reciprocalCutOffSquared;
  system.forceField.updateEwaldRealSpaceTable();

  // 'applyTrialVolume' rebuilt the molecule cell list (via 'computeTotalEnergies') for the trial box and
  // positions; it must not survive the restore (the box comparison in 'isCurrent' would catch a changed box,
  // but a restored cut-off or an identical box would not).
  system.invalidateCellList();
}

bool MC_Moves::volumeTrialBoxFitsCutOffs(const System& system, const SimulationBox& newBox)
{
  const ForceField& forceField = system.forceField;
  const double3 widths = newBox.perpendicularWidths();
  const double halfSmallestWidth = 0.5 * std::min({widths.x, widths.y, widths.z});

  // A box without volume, or one whose widths are not numbers, fits nothing. The comparisons below do not say so:
  // they are not defined on a NaN under -ffast-math, and with automatic cut-offs none of them is made.
  if (!isFiniteValue(halfSmallestWidth) || !(halfSmallestWidth > 0.0)) return false;

  if (!forceField.cutOffMoleculeVDWAutomatic && forceField.cutOffMoleculeVDW > halfSmallestWidth) return false;
  if (!forceField.cutOffFrameworkVDWAutomatic && !system.spanOfFrameworkAtoms().empty() &&
      forceField.cutOffFrameworkVDW > halfSmallestWidth)
  {
    return false;
  }
  if (forceField.useCharge && !forceField.cutOffCoulombAutomatic && forceField.cutOffCoulomb > halfSmallestWidth)
  {
    return false;
  }
  // The cut-off that the box is held to at the start ('System::checkMinimumImageCutOffs'), which is the largest of
  // the above and of the capture radii of the cross-link bonds and of the polymerization. A partner is looked for
  // within a capture radius with the image that rounding gives, the nearest only up to half the smallest width:
  // with the cut-offs automatic, or shorter than the radius, a volume move could shrink or shear the box below
  // twice the radius, which the start and the barostats of MD refuse.
  if (system.minimumImageCutOff() > halfSmallestWidth) return false;
  // MBX has cut-offs of its own (the real-space sums and the many-body polynomials), fixed by its settings: its
  // minimum image needs them inside the trial box as well
  // (MBX asks for a cell that is wider than twice its cut-offs, not as wide: a cell at the limit is refused here,
  // where the energy would end the run on it)
  if (system.usesMBX() && system.mbx.engine.largestCutOff(system.mbx.settings) >= halfSmallestWidth) return false;
  // The fixed water ESP mesh resolves cells up to a length set by the real-space cut-off; a larger trial cell is
  // outside the sampled domain (refused like a cell below a cut-off, where the ESP evaluation would end the run).
  if (system.usesMBX() && system.mbx.acceleration.gpuWaterESP &&
      std::max({widths.x, widths.y, widths.z}) >= system.mbx.engine.waterESPMaximumCellLength(system.mbx.settings))
    return false;
  // The pair and group moves need their partner sphere inside the minimum image (see System::pairSphereFitsBox) and
  // are not performed in a smaller box: a trial box below that width is refused like one below a cut-off (it was
  // accepted, after which every pair or group swap of the run returned without a trial).
  if (system.largestPairOrGroupDistance() > halfSmallestWidth) return false;
  // An automatic cut-off follows the box: it can fall below the switching distance, or leave the range in which the
  // Ewald parameters follow from the precision. The trial ended the run there, where it only has to be rejected.
  if (!forceField.automaticCutOffIsUsable(std::nextafter(halfSmallestWidth, 0.0))) return false;
  // Mutual polarization has no energy for a cell in which a molecule meets its own periodic image, and ends the run on
  // one: an extended molecule in a box that shrinks reaches it while every cut-off still fits. The molecules are
  // moved whole, so their present shapes are those of the trial box; an automatic cut-off is the one it will have
  // there ('ForceField::initializeAutomaticCutOff').
  if (forceField.computePolarization && forceField.mutualPolarization())
  {
    const double cutOff =
        forceField.cutOffCoulombAutomatic ? std::nextafter(halfSmallestWidth, 0.0) : forceField.cutOffCoulomb;
    if (Interactions::Polarization::reachesOwnPeriodicImage(forceField, newBox, cutOff, system.spanOfMoleculeAtoms(),
                                                            system.components))
    {
      return false;
    }
  }
  return true;
}

std::optional<RunningEnergy> MC_Moves::volumeMove(RandomNumber& random, System& system)
{
  Move::Types move = Move::Types::VolumeChange;
  MBXVolumeTrial mbxTrial(system, move);

  // Update volume move counts
  system.mc_moves_statistics.addTrial(move);

  RunningEnergy oldTotalEnergy = system.runningEnergies;
  // Every centre of mass the trial scales, including reserved fractional slots (the integer loading
  // is a different N: it is the observable, not the Jacobian exponent).
  const double numberOfMolecules = numberOfScaledMolecules(system);
  double oldVolume = system.simulationBox.volume;
  double maxVolumeChange = system.mc_moves_statistics.getMaxChange(move);

  // Propose a new volume change
  double newVolume = std::exp(std::log(oldVolume) + maxVolumeChange * (2.0 * random.uniform() - 1.0));

  // Compute scaling factor for box dimensions
  double scale = std::pow(newVolume / oldVolume, 1.0 / 3.0);

  SimulationBox newBox = system.simulationBox.scaled(scale);

  // a user-fixed cut-off must keep fitting the minimum-image convention of the trial box
  if (!volumeTrialBoxFitsCutOffs(system, newBox)) return std::nullopt;

  // The trial box is applied to the live system and its exact total energy computed; every non-accepting exit
  // restores the saved state.
  const SavedVolumeState saved = saveVolumeState(system);
  const RestoreOnException restoreOnException{[&] { restoreVolumeState(system, saved); }};
  const double oldEnergy = mbxTrial.delayedAcceptance
                               ? timed(system, move, Move::Timing::NonEwald,
                                       [&] { return system.computeClassicalEnergies().potentialEnergy(); })
                               : oldTotalEnergy.potentialEnergy();
  // A molecular move may reuse only the accepted cell and coordinates.
  const bool hadWindow = system.endMBXTrialWindow();
  const auto finishTrial = [&](std::optional<RunningEnergy> difference)
  {
    if (hadWindow) system.beginMBXTrialWindow();
    return difference;
  };
  const std::span<double> logTerms = mbxTrial.logTerms();
  const std::optional<RunningEnergy> trialEnergy =
      timed(system, move, Move::Timing::NonEwald,
            [&] { return applyTrialVolume(system, newBox, mbxTrial.delayedAcceptance, logTerms); });

  if (!trialEnergy.has_value())
  {
    restoreVolumeState(system, saved);
    return finishTrial(std::nullopt);
  }
  RunningEnergy newTotalEnergy = trialEnergy.value();

  // Update constructed move counts
  system.mc_moves_statistics.addConstructed(move);

  // With 'ExternalPressureX/Y/Z' the work is the one the anisotropic move weighs its boxes with: the two moves
  // sampled different distributions (the scalar pressure here, the tensor there), and alone this move ignored
  // the tensor. A hydrostatic tensor is the scalar pressure, p dV.
  const double3& tensor = system.pressureTensorDiagonal;
  const bool hydrostatic = tensor.x == tensor.y && tensor.y == tensor.z;
  const double pressureWork = hydrostatic ? system.pressure * (newVolume - oldVolume)
                                          : anisotropicPressureWork(system, saved.box, newBox);

  // Apply acceptance/rejection rule
  const double energyDifference = newTotalEnergy.potentialEnergy() - oldEnergy;
  double probability = MC_Moves::boundedExp((numberOfMolecules + 1.0) * std::log(newVolume / oldVolume) -
                                            (pressureWork + energyDifference) * system.beta);
  const double firstDraw = random.uniform();
  const bool accepted =
      mbxTrial.accept(random, firstDraw, energyDifference, oldTotalEnergy, newTotalEnergy, probability);
  if (accepted)
  {
    // Move accepted: the system already holds the new box, positions, structure factors and electric field.
    system.mc_moves_statistics.addAccepted(move);
    system.maybeRebuildEnergyBiasGridsAfterFrameworkMove();
    if (system.writeEnergyLog)
    {
      system.writeAcceptedEnergyLog("volume", std::numeric_limits<std::size_t>::max(), newTotalEnergy, logTerms,
                                    newTotalEnergy.potentialEnergy() - oldTotalEnergy.potentialEnergy(), probability);
    }
    return finishTrial(volumeEnergyDifference(newTotalEnergy, oldTotalEnergy));
  }

  restoreVolumeState(system, saved);
  return finishTrial(std::nullopt);
}

RunningEnergy MC_Moves::volumeEnergyDifference(RunningEnergy newTotalEnergy, const RunningEnergy& oldTotalEnergy)
{
  newTotalEnergy.translationalKineticEnergy = oldTotalEnergy.translationalKineticEnergy;
  newTotalEnergy.rotationalKineticEnergy = oldTotalEnergy.rotationalKineticEnergy;
  newTotalEnergy.NoseHooverEnergy = oldTotalEnergy.NoseHooverEnergy;
  newTotalEnergy.thermobarostatEnergy = oldTotalEnergy.thermobarostatEnergy;
  return newTotalEnergy - oldTotalEnergy;
}

double MC_Moves::anisotropicPressureWork(const System& system, const SimulationBox& oldBox, const SimulationBox& newBox)
{
  const double3& p = system.pressureTensorDiagonal;
  const double hydrostaticPressure = (p.x + p.y + p.z) / 3.0;

  // hydrostatic part: the exact p dV of the NpT ensemble
  const double hydrostaticWork = hydrostaticPressure * (newBox.volume - oldBox.volume);

  // deviatoric part: a constant tension -V_0 (p_aa - p) / L_a^0 on each pair of faces (linear strain with
  // respect to the reference cell); it vanishes identically for a hydrostatic pressure tensor
  // (The lengths divided by are those of the box the system was made with, which every constructor of System sets
  // and which has a volume: they are positive, and need no guard here.)
  const SimulationBox& reference = system.referenceSimulationBox;
  const double deviatoricWork =
      reference.volume * ((p.x - hydrostaticPressure) * (newBox.lengthA - oldBox.lengthA) / reference.lengthA +
                          (p.y - hydrostaticPressure) * (newBox.lengthB - oldBox.lengthB) / reference.lengthB +
                          (p.z - hydrostaticPressure) * (newBox.lengthC - oldBox.lengthC) / reference.lengthC);

  return hydrostaticWork + deviatoricWork;
}

std::optional<RunningEnergy> MC_Moves::anisotropicVolumeMove(RandomNumber& random, System& system)
{
  Move::Types move = Move::Types::AnisotropicVolumeChange;

  system.mc_moves_statistics.addTrial(move);

  RunningEnergy oldTotalEnergy = system.runningEnergies;
  const double numberOfMolecules = numberOfScaledMolecules(system);

  const double3 maxVolumeChange(system.mc_moves_statistics.getMaxChange(move, 0),
                                system.mc_moves_statistics.getMaxChange(move, 1),
                                system.mc_moves_statistics.getMaxChange(move, 2));

  const double3 scale(std::exp(maxVolumeChange.x * (2.0 * random.uniform() - 1.0)),
                      std::exp(maxVolumeChange.y * (2.0 * random.uniform() - 1.0)),
                      std::exp(maxVolumeChange.z * (2.0 * random.uniform() - 1.0)));

  SimulationBox newBox = system.simulationBox.scaled(scale);

  // a user-fixed cut-off must keep fitting the minimum-image convention of the trial box (a single axis can
  // be compressed well below the others)
  if (!volumeTrialBoxFitsCutOffs(system, newBox)) return std::nullopt;

  const SavedVolumeState saved = saveVolumeState(system);
  const RestoreOnException restoreOnException{[&] { restoreVolumeState(system, saved); }};
  const std::optional<RunningEnergy> trialEnergy =
      timed(system, move, Move::Timing::NonEwald, [&] { return applyTrialVolume(system, newBox); });

  if (!trialEnergy.has_value())
  {
    restoreVolumeState(system, saved);
    return std::nullopt;
  }
  RunningEnergy newTotalEnergy = trialEnergy.value();

  system.mc_moves_statistics.addConstructed(move);

  // The box lengths are sampled uniformly in ln L_a, so the Jacobian is (V_n/V_o)^{N+1} as for the isotropic
  // move. The pressure work is the exact difference of the constant-stress enthalpy between the two boxes.
  const double volumeRatio = scale.x * scale.y * scale.z;
  const double pressureWork = anisotropicPressureWork(system, saved.box, newBox);

  if (random.uniform() <
      MC_Moves::boundedExp((numberOfMolecules + 1.0) * std::log(volumeRatio) -
               (pressureWork + (newTotalEnergy.potentialEnergy() - oldTotalEnergy.potentialEnergy())) * system.beta))
  {
    system.mc_moves_statistics.addAccepted(move);
    system.maybeRebuildEnergyBiasGridsAfterFrameworkMove();
    return volumeEnergyDifference(newTotalEnergy, oldTotalEnergy);
  }

  restoreVolumeState(system, saved);
  return std::nullopt;
}
