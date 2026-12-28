module;

module mc_moves_gibbs_volume;

import std;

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
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_external_field;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_volume;

std::optional<std::pair<RunningEnergy, RunningEnergy>> MC_Moves::GibbsVolumeMove(
    RandomNumber& random, System& systemA, System& systemB, [[maybe_unused]] std::size_t selectedComponent)
{
  Move::Types move = Move::Types::GibbsVolume;

  // a system paired with itself is scaled before it is saved as the second system, and a rejection then restores
  // the trial box over the old one
  if (&systemA == &systemB)
  {
    throw std::logic_error("MC_Moves::GibbsVolumeMove: the volume exchange needs two different systems");
  }

  // Volume moves do not change either particle-number macrostate and leave the
  // TMMC collection matrices untouched.
  systemA.mc_moves_statistics.addTrial(move);
  systemB.mc_moves_statistics.addTrial(move);

  // determine New box-volumes leaving the total volume constant
  double oldVolumeA = systemA.simulationBox.volume;
  double maxVolumeChangeA = systemA.mc_moves_statistics.getMaxChange(move);
  double oldVolumeB = systemB.simulationBox.volume;
  double totalVolume = oldVolumeA + oldVolumeB;
  // (The exponent is the logarithm of the volume ratio, moved by at most the maximum change of 1.5. The split below
  // loses its digits beyond an exponent of 36 and overflows beyond 709, which is a box 10^15 times smaller than its
  // partner: no run comes near, and the trial boxes of such a split have no finite positive width and are refused
  // by 'volumeTrialBoxFitsCutOffs'. The split is therefore left in this form.)
  double expdv = std::exp(std::log(oldVolumeA / oldVolumeB) + maxVolumeChangeA * (2.0 * random.uniform() - 1.0));
  double newVolumeA = expdv * totalVolume / (1.0 + expdv);
  double newVolumeB = totalVolume - newVolumeA;

  // Scale systemA to the new volume: the trial box is applied to the live system and its exact total energy
  // computed (see 'applyTrialVolume'); every non-accepting exit restores the saved state.
  RunningEnergy oldTotalEnergyA = systemA.runningEnergies;
  const double numberOfMoleculesA = numberOfScaledMolecules(systemA);
  double scaleA = std::pow(newVolumeA / oldVolumeA, 1.0 / 3.0);
  SimulationBox newBoxA = systemA.simulationBox.scaled(scaleA);
  double scaleB = std::pow(newVolumeB / oldVolumeB, 1.0 / 3.0);
  SimulationBox newBoxB = systemB.simulationBox.scaled(scaleB);

  // a user-fixed cut-off must keep fitting the minimum-image convention of both trial boxes
  if (!volumeTrialBoxFitsCutOffs(systemA, newBoxA) || !volumeTrialBoxFitsCutOffs(systemB, newBoxB))
  {
    return std::nullopt;
  }

  const SavedVolumeState savedA = saveVolumeState(systemA);
  const RestoreOnException rollbackA{[&] { restoreVolumeState(systemA, savedA); }};
  const std::optional<RunningEnergy> trialEnergyA =
      timed(systemA, move, Move::Timing::NonEwald, [&] { return applyTrialVolume(systemA, newBoxA); });

  if (!trialEnergyA.has_value())
  {
    restoreVolumeState(systemA, savedA);
    return std::nullopt;
  }
  RunningEnergy newTotalEnergyA = trialEnergyA.value();

  systemA.mc_moves_statistics.addConstructed(move);

  // Scale systemB to the new volume
  RunningEnergy oldTotalEnergyB = systemB.runningEnergies;
  const double numberOfMoleculesB = numberOfScaledMolecules(systemB);

  const SavedVolumeState savedB = saveVolumeState(systemB);
  const RestoreOnException rollbackB{[&] { restoreVolumeState(systemB, savedB); }};
  const std::optional<RunningEnergy> trialEnergyB =
      timed(systemB, move, Move::Timing::NonEwald, [&] { return applyTrialVolume(systemB, newBoxB); });

  if (!trialEnergyB.has_value())
  {
    restoreVolumeState(systemA, savedA);
    restoreVolumeState(systemB, savedB);
    return std::nullopt;
  }
  RunningEnergy newTotalEnergyB = trialEnergyB.value();

  systemB.mc_moves_statistics.addConstructed(move);

  // each box's energy change weighted by its own beta (the input reader pairs only boxes at one temperature)
  const double deltaUA = newTotalEnergyA.potentialEnergy() - oldTotalEnergyA.potentialEnergy();
  const double deltaUB = newTotalEnergyB.potentialEnergy() - oldTotalEnergyB.potentialEnergy();

  // apply acceptance/rejection rule
  if (random.uniform() < MC_Moves::boundedExp(-systemA.beta * deltaUA - systemB.beta * deltaUB +
                                  ((numberOfMoleculesA + 1.0) * std::log(newVolumeA / oldVolumeA)) +
                                  ((numberOfMoleculesB + 1.0) * std::log(newVolumeB / oldVolumeB))))
  {
    // Accept the move: both systems already hold their new boxes, positions, structure factors and electric fields.
    systemA.mc_moves_statistics.addAccepted(move);
    systemB.mc_moves_statistics.addAccepted(move);

    return std::make_pair(volumeEnergyDifference(newTotalEnergyA, oldTotalEnergyA),
                          volumeEnergyDifference(newTotalEnergyB, oldTotalEnergyB));
  }

  restoreVolumeState(systemA, savedA);
  restoreVolumeState(systemB, savedB);

  return std::nullopt;
}
