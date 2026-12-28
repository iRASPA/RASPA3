module;

module mc_moves_translation_rotation_smart_mc;

import std;

import mc_moves_acceptance;

import mc_moves_electrostatics;

import component;
import molecule;
import atom;
import double3;
import simd_quatd;
import randomnumbers;
import system;
import running_energy;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_rotation_smart_mc;

static simd_quatd quaternionFromAngularDisplacement(double3 deltaPhi)
{
  const double angle = deltaPhi.length();
  if (angle < 1.0e-14)
  {
    return simd_quatd(0.0, 0.0, 0.0, 1.0);
  }
  return simd_quatd::fromAxisAngle(angle, deltaPhi * (1.0 / angle));
}

std::optional<RunningEnergy> MC_Moves::translationRotationSmartMCMove(RandomNumber &random, System &system,
                                                                      std::size_t selectedComponent,
                                                                      std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule &molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  std::chrono::steady_clock::time_point time_begin, time_end;
  Move::Types move = Move::Types::TranslationRotationSmartMC;
  Component &component = system.components[selectedComponent];
  const bool linked = system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule);

  // Restriction: monoatomic species have no rotational degrees of freedom; use translation smart MC instead. This
  // does not change during a simulation, so the attempts are not counted as trials.
  if (molecule.numberOfAtoms < 2)
  {
    return std::nullopt;
  }

  component.mc_moves_statistics.addTrial(move, 0);
  component.mc_moves_statistics.addTrial(move, 1);

  // Two independent step sizes: 'sigmaTranslation' (Angstrom) for the Gaussian part of the trial
  // displacement, 'sigmaRotation' (radians) for the Gaussian part of the trial rotation vector.
  // Each drift coefficient follows the smart-MC relation b = beta * sigma^2 / 2.
  double sigmaTranslation = component.mc_moves_statistics.getMaxChange(move, 0);
  double sigmaRotation = component.mc_moves_statistics.getMaxChange(move, 1);
  double bTranslation = 0.5 * system.beta * sigmaTranslation * sigmaTranslation;
  double bRotation = 0.5 * system.beta * sigmaRotation * sigmaRotation;

  // Force and torque on the selected molecule in the current configuration, from a single
  // gradient evaluation (uses the maintained structure factor S_old).
  time_begin = std::chrono::steady_clock::now();
  const auto [forceOld, torqueOld] = smartMoleculeDrift(system, molecule_atoms, linked, &molecule);
  time_end = std::chrono::steady_clock::now();
  component.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);
  system.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);

  // Biased trial displacement and rotation vector: Delta r = b_t * F_old + sigma_t * xi_t and
  // Delta phi = b_r * tau_old + sigma_r * xi_r, with independent Gaussian noise vectors.
  double3 xiTranslation(random.Gaussian(), random.Gaussian(), random.Gaussian());
  double3 displacement = bTranslation * forceOld + sigmaTranslation * xiTranslation;

  double3 xiRotation(random.Gaussian(), random.Gaussian(), random.Gaussian());
  double3 angularDisplacement = bRotation * torqueOld + sigmaRotation * xiRotation;
  simd_quatd rotationQuaternion = quaternionFromAngularDisplacement(angularDisplacement);

  // Translate first, then rotate about the moved pivot. The pivot is a material point of the
  // molecule, so the two operations commute and the reverse proposal (-Delta r, -Delta phi)
  // maps the trial state exactly back onto the old state.
  std::pair<Molecule, std::vector<Atom>> translatedMolecule =
      component.translate(molecule, molecule_atoms, displacement);
  std::pair<Molecule, std::vector<Atom>> trialMolecule =
      component.rotate(translatedMolecule.first, translatedMolecule.second, rotationQuaternion);

  // Reject when the trial position lies inside a blocked pocket. The configuration was not modified.
  if (system.insideBlockedPockets(component, trialMolecule.second))
  {
    return std::nullopt;
  }

  PairFieldTrial fields(system, trialMolecule.second, molecule_atoms);
  const auto change = fields.fullDisplacement(move, selectedComponent, selectedMolecule);
  if (!change) return std::nullopt;
  const RunningEnergy energyDifference = *change;

  // Force and torque on the selected molecule in the trial configuration (uses the updated structure
  // factor S_new). The other molecules are unchanged, so the current 'spanOfMoleculeAtoms()' (still
  // holding the old positions of the moved molecule) is used; the self-interaction is excluded by molecule id.
  time_begin = std::chrono::steady_clock::now();
  const auto [forceNew, torqueNew] = smartMoleculeDrift(system, trialMolecule.second, linked, &trialMolecule.first, &fields);
  time_end = std::chrono::steady_clock::now();
  component.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);
  system.mc_moves_cputime[move][Move::Timing::Integration] += (time_end - time_begin);

  component.mc_moves_statistics.addConstructed(move, 0);
  component.mc_moves_statistics.addConstructed(move, 1);

  // Metropolis-Hastings acceptance with the asymmetric-proposal (Hastings) correction. The translational
  // and rotational noises are independent, so the forward/reverse proposal ratio factorizes and the
  // log-bias is the sum of the two per-channel terms:
  // log[q(n->o)/q(o->n)] = (|Delta r - b_t F_old|^2 - |Delta r + b_t F_new|^2) / (2 sigma_t^2)
  //                      + (|Delta phi - b_r tau_old|^2 - |Delta phi + b_r tau_new|^2) / (2 sigma_r^2).
  double3 forwardDeviationTranslation = displacement - bTranslation * forceOld;
  double3 reverseDeviationTranslation = displacement + bTranslation * forceNew;
  double logBiasTranslation =
      (forwardDeviationTranslation.length_squared() - reverseDeviationTranslation.length_squared()) /
      (2.0 * sigmaTranslation * sigmaTranslation);

  // the rotation: the asymmetric proposal on SO(3), its aliased rotation vectors included
  const double logBiasRotation =
      logRotationProposalRatio(angularDisplacement, bRotation * torqueOld, bRotation * torqueNew, sigmaRotation);

  double logBias = logBiasTranslation + logBiasRotation;

  if (random.uniform() < MC_Moves::boundedExp(-system.beta * energyDifference.potentialEnergy() + logBias))
  {
    component.mc_moves_statistics.addAccepted(move, 0);
    component.mc_moves_statistics.addAccepted(move, 1);

    fields.accept();

    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

    return energyDifference;
  }

  return std::nullopt;
}
