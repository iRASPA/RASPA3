module;

module mc_moves_translation_rotation_smart_mc;

import std;

import mc_moves_acceptance;

import ewald_structure_factor;

import component;
import molecule;
import atom;
import atom_dynamics;
import double3;
import simd_quatd;
import randomnumbers;
import system;
import running_energy;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_ewald;
import interactions_external_field;
import interactions_polarization;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_rotation_smart_mc;

// Fills per-atom energy gradients on the selected molecule (framework + inter + Ewald). A single
// gradient evaluation provides both the net force (for the translational drift) and the torque (for
// the rotational drift). Polarization forces are omitted from the drift; the polarization energy
// change still enters Delta U. The bias only needs to be a deterministic function of the
// configuration for the Metropolis-Hastings correction to keep the move exact.
static void computeMoleculeGradients(
    System &system, std::span<const Atom> selectedAtoms,
    const EwaldStructureFactor &structureFactor, bool linked,
    std::vector<AtomDynamics> &dynamics)
{
  dynamics.assign(selectedAtoms.size(), AtomDynamics{});

  Interactions::computeFrameworkMoleculeGradient(system.forceField, system.simulationBox,
                                                 system.spanOfFrameworkAtoms(), selectedAtoms, dynamics,
                                                 system.interpolationGrids, system.framework);

  // A cross-linked molecule: the pair sum below counts the pairs its links exclude (bonded neighbours an
  // Angstrom apart), whose forces of r^-13 send the drift hundreds of Angstrom away. The drift is a bias only,
  // any function of the configuration keeps the move exact, so the inter-molecular part is left out of it for
  // such a molecule (linked or not is the same before and after the move).
  if (!linked)
  {
    Interactions::computeInterMolecularGradientMolecule(system.forceField, system.simulationBox,
                                                        system.spanOfMoleculeAtoms(), selectedAtoms, dynamics);
  }

  Interactions::computeEwaldFourierGradientSingleMolecule(system.eik_x, system.eik_y, system.eik_z, system.eik_xy,
                                                          structureFactor, system.forceField, system.simulationBox,
                                                          system.components, selectedAtoms, dynamics);
}

// Net force on the molecule: F = sum_i -grad_i.
static double3 computeMoleculeForce(std::span<const AtomDynamics> dynamics)
{
  double3 gradient{};
  for (const AtomDynamics &d : dynamics) gradient += d.gradient;
  return -gradient;
}

// Lab-frame torque about the rotation pivot: tau = sum_i (r_i - pivot) x F_i with F = -grad.
// Rigid molecules rotate about the COM; flexible molecules about the starting bead (as Component::rotate).
static double3 computeMoleculeTorque(const Component &component, const Molecule &molecule,
                                     std::span<const Atom> selectedAtoms, std::span<const AtomDynamics> dynamics)
{
  const double3 pivot =
      component.rigid ? molecule.centerOfMassPosition : selectedAtoms[component.startingBead].position;

  double3 torque{};
  for (std::size_t i = 0; i != selectedAtoms.size(); ++i)
  {
    torque += double3::cross(selectedAtoms[i].position - pivot, -dynamics[i].gradient);
  }
  return torque;
}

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
  std::vector<AtomDynamics> dynamicsOld;
  computeMoleculeGradients(system, molecule_atoms, system.storedEik, system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule), dynamicsOld);
  double3 forceOld = computeMoleculeForce(dynamicsOld);
  double3 torqueOld = computeMoleculeTorque(component, molecule, molecule_atoms, dynamicsOld);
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

  std::vector<double3> electricFieldMoleculeNew(molecule_atoms.size());
  std::vector<double3> electricFieldMoleculeOld(molecule_atoms.size());

  // Exact energy difference of the move, using the same incremental machinery as the regular moves.
  std::optional<RunningEnergy> externalFieldMolecule =
      timed(system, component, move, Move::Timing::ExternalFieldMolecule,
            [&]
            {
              return Interactions::computeExternalFieldEnergyDifference(
                  system.hasExternalField, system.forceField, system.simulationBox,
                  system.externalFieldInterpolationGrid, trialMolecule.second, molecule_atoms);
            });
  if (!externalFieldMolecule.has_value()) return std::nullopt;

  std::optional<RunningEnergy> frameworkMolecule =
      timed(system, component, move, Move::Timing::FrameworkMolecule,
            [&]() -> std::optional<RunningEnergy>
            {
              if (system.forceField.computePolarization)
              {
                return Interactions::computeFrameworkMoleculeEnergyDifference(
                    system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                    system.spanOfFrameworkAtoms(), electricFieldMoleculeNew, electricFieldMoleculeOld,
                    trialMolecule.second, molecule_atoms);
              }
              return Interactions::computeFrameworkMoleculeEnergyDifference(
                  system.forceField, system.simulationBox, system.interpolationGrids, system.framework,
                  system.frameworkCellList(), system.spanOfFrameworkAtoms(), trialMolecule.second, molecule_atoms);
            });
  if (!frameworkMolecule.has_value()) return std::nullopt;

  time_begin = std::chrono::steady_clock::now();
  std::vector<double3> electricFieldNeighborDelta;
  std::optional<RunningEnergy> interMolecule;
  if (system.forceField.computePolarization && !system.forceField.omitInterPolarization)
  {
    electricFieldNeighborDelta.assign(system.spanOfMoleculeAtoms().size(), double3(0.0, 0.0, 0.0));
    interMolecule = Interactions::computeInterMolecularPolarizationElectricFieldDifference(
        system.forceField, system.simulationBox, electricFieldNeighborDelta, electricFieldMoleculeNew,
        electricFieldMoleculeOld, system.spanOfMoleculeAtoms(), trialMolecule.second, molecule_atoms,
        !system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule));
  }
  else
  {
    interMolecule = Interactions::computeInterMolecularEnergyDifference(
        system.forceField, system.simulationBox, system.cellList(), system.spanOfMoleculeAtoms(), trialMolecule.second,
        molecule_atoms, !system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule));
  }
  time_end = std::chrono::steady_clock::now();
  component.mc_moves_cputime[move][Move::Timing::MoleculeMolecule] += (time_end - time_begin);
  system.mc_moves_cputime[move][Move::Timing::MoleculeMolecule] += (time_end - time_begin);
  if (!interMolecule.has_value()) return std::nullopt;
  // A linked molecule is tested apart: the pairs its links exclude stand at bond distance, every other pair at
  // the same hard wall as for an unlinked molecule.
  if (system.crossLinkedMoleculeOverlaps(selectedComponent, selectedMolecule, trialMolecule.second)) return std::nullopt;

  // Ewald energy difference. This also fills 'system.trialEik' with the updated total structure factor S_new
  // (S_new = S_old - S_molecule_old + S_molecule_new); most terms cancel, so only the moved molecule contributes.
  RunningEnergy ewaldFourierEnergy =
      timed(system, component, move, Move::Timing::Ewald,
            [&]() -> RunningEnergy
            {
              if (system.forceField.computePolarization)
              {
                return Interactions::energyDifferenceEwaldFourier(
                    system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.fixedFrameworkStoredEik,
                    system.storedEik, system.trialEik, system.forceField, system.simulationBox, system.components,
                    electricFieldMoleculeNew, electricFieldMoleculeOld, trialMolecule.second, molecule_atoms);
              }
              return Interactions::energyDifferenceEwaldFourier(
                  system.eik_x, system.eik_y, system.eik_z, system.eik_xy, system.storedEik, system.trialEik,
                  system.forceField, system.simulationBox, system.components, trialMolecule.second, molecule_atoms);
            });

  RunningEnergy polarizationDifference;
  if (system.forceField.computePolarization)
  {
    polarizationDifference = Interactions::computePolarizationEnergyDifference(
        system.forceField, electricFieldMoleculeNew, electricFieldMoleculeOld, trialMolecule.second, molecule_atoms);

    if (!system.forceField.omitInterPolarization)
    {
      polarizationDifference += Interactions::computePolarizationEnergyNeighborDifference(
          system.forceField, system.spanOfMoleculeElectricField(), electricFieldNeighborDelta,
          system.spanOfMoleculeAtoms());
    }
  }

  RunningEnergy energyDifference =
      externalFieldMolecule.value() + frameworkMolecule.value() + interMolecule.value() + ewaldFourierEnergy +
      polarizationDifference +
      system.crossLinkEnergyDifference(selectedComponent, selectedMolecule, trialMolecule.second, molecule_atoms);

  // Force and torque on the selected molecule in the trial configuration (uses the updated structure
  // factor S_new). The other molecules are unchanged, so the current 'spanOfMoleculeAtoms()' (still
  // holding the old positions of the moved molecule) is used; the self-interaction is excluded by molecule id.
  time_begin = std::chrono::steady_clock::now();
  std::vector<AtomDynamics> dynamicsNew;
  computeMoleculeGradients(system, trialMolecule.second, system.trialEik, system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule), dynamicsNew);
  double3 forceNew = computeMoleculeForce(dynamicsNew);
  double3 torqueNew = computeMoleculeTorque(component, trialMolecule.first, trialMolecule.second, dynamicsNew);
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

    Interactions::acceptEwaldMove(system.forceField, system.storedEik, system.trialEik);

    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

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
      std::copy(electricFieldMoleculeNew.begin(), electricFieldMoleculeNew.end(), electricFieldMolecule.begin());
    }

    return energyDifference;
  }

  return std::nullopt;
}
