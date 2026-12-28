module;

module mc_moves_translation_smart_mc;

import std;

import mc_moves_acceptance;

import mc_moves_electrostatics;

import component;
import molecule;
import atom;
import double3;
import randomnumbers;
import system;
import running_energy;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::translationSmartMCMove(RandomNumber &random, System &system,
                                                               std::size_t selectedComponent,
                                                               std::size_t selectedMolecule)
{
  std::span<Atom> molecule_atoms = system.spanOfMolecule(selectedComponent, selectedMolecule);
  Molecule &molecule = system.moleculeData[system.moleculeIndexOfComponent(selectedComponent, selectedMolecule)];

  Move::Types move = Move::Types::TranslationSmartMC;
  Component &component = system.components[selectedComponent];
  const bool linked = system.crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule);

  component.mc_moves_statistics.addTrial(move);

  // 'sigma' is the standard deviation of the Gaussian part of the trial displacement; the drift coefficient
  // follows the smart-MC relation b = beta * sigma^2 / 2.
  double sigma = component.mc_moves_statistics.getMaxChange(move);
  double b = 0.5 * system.beta * sigma * sigma;

  // Force on the selected molecule in the current configuration (uses the maintained structure factor S_old).
  double3 forceOld = timed(system, component, move, Move::Timing::Integration,
                           [&] { return smartMoleculeDrift(system, molecule_atoms, linked).force; });

  // Biased trial displacement of the center of mass: Delta r = b * F_old + sigma * xi.
  double3 xi(random.Gaussian(), random.Gaussian(), random.Gaussian());
  double3 displacement = b * forceOld + sigma * xi;

  std::pair<Molecule, std::vector<Atom>> trialMolecule =
      component.translate(molecule, molecule_atoms, displacement);

  // Reject when the trial position lies inside a blocked pocket. The configuration was not modified.
  if (system.insideBlockedPockets(component, trialMolecule.second))
  {
    return std::nullopt;
  }

  PairFieldTrial fields(system, trialMolecule.second, molecule_atoms);
  const auto change = fields.fullDisplacement(move, selectedComponent, selectedMolecule);
  if (!change) return std::nullopt;
  const RunningEnergy energyDifference = *change;

  // Force on the selected molecule in the trial configuration (uses the updated structure factor S_new). The
  // other molecules are unchanged, so the current 'spanOfMoleculeAtoms()' (still holding the old positions of
  // the moved molecule) is used; the self-interaction is excluded by molecule id.
  double3 forceNew = timed(system, component, move, Move::Timing::Integration,
                           [&] { return smartMoleculeDrift(system, trialMolecule.second, linked, nullptr, &fields).force; });

  component.mc_moves_statistics.addConstructed(move);

  // Metropolis-Hastings acceptance with the asymmetric-proposal (Hastings) correction. The forward proposal
  // (o -> n) draws Delta r ~ N(b * F_old, sigma^2); the reverse proposal (n -> o) draws -Delta r ~ N(b * F_new,
  // sigma^2). log[q(n->o)/q(o->n)] = (|Delta r - b F_old|^2 - |Delta r + b F_new|^2) / (2 sigma^2).
  double3 forwardDeviation = displacement - b * forceOld;
  double3 reverseDeviation = displacement + b * forceNew;
  double logBias = (forwardDeviation.length_squared() - reverseDeviation.length_squared()) / (2.0 * sigma * sigma);

  if (random.uniform() < MC_Moves::boundedExp(-system.beta * energyDifference.potentialEnergy() + logBias))
  {
    component.mc_moves_statistics.addAccepted(move);

    fields.accept();

    std::copy(trialMolecule.second.cbegin(), trialMolecule.second.cend(), molecule_atoms.begin());
    system.cellListAtomsMoved(molecule_atoms);
    molecule = trialMolecule.first;

    return energyDifference;
  }

  return std::nullopt;
}
