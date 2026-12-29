module;

module mc_moves_identity_change;

import std;

import mc_moves_acceptance;
import finite_value;

import component;
import atom;
import molecule;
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
import interactions_external_field;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_cputime;

std::optional<RunningEnergy> MC_Moves::identityChangeMove(RandomNumber &random, System &system,
                                                          std::size_t selectedComponent)
{
  Move::Types move = Move::Types::IdentityChangeCBMC;
  Component &startComponent = system.components[selectedComponent];

  // the one-dimensional N chain of TMMC cannot hold this move (the input reader refuses the mix up front)
  if (system.tmmc.doTMMC) return std::nullopt;

  if (startComponent.identityChanges.empty())
  {
    return std::nullopt;
  }

  std::size_t oldComponent = selectedComponent;
  std::size_t newComponent =
      startComponent.identityChanges[random.uniform_integer(0, startComponent.identityChanges.size() - 1)];

  if (newComponent >= system.components.size())
  {
    return std::nullopt;
  }

  if (newComponent == selectedComponent)
  {
    return std::nullopt;
  }

  if (system.components[newComponent].type != system.components[oldComponent].type)
  {
    return std::nullopt;
  }

  // Guarantee detailed balance by randomly swapping old and new components.
  if (random.uniform() < 0.5)
  {
    std::swap(oldComponent, newComponent);
  }

  Component &oldComponentData = system.components[oldComponent];
  Component &newComponentData = system.components[newComponent];

  // An attempt on an empty component is an attempt: it is counted before it is turned down, as the swap moves
  // count theirs (the acceptance ratio was taken over the attempts that found a molecule only).
  // The statistics and timings are those of the component the move was drawn for, as the dispatcher's overall
  // count and total time are: after the coin flip the molecule that changes may belong to the partner.
  startComponent.mc_moves_statistics.addTrial(move);

  if (system.numberOfIntegerMoleculesPerComponent[oldComponent] == 0)
  {
    return std::nullopt;
  }


  const std::size_t selectedMoleculeOld = system.randomIntegerMoleculeOfComponent(random, oldComponent);

  // A cross-linked molecule can not change identity while it is bonded to another molecule.
  if (system.crossLinks.moleculeIsLinked(oldComponent, selectedMoleculeOld)) return std::nullopt;

  std::span<Atom> oldMoleculeAtoms = system.spanOfMolecule(oldComponent, selectedMoleculeOld);
  const Atom &oldStartingBead = oldMoleculeAtoms[oldComponentData.startingBead];

  const std::size_t oldGlobalMoleculeId =
      system.moleculeIndexOfComponent(oldComponent, selectedMoleculeOld);
  const std::size_t trialMoleculeId = system.numberOfMolecules();

  // The new molecule carries a fresh id while the old one is still in the background: exclude it.
  const CBMC::GrowContext growContext = system.makeGrowContext().withSkippedMolecule(oldGlobalMoleculeId);

  std::optional<CBMC::GrowResult> growData =
      timed(system, startComponent, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(
                  random, growContext, newComponentData, {.componentId = newComponent, .moleculeId = trialMoleculeId},
                  {.firstBead = CBMC::FirstBeadScheme::Pinned, .firstBeadPosition = oldStartingBead.position});
            });

  if (!growData)
  {
    return std::nullopt;
  }

  std::span<const Atom> newMolecule = std::span(growData->atoms.begin(), growData->atoms.end());

  startComponent.mc_moves_statistics.addConstructed(move);

  CBMC::RetraceResult retraceData =
      timed(system, startComponent, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::retraceMolecule(random, growContext, oldComponentData, oldMoleculeAtoms,
                                           {.firstBead = CBMC::FirstBeadScheme::Pinned});
            });

  ElectrostaticTrial electrostatics;
  const auto correction = electrostatics.replace(system, newMolecule, oldMoleculeAtoms,
                                                  EwaldTiming{system, startComponent, move});

  // Tail correction from the scaled (scalingVDW) pseudo-atom composition of the box, so that coexisting
  // fractional molecules count with their coupling and their dU/dlambda is carried along.
  RunningEnergy tailEnergyDifference =
      timed(system, startComponent, move, Move::Timing::Tail,
            [&]
            {
              return Interactions::computeInterMolecularTailEnergyDifferenceAggregated(
                         system.forceField, system.simulationBox, system.effectiveNumberOfPseudoAtomsVDW,
                         system.fractionalPseudoAtomCountsPerGroup, newMolecule, oldMoleculeAtoms) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(system.forceField, system.simulationBox,
                                                                                system.spanOfFrameworkAtoms(),
                                                                                newMolecule, oldMoleculeAtoms);
            });

  // Ewald and polarization energy differences in log space (the Boltzmann factor of the Fourier/self terms of
  // charged molecules overflows or underflows on its own)
  const double logCorrectionFactorEwald =
      -system.beta * correction.potentialEnergy();

  const double logIdealGasRosenbluthWeightNew = newComponentData.logIdealGasRosenbluthWeight();
  const double logIdealGasRosenbluthWeightOld = oldComponentData.logIdealGasRosenbluthWeight();
  // The ratio of the two fugacities: the pressure they share cancels and is left out. With it, a fixed-N
  // semi-grand run without an external pressure (pressure zero) formed 0/0.
  // The ratio is the sum of the logarithms of its factors. As the product of a mole fraction and a fugacity
  // coefficient it was nought for a trace component with a small coefficient (1e-30 times 1e-295), whose every
  // factor is an ordinary number, and such a component was taken for one that is absent from the reservoir.
  const double molFractionNew = newComponentData.molFraction;
  const double molFractionOld = oldComponentData.molFraction;
  const double fugacityCoefficientNew = newComponentData.fugacityCoefficient.value_or(1.0);
  const double fugacityCoefficientOld = oldComponentData.fugacityCoefficient.value_or(1.0);
  // a component absent from the reservoir: nothing is changed into it, and nothing of it is there to change back
  if (!(molFractionNew > 0.0) || !(fugacityCoefficientNew > 0.0) || !(molFractionOld > 0.0) ||
      !(fugacityCoefficientOld > 0.0) || !isFiniteValue(molFractionNew) || !isFiniteValue(fugacityCoefficientNew) ||
      !isFiniteValue(molFractionOld) || !isFiniteValue(fugacityCoefficientOld))
    return std::nullopt;
  const double logFugacityRatio = std::log(molFractionNew) + std::log(fugacityCoefficientNew) -
                                  std::log(molFractionOld) - std::log(fugacityCoefficientOld);
  const double numberOfMoleculesOld =
      static_cast<double>(system.numberOfIntegerMoleculesPerComponent[oldComponent]);
  const double numberOfMoleculesNew =
      static_cast<double>(system.numberOfIntegerMoleculesPerComponent[newComponent]);

  // The two Rosenbluth weights enter through their exact logarithms: the raw weights of long chains
  // underflow to zero, which would turn this cross-component ratio into 0/0 (NaN) or x/0 (inf).
  const double acceptanceProbability = MC_Moves::boundedExp(
      logCorrectionFactorEwald - system.beta * tailEnergyDifference.potentialEnergy() +
      growData->logRosenbluthWeight - logIdealGasRosenbluthWeightNew - retraceData.logRosenbluthWeight +
      logIdealGasRosenbluthWeightOld +
      logFugacityRatio + std::log(numberOfMoleculesOld) - std::log(numberOfMoleculesNew + 1.0));

  if (random.uniform() < acceptanceProbability)
  {
    startComponent.mc_moves_statistics.addAccepted(move);

    const RunningEnergy energyDifference = (growData->energies - retraceData.energies) + correction +
                                           tailEnergyDifference;

    electrostatics.accept(system);

    std::vector<Atom> acceptedAtoms(growData->atoms.begin(), growData->atoms.end());
    for (Atom &atom : acceptedAtoms)
    {
      atom.componentId = static_cast<std::uint8_t>(newComponent);
    }

    Molecule acceptedMolecule = growData->molecule;
    acceptedMolecule.componentId = newComponent;

    system.deleteMolecule(oldComponent, selectedMoleculeOld, oldMoleculeAtoms);
    system.insertMolecule(newComponent, acceptedMolecule, acceptedAtoms);
    electrostatics.insertField(system, newComponent);

    return energyDifference;
  }

  return std::nullopt;
}
