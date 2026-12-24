module;

module mc_moves_gibbs_identity_change;

import std;

import mc_moves_acceptance;

import randomnumbers;
import running_energy;
import system;
import atom;
import molecule;
import component;
import double3;
import cbmc;
import forcefield;
import simulationbox;
import interactions_framework_molecule;
import interactions_intermolecular;
import mc_moves_electrostatics;
import mc_moves_move_types;
import mc_moves_cputime;

namespace
{

struct BoxIdentityChangeData
{
  CBMC::GrowResult growData;
  CBMC::RetraceResult retraceData;
  RunningEnergy correction;
  RunningEnergy tailEnergyDifference;
  MC_Moves::ElectrostaticTrial electrostatics;
  double logCorrectionFactorEwald{0.0};
  double logRosenbluthNew{0.0};
  double logRosenbluthOld{0.0};
  std::size_t oldComponent{};
  std::size_t newComponent{};
  std::size_t selectedMoleculeOld{};
  std::span<Atom> oldMoleculeAtoms;
};

bool performBoxIdentityChange(RandomNumber& random, System& system, Move::Types move, std::size_t oldComponent,
                              std::size_t newComponent, BoxIdentityChangeData& data)
{
  Component& oldComponentData = system.components[oldComponent];
  Component& newComponentData = system.components[newComponent];

  data.oldComponent = oldComponent;
  data.newComponent = newComponent;
  data.selectedMoleculeOld = system.randomIntegerMoleculeOfComponent(random, oldComponent);

  // A cross-linked molecule can not change identity while it is bonded to another molecule.
  if (system.crossLinks.moleculeIsLinked(oldComponent, data.selectedMoleculeOld)) return false;

  data.oldMoleculeAtoms = system.spanOfMolecule(oldComponent, data.selectedMoleculeOld);
  const Atom& oldStartingBead = data.oldMoleculeAtoms[oldComponentData.startingBead];

  const std::size_t oldGlobalMoleculeId = system.moleculeIndexOfComponent(oldComponent, data.selectedMoleculeOld);
  const std::size_t trialMoleculeId = system.numberOfMolecules();

  // The new molecule carries a fresh id while the old one is still in the background: exclude it.
  const CBMC::GrowContext growContext = system.makeGrowContext().withSkippedMolecule(oldGlobalMoleculeId);

  std::optional<CBMC::GrowResult> growData =
      MC_Moves::timed(system, oldComponentData, move, Move::Timing::NonEwald,
            [&]
            {
              return CBMC::growNewMolecule(
                  random, growContext, newComponentData, {.componentId = newComponent, .moleculeId = trialMoleculeId},
                  {.firstBead = CBMC::FirstBeadScheme::Pinned, .firstBeadPosition = oldStartingBead.position});
            });

  if (!growData) return false;

  data.growData = std::move(*growData);
  const std::span<const Atom> newMolecule(data.growData.atoms.begin(), data.growData.atoms.end());

  oldComponentData.mc_moves_statistics.addConstructed(move);

  data.retraceData = MC_Moves::timed(system, oldComponentData, move, Move::Timing::NonEwald,
                           [&]
                           {
                             return CBMC::retraceMolecule(random, growContext, oldComponentData, data.oldMoleculeAtoms,
                                                          {.firstBead = CBMC::FirstBeadScheme::Pinned});
                           });
  data.correction = data.electrostatics.replace(system, newMolecule, data.oldMoleculeAtoms,
                                                 MC_Moves::EwaldTiming{system, oldComponentData, move});

  // Tail correction from the scaled (scalingVDW) pseudo-atom composition of the box, so that coexisting
  // fractional molecules count with their coupling and their dU/dlambda is carried along.
  data.tailEnergyDifference =
      MC_Moves::timed(system, oldComponentData, move, Move::Timing::Tail,
            [&]
            {
              return Interactions::computeInterMolecularTailEnergyDifferenceAggregated(
                         system.forceField, system.simulationBox, system.effectiveNumberOfPseudoAtomsVDW,
                         system.fractionalPseudoAtomCountsPerGroup, newMolecule, data.oldMoleculeAtoms) +
                     Interactions::computeFrameworkMoleculeTailEnergyDifference(system.forceField, system.simulationBox,
                                                                                system.spanOfFrameworkAtoms(),
                                                                                newMolecule, data.oldMoleculeAtoms);
            });

  // kept in log space: the Boltzmann factor of the Fourier/self terms of charged molecules overflows or
  // underflows on its own
  // (with the ideal-gas weights a finite-cutoff charge method gives the two molecules in this box: over the two
  // boxes they cancel at one Coulomb cut-off, and not at two, see 'System::logIsolatedChargeWeightOfRigidComponent')
  data.logCorrectionFactorEwald =
      -system.beta * data.correction.potentialEnergy() +
      system.logIsolatedChargeWeightOfRigidComponent(oldComponent) -
      system.logIsolatedChargeWeightOfRigidComponent(newComponent);
  // Rosenbluth weights are carried as exact logarithms: the raw weights of long chains underflow to zero.
  data.logRosenbluthNew =
      data.growData.logRosenbluthWeight - system.beta * data.tailEnergyDifference.potentialEnergy();
  data.logRosenbluthOld = data.retraceData.logRosenbluthWeight;

  return true;
}

void acceptBoxIdentityChange(System& system, BoxIdentityChangeData& data)
{
  data.electrostatics.accept(system);

  std::vector<Atom> acceptedAtoms(data.growData.atoms.begin(), data.growData.atoms.end());
  for (Atom& atom : acceptedAtoms)
  {
    atom.componentId = static_cast<std::uint8_t>(data.newComponent);
  }

  Molecule acceptedMolecule = data.growData.molecule;
  acceptedMolecule.componentId = data.newComponent;

  system.deleteMolecule(data.oldComponent, data.selectedMoleculeOld, data.oldMoleculeAtoms);
  system.insertMolecule(data.newComponent, acceptedMolecule, acceptedAtoms);
  data.electrostatics.insertField(system, data.newComponent);
}

RunningEnergy boxEnergyDifference(const BoxIdentityChangeData& data)
{
  return (data.growData.energies - data.retraceData.energies) + data.correction +
         data.tailEnergyDifference;
}

}  // namespace

std::optional<std::pair<RunningEnergy, RunningEnergy>> MC_Moves::GibbsIdentityChangeMove_CBMC(
    RandomNumber& random, System& systemI, System& systemII, std::size_t componentA)
{
  // one system paired with itself is not a pair of boxes: both ends of the move would act on the same storage
  if (&systemI == &systemII) return std::nullopt;
  const Move::Types move = Move::Types::GibbsIdentityChangeCBMC;
  Component& startComponent = systemI.components[componentA];

  // the one-dimensional N chain of TMMC cannot hold this move (the input reader refuses the mix up front)
  if (systemI.tmmc.doTMMC || systemII.tmmc.doTMMC) return std::nullopt;

  if (startComponent.gibbsIdentityChanges.empty())
  {
    return std::nullopt;
  }

  const std::size_t componentB =
      startComponent.gibbsIdentityChanges[random.uniform_integer(0, startComponent.gibbsIdentityChanges.size() - 1)];

  if (componentB >= systemI.components.size() || componentB >= systemII.components.size())
  {
    return std::nullopt;
  }

  if (componentB == componentA)
  {
    return std::nullopt;
  }

  if (systemI.components[componentB].type != startComponent.type)
  {
    return std::nullopt;
  }

  System& boxI = random.uniform() < 0.5 ? systemI : systemII;
  System& boxII = (&boxI == &systemI) ? systemII : systemI;

  // An attempt on an empty component is an attempt: it is counted before it is turned down, as the swap moves
  // count theirs (the acceptance ratio was taken over the attempts that found a molecule only).
  boxI.components[componentA].mc_moves_statistics.addTrial(move);
  boxII.components[componentB].mc_moves_statistics.addTrial(move);

  if (boxI.numberOfIntegerMoleculesPerComponent[componentA] == 0)
  {
    return std::nullopt;
  }
  if (boxII.numberOfIntegerMoleculesPerComponent[componentB] == 0)
  {
    return std::nullopt;
  }


  const double numberOfMoleculesA_boxI =
      static_cast<double>(boxI.numberOfIntegerMoleculesPerComponent[componentA]);
  const double numberOfMoleculesB_boxII =
      static_cast<double>(boxII.numberOfIntegerMoleculesPerComponent[componentB]);
  const double numberOfMoleculesA_boxII =
      static_cast<double>(boxII.numberOfIntegerMoleculesPerComponent[componentA]);
  const double numberOfMoleculesB_boxI =
      static_cast<double>(boxI.numberOfIntegerMoleculesPerComponent[componentB]);

  BoxIdentityChangeData boxIData{};
  if (!performBoxIdentityChange(random, boxI, move, componentA, componentB, boxIData))
  {
    return std::nullopt;
  }

  BoxIdentityChangeData boxIIData{};
  if (!performBoxIdentityChange(random, boxII, move, componentB, componentA, boxIIData))
  {
    return std::nullopt;
  }

  const double acceptanceProbability =
      MC_Moves::boundedExp(boxIData.logCorrectionFactorEwald + boxIIData.logCorrectionFactorEwald +
               boxIData.logRosenbluthNew + boxIIData.logRosenbluthNew - boxIData.logRosenbluthOld -
               boxIIData.logRosenbluthOld +
               std::log(numberOfMoleculesA_boxI * numberOfMoleculesB_boxII /
                        ((numberOfMoleculesA_boxII + 1.0) * (numberOfMoleculesB_boxI + 1.0))));

  if (random.uniform() < acceptanceProbability)
  {
    boxI.components[componentA].mc_moves_statistics.addAccepted(move);
    boxII.components[componentB].mc_moves_statistics.addAccepted(move);

    acceptBoxIdentityChange(boxI, boxIData);
    acceptBoxIdentityChange(boxII, boxIIData);

    const RunningEnergy energySystemI =
        (&boxI == &systemI) ? boxEnergyDifference(boxIData) : boxEnergyDifference(boxIIData);
    const RunningEnergy energySystemII =
        (&boxI == &systemI) ? boxEnergyDifference(boxIIData) : boxEnergyDifference(boxIData);
    return std::make_pair(energySystemI, energySystemII);
  }

  return std::nullopt;
}
