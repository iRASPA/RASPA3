module;

module mc_moves_parallel_tempering_swap;

import std;

import finite_value;

import ewald_structure_factor;

import component;
import atom;
import framework;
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
import property_loading;
import averages;
import forcefield;
import vdwparameters;
import interactions_framework_molecule;
import interactions_intermolecular;
import interactions_internal;
import molecule;
import interactions_ewald;
import interactions_bond_dipole;
import interactions_polarization;
import interactions_cross_link;
import interactions_external_field;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_volume;
import integrators_compute;
import integrators_update;
import thermobarostat;
import elastic_constants;
import units;
import ideal_gas_reference;

namespace
{

bool sameAtomDefinition(const Atom& atomA, const Atom& atomB)
{
  return atomA.position == atomB.position && atomA.charge == atomB.charge && atomA.type == atomB.type;
}

bool sameHamiltonian(const ForceField& forceFieldA, const ForceField& forceFieldB)
{
  // Automatic Ewald wave-vector bounds are box-derived caches, not Hamiltonian parameters.
  // ForceField::temperature is likewise the state point used to derive the pair coefficients;
  // temperature-dependent Hamiltonians still compare unequal through those derived coefficients.
  ForceField normalizedB = forceFieldB;
  if (forceFieldA.automaticEwald && forceFieldB.automaticEwald)
  {
    normalizedB.EwaldAlpha = forceFieldA.EwaldAlpha;
    normalizedB.numberOfWaveVectors = forceFieldA.numberOfWaveVectors;
    normalizedB.reciprocalIntegerCutOffSquared = forceFieldA.reciprocalIntegerCutOffSquared;
    normalizedB.reciprocalCutOffSquared = forceFieldA.reciprocalCutOffSquared;
  }
  // An automatic Coulomb cut-off (half the box, the default) is a box-derived cache as well: replicas at different
  // volumes (NPT replica exchange) would otherwise never compare equal and every swap would be refused.
  if (forceFieldA.cutOffCoulombAutomatic && forceFieldB.cutOffCoulombAutomatic)
  {
    normalizedB.cutOffCoulomb = forceFieldA.cutOffCoulomb;
  }
  // The same for the automatic Van der Waals cut-offs, whose shifts, tail corrections and switching constants follow
  // them: after the first volume move every swap of an NPT run with 'CutOffVDW': 'Auto' was refused otherwise.
  bool vdwCutOffNormalized = false;
  if (forceFieldA.cutOffMoleculeVDWAutomatic && forceFieldB.cutOffMoleculeVDWAutomatic)
  {
    vdwCutOffNormalized = vdwCutOffNormalized || normalizedB.cutOffMoleculeVDW != forceFieldA.cutOffMoleculeVDW;
    normalizedB.cutOffMoleculeVDW = forceFieldA.cutOffMoleculeVDW;
  }
  if (forceFieldA.cutOffFrameworkVDWAutomatic && forceFieldB.cutOffFrameworkVDWAutomatic)
  {
    vdwCutOffNormalized = vdwCutOffNormalized || normalizedB.cutOffFrameworkVDW != forceFieldA.cutOffFrameworkVDW;
    normalizedB.cutOffFrameworkVDW = forceFieldA.cutOffFrameworkVDW;
  }
  // The parameters at the cut-off of A are derived at the temperature of B, and the temperature is taken out of the
  // comparison only afterwards: derived at the temperature of A, the Feynman-Hibbs coefficients of B became those
  // of A whenever the automatic cut-offs differed, and the swap of two different Hamiltonians was accepted with the
  // rule for one.
  if (vdwCutOffNormalized) normalizedB.preComputeCutOffDependentParameters();
  normalizedB.temperature = forceFieldA.temperature;
  return forceFieldA == normalizedB;
}

bool anyNonzero(const std::vector<std::size_t>& counts)
{
  return std::ranges::any_of(counts, [](std::size_t count) { return count != 0; });
}

// Pair-swap, group-swap, Gibbs and reaction fractional slots need extra discrete state
// and standard-state factors that this move does not evaluate. GC and pair-GC
// (SwapCFCMC / SwapCBCFCMC) slots are supported when both replicas match.
bool hasUnsupportedFractionalSlots(const System& system)
{
  return anyNonzero(system.numberOfPairSwapFractionalMoleculesPerComponent_CFCMC) ||
         anyNonzero(system.numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC) ||
         anyNonzero(system.numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC) ||
         anyNonzero(system.numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC) ||
         anyNonzero(system.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC) ||
         anyNonzero(system.numberOfGibbsFractionalMoleculesPerComponent_CFCMC) ||
         anyNonzero(system.numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC) ||
         anyNonzero(system.numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC);
}

bool matchingGCFractionalLayout(const System& systemA, const System& systemB)
{
  return systemA.numberOfFractionalMoleculesPerComponent == systemB.numberOfFractionalMoleculesPerComponent &&
         systemA.numberOfGCFractionalMoleculesPerComponent_CFCMC ==
             systemB.numberOfGCFractionalMoleculesPerComponent_CFCMC &&
         systemA.numberOfPairGCFractionalMoleculesPerComponent_CFCMC ==
             systemB.numberOfPairGCFractionalMoleculesPerComponent_CFCMC;
}

bool matchingLambdaGrids(const System& systemA, const System& systemB)
{
  // The bin travels with the fractional atoms, including their physical scaling.
  if (systemA.tmmc.lambdaGrid != systemB.tmmc.lambdaGrid) return false;
  for (std::size_t componentId = 0; componentId < systemA.components.size(); ++componentId)
  {
    const Component& componentA = systemA.components[componentId];
    const Component& componentB = systemB.components[componentId];
    if (!componentA.hasFractionalMolecule && !componentB.hasFractionalMolecule) continue;
    if (componentA.hasFractionalMolecule != componentB.hasFractionalMolecule) return false;
    // A pinned lambda (fixed-lambda thermodynamic integration) is a Hamiltonian parameter of the replica,
    // not configuration state: the fractional atoms carry their scaling factors with the configuration,
    // so an exchange between replicas pinned at different lambdas would leave replica A holding atoms
    // scaled at lambda_B. Replicas at different pinned lambdas exchange through 'LambdaExchange'.
    if (componentA.fixedLambdaBin != componentB.fixedLambdaBin) return false;
    if (componentA.fixedLambdaBin.has_value() && componentA.fixedLambdaCoordinate != componentB.fixedLambdaCoordinate)
    {
      return false;
    }
    if (componentA.lambdaGC.numberOfSamplePoints != componentB.lambdaGC.numberOfSamplePoints) return false;
    if (componentA.lambdaGC.biasFactor.size() != componentB.lambdaGC.biasFactor.size()) return false;
    if (componentA.lambdaGC.currentBin >= componentA.lambdaGC.biasFactor.size()) return false;
    if (componentB.lambdaGC.currentBin >= componentB.lambdaGC.biasFactor.size()) return false;
  }
  return true;
}

// Solute tempering: the replicas share the Hamiltonian except for the scaled pair parameters and
// charges and bond moments of the tempered component, which the exchange accounts for explicitly.
// A replica that was never scaled (lambda = 1, no component recorded) is compatible with a scaled one.
std::optional<std::size_t> temperedComponent(const System& systemA, const System& systemB)
{
  return systemA.soluteTemperingComponent.has_value() ? systemA.soluteTemperingComponent
                                                      : systemB.soluteTemperingComponent;
}

bool sameSoluteTempering(const System& systemA, const System& systemB)
{
  if (systemA.soluteTemperingComponent.has_value() && systemB.soluteTemperingComponent.has_value())
  {
    return systemA.soluteTemperingComponent == systemB.soluteTemperingComponent;
  }
  return true;
}

bool sameHamiltonianUpToSoluteTempering(const System& systemA, const System& systemB)
{
  const std::optional<std::size_t> componentId = temperedComponent(systemA, systemB);
  if (!componentId.has_value())
  {
    return sameHamiltonian(systemA.forceField, systemB.forceField);
  }
  // compare everything but the pair tables ('data' and the 1-4 table 'data14') and the charges of the
  // solute's pseudo-atom types: these are exactly the fields ForceField::scaleSoluteInteractions scales
  ForceField normalizedB = systemB.forceField;
  if (normalizedB.data.size() != systemA.forceField.data.size() ||
      normalizedB.data14.size() != systemA.forceField.data14.size() ||
      normalizedB.pseudoAtoms.size() != systemA.forceField.pseudoAtoms.size())
  {
    return false;
  }
  const std::vector<bool> soluteTypes = systemA.pseudoAtomTypesOfComponent(componentId.value());
  const std::size_t n = systemA.forceField.numberOfPseudoAtoms;
  for (std::size_t i = 0; i < n; ++i)
  {
    for (std::size_t j = 0; j < n; ++j)
    {
      if (soluteTypes[i] || soluteTypes[j])
      {
        normalizedB.data[i * n + j] = systemA.forceField.data[i * n + j];
        if (!normalizedB.data14.empty()) normalizedB.data14[i * n + j] = systemA.forceField.data14[i * n + j];
      }
    }
    if (soluteTypes[i]) normalizedB.pseudoAtoms[i].charge = systemA.forceField.pseudoAtoms[i].charge;
  }
  return sameHamiltonian(systemA.forceField, normalizedB);
}

bool sameAtomDefinitionUpToCharge(const Atom& atomA, const Atom& atomB)
{
  return atomA.position == atomB.position && atomA.type == atomB.type;
}

// An external field is part of the Hamiltonian the replicas share: its energy is in the running energies that
// travel with the configuration and in the potential energy of the acceptance rule. It is the same field in both
// replicas when its parameters are (they are in the force field, which is compared), when both tabulate it or
// neither does, and when the box it is laid out in is the same (the field and its grid are defined in the box,
// and without a framework the box travels with the configuration). Any external field used to refuse the swap:
// the replica drivers that build and share the field between their replicas then ran without a single
// accepted exchange, and without a word.
bool sameExternalField(const System& systemA, const System& systemB)
{
  if (systemA.hasExternalField != systemB.hasExternalField) return false;
  if (!systemA.hasExternalField) return true;
  if (systemA.externalFieldInterpolationGrid.has_value() != systemB.externalFieldInterpolationGrid.has_value())
  {
    return false;
  }
  if (!(systemA.simulationBox != systemB.simulationBox)) return true;

  // Two boxes. For replicas whose box is fixed that is the field laid out in another box, another Hamiltonian.
  // Replicas that sample their volume are another matter: the box is then a coordinate of the state like the
  // positions, the field that is evaluated (not tabulated) is a function of both, and the box travels with the
  // configuration where there is no framework, so the energy of each configuration is the same before the
  // exchange and after. Their boxes differ from the first accepted volume change on, and held to one box the
  // replicas of an isobaric ladder in such a field stopped exchanging there, and went on without a word.
  auto samplesItsVolume = [](const System& system)
  {
    return system.mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
           system.mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0;
  };
  return !systemA.externalFieldInterpolationGrid.has_value() && !systemA.framework.has_value() &&
         !systemB.framework.has_value() && samplesItsVolume(systemA) && samplesItsVolume(systemB);
}

// Without a framework the box travels with the configuration, which is an exchange of states only where the box
// is a coordinate of the state: replicas that sample their volume. Two fixed boxes of different volume (NVT or
// muVT fluids) are two ensembles of different V: the exchange handed each replica a volume it does not sample,
// with a p dV work term taken from the reservoir pressure of the fugacities.
bool sameBoxUnlessSampled(const System& systemA, const System& systemB)
{
  if (systemA.framework.has_value() || systemB.framework.has_value()) return true;
  if (!(systemA.simulationBox != systemB.simulationBox)) return true;
  auto samplesItsVolume = [](const System& system)
  {
    return system.mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
           system.mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0 ||
           system.mc_moves_probabilities.getProbability(Move::Types::GibbsVolume) > 0.0 ||
           system.thermobarostat.has_value();
  };
  return samplesItsVolume(systemA) && samplesItsVolume(systemB);
}

bool compatibleMobileTopology(const System& systemA, const System& systemB)
{
  if (!sameSoluteTempering(systemA, systemB)) return false;
  if (!sameBoxUnlessSampled(systemA, systemB)) return false;
  if (!sameHamiltonianUpToSoluteTempering(systemA, systemB) || !sameExternalField(systemA, systemB) ||
      systemA.components.size() != systemB.components.size() ||
      systemA.numberOfFrameworkAtoms != systemB.numberOfFrameworkAtoms ||
      !systemA.reactions.list.empty() || !systemB.reactions.list.empty() ||
      hasUnsupportedFractionalSlots(systemA) || hasUnsupportedFractionalSlots(systemB) ||
      !matchingGCFractionalLayout(systemA, systemB) || !matchingLambdaGrids(systemA, systemB) ||
      systemA.crossLinks.bondTypes.size() != systemB.crossLinks.bondTypes.size())
  {
    return false;
  }

  if (systemA.framework.has_value() != systemB.framework.has_value())
  {
    return false;
  }
  if (systemA.framework.has_value())
  {
    const Framework& frameworkA = systemA.framework.value();
    const Framework& frameworkB = systemB.framework.value();
    if (!frameworkA.hasSameMotionLayout(frameworkB) || frameworkA.name != frameworkB.name ||
        frameworkA.simulationBox != frameworkB.simulationBox ||
        frameworkA.bondDipoleDefinitions != frameworkB.bondDipoleDefinitions ||
        frameworkA.numberOfUnitCells != frameworkB.numberOfUnitCells ||
        frameworkA.atoms.size() != frameworkB.atoms.size() || systemA.simulationBox != systemB.simulationBox)
    {
      return false;
    }
    for (std::size_t i = 0; i < frameworkA.atoms.size(); ++i)
    {
      if (!sameAtomDefinition(frameworkA.atoms[i], frameworkB.atoms[i]))
      {
        return false;
      }
    }
  }

  // Flexible components travel with the configuration like rigid ones: their conformation is in the
  // atom positions, their topology (connectivity, bonded terms, rigid fragments) is in the component,
  // which is the same definition in every replica, and their cross-links are swapped alongside. What
  // stays with the replica is only what the replica derived for its own temperature (growth plans,
  // recoil references, ideal-gas reservoirs), which is bias, not state.
  for (std::size_t componentId = 0; componentId < systemA.components.size(); ++componentId)
  {
    const Component& componentA = systemA.components[componentId];
    const Component& componentB = systemB.components[componentId];
    if (componentA.rigid != componentB.rigid || componentA.name != componentB.name ||
        componentA.atoms.size() != componentB.atoms.size() ||
        componentA.numberOfRigidFragments() != componentB.numberOfRigidFragments())
    {
      return false;
    }
    const std::optional<std::size_t> temperedId = temperedComponent(systemA, systemB);
    const bool tempered = temperedId.has_value() && temperedId.value() == componentId;
    // The configuration carries no bond moments. The receiving replica supplies them, so
    // only the known REST2 scale may differ, including for a lambda-one reference replica.
    if (tempered && systemA.soluteTemperingLambda != systemB.soluteTemperingLambda)
    {
      const double scale = std::sqrt(systemB.soluteTemperingLambda / systemA.soluteTemperingLambda);
      if (!std::ranges::equal(componentA.bondDipoles, componentB.bondDipoles, [scale](const auto& a, const auto& b)
          {
            const double expected = scale * a.magnitude;
            return a.A == b.A && a.B == b.B &&
                   std::abs(expected - b.magnitude) <= 1.e-12 * std::max(std::abs(expected), std::abs(b.magnitude));
          })) return false;
    }
    else if (componentA.bondDipoles != componentB.bondDipoles) return false;
    for (std::size_t atomId = 0; atomId < componentA.atoms.size(); ++atomId)
    {
      const bool same = tempered ? sameAtomDefinitionUpToCharge(componentA.atoms[atomId], componentB.atoms[atomId])
                                 : sameAtomDefinition(componentA.atoms[atomId], componentB.atoms[atomId]);
      if (!same)
      {
        return false;
      }
    }
  }
  return true;
}

// The change of the TMMC log-bias of 'replica' when its configuration 'from' is replaced by 'to', with the semantics
// of TransitionMatrix::biasFactor exactly: a macrostate outside the window refuses the swap (empty) when the window
// rejects out-of-bound states and leaves it unbiased (0) otherwise, whether or not a bias is in use; inside the
// window the bias difference counts only while a bias is active. It is a logarithm that is added to the others
// of the swap and compared as one: it is not clamped (the factor of a single-box move is, because it is
// exponentiated on its own). Clamped per replica, +700 and -685 added up to 0 where the swap has +15.
std::optional<double> tmmcLogBiasChange(const System& replica, const System& from, const System& to)
{
  if (!replica.tmmc.doTMMC) return 0.0;
  if (replica.tmmc.joint) return std::nullopt;
  if (replica.components.empty()) return 0.0;

  // the chain is of the tracked component (the adsorbate), not of whatever component comes first
  const std::size_t componentId = replica.tmmcComponent();
  if (componentId >= from.components.size() || componentId >= to.components.size()) return 0.0;
  auto indexOf = [&](const System& configuration)
  {
    const std::size_t moleculeCount = configuration.numberOfIntegerMoleculesPerComponent[componentId];
    const std::size_t lambdaBin =
        replica.tmmc.lambdaChain() ? configuration.components[componentId].lambdaGC.currentBin : 0uz;
    return replica.tmmc.chainIndex(moleculeCount, lambdaBin);
  };
  const std::size_t oldIndex = indexOf(from);
  const std::size_t newIndex = indexOf(to);
  if (oldIndex >= replica.tmmc.bias.size() || newIndex >= replica.tmmc.bias.size())
  {
    if (replica.tmmc.rejectOutOfBound) return std::nullopt;
    return 0.0;
  }
  if (!replica.tmmc.useBias || (!replica.tmmc.useTMBias && !replica.tmmc.useWangLandau)) return 0.0;
  return replica.tmmc.bias[newIndex] - replica.tmmc.bias[oldIndex];
}

// A solute-solute pair has two scaled sources. A solute-solvent or solute-host pair has
// one. Evaluate only pairs involving the solute, with the original charges and moments.
double soluteDipoleChange(const System& holder, std::span<const Atom> solute, double factor)
{
  namespace BD = Interactions::BondDipoles;
  std::vector<Atom> solvent;
  solvent.reserve(holder.spanOfMoleculeAtoms().size() - solute.size());
  for (const auto& atom : holder.spanOfMoleculeAtoms())
    if (atom.componentId != solute.front().componentId) solvent.push_back(atom);
  std::vector<BD::Site> sites, others;
  BD::append(sites, holder.components, solute);
  BD::append(others, holder.components, solvent);
  const auto& ff = holder.forceField;
  const auto& box = holder.simulationBox;
  const auto mixed = BD::real<true>(ff, box, holder.spanOfFrameworkAtoms(), solute, sites, solvent, others,
                                    nullptr, &holder.frameworkCellList(), nullptr, {}, holder.frameworkWithBondDipoles());
  const auto internal = BD::real<false>(ff, box, {}, solute, sites, solute, sites);
  return (factor - 1.0) * mixed.potentialEnergy() + (factor * factor - 1.0) * internal.potentialEnergy();
}

// E_target(X) - E_holder(X) at fixed positions. Only solute sources change,
// but all polarizable guests see their field. An overlap rejects the swap.
std::optional<double> soluteHamiltonianChange(const System& holder, const System& target);
}  // namespace

std::optional<double> MC_Moves::ParallelTemperingSoluteHamiltonianChange(const System& holder, const System& target)
{
  return soluteHamiltonianChange(holder, target);
}

namespace
{
std::optional<double> soluteHamiltonianChange(const System& holder, const System& target)
{
  const std::optional<std::size_t> temperedId = temperedComponent(holder, target);
  if (!temperedId.has_value() || holder.soluteTemperingLambda == target.soluteTemperingLambda)
  {
    return 0.0;
  }
  const std::size_t componentId = temperedId.value();
  const std::size_t numberOfSoluteMolecules = holder.numberOfMoleculesPerComponent[componentId];
  if (numberOfSoluteMolecules == 0uz) return 0.0;
  // The polarization below is the direct one and the many-body energies of PHAST have no term here: for such a
  // Hamiltonian there is no value to give ('unsupportedReason' refuses the swap before it comes here; this is for
  // a call from elsewhere), where the direct difference was given for the mutual one and the PHAST terms were
  // left out.
  for (const System* system : {&holder, &target})
  {
    const ForceField& forceField = system->forceField;
    if (forceField.mutualPolarization() || forceField.phastMBD || forceField.phastMutualPolarization)
    {
      return std::nullopt;
    }
  }
  const double chargeFactor = std::sqrt(target.soluteTemperingLambda / holder.soluteTemperingLambda);

  // The target Hamiltonian evaluated in the holder's box: its automatic cut-offs and Ewald parameters are box-derived
  // and were derived for the target's own box (NPT replicas differ in volume), so they are derived again for this one
  // (a cut-off beyond half the holder's box broke the minimum image, and a real-space alpha differing from the
  // holder's reciprocal one mixed two Ewald splittings).
  ForceField targetForceField = target.forceField;
  targetForceField.initializeAutomaticCutOff(holder.simulationBox);
  targetForceField.initializeEwaldParameters(holder.simulationBox);

  // the configuration with the solute charges of the target Hamiltonian
  std::span<const Atom> atoms = holder.spanOfMoleculeAtoms();
  std::vector<Atom> atomsTarget(atoms.begin(), atoms.end());
  std::vector<Atom> soluteHolder{};
  std::vector<Atom> soluteTarget{};
  for (Atom& atom : atomsTarget)
  {
    if (static_cast<std::size_t>(atom.componentId) != componentId) continue;
    soluteHolder.push_back(atom);
    atom.charge *= chargeFactor;
    soluteTarget.push_back(atom);
  }

  // pair interactions of the solute molecules with all other molecules; the solute-solute pairs are
  // counted twice in the molecule-by-molecule sum and corrected with the solute-only pair sum
  auto soluteInterEnergy = [&](const ForceField& forceField, std::span<const Atom> all, std::span<const Atom> solute,
                               bool testOverlap) -> std::optional<double>
  {
    // Under the target Hamiltonian the configuration is a trial: softened in the holder, a pair can stand above
    // the overlap criterion of the target, a state the target gives no weight (its moves reject at that wall and a
    // regrowth cannot retrace it). The pairs the cross-links exclude are passed by, and only those.
    if (testOverlap)
    {
      if (holder.crossLinks.empty())
      {
        if (!Interactions::computeInterMolecularEnergyDifference(forceField, holder.simulationBox, all, solute, {},
                                                                 true)
                 .has_value())
        {
          return std::nullopt;
        }
      }
      else
      {
        const std::size_t size = holder.components[componentId].atoms.size();
        for (std::size_t m = 0; m < numberOfSoluteMolecules && (m + 1) * size <= solute.size(); ++m)
        {
          if (Interactions::crossLinkedMoleculeOverlaps(forceField, holder.simulationBox, holder.components,
                                                        holder.numberOfMoleculesPerComponent, all, holder.crossLinks,
                                                        componentId, m, solute.subspan(m * size, size)))
          {
            return std::nullopt;
          }
        }
      }
    }
    // Without the test for an overlap: the configuration is one the replica holds, not a trial, and the pair a
    // cross-link joins stands at its bond length, far above the criterion, until the cross-link terms below take
    // it out again. Tested, every exchange of a cross-linked solute was refused as an overlap.
    std::optional<RunningEnergy> withAll = Interactions::computeInterMolecularEnergyDifference(
        forceField, holder.simulationBox, all, solute, {}, false);
    if (!withAll.has_value()) return std::nullopt;
    RunningEnergy soluteSolute = Interactions::computeInterMolecularEnergy(forceField, holder.simulationBox, solute);
    return withAll->potentialEnergy() - soluteSolute.potentialEnergy();
  };
  const std::optional<double> interTarget = soluteInterEnergy(targetForceField, atomsTarget, soluteTarget, true);
  const std::optional<double> interHolder = soluteInterEnergy(holder.forceField, atoms, soluteHolder, false);
  if (!interTarget.has_value() || !interHolder.has_value()) return std::nullopt;
  double change = interTarget.value() - interHolder.value();

  // tail corrections: the solvent-solvent entries are equal in both force fields and cancel
  change += Interactions::computeInterMolecularTailEnergy(targetForceField, holder.simulationBox, atoms).tail -
            Interactions::computeInterMolecularTailEnergy(holder.forceField, holder.simulationBox, atoms).tail;

  if (holder.framework.has_value())
  {
    std::span<const Atom> frameworkAtoms = holder.spanOfFrameworkAtoms();
    // the grids of a replica tabulate the framework interaction of its own Hamiltonian (System::copyInterpolationGridsFrom)
    std::optional<RunningEnergy> frameworkTarget = Interactions::computeFrameworkMoleculeEnergyDifference(
        targetForceField, holder.simulationBox, target.interpolationGrids, holder.framework, frameworkAtoms,
        soluteTarget, {});
    std::optional<RunningEnergy> frameworkHolder = Interactions::computeFrameworkMoleculeEnergyDifference(
        holder.forceField, holder.simulationBox, holder.interpolationGrids, holder.framework, frameworkAtoms,
        soluteHolder, {});
    if (!frameworkTarget.has_value() || !frameworkHolder.has_value()) return std::nullopt;
    change += frameworkTarget->potentialEnergy() - frameworkHolder->potentialEnergy();
    change +=
        Interactions::computeFrameworkMoleculeTailEnergy(targetForceField, holder.simulationBox, frameworkAtoms, atoms)
            .tail -
        Interactions::computeFrameworkMoleculeTailEnergy(holder.forceField, holder.simulationBox, frameworkAtoms, atoms)
            .tail;
  }

  if (holder.hasBondDipoles()) change += soluteDipoleChange(holder, soluteHolder, chargeFactor);

  // REST2 changes the permanent charges and bond moments, not the fractional
  // coupling that sets the soft-core distance in charge exclusions.
  {
    std::vector<std::complex<double>> eik_x, eik_y, eik_z, eik_xy;
    EwaldStructureFactor storedEik = holder.storedEik;
    EwaldStructureFactor trialEik{};
    const auto& ff = holder.forceField;
    change += Interactions::energyDifferenceEwaldFourier(eik_x, eik_y, eik_z, eik_xy, storedEik, trialEik,
                                                         ff, holder.simulationBox, holder.components,
                                                         soluteTarget, soluteHolder, holder.ewaldMoveNetCharge(),
                                                         holder.ewaldMoveChargeDerivative(soluteHolder), {}, 0,
                                                         target.components)
                  .potentialEnergy();

    // All guest probes see the combined field change. The framework field is
    // unchanged and enters through the stored field in the cross term.
    if (ff.computePolarization && ff.useCharge && !ff.omitInterInteractions && !ff.omitInterPolarization)
    {
      std::vector<double3> delta(atoms.size());
      if (ff.useEwaldGuestPolarization)
        Interactions::addEwaldFieldFromSums(ff, holder.simulationBox, atoms, delta, trialEik, storedEik);
      // The real field is linear in source strength. Reuse the fixed-position
      // field update without changing the coupling of any polarizable probe.
      auto sources = soluteHolder;
      for (auto& atom : sources) atom.scalingCoulomb *= chargeFactor;
      const auto count = holder.components[componentId].atoms.size();
      for (std::size_t i = 0; i < sources.size(); i += count)
        Interactions::accumulateRescaledField(holder, std::span(sources).subspan(i, count),
                                              std::span(soluteHolder).subspan(i, count), delta);
      change += Interactions::computePolarizationEnergyNeighborDifference(
          ff, holder.spanOfMoleculeElectricField(), delta, atoms).polarization;
    }
  }

  // intramolecular energy of the solute molecules with the scaled potentials of either replica
  std::size_t firstMolecule = 0uz;
  for (std::size_t i = 0; i < componentId; ++i) firstMolecule += holder.numberOfMoleculesPerComponent[i];
  std::span<const Molecule> soluteMolecules{&holder.moleculeData[firstMolecule], numberOfSoluteMolecules};
  change += Interactions::computeIntraMolecularEnergy(targetForceField, holder.simulationBox,
                                                      target.components[componentId].intraMolecularPotentials,
                                                      soluteMolecules, atomsTarget)
                .potentialEnergy() -
            Interactions::computeIntraMolecularEnergy(holder.forceField, holder.simulationBox,
                                                      holder.components[componentId].intraMolecularPotentials,
                                                      soluteMolecules, atoms)
                .potentialEnergy();

  // The cross-links of the configuration (their table travels with it): their bonded terms are not tempered, but the
  // pairs they exclude carry the scaled solute pair parameters and charges, so their correction differs between the
  // two Hamiltonians.
  if (!holder.crossLinks.empty())
  {
    change += Interactions::computeCrossLinkEnergy(targetForceField, holder.simulationBox, target.components,
                                                   holder.numberOfMoleculesPerComponent, atomsTarget, holder.crossLinks)
                  .potentialEnergy() -
              Interactions::computeCrossLinkEnergy(holder.forceField, holder.simulationBox, holder.components,
                                                   holder.numberOfMoleculesPerComponent, atoms, holder.crossLinks)
                  .potentialEnergy();
  }

  return change;
}

// After a swap the replica holds momenta sampled at the temperature of the partner replica:
// rescale them to the replica's own temperature and recompute everything the integrator derives
// from the configuration (gradients, kinetic energies, extended-system energies).
void rebuildMolecularDynamicsState(System& system, double velocityScaling)
{
  Integrators::scaleVelocities(system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(),
                               system.components, {velocityScaling, velocityScaling}, system.framework,
                               system.spanOfFrameworkDynamics(), system.spanOfGroupData(),
                               system.spanOfFrameworkGroupData());

  // the degrees of freedom travelled with the configuration (equal for equal molecule counts, but
  // the swap also supports differing counts); the chain state of the heat bath is kept
  if (system.thermostat.has_value())
  {
    system.thermostat->refreshDegreesOfFreedom(system.translationalDegreesOfFreedom,
                                               system.rotationalDegreesOfFreedom,
                                               system.translationalCenterOfMassConstraint);
  }

  system.precomputeTotalGradients();
  Integrators::updateCenterOfMassAndQuaternionGradients(system.moleculeData, system.spanOfMoleculeAtoms(),
                                                        system.spanOfMoleculeDynamics(), system.components,
                                                        system.spanOfGroupData(), system.framework,
                                                        system.spanOfFrameworkDynamics(),
                                                        system.spanOfFrameworkGroupData());
  system.runningEnergies.translationalKineticEnergy = Integrators::computeTranslationalKineticEnergy(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.components,
      system.framework, system.spanOfFrameworkAtoms(), system.spanOfFrameworkDynamics(), &system.forceField,
      system.spanOfGroupData(), system.spanOfFrameworkGroupData());
  system.runningEnergies.rotationalKineticEnergy =
      Integrators::computeRotationalKineticEnergy(system.moleculeData, system.components, system.spanOfGroupData(),
                                                  system.framework, system.spanOfFrameworkGroupData());
  if (system.thermostat.has_value())
  {
    system.runningEnergies.NoseHooverEnergy = system.thermostat->getEnergy();
  }
  if (system.thermobarostat.has_value())
  {
    // the box travelled with the configuration (no framework): the barostat's volume coordinate and the
    // molecule-based degrees of freedom it couples to are re-derived from the post-swap state, as the
    // molecular-dynamics driver does when it (re)starts from a configuration
    system.thermobarostat->refreshDegreesOfFreedom(
        barostatTranslationalDegreesOfFreedom(system, system.thermobarostat->coupling),
        system.translationalCenterOfMassConstraint, system.simulationBox.volume);
    system.runningEnergies.thermobarostatEnergy =
        system.thermobarostat->energy(system.simulationBox.volume, system.simulationBox.cell);
  }

  // the conserved (extended-system) energy is discontinuous across a swap: restart the drift
  // bookkeeping from the post-swap state
  system.conservedEnergy = system.runningEnergies.conservedEnergy();
  system.referenceEnergy = system.conservedEnergy;
}

}  // namespace

namespace
{
// the insertions of a flexible molecule draw (or grow) its conformation from the intramolecular Boltzmann
// distribution, so a replica samples the activity beta f / Z_intra(beta); the swap knows beta f only and the
// ratio Z_intra(beta_B) / Z_intra(beta_A) per molecule exchanged is missing from its acceptance
using Preparation::isFlexibleOpenComponent;

bool hasFlexibleOpenComponent(const System& system)
{
  return std::ranges::any_of(system.components, isFlexibleOpenComponent);
}

std::optional<std::string> unsupportedReason(const System& system, bool soluteTempering, bool sharedTemplate)
{
  if (system.tmmc.joint) return std::string("joint TMMC windows do not support replica exchange");
  // Only WHAM and ParallelTMMC clone the same framework Hamiltonian into every walker.
  if (system.framework && system.framework->hasMobileAtoms() &&
      (!sharedTemplate || soluteTempering || (!system.hasBondDipoles() && !system.usesLivePolarization())))
    return std::string("mobile framework exchange requires replicas of a common dipolar or polarizable template");
  // (refused here rather than at every exchange: a ladder of such replicas ran to the end without one accepted
  // swap and without a word about it)
  if (!system.reactions.list.empty())
  {
    return std::string(
        "reactions are not supported: the acceptance of the replica-exchange swap has no term for the "
        "stoichiometric and standard-state factors of a reaction ensemble");
  }
  if (hasUnsupportedFractionalSlots(system))
  {
    return std::string(
        "the fractional molecules of the pair-swap, group-swap, Gibbs and reaction CFCMC moves are not supported: "
        "the replica-exchange swap handles the fractional molecules of 'SwapCFCMC' and 'SwapCBCFCMC' only");
  }
  for (const VDWParameters& parameter : system.forceField.data)
  {
    if (parameter.type == VDWParameters::Type::FeynmannHibbs)
    {
      return std::string(
          "temperature-dependent pair potentials (Feynman-Hibbs) are not supported: the replicas "
          "then have different Hamiltonians, and the acceptance rule of the swap would need the "
          "energy of each configuration under the potential of the other temperature");
    }
  }
  // The exchange knows the polarization of a configuration as the direct one of its stored field: under solute
  // tempering the change of the Hamiltonian at fixed positions ('soluteHamiltonianChange') is -1/2 alpha (E'^2 -
  // E^2), which is not the change of the energy of the self-consistent moments that the running energies of a
  // replica with mutual polarization hold, and it has no term at all for the many-body energies of PHAST. The
  // input reader refuses both for every kind of replica exchange, and the set-up of the drivers mutual polarization
  // ('InputReader::validateElectrostatics'). A caller that passes these by, and PHAST in replicas that were built
  // in code, is refused here: a swap with solute tempering was decided on the direct difference and without the
  // terms of PHAST.
  if (system.forceField.mutualPolarization())
  {
    return std::string(
        "mutual polarization is not supported: the swap takes the polarization of a configuration from its stored "
        "field (direct polarization), also for its energy under the Hamiltonian of the other replica, and does not "
        "solve for the induced moments");
  }
  if (system.forceField.phastMBD || system.forceField.phastMutualPolarization)
  {
    return std::string(
        "PHAST many-body dispersion and induction are not supported: they are models of one fixed-cell system, and "
        "the swap has no term for their energy under the Hamiltonian of the other replica");
  }
  // An 'IdealGasRosenbluthWeight' is no ground for a refusal: the acceptance divides the activity of each replica
  // by its own weight, which is the activity its insertions and deletions sample, at any temperature. For a
  // flexible molecule the normalization of the bonded distributions its growth draws from is in the activity as
  // well: across temperatures it is computed ('Preparation::prepareIdealGasReferences'), for the scaled Hamiltonians of solute
  // tempering it is not.
  if (soluteTempering && hasFlexibleOpenComponent(system))
  {
    return std::string(
        "solute tempering of an open ensemble with a flexible molecule is not supported: a replica samples the "
        "activity beta f over the intramolecular configuration integral of its own Hamiltonian, which the swap of "
        "configurations with different molecule counts does not know");
  }
  return std::nullopt;
}
}  // namespace

std::optional<std::string> MC_Moves::parallelTemperingUnsupportedReason(const System& system, bool soluteTempering,
                                                                        bool sharedTemplate)
{
  return unsupportedReason(system, soluteTempering, sharedTemplate);
}

std::optional<double> MC_Moves::ParallelTemperingLogAcceptance(const System& systemA, const System& systemB,
                                                               bool sharedTemplate)
{
  // the cases the drivers refuse up front (see parallelTemperingUnsupportedReason). Between two replicas at one
  // temperature and one Hamiltonian (a pressure ladder) a flexible molecule samples beta f / q(beta) with the
  // same intramolecular configuration integral q, which cancels. Across temperatures the ratio of the two is
  // needed, which the replicas carry once they were prepared ('Preparation::prepareIdealGasReferences'); a pair that was not
  // is refused.
  const bool soluteTempering = temperedComponent(systemA, systemB).has_value();
  if (unsupportedReason(systemA, soluteTempering, sharedTemplate).has_value() ||
      unsupportedReason(systemB, soluteTempering, sharedTemplate).has_value())
  {
    return std::nullopt;
  }
  if (!compatibleMobileTopology(systemA, systemB)) return std::nullopt;
  if (systemA.beta != systemB.beta)
  {
    for (std::size_t componentId = 0; componentId < systemA.components.size(); ++componentId)
    {
      const Component& componentA = systemA.components[componentId];
      if (!isFlexibleOpenComponent(componentA) && !isFlexibleOpenComponent(systemB.components[componentId])) continue;
      if (componentId >= systemB.components.size() || !componentA.logInsertionNormalization.has_value() ||
          !systemB.components[componentId].logInsertionNormalization.has_value())
      {
        return std::nullopt;
      }
    }
  }

  // Symmetric exchange of configurations X_A ↔ X_B between ensembles (β_A, f_A) and (β_B, f_B).
  // For a shared temperature-independent Hamiltonian the energy term is
  // (β_B − β_A)(U(X_B) − U(X_A)). The activity uses integer molecule counts only: the
  // fractional molecule is already in U and in the replica-local λ-bias.
  //
  //     log R = (β_B − β_A)(U_B − U_A)
  //           + Σ_i (N_B,i − N_A,i) log(a_A,i / a_B,i)
  //           + (β_B P_B − β_A P_A)(V_B − V_A)          [variable-cell / no-framework only; with the
  //                                                      anisotropic volume move the constant-stress work]
  //           + Σ_q [B_A(λ_q(X_B)) − B_A(λ_q(X_A)) + B_B(λ_q(X_A)) − B_B(λ_q(X_B))]
  //           + B^{TM}_A(X_B) − B^{TM}_A(X_A) + B^{TM}_B(X_A) − B^{TM}_B(X_B)
  double logR = (systemB.beta - systemA.beta) *
                (systemB.runningEnergies.potentialEnergy() - systemA.runningEnergies.potentialEnergy());

  // Solute tempering: the replicas hold different Hamiltonians H_A, H_B (lambda ladder). With
  // Δ_A(X_B) = E_A(X_B) − E_B(X_B) the energy change of configuration X_B under the Hamiltonian of A,
  //
  //     log R = β_A [E_A(X_A) − E_A(X_B)] + β_B [E_B(X_B) − E_B(X_A)]
  //           = (β_B − β_A)(U_B − U_A) − β_A Δ_A(X_B) − β_B Δ_B(X_A)
  //
  // which reduces to the shared-Hamiltonian term above when the lambdas are equal.
  if (systemA.soluteTemperingLambda != systemB.soluteTemperingLambda)
  {
    const std::optional<double> changeAOfB = soluteHamiltonianChange(systemB, systemA);
    const std::optional<double> changeBOfA = soluteHamiltonianChange(systemA, systemB);
    if (!changeAOfB.has_value() || !changeBOfA.has_value()) return std::nullopt;
    logR -= systemA.beta * changeAOfB.value() + systemB.beta * changeBOfA.value();
  }

  // The pressure of a replica is a factor of the fugacity of every component, and its term is
  // (sum_i (N_B,i - N_A,i)) (ln p_A - ln p_B): nothing where the total count is the same, as between two
  // configurations of a fixed-N semi-grand ensemble, which runs without an external pressure (zero) and whose identity
  // changes take the ratio of the fugacities without it. There the pressure is left out (it was in, and ln 0
  // refused every exchange of configurations of different composition); a change of the total count needs it.
  const bool withPressure = systemA.pressure > 0.0 && systemB.pressure > 0.0;
  std::ptrdiff_t totalMoleculeDifference = 0;
  for (std::size_t componentId = 0; componentId < systemA.components.size(); ++componentId)
  {
    const std::ptrdiff_t moleculeDifference =
        static_cast<std::ptrdiff_t>(systemB.numberOfIntegerMoleculesPerComponent[componentId]) -
        static_cast<std::ptrdiff_t>(systemA.numberOfIntegerMoleculesPerComponent[componentId]);
    if (moleculeDifference == 0) continue;
    totalMoleculeDifference += moleculeDifference;

    const Component& componentA = systemA.components[componentId];
    const Component& componentB = systemB.components[componentId];
    // The logarithm of beta f, as the sum of the logarithms of its factors. As the product of the mole fraction,
    // the fugacity coefficient, the pressure and beta it was nought for a trace component with a small coefficient
    // (1e-30 times 1e-295) whose every factor is an ordinary number, and the exchange was refused as one with a
    // reservoir that has nothing of the component.
    const auto logActivity = [withPressure](const System& system, const Component& component) -> std::optional<double>
    {
      const std::array<double, 4> factors = {system.beta, component.molFraction,
                                             component.fugacityCoefficient.value_or(1.0),
                                             withPressure ? system.pressure : 1.0};
      double sum = 0.0;
      for (const double factor : factors)
      {
        if (!(factor > 0.0) || !isFiniteValue(factor)) return std::nullopt;
        sum += std::log(factor);
      }
      return sum;
    };
    const std::optional<double> logBetaFugacityA = logActivity(systemA, componentA);
    const std::optional<double> logBetaFugacityB = logActivity(systemB, componentB);
    // the activity the insertions sample: beta f over the ideal-gas Rosenbluth weight <W_IG>(beta) of the
    // component, with which the insertions and deletions normalise, and for a flexible molecule on a temperature
    // ladder over the normalization of its growth as well ('Component::logInsertionNormalization' holds both).
    // Insertions that do not grow the molecule do not divide by the weight: one that was given for such a
    // component is in neither distribution, and in the acceptance it shifted the loadings of the two replicas.
    auto logNormalization = [componentId](const System& system)
    {
      const Component& component = system.components[componentId];
      if (component.logInsertionNormalization.has_value()) return component.logInsertionNormalization.value();
      if (!Preparation::insertionsDivideByIdealGasRosenbluthWeight(system, componentId))
      {
        // The insertions that do not grow the molecule take the energy a finite-cutoff charge method gives it in
        // isolation off their acceptance ('System::intraCoulombScalingEnergy'), which for a molecule of one
        // conformation is a division by the same Boltzmann factor the growing ones divide by as a weight.
        if (!(component.rigid || component.atoms.size() <= 1uz) || component.atoms.empty()) return 0.0;
        std::vector<Atom> atoms(component.atoms.begin(), component.atoms.end());
        for (Atom& atom : atoms)
        {
          atom.componentId = static_cast<decltype(atom.componentId)>(componentId);
          atom.moleculeId = 0;
        }
        return -system.beta * system.isolatedChargeCorrectionEnergy(atoms);
      }
      return component.logIdealGasRosenbluthWeight();
    };
    if (!logBetaFugacityA || !logBetaFugacityB || !isFiniteValue(componentA.logIdealGasRosenbluthWeight()) ||
        !isFiniteValue(componentB.logIdealGasRosenbluthWeight()))
    {
      return std::nullopt;
    }
    logR += static_cast<double>(moleculeDifference) * (*logBetaFugacityA - logNormalization(systemA) -
                                                       *logBetaFugacityB + logNormalization(systemB));
  }
  // (a change of the total count at a pressure of zero: the activity of the replica is zero)
  if (!withPressure && totalMoleculeDifference != 0) return std::nullopt;

  // Volume travels with the configuration only when there is no framework. The PV term
  // belongs to an isobaric ensemble; a fixed-framework μVT box keeps its cell.
  // A replica with the anisotropic volume move samples the constant-stress enthalpy of that move,
  // p V + V_0 sum_a (p_aa - p) (L_a / L_a^0 - 1) with p the mean of its pressure tensor and its own reference cell
  // ('MC_Moves::anisotropicPressureWork'): the deviatoric part is a function of the box as well and changes when
  // the boxes are exchanged. With p (V_B - V_A) alone the exchange broke the balance under a non-hydrostatic
  // tensor, also on a pure temperature ladder at one tensor (the works of the two replicas then differ by the
  // factor beta). For a hydrostatic tensor the work is p (V_new - V_old).
  if (!systemA.framework.has_value())
  {
    auto pressureWork = [](const System& system, const SimulationBox& oldBox, const SimulationBox& newBox)
    {
      // by the tensor, as the volume move chooses its work, and not by whether the anisotropic move is on:
      // under 'ExternalPressureX/Y/Z' the isotropic move weighs its boxes with the tensor too, and a replica
      // with that move alone was exchanged by p dV, another distribution than the one it samples
      const double3& tensor = system.pressureTensorDiagonal;
      const bool hydrostatic = tensor.x == tensor.y && tensor.y == tensor.z;
      return hydrostatic ? system.pressure * (newBox.volume - oldBox.volume)
                         : MC_Moves::anisotropicPressureWork(system, oldBox, newBox);
    };
    logR -= systemA.beta * pressureWork(systemA, systemA.simulationBox, systemB.simulationBox) +
            systemB.beta * pressureWork(systemB, systemB.simulationBox, systemA.simulationBox);
  }

  for (std::size_t componentId = 0; componentId < systemA.components.size(); ++componentId)
  {
    const Component& componentA = systemA.components[componentId];
    const Component& componentB = systemB.components[componentId];
    if (!componentA.hasFractionalMolecule) continue;
    const std::size_t binA = componentA.lambdaGC.currentBin;
    const std::size_t binB = componentB.lambdaGC.currentBin;
    // on an (N, lambda) chain the transition matrix owns the lambda of the tracked component (its bias is in the
    // TMMC term above) and the single-box CFCMC swap does not apply the histogram's own bias
    auto lambdaBias = [&](const System& system, const Component& component, std::size_t bin)
    {
      return (system.tmmcTracks(componentId) && system.tmmc.lambdaChain()) ? 0.0 : component.lambdaGC.biasFactor[bin];
    };
    logR += lambdaBias(systemA, componentA, binB) - lambdaBias(systemA, componentA, binA) +
            lambdaBias(systemB, componentB, binA) - lambdaBias(systemB, componentB, binB);
  }

  const std::optional<double> tmmcA = tmmcLogBiasChange(systemA, systemA, systemB);
  const std::optional<double> tmmcB = tmmcLogBiasChange(systemB, systemB, systemA);
  if (!tmmcA.has_value() || !tmmcB.has_value())
  {
    return std::nullopt;
  }
  logR += *tmmcA + *tmmcB;

  return logR;
}

std::optional<std::pair<RunningEnergy, RunningEnergy>> MC_Moves::ParallelTemperingSwap(RandomNumber& random,
                                                                                       System& systemA, System& systemB,
                                                                                       bool sharedTemplate)
{
  Move::Types move = Move::Types::ParallelTempering;

  // A system is not exchanged with itself: the drivers that advance each system on its own lane hand the move
  // the one system twice, and the exchange of a configuration with itself duplicated its molecules.
  if (&systemA == &systemB)
  {
    return std::nullopt;
  }

  // (counted as a move that was called: the statistics list only the moves with a count)
  systemA.mc_moves_statistics.addAllCounts(move);
  systemA.mc_moves_statistics.addTrial(move);

  const std::optional<double> logAcceptance =
      timed(systemA, move, Move::Timing::Fugacity,
            [&] { return ParallelTemperingLogAcceptance(systemA, systemB, sharedTemplate); });

  // An acceptance that is not a number (an energy that is not one, or the difference of two that are infinite) is
  // no exchange. The comparison below does not say so: it is not defined on a NaN under -ffast-math, and the other
  // moves go through 'boundedExp', which reads it off the bits.
  if (!logAcceptance.has_value() || isNotANumber(*logAcceptance))
  {
    return std::nullopt;
  }

  systemA.mc_moves_statistics.addConstructed(move);

  const double logUniform = std::log(std::max(random.uniform(), std::numeric_limits<double>::min()));
  if (logUniform < *logAcceptance)
  {
    systemA.mc_moves_statistics.addAccepted(move);

    // Swap configuration-owned state. Thermodynamic state, force fields, learned λ/TMMC
    // biases, move controls, accumulated statistics, and property samplers stay put.
    systemA.exchangeConfiguration(systemB);

    // the atoms travelled with their charges; with solute tempering the charges belong to the Hamiltonian
    // of the replica (lambda), so the solute charges are rescaled to the receiving replica
    if (systemA.soluteTemperingLambda != systemB.soluteTemperingLambda)
    {
      // a replica that was never scaled is the lambda = 1 member of the ladder: record the component
      if (!systemA.soluteTemperingComponent.has_value()) systemA.soluteTemperingComponent = systemB.soluteTemperingComponent;
      if (!systemB.soluteTemperingComponent.has_value()) systemB.soluteTemperingComponent = systemA.soluteTemperingComponent;
      systemA.rescaleSoluteCharges(std::sqrt(systemA.soluteTemperingLambda / systemB.soluteTemperingLambda));
      systemB.rescaleSoluteCharges(std::sqrt(systemB.soluteTemperingLambda / systemA.soluteTemperingLambda));
    }
    systemA.rebuildConfigurationDerivedState();
    systemB.rebuildConfigurationDerivedState();

    return std::make_pair(systemA.runningEnergies, systemB.runningEnergies);
  }

  return std::nullopt;
}

std::optional<std::pair<RunningEnergy, RunningEnergy>> MC_Moves::ParallelTemperingSwapMolecularDynamics(
    RandomNumber &random, System &systemA, System &systemB)
{
  const double temperatureA = systemA.temperature;
  const double temperatureB = systemB.temperature;

  // MD updates the gradient scratch buffers. The incremental REST2 differences need the MC structure
  // factors and permanent fields at the current positions, even on a rejected exchange.
  if (systemA.soluteTemperingLambda != systemB.soluteTemperingLambda)
  {
    systemA.refreshStoredEwaldStructureFactors();
    systemB.refreshStoredEwaldStructureFactors();
  }

  // the configurational acceptance rule is the same as for Monte Carlo: with the momenta rescaled
  // below, the kinetic parts of the Boltzmann factors cancel exactly
  if (!ParallelTemperingSwap(random, systemA, systemB).has_value())
  {
    return std::nullopt;
  }

  // replica A now holds the momenta generated at T_B (and vice versa)
  rebuildMolecularDynamicsState(systemA, std::sqrt(temperatureA / temperatureB));
  rebuildMolecularDynamicsState(systemB, std::sqrt(temperatureB / temperatureA));

  return std::make_pair(systemA.runningEnergies, systemB.runningEnergies);
}
