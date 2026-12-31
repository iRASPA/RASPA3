module;

module system;

import std;
import ewald_structure_factor;

import atom;
import component;
import double3;
import forcefield;
import vdwparameters;
import framework;
import property_loading;
import interactions_ewald;
import interpolation_energy_grid;

// Solute tempering (REST2): the Hamiltonian of one component is scaled per replica. The scaling is
// stored in three places that have to stay consistent: the pair parameters of the solute's
// pseudo-atom types in the force field, the component definition (charges, bond moments, intramolecular
// potentials) used when molecules are grown, and the charges of the molecules present in the
// system. The framework and the other components are untouched.

std::vector<bool> System::pseudoAtomTypesOfComponent(std::size_t componentId) const
{
  std::vector<bool> types(forceField.numberOfPseudoAtoms, false);
  for (const Atom& atom : components[componentId].atoms)
  {
    types[static_cast<std::size_t>(atom.type)] = true;
  }
  return types;
}

void System::scaleSoluteHamiltonian(std::size_t componentId, double lambda)
{
  if (componentId >= components.size())
  {
    throw std::runtime_error("[System]: solute tempering: component index out of range\n");
  }
  if (!(lambda > 0.0))
  {
    throw std::runtime_error("[System]: solute tempering: lambda must be positive\n");
  }
  if (soluteTemperingComponent.has_value() && soluteTemperingComponent.value() != componentId)
  {
    throw std::runtime_error("[System]: solute tempering: only one tempered component is supported\n");
  }

  // The pair parameters are scaled per pseudo-atom type, so the types of the solute must be exclusive
  // to the solute.
  const std::vector<bool> soluteTypes = pseudoAtomTypesOfComponent(componentId);
  auto sharedTypes = [&](std::span<const Atom> atoms) -> std::vector<std::string>
  {
    std::set<std::string> names{};
    for (const Atom& atom : atoms)
    {
      if (soluteTypes[static_cast<std::size_t>(atom.type)])
      {
        names.insert(forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].name);
      }
    }
    return {names.begin(), names.end()};
  };
  for (std::size_t otherId = 0; otherId < components.size(); ++otherId)
  {
    if (otherId == componentId) continue;
    const std::vector<std::string> shared = sharedTypes(components[otherId].atoms);
    if (!shared.empty())
    {
      throw std::runtime_error(std::format(
          "[System]: solute tempering: component '{}' shares the pseudo-atom type(s) {} with component '{}'; "
          "give the tempered component its own pseudo-atom types (duplicate the definitions in the force field "
          "under new names)\n",
          components[componentId].name, shared, components[otherId].name));
    }
  }
  if (framework.has_value())
  {
    const std::vector<std::string> shared = sharedTypes(framework->atoms);
    if (!shared.empty())
    {
      throw std::runtime_error(std::format(
          "[System]: solute tempering: component '{}' shares the pseudo-atom type(s) {} with the framework\n",
          components[componentId].name, shared));
    }
  }

  forceField.scaleSoluteInteractions(soluteTypes, lambda);
  components[componentId].scaleSoluteHamiltonian(lambda);

  soluteTemperingComponent = componentId;
  soluteTemperingLambda *= lambda;

  rescaleSoluteCharges(std::sqrt(lambda));
  rebuildConfigurationDerivedState();
}

void System::rescaleSoluteCharges(double factor)
{
  if (!soluteTemperingComponent.has_value()) return;
  const std::size_t componentId = soluteTemperingComponent.value();

  for (Atom& atom : spanOfMoleculeAtoms())
  {
    if (static_cast<std::size_t>(atom.componentId) == componentId)
    {
      atom.charge *= factor;
    }
  }

  netChargePerComponent[componentId] *= factor;
  netChargeAdsorbates = std::accumulate(netChargePerComponent.begin(), netChargePerComponent.end(), 0.0);
  netCharge = netChargeFramework + netChargeAdsorbates;
}

void System::copyInterpolationGridsFrom(const System& reference)
{
  externalFieldInterpolationGrid = reference.externalFieldInterpolationGrid;
  interpolationGrids = reference.interpolationGrids;

  // a replica without solute tempering is the lambda = 1 Hamiltonian of the tempered component
  const std::optional<std::size_t> componentId =
      soluteTemperingComponent.has_value() ? soluteTemperingComponent : reference.soluteTemperingComponent;
  if (!componentId.has_value()) return;
  if (soluteTemperingComponent.has_value() && reference.soluteTemperingComponent.has_value() &&
      soluteTemperingComponent != reference.soluteTemperingComponent)
  {
    throw std::runtime_error("[System]: solute tempering: the replicas temper different components\n");
  }
  if (soluteTemperingLambda == reference.soluteTemperingLambda) return;

  // the framework-solute pair energies are proportional to sqrt(lambda) (ForceField::scaleSoluteInteractions)
  const double factor = std::sqrt(soluteTemperingLambda / reference.soluteTemperingLambda);
  const std::vector<bool> soluteTypes = pseudoAtomTypesOfComponent(componentId.value());
  for (std::size_t type = 0; type < soluteTypes.size(); ++type)
  {
    if (soluteTypes[type] && interpolationGrids[type].has_value())
    {
      interpolationGrids[type]->scaleEnergy(factor, forceField.energyOverlapCriteria);
    }
  }
}

bool System::canShareInterpolationGridsWith(const System& reference) const
{
  if (forceField.temperature == reference.forceField.temperature) return true;
  return std::ranges::none_of(forceField.data, [](const VDWParameters& parameter)
                              { return parameter.type == VDWParameters::Type::FeynmannHibbs; });
}

void System::shareOrCreateInterpolationGrids(const System& reference, std::ostream& stream)
{
  if (canShareInterpolationGridsWith(reference))
  {
    copyInterpolationGridsFrom(reference);
    // (Maps that follow the host are those of the host they were made from. The replicas of a run that continues
    // from a restart file have each their own: with the maps of the first one, a replica proposed its insertions
    // from the host of another until its next accepted move of the framework. Maps that do not follow the host are
    // shared, whatever the hosts are.)
    if (makesSameEnergyBiasGridsAs(reference) &&
        (energyBiasSettings.rebuildEveryFrameworkMoves != 1uz || hasHostOfEnergyBiasGrids(reference)))
    {
      energyBiasGrids = reference.energyBiasGrids;
      energyBiasReferenceBox = reference.energyBiasReferenceBox;
      energyBiasReferenceFrameworkPositions = reference.energyBiasReferenceFrameworkPositions;
      energyBiasFrameworkMovesSinceRebuild = 0uz;
    }
    else
    {
      createEnergyBiasGrids(stream);
    }
    return;
  }
  // The grids of the reference hold its Feynman-Hibbs coefficients, at its temperature: copied, every replica of
  // a temperature ladder moved in the framework potential of the first one. The force field of this system
  // already carries its own solute-tempering scaling, so its grids need no rescaling.
  externalFieldInterpolationGrid = reference.externalFieldInterpolationGrid;
  createFrameworkInterpolationGrids(stream);
}

void System::rebuildConfigurationDerivedState()
{
  // the box may have travelled with the configuration: the cut-offs derived from it follow, then the Ewald
  // parameters (which depend on the Coulomb cut-off)
  forceField.initializeAutomaticCutOff(simulationBox);
  forceField.initializeEwaldParameters(simulationBox);
  eik_x.clear();
  eik_y.clear();
  eik_z.clear();
  eik_xy.clear();
  storedEik.clear();
  // An exchange can change the cell or host. Recompute as usual, then
  // retain the immutable allocation only if the resulting spectrum agrees.
  EwaldStructureFactor previousFramework;
  if (fixedFrameworkStoredEik.sharedFramework())
    previousFramework = std::move(fixedFrameworkStoredEik);
  fixedFrameworkStoredEik.clear();
  trialEik.clear();
  // the per-type counts and the net charge of the arrived configuration first, the energies from them after
  updateMoleculeAtomInformation();
  computeNumberOfPseudoAtoms();
  computeTailCorrectionCounts();
  netCharge = netChargeFramework + netChargeAdsorbates;
  precomputeTotalRigidEnergy();
  if (!previousFramework.empty() && previousFramework == fixedFrameworkStoredEik)
    fixedFrameworkStoredEik = std::move(previousFramework);
  runningEnergies = computeTotalEnergies();
  trialEik = storedEik;
  CoulombicFourierEnergySingleIon = Interactions::computeEwaldFourierEnergySingleIon(
      eik_x, eik_y, eik_z, eik_xy, forceField, simulationBox, double3(0.0, 0.0, 0.0), 1.0);
  loadings = LoadingData(components.size(), numberOfIntegerMoleculesPerComponent, simulationBox);
  // The host may have arrived with the configuration (an exchange of replicas, a split of the windows, a helper that
  // starts from another walker), and maps of the energy bias that follow the host are then made from this one. Left
  // as they were, the maps in use depended on the configuration that had gone, and so on the guests that came with it
  // through the acceptance of the exchange: a choice among exact insertions that depends on the state does not keep
  // the distribution (see 'maybeRebuildEnergyBiasGridsAfterFrameworkMove').
  synchronizeEnergyBiasGridsWithHost();
  checkMoleculeIds();
  if (tmmc.doTMMC && !components.empty())
  {
    // the chain is of the tracked component (the adsorbate), not of whatever component comes first
    tmmc.currentLambdaBin = components[tmmcComponent()].lambdaGC.currentBin;
  }
}
