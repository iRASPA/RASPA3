module;

module system;

import std;

import finite_value;
import isotherm_bet;
import finite_double;

import archive;
import randomnumbers;
import stringutils;
import int3;
import uint3;
import double3;
import double3x3;
import double3x3x3;
import simd_quatd;
import cubic;
import atom;
import framework;
import component;
import interactions_bond_dipole;
import cbmc_statistics;
import simulationbox;
import vdwparameters;
import forcefield;
import interactions_polarization_energy;
import interactions_mutual_polarization;
import units;
import property_loading;
import averages;
import skparser;
import skposcarparser;
import skstructure;
import skatom;
import skcell;
import sample_movies;
import property_enthalpy;
import property_pressure;
import energy_dudlambda;
import energy_status;
import energy_status_inter;
import energy_status_intra;
import potential_intra_pair;
import property_simulationbox;
import average_energy_type;
import property_energy;
import property_partial_molar_properties;
import property_lambda_probability_histogram;
import property_widom;
import property_temperature;
import property_msd;
import property_end_to_end_acf;
import running_energy;
import threadpool;
// import isotherm;
// import multi_site_isotherm;
// import pressure_range;
import bond_potential;
import urey_bradley_potential;
import bend_potential;
import torsion_potential;
import move_statistics;
import mc_moves_probabilities;
import mc_moves_move_types;
import mc_moves_cputime;
import mc_moves_acceptance;
import reaction;
import reactions;
import cross_links;
import polymer_links;
import intra_molecular_exclusions;
import property_radical_waiting_times;
import property_polymer_chains;
import cbmc;
import interactions_framework_molecule;
import interactions_framework_molecule_grid;
import interactions_intermolecular;
import mc_cell_list;
import spatial_decomposition_settings;
import interactions_pair_kernel;
import interactions_ewald;
import interactions_internal;
import interactions_cross_link;
import interactions_polymer_link;
import interactions_external_field;
import interactions_external_field_grid;
import interactions_polarization_derivatives;
import potential_pair_coulomb;
import interactions_phast;
import equation_of_states;
import thermostat;
import thermobarostat;
import json;
import integrators;
import integrators_compute;
import integrators_update;
import interpolation_energy_grid;
import property_number_of_molecules_evolution;
import property_volume_evolution;
import property_conserved_energy_evolution;
import minimization_cell_layout;
import mbx_energy_log;
#if !(defined(__has_include) && __has_include(<mdspan>))
// import mdspan;
#endif

// construct System programmatically
/*! \brief Brief description.
 *         Brief description continued.
 *
 *  Detailed description starts here.
 */
System::System(ForceField forcefield, std::optional<SimulationBox> box, bool hasExternalField, double T,
               std::optional<double> P, double heliumVoidFraction, std::optional<Framework> f, std::vector<Component> c,
               std::vector<std::vector<double3>> initialpositions, std::vector<std::size_t> initialNumberOfMolecules,
               std::size_t numberOfBlocks, const MCMoveProbabilities& systemProbabilities, bool enableEnergyLog,
               bool zeroLoadingHeat, const MBXSystemOptions& mbxOptions)
    : mbx(mbxOptions),
      writeEnergyLog(enableEnergyLog),
      computeZeroLoadingHeatOfAdsorption(zeroLoadingHeat),
      temperature(T),
      pressure(P.value_or(0.0) / Units::PressureConversionFactor),
      input_pressure(P.value_or(0.0)),
      beta(1.0 / (Units::KB * T)),
      heliumVoidFraction(heliumVoidFraction),
      framework(std::move(f)),
      components(std::move(c)),
      loadings(components.size()),
      swappableComponents(),
      initialNumberOfMolecules(std::move(initialNumberOfMolecules)),
      numberOfMoleculesPerComponent(components.size()),
      numberOfIntegerMoleculesPerComponent(components.size()),
      numberOfFractionalMoleculesPerComponent(components.size()),
      numberOfGCFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfPairGCFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfPairSwapFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfGibbsFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC(components.size()),
      numberOfReactionFractionalMoleculesPerComponent_CFCMC(),
      idealGasEnergiesPerComponent(components.size()),
      forceField(std::move(forcefield)),
      hasExternalField(hasExternalField),
      numberOfPseudoAtoms(components.size(), std::vector<std::size_t>(forceField.pseudoAtoms.size())),
      totalNumberOfPseudoAtoms(forceField.pseudoAtoms.size()),
      atomData({}),
      moleculeData({}),
      runningEnergies(),
      currentEnergyStatus(1, framework.has_value() ? 1 : 0, components.size()),
      netChargePerComponent(components.size()),
      mc_moves_probabilities(systemProbabilities),
      mc_moves_statistics(),
      reactions(),
      tmmc(),
      averageEnergies(numberOfBlocks, 1, framework.has_value() ? 1 : 0, components.size()),
      averageLoadings(numberOfBlocks, components.size()),
      averageEnthalpiesOfAdsorption(numberOfBlocks, components.size()),
      averagePartialMolarProperties(numberOfBlocks, components.size()),
      averageTemperature(numberOfBlocks),
      averageTranslationalTemperature(numberOfBlocks),
      averageRotationalTemperature(numberOfBlocks),
      averagePressure(numberOfBlocks),
      averageSimulationBox(numberOfBlocks),
      interpolationGrids(forceField.pseudoAtoms.size() + 1, std::nullopt),
      componentEnergyBiasEnabled(components.size(), std::nullopt),
      energyBiasGrids(components.size(), std::nullopt)
{
  // What a system built in code (the Python interface, the tests) can get wrong and the input reader checks for
  // a file. A temperature of zero made beta infinite; the molecule counts were indexed per component whatever
  // their number (none given, the default of the Python interface, read past the end of an empty vector); and an
  // atom of a pseudo-atom the force field does not have indexed past its tables.
  if (!isFiniteValue(T) || !(T > 0.0))
  {
    throw std::runtime_error(std::format("[System]: the temperature ({} K) must be positive and finite\n", T));
  }
  if (this->initialNumberOfMolecules.empty()) this->initialNumberOfMolecules.assign(components.size(), 0uz);
  // (more counts than components are left as they are: only the first of them are read)
  if (this->initialNumberOfMolecules.size() < components.size())
  {
    throw std::runtime_error(std::format(
        "[System]: {} initial numbers of molecules for {} components (one per component, or none)\n",
        this->initialNumberOfMolecules.size(), components.size()));
  }
  auto checkTypes = [&](std::span<const Atom> atoms, std::string_view owner)
  {
    for (const Atom& atom : atoms)
    {
      if (static_cast<std::size_t>(atom.type) >= forceField.pseudoAtoms.size())
      {
        throw std::runtime_error(std::format(
            "[System]: an atom of {} has pseudo-atom type {}, but the force field has {} pseudo-atoms\n", owner,
            static_cast<std::size_t>(atom.type), forceField.pseudoAtoms.size()));
      }
    }
  };
  for (std::size_t compIdx = 0; compIdx < components.size(); ++compIdx)
  {
    checkTypes(components[compIdx].atoms, std::format("component '{}'", components[compIdx].name));
    componentEnergyBiasEnabled[compIdx] = components[compIdx].useEnergyBias;
  }
  if (framework.has_value())
  {
    checkTypes(framework->definedAtoms, "the framework");
    checkTypes(framework->unitCellAtoms, "the framework");
    checkTypes(framework->atoms, "the framework");
  }

  input_pressureTensorDiagonal = double3(input_pressure, input_pressure, input_pressure);
  setContainsTheFractionalMolecules(true);
  pressureTensorDiagonal = double3(pressure, pressure, pressure);

  // Temperature-dependent potentials (Feynman-Hibbs) require the external temperature;
  // recompute the derived constants, shifts, and tail-corrections with the system temperature.
  if (forceField.temperature != T)
  {
    forceField.temperature = T;
    forceField.preComputeDerivedParameters();
    forceField.preComputePotentialShift();
    forceField.preComputeTailCorrection();
  }

  if (box.has_value())
  {
    simulationBox = box.value();
  }

  // Merge the (deprecated) system-level move probabilities into the components first: everything below
  // inspects the per-component probabilities to decide which components are swappable, which need
  // fractional molecules, and which dUdlambda groups exist.
  rescaleMoveProbabilities();
  removeRedundantMoves();
  determineSwappableComponents();
  determineFractionalComponents();
  assignDUdlambdaGroups();
  validateBondDipoles();
  rescaleMolarFractions();
  computeNumberOfPseudoAtoms();
  computeTailCorrectionCounts();

  createFrameworks();
  if (framework.has_value())
  {
    simulationBox = framework->simulationBox.scaled(framework->numberOfUnitCells);
  }
  referenceSimulationBox = simulationBox;

  // 'CutOffCoulomb': "auto" is half the shortest box edge. Apply it before the reciprocal mesh is
  // built: a fixed short cutoff in a large cell makes the Fourier sum the expensive part of every
  // energy evaluation, including the initial chain growth.
  forceField.hasPermanentDipoles = hasBondDipoles();
  forceField.initializeAutomaticCutOff(simulationBox);
  forceField.initializeEwaldParameters(simulationBox);
  assignFrameworkPseudoAtoms();
  // In a cell narrower than twice the cutoff a flexible framework interacts with the periodic images of its own atoms
  // (and each atom with its own images) that the construction-time minimum-image pair list leaves out
  if (framework.has_value() && !framework->rigid)
  {
    framework->regenerateVanDerWaalsImageList(forceField, simulationBox, forceField.cutOffFrameworkVDW,
                                              spanOfFrameworkAtoms());
  }
  checkPairAndGroupDistances();

  CoulombicFourierEnergySingleIon = Interactions::computeEwaldFourierEnergySingleIon(
      eik_x, eik_y, eik_z, eik_xy, forceField, simulationBox, double3(0.0, 0.0, 0.0), 1.0);

  precomputeTotalRigidEnergy();

  translationalCenterOfMassConstraint = 0;
  translationalDegreesOfFreedom = 0;
  rotationalDegreesOfFreedom = 0;
  if (framework && framework->hasMobileAtoms())
  {
    if (framework->isMixed())
    {
      translationalDegreesOfFreedom += 3 * framework->flexibleAtomCount + 3 * framework->numberOfRigidGroups();
      for (const FrameworkGroup& group : framework->groups)
      {
        if (group.isRigidBody()) rotationalDegreesOfFreedom += group.rotationalDegreesOfFreedom;
      }
    }
    else
    {
      translationalDegreesOfFreedom += 3 * numberOfFrameworkAtoms;
    }
  }

  if (mbxOptions.enabled)
  {
    if (!mbxOptions.settingsPath || mbxOptions.settingsPath->empty())
      throw std::invalid_argument("UseMBX requires MBXSettingsFile");
    if (mbxOptions.forMinimization && mbx.useGPUPME)
      throw std::invalid_argument(
          "MBXUseGPUPME is a Monte Carlo electrostatics option and is unsupported in minimization");
    configureMBX(*mbxOptions.settingsPath);
    validateBondDipoles();
    if (mbxOptions.forMinimization)
      validateMBXMinimization();
    else
      validateMBX();
  }

  // Before anything is placed: a molecule refused inside a pocket has to know where the pockets are, and the
  // initial configuration is grown through the same refusal as every move after it.
  computeAutomaticBlockingPockets();

  // The CBMC growth plans carry temperature-dependent constants (the frozen base-coupling estimates);
  // prepare them for the system temperature before the first grow.
  prepareGrowthPlans();

  createInitialMolecules(initialpositions);
  initializeFixedLambdaFractionalMolecules();
  computeTailCorrectionCounts();

  // Build the per-component ideal-gas conformation reservoirs used to seed CBMC growth. Done after the
  // initial molecules are placed so their placement keeps using the cold-start seed (unchanged initial
  // geometry); the reservoir is only consulted by the production Monte-Carlo moves.
  if (computeZeroLoadingHeatOfAdsorption)
  {
    if (numberOfMolecules() != 0)
    {
      throw std::runtime_error(
          "[System]: ComputeZeroLoadingHeatOfAdsorption requires zero initial guest molecules");
    }
    if (mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
        mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0)
    {
      throw std::runtime_error(
          "[System]: ComputeZeroLoadingHeatOfAdsorption currently requires a fixed simulation volume");
    }
    bool hasWidomComponent = false;
    for (const Component& component : components)
    {
      if (component.mc_moves_probabilities.getProbability(Move::Types::Widom) <= 0.0) continue;
      hasWidomComponent = true;
      if (!component.rigid)
      {
        throw std::runtime_error(
            "[System]: ComputeZeroLoadingHeatOfAdsorption currently requires rigid Widom components");
      }
    }
    if (!hasWidomComponent)
    {
      throw std::runtime_error(
          "[System]: ComputeZeroLoadingHeatOfAdsorption requires a positive WidomProbability");
    }
  }

  buildConformationReservoirs();

  // Build the recoil-growth openness reference. After the reservoirs so the reference grows of ring or
  // semi-flexible components warm-start from them, and before any production move can grow with recoil:
  // every recoil grow measures its trial directions against these conformations. Initial molecule
  // creation (above) is safe without them -- it always grows with CBMC.
  buildRecoilReferenceConformations();

  equationOfState = EquationOfState(EquationOfState::Type::PengRobinson, EquationOfState::MixingRules::VanDerWaals, T,
                                    P.value_or(0.0), simulationBox, heliumVoidFraction, components);
  // the excess molecules are those of this box: they scale with the volume where it fluctuates
  averageLoadings.excessReferenceVolume = simulationBox.volume;

  averageEnthalpiesOfAdsorption.resize(swappableComponents.size());
  averagePartialMolarProperties.resize(swappableComponents.size());
}

void System::createFrameworks()
{
  netChargeFramework = 0.0;
  if (framework.has_value())
  {
    const std::vector<Atom>& atoms = framework->atoms;
    for (const Atom& atom : atoms)
    {
      atomData.push_back(atom);
      atomDynamics.push_back(AtomDynamics{});
      electricPotential.push_back(0.0);
      electricField.push_back(double3(0.0, 0.0, 0.0));
      electricFieldNew.push_back(double3(0.0, 0.0, 0.0));
    }
    numberOfFrameworkAtoms += atoms.size();
    // Lab-fixed prefix for Ewald: all atoms when fully rigid, Fixed groups when mixed, else none.
    numberOfRigidFrameworkAtoms += framework->numberOfFixedAtoms();
    netChargeFramework += framework->netCharge;
    netCharge += framework->netCharge;
  }
  resetAtomTags();
}

void System::assignFrameworkPseudoAtoms()
{
  for (auto& pseudoAtom : forceField.pseudoAtoms) pseudoAtom.framework = false;
  if (framework.has_value())
  {
    for (const Atom& atom : framework->atoms) forceField.pseudoAtoms[atom.type].framework = true;
  }
  forceField.preComputeCutOffDependentParameters();

  if (forceField.cutOffFrameworkVDW == forceField.cutOffMoleculeVDW) return;
  for (const Component& component : components)
  {
    for (const auto& [atom, mass] : component.definedAtoms)
    {
      if (forceField.pseudoAtoms[atom.type].framework)
      {
        throw std::runtime_error(std::format(
            "System: pseudo atom '{}' is in the framework and in component '{}', and the framework and molecule "
            "cut-offs differ ({} and {} Angstrom); the shift, switching and tail correction of its pairs would be "
            "those of one cut-off for both. Give the framework atoms a type of their own or use one cut-off\n",
            forceField.pseudoAtoms[atom.type].name, component.name, forceField.cutOffFrameworkVDW,
            forceField.cutOffMoleculeVDW));
      }
    }
  }
}

void System::rebuildForFramework(const Framework& newFramework, const SimulationBox& newSimulationBox)
{
  const std::size_t previousTranslationalFrameworkDof =
      (framework.has_value() && framework->hasMobileAtoms())
          ? (framework->isMixed() ? 3 * framework->flexibleAtomCount + 3 * framework->numberOfRigidGroups()
                                  : 3 * numberOfFrameworkAtoms)
          : 0;
  std::size_t previousRotationalFrameworkDof = 0;
  if (framework.has_value() && framework->isMixed())
  {
    for (const FrameworkGroup& group : framework->groups)
    {
      if (group.isRigidBody()) previousRotationalFrameworkDof += group.rotationalDegreesOfFreedom;
    }
  }
  const std::size_t previousFrameworkAtoms = numberOfFrameworkAtoms;

  // Detach any guest-molecule storage (the suffix after the framework prefix) so it can be re-appended once
  // the new framework atoms are in place. For a framework-only system these are empty.
  const auto moleculeOffset = static_cast<std::vector<Atom>::difference_type>(previousFrameworkAtoms);
  std::vector<Atom> moleculeAtoms(atomData.begin() + moleculeOffset, atomData.end());
  std::vector<AtomDynamics> moleculeDynamics(atomDynamics.begin() + moleculeOffset, atomDynamics.end());

  framework = newFramework;
  validateBondDipoles();
  simulationBox = newSimulationBox;
  referenceSimulationBox = newSimulationBox;

  const std::vector<Atom>& frameworkAtoms = framework->atoms;
  numberOfFrameworkAtoms = frameworkAtoms.size();
  numberOfRigidFrameworkAtoms = framework->numberOfFixedAtoms();

  // Rebuild the per-atom storage as [new framework atoms] ++ [preserved molecule atoms]; the field/potential
  // buffers are reset to the new size (they are recomputed on the next energy/field evaluation).
  atomData.assign(frameworkAtoms.begin(), frameworkAtoms.end());
  atomData.insert(atomData.end(), moleculeAtoms.begin(), moleculeAtoms.end());
  atomDynamics.assign(frameworkAtoms.size(), AtomDynamics{});
  atomDynamics.insert(atomDynamics.end(), moleculeDynamics.begin(), moleculeDynamics.end());
  electricPotential.assign(atomData.size(), 0.0);
  electricField.assign(atomData.size(), double3(0.0, 0.0, 0.0));
  electricFieldNew.assign(atomData.size(), double3(0.0, 0.0, 0.0));
  resetAtomTags();

  // Swap the old framework net-charge contribution for the new one (adsorbate contribution is unchanged).
  netCharge -= netChargeFramework;
  netChargeFramework = framework->netCharge;
  netCharge += netChargeFramework;

  // Adjust framework degrees of freedom for the replacement host.
  translationalDegreesOfFreedom -= previousTranslationalFrameworkDof;
  rotationalDegreesOfFreedom -= previousRotationalFrameworkDof;
  if (framework->hasMobileAtoms())
  {
    if (framework->isMixed())
    {
      translationalDegreesOfFreedom += 3 * framework->flexibleAtomCount + 3 * framework->numberOfRigidGroups();
      for (const FrameworkGroup& group : framework->groups)
      {
        if (group.isRigidBody()) rotationalDegreesOfFreedom += group.rotationalDegreesOfFreedom;
      }
    }
    else
    {
      translationalDegreesOfFreedom += 3 * numberOfFrameworkAtoms;
    }
  }

  // Note: pseudo-atom counts intentionally track only component (guest) atoms, matching the constructor which
  // computes them before the framework atoms are appended; the preserved guest counts stay valid, so framework
  // atoms are not (re)counted here.

  forceField.hasPermanentDipoles = hasBondDipoles();
  forceField.initializeAutomaticCutOff(simulationBox);
  forceField.initializeEwaldParameters(simulationBox);
  assignFrameworkPseudoAtoms();
  // as the constructor: in a cell narrower than twice the cutoff a flexible framework interacts with the periodic
  // images of its own atoms, which the minimum-image pair list of its construction leaves out
  if (framework.has_value() && !framework->rigid)
  {
    framework->regenerateVanDerWaalsImageList(forceField, simulationBox, forceField.cutOffFrameworkVDW,
                                              spanOfFrameworkAtoms());
  }
  CoulombicFourierEnergySingleIon = Interactions::computeEwaldFourierEnergySingleIon(
      eik_x, eik_y, eik_z, eik_xy, forceField, simulationBox, double3(0.0, 0.0, 0.0), 1.0);

  // What was derived from the old framework goes with it: the states of its rigid groups, the cell lists (caches,
  // rebuilt on the next query), the interpolation grids (those of the old cell; without them the framework is
  // evaluated atom by atom) and the centre-of-mass constraint of the new degrees of freedom.
  initializeFrameworkGroupData();
  invalidateCellList();
  invalidateFrameworkCellList();
  std::ranges::fill(interpolationGrids, std::nullopt);
  updateCenterOfMassConstraint();

  precomputeTotalRigidEnergy();
  if (usesMBX()) refreshMBXFrameworkEnergy();
}

std::vector<bool> System::swappableFromMoves() const
{
  std::vector<bool> swappable(components.size(), false);
  // A component whose molecule count a move of another component changes is swappable even when it
  // carries no swap probability itself: the satellites of a group swap, the partner of a pair swap (the
  // move may be configured on one ion of the pair only) and the targets of an identity change. Its count
  // then fluctuates (enthalpy and partial molar properties), and its mole fraction is normalized together
  // with the others (the pair fugacity product and the identity-change fugacity ratio use it).
  auto markSwappable = [&](std::size_t targetComponentId)
  {
    if (targetComponentId < components.size()) swappable[targetComponentId] = true;
  };
  for (const Component& component : components)
  {
    if (component.mc_moves_probabilities.getProbability(Move::Types::GroupSwap) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GroupSwapCBMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GroupSwapCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GroupSwapCBCFCMC) > 0.0)
    {
      for (std::size_t satelliteComponentId : component.groupComponentIds) markSwappable(satelliteComponentId);
    }
    if (component.pairComponentId.has_value() &&
        (component.mc_moves_probabilities.getProbability(Move::Types::PairSwap) > 0.0 ||
         component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCBMC) > 0.0 ||
         component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCFCMC) > 0.0 ||
         component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCBCFCMC) > 0.0))
    {
      markSwappable(component.pairComponentId.value());
    }
    if (component.mc_moves_probabilities.getProbability(Move::Types::IdentityChangeCBMC) > 0.0)
    {
      for (std::size_t targetComponentId : component.identityChanges) markSwappable(targetComponentId);
    }
    if (component.mc_moves_probabilities.getProbability(Move::Types::GibbsIdentityChangeCBMC) > 0.0)
    {
      for (std::size_t targetComponentId : component.gibbsIdentityChanges) markSwappable(targetComponentId);
    }
  }

  for (std::size_t componentId{0}; const Component& component : components)
  {
    if (component.mc_moves_probabilities.getProbability(Move::Types::Swap) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::SwapCBMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::SwapMultiTrialCBMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCBMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::PairSwap) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCBCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GroupSwap) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GroupSwapCBMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GroupSwapCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GroupSwapCBCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::SwapCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::SwapCBCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::IdentityChangeCBMC) > 0.0)
    {
      swappable[componentId] = true;
    }

    if (component.mc_moves_probabilities.getProbability(Move::Types::GibbsSwapCBMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GibbsSwapMultiTrialCBMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GibbsSwapCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GibbsSwapCBCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GibbsConventionalCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GibbsConventionalCBCFCMC) > 0.0 ||
        component.mc_moves_probabilities.getProbability(Move::Types::GibbsIdentityChangeCBMC) > 0.0)
    {
      swappable[componentId] = true;
    }

    ++componentId;
  }
  return swappable;
}

void System::determineSwappableComponents()
{
  const std::vector<bool> swappable = swappableFromMoves();
  for (std::size_t componentId{0}; Component& component : components)
  {
    if (swappable[componentId]) component.swappable = true;

    if (component.swappable)
    {
      swappableComponents.push_back(componentId);
    }

    ++componentId;
  }
}

std::optional<std::string> System::staleMoveSetupReason() const
{
  // What the constructor derives from the move tables (the system moves joined into the tables of the components,
  // the swappable components with their normalized mole fractions, the equation of state over them, the sizes of
  // the enthalpy and partial-molar averages) is not derived again when a table is changed afterwards: the tables
  // of a system built in code or from Python are live objects. A change that the derived state does not hold is
  // refused where the system is taken into a run, rather than run with half of it.
  const auto hasMoves = [](const Component& component)
  { return std::ranges::any_of(component.mc_moves_probabilities.probabilities, [](double p) { return p > 0.0; }); };
  const bool anyComponentMoves = std::ranges::any_of(components, hasMoves);
  for (std::size_t move = 0; move != static_cast<std::size_t>(Move::Types::Count); ++move)
  {
    const double probability = mc_moves_probabilities.probabilities[move];
    // A move the system table does not have is looked for in the tables of the components when it is one of the whole
    // system. The moves are drawn from the tables of the components, and what the system does for such a move (whether
    // the framework follows the volume, whether the averages are those of a constant pressure) is decided from its
    // own table: a volume move that a component was given went on without any of it. A move of a component is its
    // own, and is not told from one that was joined into its table.
    if (!(probability > 0.0))
    {
      if (!isMoveOfTheSystem(static_cast<Move::Types>(move))) continue;
      for (const Component& component : components)
      {
        if (!(component.mc_moves_probabilities.probabilities[move] > 0.0)) continue;
        return std::format(
            "component '{}' has a probability for the move '{}', which is one of the whole system, and the system has "
            "none: give the probability to the system when it is constructed",
            component.name, Move::moveNames[move]);
      }
      continue;
    }
    for (const Component& component : components)
    {
      if (anyComponentMoves && !hasMoves(component)) continue;
      if (component.mc_moves_probabilities.probabilities[move] != probability)
      {
        return std::format(
            "the probability of a move of the system (move {}) was changed after the system was constructed: the "
            "moves of a system are drawn through the tables of its components, which were filled when it was "
            "constructed; give the probabilities to the constructor",
            move);
      }
    }
  }
  // A component without a move of its own is left out of the draw where another one has some
  // ('rescaleMoveProbabilities'): with a move of the system in its table it is drawn as often as the others, and makes
  // that move every time.
  const auto hasOwnMoves = [](const Component& component)
  {
    for (std::size_t move = 0; move != static_cast<std::size_t>(Move::Types::Count); ++move)
    {
      if (component.mc_moves_probabilities.probabilities[move] > 0.0 &&
          !isMoveOfTheSystem(static_cast<Move::Types>(move)))
        return true;
    }
    return false;
  };
  if (std::ranges::any_of(components, hasOwnMoves))
  {
    for (const Component& component : components)
    {
      if (!hasMoves(component) || hasOwnMoves(component)) continue;
      return std::format(
          "component '{}' has no move of its own, and was given a move of the whole system: the moves of the system "
          "would be made more often than its probabilities say; give these to the system only",
          component.name);
    }
  }
  const std::vector<bool> swappable = swappableFromMoves();
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    if (swappable[componentId] && !components[componentId].swappable)
    {
      return std::format(
          "a move that inserts or deletes molecules of component {} ('{}') was switched on after the system was "
          "constructed: the mole fractions, the equation of state and the averages of the system were set up "
          "without it; give the probabilities of the component before the system is constructed",
          componentId, components[componentId].name);
    }
  }
  return std::nullopt;
}

// determine the required number of fractional molecules

void System::rescaleMoveProbabilities()
{
  // The moves of the system (volume, hybrid MC, parallel tempering, reactions) are drawn through the tables of the
  // components: a step picks a component that has moves and then a move from its table. They are joined into the
  // tables of the components that have moves of their own. Joined into every table, a component without moves
  // (fixed extra-framework ions) became one "with moves": it was picked as often as a mobile one and then made a
  // system move every time, which multiplied the frequency of the system moves. Only when no component has a move
  // of its own do the system moves go into every table, so that they are drawn at all.
  const auto hasMoves = [](const Component& component)
  { return std::ranges::any_of(component.mc_moves_probabilities.probabilities, [](double p) { return p > 0.0; }); };
  const bool anyComponentMoves = std::ranges::any_of(components, hasMoves);
  for (Component& component : components)
  {
    if (anyComponentMoves && !hasMoves(component)) continue;
    component.mc_moves_probabilities.join(mc_moves_probabilities);
  }
}

void System::removeRedundantMoves()
{
  for (Component& component : components)
  {
    component.mc_moves_probabilities.removeRedundantMoves();
  }
}

void System::optimizeMCMoves()
{
  mc_moves_statistics.optimizeMCMoves();
  for (Component& component : components)
  {
    component.mc_moves_statistics.optimizeMCMoves();

    // Adapt the internal CBMC / ring-closure Monte-Carlo step sizes (per bead) towards their target
    // acceptance ratios.
    for (CBMC::InternalMoveStatistics& cbmcStatistics : component.cbmcMoveStatistics)
    {
      cbmcStatistics.optimize();
    }
  }
}

std::vector<std::optional<double>> System::imposedLogFugacities(std::span<const Component> components, double beta)
{
  // ln(beta f) of each component that has a chemical potential, f = kT exp(mu / kT). A pair-swap salt is one
  // species: its moves take the product f_A f_B, so both ions carry sqrt(f_A f_B), the mean of the chemical
  // potentials given for them.
  const std::vector<std::optional<std::size_t>> pairDriverOf = pairSwapDriverOf(components);
  std::vector<std::optional<double>> logFugacity(components.size());
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (components[i].chemicalPotential.has_value()) logFugacity[i] = beta * components[i].chemicalPotential.value();
  }
  for (std::size_t partner = 0; partner < components.size(); ++partner)
  {
    if (!pairDriverOf[partner].has_value()) continue;
    const std::size_t driver = pairDriverOf[partner].value();
    std::optional<double> salt{};
    if (logFugacity[driver].has_value() && logFugacity[partner].has_value())
    {
      salt = 0.5 * (logFugacity[driver].value() + logFugacity[partner].value());
    }
    else if (logFugacity[driver].has_value())
    {
      salt = logFugacity[driver];
    }
    else if (logFugacity[partner].has_value())
    {
      salt = logFugacity[partner];
    }
    logFugacity[driver] = salt;
    logFugacity[partner] = salt;
  }
  return logFugacity;
}

double System::imposeChemicalPotentials(std::vector<Component>& components, double temperature)
{
  const double beta = 1.0 / (Units::KB * temperature);
  const std::vector<std::optional<std::size_t>> pairDriverOf = pairSwapDriverOf(components);
  const std::vector<std::optional<double>> logFugacity = imposedLogFugacities(components, beta);

  // relative to the largest one, so that a strongly negative chemical potential does not underflow every
  // exp(mu / kT) to zero and leave 0 / 0 mole fractions (started from the first one that is given, not from minus
  // infinity: the kits are compiled with -ffast-math)
  std::optional<double> largest{};
  for (const std::optional<double>& value : logFugacity)
  {
    if (value.has_value() && (!largest.has_value() || value.value() > largest.value())) largest = value;
  }
  if (!largest.has_value()) return 0.0;

  // the reservoir is the ideal-gas mixture of these fugacities, P = sum_i f_i and y_i = f_i / P, over the
  // components the system normalizes its mole fractions over: a salt counts once (its partner ion takes the
  // fraction of the driver). Counted twice, the system's normalization doubled the fugacity of each ion.
  double relativeFugacitySum = 0.0;
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (!logFugacity[i].has_value()) continue;
    components[i].molFraction = std::exp(logFugacity[i].value() - largest.value());
    components[i].fugacityCoefficient = 1.0;
    if (!pairDriverOf[i].has_value()) relativeFugacitySum += components[i].molFraction;
  }
  if (!(relativeFugacitySum > 0.0)) return 0.0;
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (logFugacity[i].has_value()) components[i].molFraction /= relativeFugacitySum;
  }
  return Units::KB * temperature * std::exp(largest.value()) * relativeFugacitySum;
}

void System::rescaleMolarFractions()
{
  const std::vector<std::optional<std::size_t>> pairDriverOf = pairSwapDriverOf(components);
  auto normalizes = [&](std::size_t componentId)
  { return components[componentId].swappable && !pairDriverOf[componentId].has_value(); };

  double totalMolfraction = 0.0;
  double numberOfSwappableComponents = 0.0;
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    if (normalizes(componentId))
    {
      totalMolfraction += components[componentId].molFraction;
      numberOfSwappableComponents += 1.0;
    }
  }

  if (totalMolfraction > 0.0)
  {
    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      if (normalizes(componentId)) components[componentId].molFraction /= totalMolfraction;
    }
  }
  else if (numberOfSwappableComponents > 0.0)
  {
    // no mole fractions given: the swappable components share the gas phase equally (dividing the zero
    // fractions by the count, as was done, left them zero, which made every insertion prefactor beta f V
    // vanish and every deletion divide by zero)
    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      if (normalizes(componentId)) components[componentId].molFraction = 1.0 / numberOfSwappableComponents;
    }
  }

  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    if (pairDriverOf[componentId].has_value())
    {
      components[componentId].molFraction = components[pairDriverOf[componentId].value()].molFraction;
    }
  }
}

void System::computeNumberOfPseudoAtoms()
{
  for (std::size_t i = 0; i != components.size(); ++i)
  {
    std::fill(numberOfPseudoAtoms[i].begin(), numberOfPseudoAtoms[i].end(), 0);
  }
  std::fill(totalNumberOfPseudoAtoms.begin(), totalNumberOfPseudoAtoms.end(), 0);

  // molecule atoms only: 'atomData' also holds the framework atoms once the frameworks are created (the
  // per-component counts are indexed by the adsorbate component id, and the totals are adsorbate totals)
  for (const Atom& atom : spanOfMoleculeAtoms())
  {
    std::size_t componentId = static_cast<std::size_t>(atom.componentId);
    std::size_t type = static_cast<std::size_t>(atom.type);
    numberOfPseudoAtoms[componentId][type] += 1;
    totalNumberOfPseudoAtoms[type] += 1;
  }
}

void System::computeTailCorrectionCounts()
{
  std::size_t numberOfPseudoAtomTypes = forceField.pseudoAtoms.size();

  effectiveNumberOfPseudoAtomsVDW.assign(numberOfPseudoAtomTypes, 0.0);
  for (std::size_t group = 0; group < maximumNumberOfDUDlambdaGroups; ++group)
  {
    fractionalPseudoAtomCountsPerGroup[group].assign(numberOfPseudoAtomTypes, 0.0);
  }

  for (const Atom& atom : spanOfMoleculeAtoms())
  {
    std::size_t type = static_cast<std::size_t>(atom.type);
    effectiveNumberOfPseudoAtomsVDW[type] += atom.scalingVDW;
    if (atom.groupId != 0)
    {
      fractionalPseudoAtomCountsPerGroup[static_cast<std::size_t>(atom.groupId) - 1][type] += 1.0;
    }
  }

  // the net charge is scaling-dependent in the same way (a fractional molecule counts with its scaled charge)
  computeNetCharge();
}

double System::scaledNetCharge(std::span<const Atom> atoms)
{
  double charge = 0.0;
  for (const Atom& atom : atoms)
  {
    charge += atom.scalingCoulomb * atom.charge;
  }
  return charge;
}

void System::computeNetCharge()
{
  netChargePerComponent.assign(components.size(), 0.0);
  for (const Atom& atom : spanOfMoleculeAtoms())
  {
    netChargePerComponent[static_cast<std::size_t>(atom.componentId)] += atom.scalingCoulomb * atom.charge;
  }
  netChargeAdsorbates = std::accumulate(netChargePerComponent.begin(), netChargePerComponent.end(), 0.0);
  netCharge = netChargeFramework + netChargeAdsorbates;
}

void System::addAtomToTailCorrectionCounts(const Atom& atom)
{
  std::size_t type = static_cast<std::size_t>(atom.type);
  effectiveNumberOfPseudoAtomsVDW[type] += atom.scalingVDW;
  if (atom.groupId != 0)
  {
    fractionalPseudoAtomCountsPerGroup[static_cast<std::size_t>(atom.groupId) - 1][type] += 1.0;
  }
}

void System::removeAtomFromTailCorrectionCounts(const Atom& atom)
{
  std::size_t type = static_cast<std::size_t>(atom.type);
  effectiveNumberOfPseudoAtomsVDW[type] -= atom.scalingVDW;
  if (atom.groupId != 0)
  {
    fractionalPseudoAtomCountsPerGroup[static_cast<std::size_t>(atom.groupId) - 1][type] -= 1.0;
  }
}

void System::sampleProperties(std::size_t systemId, std::size_t currentBlock, std::size_t currentCycle,
                              bool kineticEnergiesFromRunningEnergies, bool excessPressureIsCurrent)
{
  std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  double w = weight();

  averageSimulationBox.addSample(currentBlock, simulationBox, w);

  double translationalKineticEnergy =
      kineticEnergiesFromRunningEnergies
          ? runningEnergies.translationalKineticEnergy
          : Integrators::computeTranslationalKineticEnergy(
                moleculeData, spanOfMoleculeAtoms(), spanOfMoleculeDynamics(), components, framework,
                spanOfFrameworkAtoms(), spanOfFrameworkDynamics(), &forceField, spanOfGroupData(),
                spanOfFrameworkGroupData());
  // an empty (MuVT) or single-molecule system with a constrained centre of mass has no translational degrees
  // of freedom left; report 0 K rather than 0/0
  const std::size_t effectiveTranslationalDegreesOfFreedom =
      translationalDegreesOfFreedom - std::min(translationalDegreesOfFreedom, translationalCenterOfMassConstraint);
  double translationalTemperature =
      effectiveTranslationalDegreesOfFreedom > 0
          ? 2.0 * translationalKineticEnergy / (Units::KB * static_cast<double>(effectiveTranslationalDegreesOfFreedom))
          : 0.0;
  averageTranslationalTemperature.addSample(currentBlock, translationalTemperature, w);

  double rotationalKineticEnergy =
      kineticEnergiesFromRunningEnergies
          ? runningEnergies.rotationalKineticEnergy
          : Integrators::computeRotationalKineticEnergy(moleculeData, components, spanOfGroupData(), framework,
                                                        spanOfFrameworkGroupData());
  double rotationalTemperature =
      rotationalDegreesOfFreedom > 0
          ? 2.0 * rotationalKineticEnergy / (Units::KB * static_cast<double>(rotationalDegreesOfFreedom))
          : 0.0;
  averageRotationalTemperature.addSample(currentBlock, rotationalTemperature, w);

  const std::size_t overallDegreesOfFreedom = effectiveTranslationalDegreesOfFreedom + rotationalDegreesOfFreedom;
  double overallTemperature = overallDegreesOfFreedom > 0
                                  ? 2.0 * (translationalKineticEnergy + rotationalKineticEnergy) /
                                        (Units::KB * static_cast<double>(overallDegreesOfFreedom))
                                  : 0.0;
  averageTemperature.addSample(currentBlock, overallTemperature, w);

  // The molecules of the sampled state: the integer molecules, and the fractional molecules of a parallel reaction
  // that are whole at the end of its lambda path that is sampled ('parallelReactionEndpointWeight'). Their energy
  // is in the running energies: counted by the integer molecules alone, the loadings, the enthalpies of adsorption
  // and the partial molar properties were those of nu molecules fewer than the energy they were paired with.
  const std::vector<std::size_t> sampledMoleculesPerComponent = numberOfSampledMoleculesPerComponent();
  loadings = LoadingData(components.size(), sampledMoleculesPerComponent, simulationBox);
  averageLoadings.addSample(currentBlock, loadings, w);

  // in an isobaric open ensemble (muPT) the volume fluctuates with N: the enthalpy is U + P V
  const bool isobaric = thermobarostat.has_value() ||
                        mc_moves_probabilities.getProbability(Move::Types::VolumeChange) > 0.0 ||
                        mc_moves_probabilities.getProbability(Move::Types::AnisotropicVolumeChange) > 0.0;
  // the potential energy of adsorption: the energy of the molecules in the box less that of the isolated molecules
  double adsorptionPotentialEnergy = runningEnergies.potentialEnergy();
  // A finite-cutoff charge method gives every molecule an energy of its own in the box (its self term and excluded
  // pairs), which the ideal-gas molecule of the reservoir has as well: it is no energy of adsorption, and left in it
  // shifted the enthalpy of adsorption by that energy, an ideal gas included. Taken off for the molecules of one
  // conformation, where it is the same for every molecule ('logIsolatedChargeWeightOfRigidComponent').
  if (forceField.usesRealSpaceChargeCorrections())
  {
    for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
    {
      if (sampledMoleculesPerComponent[componentId] == 0) continue;
      adsorptionPotentialEnergy += static_cast<double>(sampledMoleculesPerComponent[componentId]) *
                                   logIsolatedChargeWeightOfRigidComponent(componentId) / beta;
    }
  }
  // (the pressure term of the weight the box is sampled with: see 'pressureEnthalpyTerm')
  const double enthalpy = adsorptionPotentialEnergy + (isobaric ? pressureEnthalpyTerm() : 0.0);
  EnthalpyOfAdsorptionTerms enthalpyTerms =
      EnthalpyOfAdsorptionTerms(swappableComponents, sampledMoleculesPerComponent, enthalpy, temperature);
  averageEnthalpiesOfAdsorption.addSample(currentBlock, enthalpyTerms, w);

  PartialMolarPropertiesTerms partialMolarTerms =
      PartialMolarPropertiesTerms(swappableComponents, sampledMoleculesPerComponent, adsorptionPotentialEnergy,
                                  simulationBox.volume);
  averagePartialMolarProperties.variableVolume = isobaric;
  averagePartialMolarProperties.addSample(currentBlock, partialMolarTerms, w);

  // the mobile framework points count with the molecules (an empty flexible framework reported only its virial)
  // (A fractional molecule at a pinned lambda is a particle of the state point as well: it moves, its centre of
  // mass is scaled with the box and the barostat counts its kinetic energy. Left out here, the sampled pressure
  // was k_B T / V per such molecule below the pressure the barostat holds.)
  const double currentIdealPressure = sampledIdealPressure();

  // The excess pressure tensor is that of the configuration it was computed for. The drivers compute it every few
  // cycles; sampled every cycle, a tensor up to nine cycles old was paired with the ideal-gas pressure and the
  // weight of the present configuration, which the average over a varying weight (CFCMC) or a varying number of
  // molecules does not survive. It is sampled when the driver says it is current.
  if (excessPressureIsCurrent && hasMolecularPressure())
  {
    averagePressure.addSample(currentBlock, currentIdealPressure, currentExcessPressureTensor, w,
                              mbx.currentIsotropicExcessPressure);
  }

  // The two weights of a sample of a lambda histogram (see 'sampleHistogram') with 'ownSlots' fractional molecules on
  // that lambda: whether the other fractional molecules are decoupled, and all of them, each without the factor V
  // that a volume move gives to every slot of another lambda. With two components on a lambda of their own at constant
  // pressure, <1 / V> was that of a box with one molecule more, and the fugacities (N + 1) / (N + 2) of their value.
  // (A pinned molecule belongs to the state point, 'fractionalSlotVolumeWeight' does not count it. The slots of the
  // other box of a Gibbs ensemble are not known here.)
  const double decoupled = decoupledWeight(nullptr);
  const auto lambdaWeights = [&](const Component& component, const PropertyLambdaProbabilityHistogram& histogram,
                                 std::size_t ownSlots)
  {
    const bool pinned = component.fixedLambdaBin.has_value() && &component.fixedLambdaHistogram() == &histogram;
    const double volumeWeight = fractionalSlotVolumeWeight(pinned ? 0uz : ownSlots);
    return std::pair{decoupledWeight(&histogram) * volumeWeight, decoupled * volumeWeight};
  };

  for (std::size_t componentId{0}; Component& component : components)
  {
    double componentDensity =
        static_cast<double>(sampledMoleculesPerComponent[componentId]) / simulationBox.volume;
    // The density of the fugacity identity, taken where every fractional molecule is decoupled and without the
    // factor 1 / V of 'weight' (the identities are those of the ensemble the volume moves sample, with a factor V
    // for the fractional slot). Where the component is exchanged, beta f = <N / V> P(0) / P(1). Where its number
    // of molecules is fixed the path adds a molecule to N of them, and beta f = (N + 1) <1 / V> P(0) / P(1): with
    // N / V an ideal gas of one molecule at constant pressure reported half its pressure, and an empty box none.
    const double lambdaDensity =
        (usesGCLambda(componentId) && numberOfMoleculesIsFixed(componentId))
            ? static_cast<double>(sampledMoleculesPerComponent[componentId] + 1uz) / simulationBox.volume
            : componentDensity;
    // (zero for the Ewald summation; for a flexible molecule the average over its ideal-gas conformations, which
    // was left out: its excess chemical potential kept the self term and the excluded pairs of its charges)
    const double isolatedMoleculeEnergy = isolatedChargeFreeEnergy(componentId);

    // BET can use an optimized coupling grid without enabling TMMC.
    const bool customGrid = !tmmc.lambdaGrid.empty() && componentId == tmmcComponent();
    if (customGrid && component.lambdaGC.physicalLambda != tmmc.lambdaGrid)
    {
      component.lambdaGC.physicalLambda = tmmc.lambdaGrid;
      component.lambdaGC.vdwOnlyGrid = vdwOnlyProbe(forceField, component);
    }
    if (!customGrid) component.lambdaGC.physicalLambda.clear();
    const double lambda = customGrid
                              ? tmmc.coupling(component.lambdaGC.currentBin, component.lambdaGC.delta)
                              : component.lambdaGC.lambdaValue();
    double dudlambda = currentDUdlambda(lambda, component.lambdaGC.dUdlambdaGroupId);
    // (active per component: only the fractional molecules of the serial Gibbs swaps follow the flag of the box)
    component.lambdaGC.isolatedMoleculeEnergy = isolatedMoleculeEnergy;
    const bool ownsSlot = usesGCLambda(componentId) && gcFractionalMoleculeIsActive(componentId);
    const auto [othersGC, allGC] = lambdaWeights(component, component.lambdaGC, ownsSlot ? 1uz : 0uz);
    component.lambdaGC.sampleHistogram(currentBlock, lambdaDensity, dudlambda,
                                       gcFractionalMoleculeIsActive(componentId), othersGC, allGC,
                                       decoupledMoleculesOutsidePockets({component.lambdaGC.dUdlambdaGroupId}));

    if (component.usesGibbsConventionalCFCMC())
    {
      const double gibbsLambda = component.lambdaGibbs.lambdaValue();
      const double gibbsDudlambda = currentDUdlambda(gibbsLambda, component.lambdaGibbs.dUdlambdaGroupId);
      component.lambdaGibbs.isolatedMoleculeEnergy = isolatedMoleculeEnergy;
      const auto [others, all] = lambdaWeights(component, component.lambdaGibbs, 1uz);
      component.lambdaGibbs.sampleHistogram(currentBlock, componentDensity, gibbsDudlambda, true, others, all,
                                            decoupledMoleculesOutsidePockets({component.lambdaGibbs.dUdlambdaGroupId}));
    }

    // the pair and group fractional molecules are box-local: they do not follow the serial Gibbs flag of the box
    // The lambda path of a pair or a group inserts all of its species, and its free energy is the sum of their
    // excess chemical potentials: it has no ideal-gas partner in the density of the driving species alone (the
    // partners' k_B T ln rho were missing), and so no total chemical potential or fugacity of one species. Sampled
    // without a density, the histogram reports the excess term of the group only.
    constexpr double noSingleSpeciesDensity = 0.0;
    auto groupReference = [&](Move::Types move)
    {
      double energy = 0.0;
      for (std::size_t member = 0; member < components.size(); ++member)
      {
        const auto count = groupSwapFractionalSubSlotRange(member, componentId, move).second;
        if (count) energy += static_cast<double>(count) * isolatedChargeFreeEnergy(member);
      }
      return energy;
    };
    constexpr std::size_t pairSlots = 2;
    auto groupSlots = [&](Move::Types move)
    {
      std::size_t slots = 0;
      for (std::size_t member = 0; member < components.size(); ++member)
        slots += groupSwapFractionalSubSlotRange(member, componentId, move).second;
      return slots;
    };
    if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCFCMC))
    {
      const double pairLambda = component.lambdaPairSwap.lambdaValue();
      component.lambdaPairSwap.isolatedMoleculeEnergy =
          isolatedMoleculeEnergy + isolatedChargeFreeEnergy(component.pairComponentId.value());
      const auto [others, all] = lambdaWeights(component, component.lambdaPairSwap, pairSlots);
      component.lambdaPairSwap.sampleHistogram(
          currentBlock, noSingleSpeciesDensity, currentDUdlambda(pairLambda, component.lambdaPairSwap.dUdlambdaGroupId),
          true, others, all, decoupledMoleculesOutsidePockets({component.lambdaPairSwap.dUdlambdaGroupId}));
    }

    if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCBCFCMC))
    {
      const double pairLambda = component.lambdaPairSwapCB.lambdaValue();
      component.lambdaPairSwapCB.isolatedMoleculeEnergy =
          isolatedMoleculeEnergy + isolatedChargeFreeEnergy(component.pairComponentId.value());
      const auto [others, all] = lambdaWeights(component, component.lambdaPairSwapCB, pairSlots);
      component.lambdaPairSwapCB.sampleHistogram(
          currentBlock, noSingleSpeciesDensity, currentDUdlambda(pairLambda, component.lambdaPairSwapCB.dUdlambdaGroupId),
          true, others, all, decoupledMoleculesOutsidePockets({component.lambdaPairSwapCB.dUdlambdaGroupId}));
    }

    if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCFCMC))
    {
      const double groupLambda = component.lambdaGroupSwap.lambdaValue();
      component.lambdaGroupSwap.isolatedMoleculeEnergy = groupReference(Move::Types::GroupSwapCFCMC);
      const auto [others, all] =
          lambdaWeights(component, component.lambdaGroupSwap, groupSlots(Move::Types::GroupSwapCFCMC));
      component.lambdaGroupSwap.sampleHistogram(
          currentBlock, noSingleSpeciesDensity, currentDUdlambda(groupLambda, component.lambdaGroupSwap.dUdlambdaGroupId),
          true, others, all, decoupledMoleculesOutsidePockets({component.lambdaGroupSwap.dUdlambdaGroupId}));
    }

    if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCBCFCMC))
    {
      const double groupLambda = component.lambdaGroupSwapCB.lambdaValue();
      component.lambdaGroupSwapCB.isolatedMoleculeEnergy = groupReference(Move::Types::GroupSwapCBCFCMC);
      const auto [others, all] =
          lambdaWeights(component, component.lambdaGroupSwapCB, groupSlots(Move::Types::GroupSwapCBCFCMC));
      component.lambdaGroupSwapCB.sampleHistogram(
          currentBlock, noSingleSpeciesDensity, currentDUdlambda(groupLambda, component.lambdaGroupSwapCB.dUdlambdaGroupId),
          true, others, all, decoupledMoleculesOutsidePockets({component.lambdaGroupSwapCB.dUdlambdaGroupId}));
    }

    ++componentId;
  }

  reactionLambdaSampleProductionHistograms(currentBlock);

  updateSamplePDBMovie(systemId, currentCycle);

  if (writeLammpsData.has_value())
  {
    writeLammpsData->update(systemId, currentCycle, components, atomData, atomTags, atomDynamics, moleculeData,
                            spanOfGroupData(), spanOfFrameworkGroupData(), simulationBox, forceField,
                            numberOfIntegerMoleculesPerComponent, framework, &polymerLinks);
  }

  // (with the fractional molecules of a parallel reaction that are whole in the sampled state)
  std::vector<Atom> structureAtomStorage;
  const std::span<const Atom> structureAtoms = sampledMoleculeAtoms(structureAtomStorage);

  if (propertyConventionalRadialDistributionFunction.has_value())
  {
    propertyConventionalRadialDistributionFunction->sample(simulationBox, spanOfFrameworkAtoms(), structureAtoms,
                                                           currentCycle, currentBlock, w);
  }

  // Force-based RDF is not sampled here. Monte Carlo calls sampleForceBasedRDFWithFullGradients()
  // (full U, including intramolecular). Molecular dynamics reuses integrator forces via
  // sampleForceBasedRDFFromCurrentGradients().

  if (propertyMoleculeProperties.has_value())
  {
    propertyMoleculeProperties->sample(components, numberOfMoleculesPerComponent, structureAtoms, currentCycle,
                                       currentBlock, w);
  }

  if (propertyMoleculeShape.has_value())
  {
    propertyMoleculeShape->sample(components, numberOfMoleculesPerComponent, structureAtoms, currentCycle,
                                 currentBlock, w);
  }

  if (propertyMoleculeBackbone.has_value())
  {
    propertyMoleculeBackbone->sample(components, numberOfMoleculesPerComponent, structureAtoms, currentCycle,
                                    currentBlock, w);
  }

  if (averageEnergyHistogram.has_value())
  {
    averageEnergyHistogram->addSample(
        currentBlock, currentCycle,
        {runningEnergies.potentialEnergy(), runningEnergies.VanDerWaalsEnergy(), runningEnergies.CoulombEnergy(),
         runningEnergies.polarization},
        w);
  }

  if (averageNumberOfMoleculesHistogram.has_value())
  {
    averageNumberOfMoleculesHistogram->addSample(currentBlock, currentCycle, sampledMoleculesPerComponent, w);
  }

  if (propertyMSD.has_value())
  {
    propertyMSD->addSample(currentCycle, moleculeData, simulationBox.cell);
  }

  if (propertyVACF.has_value())
  {
    propertyVACF->addSample(currentCycle, moleculeData);
  }

  if (propertyEndToEndACF.has_value())
  {
    propertyEndToEndACF->addSample(currentCycle, moleculeData, spanOfMoleculeAtoms());
  }

  if (propertyDensityGrid.has_value())
  {
    propertyDensityGrid->sample(framework, simulationBox, structureAtoms, currentCycle, w);
  }

  std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();

  mc_moves_cputime.propertySampling += (t2 - t1);
}

void System::samplePropertiesEvolution(std::size_t absoluteCurrentCycle)
{
  if (propertyNumberOfMoleculesEvolution.has_value())
  {
    propertyNumberOfMoleculesEvolution->addSample(absoluteCurrentCycle, numberOfIntegerMoleculesPerComponent);
  }
  if (propertyVolumeEvolution.has_value())
  {
    propertyVolumeEvolution->addSample(absoluteCurrentCycle, simulationBox.volume);
  }
  if (propertyConservedEnergyEvolution.has_value())
  {
    propertyConservedEnergyEvolution->addSample(absoluteCurrentCycle, runningEnergies);
  }
}

void System::resetConservedEnergyBookkeeping()
{
  conservedEnergy = runningEnergies.conservedEnergy();
  referenceEnergy = conservedEnergy;
  polymerRampWork = 0.0;
  polymerReactionJumps = 0.0;
  polymerRampWasActive = polymerLinks.activated && polymerLinks.rampsActive();
}

void System::accountConservedEnergy()
{
  const double previous = conservedEnergy;
  conservedEnergy = runningEnergies.conservedEnergy();

  // a ramp changes lambda between the force evaluation of the previous step and that of this one, so the
  // step that ends a ramp (rampsActive() already false) still changes the Hamiltonian
  const bool ramping = polymerLinks.activated && polymerLinks.rampsActive();
  if (ramping || polymerRampWasActive)
  {
    const double work = conservedEnergy - previous;
    polymerRampWork += work;
    referenceEnergy += work;
  }
  polymerRampWasActive = ramping;

  // relative to the reference; a reference of zero (an empty start, no molecules and no kinetic energy) takes the
  // scale of the conserved energy, and there is no drift while both are zero (it was 0 / 0)
  const double scale = referenceEnergy != 0.0 ? std::abs(referenceEnergy) : std::abs(conservedEnergy);
  if (scale > 0.0) accumulatedDrift += std::abs(conservedEnergy - referenceEnergy) / scale;
}

void System::accountTopologyChange()
{
  const double previous = conservedEnergy;
  conservedEnergy = runningEnergies.conservedEnergy();
  const double jump = conservedEnergy - previous;
  polymerRampWork += jump;
  polymerReactionJumps += jump;
  referenceEnergy += jump;
  polymerRampWasActive = true;
}

EwaldStructureFactor& System::frameworkFieldEik()
{
  // With the full guest field, the trial gather adds everything outside the fixed sum,
  // including the mobile framework. Otherwise use the host sum saved by the last full evaluation.
  auto* cache = mobileFieldCache();
  if (!cache) return fixedFrameworkStoredEik;
  if (cache->empty())
  {
    auto sites = Interactions::BondDipoles::mobileSites(*framework, simulationBox, spanOfFrameworkAtoms());
    sites.append_range(framework->bondDipoles);
    Interactions::precomputeEwaldFourierRigid(eik_x, eik_y, eik_z, eik_xy, *cache, forceField, simulationBox,
                                              spanOfFrameworkAtoms(), sites);
  }
  return *cache;
}

void System::precomputeTotalRigidEnergy() noexcept
{
  mobileFrameworkFieldEik.clear();
  Interactions::precomputeEwaldFourierRigid(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, forceField,
                                            simulationBox, spanOfRigidFrameworkAtoms(),
                                            framework ? std::span<const BondDipoleSite>(framework->bondDipoles)
                                                      : std::span<const BondDipoleSite>{});
}

double System::largestPairOrGroupDistance() const noexcept
{
  const auto has = [](const Component& component, std::initializer_list<Move::Types> moves)
  {
    return std::ranges::any_of(
        moves, [&](Move::Types move) { return component.mc_moves_probabilities.getProbability(move) > 0.0; });
  };
  double largest = 0.0;
  for (const Component& component : components)
  {
    if (component.maximumPairDistance.has_value() &&
        has(component, {Move::Types::PairSwap, Move::Types::PairSwapCBMC, Move::Types::PairSwapCFCMC,
                        Move::Types::PairSwapCBCFCMC}))
    {
      largest = std::max(largest, component.maximumPairDistance.value());
    }
    if (component.maximumGroupDistance.has_value() &&
        has(component, {Move::Types::GroupSwap, Move::Types::GroupSwapCBMC, Move::Types::GroupSwapCFCMC,
                        Move::Types::GroupSwapCBCFCMC}))
    {
      largest = std::max(largest, component.maximumGroupDistance.value());
    }
  }
  return largest;
}

void System::checkPairAndGroupDistances() const
{
  const auto has = [](const Component& component, std::initializer_list<Move::Types> moves)
  {
    return std::ranges::any_of(
        moves, [&](Move::Types move) { return component.mc_moves_probabilities.getProbability(move) > 0.0; });
  };
  const double3 widths = simulationBox.perpendicularWidths();
  const double smallestWidth = std::min({widths.x, widths.y, widths.z});

  for (const Component& component : components)
  {
    if (component.maximumPairDistance.has_value() &&
        has(component, {Move::Types::PairSwap, Move::Types::PairSwapCBMC, Move::Types::PairSwapCFCMC,
                        Move::Types::PairSwapCBCFCMC}) &&
        !pairSphereFitsBox(component.maximumPairDistance.value()))
    {
      throw std::runtime_error(std::format(
          "[System]: the maximum pair distance {} of component '{}' exceeds half the smallest perpendicular width "
          "{} of the box; the pair sphere would overlap its own periodic images\n",
          component.maximumPairDistance.value(), component.name, smallestWidth));
    }
    if (component.maximumGroupDistance.has_value() &&
        has(component, {Move::Types::GroupSwap, Move::Types::GroupSwapCBMC, Move::Types::GroupSwapCFCMC,
                        Move::Types::GroupSwapCBCFCMC}) &&
        !pairSphereFitsBox(component.maximumGroupDistance.value()))
    {
      throw std::runtime_error(std::format(
          "[System]: the maximum group distance {} of component '{}' exceeds half the smallest perpendicular width "
          "{} of the box; the group sphere would overlap its own periodic images\n",
          component.maximumGroupDistance.value(), component.name, smallestWidth));
    }
  }
}

double System::minimumImageCutOff() const
{
  // The capture radii of the cross-link bonds and of the polymerization count as cut-offs: a partner is looked for
  // within them with the image that rounding the fractional separation gives, which is the nearest only up to half
  // the smallest perpendicular width, and the bond that is then made is evaluated with that same image. With the
  // van der Waals cut-offs automatic, or shorter than the capture radius, a skewed box narrower than twice the
  // radius passed, and partners across it were not found.
  double captureRadius = 0.0;
  for (const CrossLinkBondType& bondType : crossLinks.bondTypes)
    captureRadius = std::max(captureRadius, bondType.captureRadius);
  for (const auto& rule : polymerLinks.scheme.rules)
    if (rule.reactants.size() > 1uz) captureRadius = std::max(captureRadius, rule.captureRadius);
  return std::max(
      {forceField.cutOffMoleculeVDWAutomatic ? 0.0 : forceField.cutOffMoleculeVDW,
       framework.has_value() && !forceField.cutOffFrameworkVDWAutomatic ? forceField.cutOffFrameworkVDW : 0.0,
       (forceField.useCharge || forceField.phastMutualPolarization) && !forceField.cutOffCoulombAutomatic
           ? forceField.cutOffCoulomb
           : 0.0,
       captureRadius,
       // (the cut-offs of MBX are those of its settings; the volume move holds its trial boxes to them)
       usesMBX() ? mbx.engine.largestCutOff(mbx.settings) : 0.0});
}

void System::checkMinimumImageCutOffs() const
{
  // The coordinate container of an isolated cluster supplies no periodic images to MBX.
  if (components.empty() || mbx.minimizationCluster) return;

  const double cutOff = minimumImageCutOff();
  const double3 widths = simulationBox.perpendicularWidths();
  if (std::min({widths.x, widths.y, widths.z}) >= 2.0 * cutOff) return;

  std::string remedy = "use a larger box";
  if (framework.has_value())
  {
    const int3 cells = framework->simulationBox.smallestNumberOfUnitCellsForMinimumImagesConvention(cutOff);
    remedy = std::format("use at least [{}, {}, {}] for 'NumberOfUnitCells', or \"auto\"", std::max(cells.x, std::int32_t{1}),
                         std::max(cells.y, std::int32_t{1}), std::max(cells.z, std::int32_t{1}));
  }
  throw std::runtime_error(std::format(
      "[System]: the perpendicular widths {:.5f} {:.5f} {:.5f} of the cell are not all at least twice the cut-off "
      "(or capture radius) {:.5f}; the energies would miss the periodic images within the cut-off (minimum-image convention), {}\n",
      widths.x, widths.y, widths.z, cutOff, remedy));
}

void System::validatePHASTConfiguration(bool requireMonteCarloMoves, std::string_view prefix) const
{
  if (!forceField.phastMBD && !forceField.phastMutualPolarization) return;
  const auto& ff = forceField;
  if (usesMBX() || uffHost || ff.computePolarization || (ff.phastMutualPolarization && !framework) ||
      (framework && framework->hasMobileAtoms()) || hasExternalField || propertyRadialDistributionFunction ||
      !crossLinks.empty() || !polymerLinks.empty() || !reactions.list.empty())
    throw std::runtime_error(
        std::format("{}: PHAST requires one fixed-cell MC or EnergyEvaluation system without MBX, mobile framework, "
                    "direct polarization, force RDF, external fields or reactions. Mutual induction needs a host",
                    prefix));
  if (ff.omitInterInteractions)
    throw std::runtime_error(std::format("{}: PHAST does not support OmitInterInteractions", prefix));
  if (ff.phastGPU) Interactions::requirePHASTGPU();
  if (ff.phastMBD)
  {
    if (!(ff.phastMBDDamping > 0.0 && isFiniteValue(ff.phastMBDDamping)))
      throw std::runtime_error(std::format("{}: PHASTMBDDamping must be finite and positive", prefix));
    if (ff.truncationMethod != ForceField::TruncationMethod::Truncated ||
        std::ranges::find(ff.tailCorrections, true) != ff.tailCorrections.end() ||
        std::ranges::find(ff.shiftPotentials, true) != ff.shiftPotentials.end())
      throw std::runtime_error(
          std::format("{}: PHASTMBD needs unshifted truncated PHAST pairs, no tails, interactions enabled and mutual "
                      "or no induction",
                      prefix));
    std::set<std::size_t> types;
    for (const auto& atom : spanOfFrameworkAtoms()) types.insert(atom.type);
    for (const auto& c : components)
      for (const auto& atom : c.atoms) types.insert(atom.type);
    for (const auto& atom : spanOfMoleculeAtoms()) types.insert(atom.type);
    for (auto i : types)
      for (auto j : types)
        if (i >= ff.numberOfPseudoAtoms || j >= ff.numberOfPseudoAtoms || ff(i, j).type != VDWParameters::Type::PHAST ||
            !(ff(i, j).parameters.z > 0.0))
          throw std::runtime_error(std::format("{}: PHASTMBD requires PHAST pairs with positive C6", prefix));
  }
  for (const auto& atom : spanOfFrameworkAtoms())
    if (atom.type >= ff.pseudoAtoms.size() || !(ff.pseudoAtoms[atom.type].polarizability > 0.0) ||
        !isFiniteValue(ff.pseudoAtoms[atom.type].polarizability))
      throw std::runtime_error(std::format("{}: PHAST needs positive framework polarizabilities", prefix));
  for (const Component& c : components)
  {
    if (c.atoms.size() != 1 || c.atoms[0].charge != 0.0 || c.hasFractionalMolecule || c.fixedLambdaBin.has_value() ||
        c.atoms[0].type >= ff.pseudoAtoms.size() || !(ff.pseudoAtoms[c.atoms[0].type].polarizability > 0.0) ||
        !isFiniteValue(ff.pseudoAtoms[c.atoms[0].type].polarizability))
      throw std::runtime_error(std::format("{}: PHAST requires neutral polarizable atoms", prefix));
  }
  if (!requireMonteCarloMoves) return;
  for (std::size_t j = 0; j < Move::moveNames.size(); ++j)
  {
    const auto move = static_cast<Move::Types>(j);
    if (move == Move::Types::Translation || move == Move::Types::Swap) continue;
    const bool enabledOnComponent = std::ranges::any_of(
        components, [move](const Component& c) { return c.mc_moves_probabilities.getProbability(move) > 0.0; });
    if (mc_moves_probabilities.getProbability(move) > 0.0 || enabledOnComponent)
      throw std::runtime_error(
          std::format("{}: PHAST does not support '{}'. "
                      "Use TranslationProbability and SwapConventionalProbability",
                      prefix, Move::moveNames[j]));
  }
}

void System::refreshStoredEwaldStructureFactors()
{
  if (forceField.computePolarization)
  {
    // the stored electric field of the molecules goes with the structure factors
    computeTotalEnergies();
    return;
  }
  if (fixedFrameworkStoredEik.empty()) precomputeTotalRigidEnergy();
  Interactions::computeEwaldFourierEnergy(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, forceField,
                                          simulationBox, components, numberOfMoleculesPerComponent,
                                          spanOfMoleculeAtoms(), netChargeFramework, framework,
                                          spanOfFrameworkAtoms());
}

void System::reconcileDegreesOfFreedom()
{
  std::size_t translational{};
  std::size_t rotational{};
  if (framework && framework->hasMobileAtoms())
  {
    if (framework->isMixed())
    {
      translational += 3 * framework->flexibleAtomCount + 3 * framework->numberOfRigidGroups();
      for (const FrameworkGroup& group : framework->groups)
      {
        if (group.isRigidBody()) rotational += group.rotationalDegreesOfFreedom;
      }
    }
    else
    {
      translational += 3 * numberOfFrameworkAtoms;
    }
  }
  for (const Molecule& molecule : moleculeData)
  {
    translational += components[molecule.componentId].translationalDegreesOfFreedom;
    rotational += components[molecule.componentId].rotationalDegreesOfFreedom;
  }
  if (translational == translationalDegreesOfFreedom && rotational == rotationalDegreesOfFreedom) return;

  translationalDegreesOfFreedom = translational;
  rotationalDegreesOfFreedom = rotational;
  updateCenterOfMassConstraint();
}

void System::requireSupportedDerivativeTerms(std::string_view what) const
{
  // The derivative evaluation and the force constants have no term for an external field, and neither the bonded
  // terms of the bonds between molecules nor the removal of the non-bonded pairs those bonds exclude. The
  // minimization driver and the elastic constants refuse such a system; the normal modes and the force constants
  // of the phonons are public as well and took it as it came: modes of a system without the field, or with two
  // bonded atoms at their bond length under their full non-bonded repulsion.
  if (hasExternalField)
  {
    throw std::runtime_error(std::format(
        "{}: an external field is not supported: the derivative evaluation has no external-field term", what));
  }
  if (!crossLinks.empty() || !polymerLinks.empty())
  {
    throw std::runtime_error(std::format(
        "{}: bonds between molecules (cross-links or polymer bonds) are not supported: the derivative evaluation "
        "has no link bonded terms or link exclusions",
        what));
  }
}

void System::requireSupportedMinimizationConstraints() const
{
  // A FIXED term between flexible atoms has no energy, gradient or Hessian: the dynamics holds it as a constraint
  // (SHAKE/RATTLE), and the minimizer, the normal modes and the elastic constants, which move every flexible atom
  // freely, would pull the bond apart and count it as a mode of zero frequency.
  // Only the terms that the dynamics does hold were refused ('distanceConstraints': the FIXED bonds and
  // Urey-Bradley distances, and the bends between two FIXED bonds). The terms the dynamics refuses itself
  // ('unsupportedDynamicsConstraints': a FIXED torsion or improper torsion, a FIXED or RIGID bend with an arm that
  // is no FIXED bond, a FIXED term between a rigid group and an atom outside it) have no energy either and are
  // held by nothing here, and went through: the minimum, the modes and the moduli were those of a molecule
  // without the term. Both lists leave out the terms inside one rigid group, which the rigid body holds.
  // The test was made by the minimization driver alone. The normal modes, the elastic constants, the Born tensors
  // and the force constants of the phonons can be called without it, and took such a system as it came: they make
  // the test themselves now, through this function.
  for (const Component& component : components)
  {
    if (!component.distanceConstraints.empty() || !component.unsupportedDynamicsConstraints.empty())
    {
      std::string list;
      for (const std::string& item : component.unsupportedDynamicsConstraints) list += std::format("  - {}\n", item);
      throw std::runtime_error(std::format(
          "Minimization: component '{}' has FIXED bonds, Urey-Bradley distances, torsions or FIXED/RIGID bends "
          "outside a rigid group, which the minimization does not hold; use stiff potentials for these terms, or "
          "make the atoms one rigid group\n{}",
          component.name, list));
    }
  }
  // The same for a framework that is not rigid, for every kind of term that has a FIXED or RIGID type: the
  // torsions, the improper torsions and the Urey-Bradley distances were not looked at. A term inside one fixed or
  // rigid group is held by the frame or the body (the framework does not list such terms itself); one between two
  // rigid groups, or between a rigid and a fixed group, is held by nothing.
  if (framework.has_value() && !framework->rigid)
  {
    const auto& potentials = framework->intraMolecularPotentials;
    const auto unheld = [&](const auto& terms, const auto& isConstraint)
    {
      return std::ranges::any_of(
          terms, [&](const auto& term)
          { return isConstraint(term.type) && !framework->isInsideFixedOrRigidGroup(term.identifiers); });
    };
    const auto fixedTorsion = [](TorsionType type) { return type == TorsionType::Fixed; };
    if (unheld(potentials.bonds, [](BondType type) { return type == BondType::Fixed; }) ||
        unheld(potentials.ureyBradleys, [](UreyBradleyType type) { return type == UreyBradleyType::Fixed; }) ||
        unheld(potentials.bends, [](BendType type) { return type == BendType::Fixed || type == BendType::Rigid; }) ||
        unheld(potentials.torsions, fixedTorsion) || unheld(potentials.improperTorsions, fixedTorsion))
    {
      throw std::runtime_error(
          "Minimization: the flexible framework has FIXED bonds, Urey-Bradley distances, torsions or FIXED/RIGID "
          "bends outside a fixed or rigid group, which the minimization does not hold; use stiff potentials for "
          "these terms, or make the atoms a rigid group\n");
    }
  }
}

// Whether a flexible framework has a term that nothing holds while its atoms move.
//
// A flexible framework is integrated atom by atom without SHAKE/RATTLE: a FIXED bond or a FIXED/RIGID bend that
// moves one of its flexible atoms has no energy and no force, and its atoms drifted apart (inside a rigid group or
// between lab-fixed atoms such a term is held by the group or the frame, and is no concern).
// Two things were missed. Only the bonds and the bends were looked at: a FIXED torsion, improper torsion or
// Urey-Bradley distance has no energy and no force either. And a term was taken to be held unless it touches a
// flexible atom: in a mixed framework a term between two rigid groups, or between a rigid and a fixed group, has
// no flexible atom and is held by neither body, each of which moves on its own. A term is held exactly where all
// of its atoms are in one rigid group or all of them are lab-fixed.
static bool hasUnheldConstraint(const Framework& framework)
{
  const auto& potentials = framework.intraMolecularPotentials;
  const auto unheldTerm = [&](const auto& terms, const auto& isConstraint)
  {
    return std::ranges::any_of(
        terms, [&](const auto& term)
        { return isConstraint(term.type) && !framework.isInsideFixedOrRigidGroup(term.identifiers); });
  };
  const auto fixedTorsion = [](TorsionType type) { return type == TorsionType::Fixed; };
  return unheldTerm(potentials.bonds, [](BondType type) { return type == BondType::Fixed; }) ||
         unheldTerm(potentials.ureyBradleys, [](UreyBradleyType type) { return type == UreyBradleyType::Fixed; }) ||
         unheldTerm(potentials.bends,
                    [](BendType type) { return type == BendType::Fixed || type == BendType::Rigid; }) ||
         unheldTerm(potentials.torsions, fixedTorsion) || unheldTerm(potentials.improperTorsions, fixedTorsion);
}

void System::requireSupportedFrameworkDynamicsConstraints() const
{
  if (framework.has_value() && framework->hasMobileAtoms())
  {
    if (hasUnheldConstraint(*framework))
    {
      throw std::runtime_error(
          "[Molecular dynamics]: the flexible framework has FIXED bonds, Urey-Bradley distances, torsions or "
          "FIXED/RIGID bends outside a fixed or rigid group, which the integrator does not hold; use stiff "
          "potentials for these terms, or make the atoms a rigid group\n");
    }
    // In a cell narrower than twice the cutoff the framework pairs are listed at the periodic images inside the
    // cutoff at the starting positions, and the list is not rebuilt as the atoms move: a pair that comes inside the
    // cutoff later has no energy and no force (the energy jumps, the NVE energy drifts).
    if (framework->hasReplicatedNonBondedPairs())
    {
      throw std::runtime_error(
          "[Molecular dynamics]: the cell of the flexible framework is narrower than twice the van der Waals or "
          "Coulomb cutoff; the dynamics needs a cell of at least twice the cutoffs, use more unit cells\n");
    }
  }
}

void System::requireSupportedDynamicsConstraints() const
{
  validateBondDipoles();
  requireSupportedFrameworkDynamicsConstraints();

  bool constrained = false;
  for (const Component& component : components)
  {
    component.requireSupportedDynamicsConstraints();
    constrained = constrained || !component.distanceConstraints.empty();
  }
  if (!constrained) return;
  if (thermobarostat.has_value() && thermobarostat->coupling == BarostatCoupling::Atomic)
  {
    throw std::runtime_error(
        "[Molecular dynamics]: molecules with FIXED (constrained) bonds need 'BarostatCoupling' : \"Molecular\" "
        "(the atomic virial leaves the constraint forces out)\n");
  }
  if (propertyElasticConstantsFluctuation.has_value())
  {
    throw std::runtime_error(
        "[Molecular dynamics]: the stress-fluctuation elastic constants are not available for molecules with FIXED "
        "(constrained) bonds (the atomic stress leaves the constraint forces out)\n");
  }
}

bool System::conservesCenterOfMassMomentum() const noexcept
{
  // the random kicks and the friction of a Langevin thermostat act on every atom on its own
  if (thermostat.has_value() && thermostat->isLangevin()) return false;
  if (hasExternalField) return false;
  if (framework.has_value())
  {
    if (!framework->hasMobileAtoms() || framework->numberOfFixedAtoms() > 0) return false;
    return numberOfFrameworkAtoms + spanOfMoleculeAtoms().size() > 1uz;
  }
  // A single flexible (or semi-flexible) molecule of several atoms conserves its centre-of-mass momentum as well: its
  // translational degrees of freedom are 3 N - 3 (the drift is removed), not 3 N. A single rigid molecule keeps its
  // three, as before.
  if (numberOfMolecules() == 1uz)
  {
    const Molecule& molecule = moleculeData.front();
    return molecule.numberOfAtoms > 1uz && !components[molecule.componentId].rigid;
  }
  return numberOfMolecules() > 1uz;
}

void System::updateCenterOfMassConstraint() noexcept
{
  translationalCenterOfMassConstraint =
      conservesCenterOfMassMomentum() ? std::min<std::size_t>(3, translationalDegreesOfFreedom) : 0;
  if (thermostat.has_value())
  {
    // the molecule counts may have changed since the thermostat was built (Monte Carlo stages, particle exchanges)
    thermostat->refreshDegreesOfFreedom(translationalDegreesOfFreedom, rotationalDegreesOfFreedom,
                                        translationalCenterOfMassConstraint);
  }
}

RunningEnergy System::tailEnergyDifference(std::span<const Atom> added, std::span<const Atom> removed,
                                           std::span<const Atom> priorAdded,
                                           std::span<const Atom> priorRemoved) const noexcept
{
  return Interactions::computeInterMolecularTailEnergyDifferenceAggregated(
             forceField, simulationBox, effectiveNumberOfPseudoAtomsVDW, fractionalPseudoAtomCountsPerGroup, added,
             removed, priorAdded, priorRemoved) +
         Interactions::computeFrameworkMoleculeTailEnergyDifference(forceField, simulationBox, spanOfFrameworkAtoms(),
                                                                    added, removed);
}

RunningEnergy System::computeTailCorrectionEnergies() const noexcept
{
  const std::size_t numberOfPseudoAtomTypes = forceField.numberOfPseudoAtoms;

  // Counts are rebuilt from the atoms rather than taken from the maintained effectiveNumberOfPseudoAtomsVDW so the
  // result is correct regardless of which code path (MC move, MD swap, restart) last changed the configuration.
  std::vector<double> effectiveTypeCounts(numberOfPseudoAtomTypes, 0.0);
  std::array<std::vector<double>, maximumNumberOfDUDlambdaGroups> groupCounts;
  for (std::size_t group = 0; group < maximumNumberOfDUDlambdaGroups; ++group)
  {
    groupCounts[group].assign(numberOfPseudoAtomTypes, 0.0);
  }
  Interactions::updateEffectiveTypeCounts(effectiveTypeCounts, groupCounts, spanOfMoleculeAtoms(), {});

  return Interactions::computeFrameworkMoleculeTailEnergyAggregated(forceField, simulationBox, spanOfFrameworkAtoms(),
                                                                    effectiveTypeCounts, groupCounts) +
         Interactions::computeInterMolecularTailEnergyAggregated(forceField, simulationBox, effectiveTypeCounts,
                                                                 groupCounts);
}

void System::precomputeTotalGradients()
{
  // Include position-independent tail corrections alongside the energies from the gradient pass.
  runningEnergies = Integrators::updateGradients(moleculeData, spanOfMoleculeAtoms(), spanOfMoleculeDynamics(),
                                                 spanOfFrameworkAtoms(), forceField, simulationBox, components, eik_x,
                                                 eik_y, eik_z, eik_xy, trialEik, fixedFrameworkStoredEik,
                                                 interpolationGrids, numberOfMoleculesPerComponent, framework,
                                                 spanOfFrameworkDynamics(), &crossLinks, &polymerLinks) +
                    computeTailCorrectionEnergies();
  // Velocity Verlet's first half-kick uses the rigid-body (and rigid-group) forces/torques, not the
  // per-atom gradients. MD stage entry re-derives group kinematics and would otherwise start with
  // zero COM/orientation gradients and an unphysical first impulse.
  Integrators::updateCenterOfMassAndQuaternionGradients(
      moleculeData, spanOfMoleculeAtoms(), spanOfMoleculeDynamics(), components, spanOfGroupData(), framework,
      spanOfFrameworkDynamics(), spanOfFrameworkGroupData());
}

// The inter-molecular pair sum of a system whose molecules are joined by polymer bonds. The pair sum counts every
// pair of two molecules, the pairs across a polymer bond (1-2 and 1-3: 'PolymerLinkTable::unlisted') included; the
// overlay takes them out again ('Interactions::computePolymerLinkEnergy'). Two bonded atoms at the bond length are
// far above the overlap criterion, though: the sum reported an overlap for every configuration (and stopped short
// of its total), so a hybrid MC trajectory or a volume change of a polymerized system was always refused. The
// overlap is a pair above the criterion that the polymer topology does not exclude.
// The table is of the pairs that were excluded at some point of their history, and a pair that a broken bond has
// given back its full interaction stays in it. That is meant: the overlay supplies the whole energy of such a pair
// (it is in no pair list any more), so nothing is missing from the total, and a trial state with the pair above
// the criterion is refused on that energy as it would be on the flag. What the flag would add is the refusal of
// every evaluation while the two atoms, a bond length apart when their bond breaks, are still within the
// criterion at the end of the ramp: the stall described above, for the moves that would take them apart.
static RunningEnergy interMolecularEnergyWithPolymerLinks(const ForceField& forceField, const SimulationBox& box,
                                                          const MCCellList& cellList,
                                                          std::span<const Atom> moleculeAtoms,
                                                          const PairListExclusions& excluded, bool* overlap) noexcept
{
  if (overlap == nullptr || excluded.empty())
  {
    return Interactions::computeInterMolecularEnergy(forceField, box, cellList, moleculeAtoms, overlap);
  }

  bool pairAboveCriterion = false;
  RunningEnergy energy =
      Interactions::computeInterMolecularEnergy(forceField, box, cellList, moleculeAtoms, &pairAboveCriterion);
  if (!pairAboveCriterion) return energy;

  // the complete sum, and the pairs above the criterion one by one
  energy = Interactions::computeInterMolecularEnergy(forceField, box, cellList, moleculeAtoms, nullptr);
  if (forceField.omitInterInteractions) return energy;
  const double overlapCriteria = forceField.energyOverlapCriteria;
  bool realOverlap = false;
  Interactions::forEachMoleculeMoleculePair<0>(
      forceField, box, cellList, moleculeAtoms,
      [&](std::size_t indexA, std::size_t indexB, const Atom&, const Atom&,
          const Potentials::PairDerivatives<0>& factors, const double3&)
      {
        if (factors.energy > overlapCriteria &&
            !excluded.contains(static_cast<std::uint32_t>(indexA), static_cast<std::uint32_t>(indexB)))
        {
          realOverlap = true;
        }
      },
      [](std::size_t, std::size_t, const Atom&, const Atom&, const Potentials::PairDerivatives<0>&, const double3&) {});
  if (realOverlap) *overlap = true;
  return energy;
}

// The pairs an overlap is not looked for in: those the polymer topology leaves out of the pair lists, and those a
// cross-link takes out of the sum again. The second were not among them: with one cross-link in the system the
// pair it joins, at its bond length, was an overlap in every configuration, and every move that takes the whole
// energy (a volume change, a hybrid MC trajectory, the smart moves of all molecules) was refused.
static PairListExclusions overlapExemptPairs(const PairListExclusions& unlisted, std::size_t numberOfAtoms,
                                             std::span<const std::array<std::uint32_t, 2>> crossLinked)
{
  if (crossLinked.empty()) return unlisted;
  std::vector<std::array<std::uint32_t, 2>> pairs(crossLinked.begin(), crossLinked.end());
  for (std::uint32_t atom = 0; atom + 1 < unlisted.start.size(); ++atom)
  {
    for (std::uint32_t slot = unlisted.start[atom]; slot < unlisted.start[atom + 1]; ++slot)
    {
      if (atom < unlisted.partner[slot]) pairs.push_back({atom, unlisted.partner[slot]});
    }
  }
  return PairListExclusions::fromPairs(numberOfAtoms, pairs);
}

RunningEnergy System::computeTotalEnergies(bool* overlap, std::span<double> mbxEnergyTerms)
{
  if (!mbxEnergyTerms.empty() && (!usesMBX() || mbxEnergyTerms.size() != 7))
    throw std::invalid_argument("MBX energy decomposition requires a configured MBX system and seven terms");
  return usesMBX() ? computeMBXEnergies(overlap, mbxEnergyTerms) : computeClassicalEnergies(overlap);
}

void System::validateBondDipoles() const
{
  forceField.validatePolarization();
  if (forceField.useEwaldGuestPolarization &&
      (!forceField.computePolarization || forceField.omitInterPolarization ||
       forceField.omitInterInteractions || !forceField.useCharge || !forceField.usesEwaldFourier()))
    throw std::runtime_error("UseEwaldGuestPolarization requires ComputePolarization, full Ewald and "
                             "intermolecular interactions and polarization");
  const bool permanentDipoles = hasBondDipoles();
  if (!permanentDipoles && !usesLivePolarization()) return;
  const auto* feature = permanentDipoles ? "BondDipoles" : "Reciprocal polarization";
  if (!forceField.usesEwaldFourier() || usesMBX())
    throw std::runtime_error(std::format("{} requires classical Ewald electrostatics", feature));
  if (framework && framework->hasMobileAtoms() && forceField.omitInterInteractions)
    throw std::runtime_error(std::format("Mobile frameworks with {} require full electrostatics", feature));

  const auto validateMoves = [feature](const MCMoveProbabilities& moves)
  {
    for (std::size_t i = 0; i < moves.probabilities.size(); ++i)
    {
      if (moves.probabilities[i] <= 0.0) continue;
      const auto move = static_cast<Move::Types>(i);
      switch (move)
      {
        case Move::Types::TranslationSmartMC:
        case Move::Types::RotationSmartMC:
        case Move::Types::TranslationRotationSmartMC:
        case Move::Types::TranslationSmartMCAll:
        case Move::Types::RotationSmartMCAll:
        case Move::Types::Translation:
        case Move::Types::RandomTranslation:
        case Move::Types::Rotation:
        case Move::Types::RandomRotation:
        case Move::Types::Swap:
        case Move::Types::GibbsVolume:
        case Move::Types::GibbsSwapCFCMC:
        case Move::Types::GibbsSwapCBCFCMC:
        case Move::Types::GibbsConventionalCFCMC:
        case Move::Types::GibbsConventionalCBCFCMC:
        case Move::Types::ReactionConventionalCFCMC:
        case Move::Types::ReactionConventionalCBCFCMC:
        case Move::Types::ReactionCFCMC:
        case Move::Types::ReactionCBCFCMC:
        case Move::Types::SwapCFCMC:
        case Move::Types::SwapCBCFCMC:
        case Move::Types::WidomCFCMC:
        case Move::Types::WidomCBCFCMC:
        case Move::Types::FractionalReinsertionCBMC:
        case Move::Types::FractionalIdentityExchange:
        case Move::Types::PairSwapCFCMC:
        case Move::Types::PairSwapCBCFCMC:
        case Move::Types::GroupSwapCFCMC:
        case Move::Types::GroupSwapCBCFCMC:
        case Move::Types::SwapCBMC:
        case Move::Types::ReinsertionCBMC:
        case Move::Types::PartialReinsertionCBMC:
        case Move::Types::Reptation:
        case Move::Types::Widom:
        case Move::Types::VolumeChange:
        case Move::Types::AnisotropicVolumeChange:
        case Move::Types::GibbsSwapCBMC:
        case Move::Types::SwapMultiTrialCBMC:
        case Move::Types::ReinsertionMultiTrialCBMC:
        case Move::Types::GibbsSwapMultiTrialCBMC:
        case Move::Types::ReactionCBMC:
        case Move::Types::IdentityChangeCBMC:
        case Move::Types::IdentitySwitchCBMC:
        case Move::Types::GibbsIdentityChangeCBMC:
        case Move::Types::BeadDisplacement:
        case Move::Types::BeadFlip:
        case Move::Types::Crankshaft:
        case Move::Types::Pivot:
        case Move::Types::PivotCBMC:
        case Move::Types::ConcertedRotation:
        case Move::Types::DoubleBridging:
        case Move::Types::IntramolecularDoubleRebridging:
        case Move::Types::ParallelTempering:
        case Move::Types::HybridMC:
          break;
        default:
          throw std::runtime_error(std::format("{} does not support the {} move", feature, Move::moveNames[i]));
      }
    }
  };
  validateMoves(mc_moves_probabilities);
  for (const Component& c : components)
  {
    for (const auto& d : c.bondDipoles)
      if (!d.validFor(c.definedAtoms.size())) throw std::runtime_error("Invalid BondDipoles atom indices or magnitude");
    validateMoves(c.mc_moves_probabilities);
  }
}

RunningEnergy System::bondDipoleRealDifference(std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms,
                                               std::optional<std::span<const Atom>> background,
                                               std::span<double3> newField, std::span<double3> oldField,
                                               std::span<double3> neighborDelta) const
{
  namespace BD = Interactions::BondDipoles;
  const auto live = spanOfMoleculeAtoms();
  const auto environment = background.value_or(live);
  const auto* cells = environment.data() == live.data() && environment.size() == live.size() ? &cellList() : nullptr;
  const bool guestDipoles = !forceField.omitInterInteractions && BD::enabled(components);
  const bool local = guestDipoles && cells && cells->enabled && cells->valid;
  auto& others = BD::realScratch().others;
  auto& sites = BD::realScratch().trialSites;
  others.clear();
  // Locate each stationary dipole by its first endpoint. Widen the search by half the longest
  // bond to find every midpoint in range, even if neither endpoint is inside the cutoff.
  const double reach = forceField.cutOffCoulomb + 0.5 * std::sqrt(maxDipoleBondLengthSquared);
  if (!local && guestDipoles) BD::append(others, components, environment);

  const bool partial = !background && newField.empty() && oldField.empty() && neighborDelta.empty() &&
                       BD::partialDisplacement(newAtoms, oldAtoms) &&
                       newAtoms.size() == components[newAtoms.front().componentId].definedAtoms.size();
  const auto againstEnvironment = [&](std::span<const Atom> atoms, const Atom* displaced,
                                      std::span<double3> field, double sign)
  {
    sites.clear();
    auto& movedCharges = BD::realScratch().movedCharges;
    movedCharges.clear();
    if (partial)
    {
      const auto moved = [&](std::size_t i) { return newAtoms[i].position != oldAtoms[i].position; };
      for (std::size_t i = 0; i < atoms.size(); ++i)
        if (moved(i)) movedCharges.push_back(atoms[i]);
      if (movedCharges.empty()) return RunningEnergy{};
      for (const auto& bond : components[atoms.front().componentId].bondDipoles)
        if (moved(bond.A) || moved(bond.B)) sites.push_back(BD::site(atoms, 0, bond));
    }
    else
      BD::append(sites, components, atoms);
    if (local)
    {
      others.clear();
      // A displaced endpoint may move a midpoint outside the span of the changed charges.
      const auto probes = partial ? std::span<const Atom>(movedCharges) : atoms;
      const double3 centre = probes.front().position;
      double radiusSquared = 0.0;
      for (const Atom& atom : probes) radiusSquared = std::max(radiusSquared, (atom.position - centre).length_squared());
      if (partial)
        for (const auto& d : sites) radiusSquared = std::max(radiusSquared, (d.position - centre).length_squared());
      cells->forEachRecordWithin(simulationBox, centre, reach + std::sqrt(radiusSquared),
                                [&](const MCCellList::Record& entry, const double3&)
                                {
                                  const Molecule& owner = moleculeData[entry.moleculeId];
                                  const auto& index = dipoleIndices[owner.componentId];
                                  for (const auto& d : index.startingAt(entry.atomIndex - owner.atomIndex))
                                    others.push_back(BD::site(environment, owner.atomIndex, d));
                                });
    }
    return BD::real<true>(forceField, simulationBox, spanOfFrameworkAtoms(), atoms, sites, environment, others, nullptr,
                          &frameworkCellList(), cells, {}, frameworkWithBondDipoles(), nullptr, field, {}, 0, displaced,
                          movedCharges, neighborDelta, sign);
  };
  const auto evaluate = [&](std::span<const Atom> atoms, std::span<double3> field, double sign)
  {
    if (atoms.empty()) return RunningEnergy{};
    const auto count = components[atoms.front().componentId].definedAtoms.size();
    RunningEnergy energy{};
    if (!background && atoms.size() > count)
    {
      // Double bridging replaces two chains in place. Exclude the partner from each
      // search so we can use the live cell list even when the tails cross a box face.
      const auto first = atoms.first(count);
      const auto second = atoms.subspan(count);
      if (second.size() != components[second.front().componentId].definedAtoms.size() ||
          !field.empty() || !neighborDelta.empty())
        throw std::invalid_argument("Multi-molecule dipole field trials require an explicit background");
      energy = againstEnvironment(first, &second.front(), {}, sign);
      energy += againstEnvironment(second, &first.front(), {}, sign);
      sites.clear();
      BD::append(sites, components, atoms);
    }
    else
    {
      // A pinned identity change uses a fresh trial id. Exclude the displaced molecule
      // in both orders of the charge-dipole interaction without copying the environment.
      const Atom* displaced = !background && !oldAtoms.empty() && atoms.front().moleculeId != oldAtoms.front().moleculeId
                                  ? &oldAtoms.front() : nullptr;
      energy = againstEnvironment(atoms, displaced, field, sign);
    }
    // Count mutual interactions once, with both partners in the same (old or trial) state.
    if (atoms.size() > count)
      energy += BD::real<false>(forceField, simulationBox, {}, atoms, sites, atoms, sites);
    return energy;
  };
  const RunningEnergy added = evaluate(newAtoms, newField, 1.0);
  return added - evaluate(oldAtoms, oldField, -1.0);
}

RunningEnergy System::computeClassicalEnergies(bool* overlap)
{
  validateMBXComponentDefinitions();
  if (fixedFrameworkStoredEik.empty())
  {
    precomputeTotalRigidEnergy();
  }

  std::span<const Atom> frameworkAtomPositions = spanOfFrameworkAtoms();
  std::span<Atom> moleculeAtomPositions = spanOfMoleculeAtoms();

  // The inter-molecular pair sum walks the cell pairs of the Monte Carlo cell list. The list is rebuilt here
  // (O(N), negligible next to the pair sum) rather than trusted: a full recomputation is also requested after
  // phases that move atoms without maintaining it (integration, restarts, minimization).
  const MCCellList& pairCellList = rebuiltCellList();

  RunningEnergy runningIntraEnergy{};
  std::size_t index = 0;
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (numberOfMoleculesPerComponent[i] > 0)
    {
      std::span<const Molecule> span_molecules = {&moleculeData[index], numberOfMoleculesPerComponent[i]};
      runningIntraEnergy += Interactions::computeIntraMolecularEnergy(
          forceField, simulationBox, components[i].intraMolecularPotentials, span_molecules, spanOfMoleculeAtoms());
    }

    index += numberOfMoleculesPerComponent[i];
  }
  if (framework && framework->hasMobileAtoms())
  {
    runningIntraEnergy += Interactions::computeFrameworkIntraMolecularEnergy(forceField, *framework, simulationBox,
                                                                             frameworkAtomPositions);
  }

  // Cross-links: inter-molecular bonds plus the corrections that turn the linked pairs, already counted
  // by the inter-molecular sums above, into bonded (excluded) pairs.
  runningIntraEnergy += computeCrossLinkEnergy(simulationBox, moleculeAtomPositions);
  if (!polymerLinks.empty())
  {
    runningIntraEnergy += Interactions::computePolymerLinkEnergy(forceField, simulationBox, components,
                                                                 numberOfMoleculesPerComponent, moleculeAtomPositions,
                                                                 polymerLinks, true);
  }

  std::optional<PairListExclusions> withCrossLinks{};
  if (overlap != nullptr && !crossLinks.empty())
  {
    const std::vector<std::array<std::uint32_t, 2>> crossLinked =
        Interactions::crossLinkExcludedPairs(components, numberOfMoleculesPerComponent, crossLinks);
    withCrossLinks = overlapExemptPairs(polymerLinks.unlisted, moleculeAtomPositions.size(), crossLinked);
  }
  const PairListExclusions& overlapExempt = withCrossLinks.has_value() ? withCrossLinks.value() : polymerLinks.unlisted;

  const auto dipoleEnergy = [&](std::span<double3> field)
  {
    if (!hasBondDipoles()) return RunningEnergy{};
    return Interactions::BondDipoles::fullReal(forceField, simulationBox, components, frameworkAtomPositions,
                                               moleculeAtomPositions, nullptr, {}, &frameworkCellList(), &pairCellList,
                                               frameworkWithBondDipoles(), field);
  };
  if (forceField.computePolarization)
  {
    std::span<double3> moleculeElectricField = spanOfMoleculeElectricField();

    std::fill(moleculeElectricField.begin(), moleculeElectricField.end(), double3(0.0, 0.0, 0.0));

    RunningEnergy frameworkMoleculeEnergy = Interactions::computeFrameworkMoleculeElectricField(
        forceField, simulationBox, moleculeElectricField, frameworkAtomPositions, moleculeAtomPositions, overlap);

    // Overlap detection stops the pair kernels with an incomplete field.
    // Reject the trial before attempting the reciprocal field or a mutual solve.
    if (overlap && *overlap) return {};

    // When molecule-molecule polarization is requested, the inter-molecular electric field has to be added
    // to the stored field so that the polarization energy is consistent with the incremental Monte-Carlo moves
    // (which maintain the same field). Otherwise only the framework field contributes and the plain
    // inter-molecular energy is sufficient.
    RunningEnergy intermolecularEnergy;
    if (forceField.omitInterPolarization)
    {
      intermolecularEnergy = interMolecularEnergyWithPolymerLinks(
          forceField, simulationBox, pairCellList, moleculeAtomPositions, overlapExempt, overlap);
    }
    else
    {
      // With bonds between molecules (which the input refuses together with polarization: the field does not exclude
      // the linked pairs) the pair energy and the overlap are those of the bonds' exclusions and overlap exemptions,
      // as without polarization; the field routine knows neither.
      const bool linked = !crossLinks.empty() || !polymerLinks.empty();
      intermolecularEnergy = Interactions::computeInterMolecularElectricField(
          forceField, simulationBox, moleculeElectricField, moleculeAtomPositions, linked ? nullptr : overlap);
      if (linked)
      {
        intermolecularEnergy = interMolecularEnergyWithPolymerLinks(
            forceField, simulationBox, pairCellList, moleculeAtomPositions, overlapExempt, overlap);
      }
    }

    if (overlap && *overlap) return {};
    intermolecularEnergy += dipoleEnergy(moleculeElectricField);
    RunningEnergy tailEnergy = computeTailCorrectionEnergies();

    RunningEnergy ewaldEnergy = Interactions::computeEwaldFourierElectricField(
        eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, forceField, simulationBox,
        moleculeElectricField, components, numberOfMoleculesPerComponent, moleculeAtomPositions, netChargeFramework,
        framework, frameworkAtomPositions, mobileFieldCache());

    RunningEnergy polarizationEnergy = computePolarizationEnergy();

    RunningEnergy externalFieldEnergy;
    Interactions::computeExternalFieldEnergy(hasExternalField, forceField, simulationBox, moleculeAtomPositions,
                                             externalFieldEnergy, externalFieldInterpolationGrid, overlap);

    return frameworkMoleculeEnergy + intermolecularEnergy + tailEnergy + ewaldEnergy + polarizationEnergy +
           runningIntraEnergy + externalFieldEnergy;
  }
  else
  {
    RunningEnergy frameworkMoleculeEnergy = Interactions::computeFrameworkMoleculeEnergy(
        forceField, simulationBox, interpolationGrids, framework, frameworkAtomPositions, moleculeAtomPositions,
        overlap);
    RunningEnergy intermolecularEnergy = interMolecularEnergyWithPolymerLinks(
        forceField, simulationBox, pairCellList, moleculeAtomPositions, overlapExempt, overlap);

    intermolecularEnergy += dipoleEnergy({});

    RunningEnergy tailEnergy = computeTailCorrectionEnergies();

    RunningEnergy ewaldEnergy = Interactions::computeEwaldFourierEnergy(
        eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, forceField, simulationBox, components,
        numberOfMoleculesPerComponent, moleculeAtomPositions, netChargeFramework, framework, frameworkAtomPositions);

    RunningEnergy externalFieldEnergy;
    Interactions::computeExternalFieldEnergy(hasExternalField, forceField, simulationBox, moleculeAtomPositions,
                                             externalFieldEnergy, externalFieldInterpolationGrid, overlap);

    RunningEnergy total = frameworkMoleculeEnergy + intermolecularEnergy + tailEnergy + ewaldEnergy +
                          runningIntraEnergy + externalFieldEnergy;
    if (forceField.phastMutualPolarization)
      total.polarization =
          Interactions::phastInduction(forceField, simulationBox, frameworkAtomPositions, moleculeAtomPositions);
    if (forceField.phastMBD)
      total.phastMBD =
          Interactions::phastDispersion(forceField, simulationBox, frameworkAtomPositions, moleculeAtomPositions);
    return total;
  }
}

RunningEnergy System::computeCrossLinkEnergy(const SimulationBox &box, std::span<const Atom> moleculeAtoms) const
{
  if (crossLinks.empty()) return {};
  return Interactions::computeCrossLinkEnergy(forceField, box, components, numberOfMoleculesPerComponent,
                                              moleculeAtoms, crossLinks);
}

RunningEnergy System::crossLinkEnergyDifference(std::size_t selectedComponent, std::size_t selectedMolecule,
                                                std::span<const Atom> newAtoms, std::span<const Atom> oldAtoms) const
{
  if (crossLinks.empty()) return {};
  return Interactions::computeCrossLinkEnergyDifference(forceField, simulationBox, components,
                                                        numberOfMoleculesPerComponent, spanOfMoleculeAtoms(),
                                                        crossLinks, selectedComponent, selectedMolecule, newAtoms,
                                                        oldAtoms);
}

bool System::crossLinkedMoleculeOverlaps(std::size_t selectedComponent, std::size_t selectedMolecule,
                                         std::span<const Atom> trialAtoms) const
{
  if (crossLinks.empty() || !crossLinks.moleculeIsLinked(selectedComponent, selectedMolecule)) return false;
  return Interactions::crossLinkedMoleculeOverlaps(forceField, simulationBox, components,
                                                   numberOfMoleculesPerComponent, spanOfMoleculeAtoms(), crossLinks,
                                                   selectedComponent, selectedMolecule, trialAtoms);
}

std::vector<std::size_t> System::crossLinkedSiteAtoms(std::size_t selectedComponent, std::size_t selectedMolecule) const
{
  std::vector<std::size_t> atoms{};
  if (crossLinks.empty()) return atoms;
  for (std::size_t id : crossLinks.linksOfMolecule(selectedComponent, selectedMolecule))
  {
    const CrossLink &link = crossLinks.links[id];
    for (const CrossLinkSite &site : {link.a, link.b})
    {
      if (site.componentId == selectedComponent && site.moleculeIndex == selectedMolecule)
      {
        atoms.push_back(site.atomIndex);
      }
    }
  }
  std::ranges::sort(atoms);
  atoms.erase(std::ranges::unique(atoms).begin(), atoms.end());
  return atoms;
}

std::vector<CrossLinkTether> System::crossLinkTethers(std::size_t selectedComponent, std::size_t selectedMolecule) const
{
  if (crossLinks.empty()) return {};
  return Interactions::makeCrossLinkTethers(components, numberOfMoleculesPerComponent, spanOfMoleculeAtoms(),
                                            crossLinks, selectedComponent, selectedMolecule);
}

std::optional<std::vector<std::size_t>> System::crossLinkRegrowthPlacedSet(
    std::size_t selectedComponent, std::size_t selectedMolecule, std::span<const std::size_t> fixedAtoms) const
{
  std::vector<std::size_t> placed = crossLinkedSiteAtoms(selectedComponent, selectedMolecule);
  placed.insert(placed.end(), fixedAtoms.begin(), fixedAtoms.end());
  std::ranges::sort(placed);
  placed.erase(std::ranges::unique(placed).begin(), placed.end());
  if (placed.size() >= components[selectedComponent].atoms.size()) return std::nullopt;
  // The links of the molecule pin its linked sites, and a pinned set can be one no growth plan regrows from (a rigid
  // group or ring between two linked sites, a FIXED bend left unheld by a bridge closure): the plan builder refuses
  // it, and the exception ended the simulation. Whether the set is constructible does not change while the links
  // stand, so refusing the move keeps detailed balance among the moves at the present links. (A plan that can be
  // built is cached by the component and taken by the regrowth.)
  try
  {
    static_cast<void>(components[selectedComponent].growthPlan(placed));
  }
  catch (const std::runtime_error&)
  {
    return std::nullopt;
  }
  return placed;
}

RunningEnergy System::computePolarizationEnergy()
{
  RunningEnergy energy{};

  std::span<const Atom> moleculeAtomPositions = spanOfMoleculeAtoms();
  std::span<double3> moleculeElectricField = spanOfMoleculeElectricField();

  if (forceField.mutualPolarization())
  {
    energy.polarization = Interactions::Polarization::solve(forceField, simulationBox, moleculeAtomPositions,
                                                          moleculeElectricField, components).energy;
    return energy;
  }
  for (std::size_t i = 0; i < moleculeAtomPositions.size(); ++i)
    energy.polarization += Interactions::polarizationEnergy(forceField, moleculeAtomPositions[i], moleculeElectricField[i]);

  return energy;
}

void System::computeTotalElectrostaticPotential()
{
  if (fixedFrameworkStoredEik.empty())
  {
    precomputeTotalRigidEnergy();
  }

  std::span<Atom> frameworkAtomPositions = spanOfFrameworkAtoms();
  std::span<Atom> moleculeAtomPositions = spanOfMoleculeAtoms();
  std::span<double> moleculeElectrostaticPotential = spanOfMoleculeElectrostaticPotential();

  std::fill(moleculeElectrostaticPotential.begin(), moleculeElectrostaticPotential.end(), 0.0);

  Interactions::computeInterMolecularElectrostaticPotential(forceField, simulationBox, moleculeElectrostaticPotential,
                                                            moleculeAtomPositions);

  Interactions::computeFrameworkMoleculeElectrostaticPotential(
      forceField, simulationBox, moleculeElectrostaticPotential, frameworkAtomPositions, moleculeAtomPositions);

  Interactions::computeEwaldFourierElectrostaticPotential(
      eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, moleculeElectrostaticPotential, forceField, simulationBox,
      components, moleculeAtomPositions, netChargeFramework, framework, frameworkAtomPositions);

  // The intramolecular pairs that are not excluded (the 1-4 pairs at their scaling, the 1-5 and further pairs): their
  // real-space part and the correction of their Fourier part, Potentials::intraMolecularCoulomb, are terms of the
  // energy like any other, and its charge derivative is the same pair function at a unit charge (it is bilinear in
  // the two charges). Without them the potential depended on alpha under Ewald and missed the pairs under Wolf.
  if (forceField.useCharge)
  {
    for (const Molecule& molecule : moleculeData)
    {
      const std::span<const Atom> atoms = moleculeAtomPositions.subspan(molecule.atomIndex, molecule.numberOfAtoms);
      std::span<double> potential = moleculeElectrostaticPotential.subspan(molecule.atomIndex, molecule.numberOfAtoms);
      components[molecule.componentId].intraMolecularPotentials.forEachCoulombPair(
          [&](std::size_t A, std::size_t B, double scaling)
          {
            const double3 dr = simulationBox.applyPeriodicBoundaryConditions(atoms[A].position - atoms[B].position);
            const double r = dr.length();
            // the potential at A is that of the other sites: the exclusion part carries the scaling of B, as the
            // Fourier part does, and not that of A as well
            potential[A] += Potentials::intraMolecularCoulombPotential(
                forceField, scaling, atoms[A].scalingCoulomb, atoms[B].scalingCoulomb, r, atoms[B].charge);
            potential[B] += Potentials::intraMolecularCoulombPotential(
                forceField, scaling, atoms[B].scalingCoulomb, atoms[A].scalingCoulomb, r, atoms[A].charge);
          });
    }

    // The pairs of two molecules that cross-links and polymer bonds make bonded pairs: the inter-molecular sum
    // above counted them as any other pair, and the energy takes that out again and adds their exclusion.
    if (!crossLinks.empty())
    {
      Interactions::computeCrossLinkElectrostaticPotential(forceField, simulationBox, components,
                                                           numberOfMoleculesPerComponent, moleculeAtomPositions,
                                                           crossLinks, moleculeElectrostaticPotential);
    }
    if (!polymerLinks.empty())
    {
      Interactions::computePolymerLinkElectrostaticPotential(forceField, simulationBox, components,
                                                             numberOfMoleculesPerComponent, moleculeAtomPositions,
                                                             polymerLinks, moleculeElectrostaticPotential);
    }
  }
}

void System::computeTotalElectricField()
{
  if (fixedFrameworkStoredEik.empty())
  {
    precomputeTotalRigidEnergy();
  }

  std::span<Atom> frameworkAtomPositions = spanOfFrameworkAtoms();
  std::span<Atom> moleculeAtomPositions = spanOfMoleculeAtoms();
  std::span<double3> moleculeElectricField = spanOfMoleculeElectricField();

  std::fill(moleculeElectricField.begin(), moleculeElectricField.end(), double3(0.0, 0.0, 0.0));

  Interactions::computeInterMolecularElectricField(forceField, simulationBox, moleculeElectricField,
                                                   moleculeAtomPositions);

  Interactions::computeFrameworkMoleculeElectricField(forceField, simulationBox, moleculeElectricField,
                                                      frameworkAtomPositions, moleculeAtomPositions);

  if (hasBondDipoles())
    Interactions::BondDipoles::fullReal(forceField, simulationBox, components, frameworkAtomPositions,
                                        moleculeAtomPositions, nullptr, {}, &frameworkCellList(), nullptr,
                                        frameworkWithBondDipoles(), moleculeElectricField);

  Interactions::computeEwaldFourierElectricField(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik,
                                                 forceField, simulationBox, moleculeElectricField, components,
                                                 numberOfMoleculesPerComponent, moleculeAtomPositions,
                                                 netChargeFramework, framework, frameworkAtomPositions, mobileFieldCache());
}

std::pair<EnergyStatus, double3x3> System::computeMolecularPressure(bool symmetrize)
{
  auto result = computeMolecularPressureImpl(symmetrize, false);
  if (!hasMolecularPressure()) result.second = PressureData::unavailableTensor();
  return result;
}

void System::updateMolecularPressureForMC(double logVolumeStep)
{
  if (usesMBX()) return updateMBXPressureForMC(logVolumeStep);

  auto [energy, virial] = computeMolecularPressureImpl(true, false);
  currentEnergyStatus = std::move(energy);
  currentExcessPressureTensor = virial / simulationBox.volume;
}

std::pair<EnergyStatus, double3x3> System::computeMolecularPressureImpl(bool symmetrize, bool separateMBXVirial)
{
  // Scratch buffer so molecular-pressure sampling does not mutate live MD site gradients.
  // Strain-derivative routines write intermolecular/framework forces here for the atomic-to-molecular
  // virial correction. Intramolecular bonded forces are intentionally omitted (they cancel in the
  // molecular virial) and must not overwrite AtomDynamics used by Velocity-Verlet.
  std::vector<AtomDynamics> pressureMoleculeDynamics(spanOfMoleculeAtoms().size());
  std::span<AtomDynamics> pressureDynamics(pressureMoleculeDynamics);

  // With MBX the classical force field keeps the terms MBX leaves in place (the van der Waals energy with the
  // framework) for the length of this function; the energy, gradients and virial of MBX are added below.
  struct RetainedForceField
  {
    ForceField& live;
    ForceField full;
    ~RetainedForceField() { live = std::move(full); }
  };
  std::optional<RetainedForceField> retainedForceField;
  if (usesMBX())
  {
    ForceField retained = mbxRetainedForceField();
    retainedForceField.emplace(forceField, std::move(forceField));
    forceField = std::move(retained);
  }

  const std::span<const Atom> moleculeAtoms = spanOfMoleculeAtoms();

  // Polarization rides along with the real-space Coulomb strain loops: they gather the per-atom electric
  // field and its cell-strain response (molecular COM scaling) in one pass, so the pair walk is not
  // repeated. The Ewald reciprocal framework field and the final contraction into the polarization energy
  // and strain tensor happen afterwards in computePolarizationMolecularPressureStrain. The polarization
  // forces are intentionally kept out of 'pressureDynamics': the polarization strain below already uses
  // COM arms, so it must not participate in the atomic-to-molecular virial correction.
  const bool polarize = forceField.computePolarization && forceField.useCharge && !moleculeAtoms.empty();
  const bool gatherPolarization = polarize && !hasBondDipoles() && !usesLivePolarization();
  std::vector<double3> polarizationField;
  std::vector<std::array<double3, 9>> polarizationFieldStrain;
  std::vector<double3> polarizationComOffset;
  std::vector<double> polarizationPolarizability;
  std::vector<double3> polarizationFrameworkComOffset;
  Interactions::PolarizationFieldStrain polarizationGather{};
  const Interactions::PolarizationFieldStrain* frameworkGather = nullptr;
  const Interactions::PolarizationFieldStrain* interGather = nullptr;
  if (gatherPolarization)
  {
    polarizationField.assign(moleculeAtoms.size(), double3(0.0, 0.0, 0.0));
    polarizationFieldStrain.assign(moleculeAtoms.size(), {});
    polarizationComOffset.assign(moleculeAtoms.size(), double3(0.0, 0.0, 0.0));
    polarizationPolarizability.resize(moleculeAtoms.size());
    for (std::size_t i = 0; i < moleculeAtoms.size(); ++i)
      polarizationPolarizability[i] = Interactions::scaledPolarizability(forceField, moleculeAtoms[i]);

    // Mass-weighted COM offsets from the current atom positions for every molecule (rigid and flexible),
    // matching the COM-scaling volume move.
    for (const Molecule& molecule : moleculeData)
    {
      double totalMass = 0.0;
      double3 com(0.0, 0.0, 0.0);
      for (std::size_t k = 0; k < molecule.numberOfAtoms; ++k)
      {
        const Atom& atom = moleculeAtoms[molecule.atomIndex + k];
        const double mass = forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].mass;
        com += mass * atom.position;
        totalMass += mass;
      }
      if (totalMass > 0.0)
      {
        com = com / totalMass;
      }
      else
      {
        // a massless (dummy or probe) molecule has no centre of mass: the geometric centre, as
        // Component::getCenterOfMass
        com = double3(0.0, 0.0, 0.0);
        for (std::size_t k = 0; k < molecule.numberOfAtoms; ++k) com += moleculeAtoms[molecule.atomIndex + k].position;
        com = com / static_cast<double>(molecule.numberOfAtoms);
      }
      for (std::size_t k = 0; k < molecule.numberOfAtoms; ++k)
      {
        polarizationComOffset[molecule.atomIndex + k] = moleculeAtoms[molecule.atomIndex + k].position - com;
      }
    }

    polarizationGather = {std::span<double3>(polarizationField),
                          std::span<std::array<double3, 9>>(polarizationFieldStrain),
                          std::span<const double3>(polarizationComOffset),
                          std::span<const double>(polarizationPolarizability)};
    // the arms of the sources in the rigid groups of a mixed framework (the centre of mass as taken for the
    // virial of those groups below)
    if (framework && framework->isMixed())
    {
      const std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
      polarizationFrameworkComOffset.assign(frameworkAtoms.size(), double3(0.0, 0.0, 0.0));
      for (const FrameworkGroup& group : framework->groups)
      {
        if (!group.isRigidBody() || group.atoms.empty()) continue;
        double3 com{};
        if (group.mass > 0.0)
        {
          for (std::size_t k = 0; k != group.atoms.size(); ++k)
            com += group.atomMasses[k] * frameworkAtoms[group.atoms[k]].position;
          com = com / group.mass;
        }
        else
        {
          for (std::size_t atom : group.atoms) com += frameworkAtoms[atom].position;
          com = com / static_cast<double>(group.atoms.size());
        }
        for (std::size_t atom : group.atoms) polarizationFrameworkComOffset[atom] = frameworkAtoms[atom].position - com;
      }
      polarizationGather.frameworkCenterOfMassOffset = std::span<const double3>(polarizationFrameworkComOffset);
    }
    frameworkGather = &polarizationGather;
    // The inter-molecular field obeys the omit flags of the polarization model; the routine's own
    // omitInterInteractions early-out covers the remaining case.
    if (!forceField.omitInterPolarization) interGather = &polarizationGather;
  }

  std::vector<AtomDynamics> pressureFrameworkDynamics;
  if (framework && framework->hasMobileAtoms())
  {
    pressureFrameworkDynamics.assign(spanOfFrameworkAtoms().size(), AtomDynamics{});
  }
  std::span<AtomDynamics> pressureFrameworkSpan(pressureFrameworkDynamics);

  std::pair<EnergyStatus, double3x3> pressureInfo = Interactions::computeFrameworkMoleculeEnergyStrainDerivative(
      forceField, framework, components, simulationBox, spanOfFrameworkAtoms(),
      spanOfMoleculeAtoms(), pressureDynamics, frameworkGather, pressureFrameworkSpan);

  pressureInfo.first.translationalKineticEnergy = runningEnergies.translationalKineticEnergy;
  pressureInfo.first.rotationalKineticEnergy = runningEnergies.rotationalKineticEnergy;
  pressureInfo.first.noseHooverEnergy = runningEnergies.NoseHooverEnergy;

  // cell-pair walk (list rebuilt first, see computeTotalEnergies) instead of the O(N^2) pair loop
  pressureInfo = pairSum(pressureInfo, Interactions::computeInterMolecularEnergyStrainDerivative(
                                           forceField, components, simulationBox, rebuiltCellList(),
                                           spanOfMoleculeAtoms(), pressureDynamics, interGather));

  pressureInfo = pairSum(pressureInfo,
                         Interactions::computeEwaldFourierEnergyStrainDerivative(
                             eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, forceField, simulationBox,
                             framework, components, numberOfMoleculesPerComponent, spanOfMoleculeAtoms(),
                             pressureDynamics, netChargeFramework, netChargePerComponent, spanOfFrameworkAtoms(),
                             pressureFrameworkSpan));

  if (hasBondDipoles())
  {
    Interactions::BondDipoles::Pressure dipolePressure{pressureInfo.first, pressureInfo.second, pressureDynamics};
    Interactions::BondDipoles::fullReal(forceField, simulationBox, components, spanOfFrameworkAtoms(),
                                        spanOfMoleculeAtoms(), &dipolePressure, {}, &frameworkCellList(), &cellList(),
                                        framework ? &*framework : nullptr, {}, pressureFrameworkSpan);
  }

  if (framework && framework->hasMobileAtoms())
  {
    // The framework is classical with MBX as well, with its own charges: MBX has the molecules and their energy with
    // the framework only. Its energy with itself is that of the whole force field, as in 'computeMBXEnergies'. The
    // force field without charges that is in place here left out the Coulomb energy among the framework atoms, and
    // the average energies disagreed with the running energies.
    // (The virial of these charges is not made up for: no pressure is reported with MBX next to a framework, see
    // 'hasMolecularPressure'.)
    const ForceField& frameworkForceField = retainedForceField ? retainedForceField->full : forceField;
    const auto [frameworkIntraEnergy, frameworkIntraStrain] =
        Interactions::computeFrameworkIntraMolecularEnergyStrainDerivative(
            frameworkForceField, *framework, simulationBox, spanOfFrameworkAtoms(), pressureFrameworkSpan);
    pressureInfo.second += frameworkIntraStrain;

    // The energy of the framework with itself, which the running energies carry: its bonded terms and
    // intra-framework pairs, and the Ewald terms among its own charges (the Fourier sum of the mobile atoms with
    // themselves and with the fixed ones, their self and exclusion terms and the net-charge term). The Ewald energy
    // is quadratic in the charges, and the entries above hold its framework-molecule and molecule-molecule parts:
    // the framework part is the Ewald energy without the molecules. It was left out, so the average energies of a
    // flexible or mixed framework lacked it and disagreed with the running energies.
    double frameworkEwaldEnergy = 0.0;
    if (frameworkForceField.useCharge)
    {
      std::vector<std::complex<double>> scratchEikX(eik_x), scratchEikY(eik_y), scratchEikZ(eik_z),
          scratchEikXY(eik_xy);
      EwaldStructureFactor scratchStoredEik = storedEik;
      frameworkEwaldEnergy = Interactions::computeEwaldFourierEnergy(
                                 scratchEikX, scratchEikY, scratchEikZ, scratchEikXY, fixedFrameworkStoredEik,
                                 scratchStoredEik, frameworkForceField, simulationBox, components,
                                 numberOfMoleculesPerComponent, std::span<const Atom>{}, netChargeFramework, framework,
                                 spanOfFrameworkAtoms())
                                 .potentialEnergy();
    }
    pressureInfo.first.frameworkEnergy =
        EnergyDuDlambda(frameworkIntraEnergy.potentialEnergy() + frameworkEwaldEnergy, 0.0);
  }

  // Cross-links act between molecules, so unlike the intramolecular potentials their forces do not cancel
  // in the molecular virial: their strain derivative and site gradients enter like the inter-molecular
  // terms (the gradients feed the atomic-to-molecular correction below). Their energy holds the link
  // potentials and the removal of the non-bonded pairs (and, for polymer links, the intramolecular overrides)
  // the links exclude, which the pair loops above still counted: one 'crossLinkEnergy' entry.
  if (!crossLinks.empty())
  {
    const auto [crossLinkEnergy, crossLinkStrain] = Interactions::computeCrossLinkEnergyStrainDerivative(
        forceField, simulationBox, components, numberOfMoleculesPerComponent, moleculeAtoms, pressureDynamics,
        crossLinks);
    pressureInfo.first.crossLinkEnergy += EnergyDuDlambda(crossLinkEnergy.potentialEnergy(), 0.0);
    pressureInfo.second += crossLinkStrain;
  }
  if (!polymerLinks.empty())
  {
    const auto [polymerEnergy, polymerStrain] = Interactions::computePolymerLinkEnergyStrainDerivative(
        forceField, simulationBox, components, numberOfMoleculesPerComponent, moleculeAtoms, pressureDynamics,
        polymerLinks, true);
    pressureInfo.first.crossLinkEnergy += EnergyDuDlambda(polymerEnergy.potentialEnergy(), 0.0);
    pressureInfo.second += polymerStrain;
  }

  // The non-excluded intramolecular pairs (Van der Waals and Coulomb, at the minimum image, as the intramolecular
  // energy takes them): their atomic virial dr (x) g_A and its correction about the center of mass,
  // (r_A - r_B) (x) g_A, leave (dr - (r_A - r_B)) (x) g_A. That is zero unless the molecule reaches past half the box
  // and the pair interacts through another image of B, which the center-of-mass scaling of the box does stretch (as
  // the volume moves see it); it was left out with the cancelling part.
  for (const Molecule& molecule : moleculeData)
  {
    const Component& component = components[molecule.componentId];
    if (component.rigid) continue;
    const std::span<const Atom> atoms = moleculeAtoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    component.intraMolecularPotentials.forEachVanDerWaalsPair(
        [&](std::size_t A, std::size_t B, double scaling, bool pair14)
        {
          const double3 stored = atoms[A].position - atoms[B].position;
          const double3 dr = simulationBox.applyPeriodicBoundaryConditions(stored);
          const double3 shift = dr - stored;
          if (double3::dot(shift, shift) == 0.0) return;
          const Potentials::PairDerivatives<1> factors = Potentials::intraMolecularVDW<1>(
              forceField, scaling, double3::dot(dr, dr), static_cast<std::size_t>(atoms[A].type),
              static_cast<std::size_t>(atoms[B].type), pair14);
          // (the arm, the lattice vector of the image, in the rows and the gradient in the columns, as the
          // centre-of-mass correction below: the two orders differ in the unsymmetrized tensor only)
          Interactions::accumulateStrainDerivative(pressureInfo.second, shift, factors.firstDerivativeFactor * dr);
        });
    if (!forceField.useCharge) continue;
    component.intraMolecularPotentials.forEachCoulombPair(
        [&](std::size_t A, std::size_t B, double scaling)
        {
          const double3 stored = atoms[A].position - atoms[B].position;
          const double3 dr = simulationBox.applyPeriodicBoundaryConditions(stored);
          const double3 shift = dr - stored;
          if (double3::dot(shift, shift) == 0.0) return;
          const Potentials::PairDerivatives<1> factors = Potentials::intraMolecularCoulomb<1>(
              forceField, scaling, atoms[A].scalingCoulomb, atoms[B].scalingCoulomb, dr.length(), atoms[A].charge,
              atoms[B].charge);
          // (the arm, the lattice vector of the image, in the rows and the gradient in the columns, as the
          // centre-of-mass correction below: the two orders differ in the unsymmetrized tensor only)
          Interactions::accumulateStrainDerivative(pressureInfo.second, shift, factors.firstDerivativeFactor * dr);
        });
  }

  std::size_t molecule_index = 0;
  for (std::size_t i = 0; i < components.size(); ++i)
  {
    if (numberOfMoleculesPerComponent[i] > 0)
    {
      std::span<const Molecule> span_molecules = {&moleculeData[molecule_index], numberOfMoleculesPerComponent[i]};
      RunningEnergy runningIntraEnergy = Interactions::computeIntraMolecularEnergy(
          forceField, simulationBox, components[i].intraMolecularPotentials, span_molecules, spanOfMoleculeAtoms());

      pressureInfo.first.intraComponentEnergies[i].bond += runningIntraEnergy.bond;
      pressureInfo.first.intraComponentEnergies[i].ureyBradley += runningIntraEnergy.ureyBradley;
      pressureInfo.first.intraComponentEnergies[i].bend += runningIntraEnergy.bend;
      pressureInfo.first.intraComponentEnergies[i].inversionBend += runningIntraEnergy.inversionBend;
      pressureInfo.first.intraComponentEnergies[i].outOfPlaneBend += runningIntraEnergy.outOfPlaneBend;
      pressureInfo.first.intraComponentEnergies[i].torsion += runningIntraEnergy.torsion;
      pressureInfo.first.intraComponentEnergies[i].improperTorsion += runningIntraEnergy.improperTorsion;
      pressureInfo.first.intraComponentEnergies[i].bondBond += runningIntraEnergy.bondBond;
      pressureInfo.first.intraComponentEnergies[i].bondBend += runningIntraEnergy.bondBend;
      pressureInfo.first.intraComponentEnergies[i].bondTorsion += runningIntraEnergy.bondTorsion;
      pressureInfo.first.intraComponentEnergies[i].bendBend += runningIntraEnergy.bendBend;
      pressureInfo.first.intraComponentEnergies[i].bendTorsion += runningIntraEnergy.bendTorsion;
      pressureInfo.first.intraComponentEnergies[i].cmap += runningIntraEnergy.cmap;
      pressureInfo.first.intraComponentEnergies[i].vanDerWaals += runningIntraEnergy.intraVDW;
      pressureInfo.first.intraComponentEnergies[i].coulomb += runningIntraEnergy.intraCoul;

      // The external field is a one-body energy of each component. It has no forces in this code (no
      // integrator applies them), so it carries no virial either: only the energy is recorded.
      if (hasExternalField)
      {
        const std::size_t firstAtom = span_molecules.front().atomIndex;
        const std::size_t endAtom = span_molecules.back().atomIndex + span_molecules.back().numberOfAtoms;
        RunningEnergy externalFieldEnergy;
        Interactions::computeExternalFieldEnergy(hasExternalField, forceField, simulationBox,
                                                 moleculeAtoms.subspan(firstAtom, endAtom - firstAtom),
                                                 externalFieldEnergy, externalFieldInterpolationGrid);
        pressureInfo.first.externalFieldComponentEnergy(0, i).VanDerWaals +=
            EnergyDuDlambda(externalFieldEnergy.externalFieldVDW, 0.0);
      }

      // Intramolecular potentials (bonds, bends, torsions, ...) must NOT contribute to the molecular
      // (center-of-mass based) pressure: internal forces sum to zero over each molecule and cancel in the
      // molecular virial. Their strain derivative is therefore intentionally not accumulated here, and their
      // gradients are deliberately kept out of 'pressureDynamics' so they cannot pollute the
      // atomic-to-molecular correction term computed below. Only the energy is recorded (above) for reporting.
    }

    molecule_index += numberOfMoleculesPerComponent[i];
  }

  if (gatherPolarization)
  {
    // Complete the gathered real-space field with the Ewald reciprocal framework contribution and contract
    // into the polarization energy and its (unsymmetrized) strain-derivative tensor; the symmetrization at
    // the end of this function averages the off-diagonal pairs, matching the symmetric strain generators.
    const auto [polarizationEnergy, polarizationStrain] = Interactions::computePolarizationMolecularPressureStrain(
        *this, polarizationField, polarizationFieldStrain, polarizationComOffset, polarizationPolarizability);

    pressureInfo.first.polarizationEnergy = EnergyDuDlambda(polarizationEnergy, 0.0);
    // (the routine stores dU/dF[j][m] with the moved coordinate j in the columns; the tensor here has it in the rows)
    pressureInfo.second += polarizationStrain.transpose();
  }

  if (polarize && !gatherPolarization)
  {
    // A one-sided cell shear moves a single Cartesian coordinate of the COM.
    // Keep all nine derivatives until the optional symmetrization below.
    std::array<double3x3, 9> bases{};
    for (std::size_t i = 0; i < bases.size(); ++i) bases[i].mm[i / 3][i % 3] = 1.0;
    const std::vector<std::uint8_t> movable(spanOfFrameworkAtoms().size() + moleculeAtoms.size(), 1);
    const auto pol = Interactions::computePolarizationDerivatives(*this, movable, bases, false, true);
    pressureInfo.first.polarizationEnergy = EnergyDuDlambda(pol.energy, 0.0);
    for (std::size_t i = 0; i < bases.size(); ++i)
      pressureInfo.second.mm[i / 3][i % 3] += pol.cellGradient[i];
  }

  if (forceField.phastMutualPolarization)
  {
    const double energy = Interactions::phastInduction(forceField, simulationBox, spanOfFrameworkAtoms(),
                                                       spanOfMoleculeAtoms(), &pressureInfo.second);
    pressureInfo.first.polarizationEnergy = EnergyDuDlambda(energy, 0.0);
  }
  if (forceField.phastMBD)
  {
    const double energy = Interactions::phastDispersion(forceField, simulationBox, spanOfFrameworkAtoms(),
                                                        spanOfMoleculeAtoms(), &pressureInfo.second);
    pressureInfo.first.phastMBD = EnergyDuDlambda(energy, 0.0);
  }
  if (usesMBX()) addMBXMolecularPressure(pressureInfo, pressureDynamics, separateMBXVirial);
  pressureInfo.first.sumTotal();

  double pressureTailCorrection = 0.0;
  // Tail correction to the (excess) pressure virial. The per-pair integral 'tailCorrectionPressure' equals
  // Integrate[U'(r) r^3, {r, rc, Inf}]; the isotropic virial tail correction is -(2 pi / 3 V) Sum_ij n_i n_j <integral>
  // (see RASPA2 CalculateTailCorrection). The overall minus sign and the 1/3 are essential: the van der Waals tail is
  // attractive and must LOWER the pressure. The extra global negation of 'pressureInfo.second' below turns the
  // '-= pressureTailCorrection' into the correct negative diagonal contribution.
  // The pair sum depends on the atom types only: sum_i sum_j s_i s_j P(t_i, t_j) over all ordered pairs
  // (self terms once, i != j twice) equals sum_{t,t'} n_t n_t' P(t, t') with the scaling-weighted type counts.
  // It holds the pairs of computeTailCorrectionEnergies: molecule-molecule and framework-molecule (both orders),
  // the framework has no tail correction with itself.
  double preFactor = -2.0 * std::numbers::pi / (3.0 * simulationBox.volume);
  {
    std::vector<double> moleculeCounts(forceField.numberOfPseudoAtoms, 0.0);
    std::vector<double> frameworkCounts(forceField.numberOfPseudoAtoms, 0.0);
    for (const Atom& atom : spanOfMoleculeAtoms()) moleculeCounts[static_cast<std::size_t>(atom.type)] += atom.scalingVDW;
    for (const Atom& atom : spanOfFrameworkAtoms()) frameworkCounts[static_cast<std::size_t>(atom.type)] += atom.scalingVDW;
    for (std::size_t typeA = 0; typeA < moleculeCounts.size(); ++typeA)
    {
      if (moleculeCounts[typeA] == 0.0) continue;
      for (std::size_t typeB = 0; typeB < moleculeCounts.size(); ++typeB)
      {
        // (under 'omitInterInteractions' the molecules do not interact with each other and have no tail
        // correction with each other either, as in the energy: Interactions::computeInterMolecularTailEnergy)
        const double moleculePartners = forceField.omitInterInteractions ? 0.0 : moleculeCounts[typeB];
        pressureTailCorrection += moleculeCounts[typeA] * (moleculePartners + 2.0 * frameworkCounts[typeB]) *
                                  preFactor * forceField(typeA, typeB).tailCorrectionPressure;
      }
    }
  }

  pressureInfo.second.ax -= pressureTailCorrection;
  pressureInfo.second.by -= pressureTailCorrection;
  pressureInfo.second.cz -= pressureTailCorrection;

  // Correct rigid molecule contribution using the constraints forces.
  // Molecule::atomIndex indexes the molecule-atom span (framework atoms excluded).
  double3x3 correctionTerm{};
  for (Molecule& molecule : moleculeData)
  {
    const std::span<const Atom> span = moleculeAtoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    const std::span<AtomDynamics> spanDynamics = {&pressureMoleculeDynamics[molecule.atomIndex],
                                                  molecule.numberOfAtoms};

    double totalMass = 0.0;
    double3 com(0.0, 0.0, 0.0);
    for (const Atom& atom : span)
    {
      double mass = forceField.pseudoAtoms[static_cast<std::size_t>(atom.type)].mass;
      com += mass * atom.position;
      totalMass += mass;
    }
    if (totalMass > 0.0)
    {
      com = com / totalMass;
    }
    else
    {
      // a massless (dummy or probe) molecule has no centre of mass: the geometric centre, as Component::getCenterOfMass
      com = double3(0.0, 0.0, 0.0);
      for (const Atom& atom : span) com += atom.position;
      com = com / static_cast<double>(span.size());
    }

    for (std::size_t k = 0; k < span.size(); ++k)
    {
      const double3 position = span[k].position;
      const double3 gradient = spanDynamics[k].gradient;

      correctionTerm.ax += (position.x - com.x) * gradient.x;
      correctionTerm.ay += (position.x - com.x) * gradient.y;
      correctionTerm.az += (position.x - com.x) * gradient.z;

      correctionTerm.bx += (position.y - com.y) * gradient.x;
      correctionTerm.by += (position.y - com.y) * gradient.y;
      correctionTerm.bz += (position.y - com.y) * gradient.z;

      correctionTerm.cx += (position.z - com.z) * gradient.x;
      correctionTerm.cy += (position.z - com.z) * gradient.y;
      correctionTerm.cz += (position.z - com.z) * gradient.z;
    }
  }

  // Rigid mobile framework groups: convert the atomic virial of junction / Ewald forces on the
  // group atoms to the center-of-mass virial the barostat couples to.
  if (framework && framework->isMixed() && !pressureFrameworkDynamics.empty())
  {
    const std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
    for (const FrameworkGroup& group : framework->groups)
    {
      if (!group.isRigidBody()) continue;
      double3 com{};
      for (std::size_t k = 0; k != group.atoms.size(); ++k)
      {
        com += group.atomMasses[k] * frameworkAtoms[group.atoms[k]].position;
      }
      if (group.mass > 0.0)
      {
        com = com / group.mass;
      }
      else
      {
        // a group without mass (dummy sites): the centroid, as the rigid-body helpers take it
        com = double3{};
        for (std::size_t atom : group.atoms) com += frameworkAtoms[atom].position;
        if (!group.atoms.empty()) com = com / static_cast<double>(group.atoms.size());
      }
      for (std::size_t atom : group.atoms)
      {
        const double3 arm = frameworkAtoms[atom].position - com;
        const double3 gradient = pressureFrameworkDynamics[atom].gradient;
        correctionTerm.ax += arm.x * gradient.x;
        correctionTerm.ay += arm.x * gradient.y;
        correctionTerm.az += arm.x * gradient.z;
        correctionTerm.bx += arm.y * gradient.x;
        correctionTerm.by += arm.y * gradient.y;
        correctionTerm.bz += arm.y * gradient.z;
        correctionTerm.cx += arm.z * gradient.x;
        correctionTerm.cy += arm.z * gradient.y;
        correctionTerm.cz += arm.z * gradient.z;
      }
    }
  }

  pressureInfo.second = -(pressureInfo.second - correctionTerm);

  // The cell rate V_g of an upper-triangular cell mode (hdot = V_g h, Rdot = V_g R at fixed orientations) has
  // no (y, x) partner of its (x, y) entry, and its force is the entry of this tensor itself: the average with the
  // transposed one differs from it by half the torque on the molecules, the work of which the conserved energy
  // then lacks.
  if (!symmetrize) return pressureInfo;

  double temp = 0.5 * (pressureInfo.second.ay + pressureInfo.second.bx);
  pressureInfo.second.ay = pressureInfo.second.bx = temp;
  temp = 0.5 * (pressureInfo.second.az + pressureInfo.second.cx);
  pressureInfo.second.az = pressureInfo.second.cx = temp;
  temp = 0.5 * (pressureInfo.second.bz + pressureInfo.second.cy);
  pressureInfo.second.bz = pressureInfo.second.cy = temp;

  return pressureInfo;
}

void System::checkCartesianPositions()
{
  std::span<Atom> moleculeAtomPositions = spanOfMoleculeAtoms();

  std::size_t index{};
  for (Molecule& molecule : moleculeData)
  {
    std::span<Atom> span = std::span(&moleculeAtomPositions[index], molecule.numberOfAtoms);
    if (components[molecule.componentId].rigid)
    {
      simd_quatd q = molecule.orientation;
      double3x3 M = double3x3::buildRotationMatrixInverse(q);

      for (std::size_t i = 0; i != span.size(); i++)
      {
        double3 expandedPosition =
            molecule.centerOfMassPosition + M * components[molecule.componentId].atoms[i].position;
        if ((std::abs(span[i].position.x - expandedPosition.x) > 1e-5) ||
            (std::abs(span[i].position.y - expandedPosition.y) > 1e-5) ||
            (std::abs(span[i].position.z - expandedPosition.z) > 1e-5))
        {
          throw std::runtime_error(
              std::format("Difference detected between atom position ({} {} {}) and position generated from "
                          "quaternion ({} {} {})\n",
                          span[i].position.x, span[i].position.y, span[i].position.z, expandedPosition.x,
                          expandedPosition.y, expandedPosition.z));
        }
      }
    }
    index += molecule.numberOfAtoms;
  }
}

bool System::hasNumberOfBlocks(std::size_t blocks) const
{
  return averageEnergies.numberOfBlocks == blocks &&
         std::ranges::all_of(components, [&](const Component& component)
                             {
                               return component.numberOfBlocks() == blocks &&
                                      component.averageRosenbluthWeights.numberOfBlocks == blocks &&
                                      component.averageGibbsRosenbluthWeights.numberOfBlocks == blocks;
                             }) &&
         std::ranges::all_of(reactions.list, [&](const Reaction& reaction)
                             {
                               // (a histogram without sample points is not in use)
                               auto sized = [&](const PropertyLambdaProbabilityHistogram& histogram)
                               { return histogram.numberOfSamplePoints == 0uz || histogram.numberOfBlocks == blocks; };
                               return sized(reaction.lambda) && sized(reaction.lambdaProductSide);
                             }) &&
         (!propertyElasticConstantsFluctuation.has_value() ||
          propertyElasticConstantsFluctuation->numberOfBlocks == blocks) &&
         // every property that is written by block: one of fewer blocks is indexed past its end by the sampling
         (!propertyMoleculeProperties.has_value() || propertyMoleculeProperties->numberOfBlocks == blocks) &&
         (!propertyMoleculeShape.has_value() || propertyMoleculeShape->numberOfBlocks == blocks) &&
         (!propertyMoleculeBackbone.has_value() || propertyMoleculeBackbone->numberOfBlocks == blocks) &&
         (!averageNumberOfMoleculesHistogram.has_value() || averageNumberOfMoleculesHistogram->numberOfBlocks == blocks) &&
         (!averageEnergyHistogram.has_value() || averageEnergyHistogram->histogram.numberOfBlocks == blocks) &&
         (!propertyConventionalRadialDistributionFunction.has_value() ||
          propertyConventionalRadialDistributionFunction->histogram.numberOfBlocks == blocks) &&
         (!propertyRadialDistributionFunction.has_value() ||
          propertyRadialDistributionFunction->histogram.numberOfBlocks == blocks);
}

void System::setNumberOfBlocks(std::size_t blocks)
{
  if (blocks == 0uz) throw std::invalid_argument("System: the number of blocks must be positive");

  for (Component& component : components) component.setNumberOfBlocks(blocks);
  if (propertyElasticConstantsFluctuation.has_value() && propertyElasticConstantsFluctuation->numberOfBlocks != blocks)
    propertyElasticConstantsFluctuation = PropertyElasticConstantsFluctuation(blocks);
  for (Reaction& reaction : reactions.list)
  {
    if (reaction.lambda.numberOfSamplePoints != 0uz) reaction.lambda.setNumberOfBlocks(blocks);
    if (reaction.lambdaProductSide.numberOfSamplePoints != 0uz) reaction.lambdaProductSide.setNumberOfBlocks(blocks);
  }
  // the per-molecule properties keep blocks of their own (they were left at the blocks they were made with, and a
  // driver of another number of blocks indexed past them)
  if (propertyMoleculeProperties.has_value() && propertyMoleculeProperties->numberOfBlocks != blocks)
    propertyMoleculeProperties = PropertyMoleculeProperties(blocks, components);
  if (propertyMoleculeShape.has_value() && propertyMoleculeShape->numberOfBlocks != blocks)
    propertyMoleculeShape = PropertyMoleculeShape(blocks, forceField, components);
  if (propertyMoleculeBackbone.has_value() && propertyMoleculeBackbone->numberOfBlocks != blocks)
    propertyMoleculeBackbone = PropertyMoleculeBackbone(blocks, components);

  // the sampled properties that keep blocks: their setters size them for the blocks of the system (given a copy,
  // as a setter clears the property before it reads the settings). Also where the system itself has the blocks
  // already: one that was assigned with other blocks is made anew, the others are left with their samples.
  const auto resizeBlockHistograms = [&](bool all)
  {
    if (averageNumberOfMoleculesHistogram.has_value() &&
        (all || averageNumberOfMoleculesHistogram->numberOfBlocks != blocks))
      setNumberOfMoleculesHistogram(std::optional(*averageNumberOfMoleculesHistogram));
    if (averageEnergyHistogram.has_value() && (all || averageEnergyHistogram->histogram.numberOfBlocks != blocks))
      setAverageEnergyHistogram(std::optional(*averageEnergyHistogram));
    if (propertyConventionalRadialDistributionFunction.has_value() &&
        (all || propertyConventionalRadialDistributionFunction->histogram.numberOfBlocks != blocks))
      setPropertyConventionalRDF(std::optional(*propertyConventionalRadialDistributionFunction));
    if (propertyRadialDistributionFunction.has_value() &&
        (all || propertyRadialDistributionFunction->histogram.numberOfBlocks != blocks))
      setPropertyRDF(std::optional(*propertyRadialDistributionFunction));
  };
  if (averageEnergies.numberOfBlocks == blocks)
  {
    resizeBlockHistograms(false);
    return;
  }

  averageEnergies = PropertyEnergy(blocks, 1, framework.has_value() ? 1 : 0, components.size());
  // (the reference volume of the excess loadings is of the system, not of the blocks: made anew without it, the
  // excess adsorption no longer followed the volume of a variable cell)
  const auto excessReferenceVolume = averageLoadings.excessReferenceVolume;
  averageLoadings = PropertyLoading(blocks, components.size());
  averageLoadings.excessReferenceVolume = excessReferenceVolume;
  averageEnthalpiesOfAdsorption = PropertyEnthalpy(blocks, components.size());
  averagePartialMolarProperties = PropertyPartialMolarProperties(blocks, components.size());
  // (as the constructor leaves them: over the components that can be exchanged)
  averageEnthalpiesOfAdsorption.resize(swappableComponents.size());
  averagePartialMolarProperties.resize(swappableComponents.size());
  averageTemperature = PropertyTemperature(blocks);
  averageTranslationalTemperature = PropertyTemperature(blocks);
  averageRotationalTemperature = PropertyTemperature(blocks);
  averagePressure = PropertyPressure(blocks);
  averageSimulationBox = PropertySimulationBox(blocks);

  resizeBlockHistograms(true);
}

void System::setTimeStep(double dt)
{
  if (!(dt > 0.0) || !isFiniteValue(dt)) throw std::invalid_argument("System: the time step must be positive");
  timeStep = dt;
  if (thermostat.has_value()) thermostat->timeStep = dt;
  if (thermobarostat.has_value()) thermobarostat->timeStep = dt;
  // (a time step of zero makes the MSD report its lags in cycles, the Monte Carlo drivers)
  if (propertyMSD.has_value() && propertyMSD->timeStep > 0.0) propertyMSD->timeStep = dt;
  if (propertyVACF.has_value()) propertyVACF->timeStep = dt;
  // (a time step of zero makes the end-to-end autocorrelation function report its lags in cycles)
  if (propertyEndToEndACF.has_value() && propertyEndToEndACF->timeStep > 0.0) propertyEndToEndACF->timeStep = dt;
}

void System::setThermostat(const std::optional<Thermostat>& thermo)
{
  // (checked before anything is changed: no steps at all would divide the time step by zero, and the chain would not
  // be integrated)
  if (thermo.has_value() && thermo->numberOfRespaSteps == 0)
    throw std::invalid_argument("System: the number of RESPA steps of the thermostat must be positive");
  thermostat.reset();  // None clears the property
  if (thermo.has_value())
  {
    thermostat = Thermostat(temperature, timeStep, translationalDegreesOfFreedom, rotationalDegreesOfFreedom,
                            thermo->thermostatChainLength, thermo->numberOfYoshidaSuzukiSteps,
                            thermo->timeScaleParameterThermostat);
    thermostat->type = thermo->type;
    thermostat->langevinFriction = thermo->langevinFriction;
    // (not an argument of the constructor: it was left at its default whatever was asked for, while the barostat
    // below took it over)
    thermostat->numberOfRespaSteps = thermo->numberOfRespaSteps;
  }
  // a Langevin thermostat does not conserve the momentum of the system: the count of its constraint follows, also
  // when one is detached (None)
  updateCenterOfMassConstraint();
}

void System::setThermobarostat(const std::optional<Thermobarostat>& barostat)
{
  if (!barostat.has_value())
  {
    thermobarostat.reset();
    // the ensemble loses its barostat with it (as 'set_thermostat' gives back NVE): the cell stays fixed
    if (molecularDynamicsUsesIsotropicBarostat(molecularDynamicsEnsemble) ||
        molecularDynamicsUsesFlexibleBarostat(molecularDynamicsEnsemble))
    {
      molecularDynamicsEnsemble = molecularDynamicsHasParticleExchange(molecularDynamicsEnsemble)
                                      ? MolecularDynamicsEnsemble::MuVT
                                      : (thermostat.has_value() ? MolecularDynamicsEnsemble::NVT
                                                                : MolecularDynamicsEnsemble::NVE);
    }
    return;
  }
  molecularDynamicsEnsemble = barostat->ensemble;
  thermobarostat = Thermobarostat(barostat->ensemble, barostat->cellType, barostat->monoclinicAngle, temperature,
                                  pressure, timeStep, translationalDegreesOfFreedom, barostat->chainLength,
                                  barostat->numberOfYoshidaSuzukiSteps, barostat->timeScaleParameterBarostat);
  thermobarostat->numberOfRespaSteps = barostat->numberOfRespaSteps;
  thermobarostat->coupling = barostat->coupling;
}

void System::setSamplePDBMovie(const std::optional<SampleMovie>& movie)
{
  // None clears the property
  samplePDBMovie = movie;
}

void System::updateSamplePDBMovie(std::size_t systemId, std::size_t currentCycle)
{
  if (samplePDBMovie.has_value())
  {
    samplePDBMovie->update(forceField, systemId, simulationBox, spanOfMoleculeAtoms(), components,
                           numberOfMoleculesPerComponent, currentCycle, spanOfFrameworkAtoms());
  }
}

void System::setNumberOfMoleculesHistogram(const std::optional<PropertyNumberOfMoleculesHistogram>& hist)
{
  averageNumberOfMoleculesHistogram.reset();  // None clears the property
  if (hist.has_value())
  {
    // sized for the blocks and the components of this system
    averageNumberOfMoleculesHistogram = PropertyNumberOfMoleculesHistogram(
        averageEnergies.numberOfBlocks, components.size(), hist->range, hist->sampleEvery, hist->writeEvery);
  }
}

void System::setAverageEnergyHistogram(const std::optional<PropertyEnergyHistogram>& hist)
{
  // sized for the blocks of this system; None clears the property
  averageEnergyHistogram = hist;
  if (averageEnergyHistogram.has_value())
  {
    if (averageEnergyHistogram->sampleEvery == 0uz)
      throw std::invalid_argument("PropertyEnergyHistogram: sample_every must be positive");
    if (averageEnergyHistogram->numberOfBins == 0uz)
      throw std::invalid_argument("PropertyEnergyHistogram: the number of bins must be positive");
    averageEnergyHistogram->histogram =
        BlockHistogram<AverageEnergyType>(averageEnergies.numberOfBlocks, 1, averageEnergyHistogram->numberOfBins);
  }
}

void System::setPropertyDensityGrid(const std::optional<PropertyDensityGrid>& grid)
{
  // sized for the frameworks and components of this system, with pseudo-atoms of its force field; None clears the
  // property
  propertyDensityGrid.reset();
  if (grid.has_value())
  {
    for (std::size_t pseudoAtom : grid->densityGridPseudoAtomsList)
    {
      if (pseudoAtom >= forceField.pseudoAtoms.size())
        throw std::out_of_range(
            std::format("PropertyDensityGrid: pseudo-atom {} is out of range (the force field has {})", pseudoAtom,
                        forceField.pseudoAtoms.size()));
    }
    if (grid->sampleEvery == 0uz || grid->writeEvery == 0uz)
      throw std::invalid_argument("PropertyDensityGrid: sample_every and write_every must be positive");
    propertyDensityGrid = PropertyDensityGrid(framework.has_value() ? 1uz : 0uz, components.size(),
                                              grid->numberOfGridPoints, grid->sampleEvery, grid->writeEvery,
                                              grid->densityGridPseudoAtomsList, grid->normType, grid->binningMode);
  }
}

void System::setPropertyNumberOfMoleculesEvolution(std::optional<PropertyNumberOfMoleculesEvolution> property)
{
  // sized for the components of this system; None clears the property
  propertyNumberOfMoleculesEvolution.reset();
  if (property.has_value())
  {
    if (property->sampleEvery == 0uz)
      throw std::invalid_argument("PropertyNumberOfMoleculesEvolution: sample_every must be positive");
    propertyNumberOfMoleculesEvolution = PropertyNumberOfMoleculesEvolution(
        property->totalSamples * property->sampleEvery, components.size(), property->sampleEvery, property->writeEvery);
  }
}

void System::setPropertyVolumeEvolution(std::optional<PropertyVolumeEvolution> property)
{
  // None clears the property
  propertyVolumeEvolution = property;
}

void System::setPropertyConservedEnergyEvolution(std::optional<PropertyConservedEnergyEvolution> property)
{
  // None clears the property
  propertyConservedEnergyEvolution = property;
}

void System::setPropertyConventionalRDF(const std::optional<PropertyConventionalRadialDistributionFunction>& rdf)
{
  // sized for the blocks of this system and with the range asked for (five blocks and a range of 12 were fixed
  // here, and a simulation of more blocks wrote past the block sums); None clears the property
  propertyConventionalRadialDistributionFunction.reset();
  if (rdf.has_value())
  {
    propertyConventionalRadialDistributionFunction = PropertyConventionalRadialDistributionFunction(
        averageEnergies.numberOfBlocks, forceField.pseudoAtoms.size(), rdf->numberOfBins, rdf->range, rdf->sampleEvery,
        rdf->writeEvery);
  }
}

void System::setPropertyRDF(const std::optional<PropertyRadialDistributionFunction>& rdf)
{
  // sized for the blocks of this system (five were fixed here); None clears the property
  propertyRadialDistributionFunction.reset();
  if (rdf.has_value())
  {
    if (const std::optional<std::string> reason = forceBasedRDFUnsupportedReason())
      throw std::runtime_error(std::format("[System]: {}\n", reason.value()));
    propertyRadialDistributionFunction =
        PropertyRadialDistributionFunction(averageEnergies.numberOfBlocks, forceField.pseudoAtoms.size(),
                                           rdf->numberOfBins, rdf->range, rdf->sampleEvery, rdf->writeEvery);
  }
}

bool System::forceBasedRDFSampleDue(std::size_t currentCycle) const
{
  return propertyRadialDistributionFunction.has_value() && propertyRadialDistributionFunction->sampleEvery > 0uz &&
         (currentCycle % propertyRadialDistributionFunction->sampleEvery == 0uz);
}

// Whether hybrid Monte Carlo moves the atoms: all of them, the framework's included.
static bool hybridMonteCarloMovesAtoms(const System& system)
{
  const auto hasHybridMC = [](const MCMoveProbabilities& moves)
  { return moves.getProbability(Move::Types::HybridMC) > 0.0; };
  return system.numberOfHybridMCSteps > 0uz &&
         (hasHybridMC(system.mc_moves_probabilities) ||
          std::ranges::any_of(system.components, hasHybridMC, &Component::mc_moves_probabilities));
}

// What the Monte Carlo moves displace freely through space: the force on a body tells its distribution only where the
// moves sample its position, all three coordinates of it.
enum class Displacement
{
  None,
  WholeMolecules,
  Sites
};

// How the moves, other than hybrid Monte Carlo, displace the molecules of a component. Only hybrid Monte Carlo moves
// the framework: without it a flexible framework stands still, and a component without moves, such as a fixed cation,
// does as well. The force on such a site is not balanced by any sampling of its position: taken as a mobile one, it put
// the forces that hold the framework together (or keep the cation from its minimum) into g(r).
static Displacement displacementByMoves(const System& system, std::size_t componentId)
{
  // What leaves the position of a molecule as it is, or samples a part of its coordinates: the test insertions, the
  // scaling of the box, the exchange of whole configurations and of the partners of a cross-link; the rotations (of a
  // rigid molecule about its centre of mass, of a flexible one about its starting bead, and of a single atom not at
  // all); a tethered proton, which has a number of sites; and the moves of a fractional molecule, which is not sampled.
  // (The moves of the system are in the tables of all components that have moves: the reactions are looked at below,
  // for the components that take part in one, and hybrid Monte Carlo was asked for before.)
  static constexpr std::array displacesNothing{Move::Types::Widom,
                                               Move::Types::WidomCFCMC,
                                               Move::Types::WidomCBCFCMC,
                                               Move::Types::VolumeChange,
                                               Move::Types::GibbsVolume,
                                               Move::Types::AnisotropicVolumeChange,
                                               Move::Types::CrossLinkSwap,
                                               Move::Types::CrossLinkFormationScission,
                                               Move::Types::CrossLinkExchange,
                                               Move::Types::ParallelTempering,
                                               Move::Types::Rotation,
                                               Move::Types::RandomRotation,
                                               Move::Types::RotationSmartMC,
                                               Move::Types::RotationSmartMCAll,
                                               Move::Types::TetheredProtonHop,
                                               Move::Types::FractionalReinsertionCBMC,
                                               Move::Types::FractionalIdentityExchange,
                                               Move::Types::ReactionCBMC,
                                               Move::Types::ReactionConventionalCFCMC,
                                               Move::Types::ReactionConventionalCBCFCMC,
                                               Move::Types::ReactionCFCMC,
                                               Move::Types::ReactionCBCFCMC,
                                               Move::Types::HybridMC};
  static constexpr std::array displacesMolecules{
      Move::Types::Translation, Move::Types::RandomTranslation, Move::Types::TranslationSmartMC,
      Move::Types::TranslationSmartMCAll, Move::Types::TranslationRotationSmartMC};

  const Component& component = system.components[componentId];
  const auto uses = [](const MCMoveProbabilities& moves, Move::Types move) { return moves.getProbability(move) > 0.0; };
  const auto anyTableUses = [&](Move::Types move)
  {
    return uses(system.mc_moves_probabilities, move) ||
           std::ranges::any_of(system.components, [&](const Component& other)
                               { return uses(other.mc_moves_probabilities, move); });
  };

  // the moves of another component that exchange its molecules, and the reactions that it takes part in
  if (component.swappable) return Displacement::Sites;
  for (const Component& other : system.components)
  {
    if (uses(other.mc_moves_probabilities, Move::Types::IdentitySwitchCBMC) &&
        std::ranges::contains(other.identitySwitches, componentId))
      return Displacement::Sites;
  }
  const auto holds = [componentId](const std::vector<std::size_t>& stoichiometry)
  { return componentId < stoichiometry.size() && stoichiometry[componentId] != 0uz; };
  const auto takesPart = [&](const Reaction& reaction)
  { return holds(reaction.reactantStoichiometry) || holds(reaction.productStoichiometry); };
  if (std::ranges::any_of(system.reactions.list, takesPart) && std::ranges::any_of(groupMoves, anyTableUses))
    return Displacement::Sites;
  // (a fractional molecule that is inserted elsewhere and then changes places with a whole one)
  if (uses(component.mc_moves_probabilities, Move::Types::FractionalReinsertionCBMC) &&
      uses(component.mc_moves_probabilities, Move::Types::FractionalIdentityExchange))
    return Displacement::Sites;

  // (the smart translation of all molecules takes those of the components without moves of their own along)
  Displacement result = anyTableUses(Move::Types::TranslationSmartMCAll) ? Displacement::WholeMolecules
                                                                         : Displacement::None;
  for (std::size_t i = 0; i != component.mc_moves_probabilities.probabilities.size(); ++i)
  {
    const Move::Types move = static_cast<Move::Types>(i);
    if (!uses(component.mc_moves_probabilities, move) || std::ranges::contains(displacesNothing, move)) continue;
    if (!std::ranges::contains(displacesMolecules, move)) return Displacement::Sites;
    result = Displacement::WholeMolecules;
  }
  return result;
}

static constexpr std::string_view unheldFrameworkRDFReason =
    "the force-based RDF ('ComputeRDF') is not available with FIXED bonds, Urey-Bradley distances or torsions or with "
    "FIXED/RIGID bends of a framework that moves, outside a fixed or rigid group: nothing holds them, and the "
    "constraint forces are not part of the forces it uses; use stiff potentials for these terms, or make the atoms a "
    "rigid group";

std::optional<std::string> System::forceBasedRDFUnsupportedReason() const
{
  if (hasExternalField || (forceField.computePolarization && !forceField.usesEwaldFourier()))
  {
    return "the force-based RDF ('ComputeRDF') is not available with an external field or with polarization without "
           "full Ewald; use the conventional RDF ('ComputeConventionalRDF')";
  }
  // The estimator needs the force along the free displacement of each site. A rigid group carries the total force of
  // its body, in which the constraint forces cancel; an atom held by a FIXED or RIGID term outside a rigid group has
  // a constraint force of its own, which the gradients do not hold, and its g(r) converges to another limit than one.
  // That goes for the terms the dynamics holds ('distanceConstraints') and as well for those it refuses and only the
  // growth of Monte Carlo keeps ('unsupportedDynamicsConstraints': a FIXED torsion, a bend between flexible arms).
  // (A framework with such a term is refused where it moves: by the integrator of molecular dynamics at its start, and
  // here for hybrid Monte Carlo, whose move refuses it only when it is first drawn. Without it the framework stands
  // still, and is no mobile site.)
  if (framework.has_value() && framework->hasMobileAtoms() && hybridMonteCarloMovesAtoms(*this) &&
      hasUnheldConstraint(*framework))
  {
    return std::string(unheldFrameworkRDFReason);
  }
  for (const Component& component : components)
  {
    if (component.rigid || (component.distanceConstraints.empty() && component.unsupportedDynamicsConstraints.empty()))
      continue;
    return std::format(
        "the force-based RDF ('ComputeRDF') is not available with the FIXED bonds, distances or torsions or the "
        "FIXED/RIGID bends of component '{}': the constraint forces are not part of the forces it uses; use the "
        "conventional RDF ('ComputeConventionalRDF'), or make the constrained atoms a rigid group",
        component.name);
  }
  return std::nullopt;
}

static void validateRDFForces(const System& system)
{
  if (const std::optional<std::string> reason = system.forceBasedRDFUnsupportedReason())
    throw std::runtime_error(std::format("[System]: {}\n", reason.value()));
}

void System::sampleForceBasedRDFFromCurrentGradients(std::size_t currentCycle, std::size_t currentBlock,
                                                     bool movedByMoves)
{
  if (!propertyRadialDistributionFunction.has_value()) return;

  validateRDFForces(*this);

  const bool allMove = !movedByMoves || hybridMonteCarloMovesAtoms(*this);
  // (the integrator refuses such a framework as well, and the hybrid Monte Carlo move when it is first drawn: cycles
  // after the first sample)
  if (allMove && framework.has_value() && framework->hasMobileAtoms() && hasUnheldConstraint(*framework))
    throw std::runtime_error(std::format("[System]: {}\n", unheldFrameworkRDFReason));
  std::vector<Displacement> displacement(components.size(), Displacement::Sites);
  for (std::size_t i = 0; !allMove && i != components.size(); ++i) displacement[i] = displacementByMoves(*this, i);

  // the force-based estimator needs the force along the free displacement of each site: a site of a rigid molecule,
  // fragment or framework group moves with its body and carries the total force of the body (the constraint forces
  // cancel in the sum), and a fixed framework site does not move at all. A flexible molecule that is only translated
  // and rotated keeps its conformation, and is such a body as well.
  // (with the fractional molecules of a parallel reaction that are whole in the sampled state)
  std::vector<Atom> structureAtomStorage;
  std::span<const Atom> moleculeAtoms = sampledMoleculeAtoms(structureAtomStorage);
  std::span<const AtomDynamics> moleculeDynamics = spanOfMoleculeDynamics();
  std::vector<double3> moleculeGradients(moleculeAtoms.size());
  std::vector<std::uint8_t> moleculeFixed(moleculeAtoms.size());
  for (const Molecule& molecule : moleculeData)
  {
    const Component& component = components[molecule.componentId];
    const bool oneBody = component.rigid || displacement[molecule.componentId] == Displacement::WholeMolecules;
    std::vector<double3> bodyGradients(oneBody ? 1uz : component.fragmentGraph.fragments.size());
    std::vector<std::optional<std::size_t>> bodyOfAtom(molecule.numberOfAtoms);
    for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
    {
      bodyOfAtom[i] = oneBody ? std::optional<std::size_t>(0uz) : component.rigidFragmentContaining(i);
      if (bodyOfAtom[i].has_value()) bodyGradients[*bodyOfAtom[i]] += moleculeDynamics[molecule.atomIndex + i].gradient;
    }
    for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
    {
      moleculeGradients[molecule.atomIndex + i] =
          bodyOfAtom[i].has_value() ? bodyGradients[*bodyOfAtom[i]] : moleculeDynamics[molecule.atomIndex + i].gradient;
      moleculeFixed[molecule.atomIndex + i] = displacement[molecule.componentId] == Displacement::None;
    }
  }

  std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
  std::span<const AtomDynamics> frameworkDynamics = spanOfFrameworkDynamics();
  std::vector<double3> frameworkGradients(frameworkAtoms.size());
  std::vector<std::uint8_t> frameworkMobile(frameworkAtoms.size());
  if (allMove && framework.has_value() && frameworkDynamics.size() == frameworkAtoms.size())
  {
    std::vector<double3> groupGradients(framework->groups.size());
    for (std::size_t i = 0; i != frameworkAtoms.size(); ++i)
    {
      if (framework->isMixed() && i < framework->atomGroupIds.size() &&
          framework->groups[framework->atomGroupIds[i]].isRigidBody())
      {
        groupGradients[framework->atomGroupIds[i]] += frameworkDynamics[i].gradient;
      }
    }
    for (std::size_t i = 0; i != frameworkAtoms.size(); ++i)
    {
      if (framework->isFlexibleAtom(i))
      {
        frameworkGradients[i] = frameworkDynamics[i].gradient;
        frameworkMobile[i] = 1;
      }
      else if (framework->isMixed() && !framework->isFixedAtom(i) && i < framework->atomGroupIds.size() &&
               framework->groups[framework->atomGroupIds[i]].isRigidBody())
      {
        frameworkGradients[i] = groupGradients[framework->atomGroupIds[i]];
        frameworkMobile[i] = 1;
      }
    }
  }

  propertyRadialDistributionFunction->sample(simulationBox, beta, frameworkAtoms, frameworkGradients, frameworkMobile,
                                             moleculeAtoms, moleculeGradients, currentCycle, currentBlock, weight(),
                                             moleculeFixed);
}

void System::sampleForceBasedRDFWithFullGradients(std::size_t currentCycle, std::size_t currentBlock)
{
  if (!forceBasedRDFSampleDue(currentCycle)) return;

  validateRDFForces(*this);

  // The MC driver owns the incremental energies. Sampling only needs the gradients.
  const RunningEnergy savedRunningEnergies = runningEnergies;
  precomputeTotalGradients();
  runningEnergies = savedRunningEnergies;

  sampleForceBasedRDFFromCurrentGradients(currentCycle, currentBlock, true);
}

void System::setPropertyMSD(const std::optional<PropertyMeanSquaredDisplacement>& msd)
{
  propertyMSD.reset();  // None clears the property
  if (msd.has_value())
  {
    propertyMSD = PropertyMeanSquaredDisplacement(numberOfMoleculesPerComponent, moleculeData.size(), timeStep,
                                                  msd->numberOfBlockElementsMSD, msd->sampleEvery, msd->writeEvery);
  }
}

void System::setPropertyRadicalWaitingTimes(const std::optional<PropertyRadicalWaitingTimes>& property)
{
  propertyRadicalWaitingTimes.reset();  // None clears the property
  if (property.has_value())
  {
    propertyRadicalWaitingTimes = PropertyRadicalWaitingTimes(property->binsPerDecade, property->writeEvery);
  }
}

void System::setPropertyPolymerChains(const std::optional<PropertyPolymerChains>& property)
{
  propertyPolymerChains.reset();  // None clears the property
  if (property.has_value())
  {
    propertyPolymerChains =
        PropertyPolymerChains(property->sampleEvery, property->writeEvery, property->sampling, property->lagSteps,
                              property->numberOfConversionBins, property->minimumLength, property->massWeighted);
  }
}

void System::setPropertyVACF(const std::optional<PropertyVelocityAutoCorrelationFunction>& vacf)
{
  propertyVACF.reset();  // None clears the property
  if (vacf.has_value())
  {
    propertyVACF = PropertyVelocityAutoCorrelationFunction(numberOfMoleculesPerComponent, moleculeData.size(), timeStep,
                                                           vacf->numberOfBuffersVACF, vacf->bufferLengthVACF,
                                                           vacf->sampleEvery, vacf->writeEvery);
  }
}

void System::initializeMoleculeProperties(std::size_t numberOfBlocks, bool timeAxisInPicoseconds)
{
  const bool anyProperties = std::ranges::any_of(
      components, [](const Component& component) { return component.moleculePropertiesSettings.has_value(); });
  const bool anyShape = std::ranges::any_of(
      components, [](const Component& component) { return component.moleculeShapeSettings.has_value(); });
  const bool anyBackbone = std::ranges::any_of(
      components, [](const Component& component) { return component.moleculeBackboneSettings.has_value(); });
  const bool anyEndToEndACF = std::ranges::any_of(
      components, [](const Component& component) { return component.endToEndACFSettings.has_value(); });

  propertyMoleculeProperties.reset();
  propertyMoleculeShape.reset();
  propertyMoleculeBackbone.reset();
  propertyEndToEndACF.reset();

  if (anyProperties)
  {
    propertyMoleculeProperties = PropertyMoleculeProperties(numberOfBlocks, components);
  }
  if (anyShape)
  {
    propertyMoleculeShape = PropertyMoleculeShape(numberOfBlocks, forceField, components);
  }
  if (anyBackbone)
  {
    propertyMoleculeBackbone = PropertyMoleculeBackbone(numberOfBlocks, components);
  }
  if (anyEndToEndACF)
  {
    // a non-positive time step makes the autocorrelation function report its lags in cycles
    propertyEndToEndACF = PropertyEndToEndAutoCorrelationFunction(components, numberOfMoleculesPerComponent,
                                                                  moleculeData.size(),
                                                                  timeAxisInPicoseconds ? timeStep : 0.0);
  }
}

void System::completeMoleculeProperties(std::size_t numberOfBlocks, bool timeAxisInPicoseconds)
{
  const auto asked = [&](const auto& settingsOf)
  { return std::ranges::any_of(components, [&](const Component& c) { return settingsOf(c).has_value(); }); };

  // An analysis is made for the components as they are now, and what is held is kept where it is the same analysis:
  // the settings of every component as the analysis took them (it bounds some of them, and leaves out a component
  // it has nothing to sample of), and the number of blocks. Only whether a component had settings was looked at: a
  // bin count, a range, a sampling interval or the mass weighting changed between two drivers was not taken up, and
  // the analysis went on with the settings of the first driver. An analysis that no component asks for any more is
  // dropped: it was kept, and sampled by the next driver as well.
  const auto bring = [&](auto& held, bool isAsked, auto&& make, auto&& same)
  {
    if (!isAsked)
    {
      held.reset();
      return;
    }
    auto candidate = make();
    if (!held.has_value() || !same(*held, candidate)) held = std::move(candidate);
  };
  const auto sameHistograms = [](const auto& a, const auto& b)
  { return a.numberOfBlocks == b.numberOfBlocks && a.settingsPerComponent == b.settingsPerComponent; };

  bring(propertyMoleculeProperties, asked([](const Component& c) -> const auto& { return c.moleculePropertiesSettings; }),
        [&] { return PropertyMoleculeProperties(numberOfBlocks, components); }, sameHistograms);
  bring(propertyMoleculeShape, asked([](const Component& c) -> const auto& { return c.moleculeShapeSettings; }),
        [&] { return PropertyMoleculeShape(numberOfBlocks, forceField, components); }, sameHistograms);
  bring(propertyMoleculeBackbone, asked([](const Component& c) -> const auto& { return c.moleculeBackboneSettings; }),
        [&] { return PropertyMoleculeBackbone(numberOfBlocks, components); }, sameHistograms);
  // (the correlation function has its lags in picoseconds for molecular dynamics and in cycles for Monte Carlo, and
  // holds a history per molecule: one of another time axis or of other numbers of molecules is made again)
  bring(propertyEndToEndACF, asked([](const Component& c) -> const auto& { return c.endToEndACFSettings; }),
        [&]
        {
          return PropertyEndToEndAutoCorrelationFunction(components, numberOfMoleculesPerComponent,
                                                         moleculeData.size(), timeAxisInPicoseconds ? timeStep : 0.0);
        },
        [](const auto& a, const auto& b)
        {
          return a.settingsPerComponent == b.settingsPerComponent && a.timeStep == b.timeStep &&
                 a.numberOfMoleculesPerComponent == b.numberOfMoleculesPerComponent &&
                 a.numberOfParticles == b.numberOfParticles;
        });
}

namespace
{
/// The column names of the log of the accepted moves.
std::string_view acceptedEnergyHeader(const System& system)
{
  return system.usesMBX() ? mbxAcceptedEnergyHeader(system.mbx.flexibleWater)
                          : "type,component,N,total,hg_VDW,gg_VDW,tail,hg_Charge,gg_Charge,E_ewald,E_diff,Pacc\n";
}

/// The column names of the log of the Widom insertions.
std::string_view widomEnergyHeader(const System& system)
{
  return system.usesMBX() ? mbxWidomEnergyHeader()
                          : "component,N,trial_N,current_total,trial_total,hg_VDW,gg_VDW,tail,hg_Charge,gg_Charge,"
                            "E_ewald,E_insert,weight,weighted_E_insert\n";
}
}  // namespace

void System::configureEnergyTermsLog(std::string filePath, bool append)
{
  energyTermsLogSink = EnergyTermsLogSink{};
  if (usesMBX() && (mbx.acceleration.espValidationEvery || mbx.acceleration.pcgLogEvery))
    energyTermsLogSink.numerical = openMBXValidationLog(filePath, append, energyTermsLogSink.numericalPath);
  if (!writeEnergyLog) return;

  const std::filesystem::path path = std::filesystem::path(std::move(filePath)).lexically_normal();
  if (path.empty())
  {
    throw std::invalid_argument("Energy-terms log path must not be empty");
  }

  std::error_code error;
  if (!path.parent_path().empty())
  {
    std::filesystem::create_directories(path.parent_path(), error);
    if (error)
    {
      throw std::runtime_error(std::format("Unable to create energy-terms output directory '{}': {}",
                                           path.parent_path().string(), error.message()));
    }
  }

  bool existingContent = false;
  if (append)
  {
    const bool exists = std::filesystem::exists(path, error);
    if (error)
    {
      throw std::runtime_error(
          std::format("Unable to inspect energy-terms log '{}': {}", path.string(), error.message()));
    }
    if (exists)
    {
      existingContent = std::filesystem::file_size(path, error) > 0;
      if (error)
      {
        throw std::runtime_error(
            std::format("Unable to inspect energy-terms log '{}': {}", path.string(), error.message()));
      }
    }
  }

  const std::ios::openmode mode = std::ios::out | (append ? std::ios::app : std::ios::trunc);
  auto stream = std::make_unique<std::ofstream>(path, mode);
  if (!*stream)
  {
    throw std::runtime_error(std::format("Unable to open energy-terms log '{}'", path.string()));
  }

  energyTermsLogSink.filePath = path.string();
  energyTermsLogSink.headerWritten = existingContent;
  energyTermsLogSink.stream = std::move(stream);

  if (!energyTermsLogSink.headerWritten)
  {
    *energyTermsLogSink.stream << acceptedEnergyHeader(*this);
    std::flush(*energyTermsLogSink.stream);
    energyTermsLogSink.headerWritten = true;
  }

  const bool hasConventionalWidom = std::ranges::any_of(components, [](const Component& component) {
    return component.mc_moves_probabilities.getProbability(Move::Types::Widom) > 0.0;
  });
  if (!hasConventionalWidom) return;

  const std::filesystem::path widomPath = path.parent_path() / std::format("widom_{}", path.filename().string());
  bool existingWidomContent = false;
  if (append)
  {
    const bool exists = std::filesystem::exists(widomPath, error);
    if (error)
    {
      throw std::runtime_error(
          std::format("Unable to inspect Widom energy-terms log '{}': {}", widomPath.string(), error.message()));
    }
    if (exists)
    {
      existingWidomContent = std::filesystem::file_size(widomPath, error) > 0;
      if (error)
      {
        throw std::runtime_error(
            std::format("Unable to inspect Widom energy-terms log '{}': {}", widomPath.string(), error.message()));
      }
    }
  }

  auto widomStream = std::make_unique<std::ofstream>(widomPath, mode);
  if (!*widomStream)
  {
    throw std::runtime_error(std::format("Unable to open Widom energy-terms log '{}'", widomPath.string()));
  }
  energyTermsLogSink.widomFilePath = widomPath.string();
  energyTermsLogSink.widomHeaderWritten = existingWidomContent;
  energyTermsLogSink.widomStream = std::move(widomStream);

  if (!energyTermsLogSink.widomHeaderWritten)
  {
    *energyTermsLogSink.widomStream << widomEnergyHeader(*this);
    std::flush(*energyTermsLogSink.widomStream);
    energyTermsLogSink.widomHeaderWritten = true;
  }
}

void System::flushEnergyTermsLog() const
{
  if (energyTermsLogSink.numerical)
  {
    std::flush(*energyTermsLogSink.numerical);
    if (!*energyTermsLogSink.numerical) throw std::runtime_error("Failed to flush MBX validation rows");
  }
  if (energyTermsLogSink.stream)
  {
    std::flush(*energyTermsLogSink.stream);
    if (mbx.acceleration.bufferedEnergyLog && !*energyTermsLogSink.stream)
      throw std::runtime_error(std::format("Unable to flush accepted energies to '{}'", energyTermsLogSink.filePath));
  }
  if (energyTermsLogSink.widomStream) std::flush(*energyTermsLogSink.widomStream);
  if (auto& f = energyTermsLogSink.hostGuestStream; f && !f->flush())
    throw std::runtime_error("Failed to flush host-guest components");
  if (auto& f = energyTermsLogSink.uffPerfStream; f && !f->flush())
    throw std::runtime_error("Failed to flush UFF performance log");
  if (auto& f = energyTermsLogSink.uffTraceStream; f && !f->flush())
    throw std::runtime_error("Failed to flush UFF trace log");
  if (auto& f = energyTermsLogSink.uffXyzStream; f && !f->flush())
    throw std::runtime_error("Failed to flush UFF coordinates");
}

void System::writeAcceptedEnergyLog(std::string_view moveType, std::size_t componentId,
                                    const RunningEnergy& totalEnergy, std::span<const double> mbxTerms,
                                    double energyDifference, double acceptanceProbability) const
{
  if (!writeEnergyLog) return;
  if (usesMBX()) requireMBXEnergyTerms(mbxTerms, "Accepted");

  std::ostream& target = energyTermsLogSink.stream ? static_cast<std::ostream&>(*energyTermsLogSink.stream) : std::cerr;
  std::osyncstream output(target);
  if (!energyTermsLogSink.headerWritten)
  {
    output << acceptedEnergyHeader(*this);
    energyTermsLogSink.headerWritten = true;
  }

  const bool allComponents = componentId == std::numeric_limits<std::size_t>::max();
  const std::string component = allComponents ? std::string{"all"} : std::to_string(componentId);
  const std::size_t moleculeCount =
      allComponents ? numberOfMolecules() : numberOfIntegerMoleculesPerComponent.at(componentId);
  output << std::setprecision(17) << moveType << ',' << component << ',' << moleculeCount << ','
         << totalEnergy.potentialEnergy() << ',';

  if (usesMBX())
  {
    writeMBXEnergyColumns(output, totalEnergy, mbxTerms, mbx.flexibleWater);
  }
  else
  {
    output << totalEnergy.frameworkMoleculeVDW << ',' << totalEnergy.moleculeMoleculeVDW << ',' << totalEnergy.tail
           << ',' << totalEnergy.frameworkMoleculeCharge << ',' << totalEnergy.moleculeMoleculeCharge << ','
           << totalEnergy.ewald_fourier + totalEnergy.ewald_self + totalEnergy.ewald_exclusion << ',';
  }
  output << energyDifference << ',' << acceptanceProbability << '\n';
  output.emit();
  if (!mbx.acceleration.bufferedEnergyLog || !energyTermsLogSink.stream)
    target.flush();
  else if (!output)
    throw std::runtime_error(std::format("Unable to write accepted energies to '{}'", energyTermsLogSink.filePath));
}

void System::writeWidomEnergyLog(std::size_t componentId, const RunningEnergy& trialTotalEnergy,
                                 std::span<const double> mbxTerms, double insertionEnergy,
                                 double widomWeight) const
{
  if (!writeEnergyLog) return;
  if (usesMBX()) requireMBXEnergyTerms(mbxTerms, "Widom");

  std::ostream& target = energyTermsLogSink.widomStream
                             ? static_cast<std::ostream&>(*energyTermsLogSink.widomStream)
                             : std::cerr;
  std::osyncstream output(target);
  if (!energyTermsLogSink.widomHeaderWritten)
  {
    output << widomEnergyHeader(*this);
    energyTermsLogSink.widomHeaderWritten = true;
  }

  const std::size_t moleculeCount = numberOfIntegerMoleculesPerComponent.at(componentId);
  if (moleculeCount == std::numeric_limits<std::size_t>::max())
  {
    throw std::overflow_error("Widom trial molecule count cannot be represented");
  }
  output << std::setprecision(17) << componentId << ',' << moleculeCount << ',' << moleculeCount + 1 << ','
         << runningEnergies.potentialEnergy() << ',' << trialTotalEnergy.potentialEnergy() << ',';

  if (usesMBX())
  {
    writeMBXEnergyColumns(output, trialTotalEnergy, mbxTerms, false);
  }
  else
  {
    output << trialTotalEnergy.frameworkMoleculeVDW << ',' << trialTotalEnergy.moleculeMoleculeVDW << ','
           << trialTotalEnergy.tail << ',' << trialTotalEnergy.frameworkMoleculeCharge << ','
           << trialTotalEnergy.moleculeMoleculeCharge << ','
           << trialTotalEnergy.ewald_fourier + trialTotalEnergy.ewald_self + trialTotalEnergy.ewald_exclusion << ',';
  }
  output << insertionEnergy << ',' << widomWeight << ',' << insertionEnergy * widomWeight << '\n';
  output.emit();
  target.flush();
}

Archive<std::ofstream>& operator<<(Archive<std::ofstream>& archive, const System& s)
{
  if (s.mbx.acceleration.bufferedEnergyLog) s.flushEnergyTermsLog();
  s.releaseMBXCachesForCheckpoint();

  archive << s.versionNumber;

  archive << s.temperature;
  archive << s.pressure;
  archive << s.input_pressure;
  archive << s.pressureTensorDiagonal;
  archive << s.input_pressureTensorDiagonal;
  archive << s.beta;
  archive << static_cast<std::uint8_t>(s.cellMinimizationType);
  archive << static_cast<std::uint8_t>(s.monoclinicAngleType);

  archive << s.heliumVoidFraction;

  archive << s.numberOfFrameworks;
  archive << s.numberOfFrameworkAtoms;
  archive << s.numberOfRigidFrameworkAtoms;

  archive << s.framework;
  archive << s.components;

  archive << s.equationOfState;
  archive << static_cast<std::uint8_t>(s.molecularDynamicsEnsemble);
  archive << s.thermostat;
  archive << s.thermobarostat;

  archive << s.loadings;

  archive << s.swappableComponents;
  archive << s.initialNumberOfMolecules;

  archive << s.numberOfMoleculesPerComponent;
  archive << s.numberOfIntegerMoleculesPerComponent;
  archive << s.numberOfFractionalMoleculesPerComponent;
  archive << s.numberOfGCFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfPairGCFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfPairSwapFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfGibbsFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC;
  archive << s.numberOfReactionFractionalMoleculesPerComponent_CFCMC;

  archive << s.idealGasEnergiesPerComponent;

  archive << s.forceField;
  archive << s.hasExternalField;

  archive << s.numberOfPseudoAtoms;
  archive << s.totalNumberOfPseudoAtoms;

  archive << s.translationalCenterOfMassConstraint;
  archive << s.translationalDegreesOfFreedom;
  archive << s.rotationalDegreesOfFreedom;

  archive << s.timeStep;

  archive << s.simulationBox;
  archive << s.containsTheFractionalMoleculeOfComponent;

  archive << s.atomData;
  archive << s.atomDynamics;
  archive << s.moleculeData;
  archive << s.groupData;
  archive << s.frameworkGroupData;
  archive << s.electricPotential;
  archive << s.electricField;
  archive << s.electricFieldNew;

  archive << s.conservedEnergy;
  archive << s.referenceEnergy;
  archive << s.accumulatedDrift;
  archive << s.polymerRampWork;
  archive << s.polymerReactionJumps;
  archive << s.polymerRampWasActive;

  archive << s.rigidEnergies;
  archive << s.runningEnergies;

  archive << s.currentExcessPressureTensor;
  archive << s.currentEnergyStatus;

  archive << s.numberOfHybridMCSteps;

  archive << s.eik_xy;
  archive << s.eik_x;
  archive << s.eik_y;
  archive << s.eik_z;
  archive << s.storedEik;
  archive << s.fixedFrameworkStoredEik;
  archive << s.trialEik;
  archive << s.CoulombicFourierEnergySingleIon;
  archive << s.netCharge;
  archive << s.netChargeFramework;
  archive << s.netChargeAdsorbates;
  archive << s.netChargePerComponent;

  archive << s.mc_moves_probabilities;
  archive << s.mc_moves_statistics;
  archive << s.mc_moves_cputime;

  archive << s.reactions;
  archive << s.tmmc;
  archive << s.crossLinks;
  archive << s.polymerLinks;

  archive << s.averageEnergies;
  archive << s.averageLoadings;
  archive << s.averageEnthalpiesOfAdsorption;
  archive << s.averagePartialMolarProperties;
  archive << s.averageTemperature;
  archive << s.averageTranslationalTemperature;
  archive << s.averageRotationalTemperature;
  archive << s.averagePressure;
  archive << s.averageSimulationBox;
  archive << s.propertyElasticConstantsFluctuation;
  archive << s.elasticConstantsSampleEvery;

  archive << s.samplePDBMovie;

  archive << s.propertyConventionalRadialDistributionFunction;
  archive << s.propertyRadialDistributionFunction;
  archive << s.propertyDensityGrid;
  archive << s.averageEnergyHistogram;
  archive << s.averageNumberOfMoleculesHistogram;
  archive << s.propertyMoleculeProperties;
  archive << s.propertyMoleculeShape;
  archive << s.propertyMoleculeBackbone;
  archive << s.propertyMSD;
  archive << s.propertyVACF;
  archive << s.propertyEndToEndACF;
  archive << s.writeLammpsData;

  archive << s.propertyNumberOfMoleculesEvolution;
  archive << s.propertyVolumeEvolution;
  archive << s.propertyConservedEnergyEvolution;

  archive << s.soluteTemperingComponent;
  archive << s.soluteTemperingLambda;

  archive << s.hybridMCUseForceEngine;
  archive << s.forceEngineSettings;
  archive << s.propertyRadicalWaitingTimes;

  archive << s.referenceSimulationBox;
  archive << s.atomTags;
  archive << s.initialVelocities;
  archive << s.propertyPolymerChains;
  archive << s.printMoveStatistics;  // (version 2)

  // 'interpolationGrids' and 'externalFieldInterpolationGrid' are intentionally not serialized:
  // they are derived data that can dominate the checkpoint size and are rebuilt deterministically
  // on restart (MonteCarlo/MolecularDynamics::createInterpolationGrids).

  // (version 3, the one after RASPA 3.1.0: the energy log, the heat of adsorption at zero loading, the MBX state
  // and the energy-biased insertion)
  archive << s.writeEnergyLog;
  archive << s.computeZeroLoadingHeatOfAdsorption;
  s.writeMBXArchive(archive);
  archive << s.energyBiasSettings << s.componentEnergyBiasEnabled;

#if DEBUG_ARCHIVE
  archive << static_cast<std::uint64_t>(0x6f6b6179);  // magic number 'okay' in hex
#endif

  return archive;
}

Archive<std::ifstream>& operator>>(Archive<std::ifstream>& archive, System& s)
{
  return System::readArchive(archive, s, false);
}

Archive<std::ifstream>& System::readArchive(Archive<std::ifstream>& archive, System& s, bool forMinimization)
{
  std::uint64_t versionNumber;
  archive >> versionNumber;
  if (versionNumber > s.versionNumber)
  {
    const std::source_location& location = std::source_location::current();
    throw std::runtime_error(
        std::format("Invalid version reading 'System' at line {} in file {}\n", location.line(), location.file_name()));
  }

  archive >> s.temperature;
  archive >> s.pressure;
  archive >> s.input_pressure;
  archive >> s.pressureTensorDiagonal;
  archive >> s.input_pressureTensorDiagonal;
  archive >> s.beta;
  {
    std::uint8_t cellMinimizationType;
    std::uint8_t monoclinicAngleType;
    archive >> cellMinimizationType;
    archive >> monoclinicAngleType;
    s.cellMinimizationType = static_cast<CellMinimizationType>(cellMinimizationType);
    s.monoclinicAngleType = static_cast<MonoclinicAngleType>(monoclinicAngleType);
  }

  archive >> s.heliumVoidFraction;

  archive >> s.numberOfFrameworks;
  archive >> s.numberOfFrameworkAtoms;
  archive >> s.numberOfRigidFrameworkAtoms;

  archive >> s.framework;
  archive >> s.components;

  archive >> s.equationOfState;
  {
    std::uint8_t molecularDynamicsEnsemble;
    archive >> molecularDynamicsEnsemble;
    s.molecularDynamicsEnsemble = static_cast<MolecularDynamicsEnsemble>(molecularDynamicsEnsemble);
  }
  archive >> s.thermostat;
  archive >> s.thermobarostat;

  archive >> s.loadings;

  archive >> s.swappableComponents;
  archive >> s.initialNumberOfMolecules;

  archive >> s.numberOfMoleculesPerComponent;
  archive >> s.numberOfIntegerMoleculesPerComponent;
  archive >> s.numberOfFractionalMoleculesPerComponent;
  archive >> s.numberOfGCFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfPairGCFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfPairSwapFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfGibbsFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC;
  archive >> s.numberOfReactionFractionalMoleculesPerComponent_CFCMC;

  archive >> s.idealGasEnergiesPerComponent;

  archive >> s.forceField;
  s.forceField.hasPermanentDipoles = s.hasBondDipoles();
  archive >> s.hasExternalField;

  archive >> s.numberOfPseudoAtoms;
  archive >> s.totalNumberOfPseudoAtoms;

  archive >> s.translationalCenterOfMassConstraint;
  archive >> s.translationalDegreesOfFreedom;
  archive >> s.rotationalDegreesOfFreedom;

  archive >> s.timeStep;

  archive >> s.simulationBox;
  archive >> s.containsTheFractionalMoleculeOfComponent;

  archive >> s.atomData;
  archive >> s.atomDynamics;
  archive >> s.moleculeData;
  archive >> s.groupData;
  s.groupDataInUse = !s.groupData.empty();
  archive >> s.frameworkGroupData;
  archive >> s.electricPotential;
  archive >> s.electricField;
  archive >> s.electricFieldNew;

  archive >> s.conservedEnergy;
  archive >> s.referenceEnergy;
  archive >> s.accumulatedDrift;
  archive >> s.polymerRampWork;
  archive >> s.polymerReactionJumps;
  archive >> s.polymerRampWasActive;

  archive >> s.rigidEnergies;
  archive >> s.runningEnergies;

  archive >> s.currentExcessPressureTensor;
  archive >> s.currentEnergyStatus;

  archive >> s.numberOfHybridMCSteps;

  archive >> s.eik_xy;
  archive >> s.eik_x;
  archive >> s.eik_y;
  archive >> s.eik_z;
  archive >> s.storedEik;
  archive >> s.fixedFrameworkStoredEik;
  s.mobileFrameworkFieldEik.clear();
  archive >> s.trialEik;
  archive >> s.CoulombicFourierEnergySingleIon;
  archive >> s.netCharge;
  archive >> s.netChargeFramework;
  archive >> s.netChargeAdsorbates;
  archive >> s.netChargePerComponent;

  archive >> s.mc_moves_probabilities;
  archive >> s.mc_moves_statistics;
  archive >> s.mc_moves_cputime;

  archive >> s.reactions;
  archive >> s.tmmc;
  if (!s.tmmc.lambdaGrid.empty())
  {
    auto& probe = s.components.at(s.tmmcComponent());
    probe.lambdaGC.physicalLambda = s.tmmc.lambdaGrid;
    probe.lambdaGC.vdwOnlyGrid = vdwOnlyProbe(s.forceField, probe);
  }
  archive >> s.crossLinks;
  archive >> s.polymerLinks;

  archive >> s.averageEnergies;
  archive >> s.averageLoadings;
  archive >> s.averageEnthalpiesOfAdsorption;
  archive >> s.averagePartialMolarProperties;
  archive >> s.averageTemperature;
  archive >> s.averageTranslationalTemperature;
  archive >> s.averageRotationalTemperature;
  archive >> s.averagePressure;
  archive >> s.averageSimulationBox;
  archive >> s.propertyElasticConstantsFluctuation;
  archive >> s.elasticConstantsSampleEvery;

  archive >> s.samplePDBMovie;

  archive >> s.propertyConventionalRadialDistributionFunction;
  archive >> s.propertyRadialDistributionFunction;
  archive >> s.propertyDensityGrid;
  archive >> s.averageEnergyHistogram;
  archive >> s.averageNumberOfMoleculesHistogram;
  archive >> s.propertyMoleculeProperties;
  archive >> s.propertyMoleculeShape;
  archive >> s.propertyMoleculeBackbone;
  archive >> s.propertyMSD;
  archive >> s.propertyVACF;
  archive >> s.propertyEndToEndACF;
  archive >> s.writeLammpsData;

  archive >> s.propertyNumberOfMoleculesEvolution;
  archive >> s.propertyVolumeEvolution;
  archive >> s.propertyConservedEnergyEvolution;

  archive >> s.soluteTemperingComponent;
  archive >> s.soluteTemperingLambda;
  archive >> s.hybridMCUseForceEngine;
  archive >> s.forceEngineSettings;
  archive >> s.propertyRadicalWaitingTimes;
  // the engine itself is derived state, rebuilt by the first hybrid MC move
  s.hybridMCForceEngine.reset();

  archive >> s.referenceSimulationBox;

  archive >> s.atomTags;
  s.rebuildAtomIndexOfTag();
  s.checkAtomTags();

  archive >> s.initialVelocities;
  archive >> s.propertyPolymerChains;
  // (version 2; a run continued from a restart printed the move statistics it was told to leave out)
  if (versionNumber >= 2) archive >> s.printMoveStatistics;

  // archive >> s.columnNumberOfGridPoints;
  // archive >> s.columnTotalPressure;
  // archive >> s.columnPressureGradient;
  // archive >> s.columnVoidFraction;
  // archive >> s.columnParticleDensity;
  // archive >> s.columnEntranceVelocity;
  // archive >> s.columnLength;
  // archive >> s.columnTimeStep;
  // archive >> s.columnNumberOfTimeSteps;
  // archive >> s.columnAutoNumberOfTimeSteps;
  // archive >> s.mixturePredictionMethod;
  // archive >> s.pressure_range;
  // archive >> s.numberOfCarrierGases;
  // archive >> s.carrierGasComponent;
  // archive >> s.maxIsothermTerms;

  // The interpolation grids are not stored in the archive; size the empty containers here and let
  // the driver's restart path rebuild them (createInterpolationGrids).
  s.interpolationGrids =
      std::vector<std::optional<InterpolationEnergyGrid>>(s.forceField.pseudoAtoms.size() + 1, std::nullopt);
  s.externalFieldInterpolationGrid = std::nullopt;
  s.energyBiasSettings = {};
  s.energyBiasInputSpecified = false;
  s.componentEnergyBiasEnabled.assign(s.components.size(), std::nullopt);
  s.energyBiasGrids.assign(s.components.size(), std::nullopt);
  s.energyBiasReferenceFrameworkPositions.clear();
  s.energyBiasReferenceBox = {};
  s.energyBiasFrameworkMovesSinceRebuild = 0;
  s.energyBiasRebuildCount = 0;
  s.energyBiasGridsFixed = false;

  // Derived quantities: rebuild the aggregated tail-correction counts from the restored atoms, and
  // the temperature-dependent constants of the CBMC growth plans (lookahead-guide tables, base-coupling
  // estimates), which are not stored in the archive.
  s.computeTailCorrectionCounts();
  s.prepareGrowthPlans();
  // The CBMC conformation reservoirs and the recoil-growth reference conformations are not stored either
  // (Component), and the components read above are fresh objects: rebuild them, as the constructor does. Both
  // builds use fixed seeds and isolated molecules, so they give back the conformations of the original run.
  s.buildConformationReservoirs();
  s.buildRecoilReferenceConformations();
  // The components were rebuilt on reading, with the distance constraints of their FIXED bonds: a file written
  // before these has the degrees of freedom of the unconstrained molecules in its totals and in its thermostat.
  s.reconcileDegreesOfFreedom();
  // An activated polymerization table stores its state only: the per-group types and initial states and the
  // derived term lists are rebuilt from the components and the restored atoms (as the Polymerization driver
  // does on its restart path), so a System read on its own evaluates its polymer terms.
  if (s.polymerLinks.activated)
  {
    s.polymerLinks.activate(s.components, s.numberOfMoleculesPerComponent);
    s.polymerLinks.rebuild(s.forceField, s.components, s.numberOfMoleculesPerComponent, s.spanOfMoleculeAtoms());
  }

  // (version 3, the one after RASPA 3.1.0: the energy log, the heat of adsorption at zero loading, the MBX state
  // and the energy-biased insertion. The numbers 4 and 5 that the last two had during the development were never in
  // a release. A file of RASPA 3.1.0 has none of this.)
  s.writeEnergyLog = false;
  s.computeZeroLoadingHeatOfAdsorption = false;
  s.acceptedLogSnapshotFlushes = 0;
  if (versionNumber >= 3)
  {
    archive >> s.writeEnergyLog;
    archive >> s.computeZeroLoadingHeatOfAdsorption;
  }
  s.readMBXArchive(archive, versionNumber >= 3, forMinimization);
  if (versionNumber >= 3)
  {
    archive >> s.energyBiasSettings >> s.componentEnergyBiasEnabled;
    if (s.componentEnergyBiasEnabled.size() != s.components.size())
      s.componentEnergyBiasEnabled.resize(s.components.size(), std::nullopt);
  }
  // The cell lists describe the atoms they were built from, and are current by their count, cut-off and box alone: a
  // system read into one that was in use (with as many atoms in the same box) kept the list of its old positions
  s.invalidateCellList();
  s.invalidateFrameworkCellList();

#if DEBUG_ARCHIVE
  std::uint64_t magicNumber;
  archive >> magicNumber;
  if (magicNumber != static_cast<std::uint64_t>(0x6f6b6179))
  {
    throw std::runtime_error(std::format("System: Error in binary restart\n"));
  }
#endif

  return archive;
}

bool System::applyInitialVelocities()
{
  bool applied{false};
  std::vector<std::size_t> moleculeOfComponent(components.size(), 0uz);
  std::span<const Atom> atoms = spanOfMoleculeAtoms();
  std::span<AtomDynamics> dynamics = spanOfMoleculeDynamics();
  std::size_t index{};
  std::size_t groupIndex{};
  for (Molecule& molecule : moleculeData)
  {
    const std::size_t componentId = molecule.componentId;
    const Component& component = components[componentId];
    // the molecules read from the file are the first integer molecules of their component
    const std::size_t slot = moleculeOfComponent[componentId]++;
    const std::size_t numberOfFractional = numberOfFractionalMoleculesPerComponent[componentId];
    if (componentId < initialVelocities.size() && slot >= numberOfFractional)
    {
      const std::size_t first = (slot - numberOfFractional) * molecule.numberOfAtoms;
      if (first + molecule.numberOfAtoms <= initialVelocities[componentId].size())
      {
        Integrators::setMoleculeVelocities(
            molecule, atoms.subspan(index, molecule.numberOfAtoms), dynamics.subspan(index, molecule.numberOfAtoms),
            component, spanOfGroupData(), groupIndex,
            std::span<const double3>(initialVelocities[componentId]).subspan(first, molecule.numberOfAtoms));
        applied = true;
      }
    }
    if (component.isSemiFlexible()) groupIndex += component.numberOfRigidFragments();
    index += molecule.numberOfAtoms;
  }
  initialVelocities.clear();
  return applied;
}

nlohmann::json System::moleculeCoordinatesJSON() const
{
  nlohmann::json json;

  if (!framework.has_value())
  {
    json["SimulationBox"] = simulationBox;
  }

  for (std::size_t component_id = 0; component_id < components.size(); ++component_id)
  {
    std::vector<double3> positions{};

    if (numberOfMoleculesPerComponent[component_id] > 0)
    {
      positions = spanOfIntegerAtomsOfComponent(component_id) | std::views::transform(&Atom::position) |
                  std::ranges::to<std::vector>();
    }
    json[components[component_id].name] = positions;
  }

  return json;
}

void System::writeProductionFrame(std::size_t systemId, std::size_t completedCycle) const
{
  const auto option = mbx.acceleration.requested.find("MBXWriteProductionFrames");
  if (option == mbx.acceleration.requested.end() || !option->second) return;

  auto frame = moleculeCoordinatesJSON();
  frame["SimulationBox"] = simulationBox;
  frame["production_cycle"] = completedCycle;
  if (energyTermsLogSink.stream)
  {
    // The logical position includes buffered rows without flushing the accepted-move log.
    const auto end = energyTermsLogSink.stream->tellp();
    if (end >= 0) frame["accepted_energy_log_bytes"] = static_cast<std::streamoff>(end);
  }
  std::filesystem::create_directories("production_frames");
  const std::string path = std::format("production_frames/s{}-c{:06}.json", systemId, completedCycle);
  std::ofstream file;
  file.exceptions(std::ios::badbit | std::ios::failbit);
  file.open(path + ".tmp");
  file << frame.dump() << '\n';
  file.close();
  std::filesystem::rename(path + ".tmp", path);
}

void System::writeRestartFile(std::size_t systemId)
{
  const auto json = moleculeCoordinatesJSON();
  std::string fileNameString = std::format("output/restart_{}_{}.s{}.json", temperature, input_pressure, systemId);
  // Snapshot consumers record the accepted-energy CSV byte offset when this file opens.
  if (mbx.acceleration.bufferedEnergyLog && energyTermsLogSink.stream)
  {
    flushEnergyTermsLog();
    ++acceptedLogSnapshotFlushes;
  }
  std::ofstream file(fileNameString);
  file << json.dump(2);
}

std::string System::repr() const { return std::string("system test"); }
