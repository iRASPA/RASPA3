module;
#include <cstdio>
#include <cstdlib>

#include "raspa27_profile.hpp"
#include "mbx/model_traits.hpp"

module system;

import std;

import finite_value;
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
import cbmc_statistics;
import simulationbox;
import forcefield;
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
import bend_potential;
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
               std::size_t numberOfBlocks, const MCMoveProbabilities& systemProbabilities, bool useMBXCalculator,
               std::optional<std::string> mbxFilePath, bool enableEnergyLog, bool zeroLoadingHeat,
               std::optional<bool> cacheFrameworkField, std::optional<bool> reuseStateEnergy,
               std::optional<std::size_t> cbmcBlockLength, std::optional<bool> reuseFrameworkSiteFields,
               std::optional<bool> blockDuringEquilibration, bool useGPUPME, MBXSettingOverrides settingOverrides,
               bool flexibleWater, bool gpuFlexibleWaterElectrostatics, bool forMBXMinimization)
    : mbxCacheFrameworkField(cacheFrameworkField),
      mbxReuseStateEnergy(reuseStateEnergy),
      mbxCBMCBlockLength(cbmcBlockLength),
      mbxReuseFrameworkSiteFields(reuseFrameworkSiteFields),
      mbxBlockDuringEquilibration(blockDuringEquilibration),
      mbxUseGPUPME(useGPUPME),
      mbxGPUFlexibleWaterElectrostatics(gpuFlexibleWaterElectrostatics),
      mbxFlexibleWater(flexibleWater),
      mbxSettingOverrides(settingOverrides),
      writeEnergyLog(enableEnergyLog),
      computeZeroLoadingHeatOfAdsorption(zeroLoadingHeat),
      temperature(T),
      pressure(P.value_or(0.0) / Units::PressureConversionFactor),
      input_pressure(P.value_or(0.0)),
      beta(1.0 / (Units::KB * T)),
      heliumVoidFraction(heliumVoidFraction),
      framework(f),
      components(c),
      loadings(c.size()),
      swappableComponents(),
      initialNumberOfMolecules(initialNumberOfMolecules),
      numberOfMoleculesPerComponent(c.size()),
      numberOfIntegerMoleculesPerComponent(c.size()),
      numberOfFractionalMoleculesPerComponent(c.size()),
      numberOfGCFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfPairGCFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfPairSwapFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfPairSwapCBFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfGroupSwapFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfGroupSwapCBFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfGibbsSwapFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfGibbsFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfParallelReactionFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfSerialReactionFractionalMoleculesPerComponent_CFCMC(c.size()),
      numberOfReactionFractionalMoleculesPerComponent_CFCMC(),
      idealGasEnergiesPerComponent(c.size()),
      forceField(forcefield),
      hasExternalField(hasExternalField),
      numberOfPseudoAtoms(c.size(), std::vector<std::size_t>(forceField.pseudoAtoms.size())),
      totalNumberOfPseudoAtoms(forceField.pseudoAtoms.size()),
      atomData({}),
      moleculeData({}),
      runningEnergies(),
      currentEnergyStatus(1, f.has_value() ? 1 : 0, c.size()),
      netChargePerComponent(c.size()),
      mc_moves_probabilities(systemProbabilities),
      mc_moves_statistics(),
      reactions(),
      tmmc(),
      averageEnergies(numberOfBlocks, 1, f.has_value() ? 1 : 0, c.size()),
      averageLoadings(numberOfBlocks, c.size()),
      averageEnthalpiesOfAdsorption(numberOfBlocks, c.size()),
      averagePartialMolarProperties(numberOfBlocks, c.size()),
      averageTemperature(numberOfBlocks),
      averageTranslationalTemperature(numberOfBlocks),
      averageRotationalTemperature(numberOfBlocks),
      averagePressure(numberOfBlocks),
      averageSimulationBox(numberOfBlocks),
      interpolationGrids(forceField.pseudoAtoms.size() + 1, std::nullopt)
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
  for (const Component& component : components)
  {
    checkTypes(component.atoms, std::format("component '{}'", component.name));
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

  if (useMBXCalculator)
  {
    if (!mbxFilePath || mbxFilePath->empty()) throw std::invalid_argument("UseMBX requires MBXSettingsFile");
    if (forMBXMinimization && mbxUseGPUPME)
      throw std::invalid_argument(
          "MBXUseGPUPME is a Monte Carlo electrostatics option and is unsupported in minimization");
    configureMBX(*mbxFilePath);
    if (forMBXMinimization)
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
    if (framework.has_value() && framework->hasMobileAtoms())
    {
      throw std::runtime_error(
          "[System]: ComputeZeroLoadingHeatOfAdsorption currently requires a rigid framework");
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

  // The Ewald reciprocal field of the induced-dipole model holds the framework through the structure factor of its
  // lab-fixed atoms (the Monte Carlo differences, the analytic derivatives and the pressure): the charges of mobile
  // (flexible or rigid-group) framework atoms would be missing from the differences, so that the field drifted
  // with every move, and the derivatives refuse them. The input reader refuses the mix; a system built in code
  // (or from Python) is held here.
  if (forceField.computePolarization && forceField.usesEwaldFourier() && framework.has_value() &&
      framework->hasMobileAtoms())
  {
    const std::span<const Atom> mobile =
        std::span<const Atom>(framework->atoms)
            .subspan(std::min(framework->atoms.size(), framework->numberOfFixedAtoms()));
    if (std::ranges::any_of(mobile, [](const Atom& atom) { return atom.scalingCoulomb * atom.charge != 0.0; }))
    {
      throw std::runtime_error(
          "[System]: polarization with the Ewald summation is not supported for a framework with charged mobile "
          "(flexible or rigid-group) atoms; use a rigid framework, uncharged mobile atoms, or a real-space charge "
          "method\n");
    }
  }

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
    if (!(probability > 0.0)) continue;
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

std::vector<std::optional<std::size_t>> System::pairSwapDriverOf(std::span<const Component> components)
{
  // The partner ion of a pair swap is one species with its driver (the salt): the pair moves use the product
  // f_A f_B, and both carry the salt's fraction. The partner therefore takes the driver's fraction and does
  // not count in the normalization (counting it halved both fugacities of a salt inserted alone).
  std::vector<std::optional<std::size_t>> pairDriverOf(components.size());
  auto drivesPairSwap = [](const Component& component)
  {
    return component.mc_moves_probabilities.getProbability(Move::Types::PairSwap) > 0.0 ||
           component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCBMC) > 0.0 ||
           component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCFCMC) > 0.0 ||
           component.mc_moves_probabilities.getProbability(Move::Types::PairSwapCBCFCMC) > 0.0;
  };
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    const Component& component = components[componentId];
    if (!component.pairComponentId.has_value() || !drivesPairSwap(component)) continue;
    const std::size_t partner = component.pairComponentId.value();
    if (partner < components.size() && partner != componentId && !drivesPairSwap(components[partner]))
    {
      // one fraction per salt: a partner of two drivers took the fraction of whichever was listed last
      if (pairDriverOf[partner].has_value() && pairDriverOf[partner].value() != componentId)
      {
        throw std::runtime_error(std::format(
            "[System]: component '{}' is the pair-swap partner of both '{}' and '{}'; it can carry the mole "
            "fraction of one salt only. Give each pair a component of its own (the same molecule defined twice).\n",
            components[partner].name, components[pairDriverOf[partner].value()].name, component.name));
      }
      pairDriverOf[partner] = componentId;
    }
  }
  return pairDriverOf;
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

  loadings = LoadingData(components.size(), numberOfIntegerMoleculesPerComponent, simulationBox);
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
      if (numberOfIntegerMoleculesPerComponent[componentId] == 0) continue;
      adsorptionPotentialEnergy += static_cast<double>(numberOfIntegerMoleculesPerComponent[componentId]) *
                                   logIsolatedChargeWeightOfRigidComponent(componentId) / beta;
    }
  }
  const double enthalpy = adsorptionPotentialEnergy + (isobaric ? pressure * simulationBox.volume : 0.0);
  EnthalpyOfAdsorptionTerms enthalpyTerms =
      EnthalpyOfAdsorptionTerms(swappableComponents, numberOfIntegerMoleculesPerComponent, enthalpy, temperature);
  averageEnthalpiesOfAdsorption.addSample(currentBlock, enthalpyTerms, w);

  PartialMolarPropertiesTerms partialMolarTerms =
      PartialMolarPropertiesTerms(swappableComponents, numberOfIntegerMoleculesPerComponent,
                                  adsorptionPotentialEnergy, simulationBox.volume);
  averagePartialMolarProperties.variableVolume = isobaric;
  averagePartialMolarProperties.addSample(currentBlock, partialMolarTerms, w);

  // the mobile framework points count with the molecules (an empty flexible framework reported only its virial)
  // (A fractional molecule at a pinned lambda is a particle of the state point as well: it moves, its centre of
  // mass is scaled with the box and the barostat counts its kinetic energy. Left out here, the sampled pressure
  // was k_B T / V per such molecule below the pressure the barostat holds.)
  std::size_t pinnedFractionalMolecules{};
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    const Component& component = components[componentId];
    if (component.hasFractionalMolecule && component.fixedLambdaBin.has_value() &&
        component.fixedLambdaCoordinate == Component::FixedLambdaCoordinate::GC &&
        gcFractionalMoleculeIsActive(componentId))
    {
      ++pinnedFractionalMolecules;
    }
  }
  double currentIdealPressure =
      static_cast<double>(numberOfIdealGasPressurePoints() + pinnedFractionalMolecules) / (beta * simulationBox.volume);

  // The excess pressure tensor is that of the configuration it was computed for. The drivers compute it every few
  // cycles; sampled every cycle, a tensor up to nine cycles old was paired with the ideal-gas pressure and the
  // weight of the present configuration, which the average over a varying weight (CFCMC) or a varying number of
  // molecules does not survive. It is sampled when the driver says it is current.
  if (excessPressureIsCurrent)
  {
    averagePressure.addSample(currentBlock, currentIdealPressure, currentExcessPressureTensor, w,
                              currentMBXIsotropicExcessPressure);
  }

  for (std::size_t componentId{0}; Component& component : components)
  {
    double componentDensity =
        static_cast<double>(numberOfIntegerMoleculesPerComponent[componentId]) / simulationBox.volume;
    // The density of the fugacity identity, taken where every fractional molecule is decoupled and without the
    // factor 1 / V of 'weight' (the identities are those of the ensemble the volume moves sample, with a factor V
    // for the fractional slot). Where the component is exchanged, beta f = <N / V> P(0) / P(1). Where its number
    // of molecules is fixed the path adds a molecule to N of them, and beta f = (N + 1) <1 / V> P(0) / P(1): with
    // N / V an ideal gas of one molecule at constant pressure reported half its pressure, and an empty box none.
    const double lambdaDensity =
        (usesGCLambda(componentId) && numberOfMoleculesIsFixed(componentId))
            ? static_cast<double>(numberOfIntegerMoleculesPerComponent[componentId] + 1uz) / simulationBox.volume
            : componentDensity;
    const double decoupled = decoupledWeight(nullptr);
    // (zero for the Ewald summation and for a flexible molecule, whose reference is its ideal-gas conformations)
    const double isolatedMoleculeEnergy = -logIsolatedChargeWeightOfRigidComponent(componentId) / beta;

    double lambda = component.lambdaGC.lambdaValue();
    double dudlambda = currentDUdlambda(lambda, component.lambdaGC.dUdlambdaGroupId);
    // (active per component: only the fractional molecules of the serial Gibbs swaps follow the flag of the box)
    component.lambdaGC.isolatedMoleculeEnergy = isolatedMoleculeEnergy;
    component.lambdaGC.sampleHistogram(currentBlock, lambdaDensity, dudlambda,
                                       gcFractionalMoleculeIsActive(componentId),
                                       decoupledWeight(&component.lambdaGC), decoupled);

    if (component.usesGibbsConventionalCFCMC())
    {
      const double gibbsLambda = component.lambdaGibbs.lambdaValue();
      const double gibbsDudlambda = currentDUdlambda(gibbsLambda, component.lambdaGibbs.dUdlambdaGroupId);
      component.lambdaGibbs.isolatedMoleculeEnergy = isolatedMoleculeEnergy;
      component.lambdaGibbs.sampleHistogram(currentBlock, componentDensity, gibbsDudlambda, true,
                                            decoupledWeight(&component.lambdaGibbs), decoupled);
    }

    // the pair and group fractional molecules are box-local: they do not follow the serial Gibbs flag of the box
    // The lambda path of a pair or a group inserts all of its species, and its free energy is the sum of their
    // excess chemical potentials: it has no ideal-gas partner in the density of the driving species alone (the
    // partners' k_B T ln rho were missing), and so no total chemical potential or fugacity of one species. Sampled
    // without a density, the histogram reports the excess term of the group only.
    constexpr double noSingleSpeciesDensity = 0.0;
    if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCFCMC))
    {
      const double pairLambda = component.lambdaPairSwap.lambdaValue();
      component.lambdaPairSwap.sampleHistogram(
          currentBlock, noSingleSpeciesDensity, currentDUdlambda(pairLambda, component.lambdaPairSwap.dUdlambdaGroupId),
          true, decoupledWeight(&component.lambdaPairSwap), decoupled);
    }

    if (componentDrivesPairSwapLambda(componentId, Move::Types::PairSwapCBCFCMC))
    {
      const double pairLambda = component.lambdaPairSwapCB.lambdaValue();
      component.lambdaPairSwapCB.sampleHistogram(
          currentBlock, noSingleSpeciesDensity, currentDUdlambda(pairLambda, component.lambdaPairSwapCB.dUdlambdaGroupId),
          true, decoupledWeight(&component.lambdaPairSwapCB), decoupled);
    }

    if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCFCMC))
    {
      const double groupLambda = component.lambdaGroupSwap.lambdaValue();
      component.lambdaGroupSwap.sampleHistogram(
          currentBlock, noSingleSpeciesDensity, currentDUdlambda(groupLambda, component.lambdaGroupSwap.dUdlambdaGroupId),
          true, decoupledWeight(&component.lambdaGroupSwap), decoupled);
    }

    if (componentDrivesGroupSwapLambda(componentId, Move::Types::GroupSwapCBCFCMC))
    {
      const double groupLambda = component.lambdaGroupSwapCB.lambdaValue();
      component.lambdaGroupSwapCB.sampleHistogram(
          currentBlock, noSingleSpeciesDensity, currentDUdlambda(groupLambda, component.lambdaGroupSwapCB.dUdlambdaGroupId),
          true, decoupledWeight(&component.lambdaGroupSwapCB), decoupled);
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

  if (propertyConventionalRadialDistributionFunction.has_value())
  {
    propertyConventionalRadialDistributionFunction->sample(simulationBox, spanOfFrameworkAtoms(), spanOfMoleculeAtoms(),
                                                           currentCycle, currentBlock, w);
  }

  // Force-based RDF is not sampled here. Monte Carlo calls sampleForceBasedRDFWithFullGradients()
  // (full U, including intramolecular). Molecular dynamics reuses integrator forces via
  // sampleForceBasedRDFFromCurrentGradients().

  if (propertyMoleculeProperties.has_value())
  {
    propertyMoleculeProperties->sample(components, numberOfMoleculesPerComponent, spanOfMoleculeAtoms(), currentCycle,
                                       currentBlock, w);
  }

  if (propertyMoleculeShape.has_value())
  {
    propertyMoleculeShape->sample(components, numberOfMoleculesPerComponent, spanOfMoleculeAtoms(), currentCycle,
                                 currentBlock, w);
  }

  if (propertyMoleculeBackbone.has_value())
  {
    propertyMoleculeBackbone->sample(components, numberOfMoleculesPerComponent, spanOfMoleculeAtoms(), currentCycle,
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
    averageNumberOfMoleculesHistogram->addSample(currentBlock, currentCycle, numberOfIntegerMoleculesPerComponent, w);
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
    propertyDensityGrid->sample(framework, simulationBox, spanOfMoleculeAtoms(), currentCycle, w);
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

void System::precomputeTotalRigidEnergy() noexcept
{
  Interactions::precomputeEwaldFourierRigid(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, forceField,
                                            simulationBox, spanOfRigidFrameworkAtoms());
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

void System::checkMinimumImageCutOffs() const
{
  // The coordinate container of an isolated cluster supplies no periodic images to MBX.
  if (components.empty() || mbxMinimizationCluster) return;

  const double cutOff =
      std::max({forceField.cutOffMoleculeVDWAutomatic ? 0.0 : forceField.cutOffMoleculeVDW,
                framework.has_value() && !forceField.cutOffFrameworkVDWAutomatic ? forceField.cutOffFrameworkVDW : 0.0,
                forceField.useCharge && !forceField.cutOffCoulombAutomatic ? forceField.cutOffCoulomb : 0.0,
                // (the cut-offs of MBX are those of its settings; the volume move holds its trial boxes to them)
                usesMBX() ? mbx.largestCutOff(mbxSettings) : 0.0});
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
      "{:.5f}; the energies would miss the periodic images within the cut-off (minimum-image convention), {}\n",
      widths.x, widths.y, widths.z, cutOff, remedy));
}

void System::refreshStoredEwaldStructureFactors() noexcept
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

void System::requireSupportedFrameworkDynamicsConstraints() const
{
  // A flexible framework is integrated atom by atom without SHAKE/RATTLE: a FIXED bond or a FIXED/RIGID bend that
  // moves one of its flexible atoms has no energy and no force, and its atoms drifted apart (inside a rigid group or
  // between lab-fixed atoms such a term is held by the group or the frame, and is no concern)
  if (framework.has_value() && framework->hasMobileAtoms())
  {
    const auto touchesFlexibleAtom = [&](const auto& identifiers)
    { return std::ranges::any_of(identifiers, [&](std::size_t atom) { return framework->isFlexibleAtom(atom); }); };
    const bool unheld =
        std::ranges::any_of(framework->intraMolecularPotentials.bonds, [&](const auto& bond)
                            { return bond.type == BondType::Fixed && touchesFlexibleAtom(bond.identifiers); }) ||
        std::ranges::any_of(framework->intraMolecularPotentials.bends,
                            [&](const auto& bend)
                            {
                              return (bend.type == BendType::Fixed || bend.type == BendType::Rigid) &&
                                     touchesFlexibleAtom(bend.identifiers);
                            });
    if (unheld)
    {
      throw std::runtime_error(
          "[Molecular dynamics]: the flexible framework has FIXED bonds or FIXED/RIGID bends between flexible atoms, "
          "which the integrator does not hold; use stiff potentials for these terms, or make the atoms a rigid "
          "group\n");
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

void System::precomputeTotalGradients() noexcept
{
  // The gradient routines return the pair, Ewald, and intra-molecular energies only; add the (position-independent)
  // tail corrections so that 'runningEnergies' is consistent with computeTotalEnergies().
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

// The MBX PME settings of simulation.json. Each call gives the key of simulation.json, the key that it
// replaces in the "MBX" object of the MBX settings, and the value of the input.
template <typename NumberFunction, typename OrderFunction>
static void forEachMBXSettingOverride(const System::MBXSettingOverrides& overrides, NumberFunction&& number,
                                      OrderFunction&& order)
{
  number("MBXEwaldAlphaElectrostatics", "alpha_ewald_elec", overrides.ewaldAlphaElectrostatics);
  number("MBXGridDensityElectrostatics", "grid_density_elec", overrides.gridDensityElectrostatics);
  order("MBXSplineOrderElectrostatics", "spline_order_elec", overrides.splineOrderElectrostatics);
  number("MBXEwaldAlphaDispersion", "alpha_ewald_disp", overrides.ewaldAlphaDispersion);
  number("MBXGridDensityDispersion", "grid_density_disp", overrides.gridDensityDispersion);
  order("MBXSplineOrderDispersion", "spline_order_disp", overrides.splineOrderDispersion);
}

// Returns the parsed MBX settings. The text must be a JSON object that contains an "MBX" object.
static nlohmann::json parseMBXSettings(const std::string& settings, const std::string& source)
{
  nlohmann::json document;
  try
  {
    document = nlohmann::json::parse(settings);
  }
  catch (const nlohmann::json::exception& error)
  {
    throw std::runtime_error(std::format("[System MBX settings]: {} is not valid JSON: {}", source, error.what()));
  }
  if (!document.is_object() || !document.contains("MBX") || !document.at("MBX").is_object())
  {
    throw std::runtime_error(
        std::format("[System MBX settings]: {} must be a JSON object that contains an \"MBX\" object", source));
  }
  return document;
}

std::string System::mbxSettingsWithOverrides(std::string settings) const
{
  // Without a value from simulation.json the text of the settings file stays unchanged.
  if (!mbxSettingOverrides.any()) return settings;

  const std::string source = std::format("MBXSettingsFile '{}'", mbxSettingsFilePath);
  nlohmann::json document = parseMBXSettings(settings, source);
  nlohmann::json& mbx = document.at("MBX");

  // MBX ignores the grid density when the settings file gives the dimensions of the mesh.
  const auto fixesMesh = [&mbx](const std::string& settingsKey)
  { return mbx.contains(settingsKey) && mbx.at(settingsKey).is_array() && !mbx.at(settingsKey).empty(); };
  if (mbxSettingOverrides.gridDensityElectrostatics && fixesMesh("grid_fftdim_elec"))
  {
    throw std::runtime_error(std::format(
        "[System MBX settings]: 'MBXGridDensityElectrostatics' has no effect, because {} sets the mesh with "
        "'grid_fftdim_elec'. Remove 'MBXGridDensityElectrostatics' or the values of 'grid_fftdim_elec'.",
        source));
  }
  if (mbxSettingOverrides.gridDensityDispersion && fixesMesh("grid_fftdim_disp"))
  {
    throw std::runtime_error(
        std::format("[System MBX settings]: 'MBXGridDensityDispersion' has no effect, because {} sets the mesh with "
                    "'grid_fftdim_disp'. Remove 'MBXGridDensityDispersion' or the values of 'grid_fftdim_disp'.",
                    source));
  }

  // MBX keeps its default when the type of a value is wrong. The alpha and the grid density are written as
  // JSON numbers. The spline order is written as a JSON integer.
  const auto writeValue = [&mbx](const std::string&, const std::string& settingsKey, const auto& value)
  {
    if (value) mbx[settingsKey] = *value;
  };
  forEachMBXSettingOverride(mbxSettingOverrides, writeValue, writeValue);
  return document.dump(2);
}

void System::requireMBXSettingOverrides(const MBXSettingOverrides& requested) const
{
  if (!requested.any()) return;
  if (!usesMBX())
    throw std::runtime_error("[System MBX settings]: the MBX PME settings of simulation.json require an MBX system");

  const nlohmann::json document = parseMBXSettings(mbxSettings, "the MBX settings text of the binary restart");
  const nlohmann::json& mbx = document.at("MBX");

  // A different PME setting changes the energy function. The running energies of a continued run would then
  // contain two energy functions.
  const auto refuse = [&mbx](const std::string& inputKey, const std::string& settingsKey, const std::string& value)
  {
    const std::string stored = mbx.contains(settingsKey)
                                   ? std::format("'{}' = {}", settingsKey, mbx.at(settingsKey).dump())
                                   : std::format("no value for '{}'", settingsKey);
    throw std::runtime_error(std::format(
        "[System MBX settings]: '{}' is {} in simulation.json, but the MBX settings of the binary restart have {}. "
        "A continued run keeps the PME settings of the first run. Remove '{}' from simulation.json or give the "
        "stored value.",
        inputKey, value, stored, inputKey));
  };
  forEachMBXSettingOverride(
      requested,
      [&](const std::string& inputKey, const std::string& settingsKey, const std::optional<double>& value)
      {
        if (!value) return;
        // Each JSON number is a permitted stored value.
        const bool same =
            mbx.contains(settingsKey) && mbx.at(settingsKey).is_number() && mbx.at(settingsKey).get<double>() == *value;
        if (!same) refuse(inputKey, settingsKey, std::format("{}", *value));
      },
      [&](const std::string& inputKey, const std::string& settingsKey, const std::optional<std::size_t>& value)
      {
        if (!value) return;
        // MBX reads a stored spline order such as 6 or 6.0 as an integer. Accept both forms of the same value.
        bool same = false;
        if (mbx.contains(settingsKey))
        {
          const auto& stored = mbx.at(settingsKey);
          if (stored.is_number_unsigned())
            same = stored.get<std::size_t>() == *value;
          else if (stored.is_number_float())
            same = stored.get<double>() == static_cast<double>(*value);
        }
        if (!same) refuse(inputKey, settingsKey, std::format("{}", *value));
      });
}

void System::requireWithoutMBX(std::span<const System> systems, std::string_view driver)
{
  if (std::ranges::any_of(systems, [](const System& system) { return system.usesMBX(); }))
  {
    throw std::runtime_error(
        std::format("[{}]: MBX systems are unsupported; UseMBX requires MonteCarlo, EnergyEvaluation, fixed-cell "
                    "Minimization or single-box "
                    "MonteCarloTransitionMatrix\n",
                    driver));
  }
}

void System::validateMBX() const
{
  if (!usesMBX()) return;
  if (mbxMinimizationCluster)
    throw std::invalid_argument("MBXMinimizationBoundary Cluster is supported only by Minimization");
  if (!mbxAvailable()) throw std::runtime_error("This system requires RASPA built with -DBUILD_MBX=ON");
  if (Units::unitSystem == Units::System::ReducedUnits) throw std::runtime_error("MBX requires physical RASPA units");
  if ((framework && framework->hasMobileAtoms()) || forceField.computePolarization || !crossLinks.empty() ||
      !polymerLinks.empty() || !reactions.list.empty() || propertyRadialDistributionFunction)
    throw std::runtime_error(
        "MBX requires a fixed host and supplies its own polarization. "
        "Reactions, cross-links and force-based RDF sampling are unsupported.");
  // (the overlap screen of the moves is the classical energy of the molecules with each other: without it a
  // molecule reaches the short distances where the polynomials of MBX are not meant to be used)
  if (forceField.omitInterInteractions)
    throw std::runtime_error("MBX requires the interactions between the molecules: 'OmitInterInteractions' is "
                             "unsupported with MBX");
  if (!mbxMutualInduction)
  {
    // (a block proposes on the energy without mutual induction and decides on the one with it; hybrid Monte Carlo
    // follows the gradients of the sampled energy, which an installed MBX has for converged dipoles only)
    if (mbxCBMCBlockLength.value_or(0) > 0)
      throw std::runtime_error("'MBXCBMCBlockLength' needs the mutual induction: it is unsupported with "
                               "'MBXMutualInduction' false");
    if (mc_moves_probabilities.getProbability(Move::Types::HybridMC) > 0.0 &&
        !MBXEngine::gradientsWithoutMutualInduction())
      throw std::runtime_error("Move 'HybridMC' with 'MBXMutualInduction' false needs the MBX sources that RASPA "
                               "prepares: it is unsupported with an installed MBX (MBX_ROOT)");
  }
  if (mbxFlexibleWater && mbxUseGPUPME != mbxGPUFlexibleWaterElectrostatics)
    throw std::invalid_argument(
        "Use MBXGPUFlexibleWaterElectrostatics to select scalar GPU electrostatics "
        "for flexible MB-pol water; MBXUseGPUPME must agree when supplied.");
  if (mbxGPUFlexibleWaterElectrostatics)
  {
    if (!mbxFlexibleWater || !mbxUseGPUPME)
      throw std::invalid_argument("MBXGPUFlexibleWaterElectrostatics requires flexible water and CUDA PME.");
    const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
    if (!full || std::string_view(full) != "1")
      throw std::invalid_argument("Set MBX_GPU_ELECTROSTATICS=1 when using MBXGPUFlexibleWaterElectrostatics.");
  }
  if (mbxMCAcceleration.gpuBulkCO2Electrostatics)
  {
    if (framework || hasExternalField || !mbxUseGPUPME || !mbxMutualInduction || components.size() != 1 ||
        !components.front().rigid || !raspa_mbx::modelTraits(components.front().name).carbonDioxide())
      throw std::invalid_argument(
          "MBXGPUBulkCO2Electrostatics requires single-component rigid bulk CO2 or co2cm590 with CUDA PME and mutual induction.");
    const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
    if (!full || std::string_view(full) != "1")
      throw std::invalid_argument("Set MBX_GPU_ELECTROSTATICS=1 when using MBXGPUBulkCO2Electrostatics.");
  }
  // The strained energies of the GPU pressure estimator use full CUDA water electrostatics even with CPU trial
  // energies: refuse here what the first pressure sample of the production would refuse.
  if (mbxGPURigidWaterPressureVirial &&
      (mbxFlexibleWater || !mbxUseGPUPME || !mbxMutualInduction || framework || hasExternalField ||
       tmmc.doTMMC || components.size() != 1 || components.front().swappable || !components.front().rigid ||
       components.front().name != "h2o" || mbxMCAcceleration.genericElectrostatics || mbxMCAcceleration.mixedMolecularPCG))
    throw std::invalid_argument("Rigid GPU pressure requires fixed-N bulk MB-pol water with full CUDA induction.");
  if (usesIsotropicMBXPressure())
  {
    const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
    if (!full || std::string_view(full) != "1")
      throw std::invalid_argument("Set MBX_GPU_ELECTROSTATICS=1 when using GPU isotropic water pressure.");
  }
  if (mbxFlexibleWater && (framework || hasExternalField || tmmc.doTMMC || !mbxMutualInduction ||
                           mbxCBMCBlockLength.value_or(0) > 0 || mbxBlockGuestEwald.value_or(false)))
    throw std::invalid_argument(
        "MBXFlexibleWater requires bulk water with mutual induction and fixed-N, "
        "unblocked sampling.");
  for (std::size_t i = 0; i < std::to_underlying(Move::Types::Count); ++i)
  {
    const auto move = static_cast<Move::Types>(i);
    if (mbxFlexibleWater)
    {
      if (move == Move::Types::Translation || move == Move::Types::Rotation || move == Move::Types::BeadDisplacement ||
          move == Move::Types::PartialReinsertionCBMC || move == Move::Types::VolumeChange)
        continue;
    }
    else if (move == Move::Types::Translation || move == Move::Types::Rotation || move == Move::Types::Swap ||
             move == Move::Types::SwapCBMC || move == Move::Types::ReinsertionCBMC || move == Move::Types::Widom ||
             move == Move::Types::HybridMC ||
             (move == Move::Types::VolumeChange && !tmmc.doTMMC && !framework && !hasExternalField))
      continue;
    if (mc_moves_probabilities.getProbability(move) > 0.0 ||
        std::ranges::any_of(components,
                            [move](const Component& c) { return c.mc_moves_probabilities.getProbability(move) > 0.0; }))
      throw std::runtime_error(std::format("Move '{}' is unsupported with MBX", Move::moveNames[i]));
  }
  validateMBXComponentDefinitions();
}

namespace
{
double3x3 alignMinimizationHost(MBXEngine::Host& host, const double3x3& cell)
{
  if (cell.ay == 0.0 && cell.az == 0.0 && cell.bz == 0.0) return double3x3::identity();
  const double3 x = cell.v[0].normalized();
  const double3 z = double3::cross(x, cell.v[1]).normalized();
  const double3x3 frame(x, double3::cross(z, x), z);
  const double3x3 aligned = frame.transpose() * cell;
  host.cell = {aligned.ax, 0.0, 0.0, aligned.bx, aligned.by, 0.0, aligned.cx, aligned.cy, aligned.cz};
  return frame;
}
}  // namespace

void System::prepareMBXMinimizationMeshes()
{
  auto document = parseMBXSettings(mbxSettings, mbxSettingsFilePath);
  auto host = mbxHost();
  alignMinimizationHost(host, simulationBox.cell);
  const auto meshes = MBXEngine::minimizationMeshes(mbxSettings, host);
  mbxNumericalShear = !MBXEngine::symmetricDipoleVirial();
  if (meshes[0][0] > 0) document["MBX"]["grid_fftdim_elec"] = meshes[0];
  if (meshes[1][0] > 0) document["MBX"]["grid_fftdim_disp"] = meshes[1];
  mbxSettings = document.dump();
}

std::string System::mbxMinimizationMeshesJSON() const
{
  const auto cfg = parseMBXSettings(mbxSettings, mbxSettingsFilePath).at("MBX");
  return nlohmann::json{{"electrostatics", cfg.value("grid_fftdim_elec", nlohmann::json::array())},
                        {"dispersion", cfg.value("grid_fftdim_disp", nlohmann::json::array())}}.dump();
}

void System::validateMBXMinimization() const
{
  if (!usesMBX()) return;
  if (!mbxAvailable()) throw std::runtime_error("MBX minimization requires RASPA built with -DBUILD_MBX=ON");
  if (Units::unitSystem == Units::System::ReducedUnits)
    throw std::invalid_argument("MBX minimization requires physical RASPA units");
  if (framework || hasExternalField || forceField.computePolarization || !crossLinks.empty() || !polymerLinks.empty() ||
      !reactions.list.empty())
    throw std::invalid_argument(
        "MBX minimization uses the full native MBX molecular potential and requires a box "
        "without a framework, external field, classical polarization, cross-links or reactions");
  if (!mbxMutualInduction || mbxCBMCBlockLength.value_or(0) || mbxUseGPUPME)
    throw std::invalid_argument(
        "MBX minimization uses native energy and gradients with full mutual induction; "
        "the MC block and GPU PME modes are unsupported");
  if (mbxCacheFrameworkField.value_or(false) || mbxReuseStateEnergy.value_or(false) ||
      mbxReuseFrameworkSiteFields.value_or(false) || mbxBlockGuestEwald.value_or(false) ||
      mbxBlockDuringEquilibration.value_or(false) || mbxDelayedAcceptanceInput.value_or(false) ||
      mbxMCAcceleration.gpuCO2ESP || computeZeroLoadingHeatOfAdsorption)
    throw std::invalid_argument(
        "MC proposal, scalar cache and surrogate options cannot be used for native MBX minimization");
  for (const auto& [name, enabled] : mbxMCAcceleration.requested)
    if (enabled) throw std::invalid_argument(std::format("MBX minimization does not use the MC option '{}'", name));
  if ((mbxMinimizationGPUWater || mbxMinimizationWaterTerms) && (mbxMinimizationCluster || components.size() != 1 || components.front().name != "h2o"))
    throw std::invalid_argument("MBXMinimizationGPUWater requires a periodic box of pure MB-pol water");
  if (mbxMinimizationCluster)
  {
    const auto config = parseMBXSettings(mbxSettings, mbxSettingsFilePath).at("MBX");
    if (config.contains("box") && (!config.at("box").is_array() || !config.at("box").empty()))
      throw std::invalid_argument(
          "MBXMinimizationBoundary Cluster requires an empty or omitted 'MBX.box' in MBXSettingsFile");
  }
  validateMBXComponentDefinitions(true);
}

void System::validateMBXComponentDefinitions(bool allowFlexible) const
{
  if (!usesMBX()) return;
  if (mbxFlexibleWater && (components.size() != 1 || components.front().name != "h2o" || components.front().rigid))
    throw std::invalid_argument("MBXFlexibleWater requires one flexible h2o component in MBX order O,H,H.");
  for (const Component& component : components)
  {
    if (component.hasFractionalMolecule || component.fixedLambdaBin)
      throw std::runtime_error("MBX requires integer molecules");
    if (!component.rigid && !mbxFlexibleWater && !allowFlexible)
      throw std::runtime_error(
          std::format("[System MBX validation]: flexible component '{}' requires "
                      "MBXFlexibleWater and the h2o model.",
                      component.name));
    if (mbxFlexibleWater && component.displaceableBeads().size() != 3)
      throw std::invalid_argument(
          "MBXFlexibleWater requires three displaceable sites without rigid fragments "
          "or fixed intramolecular coordinates.");

    // Unregistered monomers use the installed database and the supplied site order.
    const auto model = raspa_mbx::modelTraits(component.name);
    if (!model.known()) continue;
    if (component.definedAtoms.size() != model.atoms)
    {
      throw std::runtime_error(std::format(
          "[System MBX validation]: monomer '{}' requires {} physical sites in MBX database order", component.name, model.atoms));
    }
    for (std::size_t site = 0; site < model.atoms; ++site)
    {
      const std::size_t type = static_cast<std::size_t>(component.definedAtoms[site].first.type);
      if (type >= forceField.pseudoAtoms.size() ||
          forceField.pseudoAtoms[type].atomicNumber != model.atomicNumber(site))
      {
        throw std::runtime_error(
            std::format("[System MBX validation]: monomer '{}' site {} must have atomic number {}; "
                        "use C,O,O for co2 and O,H,H for h2o, including coordinate restart files",
                        component.name, site, model.atomicNumber(site)));
      }
    }
  }
}

void System::validateMBXMonteCarloConfiguration(bool transitionMatrixDriver) const
{
  if (!usesMBX()) return;
  validateMBX();
  if (mbxFlexibleWater &&
      components.front().mc_moves_probabilities.getProbability(Move::Types::PartialReinsertionCBMC) > 0.0)
  {
    const auto& water = components.front();
    if (water.numberOfTrialMolecules == 0)
      throw std::invalid_argument("Flexible water CBMC requires NumberOfTrialMolecules >= 1");
    for (const auto& fixed : water.partialReinsertionFixedAtoms)
      if (fixed.size() != 2 || std::min(fixed[0], fixed[1]) != 0 ||
          std::max(fixed[0], fixed[1]) < 1 || std::max(fixed[0], fixed[1]) > 2)
        throw std::invalid_argument("Flexible water CBMC fixes O and one H. Use [0,1] or [0,2].");
  }
  if (mbxFlexibleWater &&
      components.front().mc_moves_probabilities.getProbability(Move::Types::BeadDisplacement) == 0.0)
    throw std::invalid_argument(
        "MC with MBXFlexibleWater requires a positive BeadDisplacementProbability "
        "to sample both O-H lengths and the H-O-H angle.");
  if (tmmc.doTMMC != transitionMatrixDriver)
    throw std::runtime_error("MBX TMMC requires the MonteCarloTransitionMatrix driver");
}

namespace
{
bool reuseMBXEnergies(const System& system);

struct PinnedMBXTrial
{
  const System* owner{};
  MBXEngine::Host host;
  MBXEngine::Configuration kept;
  std::optional<double> retained;
  std::optional<double> pending;
  std::array<double, 9> candidate{};
  // Warm-start content keys of 'kept' and of the pending candidate configuration.
  std::uint64_t key{}, pendingKey{};

  void clearState()
  {
    retained.reset();
    pending.reset();
    key = pendingKey = 0;
  }
};

thread_local PinnedMBXTrial pinnedMBXTrial;

// Content keys of MBX configurations for the accepted-state warm start: a sum over molecules of a strong 64-bit
// mix of (index, nine coordinates), seeded by the cell and the molecule count. An in-place replacement updates a
// key in O(1). A collision only changes the initial PCG iterate, never the converged tolerance.
std::uint64_t mixWarmKey(std::uint64_t z)
{
  z += 0x9e3779b97f4a7c15ull;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebull;
  return z ^ (z >> 31);
}
std::uint64_t moleculeWarmKey(std::size_t index, const double* xyz)
{
  std::uint64_t h = mixWarmKey(0xd1b54a32d192ed03ull * (index + 1));
  for (std::size_t k = 0; k < 9; ++k) h = mixWarmKey(h ^ std::bit_cast<std::uint64_t>(xyz[k]));
  return h;
}
std::uint64_t cellWarmKey(const std::array<double, 9>& cell, std::size_t molecules)
{
  std::uint64_t h = mixWarmKey(0x8cb92ba72f3d8dd7ull ^ molecules);
  for (const double x : cell) h = mixWarmKey(h ^ std::bit_cast<std::uint64_t>(x));
  return h;
}
std::uint64_t configurationWarmKey(std::span<const double> xyz, const std::array<double, 9>& cell)
{
  const std::size_t n = xyz.size() / 9;
  std::uint64_t key = cellWarmKey(cell, n);
  for (std::size_t i = 0; i < n; ++i) key += moleculeWarmKey(i, xyz.data() + 9 * i);
  return key;
}
}  // namespace

double System::waterDeformationDifference(std::span<const Atom> trial, std::span<const Atom> current) const
{
  // A local proposal energy only. Leave both the target energy and its ledger untouched.
  const auto monomer = [&](std::span<const Atom> atoms)
  {
    if (atoms.size() != 3) throw std::logic_error("Water deformation needs O,H,H");
    std::array<double, 9> xyz{};
    for (std::size_t h = 1; h < 3; ++h)
    {
      const double3 d = simulationBox.applyPeriodicBoundaryConditions(atoms[h].position - atoms[0].position);
      xyz[3 * h] = d.x;
      xyz[3 * h + 1] = d.y;
      xyz[3 * h + 2] = d.z;
    }
    return MBXEngine::waterDeformation(xyz);
  };
  return (monomer(trial) - monomer(current)) / Units::EnergyToKCalPerMol;
}

bool System::beginMBXTrialWindow() const
{
  if (!mbxMCAcceleration.localMonomerEnergy || !usesMBX() || !mbxDelayedAcceptance || mbxBlockSurrogate ||
      mbxBlockGuestEwaldActive || tmmc.doTMMC || tmmc.joint || components.size() != 1 ||
      (!components[0].rigid && !(mbxFlexibleWater && components[0].name == "h2o")) ||
      components[0].hasFractionalMolecule || components[0].atoms.size() != 3 || !reuseMBXEnergies(*this) ||
      (framework && framework->hasMobileAtoms()) ||
      (components[0].name != "co2" && components[0].name != "co2cm590" && components[0].name != "h2o") ||
      pinnedMBXTrial.owner)
    return false;
  // Isotropic volume moves release the molecular trial window before changing the cell
  // and reopen it with the accepted or restored cell after the decision.
  for (std::size_t i = 0; i < std::to_underlying(Move::Types::Count); ++i)
  {
    const auto move = static_cast<Move::Types>(i);
    // Flexible water submits all three OHH positions, including the two unchanged atoms.
    // Its accepted full energy includes the updated 1B deformation energy.
    if ((mbxFlexibleWater && (move == Move::Types::BeadDisplacement || move == Move::Types::PartialReinsertionCBMC)) ||
        move == Move::Types::Translation || move == Move::Types::Rotation || move == Move::Types::ReinsertionCBMC ||
        move == Move::Types::Swap || move == Move::Types::SwapCBMC || move == Move::Types::VolumeChange)
      continue;
    if (components.front().mc_moves_probabilities.getProbability(move) > 0.0 ||
        mc_moves_probabilities.getProbability(move) > 0.0)
      return false;
  }
  pinnedMBXTrial.host = mbxHost();
  pinnedMBXTrial.clearState();
  pinnedMBXTrial.owner = this;
  if (mbx.performanceTracking) ++mbx.statistics.perfPinWindows;
  return true;
}

bool System::endMBXTrialWindow() const
{
  if (pinnedMBXTrial.owner != this) return false;
  pinnedMBXTrial = {};
  return true;
}

RunningEnergy System::mbxTrialDifference(std::size_t component, std::optional<std::size_t> replacedMolecule,
                                         std::span<const Atom> trial, const RunningEnergy& shortRange,
                                         std::array<double, 7>* terms, std::string* deferredRow) const
{
  Raspa27Scope p27_trial_difference("trial_difference");
  RunningEnergy result;
  result.externalFieldVDW = shortRange.externalFieldVDW;
  result.externalFieldCharge = shortRange.externalFieldCharge;
  result.frameworkMoleculeVDW = shortRange.frameworkMoleculeVDW;
  // Translation, rotation and regrowth preserve the number and type of sites in the box.
  if (!replacedMolecule || trial.empty())
  {
    auto old = replacedMolecule ? spanOfMolecule(component, *replacedMolecule) : std::span<const Atom>{};
    result.tail = Interactions::computeFrameworkMoleculeTailEnergyDifference(forceField, simulationBox,
                                                                             spanOfFrameworkAtoms(), trial, old)
                      .tail;
  }
  // Both ends must be evaluated by the same physical model, including within a surrogate block.
  // The old-state cache can supply this value even if an accumulated or restored total has drifted.
  auto& window = pinnedMBXTrial;
  // Pair only the current trial with its actual parent. An adjacent energy log entry can be
  // another rejected proposal or pressure probe. The live atoms here still represent the parent.
  auto& diagnostics = mbx.statistics;
  auto& sink = energyTermsLogSink;
  const auto trace = [&](std::size_t previousSamples, std::size_t previousSolves)
  {
    // Trace the actual molecular trial, including pinned evaluations, without altering its energy path.
    if (mbxFlexibleWater && !mbxMCAcceleration.probing && terms && replacedMolecule && trial.size() == 3)
    {
      const char* enabled = std::getenv("RASPA_MBX_TRACE_FLEX_TRIALS");
      if (enabled && std::string_view(enabled) == "1")
        std::println(std::cerr,
                     "FLEX_TRIAL {} {:.17g} {:.17g} {:.17g} {:.17g} {:.17g} {:.17g} "
                     "{:.17g} {:.17g} {:.17g} {:.17g} {:.17g} {:.17g}",
                     *replacedMolecule, result.potentialEnergy() * Units::EnergyToKCalPerMol,
                     (*terms)[MBXEngine::PermanentElectrostatics], (*terms)[MBXEngine::InducedElectrostatics],
                     trial[0].position.x, trial[0].position.y, trial[0].position.z, trial[1].position.x,
                     trial[1].position.y, trial[1].position.z, trial[2].position.x, trial[2].position.y,
                     trial[2].position.z);
    }
    if (!sink.numerical) return;
    const bool checked = diagnostics.espDeltaU.samples != previousSamples;
    const bool solved = diagnostics.experimentalPCGSolves != previousSolves;
    const auto every = mbxMCAcceleration.pcgLogEvery;
    const bool traceSolver = every && solved && ++sink.pcgTrials % every == 0;
    if (!checked && !traceSolver) return;
    const double du = result.potentialEnergy() * Units::EnergyToKCalPerMol;
    std::string line = std::format("{},{},{},{},{},{},{:.17g},", sink.phase, sink.cycle, sink.step,
                                   component, diagnostics.espEligible, checked, du);
    if (checked)
      line += std::format("{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{:.17g},{},",
                          du - diagnostics.espDeltaU.last, diagnostics.espDeltaU.last, diagnostics.espEnergy.last,
                          diagnostics.espPermanent.last, diagnostics.espInduced.last, mbxMCAcceleration.espWarningThreshold,
                          std::abs(diagnostics.espDeltaU.last) > mbxMCAcceleration.espWarningThreshold);
    else line += ",,,,,,,";
    if (solved)
      line += std::format("{:.17g},{:.17g},", diagnostics.lastTrialResidual2, diagnostics.lastTrialEnergyCorrection);
    else line += ",,";
    if (deferredRow) *deferredRow = std::move(line);
    else
    {
      std::println(*sink.numerical, "{}direct,,,,,,", line);
      if (!*sink.numerical) throw std::runtime_error("Failed to write " + sink.numericalPath);
      ++sink.rows;
    }
  };
  const auto checkTrial = [&](std::size_t previousSamples, double oldEnergy)
  {
    if (diagnostics.espEnergy.samples == previousSamples) return;
    const auto start = std::chrono::steady_clock::now();
    try
    {
      const auto reference =
          MBXEngine::referencePME(mbxSettings, mbxHost(), mbxFrameworkPermanentEnergy,
                                  mbxConfiguration(spanOfMoleculeAtoms()), mbxFlexibleWater);
      const double parentError =
          oldEnergy * Units::EnergyToKCalPerMol - MBXEngine::retainedEnergy(reference, mbxFlexibleWater);
      const double error = diagnostics.espEnergy.last - parentError;
      if (!isFiniteDouble(error)) throw std::runtime_error("non-finite trial error in ESP validation");
      diagnostics.espDeltaU.observe(error, mbxMCAcceleration.espWarningThreshold);
      if (std::abs(error) > mbxMCAcceleration.espWarningThreshold && diagnostics.espDeltaU.aboveThreshold == 1)
        std::println(std::cerr, "MBX ESP validation warning: signed trial delta U error {:.9e} kcal/mol exceeds "
                     "the absolute threshold {:.9e} kcal/mol", error, mbxMCAcceleration.espWarningThreshold);
    }
    catch (const std::exception& e)
    {
      if (++diagnostics.espReferenceFailures == 1)
        std::println(std::cerr, "MBX ESP validation warning: CPU PME reference failed ({})", e.what());
    }
    diagnostics.espReferenceSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  };
  if (window.owner == this && component == 0 && replacedMolecule && trial.size() == 3)
  {
    if (mbx.performanceTracking) ++mbx.statistics.perfPinnedQueries;
    if (!window.retained)
    {
      window.kept = mbxConfiguration(spanOfMoleculeAtoms());
      const auto molecules = static_cast<int>(window.kept.xyz.size() / 9);
      window.key = configurationWarmKey(window.kept.xyz, window.host.cell);
      const MBXWarmKey self{window.key, window.key, molecules, -1, -1};
      window.retained = mbxEnergyPrepared(0, {}, {}, nullptr, false, &window.host, &window.kept, &self);
    }
    if (*replacedMolecule >= window.kept.xyz.size() / 9)
      throw std::out_of_range("MBX trial molecule is outside the pinned configuration");
    auto xyz = window.kept.xyz.begin() + 9 * *replacedMolecule;
    std::array<double, 9> saved;
    std::copy_n(xyz, 9, saved.begin());
    for (std::size_t i = 0; i < 3; ++i)
    {
      window.candidate[3 * i] = trial[i].position.x;
      window.candidate[3 * i + 1] = trial[i].position.y;
      window.candidate[3 * i + 2] = trial[i].position.z;
    }
    const auto previousSamples = diagnostics.espEnergy.samples;
    const auto previousPairs = diagnostics.espDeltaU.samples;
    const auto previousSolves = diagnostics.experimentalPCGSolves;
    std::copy(window.candidate.begin(), window.candidate.end(), xyz);
    const auto molecule = static_cast<int>(*replacedMolecule);
    window.pendingKey = window.key - moleculeWarmKey(*replacedMolecule, saved.data()) +
                        moleculeWarmKey(*replacedMolecule, window.candidate.data());
    const MBXWarmKey moveKey{window.key, window.pendingKey, static_cast<int>(window.kept.xyz.size() / 9), molecule,
                             molecule};
    try
    {
      window.pending =
          mbxEnergyPrepared(component, replacedMolecule, trial, terms, false, &window.host, &window.kept, &moveKey);
    }
    catch (...)
    {
      std::copy(saved.begin(), saved.end(), xyz);
      window.clearState();
      throw;
    }
    std::copy(saved.begin(), saved.end(), xyz);
    result.mbxEnergy = *window.pending - *window.retained;
    if (mbxMCAcceleration.espValidationEvery) checkTrial(previousSamples, *window.retained);
    trace(previousPairs, previousSolves);
    return result;
  }
  // Population-changing proposals re-establish the exact parent from live atoms.
  if (window.owner == this) window.clearState();
  const double oldMBXEnergy = mbxEnergy();
  const auto previousSamples = diagnostics.espEnergy.samples;
  const auto previousPairs = diagnostics.espDeltaU.samples;
  const auto previousSolves = diagnostics.experimentalPCGSolves;
  result.mbxEnergy = mbxEnergy(component, replacedMolecule, trial, terms) - oldMBXEnergy;
  if (mbxMCAcceleration.espValidationEvery) checkTrial(previousSamples, oldMBXEnergy);
  trace(previousPairs, previousSolves);
  return result;
}

void System::configureMBX(const std::string& path)
{
  if (!mbxAvailable()) throw std::runtime_error("UseMBX requires RASPA built with -DBUILD_MBX=ON");
  if (mbxUseGPUPME) MBXEngine::requireGPUPME();
  std::ifstream input(path, std::ios::binary);
  if (!input) throw std::runtime_error("Could not open MBXSettingsFile '" + path + "'");
  std::ostringstream buffer;
  buffer << input.rdbuf();
  std::string settings = std::move(buffer).str();
  if (!input || !buffer || settings.empty()) throw std::runtime_error("Could not read MBX settings");
  if (framework && framework->hasMobileAtoms()) throw std::runtime_error("MBX requires a fixed framework");
  mbxSettingsFilePath = path;
  mbxSettings = mbxSettingsWithOverrides(std::move(settings));
  refreshMBXFrameworkEnergy();
}

void System::refreshMBXFrameworkEnergy()
{
  mbxFrameworkPermanentEnergy = framework ? mbx.bareHostEnergy(mbxSettings, mbxHost()) : 0.0;
}

MBXEngine::Host System::mbxHost() const
{
  MBXEngine::Host host;
  for (std::size_t i = 0; i < 3; ++i)
  {
    for (std::size_t j = 0; j < 3; ++j) host.cell[3 * i + j] = simulationBox.cell.mm[i][j];
  }
  if (!framework) return host;
  const std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
  host.xyz.reserve(3 * frameworkAtoms.size());
  host.charges.reserve(frameworkAtoms.size());
  for (const Atom& atom : frameworkAtoms)
  {
    host.xyz.insert(host.xyz.end(), {atom.position.x, atom.position.y, atom.position.z});
    host.charges.push_back(atom.charge);
  }
  return host;
}

MBXEngine::Configuration System::mbxConfiguration(std::span<const Atom> atoms, std::size_t component,
                                                  std::optional<std::size_t> replacedMolecule,
                                                  std::span<const Atom> trial) const
{
  if ((replacedMolecule || !trial.empty()) && component >= components.size())
    throw std::out_of_range("MBX trial component is outside the system");
  if (replacedMolecule && *replacedMolecule >= numberOfMoleculesPerComponent.at(component))
    throw std::out_of_range("MBX trial molecule is outside the component");
  if (!trial.empty() && trial.size() != components[component].atoms.size())
  {
    throw std::runtime_error(std::format("[MBX]: component '{}' expects {} atoms per monomer, received {}",
                                         components[component].name, components[component].atoms.size(),
                                         trial.size()));
  }

  MBXEngine::Configuration configuration;
  configuration.xyz.reserve(3 * (atoms.size() + trial.size()));
  const auto append = [&configuration](std::span<const Atom> molecule)
  {
    for (const Atom& atom : molecule)
    {
      configuration.xyz.insert(configuration.xyz.end(), {atom.position.x, atom.position.y, atom.position.z});
    }
  };

  // The trial takes the place of the molecule it replaces and an inserted molecule comes behind the last one of
  // its component, where the system puts them when the move is accepted: the configuration of an accepted trial
  // is the configuration of the system afterwards.
  std::size_t offset = 0;
  for (std::size_t componentId = 0; componentId < components.size(); ++componentId)
  {
    const std::size_t size = components[componentId].atoms.size();
    const std::size_t count = numberOfMoleculesPerComponent[componentId];
    if (offset > atoms.size() || (size != 0 && count > (atoms.size() - offset) / size))
    {
      throw std::runtime_error(std::format("[MBX]: molecule atom storage is too short for component '{}'",
                                           components[componentId].name));
    }
    std::size_t numberOfMolecules = 0;
    for (std::size_t molecule = 0; molecule < count; ++molecule)
    {
      const bool replaced = componentId == component && replacedMolecule == molecule;
      if (replaced && trial.empty()) continue;
      append(replaced ? trial : atoms.subspan(offset + molecule * size, size));
      ++numberOfMolecules;
    }
    if (componentId == component && !replacedMolecule && !trial.empty())
    {
      append(trial);
      ++numberOfMolecules;
    }
    offset += size * count;
    if (numberOfMolecules == 0) continue;

    // the RASPA-MBX settings and database name an MBX site by the number of the RASPA pseudo-atom type
    std::vector<std::string> siteNames(size);
    for (std::size_t site = 0; site < size; ++site)
    {
      siteNames[site] = std::to_string(static_cast<std::size_t>(components[componentId].atoms[site].type));
    }
    configuration.runs.push_back({components[componentId].name, std::move(siteNames), numberOfMolecules});
  }
  if (offset != atoms.size())
  {
    throw std::runtime_error(
        std::format("[MBX]: molecule atom storage has {} unaccounted atoms", atoms.size() - offset));
  }
  return configuration;
}

namespace
{
bool blockUsesHostField(const System& system)
{
  static const bool fromEnvironment = []
  {
    const char* value = std::getenv("RASPA_MBX_HOST_CACHE");
    return value && std::string_view(value) == "1";
  }();
  return system.mbxCacheFrameworkField.value_or(fromEnvironment);
}

bool reuseMBXEnergies(const System& system)
{
  static const bool fromEnvironment = []
  {
    const char* value = std::getenv("RASPA_MBX_OLD_CACHE");
    return !value || std::string_view(value) == "1";
  }();
  return system.mbxReuseStateEnergy.value_or(fromEnvironment);
}

std::string guestEwaldIneligibility(const System& system, const MBXEngine::Host& host)
{
  if (!system.usesMBX()) return "MBX is not configured";
  if (!system.mbxMutualInduction) return "the target has no mutual induction";
  if (system.components.size() != 1) return "the system does not have exactly one component";
  const Component& c = system.components.front();
  if (!c.rigid || c.atoms.size() != 3 || (c.name != "co2" && (system.framework || c.name != "h2o")))
    return "the guest is not rigid MBX CO2 or bulk MB-pol water";
  if (!system.framework && system.hasExternalField) return "the bulk box has an external field";
  if (system.framework &&
      (system.framework->hasMobileAtoms() || system.spanOfFrameworkAtoms().empty() || !blockUsesHostField(system)))
    return "the framework field cache is off or the framework is not fixed";
  MBXEngine::Configuration molecule;
  MBXEngine::Run run{c.name, {}, 1};
  for (const Atom& atom : c.atoms)
  {
    run.siteNames.push_back(std::to_string(static_cast<std::size_t>(atom.type)));
    molecule.xyz.insert(molecule.xyz.end(), {atom.position.x, atom.position.y, atom.position.z});
  }
  molecule.runs.push_back(std::move(run));
  return system.mbx.prepareGuestEwald(system.mbxSettings, host, molecule, system.mbxUseGPUPME);
}
}  // namespace

std::string System::mbxGuestEwaldIneligibility() const { return guestEwaldIneligibility(*this, mbxHost()); }

System::MBXGuestEwaldGap System::mbxGuestEwaldGap() const
{
  const auto host = mbxHost();
  if (const auto reason = guestEwaldIneligibility(*this, host); !reason.empty()) throw std::runtime_error(reason);
  const auto configuration = mbxConfiguration(spanOfMoleculeAtoms());
  const MBXEngine::Options options{.hostField = blockUsesHostField(*this),
                                   .reuseSiteFields = mbxReuseFrameworkSiteFields.value_or(false),
                                   .reuseEnergies = reuseMBXEnergies(*this),
                                   .gpuPME = mbxUseGPUPME,
                                   .flexibleWater = mbxFlexibleWater,
                                   .gpuFlexibleWaterElectrostatics = mbxGPUFlexibleWaterElectrostatics,
                                   .localWaterClusters = mbxMCAcceleration.localWaterClusters,
                                   .gpuWaterTwoBody = mbxMCAcceleration.gpuWaterTwoBody,
                                   .gpuWaterTwoBodyRebuilds = mbxMCAcceleration.gpuWaterTwoBodyRebuilds,
                                   .waterTrimerCache = mbxMCAcceleration.waterTrimerCache,
                                   .localCO2Clusters = mbxMCAcceleration.localCO2Clusters,
                                   .genericLocalClusters = mbxMCAcceleration.genericLocalClusters,
                                   .genericElectrostatics = mbxMCAcceleration.genericElectrostatics,
                                   .generatedPIPs = mbxMCAcceleration.generatedPIPs,
                                   .mixedMolecularPCG = mbxMCAcceleration.mixedMolecularPCG,
                                   .gpuMixedDipoleField = mbxMCAcceleration.gpuMixedDipoleField,
                                   .acceptedDimerCache = mbxMCAcceleration.acceptedDimerCache,
                                   .gpuAcceptedDimerCache = mbxMCAcceleration.gpuAcceptedDimerCache,
                                   .localRealDispersion = mbxMCAcceleration.localRealDispersion,
                                   .gpuLocalRealDispersion = mbxMCAcceleration.gpuLocalRealDispersion,
                                   .gpuRigidWaterDispersionRebuilds = mbxMCAcceleration.gpuRigidWaterDispersionRebuilds,
                                   .profileRealDispersion = mbxMCAcceleration.profileRealDispersion,
                                   .verifyLocalRealDispersion = mbxMCAcceleration.verifyLocalRealDispersion,
                                   .gpuReciprocalDispersion = mbxMCAcceleration.gpuReciprocalDispersion,
                                   .gpuCO2Trimers = mbxMCAcceleration.gpuCO2Trimers,
                                   .dimerModelCutoff = mbxMCAcceleration.dimerModelCutoff,
                                   .dimerLinearSearch = mbxMCAcceleration.dimerLinearSearch,
                                   .gpuDimerList = mbxMCAcceleration.gpuDimerList,
                                   .gpuIncrementalDimerSum = mbxMCAcceleration.gpuIncrementalDimerSum,
                                   .dimerSkipHostPairRecords = mbxMCAcceleration.dimerSkipHostPairRecords,
                                   .gpuCompactDimerList = mbxMCAcceleration.gpuCompactDimerList,
                                   .gpuInductionMolecularPCG = mbxMCAcceleration.gpuInductionMolecularPCG,
                                   .gpuFP32DefectCorrection = mbxMCAcceleration.gpuFP32DefectCorrection,
                                   .gpuHylleraasEnergy = mbxMCAcceleration.gpuHylleraasEnergy,
                                   .espValidationEvery = mbxMCAcceleration.espValidationEvery,
                                   .espWarningThreshold = mbxMCAcceleration.espWarningThreshold,
                                   .gpuInductionStreamOverlap = mbxMCAcceleration.gpuInductionStreamOverlap,
                                   .gpuInductionGeometryGuess = mbxMCAcceleration.gpuInductionGeometryGuess,
                                   .gpuInductionGraph = mbxMCAcceleration.gpuInductionGraph,
                                   .gpuInductionPollInterval = mbxMCAcceleration.gpuInductionPollInterval,
                                   .gpuWaterTrimers = mbxMCAcceleration.gpuWaterTrimers,
                                   .gpuCO2ESP = mbxMCAcceleration.gpuCO2ESP,
                                   .gpuCO2PairTensorReuse = mbxMCAcceleration.gpuCO2PairTensorReuse,
                                   .gpuCO2PermanentPairReuse = mbxMCAcceleration.gpuCO2PermanentPairReuse,
                                   .gpuCO2PCGFusion = mbxMCAcceleration.gpuCO2PCGFusion,
                                   .gpuCO2DampingTable = mbxMCAcceleration.gpuCO2DampingTable,
                                   .gpuBulkCO2Electrostatics = mbxMCAcceleration.gpuBulkCO2Electrostatics,
                                   .gpuWaterDampingTable = mbxMCAcceleration.gpuWaterDampingTable,
                                   .gpuPrelayoutInfluence = mbxMCAcceleration.gpuPrelayoutInfluence,
                                   .gpuInductionGraphReuse = mbxMCAcceleration.gpuInductionGraphReuse,
                                   .waterTrimerIncidentList = mbxMCAcceleration.waterTrimerIncidentList,
                                   .gpuWaterTrimerParallelPIP = mbxMCAcceleration.gpuWaterTrimerParallelPIP,
                                   .gpuPackedTermResults = mbxMCAcceleration.gpuPackedTermResults,
                                   .gpuFusedDimerRows = mbxMCAcceleration.gpuFusedDimerRows,
                                   .localMonomerEnergy = mbxMCAcceleration.localMonomerEnergy,
                                   .gpuWaterPairTensorReuse = mbxMCAcceleration.gpuWaterPairTensorReuse,
                                   .gpuWaterPermanentPairReuse = mbxMCAcceleration.gpuWaterPermanentPairReuse,
                                   .gpuInductionWarmStart = mbxMCAcceleration.gpuInductionWarmStart,
                                   .gpuInductionDeviceConvergence = mbxMCAcceleration.gpuInductionDeviceConvergence,
                                   .gpuInductionBlockCache = mbxMCAcceleration.gpuInductionBlockCache,
                                   .gpuWaterElectrostaticNeighborList = mbxMCAcceleration.gpuWaterElectrostaticNeighborList,
                                   .gpuOptimizedPMEInterpolation = mbxMCAcceleration.gpuOptimizedPMEInterpolation,
                                   .gpuWaterPMEFirst = mbxMCAcceleration.gpuWaterPMEFirst,
                                   .gpuWaterPolarizableSitesOnly = mbxMCAcceleration.gpuWaterPolarizableSitesOnly,
                                   .gpuWaterConcurrentPIP = mbxMCAcceleration.gpuWaterConcurrentPIP,
                                   .gpuWaterPCGFusion = mbxMCAcceleration.gpuWaterPCGFusion,
                                   .gpuWaterDimerWarps = mbxMCAcceleration.gpuWaterDimerWarps,
                                   .gpuResidentWaterState = mbxMCAcceleration.gpuResidentWaterState,
                                   .gpuWaterEvaluationGraph = mbxMCAcceleration.gpuWaterEvaluationGraph,
                                   .gpuWaterTrialRollback = mbxMCAcceleration.gpuWaterTrialRollback,
                                   .gpuWaterIncrementalField = mbxMCAcceleration.gpuWaterIncrementalField,
                                   .gpuWaterESP = mbxMCAcceleration.gpuWaterESP,
                                   .gpuInductionConditionalGraph = mbxMCAcceleration.gpuInductionConditionalGraph,
                                   .gpuWaterPermanentFieldOverlap = mbxMCAcceleration.gpuWaterPermanentFieldOverlap,
                                   .gpuInductionNeighborPreconditioner = mbxMCAcceleration.gpuInductionNeighborPreconditioner,
                                   .gpuWaterCuFFTDx = mbxMCAcceleration.gpuWaterCuFFTDx,
                                   .gpuWaterMixedGuess = mbxMCAcceleration.gpuWaterMixedGuess,
                                   .gpuWaterESPGuess = mbxMCAcceleration.gpuWaterESPGuess,
                                   .gpuRealSpaceCellList = mbxMCAcceleration.gpuRealSpaceCellList,
                                   .gpuOverlapNonElectrostatics = mbxMCAcceleration.gpuOverlapNonElectrostatics,
                                   .overlapPolicySpecified = mbxMCAcceleration.overlapPolicySpecified,
                                   .gpuInductionBatchedChecks = mbxMCAcceleration.gpuInductionBatchedChecks,
                                   .gpuCO2SplineReuse = mbxMCAcceleration.gpuCO2SplineReuse};
  MBXGuestEwaldGap result;
  const auto full =
      mbx.energy(mbxSettings, host, mbxFrameworkPermanentEnergy, configuration, options, &result.hostGuestMBX);
  const auto [guest, hostEnergy] = mbx.guestEwaldEndpoint(configuration);
  result.induction = full[MBXEngine::InducedElectrostatics];
  result.permanent = full[MBXEngine::PermanentElectrostatics];
  result.guestGuestDirect = guest;
  result.hostGuestReference = hostEnergy;
  result.guestGuestPME = result.permanent - result.hostGuestMBX;
  result.gap = result.permanent + result.induction - hostEnergy - guest;
  return result;
}

double System::mbxEnergy(std::size_t component, std::optional<std::size_t> replacedMolecule,
                         std::span<const Atom> trial, std::array<double, 7>* terms, bool directPolarizationOnly) const
{
  Raspa27Scope p27_mbx_call("mbx_call");
  return mbxEnergyPrepared(component, replacedMolecule, trial, terms, directPolarizationOnly, nullptr, nullptr);
}

MBXEngine::Options System::mbxScalarOptions(bool directPolarizationOnly) const
{
  MBXEngine::Options options{.withoutInduction = mbxBlockSurrogate || !mbxMutualInduction || directPolarizationOnly,
                             .hostField = blockUsesHostField(*this),
                             .reuseSiteFields = mbxReuseFrameworkSiteFields.value_or(false),
                             .reuseEnergies = reuseMBXEnergies(*this),
                             .gpuPME = mbxUseGPUPME,
                             .flexibleWater = mbxFlexibleWater,
                             .gpuFlexibleWaterElectrostatics = mbxGPUFlexibleWaterElectrostatics,
                             .localWaterClusters = mbxMCAcceleration.localWaterClusters,
                             .gpuWaterTwoBody = mbxMCAcceleration.gpuWaterTwoBody,
                             .gpuWaterTwoBodyRebuilds = mbxMCAcceleration.gpuWaterTwoBodyRebuilds,
                             .waterTrimerCache = mbxMCAcceleration.waterTrimerCache,
                             .localCO2Clusters = mbxMCAcceleration.localCO2Clusters,
                             .genericLocalClusters = mbxMCAcceleration.genericLocalClusters,
                             .genericElectrostatics = mbxMCAcceleration.genericElectrostatics,
                             .generatedPIPs = mbxMCAcceleration.generatedPIPs,
                             .mixedMolecularPCG = mbxMCAcceleration.mixedMolecularPCG,
                             .gpuMixedDipoleField = mbxMCAcceleration.gpuMixedDipoleField,
                             .acceptedDimerCache = mbxMCAcceleration.acceptedDimerCache,
                             .gpuAcceptedDimerCache = mbxMCAcceleration.gpuAcceptedDimerCache,
                             .localRealDispersion = mbxMCAcceleration.localRealDispersion,
                             .gpuLocalRealDispersion = mbxMCAcceleration.gpuLocalRealDispersion,
                             .gpuRigidWaterDispersionRebuilds = mbxMCAcceleration.gpuRigidWaterDispersionRebuilds,
                             .profileRealDispersion = mbxMCAcceleration.profileRealDispersion,
                             .verifyLocalRealDispersion = mbxMCAcceleration.verifyLocalRealDispersion,
                             .gpuReciprocalDispersion = mbxMCAcceleration.gpuReciprocalDispersion,
                             .gpuCO2Trimers = mbxMCAcceleration.gpuCO2Trimers,
                             .dimerModelCutoff = mbxMCAcceleration.dimerModelCutoff,
                             .dimerLinearSearch = mbxMCAcceleration.dimerLinearSearch,
                             .gpuDimerList = mbxMCAcceleration.gpuDimerList,
                             .gpuIncrementalDimerSum = mbxMCAcceleration.gpuIncrementalDimerSum,
                             .dimerSkipHostPairRecords = mbxMCAcceleration.dimerSkipHostPairRecords,
                             .gpuCompactDimerList = mbxMCAcceleration.gpuCompactDimerList,
                             .gpuInductionMolecularPCG = mbxMCAcceleration.gpuInductionMolecularPCG,
                             .gpuFP32DefectCorrection = mbxMCAcceleration.gpuFP32DefectCorrection,
                             .gpuHylleraasEnergy = mbxMCAcceleration.gpuHylleraasEnergy,
                             .espValidationEvery = mbxMCAcceleration.espValidationEvery,
                             .espWarningThreshold = mbxMCAcceleration.espWarningThreshold,
                             .gpuInductionStreamOverlap = mbxMCAcceleration.gpuInductionStreamOverlap,
                             .gpuInductionGeometryGuess = mbxMCAcceleration.gpuInductionGeometryGuess,
                             .gpuInductionGraph = mbxMCAcceleration.gpuInductionGraph,
                             .gpuInductionPollInterval = mbxMCAcceleration.gpuInductionPollInterval,
                             .gpuWaterTrimers = mbxMCAcceleration.gpuWaterTrimers,
                             .gpuCO2ESP = mbxMCAcceleration.gpuCO2ESP,
                             .gpuCO2PairTensorReuse = mbxMCAcceleration.gpuCO2PairTensorReuse,
                             .gpuCO2PermanentPairReuse = mbxMCAcceleration.gpuCO2PermanentPairReuse,
                             .gpuCO2PCGFusion = mbxMCAcceleration.gpuCO2PCGFusion,
                             .gpuCO2DampingTable = mbxMCAcceleration.gpuCO2DampingTable,
                             .gpuBulkCO2Electrostatics = mbxMCAcceleration.gpuBulkCO2Electrostatics,
                             .gpuWaterDampingTable = mbxMCAcceleration.gpuWaterDampingTable,
                             .gpuPrelayoutInfluence = mbxMCAcceleration.gpuPrelayoutInfluence,
                             .gpuInductionGraphReuse = mbxMCAcceleration.gpuInductionGraphReuse,
                             .waterTrimerIncidentList = mbxMCAcceleration.waterTrimerIncidentList,
                             .gpuWaterTrimerParallelPIP = mbxMCAcceleration.gpuWaterTrimerParallelPIP,
                             .gpuPackedTermResults = mbxMCAcceleration.gpuPackedTermResults,
                             .gpuFusedDimerRows = mbxMCAcceleration.gpuFusedDimerRows,
                             .localMonomerEnergy = mbxMCAcceleration.localMonomerEnergy,
                             .gpuWaterPairTensorReuse = mbxMCAcceleration.gpuWaterPairTensorReuse,
                             .gpuWaterPermanentPairReuse = mbxMCAcceleration.gpuWaterPermanentPairReuse,
                             .gpuInductionWarmStart = mbxMCAcceleration.gpuInductionWarmStart,
                             .gpuInductionDeviceConvergence = mbxMCAcceleration.gpuInductionDeviceConvergence,
                             .gpuInductionBlockCache = mbxMCAcceleration.gpuInductionBlockCache,
                             .gpuWaterElectrostaticNeighborList = mbxMCAcceleration.gpuWaterElectrostaticNeighborList,
                             .gpuOptimizedPMEInterpolation = mbxMCAcceleration.gpuOptimizedPMEInterpolation,
                             .gpuWaterPMEFirst = mbxMCAcceleration.gpuWaterPMEFirst,
                             .gpuWaterPolarizableSitesOnly = mbxMCAcceleration.gpuWaterPolarizableSitesOnly,
                             .gpuWaterConcurrentPIP = mbxMCAcceleration.gpuWaterConcurrentPIP,
                             .gpuWaterPCGFusion = mbxMCAcceleration.gpuWaterPCGFusion,
                             .gpuWaterDimerWarps = mbxMCAcceleration.gpuWaterDimerWarps,
                             .gpuResidentWaterState = mbxMCAcceleration.gpuResidentWaterState,
                             .gpuWaterEvaluationGraph = mbxMCAcceleration.gpuWaterEvaluationGraph,
                             .gpuWaterTrialRollback = mbxMCAcceleration.gpuWaterTrialRollback,
                             .gpuWaterIncrementalField = mbxMCAcceleration.gpuWaterIncrementalField,
                             .gpuWaterESP = mbxMCAcceleration.gpuWaterESP,
                             .gpuInductionConditionalGraph = mbxMCAcceleration.gpuInductionConditionalGraph,
                             .gpuWaterPermanentFieldOverlap = mbxMCAcceleration.gpuWaterPermanentFieldOverlap,
                             .gpuInductionNeighborPreconditioner = mbxMCAcceleration.gpuInductionNeighborPreconditioner,
                             .gpuWaterCuFFTDx = mbxMCAcceleration.gpuWaterCuFFTDx,
                             .gpuWaterMixedGuess = mbxMCAcceleration.gpuWaterMixedGuess,
                             .gpuWaterESPGuess = mbxMCAcceleration.gpuWaterESPGuess,
                             .gpuRealSpaceCellList = mbxMCAcceleration.gpuRealSpaceCellList,
                             .gpuOverlapNonElectrostatics = mbxMCAcceleration.gpuOverlapNonElectrostatics,
                             .overlapPolicySpecified = mbxMCAcceleration.overlapPolicySpecified,
                             .gpuInductionBatchedChecks = mbxMCAcceleration.gpuInductionBatchedChecks,
                             .gpuCO2SplineReuse = mbxMCAcceleration.gpuCO2SplineReuse};
  return options;
}

double System::mbxEnergyPrepared(std::size_t component, std::optional<std::size_t> replacedMolecule,
                                 std::span<const Atom> trial, std::array<double, 7>* terms, bool directPolarizationOnly,
                                 const MBXEngine::Host* preparedHost, const MBXEngine::Configuration* prepared,
                                 const MBXWarmKey* warm) const
{
  auto options = mbxScalarOptions(directPolarizationOnly);
  std::optional<MBXEngine::Host> freshHost;
  std::optional<MBXEngine::Configuration> freshConfiguration;
  const auto& host = preparedHost ? *preparedHost : freshHost.emplace(mbxHost());
  const auto& next =
      prepared
          ? *prepared
          : freshConfiguration.emplace(mbxConfiguration(spanOfMoleculeAtoms(), component, replacedMolecule, trial));
  // The pinned configuration may already contain the trial. Trial rollback reads the retained atoms to
  // disambiguate rejection, memo hits and interleaved energy requests. The warm start uses content keys.
  std::optional<MBXEngine::Configuration> acceptedWater;
  if (options.gpuWaterTrialRollback && replacedMolecule && trial.size() == 3 && !options.withoutInduction)
  {
    acceptedWater.emplace(mbxConfiguration(spanOfMoleculeAtoms()));
    if (acceptedWater->xyz.size() == next.xyz.size()) options.acceptedWaterXYZ = acceptedWater->xyz.data();
  }
  // Content keys identify the accepted parent and this configuration, so a saved PCG solution is reused only
  // after the MC chain reached it (never after a rejection, memo hit or interleaved request).
  if (options.gpuInductionWarmStart && !options.withoutInduction && !mbxBlockGuestEwaldActive)
  {
    if (warm)
    {
      options.warmParent = warm->parent;
      options.warmToken = warm->token;
      options.warmParentMolecules = warm->parentMolecules;
      options.warmRemoved = warm->removed;
      options.warmAdded = warm->added;
    }
    else if (next.xyz.size() % 9 == 0 &&
             std::ranges::all_of(components, [](const Component& c) { return c.atoms.size() == 3; }))
    {
      const auto atoms = spanOfMoleculeAtoms();
      const std::size_t parentMolecules = atoms.size() / 3;
      std::uint64_t parent = cellWarmKey(host.cell, parentMolecules);
      std::array<double, 9> molecule{};
      for (std::size_t i = 0; i < parentMolecules; ++i)
      {
        for (std::size_t a = 0; a < 3; ++a)
        {
          const double3 r = atoms[3 * i + a].position;
          molecule[3 * a] = r.x;
          molecule[3 * a + 1] = r.y;
          molecule[3 * a + 2] = r.z;
        }
        parent += moleculeWarmKey(i, molecule.data());
      }
      std::size_t offset = 0;
      for (std::size_t c = 0; c < component && c < numberOfMoleculesPerComponent.size(); ++c)
        offset += numberOfMoleculesPerComponent[c];
      const int count = component < numberOfMoleculesPerComponent.size()
                            ? static_cast<int>(numberOfMoleculesPerComponent[component])
                            : 0;
      int removed = -1, added = -1;
      if (replacedMolecule) removed = static_cast<int>(offset + *replacedMolecule);
      if (replacedMolecule && !trial.empty()) added = removed;
      if (!replacedMolecule && !trial.empty()) added = static_cast<int>(offset) + count;
      options.warmParent = parent;
      options.warmToken = configurationWarmKey(next.xyz, host.cell);
      options.warmParentMolecules = static_cast<int>(parentMolecules);
      options.warmRemoved = removed;
      options.warmAdded = added;
    }

    // An in-place water trial preserves the site's identity. Reuse its full
    // accepted correction as an initial guess, including the reciprocal field.
    // Keep both content keys and the exact PCG stopping criterion unchanged.
    if (!framework && !hasExternalField && components.size() == 1 && components.front().name == "h2o" &&
        (components.front().rigid || mbxFlexibleWater) && options.warmParentMolecules >= 0 &&
        next.xyz.size() == 9 * static_cast<std::size_t>(options.warmParentMolecules))
    {
      if (options.warmAdded >= 0 && options.warmAdded == options.warmRemoved)
      {
        options.warmRemoved = -1;
        options.warmAdded = -1;
      }
      else if (options.warmAdded < 0 && options.warmRemoved < 0)
      {
        // Full-state refreshes populate the cache from a cold solve.
        options.warmParent = 0;
      }
    }
  }
  if (mbxBlockGuestEwaldActive && !directPolarizationOnly)
  {
    // The rigid template determines the MB-pol charges, including when the live molecule coordinates have not changed.
    if (const auto reason = guestEwaldIneligibility(*this, host); !reason.empty()) throw std::runtime_error(reason);
    if (!replacedMolecule && trial.empty())
      options.guestEwaldPermanent = mbx.guestEwaldTrial(next, next, {}, {});
    else
    {
      std::vector<double> added;
      for (const Atom& atom : trial) added.insert(added.end(), {atom.position.x, atom.position.y, atom.position.z});
      options.guestEwaldPermanent =
          mbx.guestEwaldTrial(mbxConfiguration(spanOfMoleculeAtoms()), next, replacedMolecule, added);
    }
  }
  const auto result = mbx.energy(mbxSettings, host, mbxFrameworkPermanentEnergy, next, options);
  if (terms) *terms = result;
  return MBXEngine::retainedEnergy(result, mbxFlexibleWater) / Units::EnergyToKCalPerMol;
}

std::optional<double> System::waterIsotropicMBXVirial(double logVolumeStep, std::string_view& backend) const
{
  const bool rigidWater = !mbxFlexibleWater && components.size() == 1 && components.front().rigid;
  if (!usesMBX() || !mbxMutualInduction || framework || hasExternalField || components.size() != 1 ||
      components.front().name != "h2o" ||
      (!mbxFlexibleWater &&
       !(rigidWater && (mbxMCAcceleration.gpuWaterESP || mbxGPURigidWaterPressureVirial ||
                        (mbxGPUFlexibleWaterPressureVirial && mbxUseGPUPME)))))
    throw std::invalid_argument(
        "An isotropic GPU molecular virial requires fully polarizable bulk MB-pol water. Rigid water requires ESP, "
        "MBXGPURigidWaterPressureVirial or MBXGPUFlexibleWaterPressureVirial with CUDA electrostatics.");
  if (!(logVolumeStep > 0.0) || !std::isfinite(logVolumeStep))
    throw std::invalid_argument("The logarithmic volume step must be positive and finite.");
  backend = "gpu_isotropic";
  if (moleculeData.empty())
  {
    backend = "empty";
    return 0.0;
  }
  const auto original = mbxHost();
  // A sheared cell uses the native analytic virial. The scalar solver checks
  // storage and indexing for the actual water population at each endpoint.
  for (const std::size_t j : {1uz, 2uz, 3uz, 5uz, 6uz, 7uz})
    if (!(std::abs(original.cell[j]) <= 1.e-10))
    {
      backend = "native_non_orthorhombic";
      return std::nullopt;
    }

  // Each strained evaluation scales molecular centers, keeping the two OH lengths and HOH angle fixed.
  // One persistent engine per endpoint keeps its settings, MBX slots and local cluster caches across
  // samples. Neither probe is a trial from the accepted state: it never feeds the dipole predictor,
  // the scalar energy memo or ESP validation statistics.
  MBXEngine::Options options{};
  const auto detachFromTrials = [&]
  {
    if (options.withoutInduction || mbxBlockGuestEwaldActive)
      throw std::runtime_error("The isotropic GPU water pressure requires the full mutual-induction energy.");
    // Resident sites, rollback slots and the evaluation graph belong to the MC chain.
    options.gpuResidentWaterState = false;
    options.gpuWaterTrialRollback = false;
    options.gpuWaterEvaluationGraph = false;
    options.espValidationEvery = 0;
    options.gpuInductionWarmStart = false;
    options.acceptedWaterXYZ = nullptr;
    options.reuseEnergies = false;
    options.guestEwaldPermanent.reset();
    // The single-slot, thread-local delta caches of the CUDA solver key on one geometry. Strained endpoints
    // would overwrite the state of the MC chain and force a cold rebuild on its next trial.
    options.gpuWaterPairTensorReuse = options.gpuWaterPermanentPairReuse = options.gpuWaterIncrementalField = false;
    options.gpuInductionBlockCache = options.gpuWaterElectrostaticNeighborList = false;
  };
  if (mbxMCAcceleration.gpuWaterESP || mbxGPURigidWaterPressureVirial)
  {
    // Use the sampled PME or ESP operator and induction settings on both sides.
    options = mbxScalarOptions(false);
    detachFromTrials();
    if (mbxMCAcceleration.gpuWaterESP) options.espMeshCell = original.cell.data();
  }
  else
  {
    // PME: the local GPU cluster, trimer and dispersion route on both strained sides. Flexible water may use
    // GPU pressure independently of the trial energy backend; rigid water requires CUDA trial energies.
    options.gpuPME = true;
    options.flexibleWater = mbxFlexibleWater;
    options.gpuFlexibleWaterElectrostatics = mbxFlexibleWater;
    options.allowNativeWaterClusters = true;
    options.gpuInductionMolecularPCG = mbxMCAcceleration.gpuInductionMolecularPCG;
    options.gpuFP32DefectCorrection = mbxMCAcceleration.gpuFP32DefectCorrection;
    options.gpuHylleraasEnergy = mbxMCAcceleration.gpuHylleraasEnergy;
    options.localWaterClusters = true;
    options.gpuWaterTwoBody = options.gpuWaterTwoBodyRebuilds = true;
    options.waterTrimerCache = options.gpuWaterTrimers = true;
    options.localRealDispersion = options.gpuLocalRealDispersion = true;
    options.gpuRigidWaterDispersionRebuilds = mbxMCAcceleration.gpuRigidWaterDispersionRebuilds;
    options.gpuReciprocalDispersion = true;
    // With CUDA trial energies, add only the per-call solver schedules. Graph capture, the prearranged
    // influence function and the pair, field and block caches key on one cell and would be rebuilt at both
    // strained cells and again on the next MC trial.
    if (mbxUseGPUPME && options.gpuInductionMolecularPCG)
    {
      const auto& t = mbxMCAcceleration;
      options.gpuInductionGeometryGuess = t.gpuInductionGeometryGuess;
      options.gpuWaterDampingTable = t.gpuWaterDampingTable;
      options.gpuInductionStreamOverlap = t.gpuInductionStreamOverlap;
      options.gpuWaterPMEFirst = t.gpuWaterPMEFirst && t.gpuInductionStreamOverlap;
      options.gpuWaterPCGFusion = t.gpuWaterPCGFusion;
      options.gpuWaterPolarizableSitesOnly = t.gpuWaterPolarizableSitesOnly;
      options.gpuOptimizedPMEInterpolation = t.gpuOptimizedPMEInterpolation;
      options.gpuInductionBatchedChecks = t.gpuInductionBatchedChecks;
      options.gpuInductionDeviceConvergence = t.gpuInductionDeviceConvergence;
      options.gpuInductionPollInterval = t.gpuInductionPollInterval;
    }
  }

  const auto unstrainedSettings = parseMBXSettings(mbxSettings, mbxSettingsFilePath);
  const std::array scales{std::exp(logVolumeStep / 3.0), std::exp(-logVolumeStep / 3.0)};
  std::array endpoints{original, original};
  for (std::size_t side = 0; side < 2; ++side)
    for (double& x : endpoints[side].cell) x *= scales[side];
  const auto stencil = MBXEngine::pressureStencil(mbxSettings, original, endpoints);
  if (!stencil.fallback.empty())
  {
    backend = stencil.fallback;
    return std::nullopt;
  }
  const auto endpoint = [&](std::size_t side)
  {
    auto settings = unstrainedSettings;
    auto& cfg = settings.at("MBX");
    cfg["grid_density_elec"] = stencil.densities[side][0];
    cfg["grid_density_disp"] = stencil.densities[side][1];
    const auto [molecules, atoms] = scaledCenterOfMassPositions(scales[side]);
    auto& probe = mbxPressureProbes.side[side];
    if (!probe) probe = std::make_unique<MBXEngine>();
    const auto terms = probe->energy(settings.dump(), endpoints[side], 0.0, mbxConfiguration(atoms), options);
    return MBXEngine::retainedEnergy(terms, mbxFlexibleWater);
  };
  const double plus = endpoint(0);
  const double minus = endpoint(1);
  return -(plus - minus) * Units::KCalPerMolToEnergy / (2.0 * logVolumeStep);
}

std::string System::mbxPressureEstimator() const
{
  if (mbxMCAcceleration.gpuWaterESP)
    return "isotropic molecular virial from central dU/dlnV at fixed ESP and dispersion mesh dimensions";
  if (mbxGPUFlexibleWaterPressureVirial || mbxGPURigidWaterPressureVirial)
    return "isotropic molecular virial: central dU/dlnV on fixed GPU PME grids, with a native analytic "
           "central-cell virial at mesh or cutoff boundaries and for explicit grids";
  if (framework.has_value() && framework->rigid)
    return "not computed: no pressure is reported with a rigid framework";
  return mbxMutualInduction || MBXEngine::gradientsWithoutMutualInduction()
             ? "molecular virial of the sampled energy (MBX gradients and virial)"
             : "NOT AVAILABLE for MBX without mutual induction: the reported pressure has no contribution of MBX";
}

std::string System::mbxEffectiveTwoBodyRoute() const
{
  const auto& a = mbxMCAcceleration;
  if (a.gpuAcceptedDimerCache)
  {
    std::string mode = a.gpuDimerList
                           ? (a.gpuFusedDimerRows ? "fused_device_rows"
                                                  : (a.gpuCompactDimerList ? "compact_device_list" : "device_list"))
                           : "host_pair_list";
    if (a.gpuIncrementalDimerSum) mode += "+incremental_sum";
    return "gpu_accepted_dimer_cache(" + mode + "; takes precedence over MBXGPUWaterTwoBody)";
  }
  if (a.acceptedDimerCache) return "cpu_accepted_dimer_cache";
  const bool singleWater = components.size() == 1 && components.front().name == "h2o";
  if (a.localWaterClusters && singleWater)
  {
    if (a.gpuWaterTwoBody && a.gpuWaterTwoBodyRebuilds) return "local_water_clusters(gpu_updates,gpu_rebuilds)";
    if (a.gpuWaterTwoBody) return "local_water_clusters(gpu_updates,cpu_rebuilds)";
    if (a.gpuWaterTwoBodyRebuilds) return "local_water_clusters(cpu_updates,gpu_rebuilds)";
    return "local_water_clusters(cpu_updates,cpu_rebuilds)";
  }
  const bool singleCO2 =
      components.size() == 1 && (components.front().name == "co2" || components.front().name == "co2cm590");
  if (a.localCO2Clusters && singleCO2) return "local_co2_clusters(cpu)";
  if (a.generatedPIPs && a.genericLocalClusters) return "generic_cluster_ledger_with_gpu_generated_pips";
  if (a.generatedPIPs) return "gpu_generated_pips";
  if (a.genericLocalClusters) return "generic_native_cluster_ledger(cpu)";
  return "native_mbx_two_body(cpu)";
}

nlohmann::json System::jsonMBXW512Diagnostics(const MBXEngine::Statistics& st,
                                              const MBXPressureDiagnostics& pd) const
{
  const auto& a = mbxMCAcceleration;
  const std::size_t realFullCPU = st.realDispFull >= st.realDispGPUBases ? (st.realDispFull - st.realDispGPUBases) : 0uz;
  const std::size_t realIncCPU =
      st.realDispUpdates >= st.realDispGPUDeltas ? (st.realDispUpdates - st.realDispGPUDeltas) : 0uz;
  nlohmann::json packedFourFraction =
      st.packedEvaluations ? nlohmann::json(static_cast<double>(st.packedSingleAllFour) /
                                            static_cast<double>(st.packedEvaluations))
                           : nlohmann::json(nullptr);
  return {
      {"effective_two_body_route", mbxEffectiveTwoBodyRoute()},
      {"two_body",
       {{"pair_updates", st.pairUpdates},
        {"pair_rebuilds", st.pairRebuilds},
        {"pair_gpu_updates", st.pairGpuUpdates},
        {"pair_gpu_rebuilds", st.pairGpuRebuilds},
        {"pair_fallbacks", st.pairFallbacks},
        {"trial_rollback_retained_front", st.pairRetainedFront},
        {"trial_rollback_restored_slots", st.pairRestoredSlots},
        {"legacy_water_cluster_updates", st.waterClusterUpdates},
        {"legacy_water_cluster_rebuilds", st.waterClusterRebuilds},
        {"legacy_water_gpu_rebuilds", st.waterGPURebuilds}}},
      {"graphs",
       {{"regular_pcg_graph",
         {{"enabled", a.gpuInductionGraph},
          {"captures", st.pcgGraphCaptures},
          {"replays", st.pcgGraphReplays},
          {"capture_fallbacks", st.pcgGraphFallbacks}}},
        {"conditional_pcg_graph",
         {{"enabled", a.gpuInductionConditionalGraph},
          {"captures", st.condGraphCaptures},
          {"launches", st.condGraphLaunches},
          {"active_steps", st.condGraphActiveSteps},
          {"residual_readbacks", st.condGraphReadbacks}}},
        {"water_evaluation_graph",
         {{"enabled", a.gpuWaterEvaluationGraph},
          {"builds", st.evalGraphBuilds},
          {"launches", st.evalGraphLaunches},
          {"replays", st.evalGraphReplays},
          {"partial_stream_launches", st.evalGraphPartial},
          {"errors", st.evalGraphRejected}}}}},
      {"molecular_pcg",
       {{"calls", st.pcgCalls},
        {"iterations", st.pcgIterations},
        {"residual_replacements", st.pcgResidualReplacements},
        {"warm_hits", st.warmStartHits},
        {"warm_cold", st.warmStartCold},
        {"warm_bgs_predicted", st.warmStartPredicted},
        {"device_convergence_checks", st.pcgDeviceChecks},
        {"host_polls", st.pcgHostPolls},
        {"poll_interval", a.gpuInductionPollInterval},
        {"resident_partial_uploads", st.residentPartialUploads},
        {"resident_site_copies", st.residentSiteCopies},
        {"permanent_field_overlaps", st.permanentFieldOverlaps}}},
      {"real_space_dispersion",
       {{"mode", a.gpuLocalRealDispersion
                     ? ((mbxFlexibleWater || a.gpuRigidWaterDispersionRebuilds)
                            ? (a.verifyLocalRealDispersion ? 6 : 5)
                            : (a.verifyLocalRealDispersion ? 4 : 3))
                     : (a.localRealDispersion ? (a.verifyLocalRealDispersion ? 2 : 1) : 0)},
        {"full_total", st.realDispFull},
        {"full_cpu", realFullCPU},
        {"full_gpu", st.realDispGPUBases},
        {"native_bases_gpu_attempted_fallbacks", st.realDispNativeBaseFallbacks},
        {"incremental_total", st.realDispUpdates},
        {"incremental_gpu", st.realDispGPUDeltas},
        {"incremental_cpu", realIncCPU},
        {"incremental_gpu_fallbacks", st.realDispGPUFallbacks + st.realDispGPUNative},
        {"memo_hits", st.realDispHits},
        {"unsupported_fallbacks", st.realDispUnsupported}}},
      {"reciprocal_dispersion",
       {{"enabled_gpu", a.gpuReciprocalDispersion},
        {"incremental_total", st.recipDispIncremental},
        {"rebases_total", st.recipDispRebases},
        {"whole_mesh_total", st.recipDispWhole},
        {"gpu_deltas", st.recipDispGPUDeltas},
        {"gpu_bases", st.recipDispGPUBases},
        {"gpu_whole", st.recipDispGPUWhole},
        {"gpu_fallbacks", st.recipDispGPUFallbacks},
        {"gpu_self_terms", st.recipDispGPUSelf}}},
      {"packed_transfers",
       {{"enabled", a.gpuPackedTermResults},
        {"packed_calls", st.packedTermCalls},
        {"evaluations", st.packedEvaluations},
        {"single_transfer", st.packedSingleTransfer},
        {"single_all_four_terms", st.packedSingleAllFour},
        {"single_all_four_fraction", packedFourFraction},
        {"empty_transfers", st.packedEmpty},
        {"multiple_transfers", st.packedMultipleTransfers}}},
      {"pressure_backend",
       {{"configured_estimator", mbxPressureEstimator()},
        {"last_backend", std::string(lastFlexiblePressureBackend)},
        {"samples", pd.samples},
        {"gpu_isotropic", pd.gpuIsotropic},
        {"native_analytic", pd.nativeAnalytic},
        {"stencil_fallbacks", pd.stencilFallbacks},
        {"non_orthorhombic_fallbacks", pd.nonOrthorhombicFallbacks},
        {"empty_box", pd.emptyBox}}}};
}

std::string System::formatMBXW512Diagnostics(std::string_view label, const MBXEngine::Statistics& st,
                                             const MBXPressureDiagnostics& pd) const
{
  const auto& a = mbxMCAcceleration;
  const std::size_t realFullCPU = st.realDispFull >= st.realDispGPUBases ? (st.realDispFull - st.realDispGPUBases) : 0uz;
  const std::size_t realIncCPU =
      st.realDispUpdates >= st.realDispGPUDeltas ? (st.realDispUpdates - st.realDispGPUDeltas) : 0uz;
  const std::string fourPct =
      st.packedEvaluations
          ? std::format("{:.2f}%", 100.0 * static_cast<double>(st.packedSingleAllFour) /
                                       static_cast<double>(st.packedEvaluations))
          : std::string{"n/a"};
  std::ostringstream out;
  std::println(out, "MBX GPU/execution diagnostics ({})", label);
  std::println(out, "  Effective 2B route: {}", mbxEffectiveTwoBodyRoute());
  std::println(out, "  CUDA Graphs: regular={} (captures={}, replays={}, fallbacks={}) | conditional={} "
                    "(captures={}, launches={}, active_steps={}, readbacks={}) | eval_graph={} (builds={}, "
                    "launches={}, replays={}, partial={}, errors={})",
               a.gpuInductionGraph, st.pcgGraphCaptures, st.pcgGraphReplays, st.pcgGraphFallbacks,
               a.gpuInductionConditionalGraph, st.condGraphCaptures, st.condGraphLaunches, st.condGraphActiveSteps,
               st.condGraphReadbacks, a.gpuWaterEvaluationGraph, st.evalGraphBuilds, st.evalGraphLaunches,
               st.evalGraphReplays, st.evalGraphPartial, st.evalGraphRejected);
  std::println(out, "  Molecular PCG: calls={} | iterations={} | warm_hits={} | warm_cold={} | device_checks={} | "
                    "host_polls={} (poll_interval={}) | residual_replacements={} | resident_uploads/sites={}/{} | "
                    "permanent_overlaps={}",
               st.pcgCalls, st.pcgIterations, st.warmStartHits, st.warmStartCold, st.pcgDeviceChecks, st.pcgHostPolls,
               a.gpuInductionPollInterval, st.pcgResidualReplacements, st.residentPartialUploads,
               st.residentSiteCopies, st.permanentFieldOverlaps);
  std::println(out, "  Real-space dispersion: full_cpu={} (full={} - gpu_bases={}) | full_gpu={} | "
                    "native_bases(gpu_attempted_fallbacks)={} | incremental_gpu={} | incremental_cpu={} | "
                    "inc_gpu_fallbacks={} | hits={} | unsupported={}",
               realFullCPU, st.realDispFull, st.realDispGPUBases, st.realDispGPUBases, st.realDispNativeBaseFallbacks,
               st.realDispGPUDeltas, realIncCPU, st.realDispGPUFallbacks + st.realDispGPUNative, st.realDispHits,
               st.realDispUnsupported);
  std::println(out, "  Reciprocal dispersion: gpu_enabled={} | incremental={} (gpu_deltas={}) | rebases={} "
                    "(gpu_bases={}) | whole={} (gpu_whole={}) | gpu_fallbacks={} | gpu_self={}",
               a.gpuReciprocalDispersion, st.recipDispIncremental, st.recipDispGPUDeltas, st.recipDispRebases,
               st.recipDispGPUBases, st.recipDispWhole, st.recipDispGPUWhole, st.recipDispGPUFallbacks,
               st.recipDispGPUSelf);
  std::println(out, "  Packed transfers: enabled={} | calls={} | evaluations={} | single={} | single_all_four={} ({}) "
                    "| empty={} | multiple={}",
               a.gpuPackedTermResults, st.packedTermCalls, st.packedEvaluations, st.packedSingleTransfer,
               st.packedSingleAllFour, fourPct, st.packedEmpty, st.packedMultipleTransfers);
  std::println(out, "  Pressure backend: samples={} | gpu_isotropic={} | native_analytic={} | stencil_fallbacks={} | "
                    "non_orthorhombic_fallbacks={} | last_backend={}",
               pd.samples, pd.gpuIsotropic, pd.nativeAnalytic, pd.stencilFallbacks, pd.nonOrthorhombicFallbacks,
               lastFlexiblePressureBackend.empty() ? "none" : lastFlexiblePressureBackend);
  return out.str();
}

double System::mbxDirectPolarization() const
{
  std::array<double, 7> terms{};
  (void)mbxEnergy(0, {}, {}, &terms, true);
  return terms[MBXEngine::InducedElectrostatics];
}

RunningEnergy System::mbxGradients(std::span<const Atom> moleculeAtoms, std::span<AtomDynamics> moleculeDynamics,
                                   double3x3* strainDerivative) const
{
  if (mbxMCAcceleration.gpuWaterESP)
    throw std::invalid_argument("Analytic MBX gradients do not implement water ESP. Use GPU isotropic pressure.");
  if (mbxMCAcceleration.gpuCO2ESP)
    throw std::invalid_argument("MBXGPUCO2ESP supports scalar MC energies. Its gradients and virial are unavailable.");
  if (moleculeDynamics.size() != moleculeAtoms.size())
    throw std::invalid_argument("[MBX]: the gradients require an entry per atom of the molecules");

  const MBXEngine::Configuration configuration = mbxConfiguration(moleculeAtoms);
  std::vector<double> gradients(configuration.xyz.size());
  std::array<double, 9> virial{};
  const MBXEngine::Terms terms =
      mbx.energyAndGradients(mbxSettings, mbxHost(), mbxFrameworkPermanentEnergy, configuration, gradients, virial,
                             !mbxMutualInduction, strainDerivative != nullptr, mbxFlexibleWater);
  for (std::size_t i = 0; i < moleculeDynamics.size(); ++i)
  {
    moleculeDynamics[i].gradient +=
        Units::KCalPerMolToEnergy * double3(gradients[3 * i], gradients[3 * i + 1], gradients[3 * i + 2]);
  }
  if (strainDerivative)
  {
    // the virial of MBX is minus the derivative with respect to the strain
    *strainDerivative -= Units::KCalPerMolToEnergy * double3x3(virial[0], virial[3], virial[6], virial[1], virial[4],
                                                               virial[7], virial[2], virial[5], virial[8]);
  }
  RunningEnergy result{};
  result.mbxEnergy = MBXEngine::retainedEnergy(terms, mbxFlexibleWater) / Units::EnergyToKCalPerMol;
  return result;
}

double System::mbxMinimizationEnergyGradient(double3x3* strainDerivative)
{
  auto dynamics = spanOfMoleculeDynamics();
  auto configuration = mbxConfiguration(spanOfMoleculeAtoms());
  auto host = mbxHost();
  double3x3 frame = double3x3::identity();

  // A shear can rotate the lattice away from helPME's XAligned convention. Express the
  // cell and all coordinates in a common frame, then rotate the derivatives back.
  const double3x3& cell = simulationBox.cell;
  if (!mbxMinimizationCluster && (cell.ay != 0.0 || cell.az != 0.0 || cell.bz != 0.0))
  {
    frame = alignMinimizationHost(host, cell);
    auto& xyz = configuration.xyz;
    for (std::size_t i = 0; i < xyz.size(); i += 3)
    {
      const double3 position = frame.transpose() * double3(xyz[i], xyz[i + 1], xyz[i + 2]);
      xyz[i] = position.x;
      xyz[i + 1] = position.y;
      xyz[i + 2] = position.z;
    }
  }
  std::vector<double> gradient(configuration.xyz.size());
  std::array<double, 9> virial{};
  const double total = mbx.fullEnergyAndGradients(mbxSettings, host, configuration, gradient, mbxMinimizationCluster,
                                                  mbxMinimizationGPUWaterTrimerCalls.get(),
                                                  strainDerivative ? &virial : nullptr, mbxMinimizationGPUWater,
                                                  mbxMinimizationWaterTerms, &mbxWaterDerivativeStats);
  for (std::size_t i = 0; i < dynamics.size(); ++i)
    dynamics[i].gradient = Units::KCalPerMolToEnergy *
                           (frame * double3(gradient[3 * i], gradient[3 * i + 1], gradient[3 * i + 2]));
  if (strainDerivative)
  {
    const double3x3 atomicVirial(virial[0], virial[3], virial[6], virial[1], virial[4], virial[7],
                                 virial[2], virial[5], virial[8]);
    *strainDerivative = -Units::KCalPerMolToEnergy * (frame * atomicVirial * frame.transpose());
  }
  return total * Units::KCalPerMolToEnergy;
}

ForceField System::mbxRetainedForceField() const
{
  ForceField retained = forceField;
  retained.useCharge = false;
  retained.omitInterInteractions = true;
  retained.omitEwaldFourier = true;
  return retained;
}

bool System::acceptMBX(RandomNumber& random, Move::Types move, std::size_t component,
                       std::optional<std::size_t> replacedMolecule, std::span<const Atom> trial,
                       const RunningEnergy& shortRange, double classicalEnergyDifference,
                       RunningEnergy& energyDifference, std::array<double, 7>* terms, double* acceptanceProbability)
{
  // The classical block corrects the entire path with one endpoint decision.
  if (!usesMBX() || mbxBlockClassicalActive || mbxSingleTest(move, component)) return true;
  if (raspa27_da) raspa27_da(2);
  Raspa27Scope p27_correction("DA2_evaluation");
  std::string numericalRow;
  const auto before = mbx.statistics.espDeltaU.samples;

  const RunningEnergy sampledDifference =
      MC_Moves::timed(*this, components[component], move, Move::Timing::MBX,
                      [&] { return mbxTrialDifference(component, replacedMolecule, trial, shortRange, terms, &numericalRow); });

  if (mbxMCAcceleration.probing)
    mbxMCAcceleration.probeDelta = sampledDifference.potentialEnergy() * Units::EnergyToKCalPerMol;
  if (raspa27_active && raspa27_active() && std::getenv("RASPA28_DA_TRACE"))
    std::fprintf(stderr, "R28_DA %d %.17g\n", static_cast<int>(move),
                 (sampledDifference.potentialEnergy() - classicalEnergyDifference) * Units::EnergyToKCalPerMol);
  // the classical test accepted on exp(-beta dU_classical); this one makes the product exact for dU_sampled
  const double probability =
      MC_Moves::boundedExp(-beta * (sampledDifference.potentialEnergy() - classicalEnergyDifference));
  if (acceptanceProbability)
    *acceptanceProbability = std::min(1.0, *acceptanceProbability) * std::min(1.0, probability);
  std::array<std::size_t, 2>& counts = mbxAcceptance[std::to_underlying(move)];
  ++counts[0];
  const double draw = random.uniform();
  if (mbxMCAcceleration.probing)
  {
    mbxMCAcceleration.probeAcceptance = std::min(1.0, probability);
    mbxMCAcceleration.probeDraw = draw;
  }
  if (!numericalRow.empty())
  {
    auto& sink = energyTermsLogSink;
    // Reuse the actual stage-two draw without touching the MC chain or its random stream.
    std::print(*sink.numerical, "{}\"{}\",{:.17g},{:.17g},{},", numericalRow, Move::moveNames[std::to_underlying(move)],
               draw, std::min(1.0, probability), draw < probability);
    if (mbx.statistics.espDeltaU.samples != before)
    {
      const double referenceGap = sampledDifference.potentialEnergy() - classicalEnergyDifference -
                                  mbx.statistics.espDeltaU.last / Units::EnergyToKCalPerMol;
      const double p = std::min(1.0, MC_Moves::boundedExp(-beta * referenceGap));
      const bool changed = (draw < probability) != (draw < p);
      std::println(*sink.numerical, "{:.17g},{},{}", p, draw < p, changed);
      ++sink.compared;
      if (changed) ++sink.flips;
    }
    else std::println(*sink.numerical, ",,");
    if (!*sink.numerical) throw std::runtime_error("Failed to write " + sink.numericalPath);
    ++sink.rows;
  }
  if (draw >= probability)
  {
    if (pinnedMBXTrial.owner == this) pinnedMBXTrial.pending.reset();
    if (raspa27_da) raspa27_da(3);
    return false;
  }
  if (raspa27_da) raspa27_da(4);
  ++counts[1];
  if (pinnedMBXTrial.owner == this && pinnedMBXTrial.pending && replacedMolecule)
  {
    auto& window = pinnedMBXTrial;
    const auto xyz = window.kept.xyz.begin() + 9 * *replacedMolecule;
    std::copy(window.candidate.begin(), window.candidate.end(), xyz);
    window.retained = window.pending;
    window.key = window.pendingKey;
    window.pending.reset();
  }
  energyDifference = sampledDifference;
  return true;
}

std::string System::writeMBXStatistics() const
{
  if (!usesMBX()) return {};
  std::ostringstream stream;
  if (mbxDelayedAcceptance)
  {
    std::print(stream, "MBX acceptance of the moves the classical force field accepted\n");
    std::print(stream, "===============================================================================\n\n");
  }
  for (std::size_t move = 0; move < mbxAcceptance.size(); ++move)
  {
    if (mbxAcceptance[move][0] == 0) continue;
    std::print(stream, "{:<32} tested: {:>12} accepted: {:>12} ({:8.4f} [%])\n", Move::moveNames[move],
               mbxAcceptance[move][0], mbxAcceptance[move][1],
               100.0 * static_cast<double>(mbxAcceptance[move][1]) / static_cast<double>(mbxAcceptance[move][0]));
  }
  const MBXEngine::Statistics& statistics = mbx.statistics;
  std::print(stream, "\nMBX evaluations\n");
  std::print(stream, "===============================================================================\n\n");
  std::print(stream, "Energies:                 {:>12} (remembered: {:>12})\n", statistics.exactCalls,
             statistics.exactHits);
  std::print(stream, "Energies, direct only:    {:>12} (remembered: {:>12})\n", statistics.surrogateCalls,
             statistics.surrogateHits);
  std::print(stream, "Energies with gradients:  {:>12}\n", statistics.gradientCalls);
  if (mbxMCAcceleration.gpuFP32DefectCorrection || mbxMCAcceleration.gpuHylleraasEnergy)
  {
    std::print(stream, "Experimental molecular PCG (run totals)\n");
    std::print(stream, "  Solves: {}  FP32 inner steps: {}  corrections: {}  FP64 fallbacks: {}\n",
               statistics.experimentalPCGSolves, statistics.fp32InnerSteps, statistics.fp32Corrections,
               statistics.fp32Fallbacks);
    if (statistics.experimentalPCGSolves)
      std::print(stream, "  Max true residual squared: {:.8e}  Max |Hylleraas correction|: {:.8e} [kcal/mol]\n",
                 statistics.experimentalMaxResidual2, statistics.maxAbsHylleraasCorrection);
  }
  if (mbxMCAcceleration.espValidationEvery)
  {
    std::print(stream, "ESP validation (run totals, ESP - native CPU PME, kcal/mol of box)\n");
    std::print(stream, "  Every {} uncached full ESP evaluations, {} eligible, {} reference failures, {:.6f} s "
               "reference overhead\n", mbxMCAcceleration.espValidationEvery, statistics.espEligible,
               statistics.espReferenceFailures, statistics.espReferenceSeconds);
    std::print(stream, "  Absolute warning threshold: {:.8e} [kcal/mol]\n", mbxMCAcceleration.espWarningThreshold);
    std::print(stream, "  {:<25} {:>9} {:>15} {:>15} {:>15} {:>10}\n", "Observable", "Samples", "Signed mean",
               "RMS", "Max abs", "Warnings");
    const auto row = [&](std::string_view label, const auto& error)
    {
      if (error.samples)
        std::print(stream, "  {:<25} {:9} {:15.7e} {:15.7e} {:15.7e} {:10}\n", label, error.samples,
                   error.mean(), error.rms(), error.maximum, error.aboveThreshold);
      else
        std::print(stream, "  {:<25} {:9}  not sampled\n", label, 0);
    };
    row("Retained MBX energy", statistics.espEnergy);
    row("Permanent electrostatics", statistics.espPermanent);
    row("Induced electrostatics", statistics.espInduced);
    row("Molecular trial delta U", statistics.espDeltaU);
    if (statistics.espDeltaU.aboveThreshold)
      std::print(stream, "  WARNING: sampled molecular trial energy differences exceeded the ESP threshold.\n");
    if (statistics.espReferenceFailures)
      std::print(stream, "  WARNING: unsuccessful CPU PME references were excluded from the error statistics.\n");
  }
  if (const auto& sink = energyTermsLogSink; sink.numerical)
    std::print(stream, "MBX numerical trial log: {} ({} rows, {} stage-two comparisons, {} different decisions)\n",
               sink.numericalPath, sink.rows, sink.compared, sink.flips);
  std::print(stream, "MBX systems built:        {:>12} (used again: {:>12})\n", statistics.rebuilds,
             statistics.reuses);
  std::print(stream, "Framework field meshes:   {:>12} (evaluations with it: {:>12})\n", statistics.fieldBuilds,
             statistics.fieldCalls);
  constexpr std::array<std::string_view, 5> termNames{"two-body", "three-body", "four-body", "dispersion",
                                                      "electrostatics"};
  for (std::size_t term = 0; term < termNames.size(); ++term)
  {
    std::print(stream, "{:<25} {:14f} [s]\n", std::format("Time {}:", termNames[term]), statistics.seconds[term]);
  }
  if (!mbxMCAcceleration.planNotes.empty())
  {
    std::print(stream, "\nMBX plan notes:\n");
    for (const auto& note : mbxMCAcceleration.planNotes) std::print(stream, "  - {}\n", note);
  }
  if (mbxMCAcceleration.tuneReport)
  {
    const auto& tr = *mbxMCAcceleration.tuneReport;
    std::print(stream, "\nMBX AutoTune summary (startup calibration elapsed: {:.6f} [s], excluded from production)\n",
               tr.value("elapsed_s", mbxMCAcceleration.tuneElapsedSeconds));
    std::print(stream, "  Status: {} | Selected: {} | Gain vs Auto: {:.4f}\n",
               tr.value("status", std::string{"unknown"}), tr.value("selected", std::string{"Auto"}),
               tr.value("gain_vs_auto", 0.0));
    if (tr.contains("reason")) std::print(stream, "  Reason: {}\n", tr.at("reason").get<std::string>());
    if (tr.contains("overrides")) std::print(stream, "  Selected overrides: {}\n", tr.at("overrides").dump());
    if (tr.contains("candidates") && tr.at("candidates").is_array())
    {
      for (const auto& c : tr.at("candidates"))
      {
        const double meanMs = c.value("mean_ms_per_step", 0.0);
        std::print(stream, "  Candidate {:<34} status={:<17} mean_ms={:>10.5f} max_err={:.3e} disp_err={:.3e} "
                           "pcg_err={:.3e} overrides={}",
                   c.value("name", std::string{}), c.value("status", std::string{}), meanMs,
                   c.value("max_energy_error_kcal_mol", 0.0), c.value("max_dispersion_error_kcal_mol", 0.0),
                   c.value("max_pcg_electrostatics_error_kcal_mol", 0.0),
                   c.contains("overrides") ? c.at("overrides").dump() : "{}");
        if (const auto excl = c.value("exclusion", std::string{}); !excl.empty())
          std::print(stream, " exclusion=\"{}\"", excl);
        if (c.contains("first_mismatch")) std::print(stream, " first_mismatch={}", c.at("first_mismatch").dump());
        std::print(stream, "\n");
      }
    }
    if (tr.contains("pressure_probe"))
    {
      const auto& pp = tr.at("pressure_probe");
      std::print(stream, "  Pressure probe: status={} samples/cycle={:.6f} recommended={} applied={} reason=\"{}\"\n",
                 pp.value("status", std::string{}), pp.value("samples_per_cycle", 0.0),
                 pp.value("recommended_estimator", std::string{"n/a"}), pp.value("applied", false),
                 pp.value("hold_reason", pp.value("reason", std::string{})));
    }
    if (tr.contains("dispersion_full_rebuild_probe"))
    {
      const auto& dp = tr.at("dispersion_full_rebuild_probe");
      std::print(stream, "  Dispersion full-rebuild probe (unweighted): status={}", dp.value("status", std::string{}));
      if (dp.contains("max_dispersion_error_kcal_mol") && dp.at("max_dispersion_error_kcal_mol").is_number())
        std::print(stream, " disp_err={:.3e} kcal/mol", dp.at("max_dispersion_error_kcal_mol").get<double>());
      if (dp.contains("reason")) std::print(stream, " {}", dp.value("reason", std::string{}));
      std::print(stream, "\n");
    }
  }
  std::print(stream, "\n{}", formatMBXW512Diagnostics("run-total lifetime", statistics, mbxPressureTotals));
  std::print(stream, "\n");
  return stream.str();
}

bool System::mbxBlockUsesHostField() const { return blockUsesHostField(*this); }

RunningEnergy System::computeTotalEnergies(bool* overlap, std::span<double> mbxEnergyTerms)
{
  if (!mbxEnergyTerms.empty() && (!usesMBX() || mbxEnergyTerms.size() != 7))
    throw std::invalid_argument("MBX energy decomposition requires a configured MBX system and seven terms");
  return usesMBX() ? computeMBXEnergies(overlap, mbxEnergyTerms) : computeClassicalEnergies(overlap);
}

RunningEnergy System::computeMBXEnergies(bool* overlap, std::span<double> mbxEnergyTerms)
{
  validateMBXComponentDefinitions();
  if (!mbxEnergyTerms.empty() && mbxEnergyTerms.size() != 7)
    throw std::invalid_argument("MBX energy decomposition requires a configured MBX system and seven terms");
  if (fixedFrameworkStoredEik.empty())
  {
    precomputeTotalRigidEnergy();
  }

  const auto host = spanOfFrameworkAtoms();
  const auto guests = spanOfMoleculeAtoms();
  RunningEnergy result;
  Interactions::computeExternalFieldEnergy(hasExternalField, forceField, simulationBox, guests, result,
                                           externalFieldInterpolationGrid, overlap);
  result.frameworkMoleculeVDW = Interactions::computeFrameworkMoleculeEnergy(
                                    forceField, simulationBox, interpolationGrids, framework, host, guests, overlap)
                                    .frameworkMoleculeVDW;
  result.tail = Interactions::computeFrameworkMoleculeTailEnergy(forceField, simulationBox, host, guests).tail;
  // The classical overlap between the molecules is no part of the sampled energy, but it is the support of the
  // chain: every move of a molecule refuses a trial with a pair above the overlap criterion, which keeps the
  // configurations out of the short distances the polynomials of MBX were not fitted for. A move that asks for the
  // overlap of a whole configuration (hybrid Monte Carlo, the volume move) is held to the same support; it took a
  // trajectory into such a hole on a lower energy. Tested per pair, not on the sum.
  if (overlap && !*overlap)
  {
    const std::optional<RunningEnergy> screening =
        Interactions::computeInterMolecularEnergyWithOverlapCheck(forceField, simulationBox, guests);
    if (!screening.has_value() || !isFiniteDouble(screening->moleculeMoleculeVDW)) *overlap = true;
  }
  // A configuration with an overlap is refused by the move that asked: MBX is not given it (it can refuse sites
  // that are this close with an exception, which ended the run where the move only had to be rejected).
  if (overlap && *overlap) return result;
  // The classical force field proposes the next trial with these reciprocal-space structure factors.
  (void)Interactions::computeEwaldFourierEnergy(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik,
                                                forceField, simulationBox, components, numberOfMoleculesPerComponent,
                                                guests, netChargeFramework, framework, host);
  std::array<double, 7> terms{};
  result.mbxEnergy = mbxEnergy(0, {}, {}, mbxEnergyTerms.empty() ? nullptr : &terms);
  if (!mbxEnergyTerms.empty()) std::ranges::copy(terms, mbxEnergyTerms.begin());
  return result;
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

  if (forceField.computePolarization)
  {
    std::span<double3> moleculeElectricField = spanOfMoleculeElectricField();

    std::fill(moleculeElectricField.begin(), moleculeElectricField.end(), double3(0.0, 0.0, 0.0));

    RunningEnergy frameworkMoleculeEnergy = Interactions::computeFrameworkMoleculeElectricField(
        forceField, simulationBox, moleculeElectricField, frameworkAtomPositions, moleculeAtomPositions, overlap);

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

    RunningEnergy tailEnergy = computeTailCorrectionEnergies();

    RunningEnergy ewaldEnergy = Interactions::computeEwaldFourierElectricField(
        eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, forceField, simulationBox,
        moleculeElectricField, components, numberOfMoleculesPerComponent, moleculeAtomPositions, netChargeFramework,
        framework, frameworkAtomPositions);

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

    RunningEnergy tailEnergy = computeTailCorrectionEnergies();

    RunningEnergy ewaldEnergy = Interactions::computeEwaldFourierEnergy(
        eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik, forceField, simulationBox, components,
        numberOfMoleculesPerComponent, moleculeAtomPositions, netChargeFramework, framework, frameworkAtomPositions);

    RunningEnergy externalFieldEnergy;
    Interactions::computeExternalFieldEnergy(hasExternalField, forceField, simulationBox, moleculeAtomPositions,
                                             externalFieldEnergy, externalFieldInterpolationGrid, overlap);

    return frameworkMoleculeEnergy + intermolecularEnergy + tailEnergy + ewaldEnergy + runningIntraEnergy +
           externalFieldEnergy;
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

RunningEnergy System::computePolarizationEnergy() noexcept
{
  RunningEnergy energy{};

  std::span<const Atom> moleculeAtomPositions = spanOfMoleculeAtoms();
  std::span<double3> moleculeElectricField = spanOfMoleculeElectricField();

  for (std::size_t i = 0; i < moleculeAtomPositions.size(); ++i)
  {
    std::size_t type = moleculeAtomPositions[i].type;
    // The polarization coupling is scaled by the atom's Coulomb scaling so that a fractional (CFCMC)
    // molecule decouples from the field as lambda decreases (matching the incremental moves).
    double polarizability = moleculeAtomPositions[i].scalingCoulomb *
                            forceField.pseudoAtoms[type].polarizability / Units::CoulombicConversionFactor;
    energy.polarization -= 0.5 * polarizability * double3::dot(moleculeElectricField[i], moleculeElectricField[i]);
  }

  return energy;
}

void System::computeTotalElectrostaticPotential() noexcept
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

void System::computeTotalElectricField() noexcept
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

  Interactions::computeEwaldFourierElectricField(eik_x, eik_y, eik_z, eik_xy, fixedFrameworkStoredEik, storedEik,
                                                 forceField, simulationBox, moleculeElectricField, components,
                                                 numberOfMoleculesPerComponent, moleculeAtomPositions,
                                                 netChargeFramework, framework, frameworkAtomPositions);
}

std::pair<EnergyStatus, double3x3> System::computeMolecularPressure(bool symmetrize)
{
  return computeMolecularPressureImpl(symmetrize, false);
}

void System::updateMolecularPressureForMC(double logVolumeStep)
{
  std::optional<double> mbxVirial;
  lastFlexiblePressureBackend = "native_cpu";
  const char* trace = std::getenv("RASPA_MBX_TIME_FLEX_VIRIAL");
  const bool timeSample = (mbxFlexibleWater || usesIsotropicMBXPressure()) && trace && std::string_view(trace) == "1";
  const auto start = timeSample ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
  if (usesIsotropicMBXPressure())
    mbxVirial = waterIsotropicMBXVirial(logVolumeStep, lastFlexiblePressureBackend);
  if (mbxMCAcceleration.gpuWaterESP && !mbxVirial)
    throw std::runtime_error("A water ESP pressure stencil is unavailable. Refusing an analytic PME substitution.");
  // A declined stencil uses the central analytic gradients, molecular COM correction and force-field virial.
  auto [energy, virial] = computeMolecularPressureImpl(true, mbxVirial.has_value());
  if (timeSample)
  {
    const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    std::fprintf(stderr, "FLEX_PRESSURE_TIME backend=%s seconds=%.12g\n", lastFlexiblePressureBackend.data(), seconds);
  }
  currentEnergyStatus = std::move(energy);
  if (usesIsotropicMBXPressure())
  {
    currentMBXIsotropicExcessPressure = (virial.trace() / 3.0 + mbxVirial.value_or(0.0)) / simulationBox.volume;
    currentExcessPressureTensor = PressureData::unavailableTensor();
  }
  else
  {
    currentMBXIsotropicExcessPressure.reset();
    currentExcessPressureTensor = virial / simulationBox.volume;
  }
  if (usesMBX())
  {
    ++mbxPressureTotals.samples;
    if (usesIsotropicMBXPressure())
    {
      if (mbxVirial.has_value())
      {
        if (lastFlexiblePressureBackend == "empty")
          ++mbxPressureTotals.emptyBox;
        else
          ++mbxPressureTotals.gpuIsotropic;
      }
      else
      {
        ++mbxPressureTotals.nativeAnalytic;
        if (lastFlexiblePressureBackend == "native_non_orthorhombic")
          ++mbxPressureTotals.nonOrthorhombicFallbacks;
        else
          ++mbxPressureTotals.stencilFallbacks;
      }
    }
    else
    {
      ++mbxPressureTotals.nativeAnalytic;
    }
  }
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
  const bool gatherPolarization = forceField.computePolarization && forceField.useCharge && !moleculeAtoms.empty();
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
    {
      // Scaled by the atom's Coulomb scaling: fractional (CFCMC) molecules decouple from the field.
      polarizationPolarizability[i] =
          moleculeAtoms[i].scalingCoulomb *
          forceField.pseudoAtoms[static_cast<std::size_t>(moleculeAtoms[i].type)].polarizability /
          Units::CoulombicConversionFactor;
    }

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

  if (framework && framework->hasMobileAtoms())
  {
    const auto [frameworkIntraEnergy, frameworkIntraStrain] =
        Interactions::computeFrameworkIntraMolecularEnergyStrainDerivative(
            forceField, *framework, simulationBox, spanOfFrameworkAtoms(), pressureFrameworkSpan);
    pressureInfo.second += frameworkIntraStrain;

    // The energy of the framework with itself, which the running energies carry: its bonded terms and
    // intra-framework pairs, and the Ewald terms among its own charges (the Fourier sum of the mobile atoms with
    // themselves and with the fixed ones, their self and exclusion terms and the net-charge term). The Ewald energy
    // is quadratic in the charges, and the entries above hold its framework-molecule and molecule-molecule parts:
    // the framework part is the Ewald energy without the molecules. It was left out, so the average energies of a
    // flexible or mixed framework lacked it and disagreed with the running energies.
    double frameworkEwaldEnergy = 0.0;
    if (forceField.useCharge)
    {
      std::vector<std::complex<double>> scratchEikX(eik_x), scratchEikY(eik_y), scratchEikZ(eik_z),
          scratchEikXY(eik_xy);
      EwaldStructureFactor scratchStoredEik = storedEik;
      frameworkEwaldEnergy = Interactions::computeEwaldFourierEnergy(
                                 scratchEikX, scratchEikY, scratchEikZ, scratchEikXY, fixedFrameworkStoredEik,
                                 scratchStoredEik, forceField, simulationBox, components,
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

  if (usesMBX())
  {
    // Only the retained energy terms enter averages and heats.
    auto& status = pressureInfo.first;
    for (auto& entry : status.interComponentEnergies) entry.zero();
    for (auto& entry : status.intraComponentEnergies) entry.zero();
    for (auto& entry : status.frameworkComponentEnergies)
    {
      entry.CoulombicReal = EnergyDuDlambda(0.0, 0.0);
      entry.CoulombicFourier = EnergyDuDlambda(0.0, 0.0);
    }
    status.frameworkEnergy = EnergyDuDlambda(0.0, 0.0);
    // (the gradients take part in the atomic-to-molecular correction of the rigid molecules below)
    // (an installed MBX has no gradients of the energy without mutual induction: the energy is reported then, and
    // the pressure has no part of MBX)
    // With a rigid framework no pressure is reported: the gradients and virial of MBX (an evaluation of all its
    // terms with the framework as explicit charges, on the CPU) would be made for nothing at every sample. The
    // energy is then the one the moves sample, which the engine remembers.
    const bool pressureIsReported = !(framework.has_value() && framework->rigid);
    if (separateMBXVirial)
      status.mbxEnergy = EnergyDuDlambda(mbxEnergy(), 0.0);
    else
      status.mbxEnergy =
          pressureIsReported && (mbxMutualInduction || MBXEngine::gradientsWithoutMutualInduction())
              ? EnergyDuDlambda(mbxGradients(moleculeAtoms, pressureDynamics, &pressureInfo.second).mbxEnergy, 0.0)
              : EnergyDuDlambda(mbxEnergy(), 0.0);
  }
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
  thermostat.reset();  // None clears the property
  if (thermo.has_value())
  {
    thermostat = Thermostat(temperature, timeStep, translationalDegreesOfFreedom, rotationalDegreesOfFreedom,
                            thermo->thermostatChainLength, thermo->numberOfYoshidaSuzukiSteps,
                            thermo->timeScaleParameterThermostat);
    thermostat->type = thermo->type;
    thermostat->langevinFriction = thermo->langevinFriction;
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
    // as the input reader: an atom held by a fixed bond length or angle outside a rigid group has a constraint
    // force of its own, which the gradients the estimator uses do not hold (its g(r) then has another limit
    // than one)
    for (const Component& component : components)
    {
      if (component.rigid || component.distanceConstraints.empty()) continue;
      throw std::runtime_error(std::format(
          "[System]: the force-based RDF is not available with the distance constraints of component '{}': the "
          "constraint forces are not part of the forces it uses; use the conventional RDF, or make the constrained "
          "atoms a rigid group\n",
          component.name));
    }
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

void System::sampleForceBasedRDFFromCurrentGradients(std::size_t currentCycle, std::size_t currentBlock)
{
  if (!propertyRadialDistributionFunction.has_value()) return;

  // the force-based estimator needs the force along the free displacement of each site: a site of a rigid molecule,
  // fragment or framework group moves with its body and carries the total force of the body (the constraint forces
  // cancel in the sum), and a fixed framework site does not move at all
  std::span<const Atom> moleculeAtoms = spanOfMoleculeAtoms();
  std::span<const AtomDynamics> moleculeDynamics = spanOfMoleculeDynamics();
  std::vector<double3> moleculeGradients(moleculeAtoms.size());
  for (const Molecule& molecule : moleculeData)
  {
    const Component& component = components[molecule.componentId];
    std::vector<double3> bodyGradients(component.rigid ? 1uz : component.fragmentGraph.fragments.size());
    std::vector<std::optional<std::size_t>> bodyOfAtom(molecule.numberOfAtoms);
    for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
    {
      bodyOfAtom[i] = component.rigid ? std::optional<std::size_t>(0uz) : component.rigidFragmentContaining(i);
      if (bodyOfAtom[i].has_value()) bodyGradients[*bodyOfAtom[i]] += moleculeDynamics[molecule.atomIndex + i].gradient;
    }
    for (std::size_t i = 0; i != molecule.numberOfAtoms; ++i)
    {
      moleculeGradients[molecule.atomIndex + i] =
          bodyOfAtom[i].has_value() ? bodyGradients[*bodyOfAtom[i]] : moleculeDynamics[molecule.atomIndex + i].gradient;
    }
  }

  std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
  std::span<const AtomDynamics> frameworkDynamics = spanOfFrameworkDynamics();
  std::vector<double3> frameworkGradients(frameworkAtoms.size());
  std::vector<std::uint8_t> frameworkMobile(frameworkAtoms.size());
  if (framework.has_value() && frameworkDynamics.size() == frameworkAtoms.size())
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
                                             moleculeAtoms, moleculeGradients, currentCycle, currentBlock,
                                             weight());
}

void System::sampleForceBasedRDFWithFullGradients(std::size_t currentCycle, std::size_t currentBlock)
{
  if (!forceBasedRDFSampleDue(currentCycle)) return;

  // The estimator needs the forces of the potential the Markov chain samples. The gradient routines evaluate no
  // external-field and no polarization forces, so the RDF would be that of another potential.
  if (hasExternalField || forceField.computePolarization)
  {
    throw std::runtime_error(
        "The force-based RDF ('ComputeRDF') is not available with an external field or with polarization: their "
        "forces are not evaluated. Use the conventional RDF ('ComputeConventionalRDF').\n");
  }

  // Only the gradients are needed here. precomputeTotalGradients() also overwrites 'runningEnergies' with the
  // gradient-based energies, which do not contain the external-field and polarization terms. In Monte Carlo the
  // running energies are maintained incrementally by the moves, so preserve them: otherwise every RDF sample
  // silently drops these terms and the final energy drift check reports a spurious drift.
  const RunningEnergy savedRunningEnergies = runningEnergies;
  precomputeTotalGradients();
  runningEnergies = savedRunningEnergies;

  sampleForceBasedRDFFromCurrentGradients(currentCycle, currentBlock);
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

std::string System::writeMBXStatus() const
{
  if (!usesMBX()) return {};

  const double frameworkPermanentInternal = mbxFrameworkPermanentEnergy / Units::EnergyToKCalPerMol;
  const std::string energyTermsDestination =
      !writeEnergyLog ? std::string{"disabled"}
                      : (energyTermsLogSink.filePath.empty() ? std::string{"enabled"} : energyTermsLogSink.filePath);
  const bool hasConventionalWidom = std::ranges::any_of(components, [](const Component& component) {
    return component.mc_moves_probabilities.getProbability(Move::Types::Widom) > 0.0;
  });
  const std::string widomEnergyTermsDestination =
      !writeEnergyLog || !hasConventionalWidom
          ? std::string{"disabled"}
          : (energyTermsLogSink.widomFilePath.empty() ? std::string{"enabled"}
                                                       : energyTermsLogSink.widomFilePath);
  // The settings that simulation.json replaced, with the keys of the MBX settings file.
  std::string settingOverrides;
  const auto listOverride = [&settingOverrides](const std::string&, const std::string& settingsKey, const auto& value)
  {
    if (!value) return;
    if (!settingOverrides.empty()) settingOverrides += ", ";
    settingOverrides += std::format("{}={}", settingsKey, *value);
  };
  forEachMBXSettingOverride(mbxSettingOverrides, listOverride, listOverride);
  if (settingOverrides.empty()) settingOverrides = "none";
  return std::format(
      "MBX energy model\n"
      "===============================================================================\n"
      "Settings file: {}\n"
      "PME settings from simulation.json: {}\n"
      "Guest electrostatic PME device: {}\n"
      "Accepted-move energy terms: {}\n"
      "Widom-trial energy terms: {}\n"
      "Zero-loading Widom heat: {}\n"
      "Acceptance: {}\n"
      "Induction: {}\n"
      "{}Pressure estimator: {}\n"
      "Current retained MBX guest energy: {: .6e} [{}]\n"
      "Bare-framework permanent electrostatics removed from MBX: {: .6e} [{}]\n\n",
      mbxSettingsFilePath, settingOverrides,
      mbxGPUFlexibleWaterElectrostatics ? "CUDA (flexible-water permanent and induced energies; native CPU forces)"
                                        : (mbxUseGPUPME ? "CUDA (supported reciprocal terms)" : "CPU"),
      energyTermsDestination, widomEnergyTermsDestination, computeZeroLoadingHeatOfAdsorption ? "enabled" : "disabled",
      mbxBlockClassicalReference.value_or(false) ? "classical block proposals with a full MBX endpoint correction" :
      mbxDelayedAcceptance ? (mbxVolumeDelayedAcceptance.value_or(false)
                                  ? "delayed for molecular and isotropic volume moves"
                                  : "delayed for molecular moves; single MBX test for volume moves")
                           : "single test on the MBX energy",
      mbxMutualInduction ? "full (the induced dipoles polarize each other; solved iteratively)"
                         : "direct polarization only (MBXMutualInduction false): the dipoles follow the field of "
                           "the permanent charges, without mutual induction. NOT the full MBX potential",
      mbxFlexibleWater ? "Flexible water: MB-pol one-body deformation energy included\n" : "",
      mbxPressureEstimator() + ".", runningEnergies.mbxEnergy * Units::EnergyToKelvin,
      Units::displayedUnitOfEnergyString, frameworkPermanentInternal * Units::EnergyToKelvin,
      Units::displayedUnitOfEnergyString);
}

namespace
{
void writeMBXEnergyHeader(std::ostream& output, bool includeOneBody)
{
  output << "type,component,N,total,hg_VDW,hg_tail,mbx_tot,";
  if (includeOneBody) output << "E1b,";
  output << "E2b,E3b,E4b,Edisp,Eelec_perm,Eelec_ind,E_diff,Pacc\n";
}
}  // namespace

void System::configureEnergyTermsLog(std::string filePath, bool append)
{
  energyTermsLogSink = EnergyTermsLogSink{};
  if (usesMBX() && (mbxMCAcceleration.espValidationEvery || mbxMCAcceleration.pcgLogEvery))
  {
    const std::filesystem::path file(filePath);
    if (!file.parent_path().empty()) std::filesystem::create_directories(file.parent_path());
    auto& sink = energyTermsLogSink;
    sink.numericalPath = (file.parent_path() / ("mbx_validation." + file.filename().string())).string();
    const bool header = !append || !std::filesystem::exists(sink.numericalPath) ||
                        !std::filesystem::file_size(sink.numericalPath);
    sink.numerical = std::make_unique<std::ofstream>(sink.numericalPath, append ? std::ios::app : std::ios::out);
    if (!*sink.numerical) throw std::runtime_error("Cannot open " + sink.numericalPath);
    if (header)
      std::println(*sink.numerical,
          "phase,cycle,step,component,esp_evaluation,checked,trial_dU_kcal_mol,reference_dU_kcal_mol,"
          "dU_error_kcal_mol,state_error_kcal_mol,permanent_error_kcal_mol,induced_error_kcal_mol,"
          "threshold_kcal_mol,above_threshold,pcg_residual_squared,hylleraas_correction_kcal_mol,"
          "move,stage2_draw,stage2_probability,stage2_accept,reference_stage2_probability,reference_stage2_accept,changed");
  }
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
    if (usesMBX())
    {
      writeMBXEnergyHeader(*energyTermsLogSink.stream, mbxFlexibleWater);
    }
    else
    {
      *energyTermsLogSink.stream
          << "type,component,N,total,hg_VDW,gg_VDW,tail,hg_Charge,gg_Charge,E_ewald,E_diff,Pacc\n";
    }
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
    if (usesMBX())
    {
      *energyTermsLogSink.widomStream
          << "component,N,trial_N,current_total,trial_total,hg_VDW,hg_tail,mbx_tot,E2b,E3b,E4b,Edisp,"
             "Eelec_perm,Eelec_ind,E_insert,weight,weighted_E_insert\n";
    }
    else
    {
      *energyTermsLogSink.widomStream
          << "component,N,trial_N,current_total,trial_total,hg_VDW,gg_VDW,tail,hg_Charge,gg_Charge,E_ewald,"
             "E_insert,weight,weighted_E_insert\n";
    }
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
    if (mbxMCAcceleration.bufferedEnergyLog && !*energyTermsLogSink.stream)
      throw std::runtime_error(std::format("Unable to flush accepted energies to '{}'", energyTermsLogSink.filePath));
  }
  if (energyTermsLogSink.widomStream) std::flush(*energyTermsLogSink.widomStream);
}

void System::writeAcceptedEnergyLog(std::string_view moveType, std::size_t componentId,
                                    const RunningEnergy& totalEnergy, std::span<const double> mbxTerms,
                                    double energyDifference, double acceptanceProbability) const
{
  if (!writeEnergyLog) return;
  if (usesMBX() && mbxTerms.size() != 7)
  {
    throw std::invalid_argument(
        std::format("Accepted MBX energy log requires 7 subterms, received {}", mbxTerms.size()));
  }

  std::ostream& target = energyTermsLogSink.stream ? static_cast<std::ostream&>(*energyTermsLogSink.stream) : std::cerr;
  std::osyncstream output(target);
  if (!energyTermsLogSink.headerWritten)
  {
    if (usesMBX())
    {
      writeMBXEnergyHeader(output, mbxFlexibleWater);
    }
    else
    {
      output << "type,component,N,total,hg_VDW,gg_VDW,tail,hg_Charge,gg_Charge,E_ewald,E_diff,Pacc\n";
    }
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
    output << totalEnergy.frameworkMoleculeVDW << ',' << totalEnergy.tail << ',' << totalEnergy.mbxEnergy << ',';
    if (mbxFlexibleWater) output << mbxTerms[0] / Units::EnergyToKCalPerMol << ',';
    output << mbxTerms[1] / Units::EnergyToKCalPerMol << ',' << mbxTerms[2] / Units::EnergyToKCalPerMol << ','
           << mbxTerms[3] / Units::EnergyToKCalPerMol << ',' << mbxTerms[4] / Units::EnergyToKCalPerMol << ','
           << mbxTerms[5] / Units::EnergyToKCalPerMol << ',' << mbxTerms[6] / Units::EnergyToKCalPerMol << ',';
  }
  else
  {
    output << totalEnergy.frameworkMoleculeVDW << ',' << totalEnergy.moleculeMoleculeVDW << ',' << totalEnergy.tail
           << ',' << totalEnergy.frameworkMoleculeCharge << ',' << totalEnergy.moleculeMoleculeCharge << ','
           << totalEnergy.ewald_fourier + totalEnergy.ewald_self + totalEnergy.ewald_exclusion << ',';
  }
  output << energyDifference << ',' << acceptanceProbability << '\n';
  output.emit();
  if (!mbxMCAcceleration.bufferedEnergyLog || !energyTermsLogSink.stream)
    target.flush();
  else if (!output)
    throw std::runtime_error(std::format("Unable to write accepted energies to '{}'", energyTermsLogSink.filePath));
}

void System::writeWidomEnergyLog(std::size_t componentId, const RunningEnergy& trialTotalEnergy,
                                 std::span<const double> mbxTerms, double insertionEnergy,
                                 double widomWeight) const
{
  if (!writeEnergyLog) return;
  if (usesMBX() && mbxTerms.size() != 7)
  {
    throw std::invalid_argument(
        std::format("Widom MBX energy log requires 7 subterms, received {}", mbxTerms.size()));
  }

  std::ostream& target = energyTermsLogSink.widomStream
                             ? static_cast<std::ostream&>(*energyTermsLogSink.widomStream)
                             : std::cerr;
  std::osyncstream output(target);
  if (!energyTermsLogSink.widomHeaderWritten)
  {
    if (usesMBX())
    {
      output << "component,N,trial_N,current_total,trial_total,hg_VDW,hg_tail,mbx_tot,E2b,E3b,E4b,Edisp,"
                "Eelec_perm,Eelec_ind,E_insert,weight,weighted_E_insert\n";
    }
    else
    {
      output << "component,N,trial_N,current_total,trial_total,hg_VDW,gg_VDW,tail,hg_Charge,gg_Charge,E_ewald,"
                "E_insert,weight,weighted_E_insert\n";
    }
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
    output << trialTotalEnergy.frameworkMoleculeVDW << ',' << trialTotalEnergy.tail << ','
           << trialTotalEnergy.mbxEnergy << ',' << mbxTerms[1] / Units::EnergyToKCalPerMol << ','
           << mbxTerms[2] / Units::EnergyToKCalPerMol << ',' << mbxTerms[3] / Units::EnergyToKCalPerMol << ','
           << mbxTerms[4] / Units::EnergyToKCalPerMol << ',' << mbxTerms[5] / Units::EnergyToKCalPerMol << ','
           << mbxTerms[6] / Units::EnergyToKCalPerMol << ',';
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
  if (s.mbxMCAcceleration.bufferedEnergyLog) s.flushEnergyTermsLog();
  if (s.usesMBX())
  {
    // Execution caches are never serialized. A reader always starts cold.
    if (s.mbxMCAcceleration.keepCacheOnCheckpointWrite)
      ++s.retainedCacheCheckpointWrites;
    else
      s.mbx.forgetEnergies();
  }
  // Existing runs keep the v24/v26 layout. The native PCG choice affects
  // the converged energy at finite tolerance and must survive continuation.
  // Decide on the values, not on whether this run's input named them: a continuation that inherited a
  // setting from its archive must write it again, or the next continuation silently drops it.
  const auto& mc = s.mbxMCAcceleration;
  const bool extended = mc.mixedMolecularPCG || mc.generatedPIPs || mc.generatedPIPGradients ||
                        mc.genericLocalClusters || mc.genericElectrostatics;
  const bool solverOptions = mc.gpuFP32DefectCorrection || mc.gpuHylleraasEnergy || mc.espValidationEvery ||
                             mc.espWarningThreshold != 1.0e-4;
  const bool experimental = mc.waterSolverExtension() || mc.gpuRealSpaceCellList || mc.overlapPolicySpecified ||
                            s.mbxBlockClassicalReference.value_or(false);
  // Use the new layout only for opt-in modes. No device handles or cached trial data are serialized.
  const bool waterTrials = s.mbxGPURigidWaterPressureVirial || mc.gpuResidentWaterState ||
                           mc.gpuWaterEvaluationGraph || mc.gpuWaterTrialRollback ||
                           mc.gpuInductionConditionalGraph || mc.gpuInductionWarmStart ||
                           mc.gpuInductionDeviceConvergence || mc.gpuWaterDimerWarps || mc.gpuWaterConcurrentPIP;
  const bool rigidDispTune = mc.gpuRigidWaterDispersionRebuilds || mc.autoTunePressure;
  // The host check schedule cannot be inferred from poll=0 and device convergence off.
  const std::uint64_t archiveVersion = mc.gpuInductionBatchedChecks ? 34 :
      rigidDispTune ? 33 : waterTrials ? 32 : experimental ? 31 :
      mc.gpuBulkCO2Electrostatics ? 30 :
      (!mc.tuneSnapshot.empty() ? 29 : (solverOptions ? 28 : (extended ? 27 : (mc.gpuWaterESP ? 26 : 24))));
  archive << archiveVersion;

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

  const bool scalarOnlyPressure = s.usesIsotropicMBXPressure();
  archive << scalarOnlyPressure;
  if (scalarOnlyPressure)
    archive << s.currentMBXIsotropicExcessPressure;
  else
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

  // (version 3)
  archive << s.mbxSettings;
  archive << s.mbxFrameworkPermanentEnergy;
  archive << s.mbxSettingsFilePath;
  archive << s.mbxCacheFrameworkField;
  archive << s.mbxReuseStateEnergy;
  archive << s.mbxCBMCBlockLength;
  archive << s.writeEnergyLog;
  archive << s.computeZeroLoadingHeatOfAdsorption;
  archive << s.mbxReuseFrameworkSiteFields;
  archive << s.mbxMutualInduction;
  archive << s.mbxBlockDuringEquilibration;
  archive << s.mbxDelayedAcceptance;
  // Version 4 records the numerical energy model used for retained and pending states.
  archive << s.mbxMCAcceleration.gpuInductionMolecularPCG;
  archive << s.mbxUseGPUPME;
  archive << s.mbxMCAcceleration.waterTrimerCache;
  archive << s.mbxMCAcceleration.localCO2Clusters;
  archive << s.mbxMCAcceleration.acceptedDimerCache;
  archive << s.mbxMCAcceleration.gpuAcceptedDimerCache;
  archive << s.mbxMCAcceleration.localRealDispersion;
  archive << s.mbxMCAcceleration.gpuLocalRealDispersion;
  archive << s.mbxMCAcceleration.profileRealDispersion;
  archive << s.mbxMCAcceleration.verifyLocalRealDispersion;
  archive << s.mbxMCAcceleration.gpuReciprocalDispersion;
  archive << s.mbxMCAcceleration.gpuCO2Trimers;
  archive << s.mbxMCAcceleration.dimerModelCutoff;
  archive << s.mbxMCAcceleration.dimerLinearSearch;
  archive << s.mbxMCAcceleration.gpuDimerList;
  archive << s.mbxMCAcceleration.gpuIncrementalDimerSum;
  archive << s.mbxMCAcceleration.profileCBMC;
  archive << s.mbxMCAcceleration.dimerSkipHostPairRecords;
  archive << s.mbxMCAcceleration.gpuCompactDimerList;
  archive << s.mbxMCAcceleration.gpuInductionStreamOverlap;
  archive << s.mbxMCAcceleration.gpuInductionGeometryGuess;
  archive << s.mbxMCAcceleration.gpuInductionGraph;
  archive << s.mbxMCAcceleration.gpuInductionPollInterval;
  archive << s.mbxMCAcceleration.gpuWaterTrimers;
  archive << s.forceField.mbxGPUCBMCBufferedTransfers;
  archive << s.mbxMCAcceleration.gpuInductionGraphReuse;
  archive << s.mbxMCAcceleration.waterTrimerIncidentList;
  archive << s.mbxMCAcceleration.gpuWaterTrimerParallelPIP;
  archive << s.mbxMCAcceleration.gpuFusedDimerRows;
  archive << s.mbxMCAcceleration.localMonomerEnergy;
  archive << s.mbxMCAcceleration.gpuFrameworkPairDifference;
  archive << s.mbxMCAcceleration.gpuCBMCReusePacking;
  archive << s.mbxMCAcceleration.mbxGPUCBMCTrialGeometry;
  // v14 experimental binaries assigned incompatible meanings to this legacy bit.
  archive << false;
  archive << s.mbxMCAcceleration.gpuPackedTermResults;
  archive << s.mbxVolumeDelayedAcceptance;
  archive << s.mbxMCAcceleration.gpuCO2ESP;
  archive << s.mbxMCAcceleration.gpuPrelayoutInfluence;
  archive << s.mbxMCAcceleration.gpuWaterDampingTable;
  archive << s.mbxMCAcceleration.gpuCO2PairTensorReuse;
  archive << s.mbxMCAcceleration.gpuCO2PermanentPairReuse;
  archive << s.mbxFlexibleWater;
  archive << s.mbxGPUFlexibleWaterElectrostatics;
  archive << s.mbxGPUFlexibleWaterPressureVirial;
  archive << s.mbxMCAcceleration.localWaterClusters;
  archive << s.mbxMCAcceleration.gpuWaterTwoBody;
  archive << s.mbxMCAcceleration.gpuWaterTwoBodyRebuilds;
  archive << s.mbxMinimizationCluster;
  if (archiveVersion >= 26) archive << s.mbxMCAcceleration.gpuWaterESP;
  if (archiveVersion >= 27)
  {
    archive << mc.mixedMolecularPCG << mc.gpuMixedDipoleField << mc.generatedPIPs
            << mc.generatedPIPGradients << mc.genericLocalClusters << mc.genericElectrostatics;
  }
  if (archiveVersion >= 28)
    archive << mc.gpuFP32DefectCorrection << mc.gpuHylleraasEnergy << mc.espValidationEvery << mc.espWarningThreshold;
  if (archiveVersion >= 29) archive << mc.tuneSnapshot;
  if (archiveVersion >= 30) archive << mc.gpuBulkCO2Electrostatics;
  if (archiveVersion >= 31)
  {
    archive << s.mbxBlockClassicalReference << mc.gpuRealSpaceCellList << mc.overlapPolicySpecified
            << mc.gpuOverlapNonElectrostatics << mc.gpuInductionConditionalGraph << mc.gpuWaterPermanentFieldOverlap
            << mc.gpuInductionNeighborPreconditioner << mc.gpuWaterCuFFTDx << mc.gpuWaterMixedGuess << mc.gpuWaterESPGuess;
  }
  if (archiveVersion >= 32)
    archive << s.mbxGPURigidWaterPressureVirial << mc.gpuResidentWaterState << mc.gpuWaterEvaluationGraph
            << mc.gpuWaterTrialRollback << mc.gpuInductionWarmStart << mc.gpuInductionDeviceConvergence
            << mc.gpuWaterDimerWarps << mc.gpuWaterConcurrentPIP;
  if (archiveVersion >= 33) archive << mc.gpuRigidWaterDispersionRebuilds << mc.autoTunePressure;
  if (archiveVersion >= 34) archive << mc.gpuInductionBatchedChecks;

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
  if (versionNumber == 18)
    throw std::runtime_error(
        "Experimental v18 System archives have incompatible layouts. "
        "Continue with the originating executable or use its coordinate restart.");
  // Experimental format 25 did not identify the ESP splitting or mesh.
  if (versionNumber == 25)
    throw std::runtime_error("Legacy water ESP checkpoint has no grid provenance. Restart from coordinates.");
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

  bool scalarOnlyPressure = false;
  if (versionNumber >= 23) archive >> scalarOnlyPressure;
  s.currentMBXIsotropicExcessPressure.reset();
  if (scalarOnlyPressure)
  {
    archive >> s.currentMBXIsotropicExcessPressure;
    s.currentExcessPressureTensor = PressureData::unavailableTensor();
  }
  else
    archive >> s.currentExcessPressureTensor;
  archive >> s.currentEnergyStatus;

  archive >> s.numberOfHybridMCSteps;

  archive >> s.eik_xy;
  archive >> s.eik_x;
  archive >> s.eik_y;
  archive >> s.eik_z;
  archive >> s.storedEik;
  archive >> s.fixedFrameworkStoredEik;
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

  s.mbxSettingsFilePath.clear();
  s.mbxCacheFrameworkField.reset();
  s.mbxReuseStateEnergy.reset();
  s.mbxCBMCBlockLength.reset();
  s.mbxReuseFrameworkSiteFields.reset();
  s.mbxBlockDuringEquilibration.reset();
  s.mbxBlockSurrogate = false;
  s.mbxBlockGuestEwald.reset();
  s.mbxBlockGuestEwaldActive = false;
  s.mbxUseGPUPME = false;
  s.mbxSettingOverrides = {};
  s.writeEnergyLog = false;
  s.mbxMCAcceleration.keepCacheOnCheckpointWrite = false;
  s.mbxMCAcceleration.bufferedEnergyLog = false;
  s.retainedCacheCheckpointWrites = 0;
  s.acceptedLogSnapshotFlushes = 0;
  s.computeZeroLoadingHeatOfAdsorption = false;
  s.mbxSettings.clear();
  s.mbxFrameworkPermanentEnergy = 0.0;
  s.mbxDelayedAcceptance = true;
  s.mbxMutualInduction = true;
  if (versionNumber >= 3)
  {
    archive >> s.mbxSettings;
    archive >> s.mbxFrameworkPermanentEnergy;
    archive >> s.mbxSettingsFilePath;
    archive >> s.mbxCacheFrameworkField;
    archive >> s.mbxReuseStateEnergy;
    archive >> s.mbxCBMCBlockLength;
    archive >> s.writeEnergyLog;
    archive >> s.computeZeroLoadingHeatOfAdsorption;
    archive >> s.mbxReuseFrameworkSiteFields;
    archive >> s.mbxMutualInduction;
    archive >> s.mbxBlockDuringEquilibration;
    archive >> s.mbxDelayedAcceptance;
    // (after the options it tests are read)
    s.mbx.forgetEnergies();
  }
  s.mbxLegacyExecutionModes = versionNumber < 4;
  s.mbxMCAcceleration.gpuInductionMolecularPCG = false;
  if (!s.mbxLegacyExecutionModes)
  {
    archive >> s.mbxMCAcceleration.gpuInductionMolecularPCG;
    archive >> s.mbxUseGPUPME;
  }
  // Versions before 5 did not record which short-range caches the run selected.
  s.mbxMCAcceleration.waterTrimerCache = false;
  s.mbxMCAcceleration.localCO2Clusters = false;
  if (versionNumber >= 5)
  {
    archive >> s.mbxMCAcceleration.waterTrimerCache;
    archive >> s.mbxMCAcceleration.localCO2Clusters;
  }
  s.mbxMCAcceleration.acceptedDimerCache = false;
  s.mbxMCAcceleration.gpuAcceptedDimerCache = false;
  s.mbxMCAcceleration.localRealDispersion = false;
  s.mbxMCAcceleration.gpuLocalRealDispersion = false;
  s.mbxMCAcceleration.profileRealDispersion = false;
  s.mbxMCAcceleration.verifyLocalRealDispersion = false;
  if (versionNumber >= 6)
  {
    archive >> s.mbxMCAcceleration.acceptedDimerCache;
    archive >> s.mbxMCAcceleration.gpuAcceptedDimerCache;
    archive >> s.mbxMCAcceleration.localRealDispersion;
    archive >> s.mbxMCAcceleration.gpuLocalRealDispersion;
    archive >> s.mbxMCAcceleration.profileRealDispersion;
    archive >> s.mbxMCAcceleration.verifyLocalRealDispersion;
  }
  s.mbxMCAcceleration.gpuReciprocalDispersion = false;
  s.mbxMCAcceleration.gpuCO2Trimers = false;
  if (versionNumber >= 7)
  {
    archive >> s.mbxMCAcceleration.gpuReciprocalDispersion;
    archive >> s.mbxMCAcceleration.gpuCO2Trimers;
  }
  s.mbxMCAcceleration.dimerModelCutoff = false;
  s.mbxMCAcceleration.dimerLinearSearch = false;
  s.mbxMCAcceleration.gpuDimerList = false;
  s.mbxMCAcceleration.gpuIncrementalDimerSum = false;
  s.mbxMCAcceleration.profileCBMC = false;
  s.mbxMCAcceleration.dimerSkipHostPairRecords = false;
  s.mbxMCAcceleration.gpuCompactDimerList = false;
  if (versionNumber >= 8)
  {
    archive >> s.mbxMCAcceleration.dimerModelCutoff;
    archive >> s.mbxMCAcceleration.dimerLinearSearch;
    archive >> s.mbxMCAcceleration.gpuDimerList;
    archive >> s.mbxMCAcceleration.gpuIncrementalDimerSum;
    archive >> s.mbxMCAcceleration.profileCBMC;
  }
  if (versionNumber >= 9)
  {
    archive >> s.mbxMCAcceleration.dimerSkipHostPairRecords;
    archive >> s.mbxMCAcceleration.gpuCompactDimerList;
  }
  s.mbxMCAcceleration.gpuInductionStreamOverlap = false;
  s.mbxMCAcceleration.gpuInductionGeometryGuess = false;
  if (versionNumber >= 10)
  {
    archive >> s.mbxMCAcceleration.gpuInductionStreamOverlap;
    archive >> s.mbxMCAcceleration.gpuInductionGeometryGuess;
  }
  s.mbxMCAcceleration.gpuInductionGraph = false;
  s.mbxMCAcceleration.gpuInductionPollInterval = 0;
  s.mbxMCAcceleration.gpuWaterTrimers = false;
  s.forceField.mbxGPUCBMCBufferedTransfers = false;
  if (versionNumber >= 11)
  {
    archive >> s.mbxMCAcceleration.gpuInductionGraph;
    archive >> s.mbxMCAcceleration.gpuInductionPollInterval;
    archive >> s.mbxMCAcceleration.gpuWaterTrimers;
    archive >> s.forceField.mbxGPUCBMCBufferedTransfers;
  }
  s.mbxMCAcceleration.gpuInductionGraphReuse = false;
  s.mbxMCAcceleration.waterTrimerIncidentList = false;
  s.mbxMCAcceleration.gpuWaterTrimerParallelPIP = false;
  s.mbxMCAcceleration.gpuFusedDimerRows = false;
  s.mbxMCAcceleration.localMonomerEnergy = false;
  s.mbxMCAcceleration.gpuFrameworkPairDifference = false;
  s.mbxMCAcceleration.gpuCBMCReusePacking = false;
  if (versionNumber >= 12)
  {
    archive >> s.mbxMCAcceleration.gpuInductionGraphReuse;
    archive >> s.mbxMCAcceleration.waterTrimerIncidentList;
    archive >> s.mbxMCAcceleration.gpuWaterTrimerParallelPIP;
    archive >> s.mbxMCAcceleration.gpuFusedDimerRows;
    archive >> s.mbxMCAcceleration.localMonomerEnergy;
    archive >> s.mbxMCAcceleration.gpuFrameworkPairDifference;
    archive >> s.mbxMCAcceleration.gpuCBMCReusePacking;
  }
  s.mbxMCAcceleration.mbxGPUCBMCTrialGeometry = false;
  if (versionNumber >= 13) archive >> s.mbxMCAcceleration.mbxGPUCBMCTrialGeometry;
  s.mbxMCAcceleration.gpuPackedTermResults = false;
  if (versionNumber >= 14)
  {
    bool reservedLegacyExperimentalFlag{};
    archive >> reservedLegacyExperimentalFlag;
  }
  if (versionNumber >= 15) archive >> s.mbxMCAcceleration.gpuPackedTermResults;
  s.mbxVolumeDelayedAcceptance.reset();
  if (versionNumber >= 16) archive >> s.mbxVolumeDelayedAcceptance;
  s.mbxMCAcceleration.gpuCO2ESP = false;
  if (versionNumber >= 17) archive >> s.mbxMCAcceleration.gpuCO2ESP;
  s.mbxMCAcceleration.gpuPrelayoutInfluence = false;
  s.mbxMCAcceleration.gpuWaterDampingTable = false;
  s.mbxMCAcceleration.gpuCO2PairTensorReuse = false;
  s.mbxMCAcceleration.gpuCO2PermanentPairReuse = false;
  if (versionNumber >= 19)
  {
    archive >> s.mbxMCAcceleration.gpuPrelayoutInfluence;
    archive >> s.mbxMCAcceleration.gpuWaterDampingTable;
    archive >> s.mbxMCAcceleration.gpuCO2PairTensorReuse;
    archive >> s.mbxMCAcceleration.gpuCO2PermanentPairReuse;
  }
  s.mbxFlexibleWater = false;
  // Two experimental v20 writers used one byte for different flags. The enclosing driver identifies its meaning.
  s.mbxMinimizationCluster = false;
  s.mbxMinimizationBoundarySpecified = false;
  s.mbxMinimizationGPUWaterTrimerCalls.reset();
  if (versionNumber == 20 && forMinimization)
    archive >> s.mbxMinimizationCluster;
  else if (versionNumber >= 20)
    archive >> s.mbxFlexibleWater;
  s.mbxGPUFlexibleWaterElectrostatics = false;
  if (versionNumber >= 21) archive >> s.mbxGPUFlexibleWaterElectrostatics;
  s.mbxGPUFlexibleWaterPressureVirial = false;
  if (versionNumber >= 22) archive >> s.mbxGPUFlexibleWaterPressureVirial;
  s.mbxMCAcceleration.hasArchivedWaterDimerOptions = versionNumber >= 23;
  if (s.mbxMCAcceleration.hasArchivedWaterDimerOptions)
  {
    archive >> s.mbxMCAcceleration.localWaterClusters;
    archive >> s.mbxMCAcceleration.gpuWaterTwoBody;
    archive >> s.mbxMCAcceleration.gpuWaterTwoBodyRebuilds;
  }
  else
  {
    s.mbxMCAcceleration.localWaterClusters = false;
    s.mbxMCAcceleration.gpuWaterTwoBody = false;
    s.mbxMCAcceleration.gpuWaterTwoBodyRebuilds = false;
  }
  if (versionNumber == 22 && s.mbxGPUFlexibleWaterPressureVirial)
  {
    // The first scalar-mode format kept the scalar block sums and wrote NaNs in the tensor slots.
    for (auto& [sample, weight] : s.averagePressure.bookKeeping)
      if (weight > 0.0) sample.hasExcessTensor = false;
    s.currentExcessPressureTensor = PressureData::unavailableTensor();
  }
  if (versionNumber >= 24) archive >> s.mbxMinimizationCluster;
  s.mbxMCAcceleration.gpuWaterESP = false;
  if (versionNumber >= 26) archive >> s.mbxMCAcceleration.gpuWaterESP;
  auto& mc = s.mbxMCAcceleration;
  mc.mixedMolecularPCG = mc.gpuMixedDipoleField = mc.generatedPIPs = mc.generatedPIPGradients = false;
  mc.genericLocalClusters = mc.genericElectrostatics = false;
  if (versionNumber >= 27)
  {
    archive >> mc.mixedMolecularPCG >> mc.gpuMixedDipoleField >> mc.generatedPIPs
            >> mc.generatedPIPGradients >> mc.genericLocalClusters >> mc.genericElectrostatics;
  }
  mc.gpuFP32DefectCorrection = mc.gpuHylleraasEnergy = false;
  mc.espValidationEvery = 0;
  mc.espWarningThreshold = 1.0e-4;
  if (versionNumber >= 28)
  {
    archive >> mc.gpuFP32DefectCorrection >> mc.gpuHylleraasEnergy >> mc.espValidationEvery >> mc.espWarningThreshold;
    if ((mc.gpuFP32DefectCorrection || mc.gpuHylleraasEnergy) &&
        !(s.usesMBX() && s.mbxUseGPUPME && mc.gpuInductionMolecularPCG && s.mbxMutualInduction))
      throw std::invalid_argument("Archived induction options require molecular PCG with full CUDA induction.");
    if ((mc.espValidationEvery && !(s.usesMBX() && (mc.gpuCO2ESP || mc.gpuWaterESP))) ||
        !std::isfinite(mc.espWarningThreshold) || !(mc.espWarningThreshold > 0.0))
      throw std::invalid_argument("Invalid archived ESP validation settings.");
  }
  mc.tuneSnapshot.clear();
  if (versionNumber >= 29) archive >> mc.tuneSnapshot;
  mc.gpuBulkCO2Electrostatics = false;
  if (versionNumber >= 30) archive >> mc.gpuBulkCO2Electrostatics;
  s.mbxBlockClassicalReference.reset();
  s.mbxBlockClassicalActive = false;
  mc.overlapPolicySpecified = false;
  mc.gpuInductionConditionalGraph = false;
  mc.gpuWaterPermanentFieldOverlap = false;
  mc.gpuInductionNeighborPreconditioner = false;
  mc.gpuWaterCuFFTDx = false;
  mc.gpuWaterMixedGuess = false;
  mc.gpuWaterESPGuess = false;
  mc.gpuRealSpaceCellList = false;
  mc.gpuOverlapNonElectrostatics = false;
  if (versionNumber >= 31)
  {
    archive >> s.mbxBlockClassicalReference >> mc.gpuRealSpaceCellList >> mc.overlapPolicySpecified
            >> mc.gpuOverlapNonElectrostatics >> mc.gpuInductionConditionalGraph >> mc.gpuWaterPermanentFieldOverlap
            >> mc.gpuInductionNeighborPreconditioner >> mc.gpuWaterCuFFTDx >> mc.gpuWaterMixedGuess >> mc.gpuWaterESPGuess;
  }
  s.mbxGPURigidWaterPressureVirial = false;
  mc.gpuResidentWaterState = mc.gpuWaterEvaluationGraph = mc.gpuWaterTrialRollback = false;
  mc.gpuInductionWarmStart = mc.gpuInductionDeviceConvergence = mc.gpuWaterDimerWarps = mc.gpuWaterConcurrentPIP = false;
  if (versionNumber >= 32)
    archive >> s.mbxGPURigidWaterPressureVirial >> mc.gpuResidentWaterState >> mc.gpuWaterEvaluationGraph
            >> mc.gpuWaterTrialRollback >> mc.gpuInductionWarmStart >> mc.gpuInductionDeviceConvergence
            >> mc.gpuWaterDimerWarps >> mc.gpuWaterConcurrentPIP;
  mc.gpuRigidWaterDispersionRebuilds = false;
  mc.autoTunePressure = false;
  if (versionNumber >= 33) archive >> mc.gpuRigidWaterDispersionRebuilds >> mc.autoTunePressure;
  mc.gpuInductionBatchedChecks = false;
  if (versionNumber >= 34) archive >> mc.gpuInductionBatchedChecks;
  if (s.mbxMinimizationCluster && (!forMinimization || !s.usesMBX()))
    throw std::invalid_argument("An isolated MBX cluster checkpoint requires the minimization driver");
  if (versionNumber >= 3)
  {
    if (forMinimization)
      s.validateMBXMinimization();
    else
      s.validateMBX();
  }
  s.forceField.mbxGPUCBMCTrialGeometry = s.mbxMCAcceleration.mbxGPUCBMCTrialGeometry;
  s.forceField.gpuFrameworkPairDifference = s.mbxMCAcceleration.gpuFrameworkPairDifference;
  s.forceField.gpuCBMCReusePacking = s.mbxMCAcceleration.gpuCBMCReusePacking;
  s.forceField.mbxProfileCBMC = s.mbxMCAcceleration.profileCBMC;
  // the kept MBX systems and energies belong to the state that was replaced
  s.mbx.clear();
  s.mbxPressureProbes = {};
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
  const auto option = mbxMCAcceleration.requested.find("MBXWriteProductionFrames");
  if (option == mbxMCAcceleration.requested.end() || !option->second) return;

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
  if (mbxMCAcceleration.bufferedEnergyLog && energyTermsLogSink.stream)
  {
    flushEnergyTermsLog();
    ++acceptedLogSnapshotFlushes;
  }
  std::ofstream file(fileNameString);
  file << json.dump(2);
}

std::string System::repr() const { return std::string("system test"); }
