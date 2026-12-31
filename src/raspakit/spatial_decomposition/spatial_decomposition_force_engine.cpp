module;

module spatial_decomposition_force_engine;

import std;

import int3;
import double3;
import double3x3;
import units;
import atom;
import atom_dynamics;
import molecule;
import component;
import vdwparameters;
import forcefield;
import framework;
import framework_pairs;
import simulationbox;
import running_energy;
import energy_status;
import energy_status_inter;
import energy_status_intra;
import energy_dudlambda;
import interactions_framework_molecule;
import interactions_internal;
import interactions_intermolecular;
import interactions_pair_kernel;
import potential_pair_derivatives;
import potential_pair_vdw;
import potential_pair_coulomb;
import potential_intra_pair;
import intra_molecular_exclusions;
import intra_molecular_potentials;
import bond_potential;
import bond_dipole_definition;
import van_der_waals_potential;
import coulomb_potential;
import urey_bradley_potential;
import bend_potential;
import inversion_bend_potential;
import out_of_plane_bend_potential;
import torsion_potential;
import bond_bond_potential;
import bond_bend_potential;
import bond_torsion_potential;
import bend_bend_potential;
import bend_torsion_potential;
import cmap_potential;
import interactions_ewald;
import interactions_bond_dipole;
import interactions_direct_polarization;
import interactions_polarization_energy;
import mc_cell_list;
import spatial_decomposition_device_mesh;
import polymer_links;
import interactions_polymer_link;
import integrators_update;
import integrators_compute;
import thermostat;
import thermobarostat;
import minimization_cell_layout;
import elastic_constants;
import system;
import spatial_decomposition_settings;
import spatial_decomposition_cell_list;
import spatial_decomposition_pppm;
import spatial_decomposition_pair_kernel;
import spatial_decomposition_cluster_kernel;
import spatial_decomposition_device_context;
import spatial_decomposition_device_step;
import spatial_decomposition_device_resident;
import spatial_decomposition_device_polymer;
import spatial_decomposition_device_polymer_topology;
import spatial_decomposition_worker_team;

namespace
{
// The bonded and mesh paths need the same molecular virial origin.
// Massless probes use their geometric center, as in System::computeMolecularPressure.
double3 virialCenter(const ForceField& ff, std::span<const Atom> atoms)
{
  double mass = 0.0;
  double3 weighted{}, centroid{};
  for (const Atom& atom : atoms)
  {
    const double w = ff.pseudoAtoms[atom.type].mass;
    weighted += w * atom.position;
    centroid += atom.position;
    mass += w;
  }
  return mass > 0.0 ? weighted / mass : centroid / static_cast<double>(atoms.size());
}

/// Whether 'value' is NaN or infinite. The build uses -ffast-math, under which the compiler folds std::isfinite,
/// 'value != value' and even an integer test of the bit pattern to a constant; the volatile copy keeps the test.
bool nonFinite(double value)
{
  volatile std::uint64_t bits = std::bit_cast<std::uint64_t>(value);
  const std::uint64_t copy = bits;
  return ((copy >> 52) & 0x7FFu) == 0x7FFu;
}

// The framework generator emits both lists in increasing (i,j) order. Verify
// the complement of the exclusions without allocating a dense pair table.
bool regularFrameworkPairs(const Potentials::IntraMolecularPotentials& terms, const IntraMolecularExclusions& exclusions)
{
  const auto count = exclusions.numberOfNonExcludedPairs();
  if (terms.vanDerWaals.size() != count || terms.coulombs.size() != count) return false;
  std::size_t k = 0;
  bool match = true;
  exclusions.forEachNonExcludedPair(
      [&](std::size_t i, std::size_t j, double, double, bool)
      {
        const std::array pair{i, j};
        const auto& vdw = terms.vanDerWaals[k];
        const auto& charge = terms.coulombs[k++];
        if (vdw.identifiers != pair || charge.identifiers != pair || vdw.pair14 ||
            vdw.scaling != 1.0 || charge.scaling != 1.0)
          match = false;
      });
  return match;
}

// The cutoff of the lists of the mobile sites. The van der Waals cutoff of a rigid framework is left out on
// purpose: its sites are in no list of this cell list, and a larger cutoff here would only lengthen the lists of the
// guests. The guest-host list of the device has its own radius, which DeviceDipoles::build holds to half the cell.
double pairCutoff(const ForceField& ff, bool mobile)
{
  double cutoff = ff.cutOffMoleculeVDW;
  if (mobile) cutoff = std::max(cutoff, ff.cutOffFrameworkVDW);
  if (ff.useCharge) cutoff = std::max(cutoff, ff.cutOffCoulomb);
  return cutoff;
}

/// The energies of the device polymer overlay into the slots the host overlay fills.
void addPolymerResults(RunningEnergy& energy, const DevicePolymerResults& results)
{
  energy.crossLink += results.crossLink;
  energy.bond += results.bond;
  energy.bend += results.bend;
  energy.torsion += results.torsion;
  energy.moleculeMoleculeVDW += results.moleculeMoleculeVDW;
  energy.moleculeMoleculeCharge += results.moleculeMoleculeCharge;
  energy.ewald_exclusion += results.ewaldExclusion;
  energy.intraVDW += results.intraVDW;
}
}  // namespace

SpatialDecompositionForceEngine::SpatialDecompositionForceEngine(const SpatialDecompositionSettings& s) : settings(s)
{
  settings.numberOfThreads = std::max<std::size_t>(1, settings.numberOfThreads);
}

SpatialDecompositionForceEngine::~SpatialDecompositionForceEngine()
{
  // resident (declared after devicePairs) dies first, and the context of devicePairs may still be reading into
  // its host buffers (packHost, kineticHost) when an exception aborted a step: complete that work first
  devicePairs.drain();
}
SpatialDecompositionForceEngine::SpatialDecompositionForceEngine(SpatialDecompositionForceEngine&&) noexcept = default;
SpatialDecompositionForceEngine& SpatialDecompositionForceEngine::operator=(
    SpatialDecompositionForceEngine&&) noexcept = default;

bool SpatialDecompositionForceEngine::supports(const System& system, std::string& reason)
{
  if (system.hasBondDipoles() && !system.forceField.usesEwaldFourier())
  {
    reason = "bond dipoles without Ewald electrostatics";
    return false;
  }
  if ((system.framework || system.numberOfFrameworkAtoms > 0) &&
      (!system.usesMeshFramework() ||
       (!system.framework->hasMobileAtoms() && system.spanOfMoleculeAtoms().empty())))
  {
    reason = "a framework (requires BondDipoles or Ewald polarization and mobile sites or guests)";
    return false;
  }
  const bool affineFixedSites = system.hasMobileMeshFramework();
  if (const auto why = system.thermobarostatUnsupportedReason(affineFixedSites); system.framework && why)
  {
    reason = *why;
    return false;
  }
  if (system.hasExternalField)
  {
    reason = "an external field";
    return false;
  }
  if (system.forceField.computePolarization && !system.forceField.usesEwaldFourier())
  {
    reason = "polarization without full Ewald";
    return false;
  }
  if (!system.crossLinks.empty())
  {
    reason = "cross-link bonds";
    return false;
  }
  if (molecularDynamicsHasParticleExchange(system.molecularDynamicsEnsemble))
  {
    reason = std::format("the '{}' ensemble (particle exchange during the MD stages)",
                         molecularDynamicsEnsembleName(system.molecularDynamicsEnsemble));
    return false;
  }
  for (const Component& component : system.components)
  {
    if (component.hasFractionalMolecule)
    {
      reason = std::format("fractional (CFCMC) molecules (component '{}')", component.name);
      return false;
    }
  }
  // the reaction CFCMC fractional molecules are not flagged on their components (they belong to the reactions): a
  // lambda move changes their scalings without changing the atom count, which the engine does not follow
  if (system.usesReactionConventionalCFCMC() ||
      std::ranges::any_of(system.numberOfFractionalMoleculesPerComponent, [](std::size_t n) { return n > 0; }))
  {
    reason = "fractional (reaction CFCMC) molecules";
    return false;
  }
  if (system.forceField.omitInterInteractions)
  {
    reason = "'OmitInterInteractions'";
    return false;
  }
  if (system.forceField.settings.useDualCutOff)
  {
    reason = "'UseDualCutOff'";
    return false;
  }
  return true;
}

static void validateMeshSystem(const System& system, const SpatialDecompositionSettings& settings)
{
  std::string reason;
  if (!SpatialDecompositionForceEngine::supports(system, reason))
  {
    throw std::runtime_error(std::format("[Spatial decomposition]: the force engine does not support {}\n", reason));
  }
  if (system.forceField.mutualPolarization())
  {
    system.forceField.validatePolarization();
    if (settings.pairDevice == PairDevice::CPU || !settings.resident || !settings.deviceMesh || !settings.deviceBonded)
      throw std::runtime_error("Spatial mutual polarization requires resident GPU mesh and bonded kernels");
  }
  // Even a fixed, charge-only host needs second spline derivatives for the force on an induced guest moment.
  if (settings.interpolationOrder < 4 &&
      (system.hasBondDipoles() || system.usesLivePolarization() || system.usesMeshFramework()))
    throw std::runtime_error("BondDipoles and polarization on the mesh require PPPMInterpolationOrder >= 4");
}

void SpatialDecompositionForceEngine::validateLayout(const System& system) const
{
  validateMeshSystem(system, settings);
  const ForceField& forceField = system.forceField;
  const double cutoff = pairCutoff(forceField, system.framework && system.framework->hasMobileAtoms());
  CellList cells;
  cells.setup(system.simulationBox, cutoff, settings.verletSkin, settings.numberOfThreads, settings.domainGrid);

  if (settings.pairDevice != PairDevice::CPU && !DeviceStep::available(settings.pairDevice))
  {
    throw std::runtime_error(std::format(
        "[Spatial decomposition]: 'PairDevice' is '{}' but no {} device is available on this machine ({})\n",
        pairDeviceName(settings.pairDevice), pairDeviceName(settings.pairDevice),
        DeviceStep::unavailableReason(settings.pairDevice)));
  }
}

namespace
{
// The term lists of a component the host bonded units slice (the kinds of BondedUnit::termKind); the scaled
// (1-4) pairs are the last kind.
constexpr std::size_t numberOfHostTermKinds = 14;
constexpr std::uint8_t cmapKind = 12;
constexpr std::uint8_t scaledPairKind = 13;

std::size_t hostTermCount(const Potentials::IntraMolecularPotentials& potentials, std::size_t kind)
{
  switch (kind)
  {
    case 0:
      return potentials.bonds.size();
    case 1:
      return potentials.ureyBradleys.size();
    case 2:
      return potentials.bends.size();
    case 3:
      return potentials.inversionBends.size();
    case 4:
      return potentials.outOfPlaneBends.size();
    case 5:
      return potentials.torsions.size();
    case 6:
      return potentials.improperTorsions.size();
    case 7:
      return potentials.bondBonds.size();
    case 8:
      return potentials.bondBends.size();
    case 9:
      return potentials.bondTorsions.size();
    case 10:
      return potentials.bendBends.size();
    case 11:
      return potentials.bendTorsions.size();
    case cmapKind:
      return potentials.cmaps.size();
    case scaledPairKind:
      return potentials.exclusions.scaledPairs.size();
    default:
      return 0;
  }
}

// the atoms (indices in the molecule) of term `index` of `kind`; returns their number
std::size_t hostTermAtoms(const Potentials::IntraMolecularPotentials& potentials, std::size_t kind, std::size_t index,
                          std::size_t atoms[5])
{
  auto copy = [&](const auto& identifiers)
  {
    for (std::size_t k = 0; k < identifiers.size(); ++k) atoms[k] = identifiers[k];
    return identifiers.size();
  };
  switch (kind)
  {
    case 0:
      return copy(potentials.bonds[index].identifiers);
    case 1:
      return copy(potentials.ureyBradleys[index].identifiers);
    case 2:
      return copy(potentials.bends[index].identifiers);
    case 3:
      return copy(potentials.inversionBends[index].identifiers);
    case 4:
      return copy(potentials.outOfPlaneBends[index].identifiers);
    case 5:
      return copy(potentials.torsions[index].identifiers);
    case 6:
      return copy(potentials.improperTorsions[index].identifiers);
    case 7:
      return copy(potentials.bondBonds[index].identifiers);
    case 8:
      // a bond-bend term acts on three atoms (and has three gradients); its fourth identifier is unused
      return copy(std::span(potentials.bondBends[index].identifiers).first<3>());
    case 9:
      return copy(potentials.bondTorsions[index].identifiers);
    case 10:
      return copy(potentials.bendBends[index].identifiers);
    case 11:
      return copy(potentials.bendTorsions[index].identifiers);
    case cmapKind:
      return copy(potentials.cmaps[index].identifiers);
    case scaledPairKind:
      atoms[0] = potentials.exclusions.scaledPairs[index].atomA;
      atoms[1] = potentials.exclusions.scaledPairs[index].atomB;
      return 2;
    default:
      return 0;
  }
}

// a molecule whose work (atoms plus terms) exceeds this is sliced into units of about `bondedUnitSize` items
constexpr std::size_t bondedUnitSize = 256;
constexpr std::size_t bondedSplitThreshold = 4 * bondedUnitSize;
}  // namespace

void SpatialDecompositionForceEngine::buildSplitLayout(const System& system, std::size_t componentId)
{
  SplitTermLayout& layout = splitLayouts[componentId];
  const Component& component = system.components[componentId];
  const Potentials::IntraMolecularPotentials& potentials = component.intraMolecularPotentials;
  std::vector<std::vector<std::uint32_t>> referencesPerAtom(component.atoms.size());
  layout.kindOffset.assign(numberOfHostTermKinds + 1, 0);
  std::uint32_t slots = 0;
  for (std::size_t kind = 0; kind < numberOfHostTermKinds; ++kind)
  {
    layout.kindOffset[kind] = slots;
    const std::size_t count = hostTermCount(potentials, kind);
    for (std::size_t i = 0; i < count; ++i)
    {
      std::size_t atoms[5];
      const std::size_t arity = hostTermAtoms(potentials, kind, i, atoms);
      for (std::size_t role = 0; role < arity; ++role)
      {
        referencesPerAtom[atoms[role]].push_back(slots + static_cast<std::uint32_t>(role));
      }
      slots += static_cast<std::uint32_t>(arity);
    }
  }
  layout.kindOffset[numberOfHostTermKinds] = slots;
  layout.gradients = slots;
  layout.atomGradientStart.assign(1, 0);
  layout.atomGradients.clear();
  for (const std::vector<std::uint32_t>& references : referencesPerAtom)
  {
    layout.atomGradients.insert(layout.atomGradients.end(), references.begin(), references.end());
    layout.atomGradientStart.push_back(static_cast<std::uint32_t>(layout.atomGradients.size()));
  }
  layout.built = true;
}

void SpatialDecompositionForceEngine::prepareBondedWork(const System& system)
{
  const std::size_t threads = settings.numberOfThreads;
  const std::size_t numberOfMolecules = system.moleculeData.size();
  const std::size_t numberOfAtoms = system.spanOfMoleculeAtoms().size();
  bondedUnits.clear();
  splitMolecules.clear();
  splitLayouts.assign(system.components.size(), SplitTermLayout{});
  atomSplit.assign(numberOfAtoms, notSplit);

  // No host work queues or split gradient tables for a fully device-resident framework.
  if (mobileLayout)
  {
    unitEnergies.clear();
    unitStrain.clear();
    unitCorrection.clear();
    atomCenterOfMass.resize(numberOfAtoms);
    partitionedMolecules = numberOfMolecules;
    partitionedPerComponent = system.numberOfMoleculesPerComponent;
    return;
  }

  // the work of every molecule; the large ones are split
  std::vector<std::size_t> work(numberOfMolecules, 0);
  std::size_t wholeMolecules = 0;
  for (std::size_t m = 0; m < numberOfMolecules; ++m)
  {
    const Molecule& molecule = system.moleculeData[m];
    const Potentials::IntraMolecularPotentials& potentials =
        system.components[molecule.componentId].intraMolecularPotentials;
    std::size_t terms = 0;
    for (std::size_t kind = 0; kind < numberOfHostTermKinds; ++kind) terms += hostTermCount(potentials, kind);
    work[m] = molecule.numberOfAtoms + terms;
    if (work[m] <= bondedSplitThreshold) ++wholeMolecules;
  }

  // runs of whole molecules: about eight runs per thread (fine enough to balance the threads that are free next
  // to the FFTs of thread 0, coarse enough to keep the atomic counter out of the way)
  const std::size_t run = std::max<std::size_t>(1, wholeMolecules / (8 * threads));
  std::size_t m = 0;
  while (m < numberOfMolecules)
  {
    if (work[m] > bondedSplitThreshold)
    {
      ++m;
      continue;
    }
    std::size_t end = m;
    std::size_t count = 0;
    while (end < numberOfMolecules && count < run)
    {
      if (work[end] <= bondedSplitThreshold) ++count;
      ++end;
    }
    // the run may enclose split molecules: they are skipped by the unit
    bondedUnits.push_back({BondedUnit::Kind::Molecules, 0, 0, static_cast<std::uint32_t>(m),
                           static_cast<std::uint32_t>(end)});
    m = end;
  }

  // the split molecules: atom units, then term units per kind
  std::uint32_t slotBase = 0;
  for (std::size_t s = 0; s < numberOfMolecules; ++s)
  {
    if (work[s] <= bondedSplitThreshold) continue;
    const Molecule& molecule = system.moleculeData[s];
    const std::size_t componentId = molecule.componentId;
    if (!splitLayouts[componentId].built) buildSplitLayout(system, componentId);
    const Potentials::IntraMolecularPotentials& potentials = system.components[componentId].intraMolecularPotentials;
    SplitMolecule split{};
    split.molecule = static_cast<std::uint32_t>(s);
    split.slotBase = slotBase;
    split.firstUnit = static_cast<std::uint32_t>(bondedUnits.size());
    for (std::size_t a = 0; a < molecule.numberOfAtoms; a += bondedUnitSize)
    {
      bondedUnits.push_back({BondedUnit::Kind::Atoms, 0, split.molecule, static_cast<std::uint32_t>(a),
                             static_cast<std::uint32_t>(std::min(a + bondedUnitSize, molecule.numberOfAtoms))});
    }
    split.endUnit = static_cast<std::uint32_t>(bondedUnits.size());
    for (std::size_t kind = 0; kind < numberOfHostTermKinds; ++kind)
    {
      const std::size_t count = hostTermCount(potentials, kind);
      for (std::size_t i = 0; i < count; i += bondedUnitSize)
      {
        bondedUnits.push_back({BondedUnit::Kind::Terms, static_cast<std::uint8_t>(kind), split.molecule,
                               static_cast<std::uint32_t>(i),
                               static_cast<std::uint32_t>(std::min(i + bondedUnitSize, count))});
      }
    }
    for (std::size_t a = 0; a < molecule.numberOfAtoms; ++a)
    {
      atomSplit[molecule.atomIndex + a] = static_cast<std::uint32_t>(splitMolecules.size());
    }
    splitMolecules.push_back(split);
    slotBase += splitLayouts[componentId].gradients;
  }
  termGradient.assign(slotBase, double3{});

  const std::size_t units = bondedUnits.size();
  unitEnergies.assign(units, RunningEnergy{});
  unitStrain.assign(units, double3x3{});
  unitCorrection.assign(units, double3x3{});
  unitExclusionOuter.assign(units, double3x3{});
  unitMassPosition.assign(units, double3{});
  unitExclusionGradient.assign(units, double3{});
  unitMass.assign(units, 0.0);
  splitCenterOfMass.assign(threads * splitMolecules.size(), double3{});
  atomCenterOfMass.resize(numberOfAtoms);
  partitionedMolecules = numberOfMolecules;
  partitionedPerComponent = system.numberOfMoleculesPerComponent;
}

bool SpatialDecompositionForceEngine::bondedWorkOutdated(const System& system) const
{
  return system.moleculeData.size() != partitionedMolecules ||
         atomCenterOfMass.size() != system.spanOfMoleculeAtoms().size() ||
         partitionedPerComponent != system.numberOfMoleculesPerComponent;
}

void SpatialDecompositionForceEngine::runOnTeam(const std::function<void(std::size_t, std::size_t)>& body)
{
  if (!team || team->size() == 1)
  {
    body(0, 1);
    return;
  }
  const std::size_t members = team->size();
  team->run([&](std::size_t member) { body(member, members); });
}

void SpatialDecompositionForceEngine::refreshStaticSums(const System& system)
{
  // position-independent sums over the atoms (the MD drivers keep the molecules fixed): recomputed only when
  // the number of atoms changes
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  staticNetCharge = 0.0;
  staticScaledCountPerType.assign(system.forceField.pseudoAtoms.size(), 0.0);
  frameworkCounts.assign(system.forceField.pseudoAtoms.size(), 0.0);
  for (const Atom& atom : system.spanOfFrameworkAtoms()) frameworkCounts[atom.type] += atom.scalingVDW;
  const auto guests = mobileLayout ? system.moleculeData.back().atomIndex : atoms.size();
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    const auto& atom = atoms[i];
    staticNetCharge += atom.scalingCoulomb * atom.charge;
    auto& counts = i >= guests ? frameworkCounts : staticScaledCountPerType;
    counts[atom.type] += atom.scalingVDW;
  }
  staticSumsAtoms = atoms.size();
}

// Keep the public framework-first layout intact. The pair list, mesh and integrator share
// one device index space. Only upload/download boundaries need the permutation.
void SpatialDecompositionForceEngine::prepareMobileLayout(const System& physical)
{
  const auto& fw = *physical.framework;
  const auto& ff = physical.forceField;
  if (!settings.resident || !physical.polymerLinks.empty())
    throw std::runtime_error(
        "[Spatial decomposition]: mobile frameworks require resident dynamics without polymer links");
  physical.requireSupportedFrameworkDynamicsConstraints();
  if (!fw.bondedPartnersAreNearestImages(physical.simulationBox, physical.spanOfFrameworkAtoms()))
    throw std::runtime_error(
        "[Spatial decomposition]: mobile frameworks require "
        "minimum-image framework interactions");
  if (physical.components.size() > 256)
    throw std::runtime_error(
        "[Spatial decomposition]: mobile frameworks require at most 256 guest components");
  if (ff.useEwaldGuestPolarization && ff.omitInterPolarization)
    throw std::runtime_error("[Spatial decomposition]: guest Ewald polarization requires intermolecular polarization");
  mobileLayout = std::make_unique<System>();
  System& layout = *mobileLayout;
  layout.simulationBox = physical.simulationBox;
  layout.forceField = ff;
  layout.hasExternalField = physical.hasExternalField;
  layout.molecularDynamicsEnsemble = physical.molecularDynamicsEnsemble;
  layout.components = physical.components;
  layout.moleculeData = physical.moleculeData;
  layout.numberOfMoleculesPerComponent = physical.numberOfMoleculesPerComponent;
  layout.numberOfMoleculesPerComponent.push_back(1);
  layout.atomData.resize(physical.atomData.size());
  layout.atomDynamics.resize(physical.atomDynamics.size());
  const auto atoms = physical.spanOfFrameworkAtoms();
  const auto fixed = fw.numberOfFixedAtoms();
  Molecule& block = layout.moleculeData.emplace_back();
  block.atomIndex = physical.spanOfMoleculeAtoms().size();
  block.numberOfAtoms = atoms.size();
  block.componentId = layout.components.size();
  Component& host = layout.components.emplace_back();
  host.name = "Framework";
  host.rigid = false;
  for (std::size_t i = 0; i < atoms.size(); ++i)
  {
    Atom atom = atoms[i];
    if (atom.scalingVDW != 1.0 || atom.scalingCoulomb != 1.0)
      throw std::runtime_error("[Spatial decomposition]: expected fully coupled framework sites");
    atom.moleculeId = static_cast<std::uint32_t>(physical.moleculeData.size());
    // Keep the original host atom tag. Only the molecule record needs
    // the synthetic component index, which can exceed an eight-bit tag.
    atom.groupId = 0;
    const double mass = i < fixed ? 0.0 : ff.pseudoAtoms[atom.type].mass;
    if (i < fixed) fixedCharge += atom.charge;
    block.mass += mass;
    host.atoms.push_back(atom);
    host.definedAtoms.emplace_back(atom, mass);
    layout.atomData[block.atomIndex + i] = atom;
  }
  if (!(block.mass > 0.0)) throw std::runtime_error("[Spatial decomposition]: mobile framework has no mass");
  block.invMass = 1.0 / block.mass;
  host.bondDipoles = fw.mobileBondDipoles;
  for (const auto& site : fw.bondDipoles)
  {
    // (The arm of the bond by the shortest image, as the moment of the site was made with: the rounded image of a
    // skewed cell is another one for a bond longer than half the smallest perpendicular width, which gave the
    // projected dipole another magnitude, or the other sign.)
    const auto arm = physical.simulationBox.shortestImage(atoms[site.b].position - atoms[site.a].position,
                                                          physical.simulationBox.minimumImageRangeSquared());
    host.bondDipoles.push_back({site.a, site.b, double3::dot(site.moment, arm) / arm.length()});
  }
  auto& terms = host.intraMolecularPotentials;
  // The host can have millions of explicit image pairs. Inspect those in
  // place and copy only the bonded terms used by the packed component.
  const auto& source = fw.intraMolecularPotentials;
  terms.implicitParameters = source.implicitParameters;
  terms.chiralCenters = source.chiralCenters;
  terms.bonds = source.bonds;
  terms.ureyBradleys = source.ureyBradleys;
  terms.bends = source.bends;
  terms.inversionBends = source.inversionBends;
  terms.outOfPlaneBends = source.outOfPlaneBends;
  terms.torsions = source.torsions;
  terms.improperTorsions = source.improperTorsions;
  terms.bondBonds = source.bondBonds;
  terms.bondBends = source.bondBends;
  terms.bondTorsions = source.bondTorsions;
  terms.bendBends = source.bendBends;
  terms.bendTorsions = source.bendTorsions;
  terms.cmapMaps = source.cmapMaps;
  terms.cmaps = source.cmaps;
  // The Fourier correction uses the same topology as direct Ewald. A
  // scaled host charge is both a separate real-space term and an exclusion.
  const auto excluded = Interactions::frameworkChargePairs(fw);
  if (fw.usesImplicitPairs() && std::ranges::equal(excluded, source.exclusions.pairs))
    terms.exclusions = source.exclusions;
  else
  {
    std::vector<std::array<std::size_t, 2>> corrections;
    corrections.reserve(excluded.size());
    for (auto [i, j] : excluded) corrections.push_back({i, j});
    terms.exclusions = IntraMolecularExclusions::fromPairs(atoms.size(), std::move(corrections));
    if (fw.usesImplicitPairs())
    {
      terms.exclusions.scaledPairs = source.exclusions.scaledPairs;
      terms.exclusions.pairListOffsets = source.exclusions.pairListOffsets;
      terms.exclusions.pairListPartners = source.exclusions.pairListPartners;
    }
  }
  // Old checkpoints and custom lists can contain separate 1-4 parameters
  // even when both scaling factors are one.
  if (!fw.usesImplicitPairs() && (ff.hasPair14Parameters() || !regularFrameworkPairs(source, terms.exclusions)))
  {
    const auto special = Interactions::explicitFramework14Pairs(fw);
    terms.exclusions.scaledPairs.reserve(source.vanDerWaals.size() + source.coulombs.size());
    for (const auto& pair : source.vanDerWaals)
    {
      const auto [a, b] = pair.identifiers;
      terms.exclusions.scaledPairs.push_back({static_cast<std::uint32_t>(a), static_cast<std::uint32_t>(b),
                                              pair.scaling, 0.0, pair.pair14 || Interactions::isFramework14Pair(special, a, b)});
    }
    for (const auto& pair : source.coulombs)
    {
      const auto [a, b] = pair.identifiers;
      if (pair.scaling != 1.0 && !terms.exclusions.isExcluded(a, b))
        throw std::runtime_error("[Spatial decomposition]: scaled framework pair lacks its Ewald exclusion");
      terms.exclusions.scaledPairs.push_back({static_cast<std::uint32_t>(pair.identifiers[0]),
                                              static_cast<std::uint32_t>(pair.identifiers[1]), 0.0, pair.scaling, false});
    }
    terms.exclusions.allExcluded = true;
  }
  importMobileState(physical);
}

void SpatialDecompositionForceEngine::importMobileState(const System& physical)
{
  auto& layout = *mobileLayout;
  const auto start = layout.moleculeData.back().atomIndex;
  // The packed layout has one extra component for the framework.
  const auto populations = std::span(layout.numberOfMoleculesPerComponent).first(layout.components.size() - 1);
  if (physical.spanOfMoleculeAtoms().size() != start || physical.atomData.size() != layout.atomData.size() ||
      physical.moleculeData.size() + 1 != layout.moleculeData.size() ||
      !std::ranges::equal(physical.numberOfMoleculesPerComponent, populations))
    throw std::runtime_error("[Spatial decomposition]: reinitialize after a mobile framework topology change");
  layout.frameworkGroupData = physical.frameworkGroupData;
  std::ranges::copy(physical.moleculeData, layout.moleculeData.begin());
  std::ranges::copy(physical.spanOfMoleculeAtoms(), layout.atomData.begin());
  std::ranges::copy(physical.spanOfMoleculeDynamics(), layout.atomDynamics.begin());
  const auto atoms = physical.spanOfFrameworkAtoms();
  const auto dynamics = physical.spanOfFrameworkDynamics();
  for (std::size_t i = physical.framework->numberOfFixedAtoms(); i < atoms.size(); ++i)
  {
    layout.atomData[start + i].position = atoms[i].position;
    layout.atomDynamics[start + i] = dynamics[i];
  }
}

void SpatialDecompositionForceEngine::exportMobileState(System& physical, bool full) const
{
  const auto& layout = *mobileLayout;
  const auto start = layout.moleculeData.back().atomIndex;
  if (full)
  {
    std::copy_n(layout.moleculeData.begin(), physical.moleculeData.size(), physical.moleculeData.begin());
    physical.frameworkGroupData = layout.frameworkGroupData;
  }
  for (std::size_t i = physical.framework->numberOfFixedAtoms(); i < physical.atomData.size(); ++i)
  {
    const auto index = i < physical.numberOfFrameworkAtoms ? start + i : i - physical.numberOfFrameworkAtoms;
    physical.atomDynamics[i] = layout.atomDynamics[index];
    if (full) physical.atomData[i].position = layout.atomData[index].position;
  }
}

void SpatialDecompositionForceEngine::initialize(System& physical, const SimulationBox* meshReference)
{
  initializedFlag = false;
  // The resident buffers belong to the pair step's context. Finish pending transfers and
  // release them before reinitializing the pair step, which replaces that context.
  devicePairs.drain();
  residentEnabled = false;
  residentValid = false;
  residentHostCurrent = true;
  residentFallback.clear();
  resident = DeviceResident{};
  residentPendingScale = {};
  residentKinetic = {};
  residentSteps = 0;
  pairExclusionsOutdated = true;
  mobileLayout.reset();
  fixedCharge = fixedReciprocal = 0.0;
  fixedReciprocalStrain = {};
  validateMeshSystem(physical, settings);

  if (physical.framework && physical.framework->hasMobileAtoms()) prepareMobileLayout(physical);
  System& system = mobileLayout ? *mobileLayout : physical;
  const ForceField& forceField = system.forceField;
  const double cutoff = pairCutoff(forceField, mobileLayout != nullptr);

  cellList.setup(system.simulationBox, cutoff, settings.verletSkin, settings.numberOfThreads, settings.domainGrid);
  team = std::make_unique<WorkerTeam>(settings.numberOfThreads);

  dipoles.clear();
  meshDipoles.clear();
  dipoleGradients.clear();
  deviceKernel = settings.pairDevice != PairDevice::CPU;
  useMesh = forceField.usesEwaldFourier();
  deviceMesh = deviceKernel && useMesh && settings.deviceMesh;
  const std::size_t numberOfAtoms = system.spanOfMoleculeAtoms().size();
  fx.assign(numberOfAtoms, 0.0);
  fy.assign(numberOfAtoms, 0.0);
  fz.assign(numberOfAtoms, 0.0);
  refreshStaticSums(system);
  localForce.assign(settings.numberOfThreads, {});
  clusterKernelDouble.resize(settings.numberOfThreads);
  clusterKernelMixed.resize(settings.numberOfThreads);
  deviceBonded = false;
  deviceBondedFallback.clear();
  if (deviceKernel)
  {
    if (!DeviceStep::available(settings.pairDevice))
    {
      throw std::runtime_error(std::format(
          "[Spatial decomposition]: 'PairDevice' is '{}' but no {} device is available on this machine ({})\n",
          pairDeviceName(settings.pairDevice), pairDeviceName(settings.pairDevice),
          DeviceStep::unavailableReason(settings.pairDevice)));
    }
    devicePairs.initialize(settings.pairDevice, mobileLayout ? &physical : nullptr);
  }
  prepareKernel(system);
  if (deviceKernel && settings.deviceBonded)
  {
    if (pair14SwitchingDisagrees)
    {
      deviceBondedFallback = "1-4 van der Waals pairs that are switched differently from the regular pairs";
    }
    else if (DeviceStep::supportsBonded(system, deviceBondedFallback))
    {
      deviceBonded = true;
    }
  }
  // The induced-source solve shares the mesh potential with the molecular field kernel.
  // Keep both on the host if the bonded topology cannot run on the device.
  if (forceField.useEwaldGuestPolarization && !deviceBonded) deviceMesh = false;
  if (physical.framework && !(deviceMesh && deviceBonded))
    throw std::runtime_error("[Spatial decomposition]: frameworks require a device mesh and device bonded terms");
  frameworkCell = system.simulationBox.cell;
  // Only the FFT dimensions depend on the stage-start box. Use the actual cell for the influence function.
  const SimulationBox& meshBox = meshReference ? *meshReference : system.simulationBox;
  if (useMesh && !deviceMesh)
  {
    pppm.initialize(meshBox, forceField.EwaldAlpha, settings.meshSpacing, settings.interpolationOrder,
                    settings.numberOfThreads, Units::CoulombicConversionFactor);
    if (meshReference) pppm.updateBox(system.simulationBox, forceField.EwaldAlpha);
  }

  if (deviceMesh)
  {
    devicePairs.enableMesh(PPPM::chooseMesh(meshBox, settings.meshSpacing, settings.interpolationOrder),
                           settings.interpolationOrder, forceField.EwaldAlpha, Units::CoulombicConversionFactor);
  }
  if (mobileLayout && !physical.thermobarostat && physical.framework->numberOfFixedAtoms())
    std::tie(fixedReciprocal, fixedReciprocalStrain) = PPPM::fixedContribution(
        physical.simulationBox, forceField.EwaldAlpha, devicePairs.particleMesh().meshSize(), settings.interpolationOrder,
        Units::CoulombicConversionFactor, physical.spanOfFrameworkAtoms().first(physical.framework->numberOfFixedAtoms()),
        physical.framework->bondDipoles);
  if (deviceBonded)
  {
    devicePairs.enableBonded(system, forceField.EwaldAlpha, Units::CoulombicConversionFactor, forceField.useCharge,
                               useMesh);
  }
  if (mobileLayout && physical.thermobarostat && physical.framework->numberOfFixedAtoms())
  {
    const auto fixed = physical.spanOfFrameworkAtoms().first(physical.framework->numberOfFixedAtoms());
    const auto& bonds = physical.framework->bondDipoles;
    // Whether the cell deforms isotropically is asked of the barostat that deforms it, as everywhere else in this
    // engine ('barostat.ensemble'). It was asked of the ensemble of the system, which the drivers keep equal to it
    // but a barostat set on a system by hand need not be: an isotropic system ensemble over a flexible barostat
    // cached the fixed bond spectra as one isotropic tensor and scaled them wrongly once the cell changed shape.
    if (!bonds.empty() || std::ranges::any_of(fixed, [](const Atom& atom) { return atom.charge != 0.0; }))
      devicePairs.particleMesh().setFixedSites(physical.spanOfMoleculeAtoms().size(), fixed.size(),
                                              physical.simulationBox, bonds,
                                              molecularDynamicsUsesIsotropicBarostat(physical.thermobarostat->ensemble));
  }
  // the polymer-bond overlay of the Polymerization driver: on the device with the bonded terms, else on the host
  devicePolymer = false;
  polymerHostFallback = false;
  polymerOverlayOutdated = true;
  polymerLambdasActive = false;
  polymerTopology = PolymerOverlayTopology{};
  if (!system.polymerLinks.templates.empty() || !system.polymerLinks.empty())
  {
    if (deviceBonded)
    {
      devicePairs.enablePolymerOverlay();
      devicePolymer = true;
    }
    else if (deviceKernel)
    {
      polymerHostFallback = true;
    }
  }
  // the resident integrator needs the complete forces on the device
  if (deviceKernel && settings.resident)
  {
    if (useMesh && !deviceMesh)
    {
      residentFallback = "the mesh on the host";
    }
    else if (!deviceBonded)
    {
      residentFallback = deviceBondedFallback.empty()
                             ? std::string("the bonded terms on the host")
                             : std::format("the bonded terms on the host (the device kernels do not cover {})",
                                           deviceBondedFallback);
    }
    else if (DeviceResident::supports(physical, residentFallback))
    {
      resident.initialize(devicePairs.deviceContext());
      residentEnabled = true;
    }
  }
  if (physical.forceField.mutualPolarization() && !residentEnabled)
    throw std::runtime_error("Mutual polarization requires resident GPU integration: " + residentFallback);
  if (mobileLayout && !residentEnabled)
    throw std::runtime_error("[Spatial decomposition]: mobile frameworks require the resident integrator " + residentFallback);
  prepareComponentSampling(physical);
  rebuildRequested.assign(settings.numberOfThreads, 1);
  influenceUpdateRequested = 0;
  threadEnergies.assign(settings.numberOfThreads, RunningEnergy{});
  threadStrain.assign(settings.numberOfThreads, double3x3{});
  threadCorrection.assign(settings.numberOfThreads, double3x3{});
  prepareBondedWork(system);
  timing = Timings{};
  initializedFlag = true;
}

// A changed composition (insertions and deletions of MC initialization or a grow, an identity change that keeps
// the atom count) leaves every per-atom and per-molecule copy of the engine behind: the force arrays, the type
// copies of the cell lists and the device lists, the exclusions, the specialised kernels prepared from the present
// types and scalings, the static sums, the bonded partition and the device bonded topology (which holds the
// molecules, masses and charge sums as they were, and reads past its buffers for added atoms), and a resident state.
void SpatialDecompositionForceEngine::followComposition(System& system)
{
  const std::size_t numberOfAtoms = system.spanOfMoleculeAtoms().size();
  if (numberOfAtoms == fx.size() && !bondedWorkOutdated(system)) return;
  fx.assign(numberOfAtoms, 0.0);
  fy.assign(numberOfAtoms, 0.0);
  fz.assign(numberOfAtoms, 0.0);
  cellList.numberOfBuilds = 0;
  pairExclusionsOutdated = true;
  prepareKernel(system);
  refreshStaticSums(system);
  prepareBondedWork(system);
  if (deviceBonded) devicePairs.refreshBondedTopology(system);
  // Ranges, source weights, exclusions and tail corrections all depend
  // on the population, even for an identity change at fixed atom count.
  // A mobile layout is rebuilt as a whole on a topology change.
  if (!mobileLayout) prepareComponentSampling(system);
  polymerOverlayOutdated = true;  // Retyped pairs follow the new component ranges.
  residentValid = false;
  residentHostCurrent = true;
}

void SpatialDecompositionForceEngine::refreshCutoffs(System& system)
{
  // the cutoffs may have been re-derived (automatic cutoffs after a cell change): the lists follow them
  const ForceField& forceField = system.forceField;
  const double cutoff = pairCutoff(forceField, mobileLayout != nullptr);
  if (cutoff != cellList.cutoff)
  {
    cellList.setup(system.simulationBox, cutoff, settings.verletSkin, settings.numberOfThreads, settings.domainGrid);
  }
  // the specialised kernels (cluster kernel, device) hold the cutoffs, the Ewald alpha and the switching polynomials
  // as parameters, and the kernel choice depends on whether the Ewald table can span the (new) Coulomb cutoff: any
  // change prepares them again (the generic kernel reads the force field directly); the cluster lists of the
  // specialised kernel follow the choice at the next build
  if (parametersOf(forceField) != prepared ||
      (fastCoulomb && (forceField.EwaldAlpha != ewaldTable.alpha ||
                       (!deviceKernel && !ewaldTable.spans(forceField.cutOffCoulomb)))))
  {
    prepareKernel(system);
    cellList.numberOfBuilds = 0;
    // the device bonded topology bakes the shift of every 1-4 pair at the cutoff: built again at the new one
    if (deviceBonded) devicePairs.refreshBondedTopology(system);
    if (componentSample && !mobileLayout) prepareComponentSampling(system);
    // and so does the polymer overlay, for the pairs the polymer bonds exclude or scale (rebuilt at the next step)
    polymerOverlayOutdated = true;
  }
}

SpatialDecompositionForceEngine::PreparedParameters SpatialDecompositionForceEngine::parametersOf(
    const ForceField& forceField)
{
  return PreparedParameters{.cutOffMoleculeVDW = forceField.cutOffMoleculeVDW,
                            .cutOffFrameworkVDW = forceField.cutOffFrameworkVDW,
                            .cutOffCoulomb = forceField.cutOffCoulomb,
                            .ewaldAlpha = forceField.EwaldAlpha,
                            .useCharge = forceField.useCharge};
}

void SpatialDecompositionForceEngine::topologyChanged(System& system)
{
  if (!initializedFlag) return;
  if (mobileLayout) return initialize(system);
  // a retyping can introduce a type that was absent when the kernel flags and the switching polynomials were
  // chosen (the pair table is filled for every type; the present-type scan decides the truncation scheme)
  prepareKernel(system);
  // the atom types (and charges) may have changed: the per-type static sums, the type copies of the cell lists and
  // of the device lists (refreshed at the next build) and the host copy of the resident state
  refreshStaticSums(system);
  cellList.numberOfBuilds = 0;
  std::ranges::fill(rebuildRequested, 1);
  residentValid = false;
  residentHostCurrent = true;
  if (residentEnabled) devicePairs.setResident(false);
  system.polymerLinks.derivedValid = false;
  // the device bonded topology holds the masses and charge sums of the atoms as they were: rebuild it; the device
  // overlay follows the table at the next step
  if (deviceBonded) devicePairs.refreshBondedTopology(system);
  prepareComponentSampling(system);
  polymerOverlayOutdated = true;
  // the pairs the new bonds exclude leave the lists at the rebuild
  pairExclusionsOutdated = true;
}

void SpatialDecompositionForceEngine::preparePairListExclusions(System& system)
{
  // the pairs the polymer bonds exclude (PolymerLinkTable::unlisted) follow the derived table: valid before the
  // lists (host and device) are built; the device holds the merged table of the component exclusions and these
  PolymerLinkTable& table = system.polymerLinks;
  if (!table.empty() && !table.derivedValid)
  {
    table.rebuild(system.forceField, system.components, system.numberOfMoleculesPerComponent,
                  system.spanOfMoleculeAtoms());
  }
  if (pairExclusionsOutdated)
  {
    if (deviceKernel) devicePairs.setExclusions(system);
    pairExclusionsOutdated = false;
  }
}

void SpatialDecompositionForceEngine::preparePolymerOverlay(System& system)
{
  if (!devicePolymer) return;
  PolymerLinkTable& table = system.polymerLinks;
  if (table.empty() && polymerTopology.terms.empty()) return;
  if (polymerOverlayOutdated || !table.derivedValid)
  {
    if (!table.derivedValid)
    {
      table.rebuild(system.forceField, system.components, system.numberOfMoleculesPerComponent,
                    system.spanOfMoleculeAtoms());
    }
    polymerTopology.build(system, table);
    devicePairs.setPolymerTopology(polymerTopology);
    polymerTopology.lambdas(table, polymerLambdas);
    devicePairs.setPolymerLambdas(polymerLambdas);
    polymerOverlayOutdated = false;
    polymerLambdasActive = table.rampsActive();
  }
  else if (polymerLambdasActive)
  {
    // the ramps advance with the step; the last write (all ramps complete) stays until the next reaction
    polymerTopology.lambdas(table, polymerLambdas);
    devicePairs.setPolymerLambdas(polymerLambdas);
    polymerLambdasActive = table.rampsActive();
  }
}

RunningEnergy SpatialDecompositionForceEngine::computeGradients(System& physical, bool withVirial)
{
  if (!initializedFlag) initialize(physical);
  if (mobileLayout) importMobileState(physical);
  System& system = mobileLayout ? *mobileLayout : physical;
  if (physical.framework && physical.simulationBox.cell != frameworkCell)
    throw std::runtime_error("[Spatial decomposition]: reinitialize the framework mesh after a cell change");

  const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
  virialRequested = withVirial;
  if (componentSample) componentSample->current = false;
  // the host state is the authoritative one again (the resident integrator uploads it at its next step)
  residentValid = false;
  residentHostCurrent = true;
  if (residentEnabled) devicePairs.setResident(false);

  refreshCutoffs(system);

  followComposition(system);
  preparePairListExclusions(system);
  preparePolymerOverlay(system);
  // With both chains on the device the step owns the entire dipole calculation.
  if (!(deviceMesh && deviceBonded))
  {
    if (system.hasBondDipoles() || !dipoles.empty())
      prepareDipoles(system);
    else if (system.forceField.useEwaldGuestPolarization)
      meshTransform = double3x3(double3(pppm.meshSize())) * system.simulationBox.inverseCell;
  }
  hostDipolePairs = !(deviceMesh && deviceBonded) &&
                    (!dipoles.empty() || (system.forceField.computePolarization && !system.forceField.omitInterPolarization));
  team->resetWork();

  for (RunningEnergy& energy : threadEnergies) energy = RunningEnergy{};
  for (double3x3& strain : threadStrain) strain = double3x3{};
  for (double3x3& correction : threadCorrection) correction = double3x3{};
  if (deviceBonded)
  {
    // the unit accumulators are not written when the device does the bonded work
    for (RunningEnergy& energy : unitEnergies) energy = RunningEnergy{};
    for (double3x3& strain : unitStrain) strain = double3x3{};
    for (double3x3& correction : unitCorrection) correction = double3x3{};
  }
  reciprocalEnergy = 0.0;

  team->run([&](std::size_t thread) { step(thread, system); });

  RunningEnergy total{};
  for (const RunningEnergy& energy : threadEnergies) total += energy;
  for (const RunningEnergy& energy : unitEnergies) total += energy;
  double3x3 strain{};
  double3x3 correction{};
  if (withVirial)
  {
    for (std::size_t t = 0; t < settings.numberOfThreads; ++t)
    {
      strain += threadStrain[t];
      correction += threadCorrection[t];
    }
    for (std::size_t u = 0; u < unitStrain.size(); ++u)
    {
      strain += unitStrain[u];
      correction += unitCorrection[u];
    }
  }
  if (!system.polymerLinks.empty() && !devicePolymer)
  {
    // The polymer-bond overlay (bonds formed during the run, their bends / torsions, the pair corrections and the
    // retyped-term overrides): an addition on top of the complete pair + mesh + bonded gradients, evaluated on the
    // calling thread after the team's step (on the device after the bonded kernels when those run there). The
    // strain derivative and the virial correction of its inter-molecular terms enter the molecular pressure like
    // those of the pairs.
    const std::chrono::steady_clock::time_point polymerBegin = std::chrono::steady_clock::now();
    total += Interactions::computePolymerLinkGradient(
        system.forceField, system.simulationBox, system.components, system.numberOfMoleculesPerComponent,
        system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.polymerLinks,
        withVirial ? &strain : nullptr, withVirial ? &correction : nullptr, false);
    timing.polymer += std::chrono::steady_clock::now() - polymerBegin;
  }
  if (hostDipolePairs)
  {
    if (!deviceBonded || system.forceField.useEwaldGuestPolarization) total += dipolePairs(system, strain);
    scatterDipoles(system, strain);
  }
  total = finishStep(system, total, strain, correction);
  if (mobileLayout) exportMobileState(physical, false);

  if (componentSample) componentSample->current = true;
  ++timing.steps;
  timing.total += std::chrono::steady_clock::now() - begin;
  if (deviceKernel)
  {
    timing.device = devicePairs.deviceTime();
    timing.devicePrune = devicePairs.pruneTime();
    timing.deviceMesh = devicePairs.meshTime();
    timing.deviceBonded = devicePairs.bondedTime();
    timing.deviceBuild = devicePairs.buildTime();
  }
  return total;
}

// the mesh energy with the net-charge correction and, when requested, the molecular pressure tensor from the
// strain derivatives (pairs, exclusions, the mesh) and the atomic-to-molecular virial correction of the step
RunningEnergy SpatialDecompositionForceEngine::finishStep(const System& system, RunningEnergy total, double3x3 strain,
                                                           double3x3 correction)
{
  if (staticSumsAtoms != system.spanOfMoleculeAtoms().size()) refreshStaticSums(system);
  const double chargeFactor = staticNetCharge * (staticNetCharge + 2.0 * system.netChargeFramework) - fixedCharge * fixedCharge;
  if (useMesh)
  {
    total.ewald_fourier += reciprocalEnergy - fixedReciprocal;

    // Net-charge correction (Bogusz et al., J. Chem. Phys. 108, 7070 (1998)), position independent
    const double singleIonSum = deviceMesh ? deviceSingleIonSum : pppm.singleIonFourierSum();
    const double uIon = Interactions::ewaldIonCorrection(system.forceField.EwaldAlpha, singleIonSum);
    total.ewald_fourier += uIon * chargeFactor;
  }

  if (virialRequested)
  {
    // Assemble the molecular pressure tensor exactly like System::computeMolecularPressure: the strain
    // derivatives of the inter-molecular pairs, the reciprocal sum (including the net-charge correction) and the
    // exclusions, minus the tail correction on the diagonal, corrected from the atomic to the molecular
    // (center-of-mass) virial, negated and symmetrized.
    if (deviceMesh)
    {
      strain += -(deviceReciprocalStrain - fixedReciprocalStrain - chargeFactor * deviceSingleIonStrain);
    }
    else if (useMesh)
    {
      strain += -(pppm.reciprocalStrainTensor() - chargeFactor * pppm.singleIonStrainTensor());
    }

    // tail correction to the pressure virial, summed over pseudo-atom types instead of atom pairs
    const ForceField& forceField = system.forceField;
    const std::vector<double>& scaledCountPerType = staticScaledCountPerType;
    const double preFactor = -2.0 * std::numbers::pi / (3.0 * system.simulationBox.volume);
    double tailCorrection = 0.0;
    for (std::size_t typeA = 0; typeA < scaledCountPerType.size(); ++typeA)
    {
      if (scaledCountPerType[typeA] == 0.0) continue;
      for (std::size_t typeB = 0; typeB < scaledCountPerType.size(); ++typeB)
      {
        const double partners = scaledCountPerType[typeB] + 2.0 * frameworkCounts[typeB];
        if (partners == 0.0) continue;
        tailCorrection += scaledCountPerType[typeA] * partners * preFactor *
                          forceField(typeA, typeB).tailCorrectionPressure;
      }
    }
    strain.ax -= tailCorrection;
    strain.by -= tailCorrection;
    strain.cz -= tailCorrection;

    double3x3 tensor = -(strain - correction);
    unsymmetrizedPressureTensor = tensor;
    double temp = 0.5 * (tensor.ay + tensor.bx);
    tensor.ay = tensor.bx = temp;
    temp = 0.5 * (tensor.az + tensor.cx);
    tensor.az = tensor.cx = temp;
    temp = 0.5 * (tensor.bz + tensor.cy);
    tensor.bz = tensor.cy = temp;
    pressureTensor = tensor;
  }
  return total;
}

void SpatialDecompositionForceEngine::binAtoms(const System& system)
{
  // Packed frameworks always build their exclusions on device from the
  // molecule records. Host-side binning only supplies the permutation.
  const auto components = mobileLayout ? std::span<const Component>{} : std::span<const Component>(system.components);
  cellList.bin(system.simulationBox, system.spanOfMoleculeAtoms(), components, &system.polymerLinks.unlisted);
}

// list rebuild of the resident step from the host positions (the binning and the slot layout are host work):
// the device lists, the slot layout of the integrator and the slot positions of the new layout
void SpatialDecompositionForceEngine::residentRebuild(System& system)
{
  const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
  const SimulationBox& box = system.simulationBox;
  const double3 widths = box.perpendicularWidths();
  const double halfWidth = 0.5 * std::min({widths.x, widths.y, widths.z});
  if (cellList.listCutoff > halfWidth)
  {
    throw std::runtime_error(
        std::format("[Spatial decomposition]: cutoff + skin ({:.3f} A) exceeds half the smallest perpendicular "
                    "width of the box ({:.3f} A); use a smaller cutoff or 'VerletSkin'\n",
                    cellList.listCutoff, halfWidth));
  }
  cellList.updateCellGrid(box);
  binAtoms(system);
  ++timing.rebuilds;
  devicePairs.beginBuild(cellList, box, 1);
  resident.setLayout(devicePairs, cellList, box);
  resident.setReferenceMaps(box.cell * cellList.inverseCellAtBuild, box.cell * devicePairs.compactionInverseCell());
  // The pack ends in a read into a host buffer of the resident state, and its event is what says the read is
  // done. It was dropped: 'finishBuild' waits for the build, which the blocking writes above have already seen
  // through, so this returned with the pack and its read still in flight (the buffer read, or the state changed
  // under it, by whatever came next).
  const DeviceEvent packed = resident.enqueuePack();
  devicePairs.finishBuild();
  devicePairs.deviceContext().wait(packed);
  timing.rebuild += std::chrono::steady_clock::now() - start;
}

RunningEnergy SpatialDecompositionForceEngine::residentVelocityVerlet(System& physical, bool withBarostat)
{
  if (!initializedFlag) initialize(physical);
  System& system = mobileLayout ? *mobileLayout : physical;
  if (physical.framework && physical.simulationBox.cell != frameworkCell)
    throw std::runtime_error("[Spatial decomposition]: reinitialize the framework mesh after a cell change");
  if (!residentEnabled)
  {
    throw std::runtime_error("[Spatial decomposition]: the resident integrator is not enabled for this system\n");
  }
  // The fixed-cell step ('engineVelocityVerlet', the trajectory of the hybrid move) leaves the barostat of the
  // system alone, as its host path does: taken whenever the system had one, the same call integrated NVT on the
  // host and NpT on the device.
  if (componentSample) componentSample->current = false;
  const bool coupled = withBarostat && physical.thermobarostat.has_value();
  if (coupled && physical.framework && !mobileLayout)
    throw std::runtime_error("[Spatial decomposition]: a barostat requires mobile framework sites");
  // The first half-kick of the cell takes the virial of the configuration the step starts from. Entered from the
  // host state that is the one of the last evaluation with the virial; after an evaluation without it, a change of
  // composition or no evaluation at all it was zero or that of another configuration: evaluated here.
  if (!residentValid)
  {
    if (coupled)
      computeGradients(physical, true);
    else if (mobileLayout)
      importMobileState(physical);
  }
  const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
  virialRequested = true;
  DeviceContext& context = devicePairs.deviceContext();
  const double dt = physical.timeStep;
  const SimulationBox& box = system.simulationBox;
  refreshCutoffs(system);

  const std::size_t numberOfAtoms = system.spanOfMoleculeAtoms().size();
  followComposition(system);
  preparePairListExclusions(system);
  bool rebuild = cellList.numberOfBuilds == 0 || cellList.numberOfAtoms != numberOfAtoms;

  // the host state becomes the device state after a host-side evaluation (stage start, restart)
  if (!residentValid)
  {
    devicePairs.setResident(true);
    if (rebuild)
    {
      // bin the host positions and lay out the device lists; the slot positions follow with the upload
      const std::chrono::steady_clock::time_point start = std::chrono::steady_clock::now();
      cellList.updateCellGrid(box);
      binAtoms(system);
      ++timing.rebuilds;
      devicePairs.beginBuild(cellList, box, 1);
      devicePairs.finishBuild();
      timing.rebuild += std::chrono::steady_clock::now() - start;
      rebuild = false;
    }
    resident.upload(system, devicePairs, cellList, mobileLayout ? &*physical.framework : nullptr);
    resident.setReferenceMaps(box.cell * cellList.inverseCellAtBuild, box.cell * devicePairs.compactionInverseCell());
    context.wait(resident.enqueuePack());
    residentValid = true;
    residentHostCurrent = true;
    residentPendingScale = {};
    residentKinetic.translational = Integrators::computeTranslationalKineticEnergy(
        physical.moleculeData, physical.spanOfMoleculeAtoms(), physical.spanOfMoleculeDynamics(), physical.components,
        physical.framework, physical.spanOfFrameworkAtoms(), physical.spanOfFrameworkDynamics(), &physical.forceField,
        physical.spanOfGroupData(), physical.spanOfFrameworkGroupData());
    residentKinetic.rotational =
        Integrators::computeRotationalKineticEnergy(physical.moleculeData, physical.components, physical.spanOfGroupData(),
                                                    physical.framework, physical.spanOfFrameworkGroupData());
    residentKinetic.virial = physical.thermobarostat
                                 ? computeMolecularKineticVirial(physical, physical.thermobarostat->coupling)
                                 : double3x3{};
  }

  // first half: the barostat chain and the first half-kick of the cell velocity (from the virial of the current
  // configuration and the kinetic virial of the current velocities), the thermostat factor of the end of the
  // last step (deferred) times the one of this step, the barostat coupling of the velocities, kick, drift (of
  // the cell and the centres of mass), free rotor, cartesian positions, slot positions and the displacement check
  DeviceResident::Scaling scaling = residentPendingScale;
  residentPendingScale = {};
  DeviceResident::Coupling coupling{};
  coupling.tensor = physical.thermobarostat && molecularDynamicsUsesFlexibleBarostat(physical.thermobarostat->ensemble);
  Thermobarostat* barostat = coupled ? &*physical.thermobarostat : nullptr;
  if (barostat != nullptr)
  {
    const double chainScale = barostat->chainStep(barostat->barostatKineticEnergy());
    barostat->logVolumeVelocity *= chainScale;
    barostat->cellVelocity = barostat->cellVelocity * chainScale;
  }
  if (physical.thermostat.has_value())
  {
    const std::pair<double, double> factor =
        physical.thermostat->NoseHooverNVT(residentKinetic.translational, residentKinetic.rotational);
    scaling.translational *= factor.first;
    scaling.rotational *= factor.second;
    // the barostat kick follows the particle chain: it takes the kinetic virial of the scaled velocities
    residentKinetic.virial = residentKinetic.virial * (factor.first * factor.first);
  }
  if (barostat != nullptr)
  {
    coupling = residentBarostatFirstHalf(physical);
    if (mobileLayout)
    {
      // Only the cell changes in the packed view. Resident framework dynamics requires fixed cutoffs.
      system.simulationBox = physical.simulationBox;
      frameworkCell = box.cell;
    }
    resident.setBox(box);
    // the first half re-derived the automatic cut-offs and the Ewald parameters for the new box: the kernels and
    // the lists follow them before the forces of this step (refreshed only at the start of the step, they were
    // evaluated with the cut-offs and alpha of the previous box, and combined with the corrections of the new one)
    refreshCutoffs(system);
    if (cellList.numberOfBuilds == 0) rebuild = true;
  }
  // the displacements of the pack are measured against the references transported with the cell (as on the host)
  resident.setReferenceMaps(box.cell * cellList.inverseCellAtBuild, box.cell * devicePairs.compactionInverseCell());
  // The new cell is known before packing. Charge its contraction to the
  // skin first, then check non-affine motion before accepting the kick.
  // Never speculate across a cutoff reset, topology change or exhausted skin.
  const double skinBudget = cellList.skinBudget(box);
  const bool reuse = !rebuild && skinBudget > 0.0 && !devicePolymer && devicePairs.canReuseResidentLists();
  const auto packed = resident.enqueueFirstHalf(scaling, dt, coupling, reuse);
  DeviceEvent secondHalf{};
  const auto evaluate = [&](bool compact)
  {
    devicePairs.enqueueResident(box, compact);
    secondHalf = resident.enqueueSecondHalf(dt, coupling);
  };
  if (reuse) evaluate(false);
  auto waitStart = std::chrono::steady_clock::now();
  context.wait(reuse ? secondHalf : packed);
  secondHalf = {};  // Already complete unless a replay below submits a new kick.
  timing.deviceWait += std::chrono::steady_clock::now() - waitStart;
  const auto displacement = resident.collectDisplacement();
  // (a displacement that is not finite asks for the rebuild, as in CellList::refreshPositionsAndCheck: its binning
  // names the atom and stops the run. No comparison holds for a value that is no number, so the lists were kept;
  // the reduction hands on the largest double for it, and the bit test stands for whatever reaches this line)
  if (skinBudget <= 0.0 || nonFinite(displacement.sinceBuild) ||
      displacement.sinceBuild > 0.25 * skinBudget * skinBudget)
  {
    rebuild = true;
  }
  const bool compact = devicePairs.pruning() && devicePairs.compactionDue(box, displacement.sinceCompaction);
  if (reuse)
  {
    if (rebuild) ++timing.rebuildReplays;
    else if (compact) ++timing.pruneReplays;
    else ++timing.residentReuse;
  }
  if (rebuild)
  {
    resident.downloadPositions(system);
    residentRebuild(system);
  }

  // Refresh expired lists before collecting any energies. Replaying only
  // the forces and kick preserves the original half-step velocities and
  // advances the positions and thermostat exactly once.
  if (!reuse || rebuild || compact)
  {
    preparePolymerOverlay(system);
    evaluate(compact);
  }
  const DeviceStep::Results results =
      devicePairs.wait([&] { return resident.enqueueSecondHalf(dt, coupling); }, secondHalf);
  timing.deviceWait += results.waitTime;
  const DeviceResident::Kinetic kinetic = resident.collectKinetic();
  resident.acceptVelocities();
  residentHostCurrent = false;
  // a non-finite force on a single atom turns the kinetic energy, through the thermostat factor, every velocity
  // and then every position into NaN within a step: report it here instead of failing somewhere downstream
  if (nonFinite(kinetic.translational) || nonFinite(kinetic.rotational))
  {
    throw std::runtime_error(
        "[Spatial decomposition]: the kinetic energy is not finite after the resident step; the dynamics diverged "
        "(a non-finite force: check the time step, overlapping atoms and the force field)\n");
  }

  // the thermostat at the end of the step: the factor is applied with the first half of the next step, the
  // reported kinetic energies (and the kinetic virial of the next step) are those of the scaled velocities
  if (physical.thermostat.has_value())
  {
    const std::pair<double, double> factor = physical.thermostat->NoseHooverNVT(kinetic.translational, kinetic.rotational);
    residentPendingScale.translational = factor.first;
    residentPendingScale.rotational = factor.second;
  }
  residentKinetic.translational =
      residentPendingScale.translational * residentPendingScale.translational * kinetic.translational;
  residentKinetic.rotational = residentPendingScale.rotational * residentPendingScale.rotational * kinetic.rotational;
  residentKinetic.virial =
      residentPendingScale.translational * residentPendingScale.translational * kinetic.virial;

  // energies and the pressure tensor of the step
  RunningEnergy total{};
  total.moleculeMoleculeVDW = results.energyVDW;
  total.moleculeMoleculeCharge = results.energyCharge;
  total.polarization = results.polarization;
  total.frameworkMoleculeVDW = results.frameworkVDW;
  total.frameworkMoleculeCharge = results.frameworkCharge;
  total.ewald_self = results.bonded.self;
  total.ewald_exclusion = results.bonded.exclusion;
  total.bond = results.bonded.bond;
  total.bend = results.bonded.bend;
  total.torsion = results.bonded.torsion;
  total.improperTorsion = results.bonded.improperTorsion;
  total.intraVDW = results.bonded.intraVDW;
  total.intraCoul = results.bonded.intraCoulomb;
  reciprocalEnergy = 0.0;
  if (deviceMesh)
  {
    reciprocalEnergy = results.reciprocalEnergy;
    deviceReciprocalStrain = results.reciprocalStrain;
    deviceSingleIonSum = results.singleIonSum;
    deviceSingleIonStrain = results.singleIonStrain;
  }
  double3x3 strain = results.pairStrain + results.bonded.exclusionStrain;
  double3x3 correction = results.bonded.correction;
  if (devicePolymer)
  {
    addPolymerResults(total, results.polymer);
    strain += results.polymer.strain;
    correction += results.polymer.correction;
  }
  total = finishStep(system, total, strain, correction);
  total.translationalKineticEnergy = residentKinetic.translational;
  total.rotationalKineticEnergy = residentKinetic.rotational;
  if (physical.thermostat.has_value()) total.NoseHooverEnergy = physical.thermostat->getEnergy();

  // the barostat at the end of the step: the second half-kick of the cell velocity from the virial of the new
  // configuration and the kinetic virial of the propagated (unscaled) velocities, then the chain
  if (barostat != nullptr)
  {
    residentCellKick(physical, kinetic.virial);
    const double finalScale = barostat->chainStep(barostat->barostatKineticEnergy());
    barostat->logVolumeVelocity *= finalScale;
    barostat->cellVelocity = barostat->cellVelocity * finalScale;
    total.thermobarostatEnergy = barostat->energy(box.volume, box.cell);
  }

  if (componentSample) componentSample->current = true;
  ++timing.steps;
  ++residentSteps;
  timing.total += std::chrono::steady_clock::now() - begin;
  timing.device = devicePairs.deviceTime();
  timing.devicePrune = devicePairs.pruneTime();
  timing.deviceMesh = devicePairs.meshTime();
  timing.deviceBonded = devicePairs.bondedTime();
  timing.deviceBuild = devicePairs.buildTime();
  return total;
}

// The two half-kicks use the same molecular MTK correction. Upper-triangular cells need the
// unsymmetrized virial before the cell constraint is applied.
static bool upperTriangularCell(const Thermobarostat& barostat)
{
  return barostat.cellType == CellMinimizationType::RegularUpperTriangle ||
         barostat.cellType == CellMinimizationType::MonoclinicUpperTriangle;
}

void SpatialDecompositionForceEngine::residentCellKick(System& system, const double3x3& kinetic)
{
  auto& barostat = *system.thermobarostat;
  const double dt = system.timeStep;
  const double dofs = static_cast<double>(std::max<std::size_t>(1, barostat.translationalDegreesOfFreedom));
  if (molecularDynamicsUsesIsotropicBarostat(barostat.ensemble))
  {
    const double scalarForce =
        3.0 * (pressureTensor.trace() + (1.0 + 3.0 / dofs) * kinetic.trace() + barostat.centerOfMassConstraintForce() -
               3.0 * barostat.pressure * system.simulationBox.volume) /
        barostat.logVolumeMass;
    barostat.logVolumeVelocity += 0.5 * dt * scalarForce;
    return;
  }
  const double correction = kinetic.trace() / dofs + barostat.centerOfMassConstraintForce() / 3.0;
  const double3x3 adjusted = kinetic + double3x3(correction, correction, correction);
  const auto& virial = upperTriangularCell(barostat) ? unsymmetrizedPressureTensor : pressureTensor;
  barostat.cellVelocity += 0.5 * dt * cellForce(virial, adjusted, system.simulationBox.volume, barostat.pressure,
                                                barostat.cellMass, barostat.temperature, barostat.cellType,
                                                barostat.monoclinicAngle);
  barostat.cellVelocity = projectCellTensor(barostat.cellVelocity, barostat.cellType, barostat.monoclinicAngle);
}

DeviceResident::Coupling SpatialDecompositionForceEngine::residentBarostatFirstHalf(System& system)
{
  residentCellKick(system, residentKinetic.virial);
  Thermobarostat& barostat = *system.thermobarostat;
  const double dt = system.timeStep;
  DeviceResident::Coupling coupling{};
  coupling.enabled = true;
  coupling.tensor = molecularDynamicsUsesFlexibleBarostat(barostat.ensemble);
  const double rate = barostat.logVolumeVelocity / 3.0;
  const auto cellRate = coupling.tensor ? barostat.cellVelocity : double3x3(rate, rate, rate);
  coupling.propagator = velocityPropagator(cellRate, 0.5 * dt, barostat.translationalDegreesOfFreedom);
  coupling.cellFactor = matrixExponential(dt * cellRate);
  coupling.driftFactor = dt * matrixPhi1(dt * cellRate);
  double3x3 cell = coupling.cellFactor * system.simulationBox.cell;
  if (coupling.tensor && upperTriangularCell(barostat)) cell.ay = cell.az = cell.bz = 0.0;
  // (the bit test of nonFinite: std::isfinite is true of everything under the fast-math flags)
  if (nonFinite(cell.determinant()) || cell.determinant() <= 1.0e-10)
  {
    throw std::runtime_error("[Spatial decomposition]: the barostat produced an invalid or singular cell\n");
  }
  system.simulationBox = SimulationBox(cell);
  const double3 widths = system.simulationBox.perpendicularWidths();
  const double halfWidth = 0.5 * std::min({widths.x, widths.y, widths.z});
  // (as in 'System::checkMinimumImageCutOffs': no framework cut-off without a framework, no Coulomb cut-off
  // without charges)
  const double requiredWidth = 2.0 * system.minimumImageCutOff();
  if (2.0 * halfWidth < requiredWidth)
  {
    throw std::runtime_error(
        std::format("[Spatial decomposition]: the barostat cell violates the minimum-image cutoff requirement "
                    "(widths: {}, {}, {}; required >= {})\n",
                    widths.x, widths.y, widths.z, requiredWidth));
  }
  if (cellList.listCutoff > halfWidth)
  {
    throw std::runtime_error(
        std::format("[Spatial decomposition]: the box shrank so that cutoff + skin ({:.3f} A) exceeds half the "
                    "smallest perpendicular width ({:.3f} A); use a smaller cutoff or 'VerletSkin'\n",
                    cellList.listCutoff, halfWidth));
  }
  system.forceField.initializeAutomaticCutOff(system.simulationBox);
  system.forceField.initializeEwaldParameters(system.simulationBox);
  if (!coupling.tensor) barostat.logVolumePosition += dt * barostat.logVolumeVelocity;
  return coupling;
}

namespace
{
void assignIntraEnergy(EnergyIntra& intra, const RunningEnergy& e)
{
  intra.bond = e.bond;
  intra.ureyBradley = e.ureyBradley;
  intra.bend = e.bend;
  intra.inversionBend = e.inversionBend;
  intra.outOfPlaneBend = e.outOfPlaneBend;
  intra.torsion = e.torsion;
  intra.improperTorsion = e.improperTorsion;
  intra.bondBond = e.bondBond;
  intra.bondBend = e.bondBend;
  intra.bondTorsion = e.bondTorsion;
  intra.bendBend = e.bendBend;
  intra.bendTorsion = e.bendTorsion;
  intra.cmap = e.cmap;
  intra.vanDerWaals = e.intraVDW;
  intra.coulomb = e.intraCoul;
}

// The lower triangle holds one half of each cross term and the full diagonal.
std::vector<double> componentTailVolumes(const ForceField& ff, const std::vector<std::vector<double>>& counts)
{
  const auto size = counts.size();
  std::vector<double> tail(size * size);
  for (std::size_t i = 0; i < size; ++i)
    for (std::size_t j = 0; j <= i; ++j)
      for (std::size_t a = 0; a < ff.numberOfPseudoAtoms; ++a)
        if (counts[i][a] != 0.0)
          for (std::size_t b = 0; b < ff.numberOfPseudoAtoms; ++b)
            if (counts[j][b] != 0.0)
              tail[i * size + j] +=
                  2.0 * std::numbers::pi * counts[i][a] * counts[j][b] * ff(a, b).tailCorrectionEnergy;
  return tail;
}

// Keep the source identity until the total field at each polarizable atom is known.
// Walk the same guest cell list as the permanent energy, including for off-atom bond centers.
void sampleRealField(const System& system, std::span<const Atom> sources, std::span<const BondDipoleSite> sites,
                     std::span<double3> field)
{
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto& box = system.simulationBox;
  const auto& ff = system.forceField;
  const auto& cells = system.cellList();
  const auto visit = [&](const Atom& source, const double3& position, double scale, const double3* moment)
  {
    if (scale == 0.0) return;
    const auto add = [&](std::size_t a, const double3& r)
    {
      const auto& target = atoms[a];
      if (target.componentId == source.componentId && target.moleculeId == source.moleculeId) return;
      if (r.length_squared() >= ff.cutOffCoulomb * ff.cutOffCoulomb ||
          Interactions::scaledPolarizability(ff, target) == 0.0) return;
      const auto f = Potentials::potentialCoulomb<2>(ff, 1.0, 1.0, r.length(), 1.0, 1.0);
      field[a] += moment ? Interactions::BondDipoles::momentField(scale * f.firstDerivativeFactor,
                                                                  scale * f.secondDerivativeFactor, *moment, r)
                         : -(scale * f.firstDerivativeFactor) * r;
    };
    if (cells.enabled && cells.valid)
      cells.forEachRecordWithin(box, position, ff.cutOffCoulomb,
                                [&](const auto& entry, const auto& image) { add(entry.atomIndex, image - position); });
    else
      for (std::size_t a = 0; a < atoms.size(); ++a)
        add(a, box.applyPeriodicBoundaryConditions(atoms[a].position - position));
  };
  for (const auto& atom : sources) visit(atom, atom.position, atom.scalingCoulomb * atom.charge, nullptr);
  for (const auto& d : sites) visit(sources[d.a], d.position, d.scaling, &d.moment);
}
}  // namespace

void SpatialDecompositionForceEngine::sampleBulkEnergy(System& system, const RunningEnergy& energy, EnergyStatus& status)
{
  const auto& ff = system.forceField;
  const auto& box = system.simulationBox;
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto n = system.components.size();
  status.reset(1, 0, n);
  status.translationalKineticEnergy = energy.translationalKineticEnergy;
  status.rotationalKineticEnergy = energy.rotationalKineticEnergy;
  status.noseHooverEnergy = energy.NoseHooverEnergy;
  status.polarizationEnergy.energy = energy.polarization;

  // Report all link replacements against the original component matrix, including the pairs that
  // the engine left off its neighbour list. The ramp and retyped terms must be evaluated at this step.
  RunningEnergy links{};
  if (!system.polymerLinks.empty())
    links = Interactions::computePolymerLinkEnergy(ff, box, system.components, system.numberOfMoleculesPerComponent,
                                                  atoms, system.polymerLinks, true);
  status.crossLinkEnergy.energy = links.potentialEnergy();

  if (n == 1)
  {
    // The pair kernels book full-strength intramolecular pairs with the intermolecular ones.
    // Recover their share from the molecule alone, retaining the step's reciprocal energy.
    const auto& potentials = system.components.front().intraMolecularPotentials;
    const auto& exclusions = potentials.exclusions;
    const RunningEnergy base = energy - links;
    const RunningEnergy intra = exclusions.numberOfNonExcludedPairs() == exclusions.scaledPairs.size()
                                    ? base
                                    : Interactions::computeIntraMolecularEnergy(ff, box, potentials, system.moleculeData, atoms);
    assignIntraEnergy(status.intraComponentEnergies[0], intra);
    auto& inter = status.componentEnergy(0, 0);
    inter.VanDerWaals.energy = base.moleculeMoleculeVDW + (base.intraVDW - intra.intraVDW);
    inter.VanDerWaalsTailCorrection.energy = base.tail;
    inter.CoulombicReal.energy = base.moleculeMoleculeCharge + (base.intraCoul - intra.intraCoul);
    inter.CoulombicFourier.energy = base.ewald_fourier + base.ewald_self + base.ewald_exclusion;
    if (!ff.mutualPolarization()) inter.directPolarization = inter.directPolarizationTotal = base.polarization;
    status.sumTotal();
    return;
  }

  // Split the current cell list by originating cell. Only energies are needed here, so neither
  // atom gradients nor a strain tensor is shared between workers. Reduce in a fixed order.
  const auto& cells = system.rebuiltCellList();
  if (!ff.omitInterInteractions)
  {
    struct PairEnergy
    {
      double vdw{}, charge{};
    };
    const auto workers = team && cells.enabled ? team->size() : 1uz;
    std::vector<std::vector<PairEnergy>> partial(workers, std::vector<PairEnergy>(n * n));
    const auto accumulate = [&](std::size_t worker)
    {
      auto& pairs = partial[worker];
      Interactions::forEachMoleculeMoleculePair<0>(
          ff, box, cells, atoms,
          [&](std::size_t, std::size_t, const Atom& a, const Atom& b, const auto& f, const double3&)
          { pairs[a.componentId * n + b.componentId].vdw += f.energy; },
          [&](std::size_t, std::size_t, const Atom& a, const Atom& b, const auto& f, const double3&)
          { pairs[a.componentId * n + b.componentId].charge += f.energy; },
          worker, workers);
    };
    if (workers == 1) accumulate(0);
    else team->run(accumulate);

    std::vector<std::vector<double>> counts(n, std::vector<double>(ff.numberOfPseudoAtoms));
    for (const Atom& atom : atoms) counts[atom.componentId][atom.type] += atom.scalingVDW;
    const auto tail = componentTailVolumes(ff, counts);
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j <= i; ++j)
      {
        auto& pair = status.componentEnergy(i, j);
        for (const auto& pairs : partial)
        {
          pair.VanDerWaals.energy += 0.5 * (pairs[i * n + j].vdw + pairs[j * n + i].vdw);
          pair.CoulombicReal.energy += 0.5 * (pairs[i * n + j].charge + pairs[j * n + i].charge);
        }
        pair.VanDerWaalsTailCorrection.energy = tail[i * n + j] / box.volume;
        if (i != j) status.componentEnergy(j, i) = pair;
      }
  }
  std::vector<AtomDynamics> scratch(atoms.size());
  namespace BD = Interactions::BondDipoles;
  if (system.hasBondDipoles())
  {
    double3x3 strain{};
    BD::Pressure pressure{status, strain, scratch};
    BD::fullReal(ff, box, system.components, {}, atoms, &pressure, {}, nullptr, &system.cellList());
  }
  std::vector<std::span<const Atom>> ranges(n);
  std::vector<std::vector<BD::Site>> sites(n);
  std::vector<std::vector<double3>> fields;
  if (ff.computePolarization && !ff.mutualPolarization() && !ff.omitInterPolarization) fields.resize(n);
  std::size_t first = 0;
  for (std::size_t i = 0; i < n; ++i)
  {
    const auto count = system.numberOfMoleculesPerComponent[i];
    if (!count) continue;
    const auto molecules = std::span(system.moleculeData).subspan(first, count);
    first += count;
    const auto begin = molecules.front().atomIndex;
    const auto length = molecules.back().atomIndex + molecules.back().numberOfAtoms - begin;
    ranges[i] = atoms.subspan(begin, length);
    assignIntraEnergy(status.intraComponentEnergies[i], Interactions::computeIntraMolecularEnergy(
        ff, box, system.components[i].intraMolecularPotentials, molecules, atoms));
    auto correction = Interactions::computeChargeSelfAndExclusionGradient(
        ff, box, system.components, system.numberOfMoleculesPerComponent, ranges[i], std::span(scratch).subspan(begin, length));
    if (!system.components[i].bondDipoles.empty())
    {
      BD::append(sites[i], system.components, ranges[i]);
      BD::corrections(correction, ff, system.components, ranges[i], sites[i], 1.0);
    }
    status.componentEnergy(i, i).CoulombicFourier.energy = correction.ewald_self + correction.ewald_exclusion;
    if (!fields.empty())
    {
      fields[i].resize(atoms.size());
      sampleRealField(system, ranges[i], sites[i], fields[i]);
      if (ff.useEwaldGuestPolarization)
        Interactions::Polarization::permanentExclusions(ff, system.components, ranges[i], std::span(fields[i]).subspan(begin, length));
    }
  }
  if (useMesh)
  {
    // Nonresident GPU runs can have a device FFT but host bonded terms. Match its fixed grid even under NPT.
    if (deviceMesh && (!pppm.initialized() || pppm.meshSize() != devicePairs.particleMesh().meshSize()))
      pppm.initializeMesh(box, ff.EwaldAlpha, devicePairs.particleMesh().meshSize(), settings.interpolationOrder,
                          settings.numberOfThreads, Units::CoulombicConversionFactor, false);
    pppm.updateBox(box, ff.EwaldAlpha);
    std::span<std::vector<double3>> reciprocalFields;
    if (ff.useEwaldGuestPolarization) reciprocalFields = fields;
    const auto reciprocal = pppm.componentEnergies(ranges, sites, reciprocalFields, team.get());
    const double ion = Interactions::ewaldIonCorrection(ff.EwaldAlpha, pppm.singleIonFourierSum());
    for (std::size_t i = 0; i < n; ++i)
      for (std::size_t j = 0; j < n; ++j)
        status.componentEnergy(i, j).CoulombicFourier.energy +=
            reciprocal[i * n + j] + ion * system.netChargePerComponent[i] * system.netChargePerComponent[j];
  }
  // Direct polarization shares depend on the target. Contract each source field with the moment induced by all sources.
  if (!fields.empty())
    for (std::size_t a = 0; a < atoms.size(); ++a)
    {
      const auto target = atoms[a].componentId;
      const double alpha = Interactions::scaledPolarizability(ff, atoms[a]);
      if (alpha == 0.0) continue;
      double3 total{};
      for (const auto& field : fields)
        if (!field.empty()) total += field[a];
      const double3 mu = alpha * total;
      status.componentEnergy(target, target).directPolarizationTotal -= 0.5 * double3::dot(mu, total);
      for (std::size_t source = 0; source < n; ++source)
        if (!fields[source].empty())
          status.componentEnergy(target, source).directPolarization -= 0.5 * double3::dot(mu, fields[source][a]);
    }
  status.sumTotal();
}

void SpatialDecompositionForceEngine::prepareComponentSampling(const System& system)
{
  // The device also uses the sampling rows when uploading polymer exclusions and retype terms.
  const auto disable = [&]
  {
    if (componentSample) devicePairs.prepareGuestSampling({}, false);
    componentSample.reset();
  };
  if (!deviceBonded || (!deviceMesh && system.forceField.useCharge) || polymerHostFallback) return disable();
  const bool directPolarization = system.forceField.computePolarization && !system.forceField.mutualPolarization() &&
                         (system.framework || !system.forceField.omitInterPolarization);
  if (!devicePolymer && !system.framework && system.components.size() == 1 &&
      !system.components.front().intraMolecularPotentials.exclusions.numberOfNonExcludedPairs())
    return disable();
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto& ff = system.forceField;
  ComponentSample sample;
  std::size_t first = 0, firstBond = 0;
  std::vector<std::vector<double>> counts;
  for (std::size_t id = 0; id < system.components.size(); ++id)
  {
    const auto& component = system.components[id];
    const auto molecules = system.numberOfMoleculesPerComponent[id];
    if (!molecules) continue;
    const auto& exclusions = component.intraMolecularPotentials.exclusions;
    sample.samplePairs |= !component.rigid || exclusions.numberOfNonExcludedPairs() != 0;
    const auto n = molecules * component.definedAtoms.size();
    if (!n || n > atoms.size() - first) return disable();
    const auto guests = atoms.subspan(first, n);
    // The device topology appends moments in molecule order. Use only whole
    // component ranges and leave noncontiguous layouts on the direct path.
    if (std::ranges::any_of(guests, [id](const Atom& a) { return a.componentId != id; })) return disable();
    auto& types = counts.emplace_back(ff.numberOfPseudoAtoms, 0.0);
    for (const Atom& atom : guests) types[atom.type] += atom.scalingVDW;

    // Constant part of the device corrections. Flexible guests also use the
    // reduced exclusion sums retained by bondedAtoms and dipolePairs.
    const auto& sources = devicePairs.componentSources(id);
    const auto bonds = component.bondDipoles.size() * molecules;
    double correction = 0.0;
    if (deviceMesh && component.rigid)
    {
      std::vector<AtomDynamics> scratch(n);
      auto rigid = Interactions::computeChargeSelfAndExclusionGradient(
          ff, system.simulationBox, system.components, system.numberOfMoleculesPerComponent, guests, scratch);
      if (bonds)
      {
        std::vector<Interactions::BondDipoles::Site> sites;
        sites.reserve(bonds);
        Interactions::BondDipoles::append(sites, system.components, guests);
        Interactions::BondDipoles::corrections(rigid, ff, system.components, guests, sites, 1.0);
      }
      correction = rigid.ewald_self + rigid.ewald_exclusion;
    }
    else if (deviceMesh)
    {
      const auto [self, exclusion] = sources.corrections(ff.EwaldAlpha, Units::CoulombicConversionFactor, true, bonds != 0);
      correction = self + exclusion;
    }
    sample.ids.push_back(id);
    const bool target =
        directPolarization && std::ranges::any_of(guests, [&](const Atom& atom)
                                         { return Interactions::scaledPolarizability(ff, atom, 1.0) != 0.0; });
    sample.ranges.push_back({static_cast<std::uint32_t>(first), static_cast<std::uint32_t>(n),
                             static_cast<std::uint32_t>(firstBond), static_cast<std::uint32_t>(bonds),
                             sources.charges + sources.moments, target});
    sample.guestCorrection.push_back(correction);
    sample.hostGuestTailVolume.push_back(system.simulationBox.volume * Interactions::computeFrameworkMoleculeTailEnergy(
        ff, system.simulationBox, system.spanOfFrameworkAtoms(), guests).tail);
    first += n;
    firstBond += bonds;
  }
  if (first != atoms.size()) return disable();

  // One symmetric entry per ordered component pair, including the same-molecule
  // and self terms of the tail. Only the inverse volume changes under pressure.
  const auto size = sample.ids.size();
  sample.tailVolume = componentTailVolumes(ff, counts);
  // With a single field source, the scalar already gives the complete decomposition.
  if (size == 1 && (!system.framework || ff.omitInterPolarization)) sample.ranges[0].polarizable = false;
  sample.samplePairs |= size > 1 || !mobileLayout || (size == 1 && sample.ranges[0].polarizable);
  sample.energy.resize(size);
  for (std::size_t i = 0; i < size; ++i)
  {
    sample.energy[i].reciprocal.resize(i + 1);
    sample.energy[i].pairs.resize(i + 4);
    if (sample.ranges[i].polarizable) sample.energy[i].directPolarization.resize(size);
  }
  devicePairs.prepareGuestSampling(sample.ranges, sample.samplePairs);
  componentSample = std::move(sample);
}

void SpatialDecompositionForceEngine::sampleComponentEnergy(const System& system, const RunningEnergy& e,
                                                            EnergyStatus& status)
{
  if (!componentEnergyReady())
    throw std::logic_error("[Spatial decomposition]: no current device component energy to sample");
  auto& sample = *componentSample;
  status.reset(1, system.framework ? 1 : 0, system.components.size());
  status.translationalKineticEnergy = e.translationalKineticEnergy;
  status.rotationalKineticEnergy = e.rotationalKineticEnergy;
  status.noseHooverEnergy = e.NoseHooverEnergy;
  status.polarizationEnergy.energy = e.polarization;
  const double ion = deviceMesh ? Interactions::ewaldIonCorrection(system.forceField.EwaldAlpha, deviceSingleIonSum) : 0.0;
  const auto size = sample.ids.size();
  devicePairs.sampleGuestEnergies(sample.energy);
  for (std::size_t i = 0; i < size; ++i)
  {
    const auto a = sample.ids[i];
    const double q = system.netChargePerComponent[a];
    const auto& row = sample.energy[i];
    auto& intra = status.intraComponentEnergies[a];
    intra.bond = row.intra[0];
    intra.bend = row.intra[1];
    intra.torsion = row.intra[2];
    intra.improperTorsion = row.intra[3];
    intra.vanDerWaals = row.intra[4];
    intra.coulomb = row.intra[5];
    auto& gg = status.componentEnergy(a, a);
    gg.VanDerWaals.energy = !sample.samplePairs ? e.moleculeMoleculeVDW : 0.5 * row.pairs[i][0];
    gg.CoulombicReal.energy = !sample.samplePairs ? e.moleculeMoleculeCharge : 0.5 * row.pairs[i][1];
    gg.VanDerWaalsTailCorrection.energy = sample.tailVolume[i * size + i] / system.simulationBox.volume;
    gg.CoulombicFourier.energy = row.reciprocal[i] + sample.guestCorrection[i] + ion * q * q;
    if (deviceMesh && !system.components[a].rigid) gg.CoulombicFourier.energy += row.exclusion;
    if (system.framework)
    {
      auto& hg = status.frameworkComponentEnergy(0, a);
      hg.VanDerWaals.energy = !sample.samplePairs ? e.frameworkMoleculeVDW : row.pairs[i + 1][0];
      hg.CoulombicReal.energy = !sample.samplePairs ? e.frameworkMoleculeCharge : row.pairs[i + 1][1];
      hg.VanDerWaalsTailCorrection.energy = sample.hostGuestTailVolume[i] / system.simulationBox.volume;
      hg.CoulombicFourier.energy = row.cross + 2.0 * ion * q * system.netChargeFramework;
    }
    for (std::size_t j = 0; j < i; ++j)
    {
      const auto b = sample.ids[j];
      auto& pair = status.componentEnergy(a, b);
      pair.VanDerWaals.energy = 0.5 * row.pairs[j][0];
      pair.CoulombicReal.energy = 0.5 * row.pairs[j][1];
      pair.VanDerWaalsTailCorrection.energy = sample.tailVolume[i * size + j] / system.simulationBox.volume;
      pair.CoulombicFourier.energy = row.reciprocal[j] + ion * q * system.netChargePerComponent[b];
      status.componentEnergy(b, a) = pair;
    }
  }
  // Direct polarization shares by target are assigned after the symmetric permanent
  // matrix. The framework supplies the rest of each target's field. In bulk
  // close the roundoff residual on the target's own diagonal.
  for (std::size_t i = 0; !system.forceField.mutualPolarization() && i < size; ++i)
  {
    const auto a = sample.ids[i];
    const auto& row = sample.energy[i];
    auto& gg = status.componentEnergy(a, a);
    gg.directPolarizationTotal = size == 1 ? e.polarization : row.directPolarizationTotal;
    double remainder = gg.directPolarizationTotal;
    for (std::size_t j = 0; j < row.directPolarization.size(); ++j)
    {
      status.componentEnergy(a, sample.ids[j]).directPolarization = row.directPolarization[j];
      remainder -= row.directPolarization[j];
    }
    if (system.framework)
      status.frameworkComponentEnergy(0, a).directPolarization = remainder;
    else
      gg.directPolarization += remainder;
  }
  // The matrix includes the original pairs. Reduce link changes on the changed terms only.
  // Independent pair sums differ in erfc accuracy and reduction order even at zero conversion.
  if (devicePolymer && !system.polymerLinks.empty()) status.crossLinkEnergy.energy = devicePairs.polymerLinkCorrection();
  status.sumTotal();
  if (mobileLayout)
  {
    status.frameworkEnergy.energy = e.potentialEnergy() - status.totalEnergy.energy;
    status.totalEnergy += status.frameworkEnergy;
  }
}

void SpatialDecompositionForceEngine::downloadResidentState(System& system)
{
  if (!residentEnabled || !residentValid || residentHostCurrent) return;
  // the deferred thermostat factor belongs to the state
  resident.enqueueScale(residentPendingScale);
  residentPendingScale = {};
  resident.download(mobileLayout ? *mobileLayout : system, devicePairs, cellList);
  system.invalidateCellList();
  if (mobileLayout)
  {
    system.invalidateFrameworkCellList();
    exportMobileState(system, true);
    system.mobileFrameworkFieldEik.clear();
    if (system.thermobarostat)
    {
      // Fixed sites follow the cell at constant fractional coordinates. Reconstruct the unit cell
      // and its replicated bond moments only when host observables or a restart need them.
      auto& host = *system.framework;
      host.updateBondDipoleCell(system.simulationBox);
      const auto first = mobileLayout->moleculeData.back().atomIndex;
      for (std::size_t i = 0; i < host.numberOfFixedAtoms(); ++i)
        system.atomData[i].position = mobileLayout->atomData[first + i].position;
      if (host.numberOfFixedAtoms()) system.precomputeTotalRigidEnergy();
    }
  }
  residentHostCurrent = true;
}

void SpatialDecompositionForceEngine::step(std::size_t thread, System& system)
{
  WorkerTeam& workers = *team;
  const std::size_t threads = settings.numberOfThreads;
  const SimulationBox& box = system.simulationBox;
  std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  const bool timed = (thread == 0);
  std::chrono::steady_clock::time_point mark = std::chrono::steady_clock::now();
  auto lap = [&](std::chrono::duration<double>& bucket)
  {
    if (!timed) return;
    const std::chrono::steady_clock::time_point now = std::chrono::steady_clock::now();
    bucket += now - mark;
    mark = now;
  };

  // phase 0: refresh positions of the owned atoms, decide whether the lists must be rebuilt. A barostat step
  // scales the unwrapped positions with the cell: the displacement check follows that map (so a molecule that
  // has diffused many boxes from the origin does not rebuild every step) and spends the rest of the skin on
  // the contraction of a list-cutoff pair (an owned atom and a ghost image can approach when the box shrinks).
  // The box must stay large enough for the minimum-image lists. The mesh influence function depends on the
  // cell: thread 0 decides here whether it must be recomputed (a flag read by all threads after the barrier).
  const bool boxChanged = cellList.boxChanged(box);
  workers.phase(
      [&]
      {
        if (thread == 0 && boxChanged)
        {
          const double3 widths = box.perpendicularWidths();
          const double halfWidth = 0.5 * std::min({widths.x, widths.y, widths.z});
          if (cellList.listCutoff > halfWidth)
          {
            throw std::runtime_error(
                std::format("[Spatial decomposition]: the box shrank so that cutoff + skin ({:.3f} A) exceeds half "
                            "the smallest perpendicular width ({:.3f} A); use a smaller cutoff or 'VerletSkin'\n",
                            cellList.listCutoff, halfWidth));
          }
        }
        if (thread == 0)
        {
          influenceUpdateRequested =
              useMesh && !deviceMesh && pppm.influenceFunctionOutdated(box, system.forceField.EwaldAlpha) ? 1 : 0;
          if (influenceUpdateRequested != 0)
          {
            pppm.beginInfluenceFunction(box, system.forceField.EwaldAlpha, threads);
          }
        }
        bool request = cellList.numberOfBuilds == 0 || cellList.numberOfAtoms != atoms.size();
        if (!request) request = cellList.refreshPositionsAndCheck(thread, atoms, box);
        rebuildRequested[thread] = request ? 1 : 0;
      });

  // phase 0b (only after a cell change, NPT): the influence function G(m) over the half spectrum is expensive on
  // a fine mesh (~K^3 / 2 wave vectors with an exponential each), so its x-slabs are computed by all threads and
  // the single-ion sums are reduced by thread 0. Only thread 0 reads the reduced values later in the step.
  if (influenceUpdateRequested != 0)
  {
    lap(timing.rebuild);
    workers.phase([&] { pppm.computeInfluenceSlab(thread, threads); });
    // (not after a failure: the slabs were then skipped, or the flag is a stale one of an earlier step that phase 0
    // never reached, and there is nothing begun to finish; the team rethrows the failure once the step is done)
    if (thread == 0 && !workers.failed())
    {
      pppm.finishInfluenceFunction();
      ++timing.influenceUpdates;
    }
    lap(timing.influence);
  }

  bool rebuild = false;
  for (std::size_t t = 0; t < threads; ++t) rebuild = rebuild || (rebuildRequested[t] != 0);

  // phase 1 (only when needed): serial binning, then parallel list construction. With the device pairs, thread 0
  // lays out the device slots and starts the list build on the device instead.
  if (rebuild)
  {
    workers.phase(
        [&]
        {
          if (thread == 0)
          {
            cellList.updateCellGrid(box);
            binAtoms(system);
            ++timing.rebuilds;
            if (deviceKernel) devicePairs.beginBuild(cellList, box, threads);
          }
        });
    if (!deviceKernel)
    {
      workers.phase(
          [&]
          {
            cellList.buildLists(thread, box);
            if (fastKernel && usesClusterKernel()) buildClusterLists(thread);
          });
    }
  }
  lap(timing.rebuild);
  // phase 1b (device pairs): thread 0 waits for a new list on the device while every thread stages the wrapped
  // positions of its owned atoms for the device
  if (deviceKernel)
  {
    workers.phase(
        [&]
        {
          if (thread == 0 && rebuild) devicePairs.finishBuild();
          devicePairs.packPositions(thread, cellList.domains[thread].ownedAtoms, cellList, box);
        });
    lap(timing.pack);
  }

  // phase 2: gather the compact positions (owned atoms and shifted ghost images), short-range pairs of the owned
  // atoms and, with the mesh, charge spreading into the private sub-box buffer of the thread
  RunningEnergy& energy = threadEnergies[thread];
  workers.phase(
      [&]
      {
        if (deviceKernel)
        {
          // the device evaluates all pairs (and, when enabled, the mesh and the bonded terms) while the threads
          // continue with whatever stayed on the host
          if (thread == 0)
          {
            devicePairs.enqueue(box);
            // With the bonded terms on the device, the host gradients are free until scatter.
            // Overlap the short-range dipoles and their exclusions with the entire GPU chain.
            if (deviceBonded && hostDipolePairs && !system.forceField.useEwaldGuestPolarization)
            {
              for (auto& a : system.spanOfMoleculeDynamics()) a.gradient = {};
              energy += dipolePairs(system, threadStrain[0]);
            }
          }
        }
        else
        {
          cellList.gatherPositions(thread, box);
          pairPhase(thread, system, energy);
        }
        if (useMesh && !deviceMesh)
        {
          const CellList::DomainLists& domain = cellList.domains[thread];
          pppm.spread(thread, domain.ownedAtoms, cellList.x.data(), cellList.y.data(), cellList.z.data(),
                      cellList.charge.data(), cellList.scalingCoulomb.data());
        }
      });
  lap(timing.pairs);

  // phase 3: the owners collect the ghost forces of the other threads; with the mesh, assemble the charge mesh
  // from the sub-box buffers (parallel x-slabs)
  if (threads > 1 && (!deviceKernel || (useMesh && !deviceMesh)))
  {
    workers.phase(
        [&]
        {
          if (!deviceKernel) collectGhostForces(thread);
          if (useMesh && !deviceMesh) pppm.reduceMeshes(thread, threads);
        });
  }
  lap(timing.mesh);

  // phase 4: the bonded terms and the charge self / exclusion corrections, by molecule, in chunks from a shared
  // counter. They start from zeroed gradients (the pair + mesh gradients are added in phase 5) and need nothing
  // from the mesh, so with the mesh they run on the free threads while thread 0 drives the FFTs: forward
  // transform || bonded, influence function on all threads, backward transform || bonded (thread 0 joins the
  // remaining chunks after each transform).
  // With the device pairs, thread 0 collects the device results after its share of the bonded work (the wait
  // is idle time only when the device is slower than the mesh and bonded phases together).
  auto collectDeviceResults = [&]
  {
    if (!deviceKernel || thread != 0) return;
    const DeviceStep::Results results = devicePairs.wait();
    energy.moleculeMoleculeVDW += results.energyVDW;
    energy.moleculeMoleculeCharge += results.energyCharge;
    energy.polarization += results.polarization;
    energy.frameworkMoleculeVDW += results.frameworkVDW;
    energy.frameworkMoleculeCharge += results.frameworkCharge;
    if (virialRequested) threadStrain[0] += results.pairStrain;
    if (deviceMesh)
    {
      reciprocalEnergy = results.reciprocalEnergy;
      deviceReciprocalStrain = results.reciprocalStrain;
      deviceSingleIonSum = results.singleIonSum;
      deviceSingleIonStrain = results.singleIonStrain;
    }
    if (deviceBonded)
    {
      energy.ewald_self += results.bonded.self;
      energy.ewald_exclusion += results.bonded.exclusion;
      energy.bond += results.bonded.bond;
      energy.bend += results.bonded.bend;
      energy.torsion += results.bonded.torsion;
      energy.improperTorsion += results.bonded.improperTorsion;
      energy.intraVDW += results.bonded.intraVDW;
      energy.intraCoul += results.bonded.intraCoulomb;
      if (virialRequested)
      {
        threadStrain[0] += results.bonded.exclusionStrain;
        threadCorrection[0] += results.bonded.correction;
      }
    }
    if (devicePolymer)
    {
      addPolymerResults(energy, results.polymer);
      if (virialRequested)
      {
        threadStrain[0] += results.polymer.strain;
        threadCorrection[0] += results.polymer.correction;
      }
    }
    timing.deviceWait += results.waitTime;
  };
  if (useMesh && !deviceMesh)
  {
    workers.phase(
        [&]
        {
          if (thread == 0)
          {
            if (!meshDipoles.empty()) pppm.spreadDipoles(meshDipoles);
            pppm.forwardTransform(virialRequested && system.forceField.useEwaldGuestPolarization);
          }
          if (!deviceBonded)
          {
            bondedWork(system);
          }
          else if (virialRequested && (!hostDipolePairs || system.forceField.useEwaldGuestPolarization))
          {
            // the centers of mass of the virial correction of the mesh gradients (the scatter phase), which the
            // host bonded work stores when it runs
            std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
            for (std::size_t m = thread; m < system.moleculeData.size(); m += threads)
            {
              const Molecule& molecule = system.moleculeData[m];
              const auto com = virialCenter(system.forceField, atoms.subspan(molecule.atomIndex, molecule.numberOfAtoms));
              std::fill_n(atomCenterOfMass.data() + molecule.atomIndex, molecule.numberOfAtoms, com);
            }
          }
        });
    workers.phase([&] { pppm.applyInfluence(thread, threads, virialRequested); });
    workers.phase(
        [&]
        {
          if (thread == 0) reciprocalEnergy = pppm.backwardTransform(threads);
          if (!deviceBonded) bondedWork(system);
          collectDeviceResults();
        });
  }
  else
  {
    workers.phase(
        [&]
        {
          if (!deviceBonded) bondedWork(system);
          collectDeviceResults();
        });
  }
  lap(timing.bonded);

  // phase 5: mesh gradients of the owned atoms, then add the pair + mesh gradients into the system
  workers.phase(
      [&]
      {
        scatterPhase(thread, system);
        for (std::size_t i = thread; i < meshDipoles.size(); i += threads)
          dipoleGradients[i] = deviceMesh ? devicePairs.particleMesh().dipoleGradient(i)
                                          : pppm.interpolateDipole(meshDipoles[i]);
      });
  lap(timing.mesh);
}

void SpatialDecompositionForceEngine::prepareKernel(const System& system)
{
  const ForceField& forceField = system.forceField;
  std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  numberOfPseudoAtomTypes = forceField.pseudoAtoms.size();

  // The specialised kernel covers plain 12-6 Lennard-Jones (truncated, shifted, or switched) between all
  // pseudo-atom types present, fully coupled atoms (no lambda scaling), and Ewald or no electrostatics.
  std::vector<std::uint8_t> present(numberOfPseudoAtomTypes, 0);
  bool unitScaling = true;
  auto markType = [&](std::uint16_t type)
  {
    const std::size_t index = static_cast<std::size_t>(type);
    if (index < present.size()) present[index] = 1;
  };
  for (const Atom& atom : atoms)
  {
    markType(atom.type);
    if (atom.scalingVDW != 1.0 || atom.scalingCoulomb != 1.0) unitScaling = false;
  }
  // types of every component (including one that has no molecules yet): a later insertion must not discover a
  // switched or non-Lennard-Jones pair that was ignored here because no atom of that type was present
  for (const Component& component : system.components)
  {
    for (const Atom& atom : component.atoms) markType(atom.type);
    if (component.hasFractionalMolecule) unitScaling = false;
  }
  // The switched Lennard-Jones forms (ForceField::TruncationMethod Switched / ForceSwitched) are covered as
  // well: the mode is global, with one switching distance per cutoff. The per-pair table keeps
  // epsilon and sigma. The force switch adds a constant to the energy below the switching distance, carried in
  // the 'shift' slot.
  bool lennardJonesOnly = true;
  std::optional<std::uint32_t> switchMode{};
  std::optional<double> switchDistance{}, frameworkDistance{};
  // The default switching distance is derived from each cutoff separately.
  // Both the ordinary table and the 1-4 table have to use those same intervals.
  const auto acceptsSwitch = [&](std::size_t a, std::size_t b, const VDWParameters& parameters, std::uint32_t mode)
  {
    if (switchMode && *switchMode != mode) return false;
    switchMode = mode;
    if (mode == 0u) return true;
    const auto rc = mobileLayout ? forceField.cutOffVDW(a, b) : forceField.cutOffMoleculeVDW;
    auto& distance = rc == forceField.cutOffMoleculeVDW ? switchDistance : frameworkDistance;
    if (parameters.parameters2.x != rc || (distance && *distance != parameters.parameters2.y)) return false;
    distance = parameters.parameters2.y;
    return true;
  };
  lennardJones.assign(numberOfPseudoAtomTypes * numberOfPseudoAtomTypes, LennardJonesPair{});
  for (std::size_t a = 0; a < numberOfPseudoAtomTypes; ++a)
  {
    for (std::size_t b = 0; b < numberOfPseudoAtomTypes; ++b)
    {
      const VDWParameters& parameters = forceField(a, b);
      LennardJonesPair& pair = lennardJones[a * numberOfPseudoAtomTypes + b];
      const std::uint32_t mode = parameters.type == VDWParameters::Type::LennardJones               ? 0u
                                 : parameters.type == VDWParameters::Type::LennardJonesSwitched      ? 1u
                                 : parameters.type == VDWParameters::Type::LennardJonesForceSwitched ? 2u
                                                                                                     : 3u;
      if (mode < 3u)
      {
        // (a pair of no sigma is no interaction: the entry of 'None', zero strength at unit sigma. A zero
        // inverse sigma would make the kernels evaluate 0 * (inf - inf), and 1 / 0 in the sigma^6 tables.
        // A pair of no strength is the same entry: the single-precision kernels have no test on the strength and
        // multiply it with (sigma^2 / r^2)^6 at the clamp distance of an overlap, which is beyond a float for a
        // large sigma, and nought times infinity is not a number. Nothing repels the sites of such a pair, so
        // they do come that close.)
        const bool interacts = parameters.parameters.y > 0.0 && parameters.parameters.x != 0.0;
        pair.epsilon4 = interacts ? 4.0 * parameters.parameters.x : 0.0;
        pair.inverseSigma2 = interacts ? 1.0 / (parameters.parameters.y * parameters.parameters.y) : 1.0;
        pair.shift = interacts ? parameters.shift : 0.0;
        if (mode == 2u && interacts)
        {
          // the constant energy offset below the switching distance (potentialVDW: switchedLennardJones)
          const double rc = parameters.parameters2.x;
          const double invRc3 = 1.0 / (rc * rc * rc);
          const double invRs3 = invRc3 / parameters.parameters2.z;
          const double sigma2 = parameters.parameters.y * parameters.parameters.y;
          const double sigma6 = sigma2 * sigma2 * sigma2;
          pair.shift = pair.epsilon4 * sigma6 * (sigma6 * invRc3 * invRc3 * invRs3 * invRs3 - invRc3 * invRs3);
        }
        if (!present[a] || !present[b]) continue;
        if (!acceptsSwitch(a, b, parameters, mode)) lennardJonesOnly = false;
      }
      else if (parameters.type == VDWParameters::Type::None)
      {
        pair = LennardJonesPair{};
      }
      else if (present[a] && present[b])
      {
        lennardJonesOnly = false;
      }
    }
  }
  // The device bonded kernel and the polymer overlay apply this one switching to the scaled 1-4 pairs too, whose
  // parameters come from the 1-4 table: its Lennard-Jones entries of the present types take part in the decision.
  // (The reader converts both tables to one truncation method, so they agree; but when no regular pair of the present
  // types is Lennard-Jones, for instance all 'None' with explicit 1-4 parameters, the mode defaulted to unswitched
  // and the switched 1-4 pairs went unswitched on the device.) A disagreement is refused on the device below; the
  // host evaluates every 1-4 pair with its own parameters.
  pair14SwitchingDisagrees = false;
  if (forceField.hasPair14Parameters())
  {
    for (std::size_t a = 0; a < numberOfPseudoAtomTypes; ++a)
    {
      for (std::size_t b = 0; b < numberOfPseudoAtomTypes; ++b)
      {
        if (!present[a] || !present[b]) continue;
        const VDWParameters& parameters = forceField.pair14(a, b);
        const std::uint32_t mode = parameters.type == VDWParameters::Type::LennardJones               ? 0u
                                   : parameters.type == VDWParameters::Type::LennardJonesSwitched      ? 1u
                                   : parameters.type == VDWParameters::Type::LennardJonesForceSwitched ? 2u
                                                                                                       : 3u;
        if (mode == 3u) continue;  // no interaction, or a form the bonded topology leaves to the host
        if (!acceptsSwitch(a, b, parameters, mode)) pair14SwitchingDisagrees = true;
      }
    }
  }
  lennardJonesSwitching = LennardJonesSwitching::make(switchMode.value_or(0u), switchDistance.value_or(0.0),
                                                      forceField.cutOffMoleculeVDW);

  fastCoulomb = false;
  if (forceField.useCharge)
  {
    if (forceField.chargeMethod == ForceField::ChargeMethod::Ewald)
    {
      if (!ewaldTable.matches(forceField.EwaldAlpha, forceField.cutOffCoulomb))
      {
        ewaldTable.build(forceField.EwaldAlpha, forceField.cutOffCoulomb);
      }
      // (the device kernel evaluates erfc itself and reads no table: the cap of the table, 47.88 A, is no limit
      // for it, and a charged box wider than twice that was refused on the device for no reason)
      if (ewaldTable.spans(forceField.cutOffCoulomb) || deviceKernel)
      {
        fastCoulomb = true;
      }
      else
      {
        lennardJonesOnly = false;  // cutoff beyond the table cap: the generic kernel handles the tail exactly
      }
    }
    else
    {
      lennardJonesOnly = false;  // the real-space shifted schemes go through the generic kernel
    }
  }
  fastKernel = lennardJonesOnly && unitScaling;

  if (fastKernel && deviceKernel)
  {
    devicePairs.setParameters(lennardJones, numberOfPseudoAtomTypes, forceField.useCharge && fastCoulomb,
                              forceField.cutOffMoleculeVDW, forceField.cutOffCoulomb, Units::CoulombicConversionFactor,
                              forceField.EwaldAlpha, settings.verletSkin, settings.pruneSkin,
                              mobileLayout ? forceField.cutOffFrameworkVDW : forceField.cutOffMoleculeVDW);
    devicePairs.setSwitching(lennardJonesSwitching, frameworkDistance.value_or(lennardJonesSwitching.distance));
    devicePairs.setEwaldAlpha(forceField.EwaldAlpha);
    // the exclusion table goes up once, before the next build (preparePairListExclusions), rather than on every
    // call (the automatic cutoffs change at every step of a barostat run)
    pairExclusionsOutdated = true;
  }
  else if (fastKernel && usesClusterKernel())
  {
    const bool charge = forceField.useCharge && fastCoulomb;
    const EwaldRealSpaceTable* table = charge ? &ewaldTable : nullptr;
    if (mixedPrecision())
    {
      clusterKernelMixed.setParameters(lennardJones, numberOfPseudoAtomTypes, charge, forceField.cutOffMoleculeVDW,
                                       forceField.cutOffCoulomb, Units::CoulombicConversionFactor, table,
                                       forceField.EwaldAlpha, settings.verletSkin, settings.pruneSkin);
      clusterKernelMixed.setSwitching(lennardJonesSwitching);
    }
    else
    {
      clusterKernelDouble.setParameters(lennardJones, numberOfPseudoAtomTypes, charge, forceField.cutOffMoleculeVDW,
                                        forceField.cutOffCoulomb, Units::CoulombicConversionFactor, table,
                                        forceField.EwaldAlpha, settings.verletSkin, settings.pruneSkin);
      clusterKernelDouble.setSwitching(lennardJonesSwitching);
    }
  }
  prepared = parametersOf(forceField);

  if (deviceKernel && !fastKernel)
  {
    throw std::runtime_error(
        "[Spatial decomposition]: the device pair kernel covers plain Lennard-Jones (truncated, shifted, or "
        "switched) between fully coupled atoms with Ewald or no electrostatics; use 'PairDevice' : 'CPU' for this "
        "system\n");
  }
  // (only where the device evaluates the 1-4 pairs: with the bonded work on the host every 1-4 pair has its own
  // parameters, and the device pair kernel was refused for a disagreement it never saw. 'initialize' decides on
  // the device bonded work after this and keeps it on the host in that case; here it is a change of the cut-offs
  // of a running engine.)
  if (deviceKernel && deviceBonded && pair14SwitchingDisagrees)
  {
    throw std::runtime_error(
        "[Spatial decomposition]: the 1-4 van der Waals pairs are switched differently from the regular pairs (mode, "
        "switching distance or cutoff), and the device kernels apply one switching to both; use 'PairDevice' : 'CPU' "
        "for this system\n");
  }
}

void SpatialDecompositionForceEngine::buildClusterLists(std::size_t thread)
{
  const CellList::DomainLists& domain = cellList.domains[thread];
  if (mixedPrecision())
  {
    clusterKernelMixed.buildLists(thread, domain);
  }
  else
  {
    clusterKernelDouble.buildLists(thread, domain);
  }
}

void SpatialDecompositionForceEngine::pairPhase(std::size_t thread, const System& system, RunningEnergy& energy)
{
  if (!fastKernel)
  {
    pairLoop<false>(thread, system, energy);
  }
  else if (usesClusterKernel())
  {
    clusterPairLoop(thread, energy);
  }
  else
  {
    pairLoop<true>(thread, system, energy);
  }
}

void SpatialDecompositionForceEngine::clusterPairLoop(std::size_t thread, RunningEnergy& energy)
{
  const CellList::DomainLists& domain = cellList.domains[thread];
  const std::size_t owned = domain.ownedAtoms.size();
  const bool withVirial = virialRequested;
  double energyVDW = 0.0;
  double energyCharge = 0.0;
  double3x3 strain{};
  std::vector<LocalForce>& forces = localForce[thread];

  if (mixedPrecision())
  {
    forces.assign(clusterKernelMixed.paddedLocalAtoms(thread), LocalForce{});
    clusterKernelMixed.refreshPositions(thread, domain);
    clusterKernelMixed.pruneIfNeeded(thread, domain);
    clusterKernelMixed.compute(thread, forces.data(), withVirial, energyVDW, energyCharge, strain);
  }
  else
  {
    forces.assign(clusterKernelDouble.paddedLocalAtoms(thread), LocalForce{});
    clusterKernelDouble.refreshPositions(thread, domain);
    clusterKernelDouble.pruneIfNeeded(thread, domain);
    clusterKernelDouble.compute(thread, forces.data(), withVirial, energyVDW, energyCharge, strain);
  }

  // owned forces into the shared arrays (this thread is the only writer of its atoms), plus this thread's own
  // images (an owned atom seen through a periodic shift)
  const LocalForce* force = forces.data();
  for (std::size_t k = 0; k < owned; ++k)
  {
    const std::uint32_t i = domain.ownedAtoms[k];
    fx[i] = force[k].x;
    fy[i] = force[k].y;
    fz[i] = force[k].z;
  }
  if (domain.imagesByOwner.size() > thread)
  {
    for (const std::uint32_t slot : domain.imagesByOwner[thread])
    {
      const std::uint32_t i = domain.imageAtom[slot];
      const LocalForce& f = force[owned + slot];
      fx[i] += f.x;
      fy[i] += f.y;
      fz[i] += f.z;
    }
  }

  energy.moleculeMoleculeVDW += energyVDW;
  energy.moleculeMoleculeCharge += energyCharge;
  if (withVirial) threadStrain[thread] += strain;
}

template <bool Fast>
void SpatialDecompositionForceEngine::pairLoop(std::size_t thread, const System& system, RunningEnergy& energy)
{
  const ForceField& forceField = system.forceField;
  const CellList::DomainLists& domain = cellList.domains[thread];
  const bool useCharge = forceField.useCharge;
  const double cutOffVDWSquared = forceField.cutOffMoleculeVDW * forceField.cutOffMoleculeVDW;
  const double cutOffChargeSquared = forceField.cutOffCoulomb * forceField.cutOffCoulomb;
  const double coulombFactor = Units::CoulombicConversionFactor;

  const std::size_t owned = domain.ownedAtoms.size();
  const std::size_t local = domain.numberOfLocalAtoms();
  const LocalAtom* positions = domain.positions.data();
  const std::uint16_t* type = domain.localType.data();
  const double* scalingVDW = domain.localScalingVDW.data();
  const double* scalingCoulomb = domain.localScalingCoulomb.data();
  const std::uint32_t* neighbourStart = domain.neighbourStart.data();
  const std::uint32_t* neighbourList = domain.neighbourList.data();
  const LennardJonesPair* lj = lennardJones.data();
  const LennardJonesSwitching& switching = lennardJonesSwitching;
  const std::size_t numberOfTypes = numberOfPseudoAtomTypes;
  const EwaldRealSpaceTable& table = ewaldTable;

  std::vector<LocalForce>& forces = localForce[thread];
  forces.assign(local, LocalForce{});
  LocalForce* force = forces.data();

  const bool withVirial = virialRequested;
  double sxx = 0.0, syx = 0.0, szx = 0.0, sxy = 0.0, syy = 0.0, szy = 0.0, sxz = 0.0, syz = 0.0, szz = 0.0;
  double energyVDW = 0.0;
  double energyCharge = 0.0;

  for (std::size_t k = 0; k < owned; ++k)
  {
    const LocalAtom& atomI = positions[k];
    const double xi = atomI.x;
    const double yi = atomI.y;
    const double zi = atomI.z;
    const double chargeI = atomI.charge;
    const std::size_t typeI = type[k];
    const LennardJonesPair* ljRow = lj + typeI * numberOfTypes;
    const double scalingVDWI = scalingVDW[k];
    const double scalingCoulombI = scalingCoulomb[k];
    double fxi = 0.0, fyi = 0.0, fzi = 0.0;

    const std::uint32_t begin = neighbourStart[k];
    const std::uint32_t end = neighbourStart[k + 1];
    for (std::uint32_t n = begin; n < end; ++n)
    {
      const std::uint32_t j = neighbourList[n];
      const LocalAtom& atomJ = positions[j];
      const double dx = xi - atomJ.x;
      const double dy = yi - atomJ.y;
      const double dz = zi - atomJ.z;
      const double rr = dx * dx + dy * dy + dz * dz;
      // The separation the fast forms below divide by, held off zero as the general forms hold it (potentialVDW,
      // and potentialCoulomb, which holds r at 1e-10): two interacting atoms on one point gave 1 / 0 here, an
      // energy of infinity - infinity and a force of infinity * 0, neither of which is a number. Held, the energy
      // is large and finite and the force, which has no direction at zero separation, is zero.
      const double rrHeld = std::max(rr, 1.0e-20);

      // pair energy and gradient factor (dU/dr / r)
      double factor = 0.0;
      bool interacting = false;
      if (rr < cutOffVDWSquared)
      {
        if constexpr (Fast)
        {
          const LennardJonesPair& p = ljRow[type[j]];
          // a pair of no van der Waals strength (Type None, zero epsilon: zero shift) contributes nothing, as in
          // potentialVDW; skipping it keeps coincident sites (polar hydrogens, virtual sites, rr = 0) away from
          // 0 * (inf - inf)
          if (p.epsilon4 != 0.0)
          {
            const double s2 = rrHeld * p.inverseSigma2;
            const double s6 = s2 * s2 * s2;
            const double rri3 = 1.0 / s6;
            const double rri6 = rri3 * rri3;
            double u = p.epsilon4 * (rri6 - rri3);
            double f = 12.0 * p.epsilon4 * rri3 * (0.5 - rri3) / rrHeld;
            if (switching.mode != 0 && rr > switching.distanceSquared) [[unlikely]]
            {
              applyLennardJonesSwitch(switching, p.epsilon4, rr * rr * rr / s6, rr, u, f);
              energyVDW += u;
            }
            else
            {
              energyVDW += u - p.shift;
            }
            factor += f;
          }
        }
        else
        {
          const Potentials::PairDerivatives<1> factors =
              Potentials::potentialVDW<1>(forceField, scalingVDWI, scalingVDW[j], rr, typeI, type[j]);
          energyVDW += factors.energy;
          factor += factors.firstDerivativeFactor;
        }
        interacting = true;
      }
      if (useCharge && rr < cutOffChargeSquared)
      {
        const double chargeProduct = chargeI * atomJ.charge;
        if (chargeProduct != 0.0)
        {
          if constexpr (Fast)
          {
            double u, dudrr;
            table.evaluate(rrHeld, u, dudrr);
            const double prefactor = coulombFactor * chargeProduct;
            energyCharge += prefactor * u;
            factor += 2.0 * prefactor * dudrr;
          }
          else if (scalingCoulombI * scalingCoulomb[j] != 0.0)
          {
            // a Coulomb-decoupled pair (fractional molecule at lambda <= 0.5) contributes neither energy nor
            // force; skipping it keeps soft-core overlaps away from the 1/r singularity of the non-Ewald methods
            const double r = std::sqrt(rr);
            const Potentials::PairDerivatives<1> factors = Potentials::potentialCoulomb<1>(
                forceField, scalingCoulombI, scalingCoulomb[j], r, chargeI, atomJ.charge);
            energyCharge += factors.energy;
            factor += factors.firstDerivativeFactor;
          }
          interacting = true;
        }
      }
      if (!interacting) continue;

      const double gx = factor * dx;
      const double gy = factor * dy;
      const double gz = factor * dz;
      fxi += gx;
      fyi += gy;
      fzi += gz;
      LocalForce& fj = force[j];
      fj.x -= gx;
      fj.y -= gy;
      fj.z -= gz;
      if (withVirial)
      {
        sxx += gx * dx;
        syx += gy * dx;
        szx += gz * dx;
        sxy += gx * dy;
        syy += gy * dy;
        szy += gz * dy;
        sxz += gx * dz;
        syz += gy * dz;
        szz += gz * dz;
      }
    }
    force[k].x += fxi;
    force[k].y += fyi;
    force[k].z += fzi;
  }

  // owned forces into the shared arrays (this thread is the only writer of its atoms), plus this thread's own
  // images (an owned atom seen through a periodic shift)
  for (std::size_t k = 0; k < owned; ++k)
  {
    const std::uint32_t i = domain.ownedAtoms[k];
    fx[i] = force[k].x;
    fy[i] = force[k].y;
    fz[i] = force[k].z;
  }
  if (domain.imagesByOwner.size() > thread)
  {
    for (const std::uint32_t slot : domain.imagesByOwner[thread])
    {
      const std::uint32_t i = domain.imageAtom[slot];
      const LocalForce& f = force[owned + slot];
      fx[i] += f.x;
      fy[i] += f.y;
      fz[i] += f.z;
    }
  }

  energy.moleculeMoleculeVDW += energyVDW;
  energy.moleculeMoleculeCharge += energyCharge;
  if (withVirial)
  {
    double3x3& strain = threadStrain[thread];
    strain.ax += sxx;
    strain.bx += syx;
    strain.cx += szx;
    strain.ay += sxy;
    strain.by += syy;
    strain.cy += szy;
    strain.az += sxz;
    strain.bz += syz;
    strain.cz += szz;
  }
}

void SpatialDecompositionForceEngine::collectGhostForces(std::size_t thread)
{
  const std::size_t threads = settings.numberOfThreads;
  for (std::size_t t = 0; t < threads; ++t)
  {
    if (t == thread) continue;
    const CellList::DomainLists& other = cellList.domains[t];
    if (other.imagesByOwner.size() <= thread) continue;
    const std::size_t ownedByOther = other.ownedAtoms.size();
    const LocalForce* force = localForce[t].data();
    for (const std::uint32_t slot : other.imagesByOwner[thread])
    {
      const std::uint32_t j = other.imageAtom[slot];
      const LocalForce& f = force[ownedByOther + slot];
      fx[j] += f.x;
      fy[j] += f.y;
      fz[j] += f.z;
    }
  }
}

namespace
{
inline void addOuterProduct(double3x3& tensor, const double3& arm, const double3& gradient)
{
  tensor.ax += arm.x * gradient.x;
  tensor.ay += arm.x * gradient.y;
  tensor.az += arm.x * gradient.z;
  tensor.bx += arm.y * gradient.x;
  tensor.by += arm.y * gradient.y;
  tensor.bz += arm.y * gradient.z;
  tensor.cx += arm.z * gradient.x;
  tensor.cy += arm.z * gradient.y;
  tensor.cz += arm.z * gradient.z;
}

/// The scaled (1-4) pairs of one molecule with the intramolecular pair model (Potentials::intraMolecularVDW /
/// intraMolecularCoulomb at the pair's scaling). The cell lists leave these pairs out together with the excluded
/// ones; every other pair of the molecule is evaluated by the pair kernels like a pair of two molecules.
void addScaledPairGradient(RunningEnergy& energy, double3x3& strain, const ForceField& forceField,
                           const SimulationBox& box, const IntraMolecularExclusions& exclusions,
                           std::span<const Atom> atoms, std::span<AtomDynamics> dynamics)
{
  for (const IntraMolecularExclusions::ScaledPair& pair : exclusions.scaledPairs)
  {
    const Atom& atomA = atoms[pair.atomA];
    const Atom& atomB = atoms[pair.atomB];
    const double3 dr = box.applyPeriodicBoundaryConditions(atomA.position - atomB.position);
    const double rr = double3::dot(dr, dr);

    double factor = 0.0;
    const Potentials::PairDerivatives<1> vdw =
        Potentials::intraMolecularVDW<1>(forceField, pair.scalingVDW, rr, static_cast<std::size_t>(atomA.type),
                                         static_cast<std::size_t>(atomB.type), pair.pair14);
    energy.intraVDW += vdw.energy;
    factor += vdw.firstDerivativeFactor;
    if (forceField.useCharge)
    {
      const Potentials::PairDerivatives<1> coulomb =
          Potentials::intraMolecularCoulomb<1>(forceField, pair.scalingCoulomb, atomA.scalingCoulomb,
                                               atomB.scalingCoulomb, std::sqrt(rr), atomA.charge, atomB.charge);
      energy.intraCoul += coulomb.energy;
      factor += coulomb.firstDerivativeFactor;
    }
    if (factor == 0.0) continue;
    const double3 gradient = factor * dr;
    dynamics[pair.atomA].gradient += gradient;
    dynamics[pair.atomB].gradient -= gradient;
    // a pair of a molecule reaching past half the box interacts through another image of B: the part of its
    // virial the centre-of-mass correction does not cancel, (dr - (r_A - r_B)) (x) g_A, as
    // System::computeMolecularPressure (it was left out)
    addOuterProduct(strain, dr - (atomA.position - atomB.position), gradient);
  }
}
}  // namespace

void SpatialDecompositionForceEngine::bondedWork(System& system)
{
  // every unit is taken by exactly one thread per step; its sums go to the unit's own slots
  WorkerTeam& workers = *team;
  const std::size_t units = bondedUnits.size();
  for (std::size_t u = workers.claimWork(1); u < units; u = workers.claimWork(1))
  {
    const BondedUnit& unit = bondedUnits[u];
    switch (unit.kind)
    {
      case BondedUnit::Kind::Molecules:
        bondedMoleculesUnit(system, unit, u);
        break;
      case BondedUnit::Kind::Atoms:
        bondedAtomsUnit(system, unit, u);
        break;
      case BondedUnit::Kind::Terms:
        bondedTermsUnit(system, unit, u);
        break;
    }
  }
}

// A run of whole molecules (the split molecules inside the run are left to their own units).
void SpatialDecompositionForceEngine::bondedMoleculesUnit(System& system, const BondedUnit& unit, std::size_t index)
{
  const ForceField& forceField = system.forceField;
  const SimulationBox& box = system.simulationBox;
  std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
  const bool withVirial = virialRequested;

  RunningEnergy energy{};
  double3x3 strain{};
  double3x3 correction{};
  for (std::size_t m = unit.begin; m < unit.end; ++m)
  {
    const Molecule& molecule = system.moleculeData[m];
    if (atomSplit[molecule.atomIndex] != notSplit) continue;
    const Component& component = system.components[molecule.componentId];
    std::span<const Atom> moleculeAtoms = atoms.subspan(molecule.atomIndex, molecule.numberOfAtoms);
    std::span<AtomDynamics> moleculeDynamics = dynamics.subspan(molecule.atomIndex, molecule.numberOfAtoms);

    // the gradients of the system are assembled here first (the pair + mesh gradients are added in the
    // scatter phase, after this work is complete)
    for (AtomDynamics& atomDynamics : moleculeDynamics) atomDynamics.gradient = double3(0.0, 0.0, 0.0);

    Interactions::addChargeSelfEnergy(energy, forceField, moleculeAtoms);
    Interactions::addIntraMolecularChargeExclusionGradient(energy, forceField, box, system.components, moleculeAtoms,
                                                           moleculeDynamics, withVirial ? &strain : nullptr);

    if (withVirial)
    {
      // atomic-to-molecular virial correction of the non-bonded gradients about the mass-weighted center of
      // mass: the exclusion part here, the pair + mesh part in the scatter phase (which reads the center of
      // mass stored per atom); the bonded gradients added below cancel in the molecular virial
      const auto com = virialCenter(forceField, moleculeAtoms);
      for (std::size_t k = 0; k < moleculeAtoms.size(); ++k)
      {
        atomCenterOfMass[molecule.atomIndex + k] = com;
        addOuterProduct(correction, moleculeAtoms[k].position - com, moleculeDynamics[k].gradient);
      }
    }

    // the bonded terms and the scaled pairs (the non-excluded, unscaled pairs of the molecule are in the cell
    // lists and evaluated by the pair kernels with the molecule-molecule pairs)
    energy += component.intraMolecularPotentials.computeInternalBondedGradient(box, moleculeAtoms, moleculeDynamics);
    addScaledPairGradient(energy, strain, forceField, box, component.intraMolecularPotentials.exclusions,
                          moleculeAtoms, moleculeDynamics);
  }
  unitEnergies[index] = energy;
  unitStrain[index] = strain;
  unitCorrection[index] = correction;
}

// A range of atoms of a split molecule: the gradients of these atoms start from zero here, with the exclusion
// corrections of the atom with its excluded partners (both directions, so that each atom's gradient is complete
// without touching the partner's; the energy and strain once per pair). The virial correction of the exclusion
// gradients about the center of mass is left as sum r (x) g and sum g (the center of mass of the molecule is
// known after all its atom units are done); the mass-weighted position sum and the mass of the range go with it.
void SpatialDecompositionForceEngine::bondedAtomsUnit(System& system, const BondedUnit& unit, std::size_t index)
{
  const ForceField& forceField = system.forceField;
  const Molecule& molecule = system.moleculeData[unit.molecule];
  const IntraMolecularExclusions& exclusions =
      system.components[molecule.componentId].intraMolecularPotentials.exclusions;
  std::span<const Atom> moleculeAtoms = system.spanOfMoleculeAtoms().subspan(molecule.atomIndex, molecule.numberOfAtoms);
  std::span<AtomDynamics> moleculeDynamics =
      system.spanOfMoleculeDynamics().subspan(molecule.atomIndex, molecule.numberOfAtoms);
  const bool withVirial = virialRequested;
  const bool corrections =
      forceField.useCharge && (forceField.usesEwaldFourier() || forceField.usesRealSpaceChargeCorrections());

  RunningEnergy energy{};
  double3x3 strain{};
  double3x3 exclusionOuter{};
  double3 exclusionGradient{};
  double3 massPosition{};
  double totalMass = 0.0;
  Interactions::addChargeSelfEnergy(energy, forceField, moleculeAtoms.subspan(unit.begin, unit.end - unit.begin));
  for (std::size_t a = unit.begin; a < unit.end; ++a)
  {
    const Atom& atomA = moleculeAtoms[a];
    double3 gradient{};
    if (corrections)
    {
      for (const std::uint32_t b : exclusions.partnersOf(a))
      {
        const Atom& atomB = moleculeAtoms[b];
        // the separation of the two atoms in the molecule (positions are stored unwrapped per molecule), not the
        // minimum image: as the device kernel and the exclusion of the Monte Carlo energies
        const double3 dr = atomA.position - atomB.position;
        const Interactions::ChargeExclusionPairTerm term =
            Interactions::chargeExclusionPairTerm(forceField, atomA, atomB, double3::dot(dr, dr));
        if (!term.active) continue;
        const double3 f = term.firstDerivativeFactor * dr;
        gradient += f;
        if (b > a)
        {
          energy.ewald_exclusion += term.energy;
          energy.addDudlambdaEwald(atomA.groupId, atomB.groupId, atomA.scalingCoulomb, atomB.scalingCoulomb,
                                   term.dUdlambda);
          if (withVirial) addOuterProduct(strain, dr, f);
        }
      }
    }
    moleculeDynamics[a].gradient = gradient;
    if (withVirial)
    {
      const double mass = forceField.pseudoAtoms[static_cast<std::size_t>(atomA.type)].mass;
      massPosition += mass * atomA.position;
      totalMass += mass;
      addOuterProduct(exclusionOuter, atomA.position, gradient);
      exclusionGradient += gradient;
    }
  }
  unitEnergies[index] = energy;
  unitStrain[index] = strain;
  unitCorrection[index] = double3x3{};
  unitExclusionOuter[index] = exclusionOuter;
  unitExclusionGradient[index] = exclusionGradient;
  unitMassPosition[index] = massPosition;
  unitMass[index] = totalMass;
}

// A range of terms of one kind of a split molecule: the energies, and the gradient on every atom of a term to the
// term's slots (gathered per atom in the scatter phase).
void SpatialDecompositionForceEngine::bondedTermsUnit(System& system, const BondedUnit& unit, std::size_t index)
{
  const ForceField& forceField = system.forceField;
  const SimulationBox& box = system.simulationBox;
  const Molecule& molecule = system.moleculeData[unit.molecule];
  const Potentials::IntraMolecularPotentials& potentials =
      system.components[molecule.componentId].intraMolecularPotentials;
  const SplitTermLayout& layout = splitLayouts[molecule.componentId];
  const SplitMolecule& split = splitMolecules[atomSplit[molecule.atomIndex]];
  std::span<const Atom> atoms = system.spanOfMoleculeAtoms().subspan(molecule.atomIndex, molecule.numberOfAtoms);
  double3* slots = termGradient.data() + split.slotBase + layout.kindOffset[unit.termKind];

  RunningEnergy energy{};
  auto store = [&](std::size_t slot, const auto& gradient)
  {
    for (std::size_t k = 0; k < gradient.size(); ++k) slots[slot + k] = gradient[k];
  };
  auto position = [&](std::size_t i) -> const double3& { return atoms[i].position; };
  double3x3 scaledPairStrain{};
  switch (unit.termKind)
  {
    case 0:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const BondPotential& term = potentials.bonds[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]));
        energy.bond += u;
        store(2 * i, gradient);
      }
      break;
    case 1:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const UreyBradleyPotential& term = potentials.ureyBradleys[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]));
        energy.ureyBradley += u;
        store(2 * i, gradient);
      }
      break;
    case 2:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const BendPotential& term = potentials.bends[i];
        auto [u, gradient, strain] = term.potentialEnergyGradientStrain(
            position(term.identifiers[0]), position(term.identifiers[1]), position(term.identifiers[2]));
        energy.bend += u;
        store(3 * i, gradient);
      }
      break;
    case 3:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const InversionBendPotential& term = potentials.inversionBends[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]),
                                               position(term.identifiers[2]), position(term.identifiers[3]));
        energy.inversionBend += u;
        store(4 * i, gradient);
      }
      break;
    case 4:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const OutOfPlaneBendPotential& term = potentials.outOfPlaneBends[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]),
                                               position(term.identifiers[2]), position(term.identifiers[3]));
        energy.outOfPlaneBend += u;
        store(4 * i, gradient);
      }
      break;
    case 5:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const TorsionPotential& term = potentials.torsions[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]),
                                               position(term.identifiers[2]), position(term.identifiers[3]));
        energy.torsion += u;
        store(4 * i, gradient);
      }
      break;
    case 6:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const TorsionPotential& term = potentials.improperTorsions[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]),
                                               position(term.identifiers[2]), position(term.identifiers[3]));
        energy.improperTorsion += u;
        store(4 * i, gradient);
      }
      break;
    case 7:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const BondBondPotential& term = potentials.bondBonds[i];
        auto [u, gradient, strain] = term.potentialEnergyGradientStrain(
            position(term.identifiers[0]), position(term.identifiers[1]), position(term.identifiers[2]));
        energy.bondBond += u;
        store(3 * i, gradient);
      }
      break;
    case 8:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const BondBendPotential& term = potentials.bondBends[i];
        auto [u, gradient, strain] = term.potentialEnergyGradientStrain(
            position(term.identifiers[0]), position(term.identifiers[1]), position(term.identifiers[2]));
        energy.bondBend += u;
        store(3 * i, gradient);
      }
      break;
    case 9:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const BondTorsionPotential& term = potentials.bondTorsions[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]),
                                               position(term.identifiers[2]), position(term.identifiers[3]));
        energy.bondTorsion += u;
        store(4 * i, gradient);
      }
      break;
    case 10:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const BendBendPotential& term = potentials.bendBends[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]),
                                               position(term.identifiers[2]), position(term.identifiers[3]));
        energy.bendBend += u;
        store(4 * i, gradient);
      }
      break;
    case 11:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const BendTorsionPotential& term = potentials.bendTorsions[i];
        auto [u, gradient, strain] =
            term.potentialEnergyGradientStrain(position(term.identifiers[0]), position(term.identifiers[1]),
                                               position(term.identifiers[2]), position(term.identifiers[3]));
        energy.bendTorsion += u;
        store(4 * i, gradient);
      }
      break;
    case cmapKind:
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const CMAPPotential& term = potentials.cmaps[i];
        auto [u, gradient, strain] = term.potentialEnergyGradientStrain(
            potentials.cmapMaps[term.mapIndex], position(term.identifiers[0]), position(term.identifiers[1]),
            position(term.identifiers[2]), position(term.identifiers[3]), position(term.identifiers[4]));
        energy.cmap += u;
        store(5 * i, gradient);
      }
      break;
    case scaledPairKind:
      // the scaled (1-4) pairs: see addScaledPairGradient
      for (std::size_t i = unit.begin; i < unit.end; ++i)
      {
        const IntraMolecularExclusions::ScaledPair& pair = potentials.exclusions.scaledPairs[i];
        const Atom& atomA = atoms[pair.atomA];
        const Atom& atomB = atoms[pair.atomB];
        const double3 dr = box.applyPeriodicBoundaryConditions(atomA.position - atomB.position);
        const double rr = double3::dot(dr, dr);
        double factor = 0.0;
        const Potentials::PairDerivatives<1> vdw =
            Potentials::intraMolecularVDW<1>(forceField, pair.scalingVDW, rr, static_cast<std::size_t>(atomA.type),
                                             static_cast<std::size_t>(atomB.type), pair.pair14);
        energy.intraVDW += vdw.energy;
        factor += vdw.firstDerivativeFactor;
        if (forceField.useCharge)
        {
          const Potentials::PairDerivatives<1> coulomb =
              Potentials::intraMolecularCoulomb<1>(forceField, pair.scalingCoulomb, atomA.scalingCoulomb,
                                                   atomB.scalingCoulomb, std::sqrt(rr), atomA.charge, atomB.charge);
          energy.intraCoul += coulomb.energy;
          factor += coulomb.firstDerivativeFactor;
        }
        const double3 gradient = factor * dr;
        slots[2 * i] = gradient;
        slots[2 * i + 1] = -gradient;
        // the image-shift part of the virial (see addScaledPairGradient)
        addOuterProduct(scaledPairStrain, dr - (atomA.position - atomB.position), gradient);
      }
      break;
    default:
      break;
  }
  unitEnergies[index] = energy;
  unitStrain[index] = scaledPairStrain;
  unitCorrection[index] = double3x3{};
}

void SpatialDecompositionForceEngine::prepareDipoles(const System& system)
{
  dipoles.clear();
  Interactions::BondDipoles::append(dipoles, system.components, system.spanOfMoleculeAtoms());
  const double3 size(deviceMesh ? devicePairs.particleMesh().meshSize() : pppm.meshSize());
  meshTransform = double3x3(size) * system.simulationBox.inverseCell;
  meshDipoles.resize(dipoles.size());
  dipoleGradients.resize(dipoles.size());
  for (std::size_t i = 0; i < dipoles.size(); ++i)
  {
    const auto& d = dipoles[i];
    const double3 r = double3::fract(system.simulationBox.inverseCell * d.position);
    if (nonFinite(r.x) || nonFinite(r.y) || nonFinite(r.z))
      throw std::runtime_error("[Spatial decomposition]: non-finite bond midpoint");
    meshDipoles[i] = {size * r, meshTransform * (d.scaling * d.moment)};
  }
  if (deviceMesh) devicePairs.particleMesh().setDipoles(meshDipoles);
}

RunningEnergy SpatialDecompositionForceEngine::dipolePairs(System& system, double3x3& strain)
{
  namespace BD = Interactions::BondDipoles;
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto dynamics = system.spanOfMoleculeDynamics();
  const auto& box = system.simulationBox;
  const auto& ff = system.forceField;
  // Only the overlapping host pair pass precedes the mesh and scatter phases.
  if (virialRequested && deviceBonded && !ff.useEwaldGuestPolarization)
    for (const Molecule& m : system.moleculeData)
    {
      const auto com = virialCenter(ff, atoms.subspan(m.atomIndex, m.numberOfAtoms));
      std::fill_n(atomCenterOfMass.data() + m.atomIndex, m.numberOfAtoms, com);
    }
  BD::MolecularVirial virial{strain, atomCenterOfMass};
  thread_local MCCellList cells;
  const bool local = atoms.size() >= 128 && MCCellList::wouldBeEnabled(box, ff.cutOffCoulomb);
  if (local) cells.build(atoms, box, ff.cutOffCoulomb);
  RunningEnergy energy = BD::real<false>(ff, box, {}, atoms, dipoles, atoms, dipoles, nullptr, nullptr,
                                         local ? &cells : nullptr, dynamics, nullptr, virialRequested ? &virial : nullptr);
  BD::corrections(energy, ff, system.components, atoms, dipoles, 1.0, nullptr, dynamics);
  if (ff.computePolarization && !ff.omitInterPolarization)
  {
    std::vector<double3> field(atoms.size());
    const double3x3 back = meshTransform.transpose();
    std::vector<PPPM::Dipole> probes;
    if (ff.useEwaldGuestPolarization)
    {
      probes.resize(atoms.size());
      for (std::size_t i = 0; i < atoms.size(); ++i)
      {
        probes[i].position = double3(pppm.meshSize()) * double3::fract(box.inverseCell * atoms[i].position);
        field[i] = -(back * pppm.interpolateDipole(probes[i]).moment);
      }
      Interactions::Polarization::permanentExclusions(ff, system.components, atoms, field);
    }
    energy.polarization = Interactions::Polarization::permanentGradient(ff, box, atoms, dynamics, {}, dipoles, {}, field, {},
                                                         virialRequested ? &virial : nullptr);
    if (ff.useEwaldGuestPolarization)
    {
      Interactions::Polarization::permanentExclusions(ff, system.components, atoms, field, {}, dynamics);
      // Differentiate the permanent potential at the probe, holding its Cartesian moment fixed.
      for (std::size_t i = 0; i < atoms.size(); ++i)
      {
        const double3 mu = Interactions::scaledPolarizability(ff, atoms[i]) * field[i];
        probes[i].moment = meshTransform * mu;
        const auto d = pppm.interpolateDipole(probes[i]);
        const auto g = back * d.position;
        dynamics[i].gradient += g;
        if (virialRequested)
        {
          addOuterProduct(strain, atomCenterOfMass[i] - atoms[i].position, g);
          addOuterProduct(strain, -mu, back * d.moment);
        }
      }
      // The adjoint solve supplies the reaction at every permanent charge and bond.
      pppm.solveInduced(probes, virialRequested);
      for (std::size_t i = 0; i < atoms.size(); ++i)
      {
        if (atoms[i].charge == 0.0) continue;
        const auto g = (atoms[i].scalingCoulomb * atoms[i].charge) * (back * pppm.interpolateDipole(probes[i]).moment);
        dynamics[i].gradient += g;
        if (virialRequested) addOuterProduct(strain, atomCenterOfMass[i] - atoms[i].position, g);
      }
      for (std::size_t i = 0; i < meshDipoles.size(); ++i)
      {
        const auto d = pppm.interpolateDipole(meshDipoles[i]);
        dipoleGradients[i].position += d.position;
        dipoleGradients[i].moment += d.moment;
      }
    }
  }
  return energy;
}

void SpatialDecompositionForceEngine::scatterDipoles(System& system, double3x3& strain)
{
  namespace BD = Interactions::BondDipoles;
  const auto atoms = system.spanOfMoleculeAtoms();
  const auto dynamics = system.spanOfMoleculeDynamics();
  const double3x3 back = meshTransform.transpose();
  for (std::size_t i = 0; i < dipoles.size(); ++i)
  {
    const auto& d = dipoles[i];
    const double3 g = back * dipoleGradients[i].position;
    const double3 h = d.scaling * (back * dipoleGradients[i].moment);
    BD::addCenterGradient(dynamics, d, g);
    BD::addMomentGradient(atoms, dynamics, d, h);
    if (virialRequested)
    {
      // Only the molecular center follows the strain. Undo the affine motion of the midpoint
      // and the change of mesh coordinates of a fixed Cartesian moment.
      addOuterProduct(strain, atomCenterOfMass[d.a] - d.position, g);
      addOuterProduct(strain, -d.moment, h);
    }
  }
}

void SpatialDecompositionForceEngine::scatterPhase(std::size_t thread, System& system)
{
  const CellList::DomainLists& domain = cellList.domains[thread];
  std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
  if (deviceKernel && deviceBonded)
  {
    // the device forces are the complete gradients (pairs, exclusions, bonded terms, the mesh when on the device)
    // and the device did their virial correction; a mesh on the host adds its gradients and their correction here
    const bool hostMesh = useMesh && !deviceMesh;
    if (hostMesh)
    {
      for (const std::uint32_t i : domain.ownedAtoms)
      {
        fx[i] = 0.0;
        fy[i] = 0.0;
        fz[i] = 0.0;
      }
      pppm.interpolate(domain.ownedAtoms, cellList.x.data(), cellList.y.data(), cellList.z.data(),
                       cellList.charge.data(), cellList.scalingCoulomb.data(), fx.data(), fy.data(), fz.data());
    }
    std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
    double3x3 correction{};
    for (const std::uint32_t i : domain.ownedAtoms)
    {
      const std::uint32_t original = cellList.sortedToOriginal[i];
      if (!hostDipolePairs || system.forceField.useEwaldGuestPolarization)
        dynamics[original].gradient = devicePairs.force(i);
      else
        dynamics[original].gradient += devicePairs.force(i);
      if (!hostMesh) continue;
      const double3 gradient(fx[i], fy[i], fz[i]);
      dynamics[original].gradient += gradient;
      if (virialRequested)
      {
        addOuterProduct(correction, atoms[original].position - atomCenterOfMass[original], gradient);
      }
    }
    threadCorrection[thread] += correction;
    return;
  }
  if (deviceKernel)
  {
    // the pair gradients of the owned atoms from the device (the mesh gradients are added below)
    for (const std::uint32_t i : domain.ownedAtoms)
    {
      const double3 gradient = devicePairs.force(i);
      fx[i] = gradient.x;
      fy[i] = gradient.y;
      fz[i] = gradient.z;
    }
  }
  if (useMesh && !deviceMesh)
  {
    pppm.interpolate(domain.ownedAtoms, cellList.x.data(), cellList.y.data(), cellList.z.data(), cellList.charge.data(),
                     cellList.scalingCoulomb.data(), fx.data(), fy.data(), fz.data());
  }
  std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  if (splitMolecules.empty())
  {
    if (virialRequested)
    {
      double3x3 correction{};
      for (const std::uint32_t i : domain.ownedAtoms)
      {
        const std::uint32_t original = cellList.sortedToOriginal[i];
        const double3 gradient(fx[i], fy[i], fz[i]);
        dynamics[original].gradient += gradient;
        addOuterProduct(correction, atoms[original].position - atomCenterOfMass[original], gradient);
      }
      threadCorrection[thread] += correction;
    }
    else
    {
      for (const std::uint32_t i : domain.ownedAtoms)
      {
        dynamics[cellList.sortedToOriginal[i]].gradient += double3(fx[i], fy[i], fz[i]);
      }
    }
    return;
  }

  // the centers of mass of the split molecules from their atom units (every thread for itself); thread 0
  // finishes the virial correction of their exclusion gradients
  std::span<double3> splitCenter =
      std::span<double3>(splitCenterOfMass).subspan(thread * splitMolecules.size(), splitMolecules.size());
  if (virialRequested)
  {
    double3x3 exclusionCorrection{};
    for (std::size_t s = 0; s < splitMolecules.size(); ++s)
    {
      const SplitMolecule& split = splitMolecules[s];
      double3 massPosition{};
      double mass = 0.0;
      for (std::uint32_t u = split.firstUnit; u < split.endUnit; ++u)
      {
        massPosition += unitMassPosition[u];
        mass += unitMass[u];
      }
      // (a massless molecule has no center of mass: its geometric center, as the molecules that are not split and
      // System::computeMolecularPressure; the origin made its molecular virial depend on where the molecule was)
      double3 com = double3(0.0, 0.0, 0.0);
      if (mass > 0.0)
      {
        com = massPosition / mass;
      }
      else
      {
        const Molecule& molecule = system.moleculeData[split.molecule];
        for (const Atom& atom : system.spanOfMoleculeAtoms().subspan(molecule.atomIndex, molecule.numberOfAtoms))
        {
          com += atom.position;
        }
        if (molecule.numberOfAtoms > 0) com = com / static_cast<double>(molecule.numberOfAtoms);
      }
      splitCenter[s] = com;
      if (thread == 0)
      {
        for (std::uint32_t u = split.firstUnit; u < split.endUnit; ++u)
        {
          exclusionCorrection += unitExclusionOuter[u];
          addOuterProduct(exclusionCorrection, -com, unitExclusionGradient[u]);
        }
      }
    }
    if (thread == 0) threadCorrection[0] += exclusionCorrection;
  }

  // the gradient of an atom of a split molecule from the slots of the terms it takes part in
  auto gatherTermGradient = [&](std::uint32_t original, std::uint32_t s) -> double3
  {
    const SplitMolecule& split = splitMolecules[s];
    const Molecule& molecule = system.moleculeData[split.molecule];
    const SplitTermLayout& layout = splitLayouts[molecule.componentId];
    const std::size_t a = original - molecule.atomIndex;
    double3 gradient{};
    for (std::uint32_t k = layout.atomGradientStart[a]; k < layout.atomGradientStart[a + 1]; ++k)
    {
      gradient += termGradient[split.slotBase + layout.atomGradients[k]];
    }
    return gradient;
  };

  if (virialRequested)
  {
    double3x3 correction{};
    for (const std::uint32_t i : domain.ownedAtoms)
    {
      const std::uint32_t original = cellList.sortedToOriginal[i];
      const double3 gradient(fx[i], fy[i], fz[i]);
      const std::uint32_t s = atomSplit[original];
      if (s == notSplit)
      {
        dynamics[original].gradient += gradient;
        addOuterProduct(correction, atoms[original].position - atomCenterOfMass[original], gradient);
      }
      else
      {
        dynamics[original].gradient += gradient + gatherTermGradient(original, s);
        // Reuse the split reduction for the later host dipole and direct polarization pass.
        if (hostDipolePairs) atomCenterOfMass[original] = splitCenter[s];
        addOuterProduct(correction, atoms[original].position - splitCenter[s], gradient);
      }
    }
    threadCorrection[thread] += correction;
  }
  else
  {
    for (const std::uint32_t i : domain.ownedAtoms)
    {
      const std::uint32_t original = cellList.sortedToOriginal[i];
      const std::uint32_t s = atomSplit[original];
      dynamics[original].gradient += double3(fx[i], fy[i], fz[i]);
      if (s != notSplit) dynamics[original].gradient += gatherTermGradient(original, s);
    }
  }
}

SpatialDecompositionForceEngine::Validation SpatialDecompositionForceEngine::validate(System& system)
{
  Validation result{};

  // The configuration compared is the current one: while the trajectory lives on the device the host holds the
  // positions of the last download, and both evaluations below would be of that older state. Downloaded first,
  // the host is the authoritative copy 'computeGradients' takes it for, and the resident integrator uploads it
  // again at its next step.
  downloadResidentState(system);

  // reference: the exact O(N^2) + direct Ewald code
  const std::chrono::steady_clock::time_point t0 = std::chrono::steady_clock::now();
  RunningEnergy reference = Integrators::updateGradients(
      system.moleculeData, system.spanOfMoleculeAtoms(), system.spanOfMoleculeDynamics(), system.spanOfFrameworkAtoms(),
      system.forceField, system.simulationBox, system.components, system.eik_x, system.eik_y, system.eik_z,
      system.eik_xy, system.trialEik, system.fixedFrameworkStoredEik, system.interpolationGrids,
      system.numberOfMoleculesPerComponent, system.framework, system.spanOfFrameworkDynamics(), &system.crossLinks,
      &system.polymerLinks);
  std::vector<double3> referenceGradients;
  referenceGradients.reserve(system.atomDynamics.size());
  const auto moving = std::span(system.atomDynamics).subspan(system.framework ? system.framework->numberOfFixedAtoms() : 0);
  for (const AtomDynamics& dynamics : moving) referenceGradients.push_back(dynamics.gradient);

  const std::chrono::steady_clock::time_point t1 = std::chrono::steady_clock::now();
  RunningEnergy engine = computeGradients(system);
  const std::chrono::steady_clock::time_point t2 = std::chrono::steady_clock::now();
  result.referenceSeconds = std::chrono::duration<double>(t1 - t0).count();
  result.engineSeconds = std::chrono::duration<double>(t2 - t1).count();

  result.engineEnergy = engine.potentialEnergy();
  result.referenceEnergy = reference.potentialEnergy();
  result.engineReciprocalEnergy = engine.ewald_fourier;
  result.referenceReciprocalEnergy = reference.ewald_fourier;

  double sumSquaredDifference = 0.0;
  double sumSquared = 0.0;
  double maximum = 0.0;
  std::span<const AtomDynamics> dynamics = moving;
  for (std::size_t i = 0; i < dynamics.size(); ++i)
  {
    const double3 difference = dynamics[i].gradient - referenceGradients[i];
    const double d2 = double3::dot(difference, difference);
    sumSquaredDifference += d2;
    sumSquared += double3::dot(referenceGradients[i], referenceGradients[i]);
    maximum = std::max(maximum, std::sqrt(d2));
  }
  const double n = static_cast<double>(std::max<std::size_t>(1, dynamics.size()));
  result.maximumGradientDifference = maximum;
  result.rmsGradientDifference = std::sqrt(sumSquaredDifference / n);
  result.rmsGradient = std::sqrt(sumSquared / n);
  return result;
}

std::string SpatialDecompositionForceEngine::writeStatus() const
{
  std::string result;
  result += std::format("Spatial-decomposition force engine\n");
  result += std::format(
      "================================================================================================================"
      "========\n");
  result += std::format("    threads: {}\n", settings.numberOfThreads);
  if (!dipoles.empty())
    result += std::format("    {} bond dipoles on the shared {} mesh, real space and exclusions on the host\n",
                          dipoles.size(), deviceMesh ? "device" : "host");
  if (deviceKernel)
  {
    result += devicePairs.status();
  }
  else if (fastKernel && usesClusterKernel())
  {
    auto describe = [&](const auto& kernel)
    {
      using Kernel = std::remove_cvref_t<decltype(kernel)>;
      std::string text = std::format(
          "    pair kernel: cluster {} x {} ({} precision) Lennard-Jones{}\n", Kernel::clusterI, Kernel::clusterJ,
          mixedPrecision() ? "mixed" : "double",
          fastCoulomb ? (Kernel::analyticEwald ? " + analytic Ewald real space" : " + tabulated Ewald real space")
                      : "");
      if (kernel.pruning())
      {
        text += std::format("    blocks: {} in the Verlet list, {} after pruning (skin {:.3f} A, {} prunes)\n",
                            kernel.numberOfBlocks(), kernel.numberOfPrunedBlocks(), settings.pruneSkin,
                            kernel.numberOfPrunes());
      }
      else
      {
        text += std::format("    blocks: {} (no pruning)\n", kernel.numberOfBlocks());
      }
      return text;
    };
    result += mixedPrecision() ? describe(clusterKernelMixed) : describe(clusterKernelDouble);
  }
  else if (fastKernel)
  {
    result += std::format("    pair kernel: scalar (double precision) Lennard-Jones{}\n",
                          fastCoulomb ? " + tabulated Ewald real space" : "");
  }
  else
  {
    result += std::format("    pair kernel: generic (Potentials::potentialVDW / potentialCoulomb)\n");
  }
  result += cellList.status();
  if (useMesh && !deviceMesh)
  {
    result += pppm.status();
  }
  else if (!useMesh)
  {
    result += std::format("    no reciprocal-space sum (charge method without Ewald Fourier part)\n");
  }
  if (deviceKernel && !deviceBonded)
  {
    result += std::format("    bonded terms on the host{}\n",
                          deviceBondedFallback.empty()
                              ? std::string{}
                              : std::format(" (the device kernels do not cover {})", deviceBondedFallback));
  }
  if (polymerHostFallback)
  {
    result += "    polymer overlay on the host (the device bonded terms are off)\n";
  }
  if (componentSample)
  {
    result += residentEnabled ? "    energy decomposition: resident " : "    energy decomposition: device ";
    if (!deviceMesh)
      result += "real-space pairs and bonded terms\n";
    else if (componentSample->ids.empty())
      result += "framework totals\n";
    else
    {
      const auto& mesh = devicePairs.particleMesh();
      result += std::format("guest FFT on sampling steps ({} occupied components), "
                            "{} transforms, {} extra spectra, {} FFT batches, {} bytes for extra grids and product partials\n",
                            componentSample->ids.size(), mesh.sampleTransforms(), mesh.sampleSpectra(), mesh.sampleBatches(),
                            mesh.sampleScratchBytes());
    }
  }
  if (residentEnabled)
  {
    result +=
        "    resident integrator: positions, velocities and molecule records on the device in double-float "
        "(emulated double), forces and torques in single precision; the host keeps the thermostat and barostat "
        "chains\n";
  }
  else if (deviceKernel && settings.resident)
  {
    result += std::format("    integration on the host ({})\n", residentFallback);
  }
  result += "\n";
  return result;
}

std::string SpatialDecompositionForceEngine::writeTimings() const
{
  std::string result;
  result += std::format("Spatial-decomposition force engine timings\n");
  result += std::format(
      "================================================================================================================"
      "========\n");
  result += std::format("    force evaluations:        {}\n", timing.steps);
  if (devicePairs.initialized())
  {
    const auto& context = devicePairs.deviceContext();
    result += std::format("    peak device buffers:      {} bytes (including shared)\n", context.peakBufferBytes());
    if (const auto bytes = context.peakAllocatedBytes())
      result += std::format("    sampled device allocation peak: {} bytes\n", bytes);
  }
  if (residentSteps > 0)
  {
    result += std::format("    resident MD steps:        {} (integrator on the device, displacement checked before velocity acceptance)\n",
                          residentSteps);
    result += std::format("    resident list reuse:      {} accepted, {} rebuild replays, {} prune replays\n",
                          timing.residentReuse, timing.rebuildReplays, timing.pruneReplays);
  }
  result +=
      std::format("    neighbour-list rebuilds:  {} ({:.2f} steps per rebuild)\n", timing.rebuilds,
                  timing.rebuilds > 0 ? static_cast<double>(timing.steps) / static_cast<double>(timing.rebuilds) : 0.0);
  if (timing.influenceUpdates > 0)
  {
    result += std::format("    influence-function updates: {} (cell changes)\n", timing.influenceUpdates);
  }
  result += std::format("    total:                    {:14.4f} [s]\n", timing.total.count());
  result += std::format("    rebuilds:                 {:14.4f} [s]\n", timing.rebuild.count());
  if (timing.influenceUpdates > 0)
  {
    result += std::format("    influence function:       {:14.4f} [s]\n", timing.influence.count());
  }
  if (deviceKernel)
  {
    result += std::format("    device list builds:       {:14.4f} [s] (layout, upload and build; in 'rebuilds')\n",
                          timing.deviceBuild.count());
    result += devicePairs.timingReport();
    if (devicePairs.deviceContext().profiling)
    {
      result += std::format("    device pair kernel:       {:14.4f} [s] (kernel time, sampled after the list builds)\n",
                            timing.device.count());
      if (devicePairs.pruning())
      {
        result += std::format("    device list compaction:   {:14.4f} [s] (kernel time, sampled after the list builds)\n",
                              timing.devicePrune.count());
      }
      if (deviceMesh)
      {
        result += std::format("    device mesh (PPPM):       {:14.4f} [s] (spreading, FFTs, influence, interpolation)\n",
                              timing.deviceMesh.count());
      }
      if (deviceBonded)
      {
        result +=
            std::format("    device bonded + exclusions: {:12.4f} [s] (kernel time, sampled after the list builds)\n",
                        timing.deviceBonded.count());
      }
    }
    result += std::format("    wait for the device:      {:14.4f} [s] (idle time of thread 0 after the host work)\n",
                          timing.deviceWait.count());
    result += std::format("    position staging:         {:14.4f} [s] (packing by all threads, wait for a new list)\n",
                          timing.pack.count());
    result += std::format("    {:<30}{:14.4f} [s] (thread 0; includes the timing samples)\n",
                          (useMesh && !deviceMesh) ? "device enqueue + spreading:" : "device enqueue:",
                          timing.pairs.count());
  }
  else
  {
    result += std::format("    pairs + spreading:        {:14.4f} [s]\n", timing.pairs.count());
  }
  result += std::format("    reduction, interpolation, scatter: {:5.4f} [s]\n", timing.mesh.count());
  if (useMesh && !deviceMesh)
  {
    result += std::format("    FFTs || bonded + exclusions: {:11.4f} [s]\n", timing.bonded.count());
  }
  else if (deviceBonded)
  {
    result += std::format("    device wait phase:        {:14.4f} [s]\n", timing.bonded.count());
  }
  else
  {
    result += std::format("    bonded + exclusions:      {:14.4f} [s]\n", timing.bonded.count());
  }
  if (timing.polymer.count() > 0.0)
  {
    result += std::format("    polymer-bond overlay:     {:14.4f} [s]\n", timing.polymer.count());
  }
  if (timing.steps > 0)
  {
    result += std::format("    per force evaluation:     {:14.4f} [ms]\n",
                          1000.0 * timing.total.count() / static_cast<double>(timing.steps));
  }
  result += "\n";
  return result;
}
