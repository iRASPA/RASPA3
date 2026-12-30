module;

module system;

import std;

import randomnumbers;
import atom;
import atom_dynamics;
import molecule;
import component;
import double3;
import simd_quatd;
import simulationbox;
import mc_cell_list;
import cbmc_grow_context;

// System layout: spans, iterators, and molecule indexing over contiguous storage.

std::size_t System::randomMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent)
{
  return std::size_t(random.uniform() * static_cast<double>(numberOfMoleculesPerComponent[selectedComponent]));
}

std::size_t System::randomFractionalMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent)
{
  return std::size_t(random.uniform() *
                     static_cast<double>(numberOfFractionalMoleculesPerComponent[selectedComponent]));
}

std::size_t System::randomIntegerMoleculeOfComponent(RandomNumber& random, std::size_t selectedComponent)
{
  return numberOfFractionalMoleculesPerComponent[selectedComponent] +
         std::size_t(random.uniform() * static_cast<double>(numberOfIntegerMoleculesPerComponent[selectedComponent]));
}

std::vector<Atom>::iterator System::iteratorForMolecule(std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * selectedMolecule + numberOfFrameworkAtoms;
  return atomData.begin() + static_cast<std::vector<Atom>::difference_type>(index);
}

std::vector<double3>::iterator System::iteratorForElectricField(std::size_t selectedComponent,
                                                                std::size_t selectedMolecule)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * selectedMolecule + numberOfFrameworkAtoms;
  return electricField.begin() + static_cast<std::vector<double3>::difference_type>(index);
}

std::vector<Molecule>::iterator System::indexForMolecule(std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    index += numberOfMoleculesPerComponent[i];
  }
  index += selectedMolecule;
  return moleculeData.begin() + static_cast<std::vector<Atom>::difference_type>(index);
}

std::size_t System::moleculeIndexOfComponent(std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    index += numberOfMoleculesPerComponent[i];
  }
  index += selectedMolecule;
  return index;
}

std::span<const Atom> System::spanOfFrameworkAtoms() const
{
  return std::span(atomData.begin(), numberOfFrameworkAtoms);
}

std::span<Atom> System::spanOfFrameworkAtoms() { return std::span(atomData.begin(), numberOfFrameworkAtoms); }

std::span<const Atom> System::spanOfRigidFrameworkAtoms() const
{
  return std::span(atomData.begin(), numberOfRigidFrameworkAtoms);
}

std::span<const Atom> System::spanOfFlexibleAtoms() const
{
  return std::span(atomData.begin() + static_cast<std::vector<Atom>::difference_type>(numberOfFrameworkAtoms),
                   atomData.end());
}

std::span<const Atom> System::spanOfMoleculeAtoms() const
{
  return std::span(atomData.begin() + static_cast<std::vector<Atom>::difference_type>(numberOfFrameworkAtoms),
                   atomData.end());
}

CBMC::GrowContext System::makeGrowContext(CBMC::CutOffMode mode) const
{
  return CBMC::GrowContext(hasExternalField, forceField, simulationBox, interpolationGrids,
                           externalFieldInterpolationGrid, framework, spanOfFrameworkAtoms(), spanOfMoleculeAtoms(),
                           beta, mode)
      .withCellList(&cellList())
      .withFrameworkCellList(&frameworkCellList())
      .withEnergyBiasGrids(&energyBiasGrids);
}

CBMC::GrowContext System::makeAcceptedGuestGrowContext() const
{
  auto context = makeGrowContext();
  if (forceField.mbxCBMC.gpuResidentGuests && !mbx.blockSurrogate && !mbx.blockClassicalActive)
    context.acceptedGuestOwner = this;
  return context;
}

CBMC::GrowContext System::makeGrowContext(std::span<const Atom> background, CBMC::CutOffMode mode) const
{
  return CBMC::GrowContext(hasExternalField, forceField, simulationBox, interpolationGrids,
                           externalFieldInterpolationGrid, framework, spanOfFrameworkAtoms(), background, beta, mode)
      .withFrameworkCellList(&frameworkCellList())
      .withEnergyBiasGrids(&energyBiasGrids);
}

double System::cellListCutOff() const
{
  // The largest pair cut-off any molecule-molecule query uses (the dual cut-off inner value is smaller).
  return std::max(forceField.cutOffMoleculeVDW, forceField.useCharge ? forceField.cutOffCoulomb : 0.0);
}

void System::extendDipoleBondBound(std::span<const Atom> changedAtoms) const
{
  if (changedAtoms.empty()) return;
  const auto atoms = spanOfMoleculeAtoms();
  for (std::size_t i = changedAtoms.front().moleculeId; i <= changedAtoms.back().moleculeId; ++i)
  {
    const Molecule& m = moleculeData[i];
    for (const auto& d : components[m.componentId].bondDipoles)
    {
      const double3 bond = atoms[m.atomIndex + d.B].position - atoms[m.atomIndex + d.A].position;
      maxDipoleBondLengthSquared = std::max(maxDipoleBondLengthSquared, bond.length_squared());
    }
  }
}

const MCCellList &System::cellList() const
{
  const std::span<const Atom> atoms = spanOfMoleculeAtoms();
  const double cutOff = cellListCutOff();
  if (!moleculeCellList.isCurrent(atoms, simulationBox, cutOff))
  {
    moleculeCellList.build(atoms, simulationBox, cutOff);
    maxDipoleBondLengthSquared = 0.0;
    if (moleculeCellList.enabled && std::ranges::any_of(components, [](const Component& c) { return !c.bondDipoles.empty(); }))
    {
      dipoleIndices.resize(components.size());
      for (std::size_t c = 0; c < components.size(); ++c)
      {
        auto& index = dipoleIndices[c];
        const auto& bonds = components[c].bondDipoles;
        if (bonds.empty())
        {
          index = {};
          continue;
        }
        index.offsets.assign(components[c].definedAtoms.size() + 1, 0);
        for (const auto& bond : bonds) ++index.offsets[bond.A];
        std::partial_sum(index.offsets.begin(), index.offsets.end(), index.offsets.begin());
        index.bonds.resize(bonds.size());
        for (const auto& bond : std::views::reverse(bonds)) index.bonds[--index.offsets[bond.A]] = bond;
      }
      extendDipoleBondBound(atoms);
    }
    else
      dipoleIndices.clear();
  }
  return moleculeCellList;
}

const MCCellList &System::rebuiltCellList() const
{
  moleculeCellList.invalidate();
  return cellList();
}

void System::cellListAtomsMoved(std::span<const Atom> movedAtoms) const
{
  if (!moleculeCellList.valid || !moleculeCellList.enabled || movedAtoms.empty()) return;
  const std::span<const Atom> atoms = spanOfMoleculeAtoms();
  if (movedAtoms.data() < atoms.data() || movedAtoms.data() + movedAtoms.size() > atoms.data() + atoms.size())
  {
    // not a sub-span of the molecule atoms: cannot be applied incrementally
    moleculeCellList.invalidate();
    return;
  }
  const std::size_t first = static_cast<std::size_t>(movedAtoms.data() - atoms.data());
  moleculeCellList.updateAtoms(atoms, first, movedAtoms.size());
  if (!dipoleIndices.empty()) extendDipoleBondBound(movedAtoms);
}

bool System::verifyCellList() const
{
  const MCCellList &list = cellList();
  return list.verify(spanOfMoleculeAtoms(), simulationBox);
}

double System::frameworkCellListCutOff() const
{
  // The largest pair cut-off any framework-molecule query uses.
  return std::max(forceField.cutOffFrameworkVDW, forceField.useCharge ? forceField.cutOffCoulomb : 0.0);
}

const MCCellList& System::frameworkCellList() const
{
  const std::span<const Atom> atoms = spanOfFrameworkAtoms();
  // a framework with mobile atoms changes under the integrators and the framework moves: no static list
  const bool rigid = !atoms.empty() && numberOfRigidFrameworkAtoms == numberOfFrameworkAtoms;
  if (!rigid)
  {
    frameworkMCCellList.invalidate();
    return frameworkMCCellList;
  }
  const double cutOff = frameworkCellListCutOff();
  if (!frameworkMCCellList.isCurrent(atoms, simulationBox, cutOff))
  {
    frameworkMCCellList.build(atoms, simulationBox, cutOff);
  }
  return frameworkMCCellList;
}

CBMC::GrowContext System::makeIdealGasGrowContext() const
{
  // The context holds references, so the empty environment must outlive it: shared immutable empties.
  // The framework kernel returns zero for an empty framework before touching the grids, so the grid
  // vector need not be sized to the pseudo-atom count.
  static const std::vector<std::optional<InterpolationEnergyGrid>> noGrids{};
  static const std::optional<InterpolationEnergyGrid> noExternalFieldGrid{};
  static const std::optional<Framework> noFramework{};

  return CBMC::GrowContext(false, forceField, simulationBox, noGrids, noExternalFieldGrid, noFramework,
                           std::span<const Atom>{}, std::span<const Atom>{}, beta, CBMC::CutOffMode::Full)
      .withChainScheme(CBMC::ChainScheme::ConfigurationalBias);
}

std::span<Atom> System::spanOfMoleculeAtoms()
{
  return std::span(atomData.begin() + static_cast<std::vector<Atom>::difference_type>(numberOfFrameworkAtoms),
                   atomData.end());
}

std::span<const AtomDynamics> System::spanOfFrameworkDynamics() const
{
  return std::span(atomDynamics.begin(), numberOfFrameworkAtoms);
}

std::span<AtomDynamics> System::spanOfFrameworkDynamics()
{
  return std::span(atomDynamics.begin(), numberOfFrameworkAtoms);
}

std::span<const AtomDynamics> System::spanOfMoleculeDynamics() const
{
  return std::span(
      atomDynamics.begin() + static_cast<std::vector<AtomDynamics>::difference_type>(numberOfFrameworkAtoms),
      atomDynamics.end());
}

std::span<AtomDynamics> System::spanOfMoleculeDynamics()
{
  return std::span(
      atomDynamics.begin() + static_cast<std::vector<AtomDynamics>::difference_type>(numberOfFrameworkAtoms),
      atomDynamics.end());
}

void System::initializeGroupData()
{
  // groupData holds the rigid groups of the semi-flexible molecules only: a fully rigid molecule has one rigid
  // fragment (the whole molecule) but keeps its rigid-body state in its Molecule record
  std::size_t totalRigidGroups{};
  for (const Molecule& molecule : moleculeData)
  {
    const Component& component = components[molecule.componentId];
    if (component.isSemiFlexible()) totalRigidGroups += component.numberOfRigidFragments();
  }
  // When the layout is unchanged (e.g. entering production after equilibration, where the group states
  // are kept aligned across particle exchanges) the velocities and orientation momenta are preserved;
  // only the kinematic state is re-derived from the (authoritative) atom positions. A fresh or
  // resized groupData starts with zero dynamic state.
  const bool preserveDynamics = groupData.size() == totalRigidGroups;
  if (!preserveDynamics)
  {
    groupData.assign(totalRigidGroups, GroupState{});
  }
  groupDataInUse = true;
  if (totalRigidGroups == 0) return;

  std::span<const Atom> atoms = spanOfMoleculeAtoms();
  std::size_t atomIndex{};
  std::size_t groupIndex{};
  for (const Molecule& molecule : moleculeData)
  {
    const Component& component = components[molecule.componentId];
    if (component.isSemiFlexible())
    {
      std::span<const Atom> span = atoms.subspan(atomIndex, molecule.numberOfAtoms);
      std::size_t rigidRank{};
      for (std::size_t g = 0; g != component.fragmentGraph.fragments.size(); ++g)
      {
        if (component.fragmentGraph.fragments[g].isRigidBody())
        {
          GroupState& state = groupData[groupIndex + rigidRank];
          GroupState derived = component.deriveFragmentState(g, span);
          if (preserveDynamics)
          {
            // q and -q describe the same rotation; keep the sign continuous with the stored
            // orientation because the preserved orientation momentum is paired with it
            const double overlap = derived.orientation.r * state.orientation.r +
                                   derived.orientation.ix * state.orientation.ix +
                                   derived.orientation.iy * state.orientation.iy +
                                   derived.orientation.iz * state.orientation.iz;
            if (overlap < 0.0)
            {
              derived.orientation = simd_quatd(-derived.orientation.ix, -derived.orientation.iy,
                                               -derived.orientation.iz, -derived.orientation.r);
            }
          }
          // The fit fixes the orientation only up to a rotation about the axis of a linear group (its body frame
          // is any one of those about the axis): the preserved momentum p = 2 q (0, I w) goes with the stored
          // orientation q, and with the fitted q' = q u it is p u for the same motion in the laboratory frame.
          // Kept unchanged, the angular velocity of a linear group was turned about its axis by the gauge angle.
          if (preserveDynamics)
          {
            const simd_quatd u =
                simd_quatd(-state.orientation.ix, -state.orientation.iy, -state.orientation.iz, state.orientation.r) *
                derived.orientation;
            state.orientationMomentum = state.orientationMomentum * u;
          }
          state.centerOfMassPosition = derived.centerOfMassPosition;
          state.orientation = derived.orientation;
          state.gradient = derived.gradient;
          state.orientationGradient = derived.orientationGradient;
          if (!preserveDynamics)
          {
            state.velocity = derived.velocity;
            state.orientationMomentum = derived.orientationMomentum;
          }
          ++rigidRank;
        }
      }
      groupIndex += component.numberOfRigidFragments();
    }
    atomIndex += molecule.numberOfAtoms;
  }
}

std::span<GroupState> System::spanOfGroupData() { return std::span(groupData); }

std::span<const GroupState> System::spanOfGroupData() const { return std::span(groupData); }

std::size_t System::groupDataOffsetOfMolecule(std::size_t componentId, std::size_t moleculeId) const
{
  // only semi-flexible molecules have entries (see 'initializeGroupData')
  const auto groupsPerMolecule = [&](std::size_t c)
  { return components[c].isSemiFlexible() ? components[c].numberOfRigidFragments() : 0uz; };
  std::size_t offset{};
  for (std::size_t c = 0; c < componentId; ++c)
  {
    offset += numberOfMoleculesPerComponent[c] * groupsPerMolecule(c);
  }
  return offset + moleculeId * groupsPerMolecule(componentId);
}

void System::groupDataMoleculeInserted(std::size_t selectedComponent, std::size_t moleculeIndex)
{
  const Component& component = components[selectedComponent];
  // (in use, and not 'not empty': the list is empty too when the last semi-flexible molecule was deleted, and
  // the states of the molecule that comes in next have to be made)
  if (!keepsGroupData() || !component.isSemiFlexible()) return;
  const std::size_t offset = groupDataOffsetOfMolecule(selectedComponent, moleculeIndex);
  const std::span<const Atom> atoms = spanOfMolecule(selectedComponent, moleculeIndex);
  std::vector<GroupState> states;
  states.reserve(component.numberOfRigidFragments());
  for (std::size_t g = 0; g != component.fragmentGraph.fragments.size(); ++g)
  {
    if (component.fragmentGraph.fragments[g].isRigidBody()) states.push_back(component.deriveFragmentState(g, atoms));
  }
  groupData.insert(groupData.begin() + static_cast<std::ptrdiff_t>(offset), states.begin(), states.end());
}

void System::groupDataMoleculeDeleted(std::size_t selectedComponent, std::size_t moleculeIndex)
{
  const Component& component = components[selectedComponent];
  // (by the list itself: one that is empty has nothing of this molecule to take out, whether it is kept or not)
  if (groupData.empty() || !component.isSemiFlexible()) return;
  const std::size_t offset = groupDataOffsetOfMolecule(selectedComponent, moleculeIndex);
  const std::ptrdiff_t begin = static_cast<std::ptrdiff_t>(offset);
  groupData.erase(groupData.begin() + begin,
                  groupData.begin() + begin + static_cast<std::ptrdiff_t>(component.numberOfRigidFragments()));
}

void System::initializeFrameworkGroupData()
{
  if (!framework.has_value() || framework->numberOfRigidGroups() == 0)
  {
    frameworkGroupData.clear();
    return;
  }

  const std::size_t totalRigidGroups = framework->numberOfRigidGroups();
  const bool preserveDynamics = frameworkGroupData.size() == totalRigidGroups;
  if (!preserveDynamics)
  {
    frameworkGroupData.assign(totalRigidGroups, GroupState{});
  }

  std::span<const Atom> frameworkAtoms = spanOfFrameworkAtoms();
  std::size_t rigidRank{};
  for (std::size_t g = 0; g != framework->groups.size(); ++g)
  {
    if (!framework->groups[g].isRigidBody()) continue;
    GroupState& state = frameworkGroupData[rigidRank];
    GroupState derived = framework->deriveGroupState(g, frameworkAtoms);
    if (preserveDynamics)
    {
      const double overlap = derived.orientation.r * state.orientation.r +
                             derived.orientation.ix * state.orientation.ix +
                             derived.orientation.iy * state.orientation.iy +
                             derived.orientation.iz * state.orientation.iz;
      if (overlap < 0.0)
      {
        derived.orientation = simd_quatd(-derived.orientation.ix, -derived.orientation.iy,
                                         -derived.orientation.iz, -derived.orientation.r);
      }
    }
    // the momentum follows the fitted orientation as for the rigid groups of the molecules (initializeGroupData)
    if (preserveDynamics)
    {
      const simd_quatd u =
          simd_quatd(-state.orientation.ix, -state.orientation.iy, -state.orientation.iz, state.orientation.r) *
          derived.orientation;
      state.orientationMomentum = state.orientationMomentum * u;
    }
    state.centerOfMassPosition = derived.centerOfMassPosition;
    state.orientation = derived.orientation;
    state.gradient = derived.gradient;
    state.orientationGradient = derived.orientationGradient;
    if (!preserveDynamics)
    {
      state.velocity = derived.velocity;
      state.orientationMomentum = derived.orientationMomentum;
    }
    ++rigidRank;
  }
}

std::span<GroupState> System::spanOfFrameworkGroupData() { return std::span(frameworkGroupData); }

std::span<const GroupState> System::spanOfFrameworkGroupData() const { return std::span(frameworkGroupData); }

std::span<double> System::spanOfMoleculeElectrostaticPotential()
{
  return std::span(
      electricPotential.begin() + static_cast<std::vector<double3>::difference_type>(numberOfFrameworkAtoms),
      electricPotential.end());
}

std::span<double3> System::spanOfMoleculeElectricField()
{
  return std::span(electricField.begin() + static_cast<std::vector<double3>::difference_type>(numberOfFrameworkAtoms),
                   electricField.end());
}

std::span<const double3> System::spanOfMoleculeElectricField() const
{
  return std::span(electricField.begin() + static_cast<std::vector<double3>::difference_type>(numberOfFrameworkAtoms),
                   electricField.end());
}

std::span<double3> System::spanOfMoleculeElectricFieldNew()
{
  return std::span(
      electricFieldNew.begin() + static_cast<std::vector<double3>::difference_type>(numberOfFrameworkAtoms),
      electricFieldNew.end());
}

std::span<Atom> System::spanOfMolecule(std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * selectedMolecule;
  return std::span(atomData.data() + index + numberOfFrameworkAtoms, size);
}

const std::span<const Atom> System::spanOfMolecule(std::size_t selectedComponent, std::size_t selectedMolecule) const
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * selectedMolecule;
  return std::span(atomData.data() + index + numberOfFrameworkAtoms, size);
}

const std::span<const Atom> System::spanOfIntegerAtomsOfComponent(std::size_t selectedComponent) const
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * numberOfFractionalMoleculesPerComponent[selectedComponent];
  std::size_t number_of_atoms = size * (numberOfMoleculesPerComponent[selectedComponent] -
                                        numberOfFractionalMoleculesPerComponent[selectedComponent]);
  return std::span(atomData.data() + index + numberOfFrameworkAtoms, number_of_atoms);
}

std::span<double3> System::spanElectricFieldNew(std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * selectedMolecule;
  return std::span(electricFieldNew.data() + index + numberOfFrameworkAtoms, size);
}

const std::span<const double3> System::spanElectricFieldNew(std::size_t selectedComponent,
                                                            std::size_t selectedMolecule) const
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * selectedMolecule;
  return std::span(electricFieldNew.data() + index + numberOfFrameworkAtoms, size);
}

std::span<double3> System::spanElectricFieldOld(std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * selectedMolecule;
  return std::span(electricField.data() + index + numberOfFrameworkAtoms, size);
}

const std::span<const double3> System::spanElectricFieldOld(std::size_t selectedComponent,
                                                            std::size_t selectedMolecule) const
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  std::size_t size = components[selectedComponent].atoms.size();
  index += size * selectedMolecule;
  return std::span(electricField.data() + index + numberOfFrameworkAtoms, size);
}

std::size_t System::globalIndexOfComponentAndMolecule(std::size_t selectedComponent, std::size_t selectedMolecule)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    index += numberOfMoleculesPerComponent[i];
  }
  index += selectedMolecule;
  return index;
}


std::size_t System::indexOfFirstMolecule(std::size_t selectedComponent)
{
  std::size_t index{0};
  for (std::size_t i = 0; i < selectedComponent; ++i)
  {
    std::size_t size = components[i].atoms.size();
    index += size * numberOfMoleculesPerComponent[i];
  }
  return index + numberOfFrameworkAtoms;
}
