module;

module spatial_decomposition_device_resident;

import std;
import integrators_update;

import int3;
import double3;
import double3x3;
import simd_quatd;
import atom;
import atom_dynamics;
import molecule;
import component;
import simulationbox;
import forcefield;
import thermobarostat;
import system;
import framework;
import spatial_decomposition_cell_list;
import spatial_decomposition_device_context;
import spatial_decomposition_device_kernels;
import spatial_decomposition_device_step;

namespace
{
constexpr std::size_t atomGroup = 256;      // ATOM_GROUP of the kernel source
constexpr std::size_t moleculeGroup = 64;   // MOLECULE_GROUP of the kernel source

/// A double-float: the kernels' float2 (hi, lo); passed by value to the kernels.
struct Float2
{
  float x{0.0f};
  float y{0.0f};
};
static_assert(sizeof(Float2) == 8);

Float2 split(double value)
{
  // Force the float rounding before subtraction. With fast math the compiler can
  // otherwise fold value - double(float(value)) to zero, losing the low word.
  const volatile float hi = static_cast<float>(value);
  return Float2{hi, static_cast<float>(value - static_cast<double>(hi))};
}

// Matches DFMatrix in the shared GPU source. Keep a scalar fast path for NPT.
using DFMatrix = std::array<Float2, 10>;
DFMatrix splitMatrix(const double3x3& m, bool tensor)
{
  DFMatrix result{};
  if (!tensor)
    result[0] = split(m.ax);
  else
  {
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = 0; j < 3; ++j) result[3 * i + j] = split(m.mm[i][j]);
    result[9].x = 1.0f;
  }
  return result;
}

double join(float hi, float lo) { return static_cast<double>(hi) + static_cast<double>(lo); }

std::size_t groupsFor(std::size_t count, std::size_t group) { return std::max<std::size_t>(1, (count + group - 1) / group); }

void put3(std::vector<float>& hi, std::vector<float>& lo, std::size_t index, const double3& value, float w = 0.0f)
{
  const Float2 x = split(value.x), y = split(value.y), z = split(value.z);
  hi[4 * index] = x.x;
  hi[4 * index + 1] = y.x;
  hi[4 * index + 2] = z.x;
  hi[4 * index + 3] = w;
  lo[4 * index] = x.y;
  lo[4 * index + 1] = y.y;
  lo[4 * index + 2] = z.y;
  lo[4 * index + 3] = 0.0f;
}

void put4(std::vector<float>& hi, std::vector<float>& lo, std::size_t index, const simd_quatd& value)
{
  const Float2 x = split(value.ix), y = split(value.iy), z = split(value.iz), r = split(value.r);
  hi[4 * index] = x.x;
  hi[4 * index + 1] = y.x;
  hi[4 * index + 2] = z.x;
  hi[4 * index + 3] = r.x;
  lo[4 * index] = x.y;
  lo[4 * index + 1] = y.y;
  lo[4 * index + 2] = z.y;
  lo[4 * index + 3] = r.y;
}

double3 get3(const std::vector<float>& hi, const std::vector<float>& lo, std::size_t index)
{
  return double3(join(hi[4 * index], lo[4 * index]), join(hi[4 * index + 1], lo[4 * index + 1]),
                 join(hi[4 * index + 2], lo[4 * index + 2]));
}

simd_quatd get4(const std::vector<float>& hi, const std::vector<float>& lo, std::size_t index)
{
  return simd_quatd(join(hi[4 * index], lo[4 * index]), join(hi[4 * index + 1], lo[4 * index + 1]),
                    join(hi[4 * index + 2], lo[4 * index + 2]), join(hi[4 * index + 3], lo[4 * index + 3]));
}

/// A squared displacement of the pack as the host compares it. One that is not finite (the position of an atom is
/// not), or the largest float that the pack kernel writes in its place, becomes the largest double: the signal of
/// CellList::refreshPositionsAndCheck, which is above every skin and asks for the rebuild, whose binning names the
/// atom and stops the run. Taken as it came, a value that is no number was lost in the maximum (no comparison with
/// it holds), the lists were kept and the run went on with a position that is no number. The test reads the bits
/// through a volatile copy: this file is compiled with the fast-math flags, under which the compiler holds every
/// value to be finite, and for the same reason no infinity is handed on.
double packedDisplacement(float value)
{
  volatile std::uint32_t bits = std::bit_cast<std::uint32_t>(value);
  const std::uint32_t magnitude = bits & 0x7FFFFFFFu;
  // (0x7F7FFFFF is the largest float; above it the infinity and the values that are no number)
  return magnitude >= 0x7F7FFFFFu ? std::numeric_limits<double>::max() : static_cast<double>(value);
}
}  // namespace

bool DeviceResident::supports(const System& system, std::string& reason)
{
  // the integrator buffers are sized by the atoms and molecules: an empty system would upload zero-sized buffers
  if (system.spanOfMoleculeAtoms().empty() && !system.hasMobileMeshFramework())
  {
    reason = "no molecules to integrate";
    return false;
  }
  if (system.thermostat.has_value() && system.thermostat->isLangevin())
  {
    reason = "a Langevin thermostat (its random kicks are drawn on the host)";
    return false;
  }
  if (system.thermobarostat.has_value())
  {
    const Thermobarostat& barostat = *system.thermobarostat;
    if (barostat.coupling != BarostatCoupling::Molecular)
    {
      reason = "atomic barostat coupling (only molecular coupling is integrated on the device)";
      return false;
    }
    const ForceField& forceField = system.forceField;
    // an automatic Coulomb cutoff follows the cell every step whether the Ewald parameters are automatic or not
    // (automatic Ewald parameters alone change only when that cutoff does)
    if (forceField.cutOffMoleculeVDWAutomatic || forceField.cutOffFrameworkVDWAutomatic ||
        (forceField.useCharge && forceField.cutOffCoulombAutomatic))
    {
      reason = "automatic cutoffs with a barostat (the cutoffs would follow the cell every step)";
      return false;
    }
  }
  for (const Component& component : system.components)
  {
    if (component.isSemiFlexible())
    {
      reason = std::format("semi-flexible molecules (component '{}')", component.name);
      return false;
    }
    if (!component.distanceConstraints.empty() || !component.unsupportedDynamicsConstraints.empty())
    {
      reason = std::format("constrained bonds (component '{}': SHAKE/RATTLE runs on the host)", component.name);
      return false;
    }
  }
  if (!system.spanOfGroupData().empty())
  {
    reason = "rigid-group state";
    return false;
  }
  return true;
}

void DeviceResident::initialize(DeviceContext& c)
{
  context = &c;
  const std::string_view program = "resident";
  const std::string source = std::string(deviceKernelDoubleFloatSource) + deviceKernelResidentSource;
  atomsA = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentAtomsA");
  coupleA = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentCoupleA");
  atomsCoupledA = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentAtomsCoupledA");
  moleculesA = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentMoleculesA");
  pack = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentPack");
  torques = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentTorques");
  atomsB = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentAtomsB");
  moleculesB = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentMoleculesB");
  scaleAtoms = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentScaleAtoms");
  scaleMolecules = c.compileKernel(program, source.c_str(), DeviceMath::Strict, "residentScaleMolecules");
  atoms = molecules = components = references = 0;
}

void DeviceResident::ensureBuffers(const System& system, std::size_t rigidGroups, std::size_t guestCount)
{
  const std::size_t numberOfAtoms = system.spanOfMoleculeAtoms().size();
  const std::size_t numberOfMolecules = system.moleculeData.size() + rigidGroups;
  const std::size_t numberOfComponents = system.components.size() + rigidGroups;
  std::size_t numberOfReferences = 0;
  for (const Component& component : system.components) numberOfReferences += component.atoms.size();
  if (numberOfAtoms == atoms && numberOfMolecules == molecules && numberOfComponents == components &&
      numberOfReferences == references && guestAtoms == guestCount)
  {
    return;
  }
  atoms = numberOfAtoms;
  molecules = numberOfMolecules;
  components = numberOfComponents;
  references = numberOfReferences;
  atomGroups = groupsFor(atoms, atomGroup);
  // Start the framework on a fresh workgroup for the velocity reduction only. Its flexible
  // atoms contribute twice their kinetic energy to the virial, guests contribute via their COM.
  guestAtoms = guestCount;
  guestGroups = (guestAtoms + atomGroup - 1) / atomGroup;
  kineticGroups = guestGroups + (atoms - guestAtoms + atomGroup - 1) / atomGroup;
  moleculeGroups = groupsFor(molecules, moleculeGroup);

  DeviceContext& c = *context;
  const std::size_t atomBytes = atoms * 4 * sizeof(float);
  const std::size_t moleculeBytes = molecules * 4 * sizeof(float);
  positionHi.allocate(c, atomBytes, DeviceMemory::Device);
  positionLo.allocate(c, atomBytes, DeviceMemory::Device);
  for (std::size_t k = 0; k < 2; ++k)
  {
    velocityHi[k].allocate(c, atomBytes, DeviceMemory::Device);
    velocityLo[k].allocate(c, atomBytes, DeviceMemory::Device);
    moleculeVelocityHi[k].allocate(c, moleculeBytes, DeviceMemory::Device);
    moleculeVelocityLo[k].allocate(c, moleculeBytes, DeviceMemory::Device);
    momentumHi[k].allocate(c, moleculeBytes, DeviceMemory::Device);
    momentumLo[k].allocate(c, moleculeBytes, DeviceMemory::Device);
  }
  atomMass.allocate(c, atomBytes, DeviceMemory::Device);
  atomInfo.allocate(c, atoms * 4 * sizeof(std::uint32_t), DeviceMemory::Device);
  slotOfAtom.allocate(c, atoms * sizeof(std::uint32_t), DeviceMemory::Device);
  wrapOfAtom.allocate(c, atoms * 4 * sizeof(std::int32_t), DeviceMemory::Device);
  // the cell (hi, lo) and the deformations minus one since the build and since the compaction (see setReferenceMaps)
  referenceMaps.reset();
  cellTable.allocate(c, 12 * 4 * sizeof(float), DeviceMemory::Device);
  setReferenceMaps(double3x3::identity(), double3x3::identity());
  comHi.allocate(c, moleculeBytes, DeviceMemory::Device);
  comLo.allocate(c, moleculeBytes, DeviceMemory::Device);
  comShiftHi.allocate(c, moleculeBytes, DeviceMemory::Device);
  comShiftLo.allocate(c, moleculeBytes, DeviceMemory::Device);
  comKickedHi.allocate(c, moleculeBytes, DeviceMemory::Device);
  comKickedLo.allocate(c, moleculeBytes, DeviceMemory::Device);
  comIncrementHi.allocate(c, moleculeBytes, DeviceMemory::Device);
  comIncrementLo.allocate(c, moleculeBytes, DeviceMemory::Device);
  orientationHi.allocate(c, moleculeBytes, DeviceMemory::Device);
  orientationLo.allocate(c, moleculeBytes, DeviceMemory::Device);
  moleculeGradient.allocate(c, moleculeBytes, DeviceMemory::Device);
  moleculeTorque.allocate(c, moleculeBytes, DeviceMemory::Device);
  moleculeMass.allocate(c, moleculeBytes, DeviceMemory::Device);
  moleculeInfo.allocate(c, molecules * 4 * sizeof(std::uint32_t), DeviceMemory::Device);
  componentInertia.allocate(c, components * 16 * sizeof(float), DeviceMemory::Device);
  componentReferenceOffset.allocate(c, components * sizeof(std::uint32_t), DeviceMemory::Device);
  referenceHi.allocate(c, references * 4 * sizeof(float), DeviceMemory::Device);
  referenceLo.allocate(c, references * 4 * sizeof(float), DeviceMemory::Device);
  packPartials.allocate(c, atomGroups * 2 * sizeof(float), DeviceMemory::Device);
  packHost.assign(atomGroups * 2, 0.0f);
  kineticHost.clear();
  current = 0;
}

void DeviceResident::writeFloat4(DeviceBufferOwner& buffer, std::span<const float> values)
{
  if (values.empty()) return;
  context->write(buffer.get(), 0, values.size() * sizeof(float), values.data(), true);
}

void DeviceResident::readFloat4(const DeviceBufferOwner& buffer, std::size_t count, std::vector<float>& into)
{
  into.assign(4 * count, 0.0f);
  if (count == 0) return;
  context->read(buffer.get(), 0, into.size() * sizeof(float), into.data());
}

void DeviceResident::upload(const System& system, DeviceStep& step, const CellList& cells,
                            const Framework* mobileFramework)
{
  // Rigid framework groups share the guest rotor kernels. Their records exist only in the
  // integrator, so a dipole or a bonded term can still span several groups in the force topology.
  std::vector<const FrameworkGroup*> rotors;
  if (mobileFramework)
    for (const auto& group : mobileFramework->groups)
      if (group.isRigidBody()) rotors.push_back(&group);
  if (rotors.size() != system.frameworkGroupData.size())
    throw std::runtime_error("[Device resident]: missing framework rigid-body state");
  ensureBuffers(system, rotors.size(),
                mobileFramework ? system.moleculeData.back().atomIndex : system.spanOfMoleculeAtoms().size());
  const std::span<const Atom> atomData = system.spanOfMoleculeAtoms();
  const std::span<const AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
  const std::span<const Molecule> moleculeData = system.moleculeData;
  const std::vector<Component>& componentData = system.components;

  // component tables: inertia and the body-fixed reference positions
  std::vector<float> inertia(16 * components, 0.0f);
  std::vector<std::uint32_t> offsets(components, 0);
  std::vector<float> refHi(4 * references, 0.0f), refLo(4 * references, 0.0f);
  std::size_t offset = 0;
  const auto setInertia = [&](std::size_t c, double3 I, double3 invI)
  {
    const Float2 ix = split(I.x), iy = split(I.y), iz = split(I.z);
    const Float2 jx = split(invI.x), jy = split(invI.y), jz = split(invI.z);
    float* table = inertia.data() + 16 * c;
    table[0] = ix.x;
    table[1] = iy.x;
    table[2] = iz.x;
    table[4] = ix.y;
    table[5] = iy.y;
    table[6] = iz.y;
    table[8] = jx.x;
    table[9] = jy.x;
    table[10] = jz.x;
    table[12] = jx.y;
    table[13] = jy.y;
    table[14] = jz.y;
    offsets[c] = static_cast<std::uint32_t>(offset);
  };
  for (std::size_t c = 0; c < componentData.size(); ++c)
  {
    const auto& component = componentData[c];
    setInertia(c, component.inertiaVector, component.inverseInertiaVector);
    // The last component reserves enough reference space for all framework atoms.
    if (mobileFramework && c + 1 == componentData.size()) break;
    for (const auto& atom : component.atoms) put3(refHi, refLo, offset++, atom.position);
  }
  for (std::size_t r = 0; r < rotors.size(); ++r)
  {
    const auto& group = *rotors[r];
    setInertia(componentData.size() + r, group.inertiaVector, group.inverseInertiaVector);
    for (const auto& position : group.bodyFixedPositions) put3(refHi, refLo, offset++, position);
  }
  writeFloat4(componentInertia, inertia);
  if (!offsets.empty())
  {
    context->write(componentReferenceOffset.get(), 0, offsets.size() * sizeof(std::uint32_t), offsets.data(), true);
  }
  writeFloat4(referenceHi, refHi);
  writeFloat4(referenceLo, refLo);

  // molecule records and the per-molecule gradients and torques of the current atom gradients (as
  // Integrators::updateCenterOfMassAndQuaternionGradients computes them)
  std::vector<float> hi(4 * molecules, 0.0f), lo(4 * molecules, 0.0f);
  std::vector<float> hi2(4 * molecules, 0.0f), lo2(4 * molecules, 0.0f);
  std::vector<std::uint32_t> info(4 * molecules, 0);
  std::vector<float> masses(4 * molecules, 0.0f);
  std::vector<float> gradients(4 * molecules, 0.0f), torqueValues(4 * molecules, 0.0f);
  std::vector<std::uint32_t> atomInfoValues(4 * atoms, 0);
  std::vector<float> atomMasses(4 * atoms, 0.0f);
  for (std::size_t m = 0; m < molecules; ++m)
  {
    const bool isRotor = m >= moleculeData.size();
    const std::size_t rank = isRotor ? m - moleculeData.size() : 0;
    const auto* group = isRotor ? rotors[rank] : nullptr;
    Molecule body;
    if (group)
    {
      const auto& state = system.frameworkGroupData[rank];
      body = Molecule(state.centerOfMassPosition, state.orientation, group->mass, componentData.size() + rank,
                      group->atoms.size());
      body.atomIndex = moleculeData.back().atomIndex + group->atoms.front();
    }
    const Molecule& molecule = group ? body : moleculeData[m];
    const Component& component = group ? componentData.back() : componentData[molecule.componentId];
    const bool rigid = group || component.rigid;
    info[4 * m] = static_cast<std::uint32_t>(molecule.atomIndex);
    // A framework has no shared center of mass to propagate or gradient to reduce.
    // Atom kicks, drift and kinetic energy use the independent per-atom records below.
    const bool framework = mobileFramework && m + 1 == moleculeData.size();
    info[4 * m + 1] = framework ? 0u : static_cast<std::uint32_t>(molecule.numberOfAtoms);
    info[4 * m + 2] = static_cast<std::uint32_t>(molecule.componentId);
    info[4 * m + 3] = rigid ? 1u : 0u;
    const Float2 mass = split(molecule.mass), invMass = split(molecule.invMass);
    masses[4 * m] = mass.x;
    masses[4 * m + 1] = mass.y;
    masses[4 * m + 2] = invMass.x;
    masses[4 * m + 3] = invMass.y;
    put3(hi, lo, m, molecule.centerOfMassPosition);
    put4(hi2, lo2, m, molecule.orientation);

    double3 gradient{};
    for (std::size_t b = 0; b < info[4 * m + 1]; ++b) gradient += dynamics[molecule.atomIndex + b].gradient;
    gradients[4 * m] = static_cast<float>(gradient.x);
    gradients[4 * m + 1] = static_cast<float>(gradient.y);
    gradients[4 * m + 2] = static_cast<float>(gradient.z);
    if (rigid)
    {
      const simd_quatd q = molecule.orientation;
      const double3x3 M = double3x3::buildRotationMatrix(q);
      double3 torque{};
      for (std::size_t b = 0; b < molecule.numberOfAtoms; ++b)
      {
        const double atomMassValue = group ? group->atomMasses[b] : component.definedAtoms[b].second;
        const double3 F = M * (dynamics[molecule.atomIndex + b].gradient - gradient * atomMassValue * molecule.invMass);
        torque += double3::cross(F, group ? group->bodyFixedPositions[b] : component.atoms[b].position);
      }
      const simd_quatd orientationGradient = -2.0 * q * simd_quatd(0.0, torque);
      torqueValues[4 * m] = static_cast<float>(orientationGradient.ix);
      torqueValues[4 * m + 1] = static_cast<float>(orientationGradient.iy);
      torqueValues[4 * m + 2] = static_cast<float>(orientationGradient.iz);
      torqueValues[4 * m + 3] = static_cast<float>(orientationGradient.r);
    }
    for (std::size_t b = 0; b < molecule.numberOfAtoms; ++b)
    {
      const std::size_t i = molecule.atomIndex + b;
      atomInfoValues[4 * i] = static_cast<std::uint32_t>(m);
      atomInfoValues[4 * i + 1] = static_cast<std::uint32_t>(b);
      // All framework sites must keep the same reference for relative bonded coordinates.
      if (!group) atomInfoValues[4 * i + 2] = static_cast<std::uint32_t>(molecule.atomIndex);
      atomInfoValues[4 * i + 3] = rigid ? 0u : (framework ? 2u : 1u);
      if (group) continue;  // the framework block already supplied the per-atom masses
      // the mass of the current pseudo-atom type (a polymerization reaction may have retyped the atom)
      const double massValue = component.atomMass(b, atomData[i]);
      // a massless (virtual) site has no inverse mass (1 / 0 is an infinity, and its two-float split not a number)
      const Float2 am = split(massValue), aim = massValue > 0.0 ? split(1.0 / massValue) : Float2{0.0f, 0.0f};
      atomMasses[4 * i] = am.x;
      atomMasses[4 * i + 1] = am.y;
      atomMasses[4 * i + 2] = aim.x;
      atomMasses[4 * i + 3] = aim.y;
    }
  }
  writeFloat4(comHi, hi);
  writeFloat4(comLo, lo);
  writeFloat4(orientationHi, hi2);
  writeFloat4(orientationLo, lo2);
  writeFloat4(moleculeMass, masses);
  writeFloat4(moleculeGradient, gradients);
  writeFloat4(moleculeTorque, torqueValues);
  if (molecules > 0)
  {
    context->write(moleculeInfo.get(), 0, info.size() * sizeof(std::uint32_t), info.data(), true);
  }
  // velocities and momenta into both buffer sets (current and pending)
  for (std::size_t m = 0; m < molecules; ++m)
  {
    if (m < moleculeData.size())
    {
      put3(hi, lo, m, moleculeData[m].velocity);
      put4(hi2, lo2, m, moleculeData[m].orientationMomentum);
    }
    else
    {
      const auto& state = system.frameworkGroupData[m - moleculeData.size()];
      put3(hi, lo, m, state.velocity);
      put4(hi2, lo2, m, state.orientationMomentum);
    }
  }
  for (std::size_t k = 0; k < 2; ++k)
  {
    writeFloat4(moleculeVelocityHi[k], hi);
    writeFloat4(moleculeVelocityLo[k], lo);
    writeFloat4(momentumHi[k], hi2);
    writeFloat4(momentumLo[k], lo2);
  }

  // atoms
  if (atoms > 0)
  {
    context->write(atomInfo.get(), 0, atomInfoValues.size() * sizeof(std::uint32_t), atomInfoValues.data(), true);
  }
  writeFloat4(atomMass, atomMasses);
  hi.assign(4 * atoms, 0.0f);
  lo.assign(4 * atoms, 0.0f);
  for (std::size_t i = 0; i < atoms; ++i) put3(hi, lo, i, atomData[i].position, static_cast<float>(atomData[i].charge));
  writeFloat4(positionHi, hi);
  writeFloat4(positionLo, lo);
  hi.assign(4 * atoms, 0.0f);
  lo.assign(4 * atoms, 0.0f);
  for (std::size_t i = 0; i < atoms; ++i)
  {
    if (atomInfoValues[4 * i + 3] != 0u) put3(hi, lo, i, dynamics[i].velocity);
  }
  for (std::size_t k = 0; k < 2; ++k)
  {
    writeFloat4(velocityHi[k], hi);
    writeFloat4(velocityLo[k], lo);
  }
  current = 0;

  // the gradients into the force buffer of the step (slot order; the dummy slots zero)
  setLayout(step, cells, system.simulationBox);
  const std::span<const std::uint32_t> slots = step.slotsOfSorted();
  stage.assign(4 * step.numberOfSlots(), 0.0f);
  for (std::size_t i = 0; i < atoms; ++i)
  {
    const std::size_t slot = slots[cells.originalToSorted[i]];
    const double3 g = dynamics[i].gradient;
    stage[4 * slot] = static_cast<float>(g.x);
    stage[4 * slot + 1] = static_cast<float>(g.y);
    stage[4 * slot + 2] = static_cast<float>(g.z);
  }
  if (!stage.empty()) context->write(targets.forces, 0, stage.size() * sizeof(float), stage.data(), true);
}

void DeviceResident::setLayout(DeviceStep& step, const CellList& cells, const SimulationBox& box)
{
  targets = step.residentTargets();
  const std::span<const std::uint32_t> slots = step.slotsOfSorted();
  stageU.assign(atoms, 0);
  std::vector<std::int32_t> wraps(4 * atoms, 0);
  for (std::size_t i = 0; i < atoms; ++i)
  {
    const std::uint32_t sorted = cells.originalToSorted[i];
    stageU[i] = slots[sorted];
    const int3 w = cells.wrap[sorted];
    wraps[4 * i] = w.x;
    wraps[4 * i + 1] = w.y;
    wraps[4 * i + 2] = w.z;
  }
  if (atoms > 0)
  {
    context->write(slotOfAtom.get(), 0, stageU.size() * sizeof(std::uint32_t), stageU.data(), true);
    context->write(wrapOfAtom.get(), 0, wraps.size() * sizeof(std::int32_t), wraps.data(), true);
  }
  setBox(box);
}

void DeviceResident::setBox(const SimulationBox& box)
{
  // the three columns of the cell (the images of the lattice vectors), hi parts then lo parts
  std::vector<float> hi(4 * 3, 0.0f), lo(4 * 3, 0.0f);
  const double3x3& cell = box.cell;
  put3(hi, lo, 0, double3(cell.ax, cell.ay, cell.az));
  put3(hi, lo, 1, double3(cell.bx, cell.by, cell.bz));
  put3(hi, lo, 2, double3(cell.cx, cell.cy, cell.cz));
  std::vector<float> table(hi);
  table.insert(table.end(), lo.begin(), lo.end());
  writeFloat4(cellTable, table);
}

void DeviceResident::setReferenceMaps(const double3x3& sinceBuild, const double3x3& sinceCompaction)
{
  // stored minus one: the transport adds (M - 1) ref to ref, exact for an unchanged box and without the single-
  // precision rounding of M ref
  std::array<float, 24> rows{};
  const auto put = [&](std::size_t first, const double3x3& map)
  {
    const double3x3 d = map - double3x3::identity();
    for (std::size_t row = 0; row < 3; ++row)
    {
      rows[4 * (first + row)] = static_cast<float>(d.mm[0][row]);
      rows[4 * (first + row) + 1] = static_cast<float>(d.mm[1][row]);
      rows[4 * (first + row) + 2] = static_cast<float>(d.mm[2][row]);
    }
  };
  put(0, sinceBuild);
  put(3, sinceCompaction);
  if (referenceMaps && *referenceMaps == rows) return;
  context->write(cellTable.get(), 6 * 4 * sizeof(float), rows.size() * sizeof(float), rows.data(), false);
  referenceMaps = rows;
}

DeviceEvent DeviceResident::enqueuePack(bool deferWait)
{
  const std::uint32_t count = static_cast<std::uint32_t>(atoms);
  const std::uint32_t writeRelative = targets.relativePlanes;
  const DeviceArg arguments[] = {DeviceArg::of(positionHi.get()),
                                 DeviceArg::of(positionLo.get()),
                                 DeviceArg::of(wrapOfAtom.get()),
                                 DeviceArg::of(cellTable.get()),
                                 DeviceArg::of(slotOfAtom.get()),
                                 DeviceArg::of(atomInfo.get()),
                                 DeviceArg::of(targets.buildPositions),
                                 DeviceArg::of(targets.compactReference),
                                 DeviceArg::of(targets.positions),
                                 DeviceArg::of(targets.relative),
                                 DeviceArg::of(packPartials.get()),
                                 DeviceArg::value(count),
                                 DeviceArg::value(writeRelative)};
  context->launch(pack, arguments, atomGroups, atomGroup);
  context->readResult(packPartials.get(), packHost.size() * sizeof(float), packHost.data());
  if (deferWait) return {};
  const DeviceEvent event = context->mark();
  context->flush();
  return event;
}

DeviceEvent DeviceResident::enqueueFirstHalf(const Scaling& scaling, double timeStep, const Coupling& coupling,
                                               bool deferPackWait)
{
  const std::uint32_t atomCount = static_cast<std::uint32_t>(atoms);
  const std::uint32_t moleculeCount = static_cast<std::uint32_t>(molecules);
  const std::uint32_t coupled = coupling.enabled ? 1u : 0u;
  const Float2 scaleT = split(scaling.translational);
  const Float2 scaleR = split(scaling.rotational);
  const Float2 halfDt = split(0.5 * timeStep);
  const Float2 dt = split(timeStep);
  const Float2 dtTenth = split(0.5 * timeStep / 5.0);
  const Float2 dtFifth = split(timeStep / 5.0);
  const auto propagator = splitMatrix(coupling.propagator, coupling.tensor);
  const auto propagatorMinusOne = splitMatrix(coupling.propagator - double3x3::identity(), coupling.tensor);
  const auto cellFactor = splitMatrix(coupling.cellFactor, coupling.tensor);
  const auto driftFactor = splitMatrix(coupling.driftFactor, coupling.tensor);
  if (coupling.enabled)
  {
    {
      const DeviceArg arguments[] = {DeviceArg::of(positionHi.get()),
                                     DeviceArg::of(positionLo.get()),
                                     DeviceArg::of(velocityHi[current].get()),
                                     DeviceArg::of(velocityLo[current].get()),
                                     DeviceArg::of(atomMass.get()),
                                     DeviceArg::of(moleculeGradient.get()),
                                     DeviceArg::of(moleculeMass.get()),
                                     DeviceArg::of(moleculeInfo.get()),
                                     DeviceArg::of(comShiftHi.get()),
                                     DeviceArg::of(comShiftLo.get()),
                                     DeviceArg::of(comKickedHi.get()),
                                     DeviceArg::of(comKickedLo.get()),
                                     DeviceArg::of(comIncrementHi.get()),
                                     DeviceArg::of(comIncrementLo.get()),
                                     DeviceArg::value(moleculeCount),
                                     DeviceArg::value(scaleT),
                                     DeviceArg::value(propagator),
                                     DeviceArg::value(propagatorMinusOne),
                                     DeviceArg::value(halfDt),
                                     DeviceArg::value(cellFactor),
                                     DeviceArg::value(driftFactor)};
      context->launch(coupleA, arguments, moleculeGroups, moleculeGroup);
    }
    {
      const DeviceArg arguments[] = {DeviceArg::of(positionHi.get()),
                                     DeviceArg::of(positionLo.get()),
                                     DeviceArg::of(velocityHi[current].get()),
                                     DeviceArg::of(velocityLo[current].get()),
                                     DeviceArg::of(atomMass.get()),
                                     DeviceArg::of(atomInfo.get()),
                                     DeviceArg::of(slotOfAtom.get()),
                                     DeviceArg::of(targets.forces),
                                     DeviceArg::of(comShiftHi.get()),
                                     DeviceArg::of(comShiftLo.get()),
                                     DeviceArg::of(comKickedHi.get()),
                                     DeviceArg::of(comKickedLo.get()),
                                     DeviceArg::of(comIncrementHi.get()),
                                     DeviceArg::of(comIncrementLo.get()),
                                     DeviceArg::value(atomCount),
                                     DeviceArg::value(scaleT),
                                     DeviceArg::value(halfDt),
                                     DeviceArg::value(dt),
                                     DeviceArg::value(propagator),
                                     DeviceArg::value(cellFactor),
                                     DeviceArg::value(driftFactor)};
      context->launch(atomsCoupledA, arguments, atomGroups, atomGroup);
    }
  }
  else
  {
    const DeviceArg arguments[] = {DeviceArg::of(positionHi.get()),
                                   DeviceArg::of(positionLo.get()),
                                   DeviceArg::of(velocityHi[current].get()),
                                   DeviceArg::of(velocityLo[current].get()),
                                   DeviceArg::of(atomMass.get()),
                                   DeviceArg::of(atomInfo.get()),
                                   DeviceArg::of(slotOfAtom.get()),
                                   DeviceArg::of(targets.forces),
                                   DeviceArg::value(atomCount),
                                   DeviceArg::value(scaleT),
                                   DeviceArg::value(halfDt),
                                   DeviceArg::value(dt)};
    context->launch(atomsA, arguments, atomGroups, atomGroup);
  }
  {
    const DeviceArg arguments[] = {DeviceArg::of(positionHi.get()),
                                   DeviceArg::of(positionLo.get()),
                                   DeviceArg::of(atomMass.get()),
                                   DeviceArg::of(comHi.get()),
                                   DeviceArg::of(comLo.get()),
                                   DeviceArg::of(moleculeVelocityHi[current].get()),
                                   DeviceArg::of(moleculeVelocityLo[current].get()),
                                   DeviceArg::of(orientationHi.get()),
                                   DeviceArg::of(orientationLo.get()),
                                   DeviceArg::of(momentumHi[current].get()),
                                   DeviceArg::of(momentumLo[current].get()),
                                   DeviceArg::of(moleculeGradient.get()),
                                   DeviceArg::of(moleculeTorque.get()),
                                   DeviceArg::of(moleculeMass.get()),
                                   DeviceArg::of(moleculeInfo.get()),
                                   DeviceArg::of(componentInertia.get()),
                                   DeviceArg::of(componentReferenceOffset.get()),
                                   DeviceArg::of(referenceHi.get()),
                                   DeviceArg::of(referenceLo.get()),
                                   DeviceArg::value(moleculeCount),
                                   DeviceArg::value(scaleT),
                                   DeviceArg::value(scaleR),
                                   DeviceArg::value(halfDt),
                                   DeviceArg::value(dt),
                                   DeviceArg::value(dtTenth),
                                   DeviceArg::value(dtFifth),
                                   DeviceArg::value(coupled),
                                   DeviceArg::value(propagator),
                                   DeviceArg::value(cellFactor),
                                   DeviceArg::value(driftFactor)};
    context->launch(moleculesA, arguments, moleculeGroups, moleculeGroup);
  }
  return enqueuePack(deferPackWait);
}

DeviceResident::Displacement DeviceResident::collectDisplacement() const
{
  Displacement result{};
  for (std::size_t g = 0; g < atomGroups; ++g)
  {
    result.sinceBuild = std::max(result.sinceBuild, packedDisplacement(packHost[2 * g]));
    result.sinceCompaction = std::max(result.sinceCompaction, packedDisplacement(packHost[2 * g + 1]));
  }
  return result;
}

DeviceEvent DeviceResident::enqueueSecondHalf(double timeStep, const Coupling& coupling)
{
  // Scalar pressure and fixed-cell runs need only the ordinary kinetic sums.
  // Choose the reduction layout once per topology or coupling change.
  const auto atomWords = kineticGroups * (coupling.tensor ? 14uz : 2uz);
  const auto moleculeWords = moleculeGroups * (coupling.tensor ? 16uz : 8uz);
  if (kineticHost.empty() || tensorKinetic != coupling.tensor)
  {
    tensorKinetic = coupling.tensor;
    kineticPartials.allocate(*context, atomWords * sizeof(float), DeviceMemory::Device);
    moleculePartials.allocate(*context, moleculeWords * sizeof(float), DeviceMemory::Device);
    kineticHost.resize(atomWords + moleculeWords);
  }
  const std::uint32_t guestCount = static_cast<std::uint32_t>(guestAtoms);
  const std::uint32_t atomCount = static_cast<std::uint32_t>(atoms);
  const std::uint32_t moleculeCount = static_cast<std::uint32_t>(molecules);
  const std::uint32_t coupled = coupling.enabled ? 1u : 0u;
  const Float2 halfDt = split(0.5 * timeStep);
  const auto propagator = splitMatrix(coupling.propagator, coupling.tensor);
  const auto propagatorMinusOne = splitMatrix(coupling.propagator - double3x3::identity(), coupling.tensor);
  const std::size_t pending = 1 - current;
  {
    const DeviceArg arguments[] = {DeviceArg::of(targets.forces),
                                   DeviceArg::of(slotOfAtom.get()),
                                   DeviceArg::of(atomMass.get()),
                                   DeviceArg::of(orientationHi.get()),
                                   DeviceArg::of(moleculeMass.get()),
                                   DeviceArg::of(moleculeInfo.get()),
                                   DeviceArg::of(componentReferenceOffset.get()),
                                   DeviceArg::of(referenceHi.get()),
                                   DeviceArg::of(moleculeGradient.get()),
                                   DeviceArg::of(moleculeTorque.get()),
                                   DeviceArg::value(moleculeCount)};
    context->launch(torques, arguments, moleculeGroups, moleculeGroup);
  }
  // the molecules first: with the coupling the atoms need the kicked centre-of-mass velocities
  {
    const DeviceArg arguments[] = {DeviceArg::of(moleculeVelocityHi[current].get()),
                                   DeviceArg::of(moleculeVelocityLo[current].get()),
                                   DeviceArg::of(moleculeVelocityHi[pending].get()),
                                   DeviceArg::of(moleculeVelocityLo[pending].get()),
                                   DeviceArg::of(momentumHi[current].get()),
                                   DeviceArg::of(momentumLo[current].get()),
                                   DeviceArg::of(momentumHi[pending].get()),
                                   DeviceArg::of(momentumLo[pending].get()),
                                   DeviceArg::of(orientationHi.get()),
                                   DeviceArg::of(orientationLo.get()),
                                   DeviceArg::of(moleculeGradient.get()),
                                   DeviceArg::of(moleculeTorque.get()),
                                   DeviceArg::of(moleculeMass.get()),
                                   DeviceArg::of(moleculeInfo.get()),
                                   DeviceArg::of(componentInertia.get()),
                                   DeviceArg::of(velocityHi[current].get()),
                                   DeviceArg::of(velocityLo[current].get()),
                                   DeviceArg::of(atomMass.get()),
                                   DeviceArg::of(comKickedHi.get()),
                                   DeviceArg::of(comKickedLo.get()),
                                   DeviceArg::of(moleculePartials.get()),
                                   DeviceArg::value(moleculeCount),
                                   DeviceArg::value(halfDt),
                                   DeviceArg::value(coupled),
                                   DeviceArg::value(propagator)};
    context->launch(moleculesB, arguments, moleculeGroups, moleculeGroup);
  }
  {
    const DeviceArg arguments[] = {DeviceArg::of(velocityHi[current].get()),
                                   DeviceArg::of(velocityLo[current].get()),
                                   DeviceArg::of(velocityHi[pending].get()),
                                   DeviceArg::of(velocityLo[pending].get()),
                                   DeviceArg::of(atomMass.get()),
                                   DeviceArg::of(atomInfo.get()),
                                   DeviceArg::of(slotOfAtom.get()),
                                   DeviceArg::of(targets.forces),
                                   DeviceArg::of(comKickedHi.get()),
                                   DeviceArg::of(comKickedLo.get()),
                                   DeviceArg::of(kineticPartials.get()),
                                   DeviceArg::value(atomCount),
                                   DeviceArg::value(halfDt),
                                   DeviceArg::value(coupled),
                                   DeviceArg::value(propagatorMinusOne),
                                   DeviceArg::value(guestCount)};
    context->launch(atomsB, arguments, kineticGroups, atomGroup);
  }
  context->readResult(kineticPartials.get(), atomWords * sizeof(float), kineticHost.data());
  context->readResult(moleculePartials.get(), moleculeWords * sizeof(float), kineticHost.data() + atomWords);
  const DeviceEvent event = context->mark();
  context->flush();
  return event;
}

DeviceResident::Kinetic DeviceResident::collectKinetic() const
{
  Kinetic result{};
  const auto addTensor = [&](const float* p)
  {
    for (std::size_t i = 0; i < 3; ++i)
      for (std::size_t j = i; j < 3; ++j, p += 2)
        result.virial.mm[i][j] += join(p[0], p[1]);
  };
  const float* p = kineticHost.data();
  for (std::size_t g = 0; g < kineticGroups; ++g, p += tensorKinetic ? 14 : 2)
  {
    const double energy = join(p[0], p[1]);
    result.translational += energy;
    if (g < guestGroups) continue;
    if (tensorKinetic) addTensor(p + 2);
    else result.virial.ax += 2.0 * energy;
  }
  for (std::size_t g = 0; g < moleculeGroups; ++g, p += tensorKinetic ? 16 : 8)
  {
    result.translational += join(p[0], p[1]);
    result.rotational += join(p[2], p[3]);
    if (tensorKinetic) addTensor(p + 4);
    else result.virial.ax += join(p[4], p[5]);
  }
  result.virial.bx = result.virial.ay;
  result.virial.cx = result.virial.az;
  result.virial.cy = result.virial.bz;
  return result;
}

void DeviceResident::acceptVelocities() { current = 1 - current; }

void DeviceResident::enqueueScale(const Scaling& scaling)
{
  if (scaling.translational == 1.0 && scaling.rotational == 1.0) return;
  const std::uint32_t atomCount = static_cast<std::uint32_t>(atoms);
  const std::uint32_t moleculeCount = static_cast<std::uint32_t>(molecules);
  const Float2 scaleT = split(scaling.translational);
  const Float2 scaleR = split(scaling.rotational);
  {
    const DeviceArg arguments[] = {DeviceArg::of(velocityHi[current].get()), DeviceArg::of(velocityLo[current].get()),
                                   DeviceArg::of(atomInfo.get()), DeviceArg::value(atomCount),
                                   DeviceArg::value(scaleT)};
    context->launch(scaleAtoms, arguments, atomGroups, atomGroup);
  }
  {
    const DeviceArg arguments[] = {DeviceArg::of(moleculeVelocityHi[current].get()),
                                   DeviceArg::of(moleculeVelocityLo[current].get()),
                                   DeviceArg::of(momentumHi[current].get()),
                                   DeviceArg::of(momentumLo[current].get()),
                                   DeviceArg::of(moleculeInfo.get()),
                                   DeviceArg::value(moleculeCount),
                                   DeviceArg::value(scaleT),
                                   DeviceArg::value(scaleR)};
    context->launch(scaleMolecules, arguments, moleculeGroups, moleculeGroup);
  }
}

void DeviceResident::downloadPositions(System& system)
{
  std::vector<float> hi, lo;
  readFloat4(positionHi, atoms, hi);
  readFloat4(positionLo, atoms, lo);
  context->finish();
  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  for (std::size_t i = 0; i < atoms; ++i) atomData[i].position = get3(hi, lo, i);
}

void DeviceResident::download(System& system, const DeviceStep& step, const CellList& cells)
{
  std::vector<float> hi, lo, hi2, lo2, hi3, lo3, hi4, lo4, gradients, torqueValues, forces;
  readFloat4(positionHi, atoms, hi);
  readFloat4(positionLo, atoms, lo);
  readFloat4(velocityHi[current], atoms, hi2);
  readFloat4(velocityLo[current], atoms, lo2);
  readFloat4(comHi, molecules, hi3);
  readFloat4(comLo, molecules, lo3);
  readFloat4(moleculeVelocityHi[current], molecules, hi4);
  readFloat4(moleculeVelocityLo[current], molecules, lo4);
  readFloat4(moleculeGradient, molecules, gradients);
  readFloat4(moleculeTorque, molecules, torqueValues);
  std::vector<float> qHi, qLo, pHi, pLo;
  readFloat4(orientationHi, molecules, qHi);
  readFloat4(orientationLo, molecules, qLo);
  readFloat4(momentumHi[current], molecules, pHi);
  readFloat4(momentumLo[current], molecules, pLo);
  forces.assign(4 * step.numberOfSlots(), 0.0f);
  if (!forces.empty()) context->read(targets.forces, 0, forces.size() * sizeof(float), forces.data());
  context->finish();

  std::span<Atom> atomData = system.spanOfMoleculeAtoms();
  std::span<AtomDynamics> dynamics = system.spanOfMoleculeDynamics();
  const std::span<const std::uint32_t> slots = step.slotsOfSorted();
  for (std::size_t i = 0; i < atoms; ++i)
  {
    atomData[i].position = get3(hi, lo, i);
    const std::size_t slot = slots[cells.originalToSorted[i]];
    dynamics[i].gradient = double3(static_cast<double>(forces[4 * slot]), static_cast<double>(forces[4 * slot + 1]),
                                   static_cast<double>(forces[4 * slot + 2]));
  }
  const auto unpack = [&](std::size_t m, auto& molecule, bool rigid)
  {
    molecule.centerOfMassPosition = get3(hi3, lo3, m);
    molecule.velocity = get3(hi4, lo4, m);
    molecule.gradient = double3(static_cast<double>(gradients[4 * m]), static_cast<double>(gradients[4 * m + 1]),
                                static_cast<double>(gradients[4 * m + 2]));
    if (rigid)
    {
      molecule.orientation = get4(qHi, qLo, m);
      molecule.orientationMomentum = get4(pHi, pLo, m);
      molecule.orientationGradient =
          simd_quatd(static_cast<double>(torqueValues[4 * m]), static_cast<double>(torqueValues[4 * m + 1]),
                     static_cast<double>(torqueValues[4 * m + 2]), static_cast<double>(torqueValues[4 * m + 3]));
    }
  };
  for (std::size_t r = 0; r < system.frameworkGroupData.size(); ++r)
    unpack(system.moleculeData.size() + r, system.frameworkGroupData[r], true);
  for (std::size_t m = 0; m < system.moleculeData.size(); ++m)
  {
    Molecule& molecule = system.moleculeData[m];
    const bool rigid = system.components[molecule.componentId].rigid;
    unpack(m, molecule, rigid);
    if (!rigid)
    {
      molecule.orientationGradient = simd_quatd(0.0, 0.0, 0.0, 0.0);
      for (std::size_t b = 0; b < molecule.numberOfAtoms; ++b)
      {
        const std::size_t i = molecule.atomIndex + b;
        dynamics[i].velocity = get3(hi2, lo2, i);
      }
    }
  }
  // The device integrates the centre-of-mass velocity of a flexible molecule on its own, and its rounding drifts
  // away from sum m_i v_i / M of the atoms: the record the host reads (and uploads again) is rebuilt from the atoms.
  std::size_t groupIndex = 0;
  for (Molecule& molecule : system.moleculeData)
  {
    const Component& component = system.components[molecule.componentId];
    Integrators::syncNonRigidMoleculeCenterOfMass(
        molecule, atomData.subspan(molecule.atomIndex, molecule.numberOfAtoms),
        dynamics.subspan(molecule.atomIndex, molecule.numberOfAtoms), component, system.spanOfGroupData(), groupIndex);
    if (component.isSemiFlexible()) groupIndex += component.numberOfRigidFragments();
  }
}
