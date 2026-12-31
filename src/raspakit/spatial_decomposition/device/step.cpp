module;

module spatial_decomposition_device_step;

import std;

import finite_value;
import double3;
import double3x3;
import int3;
import simulationbox;
import atom;
import molecule;
import system;
import framework;
import intra_molecular_exclusions;
import spatial_decomposition_cell_list;
import spatial_decomposition_pair_kernel;
import spatial_decomposition_settings;
import spatial_decomposition_device_context;
import spatial_decomposition_device_kernels;
import spatial_decomposition_device_mesh;
import spatial_decomposition_device_dipoles;
import spatial_decomposition_device_bonded;
import spatial_decomposition_device_bonded_topology;
import spatial_decomposition_opencl_context;
#ifdef RASPA_DEVICE_METAL
import spatial_decomposition_metal_context;
#endif
#ifdef RASPA_DEVICE_CUDA
import spatial_decomposition_cuda_context;
#endif

using DeviceKernelLayout::clusterJ;
using DeviceKernelLayout::pairGroupSize;
using DeviceKernelLayout::pairPartials;

namespace
{
constexpr std::size_t sampleInterval = 8;  // list builds between two synchronous timing samples of the kernels
constexpr std::size_t boundsGroupSize = 64;
constexpr float farAway = 1e30f;         // build position of a dummy slot: never within the list cutoff of a real atom
constexpr std::uint32_t mortonBits = 3;  // 8 x 8 x 8 sub-cells order the atoms within a cell

float bitsAsFloat(std::uint32_t bits) { return std::bit_cast<float>(bits); }

std::size_t roundUp(std::size_t value, std::size_t multiple) { return ((value + multiple - 1) / multiple) * multiple; }

std::uint32_t mortonKey(std::uint32_t x, std::uint32_t y, std::uint32_t z)
{
  std::uint32_t key = 0;
  for (std::uint32_t b = 0; b < mortonBits; ++b)
  {
    key |= ((x >> b) & 1u) << (3 * b);
    key |= ((y >> b) & 1u) << (3 * b + 1);
    key |= ((z >> b) & 1u) << (3 * b + 2);
  }
  return key;
}

template <typename Matrix>
void matrixToFloats(const Matrix& m, float* out)
{
  out[0] = static_cast<float>(m.ax);
  out[1] = static_cast<float>(m.ay);
  out[2] = static_cast<float>(m.az);
  out[3] = static_cast<float>(m.bx);
  out[4] = static_cast<float>(m.by);
  out[5] = static_cast<float>(m.bz);
  out[6] = static_cast<float>(m.cx);
  out[7] = static_cast<float>(m.cy);
  out[8] = static_cast<float>(m.cz);
}

std::uint32_t isOrthorhombic(const double3x3& cell)
{
  return (cell.ay == 0.0 && cell.az == 0.0 && cell.bx == 0.0 && cell.bz == 0.0 && cell.cx == 0.0 && cell.cy == 0.0)
             ? 1u
             : 0u;
}
}  // namespace

std::unique_ptr<DeviceContext> createDeviceContext(PairDevice device)
{
  switch (device)
  {
    case PairDevice::OpenCL:
      return createOpenCLContext();
    case PairDevice::Metal:
#ifdef RASPA_DEVICE_METAL
      return createMetalContext();
#else
      throw std::runtime_error("[Device pair kernel]: this build has no Metal backend\n");
#endif
    case PairDevice::CUDA:
#ifdef RASPA_DEVICE_CUDA
      return createCUDAContext();
#else
      throw std::runtime_error("[Device pair kernel]: this build has no CUDA backend\n");
#endif
    case PairDevice::CPU:
      break;
  }
  throw std::runtime_error("[Device pair kernel]: 'PairDevice' CPU has no device backend\n");
}

bool deviceAvailable(PairDevice device)
{
  switch (device)
  {
    case PairDevice::OpenCL:
      return openclAvailable();
    case PairDevice::Metal:
#ifdef RASPA_DEVICE_METAL
      return metalAvailable();
#else
      return false;
#endif
    case PairDevice::CUDA:
#ifdef RASPA_DEVICE_CUDA
      return cudaAvailable();
#else
      return false;
#endif
    case PairDevice::CPU:
      return false;
  }
  return false;
}

std::string deviceNameOf(PairDevice device)
{
  switch (device)
  {
    case PairDevice::OpenCL:
      return openclDeviceName();
    case PairDevice::Metal:
#ifdef RASPA_DEVICE_METAL
      return metalDeviceName();
#else
      return {};
#endif
    case PairDevice::CUDA:
#ifdef RASPA_DEVICE_CUDA
      return cudaDeviceName();
#else
      return {};
#endif
    case PairDevice::CPU:
      return {};
  }
  return {};
}

std::string deviceUnavailableReason(PairDevice device)
{
  if (deviceAvailable(device)) return {};
  switch (device)
  {
    case PairDevice::OpenCL:
      return "no OpenCL platform with a device was found";
    case PairDevice::Metal:
#ifdef RASPA_DEVICE_METAL
      return "no Metal device was found";
#else
      return "this build has no Metal backend (macOS only)";
#endif
    case PairDevice::CUDA:
#ifdef RASPA_DEVICE_CUDA
      return cudaUnavailableReason();
#else
      return "this build has no CUDA backend";
#endif
    case PairDevice::CPU:
      return "the CPU is not a device";
  }
  return {};
}

DeviceStep::~DeviceStep()
{
  // an exception may abort a step with device-to-host reads in flight: complete them while the host vectors (of
  // this step, the mesh, the bonded terms and the polymer overlay) are still alive
  drain();
  if (context)
  {
    try
    {
      unmapHost();
    }
    catch (...)
    {
    }
  }
}

void DeviceStep::drain() noexcept
{
  if (!context) return;
  try
  {
    context->finish();
  }
  catch (...)
  {
  }
}

bool DeviceStep::available(PairDevice device) { return deviceAvailable(device); }

std::string DeviceStep::deviceName(PairDevice device) { return deviceNameOf(device); }

std::string DeviceStep::unavailableReason(PairDevice device) { return deviceUnavailableReason(device); }

bool DeviceStep::supportsBonded(const System& system, std::string& reason)
{
  return BondedTopology::supports(system, reason);
}

void DeviceStep::initialize(PairDevice device, const System* mobileFramework)
{
  // the mesh, bonded and polymer host buffers are replaced below: no read may still target them
  drain();
  if (context) unmapHost();
  // the buffers and kernels belong to the old context: release them first
  samplePairBuffer.reset();
  sampleSumBuffer.reset();
  speciesBuffer.reset();
  sampleRows.clear();
  sampleBatches.clear();
  samplePartials.clear();
  sampleTermGroups = reductionGroups = 0;
  directPolarizationGroups = directPolarizationLanes = 0;
  termStartIndex = reductionStart = directPolarizationStart = 0;
  sampleReciprocal = sampleRetypeVDW = sampleLinkCorrection = 0.0;
  samplePairKernel = reduceSampleKernel = reduceForceKernel = {};
  forceSumBuffer.reset();
  forceSums.clear();
  forceOffsets = {};
  forceWords = 0;
  dipoles = DeviceDipoles{};
  mesh = DeviceMesh{};
  bonded = DeviceBonded{};
  polymer = DevicePolymerOverlay{};
  usePolymer = false;
  for (DeviceBufferOwner* buffer :
       {&parameterBuffer, &buildParameterBuffer, &lennardJonesBuffer, &positionBuffer, &buildPositionBuffer,
        &typeBuffer, &forceBuffer, &relativeBuffer, &clusterMinBuffer, &clusterMaxBuffer, &compactReferenceBuffer,
        &cellOfClusterBuffer, &outerCountBuffer, &laneCountBuffer, &partialBuffer, &cellSlotStartBuffer,
        &outerClusterBuffer, &outerMaskBuffer, &pairListBuffer, &slotAtomBuffer, &exclusionStartBuffer,
        &exclusionPartnerBuffer, &slotOfAtomBuffer})
  {
    buffer->reset();
  }
  slotOfAtomCapacity = 0;
  context.reset();
  mappedPositions = nullptr;
  mappedRelative = nullptr;
  mappedForces = nullptr;
  mappedPositionFloats = mappedRelativeFloats = mappedForceFloats = 0;
  // the state of the old lists and of the resident loop goes with the buffers: left in resident mode the next
  // build skipped the mapping of the inputs and packed positions through the null pointers above
  residentMode = false;
  laneListsValid = false;
  compactedThisStep = false;
  meshProfiled = false;
  parametersChanged = true;  // (the parameter buffer below is a new one)
  padded = 0;
  deviceKind = device;
  context = createDeviceContext(device);

  fixedFrameworkSites.reset();
  frameworkInSpectrum = false;
  bondedTopology.frameworkImages.clear();
  bondedTopology.frameworkRotors.clear();
  if (mobileFramework)
  {
    const auto& fw = *mobileFramework->framework;
    fixedFrameworkSites = fw.numberOfFixedAtoms();
    // The full permanent spectrum includes fixed sites as well. Net
    // neutrality does not imply a zero contribution at nonzero k.
    frameworkInSpectrum =
        std::ranges::any_of(mobileFramework->spanOfFrameworkAtoms(), [](const Atom& a) { return a.charge != 0.0; }) ||
        std::ranges::any_of(fw.bondDipoleDefinitions, [](const auto& d) { return d.magnitude != 0.0; });
    const auto guestAtoms = mobileFramework->spanOfMoleculeAtoms().size();
    for (const auto& group : fw.groups)
    {
      if (!group.isRigidBody()) continue;
      const auto count = group.atoms.size();
      if (!count || !(group.mass > 0.0) || group.atomMasses.size() != count || group.bodyFixedPositions.size() != count)
        throw std::runtime_error("[Device framework]: invalid rigid group mass or body frame");
      for (std::size_t k = 0; k < count; ++k)
        if (group.atoms[k] != group.atoms.front() + k)
          throw std::runtime_error("[Device framework]: expected contiguous rigid group sites");
      bondedTopology.frameworkRotors.push_back(
          {static_cast<std::uint32_t>(guestAtoms + group.atoms.front()), static_cast<std::uint32_t>(count)});
    }
    // Image shifts use the same order as the component's gradient slots. Preserve the
    // covalent images selected by the framework even if a different image comes closer.
    const auto addImages = [&](const auto& terms, const auto& images)
    {
      if (terms.size() != images.size()) throw std::runtime_error("[Device framework]: missing bonded image shifts");
      for (const auto& term : images)
        for (const auto& shift : term)
        {
          bondedTopology.frameworkImages.push_back(
              {static_cast<float>(shift.x), static_cast<float>(shift.y), static_cast<float>(shift.z), 0.0f});
        }
    };
    const auto& terms = fw.intraMolecularPotentials;
    const auto& images = fw.intraMolecularImageShifts;
    addImages(terms.bonds, images.bonds);
    addImages(terms.bends, images.bends);
    addImages(terms.torsions, images.torsions);
    addImages(terms.improperTorsions, images.improperTorsions);
  }
  pairStride = pairPartials + (mobileFramework ? 4 : 0);
  const std::string_view program = mobileFramework ? "frameworkPair" : "pair";
  const std::string source =
      mobileFramework ? std::string("#define MOBILE_FRAMEWORK 1\n") + deviceKernelPairSource : deviceKernelPairSource;
  boundsKernel = context->compileKernel(program, source.c_str(), DeviceMath::Fast, "clusterBounds");
  buildKernel = context->compileKernel(program, source.c_str(), DeviceMath::Fast, "buildList");
  compactKernel = context->compileKernel(program, source.c_str(), DeviceMath::Fast, "compactList");
  pairKernel = context->compileKernel(program, source.c_str(), DeviceMath::Fast, "clusterPairs");
  parameterBuffer.allocate(*context, sizeof(DevicePairParameters), DeviceMemory::Device);
  buildParameterBuffer.allocate(*context, sizeof(DeviceBuildParameters), DeviceMemory::Device);
  lennardJonesCapacity = 0;
  exclusionStartCapacity = 0;
  exclusionPartnerCapacity = 0;
  atomExclusionStart.clear();
  atomExclusionPartner.clear();

  // the device buffers are new: the capacities start over
  slotCapacity = 0;
  iClusterCapacity = 0;
  cellCapacity = 0;
  relativeCapacity = 0;
  blockWords = 0;
  laneWords = 0;
  useMesh = false;
  useBonded = false;
  sampleRequested = false;
  sampleCalls = 0;
  sampleSubmit = sampleWait = sampleCollect = diagnosticTime = sampledDipoleTime = {};
  kernelTime = {};
  prunedTime = {};
  builtTime = {};
  meshedTime = {};
  bondedRunTime = {};
  sampledKernelTime = {};
  sampledPruneTime = {};
  sampledMeshTime = {};
  sampledFieldTime = {};
  sampledBondedTime = {};
  steps = 0;
  compactions = 0;
  builds = 0;
}

void DeviceStep::enableMesh(int3 meshSize, std::size_t interpolationOrder, double alpha, double conversionFactor)
{
  if (!mesh.initialized() || mesh.interpolationOrder() != std::clamp<std::size_t>(interpolationOrder, 3, 7))
  {
    mesh.initialize(*context, interpolationOrder);
  }
  mesh.setup(meshSize, alpha, conversionFactor);
  mesh.setSlots(padded);
  useMesh = true;
}

void DeviceStep::enableBonded(const System& system, double alpha, double conversionFactor, bool useCharge, bool fourier)
{
  if (fixedFrameworkSites) frameworkStart = system.moleculeData.back().atomIndex;
  bondedTopology.build(system, fixedFrameworkSites);
  if (!bonded.initialized()) bonded.initialize(*context);
  bonded.setTopology(bondedTopology);
  bonded.setParameters(alpha, conversionFactor, useCharge, fourier, system.forceField.cutOffMoleculeVDW,
                       system.forceField.cutOffCoulomb);
  bonded.setSwitching(pairSwitching);
  bondedUseCharge = useCharge;
  bondedFourier = fourier;
  useBonded = true;
  if (useMesh && (system.hasBondDipoles() || system.forceField.computePolarization))
    dipoles.setTopology(*context, system, mesh, fixedFrameworkSites);
}

void DeviceStep::prepareGuestSampling(std::span<const GuestRange> ranges, bool samplePairs)
{
  sampleRows.clear();
  sampleBatches.clear();
  directPolarizationGroups = sampleTermGroups = reductionGroups = 0;
  samplePartials.clear();
  if (useMesh) mesh.prepareGuestSampling(ranges, frameworkInSpectrum);
  if (!samplePairs || ranges.empty())
  {
    samplePairBuffer.reset();
    sampleSumBuffer.reset();
    speciesBuffer.reset();
    return;
  }
  if (!samplePairKernel)
  {
    const std::string source = std::string("#define COMPONENT_SAMPLE 1\n") + deviceKernelPairSource;
    samplePairKernel = context->compileKernel("componentPairs", source.c_str(), DeviceMath::Fast, "clusterPairs");
  }
  std::vector<std::uint32_t> species(bondedTopology.moleculeOfAtom.size(), noAtom);
  const auto termStart = [&](std::size_t atom)
  {
    if (atom == bondedTopology.moleculeOfAtom.size()) return static_cast<std::uint32_t>(bondedTopology.numberOfInstances);
    return bondedTopology.molecules[bondedTopology.moleculeOfAtom[atom]].instanceBase;
  };
  std::size_t floats = 0;
  termStartIndex = static_cast<std::uint32_t>(species.size());
  for (std::size_t i = 0; i < ranges.size(); ++i)
  {
    auto& row = sampleRows.emplace_back();
    const auto& r = ranges[i];
    row.atomEnd = r.firstAtom + r.atoms;
    std::fill_n(species.begin() + r.firstAtom, r.atoms, static_cast<std::uint32_t>(i));
    // Bound the private bins per group to 8 KiB (plus the auxiliary
    // columns). Four lanes always fit, even at the 8-bit species limit.
    row.lanes = pairGroupSize;
    while ((i + 4) * row.lanes > 1024 && row.lanes > clusterJ) row.lanes /= 2;
    row.atomGroups = (r.atoms * clusterJ + row.lanes - 1) / row.lanes;
    row.dipoleGroups = dipoles.enabled() ? (DeviceDipoles::pairItems(r.atoms, r.bonds) + row.lanes - 1) / row.lanes : 0uz;
    // Each group emits i + 1 guest pairs, host, intra and Fourier columns.
    // Pair offsets count float2 entries, bonded offsets count individual floats.
    row.pairOffset = static_cast<std::uint32_t>(floats / 2);
    row.pairBlocks = row.atomGroups + row.dipoleGroups;
    floats += 2 * (i + 4) * row.pairBlocks;
    const auto first = termStart(r.firstAtom);
    const auto terms = termStart(r.firstAtom + r.atoms) - first;
    row.termOffset = static_cast<std::uint32_t>(floats);
    // A work group never spans two species. The last group in each
    // component can be short, even in the middle of the launch.
    for (std::size_t t = 0; t < terms; t += DeviceBonded::groupSize)
    {
      const auto n = std::min(DeviceBonded::groupSize, terms - t);
      species.insert(species.end(), {static_cast<std::uint32_t>(first + t), static_cast<std::uint32_t>(n),
                                     static_cast<std::uint32_t>(floats)});
      ++row.termBlocks;
      ++sampleTermGroups;
      floats += 6;
    }
    if (floats > std::numeric_limits<std::uint32_t>::max() || species.size() > std::numeric_limits<std::uint32_t>::max())
      throw std::runtime_error("[Device pairs]: component reductions exceed 32-bit offsets");
  }
  // Batch components with the same work-group size. Append immutable
  // group descriptors after the atom-to-species map, uploaded just once.
  // Each group owns the same output slice and reduction order as before.
  for (std::size_t begin = 0; begin < sampleRows.size();)
  {
    auto& batch = sampleBatches.emplace_back();
    batch.lanes = sampleRows[begin].lanes;
    auto end = begin + 1;
    while (end < sampleRows.size() && sampleRows[end].lanes == batch.lanes) ++end;
    batch.localBytes = (end + 3) * batch.lanes * 2 * sizeof(float);
    const auto append = [&](bool moments)
    {
      const auto start = static_cast<std::uint32_t>(species.size());
      for (std::size_t i = begin; i < end; ++i)
      {
        const auto& row = sampleRows[i];
        const auto& range = ranges[i];
        const auto groups = moments ? row.dipoleGroups : row.atomGroups;
        const auto first = moments ? row.atomGroups : 0uz;
        for (std::size_t g = 0; g < groups; ++g)
        {
          species.insert(species.end(), {range.firstAtom, range.atoms, static_cast<std::uint32_t>(i),
                                        static_cast<std::uint32_t>(row.pairOffset + (first + g) * (i + 4)),
                                        static_cast<std::uint32_t>(g * batch.lanes)});
          if (moments) species.insert(species.end(), {range.firstBond, range.bonds});
        }
        if (species.size() > std::numeric_limits<std::uint32_t>::max())
          throw std::runtime_error("[Device pairs]: sample descriptors exceed 32-bit offsets");
        (moments ? batch.dipoleGroups : batch.atomGroups) += groups;
      }
      return start;
    };
    batch.atomStart = append(false);
    batch.dipoleStart = append(true);
    begin = end;
  }
  // Target rows have all permanent source columns and one total. Keep these
  // separate from the triangular permanent pair table, but share its reduction.
  const auto directPolarizationColumns = ranges.size() + 1;
  directPolarizationLanes = pairGroupSize;
  while (directPolarizationColumns * directPolarizationLanes > 2048) directPolarizationLanes /= 2;
  directPolarizationStart = static_cast<std::uint32_t>(species.size());
  const auto directPolarizationOffset = floats;
  for (std::size_t i = 0; i < ranges.size(); ++i)
  {
    const auto& range = ranges[i];
    if (!range.polarizable) continue;
    for (std::size_t a = range.firstAtom; a < sampleRows[i].atomEnd; a += directPolarizationLanes)
    {
      species.insert(species.end(),
                     {static_cast<std::uint32_t>(a), sampleRows[i].atomEnd, static_cast<std::uint32_t>(floats)});
      floats += directPolarizationColumns;
      ++sampleRows[i].directPolarizationBlocks;
      ++directPolarizationGroups;
    }
  }
  if (floats > std::numeric_limits<std::uint32_t>::max() || species.size() > std::numeric_limits<std::uint32_t>::max())
    throw std::runtime_error("[Device pairs]: direct polarization descriptors exceed 32-bit offsets");
  // Bypass the extra launch for small transfers or rows with little to
  // combine. A bounded chunk keeps work parallel for large populations.
  constexpr auto chunk = DevicePartialRows::sampleChunk;
  constexpr auto reduced = DevicePartialRows::sampleRows;
  std::size_t compact = 0;
  for (std::size_t i = 0; i < sampleRows.size(); ++i)
    compact += 2 * (i + 4) * reduced(sampleRows[i].pairBlocks) + 6 * reduced(sampleRows[i].termBlocks) +
               directPolarizationColumns * reduced(sampleRows[i].directPolarizationBlocks);
  if (floats - compact >= DevicePartialRows::minimumWords)
  {
    if (!reduceSampleKernel) reduceSampleKernel = reductionKernel("reduceComponents");
    reductionStart = static_cast<std::uint32_t>(species.size());
    std::size_t target = 0;
    const auto reduce = [&](std::size_t input, std::size_t columns, std::size_t blocks)
    {
      for (std::size_t b = 0; b < blocks; b += chunk)
      {
        const auto n = std::min(chunk, blocks - b);
        const DevicePartialRows block{.rows = n, .columns = columns};
        species.append_range(block.descriptor(input + b * columns, target));
        ++reductionGroups;
        target += columns * reduced(n);
      }
    };
    for (std::size_t i = 0; i < sampleRows.size(); ++i)
    {
      auto& row = sampleRows[i];
      reduce(2uz * row.pairOffset, 2 * (i + 4), row.pairBlocks);
      reduce(row.termOffset, 6, row.termBlocks);
      row.pairBlocks = reduced(row.pairBlocks);
      row.termBlocks = reduced(row.termBlocks);
    }
    auto source = directPolarizationOffset;
    for (auto& row : sampleRows)
    {
      reduce(source, directPolarizationColumns, row.directPolarizationBlocks);
      source += directPolarizationColumns * row.directPolarizationBlocks;
      row.directPolarizationBlocks = reduced(row.directPolarizationBlocks);
    }
    if (species.size() > std::numeric_limits<std::uint32_t>::max())
      throw std::runtime_error("[Device pairs]: reduction descriptors exceed 32-bit offsets");
    sampleSumBuffer.reserveDevice(*context, compact * sizeof(float));
  }
  const auto bytes = species.size() * sizeof(std::uint32_t);
  speciesBuffer.reserveDevice(*context, bytes);
  context->write(speciesBuffer.get(), 0, bytes, species.data(), true);
  samplePartials.resize(reductionGroups ? compact : floats);
  samplePairBuffer.reserveDevice(*context, floats * sizeof(float));
}

void DeviceStep::sampleGuestEnergies(std::span<GuestEnergy> energy)
{
  // A host-integrated force step leaves the inputs and forces mapped for the next step.
  // Return them to the device while sampling the just-completed step, including after a reaction.
  if (!residentMode) unmapHost();
  const auto positions = positionBuffer.get(), slots = slotOfAtomBuffer.get();
  const auto start = std::chrono::steady_clock::now();
  const auto output = samplePairBuffer.get();
  for (const auto& batch : sampleBatches)
  {
    const DeviceArg args[] = {DeviceArg::of(positions), DeviceArg::of(typeBuffer.get()), DeviceArg::of(pairListBuffer.get()),
                              DeviceArg::of(laneCountBuffer.get()), DeviceArg::of(lennardJonesBuffer.get()),
                              DeviceArg::of(parameterBuffer.get()), DeviceArg::of(slots), DeviceArg::of(slotAtomBuffer.get()),
                              DeviceArg::of(speciesBuffer.get()), DeviceArg::of(bonded.moleculeOfAtom()),
                              DeviceArg::of(forceBuffer.get()), DeviceArg::of(exclusionPartnerBuffer.get()),
                              DeviceArg::value(batch.atomStart),
                              DeviceArg::of(output), DeviceArg::local(batch.localBytes)};
    context->launch(samplePairKernel, args, batch.atomGroups, batch.lanes);
    if (batch.dipoleGroups)
      dipoles.samplePairs(positions, slots, relativeBuffer.get(), bonded, speciesBuffer.get(), batch.dipoleStart,
                          output, batch.dipoleGroups, batch.lanes, batch.localBytes);
  }
  if (directPolarizationGroups)
    dipoles.sampleDirectPolarization(positions, slots, relativeBuffer.get(), bonded, speciesBuffer.get(),
                                     directPolarizationStart, output, directPolarizationGroups, directPolarizationLanes,
                                     static_cast<std::uint32_t>(energy.size() + 1));
  if (sampleTermGroups) bonded.sampleTerms(speciesBuffer.get(), termStartIndex, output, sampleTermGroups);
  if (reductionGroups)
  {
    const DeviceArg args[] = {DeviceArg::of(output), DeviceArg::of(speciesBuffer.get()), DeviceArg::value(reductionStart),
                              DeviceArg::of(sampleSumBuffer.get())};
    context->launch(reduceSampleKernel, args, reductionGroups, pairGroupSize);
  }
  // Finish enqueuing the compute work before the downloads. In particular
  // an OpenCL read between kernels can split a batch on the in-order queue.
  if (useMesh) mesh.enqueueGuestSampling(positions, slots, dipoles.probeBuffer(), context->profiling && sampleCalls % 32 == 0);
  const auto retypes = usePolymer ? polymer.enqueueRetypeSampling() : std::span<const float>{};
  if (!sampleRows.empty())
    context->readResult(reductionGroups ? sampleSumBuffer.get() : output,
                        samplePartials.size() * sizeof(float), samplePartials.data());
  const auto submitted = std::chrono::steady_clock::now();
  // One wait for every component, including the reciprocal products.
  if (!sampleRows.empty() || (useMesh && mesh.sampleTransforms())) context->finish();
  const auto ready = std::chrono::steady_clock::now();
  if (!residentMode)
  {
    mapForces();
    mapInputs(true);
  }
  for (auto& e : energy)
  {
    std::ranges::fill(e.reciprocal, 0.0);
    e.cross = e.directPolarizationTotal = 0.0;
    std::ranges::fill(e.directPolarization, 0.0);
  }
  if (useMesh) mesh.collectGuestSampling(energy, sampleReciprocal);
  std::size_t offset = 0, retype = 0;
  for (std::size_t i = 0; i < sampleRows.size(); ++i)
  {
    const auto& row = sampleRows[i];
    auto& e = energy[i];
    std::ranges::fill(e.pairs, std::array<double, 2>{});
    for (std::size_t g = 0; g < row.pairBlocks; ++g)
      for (auto& pair : e.pairs)
        for (auto& value : pair) value += static_cast<double>(samplePartials[offset++]);
    e.intra = {};
    for (std::size_t g = 0; g < row.termBlocks; ++g)
      for (auto& value : e.intra) value += static_cast<double>(samplePartials[offset++]);
    e.intra[4] += 0.5 * e.pairs[i + 2][0];
    // The bonded kernel uses the original types. The polymer overlay
    // corrects scaled pairs for the current types, independently of ramps.
    if (usePolymer && sampleRows.size() == 1) e.intra[4] += sampleRetypeVDW;
    while (retype < row.retypeEnd) e.intra[4] += static_cast<double>(retypes[retype++]);
    e.intra[5] += 0.5 * e.pairs[i + 2][1];
    e.cross += e.pairs[i + 3][0];
    e.exclusion = e.pairs[i + 3][1];
  }
  for (std::size_t i = 0; i < sampleRows.size(); ++i)
    for (std::size_t g = 0; g < sampleRows[i].directPolarizationBlocks; ++g)
    {
      for (auto& value : energy[i].directPolarization) value += static_cast<double>(samplePartials[offset++]);
      energy[i].directPolarizationTotal += static_cast<double>(samplePartials[offset++]);
    }
  ++sampleCalls;
  sampleSubmit += submitted - start;
  sampleWait += ready - submitted;
  sampleCollect += std::chrono::steady_clock::now() - ready;
}

void DeviceStep::refreshBondedTopology(const System& system)
{
  if (!useBonded) return;
  if (fixedFrameworkSites) frameworkStart = system.moleculeData.back().atomIndex;
  bondedTopology.build(system, fixedFrameworkSites);
  bonded.setTopology(bondedTopology);
  if (padded > 0) bonded.setLayout(padded);
  if (useMesh && (dipoles.enabled() || system.hasBondDipoles() || system.forceField.computePolarization))
    dipoles.setTopology(*context, system, mesh, fixedFrameworkSites);
}

void DeviceStep::enablePolymerOverlay()
{
  if (!useBonded)
  {
    throw std::runtime_error("[Device polymer overlay]: the overlay needs the device bonded terms (enableBonded)\n");
  }
  if (!polymer.initialized()) polymer.initialize(*context);
  usePolymer = true;
}

void DeviceStep::setPolymerTopology(const PolymerOverlayTopology& topology)
{
  const bool mixture = sampleRows.size() > 1;
  polymer.setTopology(topology, mixture);
  if (!mixture) return;
  // Corrections are appended in molecule order. Cache the component
  // boundaries once per reaction, including rows with no retyped pairs.
  const auto terms = std::span(topology.terms).last(topology.numberOfRetypeCorrections);
  std::size_t end = 0;
  for (auto& row : sampleRows)
  {
    while (end < terms.size() && terms[end].atoms[0] < row.atomEnd) ++end;
    row.retypeEnd = end;
  }
}

void DeviceStep::setPolymerLambdas(std::span<const float> lambdas) { polymer.setLambdas(lambdas); }

void DeviceStep::setEwaldAlpha(double alpha)
{
  if (useMesh) mesh.setAlpha(alpha);
  if (useBonded) bonded.setAlpha(alpha);
}

void DeviceStep::writeParameters(bool blocking)
{
  context->write(parameterBuffer.get(), 0, sizeof(DevicePairParameters), &parameters, blocking);
}

void DeviceStep::writeBuildParameters(bool blocking)
{
  context->write(buildParameterBuffer.get(), 0, sizeof(DeviceBuildParameters), &buildParameters, blocking);
}

void DeviceStep::setExclusions(const System& system)
{
  const std::span<const Atom> atoms = system.spanOfMoleculeAtoms();
  const PairListExclusions& unlisted = system.polymerLinks.unlisted;
  if (!unlisted.empty() && unlisted.start.size() != atoms.size() + 1)
  {
    throw std::runtime_error(
        std::format("[Device pair kernel]: the pairs excluded by the polymer bonds are laid out for {} atoms, the "
                    "system has {}\n",
                    unlisted.start.size() - 1, atoms.size()));
  }
  atomExclusionStart.assign(atoms.size() + 1, 0);
  atomExclusionPartner.clear();
  // Sampling reports the original component matrix, before the link corrections.
  // Keep the sparse list in the same upload as the merged force exclusions.
  parameters.unlistedPartners = 0;
  if (!unlisted.empty() && usePolymer && !sampleRows.empty())
  {
    if (fixedFrameworkSites)
      throw std::logic_error("[Device pairs]: polymer links cannot share a packed framework");
    atomExclusionPartner.append_range(unlisted.start);
    parameters.unlistedPartners = static_cast<std::uint32_t>(atomExclusionPartner.size());
    atomExclusionPartner.append_range(unlisted.partner);
  }
  parametersChanged = true;
  for (const Molecule& molecule : system.moleculeData)
  {
    const IntraMolecularExclusions& exclusions = system.components[molecule.componentId].intraMolecularPotentials.exclusions;
    if (fixedFrameworkSites && exclusions.numberOfAtoms != molecule.numberOfAtoms)
      throw std::runtime_error("[Device pairs]: packed molecule size disagrees with its exclusion table");
    const std::uint32_t first = static_cast<std::uint32_t>(molecule.atomIndex);
    for (std::uint32_t a = 0; a < molecule.numberOfAtoms; ++a)
    {
      std::uint32_t start = static_cast<std::uint32_t>(atomExclusionPartner.size());
      if (exclusions.allExcluded)
      {
        start |= DeviceKernelLayout::allExcludedBit;
      }
      else
      {
        for (const std::uint32_t b : exclusions.pairListPartnersOf(a)) atomExclusionPartner.push_back(first + b);
      }
      // the pairs the polymer bonds exclude: partners of any molecule (the atom's own included), tested against
      // every candidate of the atom
      const std::span<const std::uint32_t> extra = unlisted.partnersOf(first + a);
      if (!extra.empty())
      {
        start |= DeviceKernelLayout::otherMoleculeBit;
        atomExclusionPartner.insert(atomExclusionPartner.end(), extra.begin(), extra.end());
      }
      atomExclusionStart[first + a] = start;
    }
  }
  atomExclusionStart[atoms.size()] = static_cast<std::uint32_t>(atomExclusionPartner.size());
  if (atomExclusionPartner.size() >= DeviceKernelLayout::otherMoleculeBit)
  {
    throw std::runtime_error("[Device pair kernel]: too many pair exclusions for 30-bit offsets\n");
  }
  if (atomExclusionPartner.empty()) atomExclusionPartner.push_back(noAtom);

  if (atomExclusionStart.size() > exclusionStartCapacity)
  {
    exclusionStartCapacity = atomExclusionStart.size() + atomExclusionStart.size() / 4;
    exclusionStartBuffer.allocate(*context, exclusionStartCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
  }
  if (atomExclusionPartner.size() > exclusionPartnerCapacity)
  {
    exclusionPartnerCapacity = atomExclusionPartner.size() + atomExclusionPartner.size() / 4;
    exclusionPartnerBuffer.allocate(*context, exclusionPartnerCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
  }
  context->write(exclusionStartBuffer.get(), 0, atomExclusionStart.size() * sizeof(std::uint32_t),
                 atomExclusionStart.data(), true);
  context->write(exclusionPartnerBuffer.get(), 0, atomExclusionPartner.size() * sizeof(std::uint32_t),
                 atomExclusionPartner.data(), true);
}

void DeviceStep::setParameters(std::span<const LennardJonesPair> lennardJones, std::size_t types, bool useCharge,
                               double cutOffVDW, double cutOffCharge, double conversionFactor, double alpha,
                               double verletSkin, double pruneSkinValue, double frameworkCutOffVDW)
{
  // float4 per type pair: 4 epsilon, sigma^6, shift (one 16-byte load per pair in the kernel)
  lennardJonesTable.resize(4 * types * types);
  for (std::size_t k = 0; k < types * types; ++k)
  {
    const LennardJonesPair& pair = lennardJones[k];
    // (a table entry of no inverse sigma is no interaction: sigma^6 of zero, not the infinity of 1 / 0)
    const double sigma2 = pair.inverseSigma2 > 0.0 ? 1.0 / pair.inverseSigma2 : 0.0;
    lennardJonesTable[4 * k] = static_cast<float>(pair.epsilon4);
    lennardJonesTable[4 * k + 1] = static_cast<float>(sigma2 * sigma2 * sigma2);
    lennardJonesTable[4 * k + 2] = static_cast<float>(pair.shift);
    lennardJonesTable[4 * k + 3] = 0.0f;
  }
  if (frameworkCutOffVDW == 0.0) frameworkCutOffVDW = cutOffVDW;
  parameters.frameworkCutOffVDWSquared = static_cast<float>(frameworkCutOffVDW * frameworkCutOffVDW);
  parameters.cutOffVDWSquared = static_cast<float>(cutOffVDW * cutOffVDW);
  parameters.cutOffChargeSquared = static_cast<float>(cutOffCharge * cutOffCharge);
  parameters.alpha = static_cast<float>(alpha);
  parameters.alphaSquared = static_cast<float>(alpha * alpha);
  parameters.alphaOverSqrtPi = static_cast<float>(alpha / std::sqrt(std::numbers::pi));
  parameters.coulombFactor = static_cast<float>(conversionFactor);
  parameters.useCharge = useCharge ? 1u : 0u;
  parameters.numberOfTypes = static_cast<std::uint32_t>(types);

  const double cutoff = std::max({cutOffVDW, frameworkCutOffVDW, useCharge ? cutOffCharge : 0.0});
  pruneSkin = (pruneSkinValue > 0.0 && pruneSkinValue < verletSkin) ? pruneSkinValue : 0.0;
  // the lane lists hold the pairs within cutoff + prune skin (without pruning: the whole outer list, within
  // cutoff + Verlet skin), a hair above: a pair rounded (in float) to just beyond the threshold at the compaction
  // cannot come within the cutoff before the next compaction by more than that rounding
  innerCutoff = cutoff + (pruning() ? pruneSkin : verletSkin);
  const double inner = innerCutoff + 1e-4;
  parameters.innerCutoffSquared = static_cast<float>(inner * inner);
  parametersChanged = true;
  // the bonded kernel holds the cutoffs of its 1-4 pairs too (the automatic cutoffs change with the box)
  if (useBonded) bonded.setParameters(alpha, conversionFactor, bondedUseCharge, bondedFourier, cutOffVDW, cutOffCharge);

  parameters.switchMode = 0;
  parameters.switchDistanceSquared = 0.0f;
  parameters.switchDistance = 0.0f;
  parameters.switchInverseWidth = 0.0f;
  parameters.switchInverseCutOff3 = 0.0f;
  parameters.switchA12 = 1.0f;
  parameters.switchA6 = 1.0f;

  if (lennardJonesTable.size() > lennardJonesCapacity)
  {
    lennardJonesCapacity = lennardJonesTable.size();
    lennardJonesBuffer.allocate(*context, lennardJonesCapacity * sizeof(float), DeviceMemory::Device);
  }
  if (!lennardJonesTable.empty())
  {
    context->write(lennardJonesBuffer.get(), 0, lennardJonesTable.size() * sizeof(float), lennardJonesTable.data(),
                   true);
  }
}

void DeviceStep::setSwitching(const LennardJonesSwitching& switching, double frameworkDistance)
{
  parameters.frameworkSwitchDistance = static_cast<float>(frameworkDistance);
  parameters.switchMode = switching.mode;
  parameters.switchDistanceSquared = static_cast<float>(switching.distanceSquared);
  parameters.switchDistance = static_cast<float>(switching.distance);
  parameters.switchInverseWidth = static_cast<float>(switching.inverseWidth);
  parameters.switchInverseCutOff3 = static_cast<float>(switching.inverseCutOff3);
  parameters.switchA12 = static_cast<float>(switching.a12);
  parameters.switchA6 = static_cast<float>(switching.a6);
  parametersChanged = true;
  pairSwitching = switching;
  if (useBonded) bonded.setSwitching(switching);
}

void DeviceStep::beginBuild(const CellList& cells, const SimulationBox& box, std::size_t parts)
{
  buildStart = std::chrono::steady_clock::now();
  ++builds;

  // the coarse grid: cells at least the list cutoff wide (27-cell stencil), 1 cell where the box is smaller
  const double listCutoff = cells.listCutoff;
  // Share the CPU cutoff and total-cell limits. Coarsening sparse grids keeps the stencil valid.
  grid = cells.cellGridFor(box, 1);
  const auto cap = static_cast<std::int32_t>(std::ceil(std::cbrt(static_cast<double>(std::max(1uz, cells.numberOfAtoms)))));
  grid = int3(std::min(grid.x, cap), std::min(grid.y, cap), std::min(grid.z, cap));
  const std::size_t numberOfCells =
      static_cast<std::size_t>(grid.x) * static_cast<std::size_t>(grid.y) * static_cast<std::size_t>(grid.z);
  const std::size_t numberOfAtoms = cells.numberOfAtoms;
  const double3x3& inverseCell = box.inverseCell;
  const double gx = static_cast<double>(grid.x), gy = static_cast<double>(grid.y), gz = static_cast<double>(grid.z);
  const double subdivisions = static_cast<double>(1u << mortonBits);

  // sort key per atom: coarse cell, then the Morton code of the sub-cell within it
  sortKey.resize(numberOfAtoms);
  cellCount.assign(numberOfCells + 1, 0);
  for (std::size_t k = 0; k < numberOfAtoms; ++k)
  {
    // The positions are wrapped already, and the kernels take the periodic shift from the cells: the cell has to
    // match the position sent to the device. Wrapping again would move a position that rounds onto the boundary
    // (s = 1 or s = -1e-16) to the far side of the box, away from its neighbours, so it is only clamped.
    double3 s = inverseCell * double3(cells.wrappedX[k], cells.wrappedY[k], cells.wrappedZ[k]);
    const double below1 = std::nextafter(1.0, 0.0);
    s = double3(std::clamp(s.x, 0.0, below1), std::clamp(s.y, 0.0, below1), std::clamp(s.z, 0.0, below1));
    const double fx = s.x * gx, fy = s.y * gy, fz = s.z * gz;
    const std::int32_t cx = std::clamp(static_cast<std::int32_t>(fx), 0, grid.x - 1);
    const std::int32_t cy = std::clamp(static_cast<std::int32_t>(fy), 0, grid.y - 1);
    const std::int32_t cz = std::clamp(static_cast<std::int32_t>(fz), 0, grid.z - 1);
    const std::uint32_t ux = static_cast<std::uint32_t>(
        std::clamp(static_cast<std::int32_t>((fx - static_cast<double>(cx)) * subdivisions), 0, 7));
    const std::uint32_t uy = static_cast<std::uint32_t>(
        std::clamp(static_cast<std::int32_t>((fy - static_cast<double>(cy)) * subdivisions), 0, 7));
    const std::uint32_t uz = static_cast<std::uint32_t>(
        std::clamp(static_cast<std::int32_t>((fz - static_cast<double>(cz)) * subdivisions), 0, 7));
    // a 64-bit key: the grid allows 2^30 cells, more than a 32-bit key holds above the Morton bits
    const std::uint64_t c = static_cast<std::uint64_t>((cz * grid.y + cy) * grid.x + cx);
    sortKey[k] = (c << (3 * mortonBits)) | mortonKey(ux, uy, uz);
    ++cellCount[c + 1];
  }
  // counting sort by cell (cellCount[c] becomes the end of cell c), then the Morton order within every cell
  for (std::size_t c = 0; c < numberOfCells; ++c) cellCount[c + 1] += cellCount[c];
  order.resize(numberOfAtoms);
  for (std::size_t k = 0; k < numberOfAtoms; ++k)
  {
    const std::size_t c = static_cast<std::size_t>(sortKey[k] >> (3 * mortonBits));
    order[cellCount[c]++] = static_cast<std::uint32_t>(k);
  }
  cellSlotStart.resize(numberOfCells + 1);
  cellSlotStart[0] = 0;
  for (std::size_t c = 0; c < numberOfCells; ++c)
  {
    const std::uint32_t begin = c == 0 ? 0u : cellCount[c - 1];
    const std::uint32_t end = cellCount[c];
    std::sort(order.begin() + begin, order.begin() + end,
              [&](std::uint32_t p, std::uint32_t q) { return sortKey[p] < sortKey[q]; });
    cellSlotStart[c + 1] = cellSlotStart[c] + static_cast<std::uint32_t>(roundUp(end - begin, clusterI));
  }
  padded = cellSlotStart[numberOfCells];
  const std::size_t iClusters = padded / clusterI;

  // the slot layout and the build data per slot (dummy slots: far away, molecule noAtom)
  slotOfSorted.resize(numberOfAtoms);
  sortedOfSlot.assign(padded, noAtom);
  slotAtom.assign(padded, noAtom);
  typeOfSlot.assign(padded, 0);
  buildPosition.assign(4 * padded, farAway);
  for (std::size_t slot = 0; slot < padded; ++slot) buildPosition[4 * slot + 3] = bitsAsFloat(noAtom);
  cellOfCluster.assign(iClusters, 0);
  for (std::size_t c = 0; c < numberOfCells; ++c)
  {
    const std::uint32_t begin = c == 0 ? 0u : cellCount[c - 1];
    const std::uint32_t end = cellCount[c];
    for (std::uint32_t m = begin; m < end; ++m)
    {
      const std::uint32_t k = order[m];
      const std::size_t slot = cellSlotStart[c] + (m - begin);
      slotOfSorted[k] = static_cast<std::uint32_t>(slot);
      sortedOfSlot[slot] = k;
      slotAtom[slot] = cells.sortedToOriginal[k];
      typeOfSlot[slot] = cells.type[k];
      if (fixedFrameworkSites && slotAtom[slot] >= frameworkStart) typeOfSlot[slot] |= 0x80000000u;
      buildPosition[4 * slot] = static_cast<float>(cells.wrappedX[k]);
      buildPosition[4 * slot + 1] = static_cast<float>(cells.wrappedY[k]);
      buildPosition[4 * slot + 2] = static_cast<float>(cells.wrappedZ[k]);
      buildPosition[4 * slot + 3] = bitsAsFloat(cells.moleculeId[k]);
    }
    for (std::size_t I = cellSlotStart[c] / clusterI; I < cellSlotStart[c + 1] / clusterI; ++I)
    {
      cellOfCluster[I] = static_cast<std::uint32_t>(c);
    }
  }

  // host staging for the new layout (mapped device buffers; dummy slots stay at 0)
  partDisplacement.assign(parts, 0.0);
  laneListsValid = false;
  outerCount.assign(iClusters + (dipoles.enabled() ? 1 : 0), 0);  // extra word for the dipole neighbour count
  laneCount.assign(iClusters * pairGroupSize, 0);
  hostPartials.assign(pairStride * iClusters, 0.0f);
  // no atoms (none yet, or the last one left): nothing to lay out or evaluate, and the device buffers may never
  // have been allocated; finishBuild, packPositions, enqueue and wait are no-ops and the results are zero
  if (padded == 0) return;

  // row and lane capacities: from the density on the first build, otherwise kept (grown on an overflow in
  // finishBuild / wait)
  const double density = static_cast<double>(numberOfAtoms) / box.volume;
  auto atomsWithin = [&](double reach) { return density * (4.0 / 3.0) * std::numbers::pi * reach * reach * reach; };
  if (blocksPerCluster == 0)
  {
    // plus the extent of a cluster
    blocksPerCluster =
        roundUp(std::max<std::size_t>(64, static_cast<std::size_t>(1.25 * atomsWithin(listCutoff + 4.0) / 4.0)), 32);
  }
  if (pairsPerLane == 0)
  {
    // a lane holds the pairs of one atom with the j-cluster slot b: a quarter of the atoms within the inner cutoff
    pairsPerLane = roundUp(
        std::max<std::size_t>(32, static_cast<std::size_t>(1.25 * atomsWithin(innerCutoff + 0.5) / clusterJ)), 32);
    parameters.pairsPerLane = static_cast<std::uint32_t>(pairsPerLane);
    parametersChanged = true;
  }

  const double3x3& cell = box.cell;
  matrixToFloats(cell, buildParameters.cell);
  matrixToFloats(inverseCell, buildParameters.inverseCell);
  buildParameters.listCutoffSquared = static_cast<float>(listCutoff * listCutoff);
  buildParameters.gridX = static_cast<std::uint32_t>(grid.x);
  buildParameters.gridY = static_cast<std::uint32_t>(grid.y);
  buildParameters.gridZ = static_cast<std::uint32_t>(grid.z);
  buildParameters.blocksPerCluster = static_cast<std::uint32_t>(blocksPerCluster);
  buildParameters.orthorhombic = isOrthorhombic(cell);
  buildParameters.firstFixed = static_cast<std::uint32_t>(frameworkStart);
  buildParameters.fixedCount = static_cast<std::uint32_t>(fixedFrameworkSites.value_or(0uz));

  // uploads (the host arrays stay untouched until finishBuild has waited for the device) and the build kernels
  ensureBuffers();
  ensureBlockBuffers();
  ensureLaneBuffers();
  if (residentMode)
  {
    // the dummy slots must read as 0 (the integrator's pack kernel writes the real slots only)
    zeroPositions.resize(4 * padded, 0.0f);
    context->write(positionBuffer.get(), 0, 4 * padded * sizeof(float), zeroPositions.data(), false);
  }
  else
  {
    // discard: the host fills the whole position range here and packs every atom's relative position before the
    // device reads either buffer
    mapInputs(true);
    std::fill(mappedPositions, mappedPositions + 4 * padded, 0.0f);
  }
  if (atomExclusionStart.size() != numberOfAtoms + 1)
  {
    throw std::runtime_error(
        "[Device pair kernel]: the intramolecular exclusions do not match the atoms (setExclusions not called)\n");
  }
  context->write(buildPositionBuffer.get(), 0, 4 * padded * sizeof(float), buildPosition.data(), false);
  context->write(slotAtomBuffer.get(), 0, padded * sizeof(std::uint32_t), slotAtom.data(), false);
  context->write(typeBuffer.get(), 0, padded * sizeof(std::uint32_t), typeOfSlot.data(), false);
  if (useBonded && numberOfAtoms > 0)
  {
    // the slot of every system atom (the polymer overlay reads the slot positions by atom)
    slotOfAtom.resize(numberOfAtoms);
    for (std::size_t k = 0; k < numberOfAtoms; ++k) slotOfAtom[cells.sortedToOriginal[k]] = slotOfSorted[k];
    context->write(slotOfAtomBuffer.get(), 0, numberOfAtoms * sizeof(std::uint32_t), slotOfAtom.data(), false);
  }
  context->write(cellSlotStartBuffer.get(), 0, (numberOfCells + 1) * sizeof(std::uint32_t), cellSlotStart.data(),
                 false);
  context->write(cellOfClusterBuffer.get(), 0, iClusters * sizeof(std::uint32_t), cellOfCluster.data(), false);
  writeBuildParameters(false);
  if (dipoles.enabled())
    dipoles.build(cells, box, buildPositionBuffer.get(), slotOfAtomBuffer.get(), buildParameterBuffer.get(),
                  outerCountBuffer.get(), static_cast<std::uint32_t>(iClusters));
  enqueueBuild();
  if (useMesh) mesh.setSlots(padded);
  if (useBonded)
  {
    bondedTopology.layout(cells.originalToSorted, referenceOfSorted);
    bonded.setLayout(padded);
  }
  context->flush();
}

void DeviceStep::enqueueBuild()
{
  const std::size_t iClusters = padded / clusterI;
  const std::size_t jClusters = padded / clusterJ;
  const std::uint32_t numberOfJClusters = static_cast<std::uint32_t>(jClusters);
  {
    const DeviceArg arguments[] = {DeviceArg::of(buildPositionBuffer.get()), DeviceArg::value(numberOfJClusters),
                                   DeviceArg::of(clusterMinBuffer.get()), DeviceArg::of(clusterMaxBuffer.get())};
    context->launch(boundsKernel, arguments, roundUp(std::max<std::size_t>(jClusters, 1), boundsGroupSize) / boundsGroupSize,
                    boundsGroupSize);
  }
  {
    const DeviceArg arguments[] = {
        DeviceArg::of(buildPositionBuffer.get()),  DeviceArg::of(slotAtomBuffer.get()),
        DeviceArg::of(exclusionStartBuffer.get()), DeviceArg::of(exclusionPartnerBuffer.get()),
        DeviceArg::of(cellSlotStartBuffer.get()),  DeviceArg::of(cellOfClusterBuffer.get()),
        DeviceArg::of(clusterMinBuffer.get()),     DeviceArg::of(clusterMaxBuffer.get()),
        DeviceArg::of(buildParameterBuffer.get()), DeviceArg::of(outerClusterBuffer.get()),
        DeviceArg::of(outerMaskBuffer.get()),      DeviceArg::of(outerCountBuffer.get())};
    context->launch(buildKernel, arguments, std::max<std::size_t>(iClusters, 1), pairGroupSize);
  }
  context->readResult(outerCountBuffer.get(), outerCount.size() * sizeof(std::uint32_t), outerCount.data());
  buildEvent = context->mark();
}

void DeviceStep::finishBuild()
{
  if (padded == 0)
  {
    builtTime += std::chrono::steady_clock::now() - buildStart;
    return;
  }
  for (;;)
  {
    context->wait(buildEvent);
    maximumRow = 0;
    outerBlocks = 0;
    for (const std::uint32_t count : std::span(outerCount).first(padded / clusterI))
    {
      maximumRow = std::max<std::size_t>(maximumRow, count);
      outerBlocks += count;
    }
    if (maximumRow <= blocksPerCluster) break;
    // a row overflowed: grow the rows and build again
    blocksPerCluster = roundUp(maximumRow + maximumRow / 4, 32);
    buildParameters.blocksPerCluster = static_cast<std::uint32_t>(blocksPerCluster);
    writeBuildParameters(true);
    ensureBlockBuffers();
    enqueueBuild();
  }
  if (dipoles.enabled()) dipoles.finishBuild(outerCount.back());
  parameters.blocksPerCluster = static_cast<std::uint32_t>(blocksPerCluster);
  parametersChanged = true;
  // the synchronous timing samples cost a few chain executions each: the first build and then every few builds
  sampleRequested = context->profiling && (builds == 1 || builds % sampleInterval == 0);
  builtTime += std::chrono::steady_clock::now() - buildStart;
}

void DeviceStep::ensureBuffers()
{
  const std::size_t iClusters = padded / clusterI;
  const std::size_t cellEntries = cellSlotStart.size();
  const std::size_t numberOfAtoms = slotOfSorted.size();
  bool blocksAffected = false;
  if (padded > slotCapacity)
  {
    // the host pointers into the slot buffers end with them
    unmapHost();
    slotCapacity = roundUp(padded + padded / 4, clusterI);
    positionBuffer.allocate(*context, slotCapacity * 4 * sizeof(float), DeviceMemory::Shared);
    buildPositionBuffer.allocate(*context, slotCapacity * 4 * sizeof(float), DeviceMemory::Device);
    slotAtomBuffer.allocate(*context, slotCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
    typeBuffer.allocate(*context, slotCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
    forceBuffer.allocate(*context, slotCapacity * 4 * sizeof(float), DeviceMemory::Shared);
    clusterMinBuffer.allocate(*context, (slotCapacity / clusterJ) * 4 * sizeof(float), DeviceMemory::Device);
    clusterMaxBuffer.allocate(*context, (slotCapacity / clusterJ) * 4 * sizeof(float), DeviceMemory::Device);
    compactReferenceBuffer.allocate(*context, slotCapacity * 4 * sizeof(float), DeviceMemory::Device);
  }
  if (useBonded)
  {
    const std::size_t needed = 4 * numberOfAtoms * relativePlanes();
    if (needed > relativeCapacity)
    {
      if (mappedRelative != nullptr) context->unmap(relativeBuffer.get());
      mappedRelative = nullptr;
      mappedRelativeFloats = 0;
      relativeCapacity = needed + needed / 4;
      relativeBuffer.allocate(*context, relativeCapacity * sizeof(float), DeviceMemory::Shared);
    }
    if (numberOfAtoms > slotOfAtomCapacity)
    {
      slotOfAtomCapacity = numberOfAtoms + numberOfAtoms / 4 + 1;
      slotOfAtomBuffer.allocate(*context, slotOfAtomCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
    }
  }
  if (iClusters > iClusterCapacity)
  {
    iClusterCapacity = iClusters + iClusters / 4 + 1;
    cellOfClusterBuffer.allocate(*context, iClusterCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
    outerCountBuffer.allocate(*context, (iClusterCapacity + 1) * sizeof(std::uint32_t), DeviceMemory::Device);
    laneCountBuffer.allocate(*context, iClusterCapacity * pairGroupSize * sizeof(std::uint32_t),
                             DeviceMemory::Device);
    partialBuffer.allocate(*context, iClusterCapacity * pairStride * sizeof(float), DeviceMemory::Device);
    blocksAffected = true;
  }
  if (cellEntries > cellCapacity)
  {
    cellCapacity = cellEntries + cellEntries / 4;
    cellSlotStartBuffer.allocate(*context, cellCapacity * sizeof(std::uint32_t), DeviceMemory::Device);
  }
  if (blocksAffected)
  {
    // the rows and lane lists are allocated for iClusterCapacity i-clusters
    blockWords = 0;
    laneWords = 0;
  }
}

void DeviceStep::ensureBlockBuffers()
{
  const std::size_t required = iClusterCapacity * blocksPerCluster;
  if (required <= blockWords) return;
  blockWords = required;
  outerClusterBuffer.allocate(*context, blockWords * sizeof(std::uint32_t), DeviceMemory::Device);
  outerMaskBuffer.allocate(*context, blockWords * sizeof(std::uint32_t), DeviceMemory::Device);
}

void DeviceStep::ensureLaneBuffers()
{
  const std::size_t required = iClusterCapacity * pairGroupSize * pairsPerLane;
  if (required <= laneWords) return;
  laneWords = required;
  pairListBuffer.allocate(*context, laneWords * sizeof(std::uint32_t), DeviceMemory::Device);
}

void DeviceStep::enqueueCompaction()
{
  const DeviceArg arguments[] = {DeviceArg::of(positionBuffer.get()),   DeviceArg::of(outerClusterBuffer.get()),
                                 DeviceArg::of(outerMaskBuffer.get()),  DeviceArg::of(outerCountBuffer.get()),
                                 DeviceArg::of(parameterBuffer.get()),  DeviceArg::of(pairListBuffer.get()),
                                 DeviceArg::of(laneCountBuffer.get())};
  context->launch(compactKernel, arguments, std::max<std::size_t>(padded / clusterI, 1), pairGroupSize);
}

void DeviceStep::enqueuePairs()
{
  const DeviceArg arguments[] = {DeviceArg::of(positionBuffer.get()),  DeviceArg::of(typeBuffer.get()),
                                 DeviceArg::of(pairListBuffer.get()),  DeviceArg::of(laneCountBuffer.get()),
                                 DeviceArg::of(lennardJonesBuffer.get()), DeviceArg::of(parameterBuffer.get()),
                                 DeviceArg::of(forceBuffer.get()),     DeviceArg::of(partialBuffer.get())};
  context->launch(pairKernel, arguments, std::max<std::size_t>(padded / clusterI, 1), pairGroupSize);
}

void DeviceStep::enqueueMesh()
{
  mesh.enqueue(positionBuffer.get(), forceBuffer.get(), true, slotOfAtomBuffer.get());
}

void DeviceStep::enqueueBonded()
{
  bonded.enqueue(relativeBuffer.get(), slotAtomBuffer.get(), forceBuffer.get());
}

void DeviceStep::enqueuePolymer()
{
  // the box, cutoffs, Ewald and switching parameters of the pair kernel (updateParameters ran for this step)
  DevicePolymerPairSetup setup{};
  std::copy(std::begin(parameters.cell), std::end(parameters.cell), std::begin(setup.cell));
  std::copy(std::begin(parameters.inverseCell), std::end(parameters.inverseCell), std::begin(setup.inverseCell));
  setup.cutOffVDWSquared = parameters.cutOffVDWSquared;
  setup.cutOffChargeSquared = parameters.cutOffChargeSquared;
  setup.alpha = parameters.alpha;
  setup.coulombFactor = parameters.coulombFactor;
  setup.useCharge = parameters.useCharge;
  setup.fourier = bondedFourier ? 1u : 0u;
  setup.orthorhombic = parameters.orthorhombic;
  setup.switchMode = parameters.switchMode;
  setup.switchDistanceSquared = parameters.switchDistanceSquared;
  setup.switchDistance = parameters.switchDistance;
  setup.switchInverseWidth = parameters.switchInverseWidth;
  setup.switchInverseCutOff3 = parameters.switchInverseCutOff3;
  setup.switchA12 = parameters.switchA12;
  setup.switchA6 = parameters.switchA6;
  polymer.setPairSetup(setup);
  polymer.enqueue(positionBuffer.get(), slotOfAtomBuffer.get(), relativeBuffer.get(), bonded.moleculeOfAtom(),
                  bonded.moleculeCenter(), forceBuffer.get());
}

void DeviceStep::packPositions(std::size_t part, std::span<const std::uint32_t> sortedAtoms, const CellList& cells,
                               const SimulationBox& box)
{
  if (padded == 0) return;
  const double3x3& cell = box.cell;
  float* out = mappedPositions;
  float* relativeOut = mappedRelative;
  const bool track = pruning() && laneListsValid;
  const float* reference = listPositions.data();
  // the displacement that spends the prune skin is measured against the compaction positions transported with the
  // cell, p - H(t) H(t_c)^{-1} p_c (as on the host): the raw p - p_c misses an atom that holds its place while a
  // barostat contracts the cell around it
  const double3x3 transport = box.cell * inverseCellAtCompaction;
  const std::span<const std::uint32_t> referenceAtoms =
      useBonded ? std::span<const std::uint32_t>(referenceOfSorted) : std::span<const std::uint32_t>{};
  double maximum = 0.0;
  for (const std::uint32_t k : sortedAtoms)
  {
    const int3 w = cells.wrap[k];
    const double tx = cell.ax * static_cast<double>(w.x) + cell.bx * static_cast<double>(w.y) +
                      cell.cx * static_cast<double>(w.z);
    const double ty = cell.ay * static_cast<double>(w.x) + cell.by * static_cast<double>(w.y) +
                      cell.cy * static_cast<double>(w.z);
    const double tz = cell.az * static_cast<double>(w.x) + cell.bz * static_cast<double>(w.y) +
                      cell.cz * static_cast<double>(w.z);
    const std::size_t offset = 4 * static_cast<std::size_t>(slotOfSorted[k]);
    float* slot = out + offset;
    slot[0] = static_cast<float>(cells.x[k] - tx);
    slot[1] = static_cast<float>(cells.y[k] - ty);
    slot[2] = static_cast<float>(cells.z[k] - tz);
    slot[3] = static_cast<float>(cells.charge[k]);
    if (track)
    {
      const double3 transported =
          transport * double3(static_cast<double>(reference[offset]), static_cast<double>(reference[offset + 1]),
                              static_cast<double>(reference[offset + 2]));
      const double dx = static_cast<double>(slot[0]) - transported.x;
      const double dy = static_cast<double>(slot[1]) - transported.y;
      const double dz = static_cast<double>(slot[2]) - transported.z;
      // (every position here is finite, so no value is lost in this maximum: the engine packs positions that
      // CellList::refreshPositionsAndCheck has just read, and that check asks for the rebuild when one is not
      // finite, whose binning stops the run before anything is packed)
      maximum = std::max(maximum, dx * dx + dy * dy + dz * dz);
    }
    if (useBonded)
    {
      // relative to the first atom of the molecule, in double: the bonded terms see ~1e-7 A of rounding; stored
      // per atom in the system order (the atoms of a molecule consecutive) with the charge
      const std::uint32_t r = referenceAtoms[k];
      float* relative = relativeOut + 4 * static_cast<std::size_t>(cells.sortedToOriginal[k]);
      relative[0] = static_cast<float>(cells.x[k] - cells.x[r]);
      relative[1] = static_cast<float>(cells.y[k] - cells.y[r]);
      relative[2] = static_cast<float>(cells.z[k] - cells.z[r]);
      relative[3] = slot[3];
      if (dipoles.enabled())
      {
        const auto stride = 4 * slotOfSorted.size();
        const volatile float hx = slot[0];
        relative[stride] = static_cast<float>((cells.x[k] - tx) - static_cast<double>(hx));
        const volatile float hy = slot[1];
        relative[stride + 1] = static_cast<float>((cells.y[k] - ty) - static_cast<double>(hy));
        const volatile float hz = slot[2];
        relative[stride + 2] = static_cast<float>((cells.z[k] - tz) - static_cast<double>(hz));
        relative[stride + 3] = 0.0f;
      }
    }
  }
  partDisplacement[part] = maximum;
}

void DeviceStep::updateParameters(const SimulationBox& box)
{
  float cellValues[9];
  float inverseValues[9];
  matrixToFloats(box.cell, cellValues);
  matrixToFloats(box.inverseCell, inverseValues);
  const std::uint32_t orthorhombic = isOrthorhombic(box.cell);
  bool changed = parametersChanged || parameters.orthorhombic != orthorhombic;
  for (std::size_t k = 0; k < 9; ++k)
  {
    changed = changed || parameters.cell[k] != cellValues[k] || parameters.inverseCell[k] != inverseValues[k];
  }
  if (!changed) return;
  std::copy(std::begin(cellValues), std::end(cellValues), std::begin(parameters.cell));
  std::copy(std::begin(inverseValues), std::end(inverseValues), std::begin(parameters.inverseCell));
  parameters.orthorhombic = orthorhombic;
  parametersChanged = false;
  writeParameters(false);
}

// the pair kernel, the mesh and bonded chains and the read-back of the partial sums
void DeviceStep::enqueueChain()
{
  enqueuePairs();
  // Overlap the pair kernel with recording the mesh and bonded chains.
  context->flush();
  if (compactedThisStep)
  {
    context->read(laneCountBuffer.get(), 0, laneCount.size() * sizeof(std::uint32_t), laneCount.data());
  }
  if (useMesh) enqueueMesh();
  // Include charge reaction forces before the bonded chain applies its molecular virial correction.
  if (dipoles.enabled())
  {
    if (sampleRequested) dipoles.profile = {.enabled = true};
    dipoles.enqueueField(positionBuffer.get(), relativeBuffer.get(), slotOfAtomBuffer.get(), forceBuffer.get(),
                         mesh, bonded);
  }
  if (useBonded) enqueueBonded();
  if (dipoles.enabled())
  {
    dipoles.enqueueForces(positionBuffer.get(), relativeBuffer.get(), slotOfAtomBuffer.get(), forceBuffer.get(),
                          mesh, bonded);
    auto& p = dipoles.profile;
    if (sampleRequested)
    {
      p.enabled = false;
      sampledFieldTime = p.hostField + p.probes + p.field + p.spread + p.forward + p.influence + p.backward + p.reaction;
      sampledDipoleTime = p.hostForces + p.pairs + p.gather;
    }
  }
  if (usePolymer) enqueuePolymer();
  if (!bondedTopology.frameworkRotors.empty())
    bonded.enqueueRotorVirial(relativeBuffer.get(), slotOfAtomBuffer.get(), forceBuffer.get());
  // the forces are complete here: download them into the host copy in stream order, so that mapping them after
  // the wait for the step needs no further transfer or synchronization (the resident integrator keeps them on
  // the device)
  if (!residentMode) context->readback(forceBuffer.get(), 4 * padded * sizeof(float));
  enqueueForceRead();
  if (usePolymer) polymer.enqueueRead();
  // The resident kick marks and submits the whole chain, including the result reads.
  if (!residentMode)
  {
    stepEvent = context->mark();
    context->flush();
  }
}

DeviceKernel DeviceStep::reductionKernel(std::string_view name)
{
  const std::string source = std::string(deviceKernelDoubleFloatSource) + deviceKernelSampleReductionSource;
  return context->compileKernel("componentReduction", source.c_str(), DeviceMath::Strict, name);
}

void DeviceStep::enqueueForceRead()
{
  // Stream all five reductions into a single transfer. Keep the direct
  // reads for small inputs and for the nonresident path with host forces.
  forceOffsets = {};
  forceWords = 0;
  if (residentMode && useMesh && useBonded && dipoles.enabled())
  {
    const std::array rows{pairRows(), mesh.partialRows(), bonded.termRows(), bonded.atomRows(), dipoles.partialRows()};
    for (const auto& r : rows) forceWords += r.rows * r.columns;
    if (forceWords >= DevicePartialRows::minimumWords && forceWords <= std::numeric_limits<std::uint32_t>::max() / 2)
    {
      if (!reduceForceKernel) reduceForceKernel = reductionKernel("reduceForces");
      std::array<DevicePartialRows::Descriptor, 5> desc{};
      std::uint32_t groups = 0;
      for (std::size_t i = 0; i < rows.size(); ++i)
      {
        const auto& r = rows[i];
        desc[i] = r.descriptor(groups, forceOffsets[i]);
        groups += static_cast<std::uint32_t>(r.groups());
        forceOffsets[i+1] = forceOffsets[i] + r.compactSize();
      }
      if (!forceSumBuffer || forceOffsets.back() > forceSums.size())
      {
        forceSums.resize(forceOffsets.back() + forceOffsets.back() / 4);
        forceSumBuffer.allocate(*context, forceSums.size() * sizeof(float), DeviceMemory::Device);
      }
      const auto offset = static_cast<std::uint32_t>(rows[3].offset);
      constexpr auto chunk = static_cast<std::uint32_t>(DevicePartialRows::chunk);
      const DeviceArg args[] = {DeviceArg::of(rows[0].source), DeviceArg::of(rows[1].source),
                                DeviceArg::of(rows[2].source), DeviceArg::of(rows[4].source),
                                DeviceArg::of(forceSumBuffer.get()), DeviceArg::value(desc[0]), DeviceArg::value(desc[1]),
                                DeviceArg::value(desc[2]), DeviceArg::value(desc[3]), DeviceArg::value(desc[4]),
                                DeviceArg::value(offset), DeviceArg::value(chunk)};
      context->launch(reduceForceKernel, args, groups, 32);
      context->readResult(forceSumBuffer.get(), forceOffsets.back() * sizeof(float), forceSums.data());
      return;
    }
  }
  context->readResult(partialBuffer.get(), hostPartials.size() * sizeof(float), hostPartials.data());
  if (useMesh) mesh.enqueueRead();
  if (useBonded) bonded.enqueueRead();
  if (dipoles.enabled()) dipoles.enqueueRead();
}

bool DeviceStep::pruneSkinExhausted(double pruneSkin, double innerCutoff, double shortening, double displacementSquared)
{
  const double budget = pruneSkin - innerCutoff * shortening;
  // (a displacement that is not finite has used every skin: no comparison holds for a value that is no number,
  // and the compacted lists were kept for an atom whose position is not finite)
  return budget <= 0.0 || !isFiniteValue(displacementSquared) || displacementSquared > 0.25 * budget * budget;
}

bool DeviceStep::compactionDue(const SimulationBox& box, double displacementSquared) const
{
  return pruneSkinExhausted(pruneSkin, innerCutoff, CellList::largestShortening(box.cell, inverseCellAtCompaction),
                            displacementSquared);
}

void DeviceStep::enqueue(const SimulationBox& box)
{
  if (padded == 0) return;
  // compact the lane lists when the outer list is new or (with pruning) an atom moved more than prune skin / 2
  // since the last compaction
  bool compact = !laneListsValid;
  if (pruning())
  {
    for (const double displacement : partDisplacement) compact = compact || compactionDue(box, displacement);
  }
  if (compact) listPositions.assign(mappedPositions, mappedPositions + 4 * padded);
  // the mapped host pointers must not be live while the device uses the buffers
  unmapHost();
  enqueueStep(box, compact);
}

void DeviceStep::setResident(bool resident)
{
  if (resident == residentMode) return;
  residentMode = resident;
  // the reference positions of the compaction live on the other side after a switch: compact at the next step
  laneListsValid = false;
  if (resident)
  {
    unmapHost();
  }
  else if (padded > 0)
  {
    // the resident integrator wrote the positions on the device: fetch them into the host copies
    mapForces();
    mapInputs(false);
  }
}

DeviceStep::ResidentTargets DeviceStep::residentTargets() const
{
  ResidentTargets targets{};
  targets.positions = positionBuffer.get();
  targets.forces = forceBuffer.get();
  targets.relative = relativeBuffer.get();
  targets.buildPositions = buildPositionBuffer.get();
  targets.compactReference = compactReferenceBuffer.get();
  targets.relativePlanes = relativePlanes();
  return targets;
}

void DeviceStep::enqueueResident(const SimulationBox& box, bool compactionDue)
{
  if (padded == 0) return;
  const bool compact = !laneListsValid || (pruning() && compactionDue);
  if (compact)
  {
    // the reference positions of the compaction stay on the device
    context->copy(positionBuffer.get(), 0, compactReferenceBuffer.get(), 0, 4 * padded * sizeof(float));
  }
  enqueueStep(box, compact);
}

void DeviceStep::enqueueStep(const SimulationBox& box, bool compact)
{
  updateParameters(box);
  if (useMesh) mesh.updateBox(box);
  if (useBonded) bonded.setBox(parameters.cell, parameters.inverseCell, parameters.orthorhombic);
  // Positions do not change on a lane overflow retry. Build the dipole sites once, before
  // the mesh timing samples and the force chain that can be replayed.
  if (dipoles.enabled())
  {
    bonded.setCutoffCell(box.cell);
    dipoles.enqueueSites(positionBuffer.get(), relativeBuffer.get(), slotOfAtomBuffer.get(), mesh, bonded);
  }

  compactedThisStep = compact;
  if (compact)
  {
    inverseCellAtCompaction = box.inverseCell;
    laneListsValid = true;
    ++compactions;
  }

  // Use the fastest of three synchronous samples to reduce the effect of GPU clock ramp-up.
  auto timedChain = [&](auto&& enqueueWork) -> std::chrono::duration<double>
  {
    std::chrono::duration<double> best = std::chrono::duration<double>::max();
    for (std::size_t run = 0; run < 3; ++run)
    {
      best = std::min(best, context->profile(enqueueWork));
    }
    return best;
  };

  const auto profileStart = sampleRequested ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
  // the mesh chain and the bonded kernel add to the forces: their timing samples run before the pair kernel,
  // which overwrites the forces of every slot
  if (sampleRequested)
  {
    if (useMesh)
    {
      if (!meshProfiled) mesh.profile(positionBuffer.get(), forceBuffer.get());
      sampledMeshTime = timedChain([&] { enqueueMesh(); });
      meshProfiled = true;
    }
    if (useBonded)
    {
      // the polymer overlay (when present) is counted with the bonded terms
      sampledBondedTime = timedChain(
          [&]
          {
            enqueueBonded();
            if (usePolymer) enqueuePolymer();
          });
    }
  }

  if (compact)
  {
    if (sampleRequested)
    {
      sampledPruneTime = timedChain([&] { enqueueCompaction(); });
    }
    else
    {
      enqueueCompaction();
    }
    prunedTime += sampledPruneTime;
  }

  // Extrapolate the last sample until the next profiled build.
  if (sampleRequested)
  {
    sampledKernelTime = timedChain([&] { enqueuePairs(); });
    diagnosticTime += std::chrono::steady_clock::now() - profileStart;
  }
  if (useMesh) meshedTime += sampledMeshTime;
  if (useBonded) bondedRunTime += sampledBondedTime;
  enqueueChain();
  sampleRequested = false;
}

DeviceStep::Results DeviceStep::wait(const std::function<DeviceEvent()>& afterRetry, DeviceEvent kick)
{
  if (residentMode && !afterRetry)
    throw std::logic_error("[Device step]: resident results require the kick completion and retry callback");
  if (padded == 0)
  {
    ++steps;
    return Results{};
  }
  Results results{};
  for (;;)
  {
    const auto completion = residentMode ? kick : stepEvent;
    if (completion.sequence)
    {
      const auto start = std::chrono::steady_clock::now();
      context->wait(completion);
      results.waitTime += std::chrono::steady_clock::now() - start;
    }
    if (!compactedThisStep) break;
    // the lane counts of the compaction: the statistics, and the overflow check (a lane beyond its capacity:
    // grow the lists, compact again and evaluate the step again)
    std::size_t maximumLane = 0;
    std::size_t total = 0;
    for (const std::uint32_t count : laneCount)
    {
      maximumLane = std::max<std::size_t>(maximumLane, count);
      total += count;
    }
    listedPairs = total / 2;
    if (maximumLane <= pairsPerLane) break;
    pairsPerLane = roundUp(maximumLane + maximumLane / 4, 32);
    parameters.pairsPerLane = static_cast<std::uint32_t>(pairsPerLane);
    writeParameters(true);
    ensureLaneBuffers();
    enqueueCompaction();
    enqueueChain();
    if (afterRetry) kick = afterRetry();
  }
  compactedThisStep = false;
  kernelTime += sampledKernelTime;
  ++steps;
  if (!residentMode)
  {
    // the forces were read back at the end of the chain (waited for above); the inputs were last written by the host
    mapForces();
    mapInputs(true);
  }

  // every pair is counted from both clusters: half the sums
  double sums[pairPartials + 4] = {};
  pairRows().sum(sums, hostPartials, forceSlice(0));
  // Only the host row contributes to each cross pair. Like-like pairs occur in both directions.
  results.frameworkVDW = sums[11];
  results.frameworkCharge = sums[12];
  results.energyVDW = 0.5 * sums[0];
  results.energyCharge = 0.5 * sums[1];
  results.pairStrain.ax = 0.5 * sums[2];
  results.pairStrain.bx = 0.5 * sums[3];
  results.pairStrain.cx = 0.5 * sums[4];
  results.pairStrain.ay = 0.5 * sums[5];
  results.pairStrain.by = 0.5 * sums[6];
  results.pairStrain.cy = 0.5 * sums[7];
  results.pairStrain.az = 0.5 * sums[8];
  results.pairStrain.bz = 0.5 * sums[9];
  results.pairStrain.cz = 0.5 * sums[10];
  if (useMesh)
  {
    mesh.collect(results.reciprocalEnergy, results.reciprocalStrain, results.singleIonSum, results.singleIonStrain, forceSlice(1));
    sampleReciprocal = results.reciprocalEnergy;  // before the rigid host potential is added
  }
  if (useBonded) results.bonded = bonded.collect(dipoles.enabled(), forceSlice(2), forceSlice(3));
  results.bonded.intraVDW += 0.5 * sums[13];
  results.bonded.intraCoulomb += 0.5 * sums[14];
  if (dipoles.enabled())
    dipoles.collect(results.energyCharge, results.bonded.exclusion, results.polarization,
                    results.pairStrain, results.frameworkVDW, results.frameworkCharge, results.reciprocalEnergy,
                    results.bonded.intraCoulomb, forceSlice(4));
  if (usePolymer)
  {
    results.polymer = polymer.collect();
    sampleRetypeVDW = results.polymer.intraVDW;
    sampleLinkCorrection = results.polymer.linkCorrection;
  }
  return results;
}

std::string DeviceStep::timingReport() const
{
  std::string text = std::format("    diagnostic replay wall time: {:.6f} [s]\n", diagnosticTime.count());
  if (context->profiling)
    text += std::format("    device stages (sampled, ms): pairs {:.6f}, mesh {:.6f}, {} polarization {:.6f}, "
                        "bonded {:.6f}, dipole forces {:.6f}\n",
                        1e3 * sampledKernelTime.count(), 1e3 * sampledMeshTime.count(),
                        dipoles.usesMutualPolarization() ? "mutual" : "direct", 1e3 * sampledFieldTime.count(),
                        1e3 * sampledBondedTime.count(), 1e3 * sampledDipoleTime.count());
  if (context->profiling && dipoles.enabled())
  {
    const auto& p = dipoles.profile;
    text += std::format("    dipole stages (sampled, ms): host field {:.6f}, probes {:.6f}, field {:.6f}, "
                        "spread {:.6f}, forward {:.6f}, influence {:.6f}, backward {:.6f}, reaction {:.6f}, "
                        "host forces {:.6f}, pairs {:.6f}, gather {:.6f}\n",
                        1e3 * p.hostField.count(), 1e3 * p.probes.count(), 1e3 * p.field.count(), 1e3 * p.spread.count(),
                        1e3 * p.forward.count(), 1e3 * p.influence.count(), 1e3 * p.backward.count(),
                        1e3 * p.reaction.count(), 1e3 * p.hostForces.count(), 1e3 * p.pairs.count(), 1e3 * p.gather.count());
  }
  if (forceOffsets.back())
    text += std::format("    force partials: {} bytes to {} bytes in one read\n",
                        forceWords * sizeof(float), forceOffsets.back() * sizeof(float));
  if (sampleCalls)
  {
    const double scale = 1e3 / static_cast<double>(sampleCalls);
    text += std::format("    component sampling (ms/call): submit {:.6f}, wait {:.6f}, collect {:.6f}, "
                        "real-space readback {} bytes\n", scale * sampleSubmit.count(), scale * sampleWait.count(),
                        scale * sampleCollect.count(), sampleReadbackBytes());
    if (useMesh && context->profiling && mesh.sampleTransforms())
      text += std::format("    component reciprocal stages (sampled, ms): spread and FFTs {:.6f}, products {:.6f}\n",
                          1e3 * mesh.guestFFTTime.count(), 1e3 * mesh.guestProductTime.count());
  }
  return text;
}

std::string DeviceStep::status() const
{
  std::string result;
  result += std::format("    pair kernel: {} cluster {} x {} (single precision) Lennard-Jones{} on {}\n",
                        pairDeviceName(deviceKind), clusterI, clusterJ,
                        parameters.useCharge ? " + analytic Ewald real space" : "", context->deviceName());
  const std::size_t iClusters = padded / clusterI;
  result += std::format(
      "    device list: {} atoms in {} slots ({} i-clusters in {} x {} x {} cells), rows of {} "
      "blocks, {} builds on the device\n",
      slotOfSorted.size(), padded, iClusters, grid.x, grid.y, grid.z, blocksPerCluster, builds);
  result +=
      std::format("    blocks: {} in the outer list ({:.1f} per i-cluster); lane lists of {} entries: {} pairs",
                  outerBlocks, iClusters > 0 ? static_cast<double>(outerBlocks) / static_cast<double>(iClusters) : 0.0,
                  pairsPerLane, listedPairs);
  if (pruning())
  {
    result += std::format(" within cutoff + {:.3f} A ({} compactions)\n", pruneSkin, compactions);
  }
  else
  {
    result += " (no pruning: compacted once per build)\n";
  }
  if (useMesh) result += mesh.status();
  if (!sampleRows.empty())
    result += std::format("    component sampling: {} bonded groups in {} launch, {} device reduction groups, "
                          "{} bytes read back for real space\n", sampleTermGroups, sampleTermGroups ? 1 : 0,
                          reductionGroups, sampleReadbackBytes());
  if (dipoles.enabled())
    result += std::format("    {} bond dipoles on the device, shared mesh and GPU-built neighbour lists\n",
                          dipoles.size());
  if (dipoles.usesMutualPolarization())
  {
    result += "    resident mutual polarization PCG with reaction mesh\n";
    if (dipoles.tightMutualTolerance())
      result += "    Warning: GPU PCG reports a single-precision recursive residual. A PolarizationTolerance below "
                "1e-6 may overstate accuracy or prevent convergence.\n";
  }
  else if (dipoles.usesReactionMesh() && sampledFieldTime.count() > 0.0)
    result += std::format("    direct polarization including reaction mesh (sampled, ms): {:.3f}\n",
                          1e3 * sampledFieldTime.count());
  if (useBonded) result += bonded.status();
  if (usePolymer) result += polymer.status();
  return result;
}

void DeviceStep::unmapHost()
{
  if (mappedPositions != nullptr) context->unmap(positionBuffer.get());
  if (mappedRelative != nullptr) context->unmap(relativeBuffer.get());
  if (mappedForces != nullptr) context->unmap(forceBuffer.get());
  mappedPositions = nullptr;
  mappedRelative = nullptr;
  mappedForces = nullptr;
  mappedPositionFloats = mappedRelativeFloats = mappedForceFloats = 0;
}

void DeviceStep::mapInputs(bool discard)
{
  if (padded > 0 && (mappedPositions == nullptr || mappedPositionFloats < 4 * padded))
  {
    if (mappedPositions != nullptr) context->unmap(positionBuffer.get());
    mappedPositionFloats = 4 * padded;
    mappedPositions =
        static_cast<float*>(context->map(positionBuffer.get(), 4 * padded * sizeof(float), true, discard));
  }
  if (useBonded && !slotOfSorted.empty())
  {
    const std::size_t floats = 4 * slotOfSorted.size() * relativePlanes();
    if (mappedRelative == nullptr || mappedRelativeFloats < floats)
    {
      if (mappedRelative != nullptr) context->unmap(relativeBuffer.get());
      mappedRelativeFloats = floats;
      mappedRelative =
          static_cast<float*>(context->map(relativeBuffer.get(), floats * sizeof(float), true, discard));
    }
  }
}

void DeviceStep::mapForces()
{
  if (padded > 0 && (mappedForces == nullptr || mappedForceFloats < 4 * padded))
  {
    if (mappedForces != nullptr) context->unmap(forceBuffer.get());
    mappedForceFloats = 4 * padded;
    mappedForces =
        static_cast<const float*>(context->map(forceBuffer.get(), 4 * padded * sizeof(float), false, false));
  }
}
