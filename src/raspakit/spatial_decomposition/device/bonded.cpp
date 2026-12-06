module;

module spatial_decomposition_device_bonded;

import std;

import double3;
import double3x3;
import spatial_decomposition_device_context;
import spatial_decomposition_device_kernels;
import spatial_decomposition_device_bonded_topology;

namespace
{
constexpr std::size_t groupSize = 64;     // BONDED_GROUP and TERM_GROUP of the kernel source
constexpr std::size_t atomPartials = 20;  // ATOM_PARTIALS
constexpr std::size_t termPartials = 16;  // TERM_PARTIALS
constexpr std::size_t termStrain = 6;     // TERM_STRAIN: the image-shift strain of the scaled pairs

std::size_t roundUp(std::size_t value, std::size_t multiple) { return ((value + multiple - 1) / multiple) * multiple; }

// blocking upload of a static table (complete before the step uses it)
template <typename Value>
void uploadTable(DeviceContext& context, DeviceBufferOwner& buffer, const std::vector<Value>& values)
{
  buffer.allocate(context, values.size() * sizeof(Value), DeviceMemory::Device);
  if (!values.empty()) context.write(buffer.get(), 0, values.size() * sizeof(Value), values.data(), true);
}
}  // namespace

void DeviceBonded::initialize(DeviceContext& deviceContext)
{
  context = &deviceContext;
  termKernel = context->compileKernel("bonded", deviceKernelBondedSource, DeviceMath::Relaxed, "bondedTerms");
  centerKernel = context->compileKernel("bonded", deviceKernelBondedSource, DeviceMath::Relaxed, "bondedCenters");
  atomKernel = context->compileKernel("bonded", deviceKernelBondedSource, DeviceMath::Relaxed, "bondedAtoms");
  parameterBuffer.allocate(*context, sizeof(Parameters), DeviceMemory::Device);
}

void DeviceBonded::setTopology(const BondedTopology& topology)
{
  numberOfMolecules = topology.molecules.size();
  numberOfTerms = topology.terms.size();
  chargeSquaredSum = topology.chargeSquaredSum;
  exclusionChargeProductSum = topology.exclusionChargeProductSum;
  parameters.numberOfInstances = static_cast<std::uint32_t>(topology.numberOfInstances);
  parametersChanged = true;
  termGroups = roundUp(std::max<std::size_t>(topology.numberOfInstances, 1), groupSize) / groupSize;
  centerGroups = roundUp(std::max<std::size_t>(numberOfMolecules, 1), groupSize) / groupSize;

  uploadTable(*context, termsBuffer, topology.terms);
  uploadTable(*context, gradientOffsetBuffer, topology.gradientOffset);
  uploadTable(*context, atomGradientStartBuffer, topology.atomGradientStart);
  uploadTable(*context, atomGradientsBuffer, topology.atomGradients);
  uploadTable(*context, exclusionStartBuffer, topology.exclusionStart);
  uploadTable(*context, exclusionPartnersBuffer, topology.exclusionPartners);
  uploadTable(*context, instanceMoleculeBuffer, topology.instanceMolecule);
  uploadTable(*context, moleculeInfoBuffer, topology.molecules);
  uploadTable(*context, moleculeOfAtomBuffer, topology.moleculeOfAtom);
  uploadTable(*context, massBuffer, topology.massOfAtom);
  moleculeCenterBuffer.allocate(*context, std::max<std::size_t>(numberOfMolecules, 1) * 4 * sizeof(float),
                                DeviceMemory::Device);
  termGradientBuffer.allocate(*context, topology.numberOfGradients * 4 * sizeof(float), DeviceMemory::Device);
}

void DeviceBonded::setParameters(double alpha, double factor, bool useCharge, bool fourier, double cutOffVDW,
                                 double cutOffCharge)
{
  alphaValue = alpha;
  conversionFactor = factor;
  parameters.cutOffVDWSquared = static_cast<float>(cutOffVDW * cutOffVDW);
  parameters.cutOffChargeSquared = static_cast<float>(cutOffCharge * cutOffCharge);
  parameters.alpha = static_cast<float>(alpha);
  parameters.twoAlphaOverSqrtPi = static_cast<float>(2.0 * alpha * std::numbers::inv_sqrtpi);
  parameters.selfPrefactor = static_cast<float>(conversionFactor * alpha * std::numbers::inv_sqrtpi);
  parameters.coulombFactor = static_cast<float>(conversionFactor);
  parameters.useCharge = useCharge ? 1u : 0u;
  parameters.fourier = fourier ? 1u : 0u;
  parametersChanged = true;
}

void DeviceBonded::setSwitching(const LennardJonesSwitching& switching)
{
  parameters.switchMode = switching.mode;
  parameters.switchDistanceSquared = static_cast<float>(switching.distanceSquared);
  parameters.switchDistance = static_cast<float>(switching.distance);
  parameters.switchInverseWidth = static_cast<float>(switching.inverseWidth);
  parameters.switchInverseCutOff3 = static_cast<float>(switching.inverseCutOff3);
  parameters.switchA12 = static_cast<float>(switching.a12);
  parameters.switchA6 = static_cast<float>(switching.a6);
  parametersChanged = true;
}

void DeviceBonded::setAlpha(double alpha)
{
  alphaValue = alpha;
  const float value = static_cast<float>(alpha);
  if (value == parameters.alpha) return;
  parameters.alpha = value;
  parameters.twoAlphaOverSqrtPi = static_cast<float>(2.0 * alpha * std::numbers::inv_sqrtpi);
  parameters.selfPrefactor = static_cast<float>(conversionFactor * alpha * std::numbers::inv_sqrtpi);
  parametersChanged = true;
}

void DeviceBonded::setBox(const float (&cell)[9], const float (&inverseCell)[9], std::uint32_t orthorhombic)
{
  bool changed = parameters.orthorhombic != orthorhombic;
  for (std::size_t k = 0; k < 9; ++k)
  {
    changed = changed || parameters.cell[k] != cell[k] || parameters.inverseCell[k] != inverseCell[k];
  }
  if (!changed) return;
  std::copy(std::begin(cell), std::end(cell), std::begin(parameters.cell));
  std::copy(std::begin(inverseCell), std::end(inverseCell), std::begin(parameters.inverseCell));
  parameters.orthorhombic = orthorhombic;
  parametersChanged = true;
}

void DeviceBonded::setLayout(std::size_t slots)
{
  atomGroups = roundUp(std::max<std::size_t>(slots, 1), groupSize) / groupSize;
  const std::uint32_t atomPartialOffset = static_cast<std::uint32_t>(termGroups * termPartials);
  if (parameters.numberOfSlots != static_cast<std::uint32_t>(slots) ||
      parameters.atomPartialOffset != atomPartialOffset)
  {
    parameters.numberOfSlots = static_cast<std::uint32_t>(slots);
    parameters.atomPartialOffset = atomPartialOffset;
    parametersChanged = true;
  }

  // one buffer (one read-back) for the partials of both kernels
  const std::size_t partials = termGroups * termPartials + atomGroups * atomPartials;
  if (partials > partialCapacity)
  {
    partialCapacity = partials + partials / 4 + 1;
    partialBuffer.allocate(*context, partialCapacity * sizeof(float), DeviceMemory::Device);
  }
  hostPartials.assign(partials, 0.0f);
}

void DeviceBonded::enqueue(DeviceBuffer relative, DeviceBuffer slotAtom, DeviceBuffer force)
{
  if (parametersChanged)
  {
    parametersChanged = false;
    context->write(parameterBuffer.get(), 0, sizeof(Parameters), &parameters, false);
  }
  if (parameters.numberOfInstances > 0)
  {
    const DeviceArg arguments[] = {DeviceArg::of(relative),
                                   DeviceArg::of(instanceMoleculeBuffer.get()),
                                   DeviceArg::of(moleculeInfoBuffer.get()),
                                   DeviceArg::of(termsBuffer.get()),
                                   DeviceArg::of(gradientOffsetBuffer.get()),
                                   DeviceArg::of(parameterBuffer.get()),
                                   DeviceArg::of(termGradientBuffer.get()),
                                   DeviceArg::of(partialBuffer.get())};
    context->launch(termKernel, arguments, termGroups, groupSize);
  }
  {
    const std::uint32_t molecules = static_cast<std::uint32_t>(numberOfMolecules);
    const DeviceArg arguments[] = {DeviceArg::of(relative), DeviceArg::of(moleculeInfoBuffer.get()),
                                   DeviceArg::of(massBuffer.get()), DeviceArg::of(moleculeCenterBuffer.get()),
                                   DeviceArg::value(molecules)};
    context->launch(centerKernel, arguments, centerGroups, groupSize);
  }
  const DeviceArg arguments[] = {DeviceArg::of(relative),
                                 DeviceArg::of(slotAtom),
                                 DeviceArg::of(moleculeOfAtomBuffer.get()),
                                 DeviceArg::of(moleculeInfoBuffer.get()),
                                 DeviceArg::of(moleculeCenterBuffer.get()),
                                 DeviceArg::of(atomGradientStartBuffer.get()),
                                 DeviceArg::of(atomGradientsBuffer.get()),
                                 DeviceArg::of(exclusionStartBuffer.get()),
                                 DeviceArg::of(exclusionPartnersBuffer.get()),
                                 DeviceArg::of(termGradientBuffer.get()),
                                 DeviceArg::of(parameterBuffer.get()),
                                 DeviceArg::of(force),
                                 DeviceArg::of(partialBuffer.get())};
  context->launch(atomKernel, arguments, atomGroups, groupSize);
}

void DeviceBonded::enqueueRead()
{
  context->read(partialBuffer.get(), 0, hostPartials.size() * sizeof(float), hostPartials.data());
}

DeviceBondedResults DeviceBonded::collect() const
{
  // the term partials (per kind) followed by the atom partials
  double termSums[termPartials] = {};
  if (parameters.numberOfInstances > 0)
  {
    for (std::size_t g = 0; g < termGroups; ++g)
    {
      const float* partial = hostPartials.data() + g * termPartials;
      for (std::size_t q = 0; q < termPartials; ++q) termSums[q] += static_cast<double>(partial[q]);
    }
  }
  double sums[atomPartials] = {};
  const float* atomBase = hostPartials.data() + parameters.atomPartialOffset;
  for (std::size_t g = 0; g < atomGroups; ++g)
  {
    const float* partial = atomBase + g * atomPartials;
    for (std::size_t q = 0; q < atomPartials; ++q) sums[q] += static_cast<double>(partial[q]);
  }
  auto tensor = [&](std::size_t first) -> double3x3
  {
    double3x3 t{};
    t.ax = sums[first];
    t.ay = sums[first + 1];
    t.az = sums[first + 2];
    t.bx = sums[first + 3];
    t.by = sums[first + 4];
    t.bz = sums[first + 5];
    t.cx = sums[first + 6];
    t.cy = sums[first + 7];
    t.cz = sums[first + 8];
    return t;
  };
  DeviceBondedResults results{};
  if (parameters.useCharge != 0 && parameters.fourier != 0)
  {
    results.self = -conversionFactor * alphaValue * std::numbers::inv_sqrtpi * chargeSquaredSum;
    // the reduced pair sum of the kernel plus the constant it leaves out (see bondedAtoms)
    results.exclusion =
        sums[1] - conversionFactor * 2.0 * alphaValue * std::numbers::inv_sqrtpi * exclusionChargeProductSum;
  }
  results.exclusionStrain = tensor(2);
  // the image-shift part of the virial of the scaled pairs evaluated at the minimum image (see bondedTerms)
  results.exclusionStrain.ax += termSums[termStrain + 0];
  results.exclusionStrain.ay += termSums[termStrain + 1];
  results.exclusionStrain.az += termSums[termStrain + 2];
  results.exclusionStrain.bx += termSums[termStrain + 3];
  results.exclusionStrain.by += termSums[termStrain + 4];
  results.exclusionStrain.bz += termSums[termStrain + 5];
  results.exclusionStrain.cx += termSums[termStrain + 6];
  results.exclusionStrain.cy += termSums[termStrain + 7];
  results.exclusionStrain.cz += termSums[termStrain + 8];
  results.correction = tensor(11);
  results.bond = termSums[0];
  results.bend = termSums[1];
  results.torsion = termSums[2];
  results.improperTorsion = termSums[3];
  results.intraVDW = termSums[4];
  results.intraCoulomb = termSums[5];
  return results;
}

std::string DeviceBonded::status() const
{
  return std::format(
      "    bonded terms on the device: {} molecules, {} bonded and non-excluded intramolecular pair terms over the "
      "components ({} instances), self and exclusion corrections of the excluded pairs, virial correction (single "
      "precision, positions relative to the molecule)\n",
      numberOfMolecules, numberOfTerms, parameters.numberOfInstances);
}
