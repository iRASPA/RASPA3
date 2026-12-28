module;

module spatial_decomposition_device_bonded;

import std;
import interactions_ewald;

import double3;
import double3x3;
import spatial_decomposition_device_context;
import spatial_decomposition_device_kernels;
import spatial_decomposition_device_bonded_topology;

namespace
{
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
  parameterBuffer.allocate(*context, parameterBytes, DeviceMemory::Device);
}

void DeviceBonded::setTopology(const BondedTopology& topology)
{
  parameters.atoms = static_cast<std::uint32_t>(topology.moleculeOfAtom.size());
  numberOfMolecules = topology.molecules.size();
  numberOfTerms = topology.terms.size();
  sources = topology.total;
  parameters.numberOfInstances = static_cast<std::uint32_t>(topology.numberOfInstances);
  parametersChanged = true;
  termGroups = roundUp(std::max<std::size_t>(topology.numberOfInstances, 1), groupSize) / groupSize;
  centerGroups = roundUp(std::max<std::size_t>(numberOfMolecules, 1), groupSize) / groupSize;

  uploadTable(*context, termsBuffer, topology.terms);
  if (!topology.frameworkImages.empty()) uploadTable(*context, frameworkImagesBuffer, topology.frameworkImages);
  rotorCount = static_cast<std::uint32_t>(topology.frameworkRotors.size());
  rotorGroups = roundUp(rotorCount, groupSize) / groupSize;
  if (rotorCount)
  {
    if (!rotorKernel)
      rotorKernel = context->compileKernel("bonded", deviceKernelBondedSource, DeviceMath::Relaxed, "rotorVirial");
    uploadTable(*context, rotorBuffer, topology.frameworkRotors);
  }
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
  conversionFactor = factor;
  parameters.cutOffVDWSquared = static_cast<float>(cutOffVDW * cutOffVDW);
  const double squared = cutOffCharge * cutOffCharge;
  const volatile float high = static_cast<float>(squared);
  parameters.cutOffChargeSquared = high;
  parameters.chargeCutoffLow = static_cast<float>(squared - static_cast<double>(high));
  setAlpha(alpha);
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
  if (value == parameters.alpha && parameters.coulombFactor == static_cast<float>(conversionFactor)) return;
  parameters.alpha = value;
  parameters.twoAlphaOverSqrtPi = static_cast<float>(2.0 * alpha * std::numbers::inv_sqrtpi);
  parameters.selfPrefactor = static_cast<float>(Interactions::ewaldChargeSelfPrefactor(alpha, conversionFactor));
  parametersChanged = true;
}

// Only dipole pairs close to the cutoff need the low parts of the cell and coordinates.
void DeviceBonded::setCutoffCell(const double3x3& cell)
{
  if (parameterBytes != sizeof(Parameters))
  {
    parameterBytes = sizeof(Parameters);
    parameterBuffer.allocate(*context, parameterBytes, DeviceMemory::Device);
    parametersChanged = true;
  }
  const double values[] = {cell.ax, cell.ay, cell.az, cell.bx, cell.by, cell.bz, cell.cx, cell.cy, cell.cz};
  float scale = 0.0f;
  for (std::size_t k = 0; k < 9; ++k)
  {
    const volatile float high = parameters.cell[k];
    const float low = static_cast<float>(values[k] - static_cast<double>(high));
    parametersChanged |= low != parameters.cellLow[k];
    parameters.cellLow[k] = low;
    scale = std::max(scale, std::abs(parameters.cell[k]));
  }
  const float band = 32.0f * std::numeric_limits<float>::epsilon() * scale * std::sqrt(parameters.cutOffChargeSquared);
  parametersChanged |= band != parameters.cutoffBand;
  parameters.cutoffBand = band;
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
  const std::size_t partials = termGroups * termPartials + (atomGroups + rotorGroups) * atomPartials;
  if (partials > partialCapacity)
  {
    partialCapacity = partials + partials / 4 + 1;
    partialBuffer.allocate(*context, partialCapacity * sizeof(float), DeviceMemory::Device);
  }
  hostPartials.assign(partials, 0.0f);
}

DeviceBuffer DeviceBonded::parametersForStep()
{
  if (parametersChanged)
  {
    parametersChanged = false;
    context->write(parameterBuffer.get(), 0, parameterBytes, &parameters, false);
  }
  return parameterBuffer.get();
}

void DeviceBonded::enqueue(DeviceBuffer relative, DeviceBuffer slotAtom, DeviceBuffer force)
{
  parametersForStep();
  if (parameters.numberOfInstances > 0)
  {
    const DeviceArg arguments[] = {DeviceArg::of(relative),
                                   DeviceArg::of(instanceMoleculeBuffer.get()),
                                   DeviceArg::of(moleculeInfoBuffer.get()),
                                   DeviceArg::of(termsBuffer.get()),
                                   DeviceArg::of(frameworkImagesBuffer ? frameworkImagesBuffer.get() : massBuffer.get()),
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

void DeviceBonded::sampleTerms(DeviceBuffer descriptors, std::uint32_t start, DeviceBuffer output, std::size_t groups)
{
  if (!sampleKernel)
    sampleKernel = context->compileKernel("bonded", deviceKernelBondedSource, DeviceMath::Relaxed, "sampleBonded");
  const DeviceArg args[] = {DeviceArg::of(instanceMoleculeBuffer.get()), DeviceArg::of(moleculeInfoBuffer.get()),
                            DeviceArg::of(termsBuffer.get()), DeviceArg::of(gradientOffsetBuffer.get()),
                            DeviceArg::of(termGradientBuffer.get()), DeviceArg::of(descriptors),
                            DeviceArg::value(start), DeviceArg::of(output)};
  context->launch(sampleKernel, args, groups, groupSize);
}

void DeviceBonded::enqueueRotorVirial(DeviceBuffer relative, DeviceBuffer slots, DeviceBuffer force)
{
  const auto offset = static_cast<std::uint32_t>(parameters.atomPartialOffset + atomGroups * atomPartials);
  const DeviceArg args[] = {DeviceArg::of(relative), DeviceArg::of(slots), DeviceArg::of(force),
                            DeviceArg::of(massBuffer.get()), DeviceArg::of(rotorBuffer.get()),
                            DeviceArg::value(rotorCount), DeviceArg::of(partialBuffer.get()), DeviceArg::value(offset)};
  context->launch(rotorKernel, args, rotorGroups, groupSize);
}

void DeviceBonded::enqueueRead()
{
  context->readResult(partialBuffer.get(), hostPartials.size() * sizeof(float), hostPartials.data());
}

DevicePartialRows DeviceBonded::termRows() const
{
  return {partialBuffer.get(), 0, parameters.numberOfInstances ? termGroups : 0, termPartials};
}

DevicePartialRows DeviceBonded::atomRows() const
{
  return {partialBuffer.get(), parameters.atomPartialOffset, atomGroups + rotorGroups, atomPartials};
}

DeviceBondedResults DeviceBonded::collect(bool includeDipoles, std::span<const float> terms,
                                            std::span<const float> atoms) const
{
  double termSums[termPartials] = {};
  termRows().sum(termSums, hostPartials, terms);
  double sums[atomPartials] = {};
  atomRows().sum(sums, hostPartials, atoms);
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
  const bool charge = parameters.useCharge != 0 && parameters.fourier != 0;
  const auto [self, exclusion] = sources.corrections(alphaValue, conversionFactor, charge, includeDipoles);
  results.self = self;
  if (charge) results.exclusion = sums[1] + exclusion;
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
