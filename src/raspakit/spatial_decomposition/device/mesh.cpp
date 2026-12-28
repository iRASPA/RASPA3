module;

module spatial_decomposition_device_mesh;

import std;

import double3;
import double3x3;
import int3;
import simulationbox;
import bond_dipole_definition;
import spatial_decomposition_pppm;
import spatial_decomposition_device_context;
import spatial_decomposition_device_kernels;

namespace
{
constexpr std::size_t productTile = 4;
constexpr std::size_t influenceGroup = 128;
constexpr std::size_t influencePartials = 14;
constexpr std::size_t influencePointsPerItem = 8;  // INFLUENCE_POINTS of the kernel source
constexpr std::size_t pointGroup = 64;
constexpr std::size_t maximumTile = 16;  // lines per FFT work-group (a power of two); see planAxis
constexpr double fixedPointScale = 16777216.0;  // 2^24: 6e-8 e resolution, +-128 e range per mesh point

std::size_t divideRoundUp(std::size_t a, std::size_t b) { return (a + b - 1) / b; }
std::size_t roundUp(std::size_t value, std::size_t multiple) { return ((value + multiple - 1) / multiple) * multiple; }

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

std::string meshSource(std::size_t order)
{
  return std::format("#define MESH_ORDER {}\n#define PRODUCT_TILE {}\n", order, productTile) +
         deviceKernelSplineSource + deviceKernelMeshSource;
}

/// A device buffer holding a host table (blocking upload).
void uploadTable(DeviceContext& context, DeviceBufferOwner& buffer, const void* data, std::size_t bytes)
{
  buffer.reserveDevice(context, bytes);
  if (bytes > 0) context.write(buffer.get(), 0, bytes, data, true);
}
}  // namespace

void DeviceMesh::initialize(DeviceContext& deviceContext, std::size_t orderValue)
{
  context = &deviceContext;
  order = std::clamp<std::size_t>(orderValue, 3, 7);
  const std::string program = std::format("mesh{}", order);
  const auto source = meshSource(order);
  auto kernel = [&](const char* name)
  { return context->compileKernel(program, source.c_str(), DeviceMath::Relaxed, name); };
  spreadKernel = kernel("spreadCharges");
  realForwardKernel = kernel("fftRealForward");
  realBackwardKernel = kernel("fftRealBackward");
  fftKernel = kernel("fftLines");
  influenceKernel = kernel("applyInfluence");
  guestSpreadKernel = productKernel = finishProductsKernel = {};
  fixedPowerKernel = kernel("fixedChargePower");
  interpolateKernel = kernel("interpolateForces");
  spreadDipolesKernel = interpolateDipolesKernel = probeKernel = inducedSpreadKernel = mutualSpreadKernel = {};

  if (context->localMemorySize() > 0) localMemory = context->localMemorySize();
  // the smallest of the limits of the three kernels that are launched with this group size (the real transforms
  // can have a lower limit than the line transform, whose limit alone was asked for)
  std::size_t groupLimit = 0;
  for (const DeviceKernel transformKernel : {fftKernel, realForwardKernel, realBackwardKernel})
  {
    const std::size_t limit = context->maxGroupSize(transformKernel);
    if (limit > 0) groupLimit = groupLimit == 0 ? limit : std::min(groupLimit, limit);
  }
  if (groupLimit > 0) maxGroupSize = std::min<std::size_t>(256, groupLimit);

}

void DeviceMesh::planAxis(AxisPlan& plan, std::uint32_t N, std::uint32_t localLength, std::uint32_t axisStride,
                          std::uint32_t lineStride, std::uint32_t innerCount, std::uint32_t outerStride,
                          std::uint32_t outerCount)
{
  plan.N = N;
  plan.localLength = localLength;
  plan.axisStride = axisStride;
  plan.lineStride = lineStride;
  plan.innerCount = innerCount;
  plan.outerStride = outerStride;

  // radices: 4 while two factors 2 remain, then 2, 3, 5 (the mesh sizes have no other prime factors)
  std::uint32_t remainder = N;
  std::vector<std::uint32_t> radices;
  while (remainder % 4 == 0)
  {
    radices.push_back(4);
    remainder /= 4;
  }
  if (remainder % 2 == 0)
  {
    radices.push_back(2);
    remainder /= 2;
  }
  while (remainder % 3 == 0)
  {
    radices.push_back(3);
    remainder /= 3;
  }
  while (remainder % 5 == 0)
  {
    radices.push_back(5);
    remainder /= 5;
  }
  if (remainder != 1 || radices.size() > 16)
  {
    throw std::runtime_error(std::format("[Device mesh]: mesh size {} is not a product of 2, 3 and 5\n", N));
  }
  plan.radixCode = 0;
  for (std::size_t s = 0; s < radices.size(); ++s)
  {
    const std::uint32_t code = radices[s] == 2 ? 0u : radices[s] == 3 ? 1u : radices[s] == 4 ? 2u : 3u;
    plan.radixCode |= code << (2 * s);
  }
  plan.stages = static_cast<std::uint32_t>(radices.size());

  // tile of adjacent lines per work-group: two local buffers of tile * localLength complex values
  // (a device that reports less than the reserve has no budget: the unsigned difference wrapped to a huge one,
  // and every axis was taken to fit)
  const std::size_t availableLocalMemory = std::min<std::size_t>(localMemory, 65536);
  const std::size_t budget = availableLocalMemory > 1024 ? availableLocalMemory - 1024 : 0;
  const std::size_t perLine = 2 * static_cast<std::size_t>(localLength) * sizeof(float) * 2;
  if (perLine > budget)
  {
    throw std::runtime_error(
        std::format("[Device mesh]: a mesh axis of {} points does not fit the local memory of the device ({} bytes)\n",
                    N, localMemory));
  }
  // a power of two (the kernels index the tile with shifts), at most maximumTile: smaller tiles let several
  // work-groups share a compute unit's local memory
  std::size_t tile = std::clamp<std::size_t>(budget / perLine, 1, maximumTile);
  tile = std::min<std::size_t>(tile, innerCount);
  plan.tileShift = 0;
  while ((std::size_t{2} << plan.tileShift) <= tile) ++plan.tileShift;
  plan.tile = std::uint32_t{1} << plan.tileShift;
  plan.tilesPerOuter = static_cast<std::uint32_t>(divideRoundUp(innerCount, plan.tile));
  plan.groups = static_cast<std::size_t>(plan.tilesPerOuter) * outerCount;
  plan.groupSize = std::clamp<std::size_t>(roundUp(static_cast<std::size_t>(N) * plan.tile / 2, 32), 32, maxGroupSize);

  std::vector<float> twiddle(2 * static_cast<std::size_t>(N));
  for (std::size_t i = 0; i < N; ++i)
  {
    const double angle = -2.0 * std::numbers::pi * static_cast<double>(i) / static_cast<double>(N);
    twiddle[2 * i] = static_cast<float>(std::cos(angle));
    twiddle[2 * i + 1] = static_cast<float>(std::sin(angle));
  }
  uploadTable(*context, plan.twiddle, twiddle.data(), twiddle.size() * sizeof(float));
}

void DeviceMesh::setup(int3 meshSize, double alphaValue, double conversionFactorValue)
{
  mesh = meshSize;
  // the real-to-complex transform along z packs pairs of samples: Kz must be even
  while (mesh.z % 2 != 0)
    mesh.z = static_cast<std::int32_t>(PPPM::nextFFTFriendly(static_cast<std::size_t>(mesh.z) + 1));
  alpha = alphaValue;
  conversionFactor = conversionFactorValue;
  const std::size_t points = meshPoints();
  const std::size_t spectrum = spectrumPoints();

  // the fixed-point mesh starts zeroed (the forward transform zeroes it again after every step)
  {
    const std::vector<std::int32_t> zeros(points, 0);
    uploadTable(*context, meshBuffer, zeros.data(), points * sizeof(std::int32_t));
  }
  dataBuffer.allocate(*context, spectrum * 2 * sizeof(float), DeviceMemory::Device);
  useEwaldGuestPolarization = keepSpectrum = false;
  // A new mesh invalidates both the sampling buffers and their component ranges.
  prepareGuestSampling({}, false);
  parameterBuffer.allocate(*context, sizeof(Parameters) - sizeof(parameters.axes), DeviceMemory::Device);
  permanentSpectrum.reset();
  frameworkSpectrum.reset();
  potentialBuffer.allocate(*context, points * sizeof(float), DeviceMemory::Device);
  influenceGroups = divideRoundUp(spectrum, influenceGroup * influencePointsPerItem);
  partialBuffer.allocate(*context, influenceGroups * influencePartials * sizeof(float), DeviceMemory::Device);
  fixedFirst = fixedCount = fixedBonds = parameters.axisCount = parameters.isotropicTensor = 0;
  fixedAxisIndices.reset();
  fixedPower.reset();
  fixedPowerReady = false;
  hostPartials.assign(influenceGroups * influencePartials, 0.0f);

  auto uploadModuli = [&](DeviceBufferOwner& buffer, std::int32_t K)
  {
    const std::vector<double> moduli = PPPM::bsplineModuli(order, K);
    std::vector<float> values(moduli.size());
    for (std::size_t m = 0; m < moduli.size(); ++m) values[m] = static_cast<float>(moduli[m]);
    uploadTable(*context, buffer, values.data(), values.size() * sizeof(float));
  };
  uploadModuli(moduliX, mesh.x);
  uploadModuli(moduliY, mesh.y);
  uploadModuli(moduliZ, mesh.z);

  const std::uint32_t Kx = static_cast<std::uint32_t>(mesh.x);
  const std::uint32_t Ky = static_cast<std::uint32_t>(mesh.y);
  const std::uint32_t Kz = static_cast<std::uint32_t>(mesh.z);
  // x-major mesh (ix * Ky + iy) * Kz + iz; half spectrum (ix * Ky + iy) * Hz + kz with Hz = Kz / 2 + 1
  const std::uint32_t M = Kz / 2;
  const std::uint32_t Hz = M + 1;
  planAxis(planZ, M, Hz, 1, Hz, Kx * Ky, 0, 1);
  planAxis(planY, Ky, Ky, Hz, 1, Hz, Ky * Hz, Kx);
  planAxis(planX, Kx, Kx, Ky * Hz, 1, Ky * Hz, Kx * Ky * Hz, 1);
  lines = Kx * Ky;
  {
    std::vector<float> twiddle(2 * static_cast<std::size_t>(Hz));
    for (std::size_t k = 0; k < Hz; ++k)
    {
      const double angle = -2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(Kz);
      twiddle[2 * k] = static_cast<float>(std::cos(angle));
      twiddle[2 * k + 1] = static_cast<float>(std::sin(angle));
    }
    uploadTable(*context, halfTwiddle, twiddle.data(), twiddle.size() * sizeof(float));
  }

  parameters.scale = static_cast<float>(fixedPointScale);
  parameters.inverseScale = static_cast<float>(1.0 / fixedPointScale);
  parameters.alphaFactor = static_cast<float>(-0.25 / (alpha * alpha));
  parameters.inverseFourAlphaSquared = static_cast<float>(0.25 / (alpha * alpha));
  parameters.meshX = Kx;
  parameters.meshY = Ky;
  parameters.meshZ = Kz;
  parametersChanged = true;
}

void DeviceMesh::setSlots(std::size_t slots)
{
  const std::uint32_t value = static_cast<std::uint32_t>(slots);
  if (parameters.numberOfSlots != value)
  {
    parameters.numberOfSlots = value;
    parametersChanged = true;
  }
}

void DeviceMesh::setAlpha(double alphaValue)
{
  if (alphaValue == alpha) return;
  alpha = alphaValue;
  parameters.alphaFactor = static_cast<float>(-0.25 / (alpha * alpha));
  parameters.inverseFourAlphaSquared = static_cast<float>(0.25 / (alpha * alpha));
  parametersChanged = true;
}

void DeviceMesh::updateBox(const SimulationBox& box)
{
  float inverse[9];
  matrixToFloats(box.inverseCell, inverse);
  const float prefactor = static_cast<float>(conversionFactor * 2.0 * std::numbers::pi / box.volume);
  bool changed = parametersChanged || parameters.prefactor != prefactor;
  for (std::size_t k = 0; k < 9; ++k) changed = changed || parameters.inverseCell[k] != inverse[k];
  if (!changed) return;
  std::copy(std::begin(inverse), std::end(inverse), std::begin(parameters.inverseCell));
  parameters.prefactor = prefactor;
  for (std::size_t i = 0; i < (parameters.isotropicTensor ? 1u : parameters.axisCount); ++i)
  {
    const auto arm = box.cell * fractionalAxes[i];
    const double length = arm.length();
    if (!fixedPowerReady) referenceLengths[i] = length;
    for (std::size_t j = 0; j < 3; ++j) parameters.axes[i][j] = static_cast<float>(arm[j] / length);
    parameters.axes[i][3] = static_cast<float>(referenceLengths[i] / length);
  }
  parametersChanged = true;
}

void DeviceMesh::writeParameters(bool blocking)
{
  if (!parametersChanged) return;
  parametersChanged = false;
  weightsReady = false;
  const auto used = parameters.isotropicTensor ? 1u : parameters.axisCount;
  const auto bytes = sizeof(Parameters) - sizeof(parameters.axes) + used * sizeof(parameters.axes[0]);
  context->write(parameterBuffer.get(), 0, bytes, &parameters, blocking);
}

void DeviceMesh::enqueueTransform(const AxisPlan& plan, float sign, DeviceBuffer data, std::uint32_t batch,
                                  std::uint32_t offset)
{
  const std::size_t localBytes = static_cast<std::size_t>(plan.localLength) * plan.tile * 2 * sizeof(float);
  const DeviceArg arguments[] = {DeviceArg::of(data),                  DeviceArg::of(plan.twiddle.get()),
                                 DeviceArg::value(plan.N),             DeviceArg::value(plan.radixCode),
                                 DeviceArg::value(plan.stages),        DeviceArg::value(plan.axisStride),
                                 DeviceArg::value(plan.lineStride),    DeviceArg::value(plan.innerCount),
                                 DeviceArg::value(plan.outerStride),   DeviceArg::value(plan.tileShift),
                                 DeviceArg::value(plan.tilesPerOuter), DeviceArg::value(sign),
                                 DeviceArg::value(offset),
                                 DeviceArg::local(localBytes),         DeviceArg::local(localBytes)};
  context->launch(fftKernel, arguments, plan.groups * batch, plan.groupSize);
}

void DeviceMesh::enqueueRealTransform(bool forward, DeviceBuffer data, std::uint32_t batch, std::uint32_t offset)
{
  const std::size_t localBytes = static_cast<std::size_t>(planZ.localLength) * planZ.tile * 2 * sizeof(float);
  if (forward)
  {
    const std::uint32_t lineCount = lines * batch;
    const DeviceArg arguments[] = {DeviceArg::of(meshBuffer.get()),     DeviceArg::of(data),
                                   DeviceArg::of(planZ.twiddle.get()),  DeviceArg::of(halfTwiddle.get()),
                                   DeviceArg::value(planZ.N),           DeviceArg::value(planZ.radixCode),
                                   DeviceArg::value(planZ.stages),      DeviceArg::value(lineCount),
                                   DeviceArg::value(planZ.tileShift),   DeviceArg::value(parameters.inverseScale),
                                   DeviceArg::value(offset),
                                   DeviceArg::local(localBytes),        DeviceArg::local(localBytes)};
    context->launch(realForwardKernel, arguments, divideRoundUp(lineCount, planZ.tile), planZ.groupSize);
  }
  else
  {
    const DeviceArg arguments[] = {DeviceArg::of(data),                DeviceArg::of(potentialBuffer.get()),
                                   DeviceArg::of(planZ.twiddle.get()), DeviceArg::of(halfTwiddle.get()),
                                   DeviceArg::value(planZ.N),          DeviceArg::value(planZ.radixCode),
                                   DeviceArg::value(planZ.stages),     DeviceArg::value(lines),
                                   DeviceArg::value(planZ.tileShift),  DeviceArg::local(localBytes),
                                   DeviceArg::local(localBytes)};
    context->launch(realBackwardKernel, arguments, planZ.groups, planZ.groupSize);
  }
}

void DeviceMesh::setDeviceDipoles(std::size_t count, bool ewaldGuestPolarization, bool frameworkOnly,
                                  std::uint32_t guestBonds, bool mutual)
{
  // Reuse the influence (including Nyquist averaging) over all PCG iterations
  // even for single-component boxes without any component FFTs.
  cacheMutualWeights = mutual;
  if (mutual)
  {
    if (!mutualSpreadKernel)
      mutualSpreadKernel = context->compileKernel(std::format("mesh{}", order), meshSource(order).c_str(),
                                                  DeviceMath::Relaxed, "spreadMutual");
    guestWeights.reserveDevice(*context, spectrumPoints() * sizeof(float));
    weightsReady = false;
  }
  firstFrameworkBond = frameworkOnly ? guestBonds : 0u;
  if (frameworkOnly)
    frameworkSpectrum.reserveDevice(*context, spectrumPoints() * 2 * sizeof(float));
  else
    frameworkSpectrum.reset();
  if (!spreadDipolesKernel && (count || ewaldGuestPolarization || frameworkOnly))
  {
    const auto source = meshSource(order);
    const auto program = std::format("mesh{}", order);
    spreadDipolesKernel = context->compileKernel(program, source.c_str(), DeviceMath::Relaxed, "spreadDipoles");
    interpolateDipolesKernel = context->compileKernel(program, source.c_str(), DeviceMath::Relaxed, "interpolateDipoles");
  }
  if ((ewaldGuestPolarization || frameworkOnly) && !probeKernel)
  {
    const auto source = meshSource(order);
    const auto program = std::format("mesh{}", order);
    probeKernel = context->compileKernel(program, source.c_str(), DeviceMath::Relaxed, "interpolateProbes");
    inducedSpreadKernel = context->compileKernel(program, source.c_str(), DeviceMath::Relaxed, "spreadInduced");
  }
  if (ewaldGuestPolarization) retainPermanentSpectrum();
  useEwaldGuestPolarization = ewaldGuestPolarization;
  // Framework-only dipoles still bind the guest buffers in the shared force kernel.
  if (!count && !dipoleBuffer)
  {
    dipoleBuffer.allocate(*context, sizeof(DipoleData), DeviceMemory::Device);
    dipoleGradientBuffer.allocate(*context, sizeof(DipoleData), DeviceMemory::Device);
  }
  if (count > dipoleCapacity)
  {
    dipoleBuffer.allocate(*context, count * sizeof(DipoleData), DeviceMemory::Device);
    dipoleGradientBuffer.allocate(*context, count * sizeof(DipoleData), DeviceMemory::Device);
    dipoleCapacity = count;
  }
  dipoleCount = count;
  dipoles.clear();
  dipoleGradients.clear();
}

void DeviceMesh::setDipoles(std::span<const PPPM::Dipole> sites)
{
  setDeviceDipoles(sites.size());
  dipoles.resize(sites.size());
  dipoleGradients.resize(sites.size());
  for (std::size_t i = 0; i < sites.size(); ++i)
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      dipoles[i][axis] = static_cast<float>(sites[i].position[axis]);
      dipoles[i][4 + axis] = static_cast<float>(sites[i].moment[axis]);
    }
  if (!sites.empty())
    context->write(dipoleBuffer.get(), 0, dipoles.size() * sizeof(DipoleData), dipoles.data(), false);
}

PPPM::Dipole DeviceMesh::dipoleGradient(std::size_t i) const
{
  const auto& g = dipoleGradients[i];
  return {{static_cast<double>(g[0]), static_cast<double>(g[1]), static_cast<double>(g[2])},
          {static_cast<double>(g[4]), static_cast<double>(g[5]), static_cast<double>(g[6])}};
}

void DeviceMesh::setFixedSites(std::size_t first, std::size_t count, const SimulationBox& box,
                               std::span<const BondDipoleSite> bonds, bool isotropic)
{
  if (bonds.size() > dipoleCount) throw std::runtime_error("Fixed bond count exceeds the device dipole topology");
  fixedFirst = static_cast<std::uint32_t>(first);
  fixedCount = static_cast<std::uint32_t>(count);
  fixedBonds = static_cast<std::uint32_t>(bonds.size());
  fixedPowerReady = false;
  fixedPower.reset();
  fixedAxisIndices.reset();
  parameters.axisCount = parameters.isotropicTensor = 0;
  parametersChanged = true;
  if (!fixedCount) return;
  if (!fixedBonds)
  {
    fixedPower.allocate(*context, spectrumPoints() * sizeof(float), DeviceMemory::Device);
    return;
  }

  // Parallel and antiparallel bonds have the same fractional moment scale under any affine
  // deformation. Limit the extra spectra and fall back to a live solve for diverse geometries.
  std::array<double3, maxAxes> axes{};
  std::uint32_t n = 0;
  std::vector<std::uint32_t> indices;
  indices.reserve(bonds.size());
  for (const auto& bond : bonds)
  {
    const auto length = bond.moment.length();
    if (!(length > 0.0))
    {
      indices.push_back(0);  // A zero moment contributes to no spectrum.
      continue;
    }
    const auto axis = bond.moment / length;
    std::uint32_t j = 0;
    while (j < n && double3::cross(axis, axes[j]).length_squared() > 1.e-20) ++j;
    if (j == n)
    {
      if (isotropic && n == 5)
      {
        // All lengths change by the same factor. Store the total moment and five projections
        // of u outer u. Its trace is one, so zz follows from the total, xx and yy.
        n = 6;
        break;
      }
      if (n == axes.size()) return;
      axes[n++] = axis;
    }
    indices.push_back(j + 1);
  }
  if (!n) return;
  const auto bytes = (n + 1uz) * spectrumPoints() * 2 * sizeof(float);
  if (bytes > 128uz * 1024 * 1024) return;
  parameterBuffer.allocate(*context, sizeof(Parameters), DeviceMemory::Device);
  parameters.axisCount = n;
  if (isotropic && n == 6)
  {
    parameters.isotropicTensor = 1;
    fractionalAxes[0] = box.inverseCell * axes[0];
    std::vector<std::array<float, 5>> weights(bonds.size());
    for (std::size_t i = 0; i < bonds.size(); ++i)
    {
      const auto m = bonds[i].moment;
      if (m.length_squared() == 0.0) continue;
      const auto u = m / m.length();
      weights[i] = {static_cast<float>(u.x * u.x), static_cast<float>(u.x * u.y), static_cast<float>(u.x * u.z),
                    static_cast<float>(u.y * u.y), static_cast<float>(u.y * u.z)};
    }
    uploadTable(*context, fixedAxisIndices, weights.data(), weights.size() * sizeof(weights.front()));
  }
  else
  {
    for (std::size_t i = 0; i < n; ++i) fractionalAxes[i] = box.inverseCell * axes[i];
    uploadTable(*context, fixedAxisIndices, indices.data(), indices.size() * sizeof(std::uint32_t));
  }
  fixedPower.allocate(*context, bytes, DeviceMemory::Device);
}

void DeviceMesh::spreadCharges(DeviceBuffer position, DeviceBuffer slots, std::uint32_t first, std::uint32_t count)
{
  const auto points = count ? count : parameters.numberOfSlots;
  const DeviceArg arguments[] = {DeviceArg::of(position), DeviceArg::of(parameterBuffer.get()),
                                 DeviceArg::of(meshBuffer.get()), DeviceArg::of(count ? slots : moduliX.get()),
                                 DeviceArg::value(first), DeviceArg::value(count)};
  context->launch(spreadKernel, arguments, divideRoundUp(std::max(1u, points), pointGroup), pointGroup);
}

void DeviceMesh::enqueueSpread(DeviceBuffer position, DeviceBuffer slots, bool fixed)
{
  spreadCharges(position, slots, fixedFirst, fixed ? fixedCount : 0u);
  // The packed topology appends fixed framework bonds after all mobile bonds.
  const auto end = static_cast<std::uint32_t>(dipoleCount);
  if (!fixed || !parameters.axisCount) spreadMoments(dipoleBuffer.get(), end, fixed ? end - fixedBonds : 0u);
}

void DeviceMesh::spreadMoments(DeviceBuffer sites, std::uint32_t end, std::uint32_t first, std::uint32_t axis)
{
  if (end <= first) return;
  const DeviceArg args[] = {DeviceArg::of(sites), DeviceArg::of(parameterBuffer.get()),
                            DeviceArg::of(meshBuffer.get()), DeviceArg::value(end), DeviceArg::value(first),
                            DeviceArg::of(axis ? fixedAxisIndices.get() : moduliX.get()), DeviceArg::value(axis)};
  context->launch(spreadDipolesKernel, args, divideRoundUp(end - first, pointGroup), pointGroup);
}

void DeviceMesh::enqueueForwardTransforms(DeviceBuffer output, std::uint32_t batch, std::uint32_t offset)
{
  enqueueRealTransform(true, output, batch, offset);
  enqueueTransform(planY, -1.0f, output, batch, offset);
  enqueueTransform(planX, -1.0f, output, batch, offset);
}

void DeviceMesh::enqueueInfluence(InfluencePass pass)
{
  const bool permanent = pass == InfluencePass::Permanent;
  // The permanent pass populates the sampling weights before direct polarization,
  // even when a barostat changed the box on this step.
  const bool field = pass == InfluencePass::FrameworkField;
  const bool iteration = pass == InfluencePass::MutualField;
  const bool mutual = pass == InfluencePass::MutualReaction;
  const bool reaction = pass == InfluencePass::Reaction || mutual;
  const std::uint32_t weightMode = permanent && guestWeights && !weightsReady ? 1u :
                                   (field || reaction || iteration) && weightsReady ? 2u : 0u;
  const std::uint32_t mode = iteration ? 4u : mutual ? 5u : field ? 3u : reaction ? 2u :
                             permanent && keepSpectrum ? 1u : 0u;
  // Keep the all-source spectrum for component sampling. Only the field
  // sources enter the cross term with induced moments in the strain.
  auto& spectrum = field || (reaction && frameworkSpectrum) ? frameworkSpectrum : permanentSpectrum;
  // 1 subtracts the live solve, 2 the cached charge power, 3 the rescaled bond and charge spectra.
  const std::uint32_t correction = !permanent || !fixedCount ? 0u : parameters.axisCount ? 3u : fixedBonds ? 1u : 2u;
  const DeviceArg arguments[] = {DeviceArg::of(dataBuffer.get()), DeviceArg::of(moduliX.get()),
                                 DeviceArg::of(moduliY.get()), DeviceArg::of(moduliZ.get()),
                                 DeviceArg::of(parameterBuffer.get()),
                                 DeviceArg::of(partialBuffer.get()),
                                 DeviceArg::of(spectrum ? spectrum.get() : moduliX.get()),
                                 DeviceArg::of(fixedPower ? fixedPower.get() : moduliX.get()),
                                 DeviceArg::value(mode), DeviceArg::value(correction),
                                 DeviceArg::of(guestWeights ? guestWeights.get() : potentialBuffer.get()),
                                 DeviceArg::value(weightMode)};
  context->launch(influenceKernel, arguments, influenceGroups, influenceGroup);
  if (weightMode == 1u) weightsReady = true;
  if (mode == 1u || field) std::swap(dataBuffer, spectrum);
}

void DeviceMesh::enqueueBackwardTransforms()
{
  enqueueTransform(planX, 1.0f, dataBuffer.get());
  enqueueTransform(planY, 1.0f, dataBuffer.get());
  enqueueRealTransform(false, dataBuffer.get());
}

void DeviceMesh::enqueueInterpolate(DeviceBuffer position, DeviceBuffer force, bool addDipoles)
{
  if ((!useEwaldGuestPolarization || addDipoles) && parameters.numberOfSlots)
  {
    const DeviceArg args[] = {DeviceArg::of(position), DeviceArg::of(potentialBuffer.get()),
                              DeviceArg::of(parameterBuffer.get()), DeviceArg::of(force)};
    context->launch(interpolateKernel, args, divideRoundUp(parameters.numberOfSlots, pointGroup), pointGroup);
  }
  if (dipoleCount)
    interpolateDipoles(dipoleBuffer.get(), dipoleGradientBuffer.get(), static_cast<std::uint32_t>(dipoleCount), addDipoles);
}

void DeviceMesh::interpolateProbes(DeviceBuffer sites, DeviceBuffer gradients, DeviceBuffer position, DeviceBuffer force,
                                   DeviceBuffer slots, std::uint32_t guests, std::uint32_t atoms)
{
  if (frameworkSpectrum)
  {
    spreadCharges(position, slots, guests, atoms - guests);
    spreadMoments(dipoleBuffer.get(), static_cast<std::uint32_t>(dipoleCount), firstFrameworkBond);
    DeviceDipoleProfile unused{};
    enqueueSolve(InfluencePass::FrameworkField, unused);
  }
  // Bulk and cached-host systems have no mobile host charge work to fuse.
  if (guests == atoms)
  {
    interpolateDipoles(sites, gradients, guests, 2u);
    return;
  }
  const std::uint32_t stride = cacheSpline(guests, atoms) ? guests : 0u;
  // Permanent charges were gathered before a framework-only solve.
  const std::uint32_t end = frameworkSpectrum ? guests : atoms, first = 0u;
  const DeviceArg args[] = {DeviceArg::of(sites), DeviceArg::of(parameterBuffer.get()),
                            DeviceArg::of(potentialBuffer.get()), DeviceArg::of(gradients),
                            DeviceArg::of(position), DeviceArg::of(force), DeviceArg::of(slots),
                            DeviceArg::of(dataBuffer.get()), DeviceArg::value(guests),
                            DeviceArg::value(end), DeviceArg::value(stride), DeviceArg::value(first)};
  context->launch(probeKernel, args, divideRoundUp(end, pointGroup), pointGroup);
}

void DeviceMesh::interpolateDipoles(DeviceBuffer sites, DeviceBuffer gradients, std::uint32_t count, std::uint32_t mode)
{
  // Only a live fixed-only solve leaves a gradient to subtract.
  const auto fixedStart = mode == 1u ? firstFrameworkBond :
                          static_cast<std::uint32_t>(dipoleCount) - (parameters.axisCount ? 0u : fixedBonds);
  const DeviceArg args[] = {DeviceArg::of(sites), DeviceArg::of(parameterBuffer.get()),
                            DeviceArg::of(potentialBuffer.get()), DeviceArg::of(gradients),
                            DeviceArg::value(count), DeviceArg::value(mode), DeviceArg::value(fixedStart)};
  const auto points = mode == 3u ? fixedBonds : mode == 1u ? count - fixedStart : count;
  if (!points) return;
  context->launch(interpolateDipolesKernel, args, divideRoundUp(points, pointGroup), pointGroup);
}

void DeviceMesh::retainPermanentSpectrum()
{
  if (!keepSpectrum) permanentSpectrum.allocate(*context, spectrumPoints() * 2 * sizeof(float), DeviceMemory::Device);
  keepSpectrum = true;
}

std::size_t DeviceMesh::sampleScratchBytes() const
{
  if (guestBatches.empty()) return 0;
  const auto extraGrids = guestBatches.front().transforms - 1;
  const auto columns = guestTransforms * (guestTransforms + 3) / 2;
  return extraGrids * meshPoints() * sizeof(std::int32_t) + columns * productGroups * sizeof(float);
}

void DeviceMesh::prepareGuestSampling(std::span<const GuestRange> ranges, bool frameworkInSpectrum)
{
  guestSources.clear();
  for (std::size_t i = 0; i < ranges.size(); ++i)
    if (ranges[i].sourceWeight > 0.0) guestSources.push_back(i);
  permanentTransforms = guestSources.size();
  if (!frameworkInSpectrum && permanentTransforms)
  {
    // The total spectrum contains only guests. Recover the strongest source
    // by subtraction to avoid cancellation for a dilute last component.
    auto largest = std::ranges::max_element(guestSources, {}, [&](std::size_t i) { return ranges[i].sourceWeight; });
    std::iter_swap(largest, guestSources.end() - 1);
    --permanentTransforms;
  }
  weightsReady = false;
  guestBatches.clear();
  productTiles = 0;
  inducedTargets.clear();
  if (useEwaldGuestPolarization && !guestSources.empty())
    for (std::size_t i = 0; i < ranges.size(); ++i)
      if (ranges[i].polarizable) inducedTargets.push_back(i);
  guestTransforms = permanentTransforms + inducedTargets.size();
  guestProducts.clear();
  if (!guestTransforms)
  {
    if (!cacheMutualWeights) guestWeights.reset();
    guestSlices.reset();
    guestTiles.reset();
    reducedProducts.reset();
    productBuffer.reset();
    return;
  }
  const auto columns = guestTransforms * (guestTransforms + 3) / 2;
  const auto limit = std::numeric_limits<std::uint32_t>::max();
  // There are enough independent tiles in a wide matrix to keep the
  // device busy with fewer partial sums per column.
  // Bound sequential accumulation to 64 points per lane on very large grids.
  // For up to three spectra we read back the partials directly. Accumulate
  // more frequencies per lane to bound transfer and host reduction work.
  productGroups = influenceGroups;
  if (guestTransforms <= 3)
    productGroups = std::min(influenceGroups, std::max(32uz, divideRoundUp(influenceGroups, 4)));
  else if (guestTransforms >= 16)
    productGroups = std::min(influenceGroups, std::max(16uz, divideRoundUp(influenceGroups, 8)));
  else
    productGroups = std::min(influenceGroups, std::max(64uz, divideRoundUp(influenceGroups, 4)));
  if (columns > limit / productGroups || guestTransforms > limit / spectrumPoints() || meshPoints() > limit)
    throw std::runtime_error("[Device mesh]: component reductions exceed 32-bit offsets");
  if (!guestSpreadKernel)
  {
    const auto source = meshSource(order);
    const auto program = std::format("mesh{}", order);
    const auto kernel = [&](const char* name)
    { return context->compileKernel(program, source.c_str(), DeviceMath::Relaxed, name); };
    guestSpreadKernel = kernel("spreadGuests");
    guestProbeKernel = kernel("spreadGuestProbes");
    productKernel = kernel("guestProducts");
    finishProductsKernel = kernel("finishProducts");
  }
  retainPermanentSpectrum();
  guestWeights.reserveDevice(*context, spectrumPoints() * sizeof(float));
  // Reuse the potential after interpolation. Only the integer spread grids
  // are temporary. Limit their additional space to 12 MiB on large meshes.
  constexpr std::size_t extraBytes = 12 * 1024 * 1024;
  const auto width = std::min({guestTransforms, 8uz, 1 + extraBytes / (meshPoints() * sizeof(std::int32_t))});
  if (guestTransforms > 1)
    potentialBuffer.reserveDevice(*context, guestTransforms * spectrumPoints() * 2 * sizeof(float));
  if (width > 1)
  {
    const std::vector<std::int32_t> zeros(width * meshPoints(), 0);
    uploadTable(*context, meshBuffer, zeros.data(), zeros.size() * sizeof(std::int32_t));
  }

  using Entry = std::array<std::uint32_t, 4>;
  std::vector<Entry> slices, tiles;
  constexpr auto side = static_cast<std::uint32_t>(productTile);
  for (std::uint32_t i = 0; i < guestTransforms; ++i)
  {
    if (i % width == 0)
      guestBatches.push_back({static_cast<std::uint32_t>(slices.size()), 0, 0,
                              static_cast<std::uint32_t>(i * spectrumPoints())});
    auto& batch = guestBatches.back();
    const auto grid = static_cast<std::uint32_t>(batch.transforms++ * meshPoints());
    // Permanent and induced slices share one FFT batch. Their spread kernels
    // are separate because combining the spline recurrences breaks Metal.
    const bool induced = i >= permanentTransforms;
    const auto& range = ranges[induced ? inducedTargets[i - permanentTransforms] : guestSources[i]];
    auto& sliceCount = induced ? batch.probeSlices : batch.slices;
    const auto append = [&](std::uint32_t first, std::uint32_t count, bool bond)
    {
      while (count)
      {
        const auto n = std::min(count, static_cast<std::uint32_t>(pointGroup));
        slices.push_back({first, n, grid, static_cast<std::uint32_t>(bond)});
        first += n;
        count -= n;
        ++sliceCount;
      }
    };
    append(range.firstAtom, range.atoms, false);
    if (!induced) append(range.firstBond, range.bonds, true);
    // Two spectra fit in one reduction (two self, two remainder, one cross).
    if (guestTransforms == 2)
    {
      if (i == 0) tiles.push_back({0u, 0u, 0u, 5u});
      continue;
    }
    // A full block shares the four spectra across its triangular
    // diagonal and the four products with the remaining sources.
    const auto block = i - i % side;
    if (block + side <= guestTransforms)
    {
      if (i == block)
      {
        for (std::uint32_t j = 0; j < block; j += side) tiles.push_back({i, j, 0u, 0u});
        tiles.push_back({i, i, 0u, 14u});
      }
      continue;
    }
    for (std::uint32_t j = 0; j < i + 2; j += side)
      tiles.push_back({i, 0u, j, std::min(side, i + 2 - j)});
  }
  productTiles = tiles.size();
  uploadTable(*context, guestSlices, slices.data(), slices.size() * sizeof(Entry));
  uploadTable(*context, guestTiles, tiles.data(), tiles.size() * sizeof(Entry));
  productBuffer.reserveDevice(*context, columns * productGroups * sizeof(float));
  // Avoid a final launch for small mixtures. For larger ones reduce the
  // partials to one value per column, independent of the mesh dimensions.
  productStride = guestTransforms <= 3 ? productGroups : 1;
  if (productStride != productGroups)
    reducedProducts.reserveDevice(*context, columns * sizeof(float));
  else
    reducedProducts.reset();
  guestProducts.resize(columns * productStride);
}

void DeviceMesh::enqueueGuestSampling(DeviceBuffer position, DeviceBuffer slots, DeviceBuffer probes,
                                      bool profileStages)
{
  if (!guestTransforms) return;
  const auto groups = static_cast<std::uint32_t>(productGroups);
  const auto spectra = guestTransforms == 1 ? dataBuffer.get() : potentialBuffer.get();
  const auto transform = [&] {
    for (const auto& batch : guestBatches)
    {
      const DeviceArg spread[] = {DeviceArg::of(position),
                                  DeviceArg::of(slots),
                                  DeviceArg::of(dipoleBuffer ? dipoleBuffer.get() : position),
                                  DeviceArg::of(parameterBuffer.get()),
                                  DeviceArg::of(meshBuffer.get()),
                                  DeviceArg::of(guestSlices.get()),
                                  DeviceArg::value(batch.firstSlice)};
      if (batch.slices) context->launch(guestSpreadKernel, spread, batch.slices, pointGroup);
      if (batch.probeSlices)
      {
        const auto firstProbe = batch.firstSlice + batch.slices;
        const DeviceArg induced[] = {DeviceArg::of(probes), DeviceArg::of(parameterBuffer.get()),
                                     DeviceArg::of(meshBuffer.get()), DeviceArg::of(guestSlices.get()),
                                     DeviceArg::value(firstProbe)};
        context->launch(guestProbeKernel, induced, batch.probeSlices, pointGroup);
      }
      enqueueForwardTransforms(spectra, batch.transforms, batch.offset);
    }
  };
  auto output = productBuffer.get();
  const auto reduce = [&] {
    const auto count = static_cast<std::uint32_t>(spectrumPoints());
    const DeviceArg products[] = {DeviceArg::of(spectra), DeviceArg::of(permanentSpectrum.get()),
                                  DeviceArg::of(guestWeights.get()), DeviceArg::of(guestTiles.get()),
                                  DeviceArg::of(productBuffer.get()), DeviceArg::value(count), DeviceArg::value(groups)};
    context->launch(productKernel, products, productTiles * groups, influenceGroup);
    if (reducedProducts)
    {
      output = reducedProducts.get();
      const DeviceArg args[] = {DeviceArg::of(productBuffer.get()), DeviceArg::of(output), DeviceArg::value(groups)};
      context->launch(finishProductsKernel, args, guestProducts.size(), influenceGroup);
    }
  };
  if (profileStages)
  {
    guestFFTTime = context->profile(transform);
    guestProductTime = context->profile(reduce);
  }
  else
  {
    transform();
    reduce();
  }
  context->readResult(output, guestProducts.size() * sizeof(float), guestProducts.data());
}

void DeviceMesh::collectGuestSampling(std::span<GuestEnergy> energy, double total) const
{
  std::size_t offset = 0;
  const auto next = [&]()
  {
    const auto* begin = guestProducts.data() + offset;
    offset += productStride;
    return std::accumulate(begin, begin + productStride, 0.0);
  };
  for (std::size_t i = 0; i < permanentTransforms; ++i)
  {
    const auto a = guestSources[i];
    auto& e = energy[a];
    e.reciprocal[a] = next();
    e.cross = next();
    total -= e.reciprocal[a];
    for (std::size_t j = 0; j < i; ++j)
    {
      const auto b = guestSources[j];
      const double pair = next();
      energy[std::max(a, b)].reciprocal[std::min(a, b)] = pair;
      e.cross -= 2.0 * pair;
      energy[b].cross -= 2.0 * pair;
      total -= 2.0 * pair;
    }
  }
  // The influence already includes 1/2. Pair each induced spectrum only with
  // permanent sources. The total product recovers the omitted guest, if any.
  for (std::size_t i = 0; i < inducedTargets.size(); ++i)
  {
    auto& row = energy[inducedTargets[i]].directPolarization;
    double remainder = next();
    remainder += 0.5 * next();
    for (std::size_t j = 0; j < permanentTransforms; ++j)
    {
      const double pair = next();
      row[guestSources[j]] = pair;
      remainder -= pair;
    }
    if (permanentTransforms < guestSources.size()) row[guestSources.back()] = remainder;
    offset += i * productStride;  // induced-induced products are absent in direct polarization
  }
  if (permanentTransforms == guestSources.size()) return;
  // No host contribution. Each remaining cross sum is the interaction
  // with the omitted species. Keep the separately sampled rigid potential.
  const auto last = guestSources.back();
  for (std::size_t i = 0; i < permanentTransforms; ++i)
  {
    const auto a = guestSources[i];
    const double cross = std::exchange(energy[a].cross, 0.0);
    energy[std::max(a, last)].reciprocal[std::min(a, last)] = 0.5 * cross;
    total -= cross;
  }
  energy[last].reciprocal[last] = total;
}

// Both physical solves use the same FFT plan, mesh and influence. Only
// the source preparation and the response accumulated on the sites differ.
void DeviceMesh::enqueueSolve(InfluencePass pass, DeviceDipoleProfile& profile)
{
  profile.run(*context, profile.forward, [&] { enqueueForwardTransforms(dataBuffer.get()); });
  profile.run(*context, profile.influence, [&] { enqueueInfluence(pass); });
  profile.run(*context, profile.backward, [&] { enqueueBackwardTransforms(); });
}

// Iterations update neither the retained permanent spectrum nor its partial sums.
void DeviceMesh::enqueueMutualField(DeviceBuffer sites, DeviceBuffer gradients, std::uint32_t count)
{
  const DeviceArg args[] = {DeviceArg::of(sites), DeviceArg::of(parameterBuffer.get()),
                            DeviceArg::of(meshBuffer.get()), DeviceArg::value(count)};
  context->launch(mutualSpreadKernel, args, divideRoundUp(count, pointGroup), pointGroup);
  DeviceDipoleProfile unused{};
  enqueueSolve(InfluencePass::MutualField, unused);
  interpolateDipoles(sites, gradients, count, 4u);
}

void DeviceMesh::enqueueReaction(DeviceBuffer position, DeviceBuffer force, DeviceBuffer probes, std::uint32_t count,
                                 std::uint32_t atoms, DeviceDipoleProfile* timings, DeviceBuffer slots, DeviceBuffer mutualGradients)
{
  DeviceDipoleProfile unused{};
  auto& profile = timings ? *timings : unused;
  // The permanent forward transform cleared the fixed-point grid. Spread only induced moments.
  profile.run(*context, profile.spread, [&] {
    if (!mutualGradients && cacheSpline(count, atoms))
    {
      const DeviceArg args[] = {DeviceArg::of(probes), DeviceArg::of(parameterBuffer.get()),
                                DeviceArg::of(meshBuffer.get()), DeviceArg::of(dataBuffer.get()), DeviceArg::value(count)};
      context->launch(inducedSpreadKernel, args, divideRoundUp(count, pointGroup), pointGroup);
    }
    else
      spreadMoments(probes, count);
  });
  enqueueSolve(mutualGradients ? InfluencePass::MutualReaction : InfluencePass::Reaction, profile);
  // Add the induced field's Hessian times mu and its moment derivative.
  if (mutualGradients) interpolateDipoles(probes, mutualGradients, count, 1u);
  profile.run(*context, profile.reaction, [&] {
    if (!frameworkSpectrum) return enqueueInterpolate(position, force, true);
    // The adjoint of the restricted spread acts on exactly the same host sites.
    const std::uint32_t zero = 0;
    const DeviceArg args[] = {DeviceArg::of(probes), DeviceArg::of(parameterBuffer.get()),
                              DeviceArg::of(potentialBuffer.get()), DeviceArg::of(dipoleGradientBuffer.get()),
                              DeviceArg::of(position), DeviceArg::of(force), DeviceArg::of(slots),
                              DeviceArg::of(dataBuffer.get()), DeviceArg::value(zero), DeviceArg::value(atoms),
                              DeviceArg::value(zero), DeviceArg::value(count)};
    context->launch(probeKernel, args, divideRoundUp(atoms - count, pointGroup), pointGroup);
    interpolateDipoles(dipoleBuffer.get(), dipoleGradientBuffer.get(), static_cast<std::uint32_t>(dipoleCount), 1u);
  });
}

void DeviceMesh::enqueue(DeviceBuffer position, DeviceBuffer force, bool interpolate, DeviceBuffer slots)
{
  writeParameters(false);
  if (fixedCount && !fixedPowerReady)
  {
    enqueueSpread(position, slots, true);
    enqueueForwardTransforms(dataBuffer.get());
    if (parameters.axisCount)
    {
      const auto bytes = spectrumPoints() * 2 * sizeof(float);
      const auto end = static_cast<std::uint32_t>(dipoleCount);
      context->copy(dataBuffer.get(), 0, fixedPower.get(), 0, bytes);
      for (std::uint32_t axis = 1; axis <= parameters.axisCount; ++axis)
      {
        spreadMoments(dipoleBuffer.get(), end, end - fixedBonds, axis);
        enqueueForwardTransforms(dataBuffer.get());
        context->copy(dataBuffer.get(), 0, fixedPower.get(), axis * bytes, bytes);
      }
      fixedPowerReady = true;
    }
    else if (fixedBonds)
    {
      enqueueInfluence(InfluencePass::Fixed);
      enqueueBackwardTransforms();
      interpolateDipoles(dipoleBuffer.get(), dipoleGradientBuffer.get(), static_cast<std::uint32_t>(dipoleCount), 3u);
    }
    else
    {
      // Fixed fractional coordinates keep the charge assignment unchanged even under shear.
      // Store just the power. The permanent pass applies the current cell's influence function.
      const auto count = static_cast<std::uint32_t>(spectrumPoints());
      const DeviceArg args[] = {DeviceArg::of(dataBuffer.get()), DeviceArg::of(fixedPower.get()), DeviceArg::value(count)};
      context->launch(fixedPowerKernel, args, divideRoundUp(count, pointGroup), pointGroup);
      fixedPowerReady = true;
    }
  }
  enqueueSpread(position);
  DeviceDipoleProfile unused{};
  enqueueSolve(InfluencePass::Permanent, unused);
  if (interpolate) enqueueInterpolate(position, force);
}

void DeviceMesh::profile(DeviceBuffer position, DeviceBuffer force)
{
  writeParameters(true);
  // every stage runs on the state its predecessor leaves (the spreading is reset by the forward transforms, which
  // zero the mesh and are repeated untimed before every timed spreading)
  auto timed = [&](auto&& stage, auto&& reset) -> double
  {
    double best = std::numeric_limits<double>::max();
    for (std::size_t run = 0; run < 3; ++run)
    {
      reset();
      best = std::min(best, context->profile(stage).count());
    }
    return best;
  };
  auto nothing = [] {};
  stageTimes[0] = timed([&] { enqueueSpread(position); }, [&] { enqueueForwardTransforms(dataBuffer.get()); });
  stageTimes[1] = timed([&] { enqueueForwardTransforms(dataBuffer.get()); }, [&] { enqueueSpread(position); });
  stageTimes[2] = timed([&] { enqueueInfluence(InfluencePass::Fixed); }, nothing);
  stageTimes[3] = timed([&] { enqueueBackwardTransforms(); }, nothing);
  stageTimes[4] = timed([&] { enqueueInterpolate(position, force); }, nothing);
  profiled = true;
}

void DeviceMesh::enqueueRead()
{
  if (!dipoles.empty())
    context->read(dipoleGradientBuffer.get(), 0, dipoles.size() * sizeof(DipoleData), dipoleGradients.data());
  context->readResult(partialBuffer.get(), hostPartials.size() * sizeof(float), hostPartials.data());
}

DevicePartialRows DeviceMesh::partialRows() const
{
  return {partialBuffer.get(), 0, influenceGroups, influencePartials};
}

void DeviceMesh::collect(double& energy, double3x3& strain, double& singleIonSum, double3x3& singleIonStrain,
                         std::span<const float> compact) const
{
  double sums[influencePartials] = {};
  partialRows().sum(sums, hostPartials, compact);
  // symmetric tensors: xx xy xz yy yz zz
  auto tensor = [&](std::size_t first) -> double3x3
  {
    double3x3 t{};
    t.ax = sums[first];
    t.bx = t.ay = sums[first + 1];
    t.cx = t.az = sums[first + 2];
    t.by = sums[first + 3];
    t.cy = t.bz = sums[first + 4];
    t.cz = sums[first + 5];
    return t;
  };
  energy = sums[0];
  strain = tensor(1);
  singleIonSum = sums[7];
  singleIonStrain = tensor(8);
}

std::string DeviceMesh::status() const
{
  std::string text = std::format(
      "    particle-mesh Ewald on the device: mesh {} x {} x {}, B-spline order {}, alpha {:.6f} A^-1 (single "
      "precision, fixed-point spreading, real-to-complex FFT of {} x {} x {} spectrum points, tiles {}/{}/{} lines)\n",
      mesh.x, mesh.y, mesh.z, order, alpha, mesh.x, mesh.y, mesh.z / 2 + 1, planX.tile, planY.tile, planZ.tile);
  if (parameters.isotropicTensor)
    text += std::format("    cached fixed bond spectra: isotropic tensor, {} bytes\n",
                        (parameters.axisCount + 1uz) * spectrumPoints() * 2 * sizeof(float));
  else if (parameters.axisCount)
    text += std::format("    cached fixed bond spectra: {} {}, {} bytes\n", parameters.axisCount,
                        parameters.axisCount == 1 ? "axis" : "axes",
                        (parameters.axisCount + 1uz) * spectrumPoints() * 2 * sizeof(float));
  else if (fixedBonds)
    text += "    fixed bond correction: live mesh solve\n";
  if (profiled)
  {
    text += std::format(
        "    device mesh stages (sampled, ms): spreading {:.3f}, forward FFTs with the conversion {:.3f}, influence "
        "{:.3f}, backward FFTs {:.3f}, interpolation {:.3f}\n",
        1e3 * stageTimes[0], 1e3 * stageTimes[1], 1e3 * stageTimes[2], 1e3 * stageTimes[3], 1e3 * stageTimes[4]);
  }
  return text;
}
