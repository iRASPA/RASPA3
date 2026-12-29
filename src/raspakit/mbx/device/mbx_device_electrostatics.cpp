module;

#define MBX_GPU_PME_COMPANION
#include "../gpu-pme/co2_spline_reuse.h"
#include "potential/electrostatics/guest_pme_cuda.h"

module mbx_device_electrostatics;

import std;

import finite_double;
import spatial_decomposition_device_context;
import spatial_decomposition_opencl_context;
#ifdef RASPA_DEVICE_METAL
import spatial_decomposition_metal_context;
#endif
#ifdef RASPA_DEVICE_CUDA
import spatial_decomposition_cuda_context;
#endif

// The host side of the MBX electrostatics on a device context: see mbx_device_electrostatics.ixx. The entry points
// at the end of this file have the names and the meaning of those of mbx/gpu-pme (guest_pme_cuda.cu, full_water.cu,
// full_co2.cu), whose comments name the MBX routines they follow.

// A rigid framework for the device (framework_field_cuda.h of mbx/gpu-pme, whose entry points are at the end of this
// file): the reciprocal potential of its charges on the mesh, and the charges for the real-space sum. The copies
// here are of the host; a thread puts them on its device when it first evaluates with the framework. The type
// belongs to the global module, as its declaration in the MBX sources does.
extern "C++"
{
  struct mbx_gpu_framework_field
  {
    unsigned long long id{};
    std::array<int, 3> dimensions{};
    std::array<double, 9> lattice{};
    double alpha{}, cutoffSquared{};
    std::vector<double> mesh, positions, charges;
  };
}

namespace
{
thread_local mbx_gpu_framework_field* activeFramework = nullptr;
constexpr std::size_t groupSize = 64;
constexpr int splineOrder = 6;  // of the full electrostatics (MBX_ORDER of the kernels)
// the dipole tensors of the full electrostatics are a dense matrix of the sites
constexpr std::size_t maximumTensorBytes = std::size_t{3} << 30;

thread_local bool enabled = false;
thread_local unsigned long long completedCalls = 0;
thread_local MBXDevice::Backend requestedBackend = MBXDevice::Backend::Automatic;
// An explicit MBXDevice in simulation.json holds for every thread of the run (the AutoTune pilots, the threads of
// the energy-bias grid), unlike MBXDevice::select, which is of the thread that calls it.
std::atomic<MBXDevice::Backend> inputBackend{MBXDevice::Backend::Automatic};

std::uint32_t narrow(std::size_t value, const char* what)
{
  if (value > std::numeric_limits<std::uint32_t>::max() / 4u)
    throw std::overflow_error(std::format("MBX device electrostatics: {} exceed 32-bit kernel indexing", what));
  return static_cast<std::uint32_t>(value);
}

bool backendAvailable(MBXDevice::Backend backend)
{
  switch (backend)
  {
    case MBXDevice::Backend::OpenCL:
      return openclAvailable();
    case MBXDevice::Backend::Metal:
#ifdef RASPA_DEVICE_METAL
      return metalAvailable();
#else
      return false;
#endif
    case MBXDevice::Backend::CUDA:
#ifdef RASPA_DEVICE_CUDA
      return cudaAvailable();
#else
      return false;
#endif
    case MBXDevice::Backend::Automatic:
      break;
  }
  return backendAvailable(MBXDevice::Backend::Metal) || backendAvailable(MBXDevice::Backend::CUDA) ||
         backendAvailable(MBXDevice::Backend::OpenCL);
}

MBXDevice::Backend resolveBackend()
{
  MBXDevice::Backend backend = requestedBackend;
  if (backend == MBXDevice::Backend::Automatic) backend = inputBackend.load(std::memory_order_relaxed);
  if (backend == MBXDevice::Backend::Automatic)
  {
    if (const char* name = std::getenv("RASPA_MBX_GPU_DEVICE"))
    {
      const std::string_view value(name);
      if (value == "opencl")
        backend = MBXDevice::Backend::OpenCL;
      else if (value == "metal")
        backend = MBXDevice::Backend::Metal;
      else if (value == "cuda")
        backend = MBXDevice::Backend::CUDA;
      else
        throw std::invalid_argument("RASPA_MBX_GPU_DEVICE must be opencl, metal or cuda");
    }
  }
  if (backend == MBXDevice::Backend::Automatic)
  {
    for (const MBXDevice::Backend candidate :
         {MBXDevice::Backend::Metal, MBXDevice::Backend::CUDA, MBXDevice::Backend::OpenCL})
    {
      if (backendAvailable(candidate)) return candidate;
    }
    throw std::runtime_error("MBX device electrostatics: no OpenCL, Metal or CUDA device is available");
  }
  if (!backendAvailable(backend))
    throw std::runtime_error("MBX device electrostatics: the requested device is not available in this build");
  return backend;
}

std::unique_ptr<DeviceContext> createContext(MBXDevice::Backend backend)
{
  switch (backend)
  {
#ifdef RASPA_DEVICE_METAL
    case MBXDevice::Backend::Metal:
      return createMetalContext();
#endif
#ifdef RASPA_DEVICE_CUDA
    case MBXDevice::Backend::CUDA:
      return createCUDAContext();
#endif
    default:
      return createOpenCLContext();
  }
}

std::vector<std::uint32_t> primeFactors(std::uint32_t n)
{
  std::vector<std::uint32_t> factors;
  for (std::uint32_t p = 2; p * p <= n; ++p)
  {
    while (n % p == 0)
    {
      factors.push_back(p);
      n /= p;
    }
  }
  if (n > 1) factors.push_back(n);
  return factors;
}

/// What a thread holds on its device.
struct Workspace
{
  MBXDevice::Backend backend;
  std::unique_ptr<DeviceContext> context;
  bool useDouble{false};
  std::size_t realBytes{sizeof(float)};
  std::string source;
  std::string program;
  std::map<std::string, DeviceKernel, std::less<>> kernels;

  struct Buffer
  {
    DeviceBufferOwner owner;
    std::size_t bytes{0};
  };
  struct Twiddle
  {
    Buffer buffer;
    std::vector<std::uint32_t> radices;
  };
  std::map<std::uint32_t, Twiddle> twiddles;
  Buffer meshA, meshB;
  // The reciprocal-only bridge supplies the mesh key. Other callers supply the coefficient values.
  struct Influence
  {
    std::optional<mbx_gpu::InfluenceKey> key;
    std::vector<double> saved;
    Buffer buffer;
  };
  std::array<Influence, 2> influences;
  unsigned replaceInfluence{0};
  // particle-mesh Ewald of the molecules
  Buffer starts, splines, quanta, probeStarts, probeSplines, probeQuanta, parameters, output, rowOffset, members;
  // full electrostatics
  Buffer position, charge, factor, cell, hostPhi, hostField, phi, field, tensors, dipoles, reciprocalField, applied,
      axisIndices, axisValue, axisGradient;
  std::vector<double> savedCharges, savedFactors;
  // the rigid framework this thread has on its device ('mbx_gpu_framework_field::id', none: 0)
  Buffer frameworkMesh, frameworkPosition, frameworkCharge, frameworkAxisIndices, frameworkAxisValue,
      frameworkAxisGradient;
  unsigned long long framework{0};
  struct Table
  {
    unsigned long long id{};
    int count{};
    int degree{}, order{};  ///< What the device copy was made for: a table is not used for another.
  };
  Table sourceTable, probeTable;
  // Host buffers for the guest mesh and, when different, the framework mesh. The
  // coefficients and indices are recomputed from the current coordinates each time.
  struct SplineTable
  {
    std::vector<int> indices;
    std::vector<double> values, gradients;
    void resize(std::size_t count)
    {
      indices.resize(count);
      values.resize(count);
      gradients.resize(count);
    }
  };
  SplineTable guestSplines, frameworkSplines;
  std::vector<float> narrowed;
  std::vector<float> readFloats;

  explicit Workspace(MBXDevice::Backend chosen) : backend(chosen), context(createContext(chosen))
  {
    useDouble = context->supportsDouble();
    realBytes = useDouble ? sizeof(double) : sizeof(float);
    if (useDouble)
    {
      if (backend == MBXDevice::Backend::OpenCL) source += "#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n";
      source += "#define REAL double\n#define RL(x) x\n#define REAL_EPSILON 2.220446049250313e-16\n"
                "#define REAL_HUGE 1.0e300\n#define REAL_TINY 1.0e-300\n#define REAL_EXP_RANGE 700.0\n"
                "#define REAL_SERIES_LIMIT 0.5\n"
                "#define REAL_NOT_A_NUMBER (sqrt(-1.0))\n";
      program = "mbx_electrostatics_double";
    }
    else
    {
      // (Metal and OpenCL without cl_khr_fp64: the fields come in single precision, see mbx_device_electrostatics.ixx)
      static std::once_flag warned;
      std::call_once(warned,
                     [&]
                     {
                       std::println(std::cerr,
                                    "WARNING: MBX device electrostatics on '{}' runs in single precision. Permanent "
                                    "and induced energies carry float rounding; check MC energy differences "
                                    "against a CPU run or use a device with double precision.",
                                    context->deviceName());
                     });
      source += "#define REAL float\n#define RL(x) x##f\n#define REAL_EPSILON 1.1920929e-7f\n"
                "#define REAL_HUGE 1.0e30f\n#define REAL_TINY 1.0e-30f\n#define REAL_EXP_RANGE 80.0f\n"
                "#define REAL_SERIES_LIMIT 1.0f\n"
                "#define REAL_NOT_A_NUMBER (sqrt(-1.0f))\n";
      program = "mbx_electrostatics_single";
    }
    source += mbxDeviceKernelSource;
  }

  DeviceKernel kernel(std::string_view name)
  {
    auto found = kernels.find(name);
    if (found == kernels.end())
    {
      found = kernels
                  .emplace(std::string(name),
                           context->compileKernel(program, source.c_str(), DeviceMath::Strict, name))
                  .first;
    }
    return found->second;
  }

  void reserve(Buffer& buffer, std::size_t bytes)
  {
    if (bytes <= buffer.bytes && buffer.owner) return;
    buffer.owner.allocate(*context, bytes, DeviceMemory::Device);
    buffer.bytes = std::max<std::size_t>(bytes, 1);
  }
  void reserveReals(Buffer& buffer, std::size_t count) { reserve(buffer, count * realBytes); }

  template <typename T>
  void upload(Buffer& buffer, std::span<const T> values)
  {
    reserve(buffer, values.size_bytes());
    if (!values.empty()) context->write(buffer.owner.get(), 0, values.size_bytes(), values.data(), true);
  }

  void uploadReals(Buffer& buffer, std::span<const double> values)
  {
    if (useDouble)
    {
      upload<double>(buffer, values);
      return;
    }
    narrowed.resize(values.size());
    std::ranges::transform(values, narrowed.begin(), [](double v) { return static_cast<float>(v); });
    upload<float>(buffer, narrowed);
  }

  void uploadSiteParameter(Buffer& buffer, std::vector<double>& saved, std::span<const double> values, bool reuse)
  {
    if (reuse && saved.size() == values.size() && std::memcmp(saved.data(), values.data(), values.size_bytes()) == 0)
      return;
    saved.clear();
    uploadReals(buffer, values);
    if (reuse) saved.assign(values.begin(), values.end());
  }

  void readReals(const Buffer& buffer, std::span<double> values)
  {
    if (values.empty()) return;
    if (useDouble)
    {
      context->read(buffer.owner.get(), 0, values.size_bytes(), values.data());
      context->finish();
      return;
    }
    readFloats.resize(values.size());
    context->read(buffer.owner.get(), 0, readFloats.size() * sizeof(float), readFloats.data());
    context->finish();
    std::ranges::copy(readFloats, values.begin());
  }

  /// A REAL value argument of a kernel: the two members outlive the launch.
  struct Real
  {
    float single;
    double wide;
    explicit Real(double value) : single(static_cast<float>(value)), wide(value) {}
  };
  DeviceArg real(const Real& value) const
  {
    return useDouble ? DeviceArg::value(value.wide) : DeviceArg::value(value.single);
  }

  void launch(std::string_view name, std::span<const DeviceArg> arguments, std::size_t items)
  {
    const DeviceKernel k = kernel(name);
    // (a context that can not tell the limit of a kernel answers 0: the size that was asked for is used then)
    const std::size_t limit = context->maxGroupSize(k);
    const std::size_t group = std::max<std::size_t>(limit ? std::min(groupSize, limit) : groupSize, 1);
    context->launch(k, arguments, (std::max<std::size_t>(items, 1) + group - 1) / group, group);
  }

  Twiddle& twiddle(std::uint32_t n)
  {
    auto found = twiddles.find(n);
    if (found == twiddles.end())
    {
      Twiddle fresh;
      fresh.radices = primeFactors(n);
      std::vector<double> roots(2 * static_cast<std::size_t>(n));
      for (std::uint32_t k = 0; k < n; ++k)
      {
        const double angle = -2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(n);
        roots[2 * k] = std::cos(angle);
        roots[2 * k + 1] = std::sin(angle);
      }
      uploadReals(fresh.buffer, roots);
      found = twiddles.emplace(n, std::move(fresh)).first;
    }
    return found->second;
  }

  /// Transforms the complex mesh in `meshA` (the first index fastest); the result is in `meshA` again.
  void transform(std::array<std::uint32_t, 3> dimensions, bool inverse)
  {
    const std::uint32_t total = dimensions[0] * dimensions[1] * dimensions[2];
    const Real direction(inverse ? -1.0 : 1.0);
    std::uint32_t axisStride = 1;
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      const std::uint32_t n = dimensions[axis];
      Twiddle& table = twiddle(n);
      std::uint32_t s = 1;
      for (const std::uint32_t r : table.radices)
      {
        const DeviceArg arguments[] = {DeviceArg::of(meshA.owner.get()),
                                       DeviceArg::of(meshB.owner.get()),
                                       DeviceArg::of(table.buffer.owner.get()),
                                       DeviceArg::value(n),
                                       DeviceArg::value(axisStride),
                                       DeviceArg::value(s),
                                       DeviceArg::value(r),
                                       DeviceArg::value(total),
                                       real(direction)};
        launch("mbxFftStage", arguments, total);
        std::swap(meshA, meshB);
        s *= r;
      }
      axisStride *= n;
    }
  }

  /// A stage of the first axis: of the whole mesh, or the one that narrows it to or widens it from the half.
  void stageOfFirstAxis(std::string_view name, Twiddle& table, std::uint32_t n, std::uint32_t s, std::uint32_t r,
                        std::uint32_t total, const Real& direction)
  {
    const std::uint32_t unit = 1;
    if (name == "mbxFftStage")
    {
      const DeviceArg arguments[] = {DeviceArg::of(meshA.owner.get()), DeviceArg::of(meshB.owner.get()),
                                     DeviceArg::of(table.buffer.owner.get()), DeviceArg::value(n),
                                     DeviceArg::value(unit), DeviceArg::value(s),
                                     DeviceArg::value(r), DeviceArg::value(total),
                                     real(direction)};
      launch(name, arguments, total);
    }
    else
    {
      const DeviceArg arguments[] = {DeviceArg::of(meshA.owner.get()), DeviceArg::of(meshB.owner.get()),
                                     DeviceArg::of(table.buffer.owner.get()), DeviceArg::value(n),
                                     DeviceArg::value(s), DeviceArg::value(r),
                                     DeviceArg::value(total), real(direction)};
      launch(name, arguments, total);
    }
    std::swap(meshA, meshB);
  }

  void stagesOfAxis(std::uint32_t n, std::uint32_t axisStride, std::uint32_t total, const Real& direction)
  {
    Twiddle& table = twiddle(n);
    std::uint32_t s = 1;
    for (const std::uint32_t r : table.radices)
    {
      const DeviceArg arguments[] = {DeviceArg::of(meshA.owner.get()), DeviceArg::of(meshB.owner.get()),
                                     DeviceArg::of(table.buffer.owner.get()), DeviceArg::value(n),
                                     DeviceArg::value(axisStride), DeviceArg::value(s),
                                     DeviceArg::value(r), DeviceArg::value(total),
                                     real(direction)};
      launch("mbxFftStage", arguments, total);
      std::swap(meshA, meshB);
      s *= r;
    }
  }

  /// The real mesh in `meshA` (imaginary parts zero) to its spectrum, times the influence function of helPME, and
  /// back: the real parts of `meshA` are the result. The spectrum is held for half of the first axis, as helPME
  /// and FFTW hold it; both transforms are unnormalized.
  void convolveReal(DeviceBuffer influenceBuffer, std::array<std::uint32_t, 3> dimensions)
  {
    const std::uint32_t na = dimensions[0], nb = dimensions[1], nc = dimensions[2];
    if (na < 2)
    {
      transform(dimensions, false);
      convolve(influenceBuffer, dimensions);
      transform(dimensions, true);
      return;
    }
    const std::uint32_t total = na * nb * nc;
    const std::uint32_t halfA = na / 2 + 1;
    const std::uint32_t halfTotal = halfA * nb * nc;
    const Real forward(1.0), backward(-1.0);
    Twiddle& table = twiddle(na);
    const std::size_t stages = table.radices.size();

    std::uint32_t s = 1;
    for (std::size_t i = 0; i < stages; ++i)
    {
      const std::uint32_t r = table.radices[i];
      if (i + 1 == stages)
        stageOfFirstAxis("mbxFftNarrow", table, na, s, r, halfTotal, forward);
      else
        stageOfFirstAxis("mbxFftStage", table, na, s, r, total, forward);
      s *= r;
    }
    stagesOfAxis(nb, halfA, halfTotal, forward);
    stagesOfAxis(nc, halfA * nb, halfTotal, forward);
    {
      const DeviceArg arguments[] = {DeviceArg::of(influenceBuffer), DeviceArg::of(meshA.owner.get()),
                                     DeviceArg::value(halfA),        DeviceArg::value(nb),
                                     DeviceArg::value(nc),           DeviceArg::value(halfTotal)};
      launch("mbxConvolveHalf", arguments, halfTotal);
    }
    stagesOfAxis(nc, halfA * nb, halfTotal, backward);
    stagesOfAxis(nb, halfA, halfTotal, backward);
    s = 1;
    for (std::size_t i = 0; i < stages; ++i)
    {
      const std::uint32_t r = table.radices[i];
      stageOfFirstAxis(i == 0 ? "mbxFftWiden" : "mbxFftStage", table, na, s, r, total, backward);
      s *= r;
    }
  }

  DeviceBuffer influence(const double* host, std::size_t count, const mbx_gpu::InfluenceKey* key = nullptr)
  {
    for (unsigned i = 0; i < 2; ++i)
    {
      Influence& entry = influences[i];
      if ((key && entry.key && mbx_gpu::same_key(*key, *entry.key)) ||
          (!key && entry.saved.size() == count && std::memcmp(entry.saved.data(), host, count * sizeof(double)) == 0))
      {
        // the other one is replaced next: the cell of a rejected volume trial, not the one in use
        replaceInfluence = 1 - i;
        return entry.buffer.owner.get();
      }
    }
    const unsigned replaced = replaceInfluence;
    replaceInfluence = 1 - replaced;
    Influence& entry = influences[replaced];
    entry.key.reset();
    entry.saved.clear();
    uploadReals(entry.buffer, std::span<const double>(host, count));
    if (key)
      entry.key = *key;
    else
      entry.saved.assign(host, host + count);
    return entry.buffer.owner.get();
  }

  void convolve(DeviceBuffer influenceBuffer, std::array<std::uint32_t, 3> dimensions)
  {
    const std::uint32_t total = dimensions[0] * dimensions[1] * dimensions[2];
    const DeviceArg arguments[] = {DeviceArg::of(influenceBuffer),    DeviceArg::of(meshA.owner.get()),
                                   DeviceArg::value(dimensions[0]),   DeviceArg::value(dimensions[1]),
                                   DeviceArg::value(dimensions[2]),   DeviceArg::value(total)};
    launch("mbxConvolve", arguments, total);
  }
};

thread_local std::unique_ptr<Workspace> workspaceOfThread;

Workspace& workspace()
{
  if (!workspaceOfThread) workspaceOfThread = std::make_unique<Workspace>(resolveBackend());
  return *workspaceOfThread;
}

void releaseFramework(Workspace& ws)
{
  ws.framework = 0;
  ws.frameworkMesh = {};
  ws.frameworkPosition = {};
  ws.frameworkCharge = {};
}

// The mesh and the charges of a framework on the device of this thread.
void uploadFramework(Workspace& ws, const mbx_gpu_framework_field& framework)
{
  if (ws.framework == framework.id) return;
  ws.framework = 0;
  ws.uploadReals(ws.frameworkMesh, framework.mesh);
  ws.uploadReals(ws.frameworkPosition, framework.positions);
  ws.uploadReals(ws.frameworkCharge, framework.charges);
  ws.framework = framework.id;
}

std::array<std::uint32_t, 3> meshDimensions(int a, int b, int c, int order)
{
  if (order <= 0 || a < order || b < order || c < order)
    throw std::invalid_argument("MBX device electrostatics: the spline order must fit each mesh dimension");
  // (each factor is below 2^31 and the product of two of them is checked before the third is taken in)
  const std::size_t plane = static_cast<std::size_t>(a) * static_cast<std::size_t>(b);
  narrow(2 * plane, "mesh points");
  narrow(2 * plane * static_cast<std::size_t>(c), "mesh points");
  return {static_cast<std::uint32_t>(a), static_cast<std::uint32_t>(b), static_cast<std::uint32_t>(c)};
}

/// The sites of every mesh row (second and third index), in the order of the sites: the one writer of a mesh
/// point adds them in that order.
template <typename RowsOfSite>
void uploadRows(Workspace& ws, std::array<std::uint32_t, 3> dimensions, std::size_t sites, std::size_t rowsPerSite,
                RowsOfSite&& rowsOfSite)
{
  const std::size_t rowCount = static_cast<std::size_t>(dimensions[1]) * dimensions[2];
  std::vector<std::uint32_t> boundary(rowCount + 1, 0);
  narrow(sites * rowsPerSite, "mesh row entries");
  for (std::size_t site = 0; site < sites; ++site)
    rowsOfSite(site, [&](std::size_t row) { ++boundary[row + 1]; });
  for (std::size_t row = 0; row < rowCount; ++row) boundary[row + 1] += boundary[row];
  std::vector<std::uint32_t> cursor(boundary.begin(), boundary.end() - 1);
  std::vector<int> entries(boundary.back());
  for (std::size_t site = 0; site < sites; ++site)
    rowsOfSite(site, [&](std::size_t row) { entries[cursor[row]++] = static_cast<int>(site); });
  ws.upload<std::uint32_t>(ws.rowOffset, boundary);
  ws.upload<int>(ws.members, entries);
}

void validate(const mbx_gpu::Mesh& mesh, const mbx_gpu::Sites& sites)
{
  if (sites.count < 0 || sites.degree < 0 || sites.components <= 0 || !sites.quanta ||
      (sites.count && (!sites.splines || !sites.starts)))
    throw std::invalid_argument("MBX device PME: incomplete spline description");
  for (std::size_t i = 0; i < static_cast<std::size_t>(sites.components) * 3; ++i)
  {
    if (sites.quanta[i] < 0 || sites.quanta[i] > sites.degree)
      throw std::invalid_argument("MBX device PME: invalid spline derivative");
  }
  const int dimensions[] = {mesh.a, mesh.b, mesh.c};
  for (std::size_t i = 0; i < static_cast<std::size_t>(sites.count) * 3; ++i)
  {
    if (sites.starts[i] < 0 || sites.starts[i] >= dimensions[i % 3])
      throw std::invalid_argument("MBX device PME: spline starts outside the mesh");
  }
}

void uploadSites(Workspace& ws, const mbx_gpu::Mesh& mesh, const mbx_gpu::Sites& sites, Workspace::Buffer& starts,
                 Workspace::Buffer& splines, Workspace::Table& saved)
{
  if (sites.table && saved.id == sites.table && saved.count >= sites.count && saved.degree == sites.degree &&
      saved.order == mesh.order)
    return;
  saved = {};
  const std::size_t axes = static_cast<std::size_t>(sites.count) * 3;
  ws.upload<int>(starts, std::span<const int>(sites.starts, axes));
  ws.uploadReals(splines, std::span<const double>(sites.splines, axes * (static_cast<std::size_t>(sites.degree) + 1) *
                                                                      static_cast<std::size_t>(mesh.order)));
  saved = {sites.table, sites.count, sites.degree, mesh.order};
}

/// The particle-mesh Ewald potential of the sources at the probes (mbx_gpu::potential).
void potential(const mbx_gpu::Mesh& mesh, const mbx_gpu::Influence& influence, const mbx_gpu::Sites& sources,
               const double* fractionalParameters, const mbx_gpu::Sites& probes, double* fractionalPotential)
{
  const std::array<std::uint32_t, 3> dimensions = meshDimensions(mesh.a, mesh.b, mesh.c, mesh.order);
  validate(mesh, sources);
  validate(mesh, probes);
  if (!influence.values_yxz || (sources.count && !fractionalParameters) || (probes.count && !fractionalPotential))
    throw std::invalid_argument("MBX device PME: missing data");
  // (the influence function on the device is found by its key: one of another mesh has another size)
  if (influence.key.a != mesh.a || influence.key.b != mesh.b || influence.key.c != mesh.c ||
      influence.key.order != mesh.order || influence.key.power != 1)
    throw std::invalid_argument("MBX device PME: the influence function is not that of the mesh");
  const std::size_t outputCount = static_cast<std::size_t>(probes.count) * static_cast<std::size_t>(probes.components);
  if (!outputCount) return;
  if (!sources.count)
  {
    std::fill_n(fractionalPotential, outputCount, 0.0);
    return;
  }
  for (const mbx_gpu::Sites* sites : {&sources, &probes})
  {
    // the kernels index the spline tables and the site values with 32 bits
    narrow(static_cast<std::size_t>(sites->count) * 3 * (static_cast<std::size_t>(sites->degree) + 1) *
               static_cast<std::size_t>(mesh.order),
           "spline values");
    narrow(static_cast<std::size_t>(sites->count) * static_cast<std::size_t>(sites->components), "site values");
  }
  Workspace& ws = workspace();
  const std::uint32_t total = dimensions[0] * dimensions[1] * dimensions[2];
  const std::size_t halfCount = (static_cast<std::size_t>(mesh.a) / 2 + 1) * dimensions[1] * dimensions[2];
  ws.reserveReals(ws.meshA, 2 * static_cast<std::size_t>(total));
  ws.reserveReals(ws.meshB, 2 * static_cast<std::size_t>(total));
  const DeviceBuffer influenceBuffer = ws.influence(influence.values_yxz, halfCount, &influence.key);

  const std::size_t order = static_cast<std::size_t>(mesh.order);
  uploadRows(ws, dimensions, static_cast<std::size_t>(sources.count), order * order,
             [&](std::size_t site, auto&& append)
             {
               const int* start = sources.starts + site * 3;
               for (std::size_t dz = 0; dz < order; ++dz)
               {
                 const std::size_t z = (static_cast<std::size_t>(start[2]) + dz) % dimensions[2];
                 for (std::size_t dy = 0; dy < order; ++dy)
                   append(z * dimensions[1] + (static_cast<std::size_t>(start[1]) + dy) % dimensions[1]);
               }
             });
  uploadSites(ws, mesh, sources, ws.starts, ws.splines, ws.sourceTable);
  ws.upload<int>(ws.quanta, std::span<const int>(sources.quanta, static_cast<std::size_t>(sources.components) * 3));
  const bool sharedTable = sources.starts == probes.starts && sources.splines == probes.splines &&
                           sources.count == probes.count && sources.degree == probes.degree;
  if (!sharedTable) uploadSites(ws, mesh, probes, ws.probeStarts, ws.probeSplines, ws.probeTable);
  ws.upload<int>(ws.probeQuanta,
                 std::span<const int>(probes.quanta, static_cast<std::size_t>(probes.components) * 3));
  ws.uploadReals(ws.parameters,
                 std::span<const double>(fractionalParameters, static_cast<std::size_t>(sources.count) *
                                                                   static_cast<std::size_t>(sources.components)));
  ws.reserveReals(ws.output, outputCount);

  const std::uint32_t orderValue = static_cast<std::uint32_t>(mesh.order);
  {
    const std::uint32_t degree = static_cast<std::uint32_t>(sources.degree);
    const std::uint32_t components = static_cast<std::uint32_t>(sources.components);
    const DeviceArg arguments[] = {DeviceArg::of(ws.starts.owner.get()),     DeviceArg::of(ws.splines.owner.get()),
                                   DeviceArg::of(ws.quanta.owner.get()),     DeviceArg::of(ws.parameters.owner.get()),
                                   DeviceArg::of(ws.rowOffset.owner.get()),  DeviceArg::of(ws.members.owner.get()),
                                   DeviceArg::of(ws.meshA.owner.get()),      DeviceArg::value(dimensions[0]),
                                   DeviceArg::value(dimensions[1]),          DeviceArg::value(dimensions[2]),
                                   DeviceArg::value(orderValue),             DeviceArg::value(degree),
                                   DeviceArg::value(components),             DeviceArg::value(total)};
    ws.launch("mbxSpread", arguments, total);
  }
  ws.convolveReal(influenceBuffer, dimensions);
  {
    const std::uint32_t degree = static_cast<std::uint32_t>(probes.degree);
    const std::uint32_t components = static_cast<std::uint32_t>(probes.components);
    const std::uint32_t outputs = narrow(outputCount, "site potentials");
    const DeviceArg arguments[] = {
        DeviceArg::of((sharedTable ? ws.starts : ws.probeStarts).owner.get()),
        DeviceArg::of((sharedTable ? ws.splines : ws.probeSplines).owner.get()),
        DeviceArg::of(ws.probeQuanta.owner.get()),
        DeviceArg::of(ws.meshA.owner.get()),
        DeviceArg::of(ws.output.owner.get()),
        DeviceArg::value(dimensions[0]),
        DeviceArg::value(dimensions[1]),
        DeviceArg::value(dimensions[2]),
        DeviceArg::value(orderValue),
        DeviceArg::value(degree),
        DeviceArg::value(components),
        DeviceArg::value(outputs)};
    ws.launch("mbxGather", arguments, outputs);
  }
  ws.readReals(ws.output, std::span<double>(fractionalPotential, outputCount));
  ++completedCalls;
}

/// What tells the electrostatics of water and of CO2 in a framework apart.
struct Model
{
  std::uint32_t sitesPerMolecule;
  double intraFirst;  ///< Thole width of an intramolecular pair with the first site of the molecule.
  double intraOther;
  const double* hostPhi;    ///< Potential of the framework at the sites, or null.
  const double* hostField;
  const char* name;
  const mbx_gpu_framework_field* framework{nullptr};  ///< The framework the device samples at the sites, or null.
};

/// The energies of the permanent charges and of the induced dipoles (mbx_full_water, mbx_full_co2).
void solve(const Model& model, int numberOfMolecules, const double* xyz, const double* charges,
           const double* polarizabilities, const double* polfac, const double* box, const int* mesh,
           const double* influence, int order, double cutoff, double alpha, double acc, double gamma34,
           double coulomb, double tolerance, int maxiter, bool exact, double* permanent, double* external,
           double* induced, int* iterations, double* residual)
{
  // This unit is built with the flags of RASPA, which let the compiler take every number for finite: what has to
  // hold for a value that is not a number is asked of its bits (isFiniteDouble), not of a comparison.
  if (!xyz || !charges || !polarizabilities || !polfac || !box || !mesh || !influence || !permanent || !induced ||
      !iterations || !residual)
    throw std::invalid_argument(std::format("missing {} electrostatic data", model.name));
  for (const double parameter : {cutoff, alpha, acc, gamma34, coulomb, tolerance})
  {
    if (!isFiniteDouble(parameter))
      throw std::invalid_argument(std::format("invalid {} electrostatic parameters", model.name));
  }
  // (the pairs of a molecule are taken from the cut-off sphere of the others: it has to hold a molecule)
  if (numberOfMolecules <= 0 || !(alpha > 0) || !(cutoff > 3.0) || !(acc > 0) || !(gamma34 > 0) || !(tolerance > 0) || maxiter <= 0 ||
      order != splineOrder)
    throw std::invalid_argument(std::format("invalid {} electrostatic parameters", model.name));
  const std::size_t n = static_cast<std::size_t>(numberOfMolecules) * model.sitesPerMolecule;
  const std::size_t dims = 3 * n;
  narrow(dims * splineOrder, "spline values");
  if (!std::ranges::all_of(std::span<const double>(box, 9), isFiniteDouble))
    throw std::invalid_argument(std::format("nonfinite {} cell", model.name));
  if (!std::ranges::all_of(std::span<const double>(xyz, dims), isFiniteDouble))
    throw std::invalid_argument(std::format("nonfinite {} site coordinate", model.name));
  for (std::size_t i = 0; i < n; ++i)
  {
    if (!isFiniteDouble(charges[i]) || !isFiniteDouble(polarizabilities[i]) || !isFiniteDouble(polfac[i]) ||
        polarizabilities[i] < 0.0 || polfac[i] < 0.0)
      throw std::invalid_argument(std::format("invalid {} site parameters", model.name));
  }
  if (model.hostPhi && (!std::ranges::all_of(std::span<const double>(model.hostPhi, n), isFiniteDouble) ||
                        !std::ranges::all_of(std::span<const double>(model.hostField, dims), isFiniteDouble)))
    throw std::invalid_argument(std::format("nonfinite framework field at the {} sites", model.name));
  const std::array<std::uint32_t, 3> dimensions = meshDimensions(mesh[0], mesh[1], mesh[2], order);
  const std::uint32_t total = dimensions[0] * dimensions[1] * dimensions[2];
  if (exact) narrow(5 * n * n, "dipole tensors");
  // The framework is that of this cell and Ewald sum. (Its mesh need not be the mesh of the molecules: the two
  // are made from the same density by different code, and a length next to a whole number of points can give
  // one more to one of them.)
  if (model.framework &&
      (!std::equal(box, box + 9, model.framework->lattice.begin()) || alpha != model.framework->alpha ||
       cutoff * cutoff != model.framework->cutoffSquared))
    throw std::invalid_argument("the framework on the device is not that of the cell and Ewald sum of the molecules");

  // The lattice vectors are the rows of `box`; fractional coordinates are r * inverse (co2_reciprocal.cuh).
  std::array<double, 18> cell{};
  std::copy_n(box, 9, cell.begin());
  const double determinant = box[0] * (box[4] * box[8] - box[5] * box[7]) -
                             box[1] * (box[3] * box[8] - box[5] * box[6]) +
                             box[2] * (box[3] * box[7] - box[4] * box[6]);
  if (!isFiniteDouble(determinant) || !(determinant > 0))
    throw std::invalid_argument("Invalid PME lattice determinant");
  double* inverse = cell.data() + 9;
  for (std::size_t i = 0; i < 3; ++i)
  {
    for (std::size_t j = 0; j < 3; ++j)
    {
      const std::size_t a = (j + 1) % 3, b = (j + 2) % 3, c = (i + 1) % 3, d = (i + 2) % 3;
      inverse[3 * i + j] = (box[3 * a + c] * box[3 * b + d] - box[3 * a + d] * box[3 * b + c]) / determinant;
    }
  }
  for (std::size_t k = 0; k < 3; ++k)
  {
    const double inverseHeight =
        std::sqrt(inverse[k] * inverse[k] + inverse[k + 3] * inverse[k + 3] + inverse[k + 6] * inverse[k + 6]);
    if (!isFiniteDouble(inverseHeight) || !(inverseHeight > 0 && 2 * cutoff * inverseHeight < 1))
      throw std::invalid_argument(
          std::format("{} real-space cutoff reaches half a cell face separation", model.name));
  }

  // The molecules, each as a whole, in the cell at the origin: a device in single precision gets the positions
  // with seven digits, which are lost on the distances within a molecule that has drifted cells away.
  std::vector<double> wrapped(xyz, xyz + dims);
  for (std::size_t molecule = 0; molecule < static_cast<std::size_t>(numberOfMolecules); ++molecule)
  {
    double* first = wrapped.data() + 3 * molecule * model.sitesPerMolecule;
    double shift[3];
    for (std::size_t d = 0; d < 3; ++d)
      shift[d] = std::floor(first[0] * inverse[d] + first[1] * inverse[3 + d] + first[2] * inverse[6 + d]);
    for (std::size_t site = 0; site < model.sitesPerMolecule; ++site)
    {
      for (std::size_t c = 0; c < 3; ++c)
        first[3 * site + c] -= shift[0] * box[c] + shift[1] * box[3 + c] + shift[2] * box[6 + c];
    }
  }
  xyz = wrapped.data();

  // The B-splines of the sites: the recurrence and the fractional origin of helPME (BSpline, makeBSplines).
  Workspace& ws = workspace();
  const bool reuseCO2Splines = model.sitesPerMolecule == 3 && mbx_gpu::co2SplineReuseEnabled();
  Workspace::SplineTable localTable;
  auto& table = reuseCO2Splines ? ws.guestSplines : localTable;
  table.resize(dims * splineOrder);
  auto& indices = table.indices;
  auto& value = table.values;
  auto& gradient = table.gradients;
  const auto splines = [&](const std::array<std::uint32_t, 3>& points, std::vector<int>& indices,
                           std::vector<double>& value, std::vector<double>& gradient)
  {
  for (std::size_t k = 0; k < dims; ++k)
  {
    const std::size_t d = k % 3;
    const int dimension = static_cast<int>(points[d]);
    const double* r = xyz + (k / 3) * 3;
    double s = r[0] * inverse[d] + r[1] * inverse[3 + d] + r[2] * inverse[6 + d] - static_cast<double>(1.e-6f);
    s = (s - std::floor(s)) * dimension;
    if (!isFiniteDouble(s)) throw std::runtime_error(std::format("nonfinite {} site coordinate", model.name));
    // (s can round up to the dimension itself)
    const int start = std::clamp(static_cast<int>(s), 0, dimension - 1);
    const double f = s - start;
    double b[splineOrder] = {1 - f, f, 0.0, 0.0, 0.0, 0.0};
    double g[splineOrder] = {};
    for (int m = 3; m <= splineOrder; ++m)
    {
      if (m == splineOrder)
      {
        g[0] = -b[0];
        for (int j = 1; j < splineOrder - 1; ++j) g[j] = b[j - 1] - b[j];
        g[splineOrder - 1] = b[splineOrder - 2];
      }
      const double denominator = 1.0 / (m - 1);
      b[m - 1] = denominator * f * b[m - 2];
      for (int j = 1; j < m - 1; ++j) b[m - j - 1] = denominator * ((f + j) * b[m - j - 2] + (m - j - f) * b[m - j - 1]);
      b[0] *= denominator * (1 - f);
    }
    for (int t = 0; t < splineOrder; ++t)
    {
      indices[k * splineOrder + static_cast<std::size_t>(t)] = (start + t) % dimension;
      value[k * splineOrder + static_cast<std::size_t>(t)] = b[t];
      gradient[k * splineOrder + static_cast<std::size_t>(t)] = g[t] * dimension;
    }
  }
  };
  splines(dimensions, indices, value, gradient);

  ws.reserveReals(ws.meshA, 2 * static_cast<std::size_t>(total));
  ws.reserveReals(ws.meshB, 2 * static_cast<std::size_t>(total));
  const std::size_t halfCount = (static_cast<std::size_t>(dimensions[0]) / 2 + 1) * dimensions[1] * dimensions[2];
  const DeviceBuffer influenceBuffer = ws.influence(influence, halfCount);
  ws.upload<int>(ws.axisIndices, indices);
  ws.uploadReals(ws.axisValue, value);
  ws.uploadReals(ws.axisGradient, gradient);
  uploadRows(ws, dimensions, n, static_cast<std::size_t>(splineOrder) * splineOrder,
             [&](std::size_t site, auto&& append)
             {
               const int* axis = indices.data() + 3 * site * splineOrder;
               for (std::size_t dz = 0; dz < splineOrder; ++dz)
               {
                 for (std::size_t dy = 0; dy < splineOrder; ++dy)
                 {
                   append(static_cast<std::size_t>(axis[2 * splineOrder + dz]) * dimensions[1] +
                          static_cast<std::size_t>(axis[splineOrder + dy]));
                 }
               }
             });
  ws.uploadReals(ws.position, std::span<const double>(xyz, dims));
  const bool reuse = mbx_gpu::fullSetupReuse();
  ws.uploadSiteParameter(ws.charge, ws.savedCharges, std::span<const double>(charges, n), reuse);
  ws.uploadSiteParameter(ws.factor, ws.savedFactors, std::span<const double>(polfac, n), reuse);
  ws.uploadReals(ws.cell, cell);
  const bool useHost = model.hostPhi != nullptr || model.framework != nullptr;
  const std::uint32_t sites = static_cast<std::uint32_t>(n);
  // the potential of the framework at the sites, for the energy of the charges in it
  std::vector<double> sampledPhi;
  if (model.framework)
  {
    const mbx_gpu_framework_field& framework = *model.framework;
    uploadFramework(ws, framework);
    ws.reserveReals(ws.hostPhi, n);
    ws.reserveReals(ws.hostField, dims);
    // the splines of the sites on the mesh of the framework: those of the molecules, where the two meshes agree
    const std::array<std::uint32_t, 3> points = meshDimensions(framework.dimensions[0], framework.dimensions[1],
                                                               framework.dimensions[2], splineOrder);
    const bool ownSplines = points != dimensions;
    if (ownSplines)
    {
      Workspace::SplineTable localFramework;
      auto& host = reuseCO2Splines ? ws.frameworkSplines : localFramework;
      host.resize(dims * splineOrder);
      splines(points, host.indices, host.values, host.gradients);
      ws.upload<int>(ws.frameworkAxisIndices, host.indices);
      ws.uploadReals(ws.frameworkAxisValue, host.values);
      ws.uploadReals(ws.frameworkAxisGradient, host.gradients);
    }
    const Workspace::Real cutoffSquared(cutoff * cutoff), alphaValue(alpha);
    const std::uint32_t hosts = static_cast<std::uint32_t>(framework.charges.size());
    const DeviceArg arguments[] = {
        DeviceArg::of((ownSplines ? ws.frameworkAxisIndices : ws.axisIndices).owner.get()),
        DeviceArg::of((ownSplines ? ws.frameworkAxisValue : ws.axisValue).owner.get()),
        DeviceArg::of((ownSplines ? ws.frameworkAxisGradient : ws.axisGradient).owner.get()),
        DeviceArg::of(ws.cell.owner.get()),
        DeviceArg::of(ws.frameworkMesh.owner.get()),     DeviceArg::of(ws.position.owner.get()),
        DeviceArg::of(ws.frameworkPosition.owner.get()), DeviceArg::of(ws.frameworkCharge.owner.get()),
        DeviceArg::of(ws.hostPhi.owner.get()),           DeviceArg::of(ws.hostField.owner.get()),
        DeviceArg::value(points[0]),                     DeviceArg::value(points[1]),
        DeviceArg::value(hosts),                         ws.real(cutoffSquared),
        ws.real(alphaValue),                             DeviceArg::value(sites)};
    ws.launch("mbxFrameworkField", arguments, n);
  }
  else if (useHost)
  {
    ws.uploadReals(ws.hostPhi, std::span<const double>(model.hostPhi, n));
    ws.uploadReals(ws.hostField, std::span<const double>(model.hostField, dims));
  }
  else
  {
    ws.reserveReals(ws.hostPhi, 1);
    ws.reserveReals(ws.hostField, 1);
  }
  ws.reserveReals(ws.phi, n);
  ws.reserveReals(ws.field, dims);
  ws.reserveReals(ws.dipoles, dims);
  ws.reserveReals(ws.reciprocalField, dims);
  ws.reserveReals(ws.applied, dims);
  ws.reserveReals(ws.tensors, exact ? 5 * n * n : 1);

  const std::uint32_t one = 1, zero = 0;
  // The mesh part of the potential and field of the charges (with `withDipoles`: of the field of the dipoles).
  const auto reciprocal = [&](bool withDipoles)
  {
    {
      const DeviceArg arguments[] = {
          DeviceArg::of(ws.axisIndices.owner.get()),  DeviceArg::of(ws.axisValue.owner.get()),
          DeviceArg::of(ws.axisGradient.owner.get()), DeviceArg::of(ws.charge.owner.get()),
          DeviceArg::of(ws.dipoles.owner.get()),      DeviceArg::of(ws.cell.owner.get()),
          DeviceArg::of(ws.rowOffset.owner.get()),    DeviceArg::of(ws.members.owner.get()),
          DeviceArg::of(ws.meshA.owner.get()),        DeviceArg::value(dimensions[0]),
          DeviceArg::value(dimensions[1]),            DeviceArg::value(dimensions[2]),
          DeviceArg::value(withDipoles ? zero : one), DeviceArg::value(withDipoles ? one : zero),
          DeviceArg::value(total)};
      ws.launch("mbxAssign", arguments, total);
    }
    ws.convolveReal(influenceBuffer, dimensions);
    {
      const DeviceArg arguments[] = {
          DeviceArg::of(ws.axisIndices.owner.get()),
          DeviceArg::of(ws.axisValue.owner.get()),
          DeviceArg::of(ws.axisGradient.owner.get()),
          DeviceArg::of(ws.cell.owner.get()),
          DeviceArg::of(ws.meshA.owner.get()),
          DeviceArg::of(ws.phi.owner.get()),
          DeviceArg::of((withDipoles ? ws.reciprocalField : ws.field).owner.get()),
          DeviceArg::value(dimensions[0]),
          DeviceArg::value(dimensions[1]),
          DeviceArg::value(withDipoles ? zero : one),
          DeviceArg::value(one),
          DeviceArg::value(sites)};
      ws.launch("mbxInterpolate", arguments, n);
    }
  };

  reciprocal(false);
  {
    const Workspace::Real cutoffSquared(cutoff * cutoff), alphaValue(alpha), accValue(acc), gammaValue(gamma34),
        first(model.intraFirst), other(model.intraOther);
    const std::uint32_t exactFlag = exact ? 1 : 0, hostFlag = useHost ? 1 : 0;
    const DeviceArg arguments[] = {
        DeviceArg::of(ws.position.owner.get()),  DeviceArg::of(ws.charge.owner.get()),
        DeviceArg::of(ws.factor.owner.get()),    DeviceArg::of(ws.cell.owner.get()),
        DeviceArg::of(ws.hostPhi.owner.get()),   DeviceArg::of(ws.hostField.owner.get()),
        DeviceArg::of(ws.phi.owner.get()),       DeviceArg::of(ws.field.owner.get()),
        DeviceArg::of(ws.tensors.owner.get()),   DeviceArg::value(sites),
        DeviceArg::value(model.sitesPerMolecule), ws.real(cutoffSquared),
        ws.real(alphaValue),                     ws.real(accValue),
        ws.real(gammaValue),                     ws.real(first),
        ws.real(other),                          DeviceArg::value(exactFlag),
        DeviceArg::value(hostFlag)};
    ws.launch("mbxRealPermanent", arguments, n);
  }
  std::vector<double> phi(n), field(dims);
  ws.readReals(ws.phi, phi);
  ws.readReals(ws.field, field);
  if (model.framework)
  {
    // (read with the others: the device is waited for once)
    sampledPhi.resize(n);
    ws.readReals(ws.hostPhi, sampledPhi);
    if (!std::ranges::all_of(sampledPhi, isFiniteDouble))
      throw std::domain_error("MBX host-field probe coincides with a framework charge");
  }
  // (two sites of different molecules at one point have no energy: the kernel answers with no number for them,
  // and there is nothing to solve the dipoles for)
  if (!std::ranges::all_of(phi, isFiniteDouble) || !std::ranges::all_of(field, isFiniteDouble))
    throw std::runtime_error(std::format("nonfinite MBX device {} field (coincident sites?)", model.name));

  // The induced dipoles. With `exact` the symmetrized system (1 - a^1/2 T a^1/2) x = a^1/2 E for x = mu / a^1/2
  // (a: the polarizabilities) is solved by conjugate gradients, in double precision on the host: the device
  // supplies T. Without it MBX asks for the reference dipoles 0.8 a E.
  std::vector<double> root(dims), dipoles(dims);
  for (std::size_t i = 0; i < dims; ++i) root[i] = std::sqrt(polarizabilities[i / 3]);
  *iterations = 0;
  *residual = 0;
  if (exact)
  {
    constexpr double invsqrtpi = 0.56418958354775628695;
    const Workspace::Real self((4.0 / 3.0) * alpha * alpha * alpha * invsqrtpi);
    std::vector<double> physical(dims), applied(dims), ap(dims), r(dims), p(dims);
    // ap = A v = v - a^1/2 T a^1/2 v
    const auto multiply = [&](const std::vector<double>& v)
    {
      for (std::size_t i = 0; i < dims; ++i) physical[i] = root[i] * v[i];
      ws.uploadReals(ws.dipoles, physical);
      reciprocal(true);
      const DeviceArg arguments[] = {DeviceArg::of(ws.tensors.owner.get()),
                                     DeviceArg::of(ws.dipoles.owner.get()),
                                     DeviceArg::of(ws.reciprocalField.owner.get()),
                                     DeviceArg::of(ws.applied.owner.get()),
                                     DeviceArg::value(sites),
                                     ws.real(self)};
      ws.launch("mbxApplyField", arguments, n);
      ws.readReals(ws.applied, applied);
      for (std::size_t i = 0; i < dims; ++i) ap[i] = root[i] == 0.0 ? v[i] : v[i] - root[i] * applied[i];
    };
    const auto dot = [&](const std::vector<double>& a, const std::vector<double>& b)
    { return std::inner_product(a.begin(), a.end(), b.begin(), 0.0); };

    // (the guess without interactions, in the basis of x)
    for (std::size_t i = 0; i < dims; ++i) dipoles[i] = root[i] * field[i];
    multiply(dipoles);
    for (std::size_t i = 0; i < dims; ++i) r[i] = p[i] = root[i] * field[i] - ap[i];
    double r2 = dot(r, r);
    *residual = r2;
    while (*residual >= tolerance && *iterations <= maxiter)
    {
      multiply(p);
      const double curvature = dot(p, ap);
      // The matrix is positive definite as long as the dipoles are bounded. A direction without positive
      // curvature is the polarization catastrophe of sites that are too close (or a field that is not a number).
      if (!isFiniteDouble(curvature) || !(curvature > 0.0))
        throw std::runtime_error(std::format("full-{} device SCF broke down: the dipole matrix is not positive "
                                             "definite", model.name));
      const double step = r2 / curvature;
      for (std::size_t i = 0; i < dims; ++i)
      {
        dipoles[i] += step * p[i];
        r[i] -= step * ap[i];
      }
      const double next = dot(r, r);
      *residual = next;
      ++*iterations;
      if (*residual < tolerance) break;
      for (std::size_t i = 0; i < dims; ++i) p[i] = r[i] + (next / r2) * p[i];
      r2 = next;
    }
    if (!isFiniteDouble(*residual) || !(*residual < tolerance))
      throw std::runtime_error(std::format("full-{} device SCF failed to converge", model.name));
    for (std::size_t i = 0; i < dims; ++i) dipoles[i] *= root[i];
  }
  else
  {
    for (std::size_t i = 0; i < dims; ++i) dipoles[i] = 0.8 * polarizabilities[i / 3] * field[i];
  }

  double sumPermanent = 0.0, sumExternal = 0.0, sumInduced = 0.0;
  for (std::size_t i = 0; i < n; ++i) sumPermanent += charges[i] * phi[i];
  if (useHost)
  {
    const double* hostPhi = model.framework ? sampledPhi.data() : model.hostPhi;
    for (std::size_t i = 0; i < n; ++i) sumExternal += charges[i] * hostPhi[i];
  }
  for (std::size_t i = 0; i < dims; ++i) sumInduced += dipoles[i] * field[i];
  *permanent = 0.5 * coulomb * sumPermanent;
  if (external) *external = 0.5 * coulomb * sumExternal;
  *induced = -0.5 * coulomb * sumInduced;
  if (!isFiniteDouble(*permanent) || (external && !isFiniteDouble(*external)) || !isFiniteDouble(*induced))
    throw std::runtime_error(std::format("nonfinite MBX device {} energy", model.name));
  // (as the full electrostatics of mbx/gpu-pme: an evaluation on the device, mbx_gpu_pme_call_count)
  ++completedCalls;
}

bool reservePairs(int sites)
{
  if (sites <= 0) return false;
  Workspace& ws = workspace();
  const std::size_t n = static_cast<std::size_t>(sites);
  if (n > maximumTensorBytes / ws.realBytes / 5 / n) return false;
  if (5 * n * n > std::numeric_limits<std::uint32_t>::max() / 4u) return false;
  try
  {
    ws.reserveReals(ws.tensors, 5 * n * n);
  }
  catch (const std::exception&)
  {
    return false;
  }
  return true;
}
}  // namespace

bool MBXDevice::available(Backend backend) { return backendAvailable(backend); }

void MBXDevice::select(Backend backend)
{
  workspaceOfThread.reset();
  requestedBackend = backend;
}

std::string MBXDevice::deviceName() { return workspace().context->deviceName(); }

bool MBXDevice::doublePrecision() { return workspace().useDouble; }

void MBXDevice::transform(std::array<int, 3> dimensions, std::span<std::complex<double>> mesh, bool inverse)
{
  const std::array<std::uint32_t, 3> n = meshDimensions(dimensions[0], dimensions[1], dimensions[2], 1);
  const std::size_t total = static_cast<std::size_t>(n[0]) * n[1] * n[2];
  if (mesh.size() != total) throw std::invalid_argument("MBX device transform: mesh size does not match");
  Workspace& ws = workspace();
  ws.reserveReals(ws.meshA, 2 * total);
  ws.reserveReals(ws.meshB, 2 * total);
  std::vector<double> values(2 * total);
  for (std::size_t i = 0; i < total; ++i)
  {
    values[2 * i] = mesh[i].real();
    values[2 * i + 1] = mesh[i].imag();
  }
  ws.uploadReals(ws.meshA, values);
  ws.transform(n, inverse);
  ws.readReals(ws.meshA, values);
  for (std::size_t i = 0; i < total; ++i) mesh[i] = {values[2 * i], values[2 * i + 1]};
}

void MBXDevice::convolve(std::array<int, 3> dimensions, std::span<double> mesh, std::span<const double> influence)
{
  const std::array<std::uint32_t, 3> n = meshDimensions(dimensions[0], dimensions[1], dimensions[2], 1);
  const std::size_t total = static_cast<std::size_t>(n[0]) * n[1] * n[2];
  if (mesh.size() != total || influence.size() != (static_cast<std::size_t>(n[0]) / 2 + 1) * n[1] * n[2])
    throw std::invalid_argument("MBX device convolution: sizes do not match the mesh");
  Workspace& ws = workspace();
  ws.reserveReals(ws.meshA, 2 * total);
  ws.reserveReals(ws.meshB, 2 * total);
  std::vector<double> values(2 * total, 0.0);
  for (std::size_t i = 0; i < total; ++i) values[2 * i] = mesh[i];
  ws.uploadReals(ws.meshA, values);
  ws.convolveReal(ws.influence(influence.data(), influence.size()), n);
  ws.readReals(ws.meshA, values);
  for (std::size_t i = 0; i < total; ++i) mesh[i] = values[2 * i];
}

// The entry points MBX calls (declared by guest_pme_cuda.h and mbx_full_solver.hpp of the prepared MBX sources).
// They belong to the global module: MBX is no part of a module.
extern "C++"
{
  namespace mbx_gpu::inline v2
  {
  unsigned long long new_table_id() noexcept
  {
    static std::atomic<unsigned long long> last{0};
    return last.fetch_add(1, std::memory_order_relaxed) + 1;
  }

  void potential(const Mesh& mesh, const Influence& influence, const Sites& sources,
                 const double* fractional_parameters, const Sites& probes, double* fractional_potential)
  {
    ::potential(mesh, influence, sources, fractional_parameters, probes, fractional_potential);
  }
  }  // namespace mbx_gpu::inline v2
}

extern "C"
{
  int mbx_gpu_pme_library_version() noexcept { return MBX_GPU_PME_ABI_VERSION; }

  void mbx_gpu_pme_require_device() { (void)workspace(); }

  // MBXDevice CUDA in simulation.json: this build otherwise takes the first of Metal, CUDA and OpenCL.
  void raspa_mbx_device_request_cuda() noexcept
  {
    inputBackend.store(MBXDevice::Backend::CUDA, std::memory_order_relaxed);
    if (workspaceOfThread && workspaceOfThread->backend != MBXDevice::Backend::CUDA) workspaceOfThread.reset();
  }

  int mbx_gpu_pme_set_enabled(int value) noexcept
  {
    const bool previous = enabled;
    enabled = value != 0;
    return previous;
  }

  int mbx_gpu_pme_set_co2_spline_reuse(int requested) noexcept { return mbx_gpu::setCO2SplineReuse(requested); }

  int mbx_gpu_pme_is_enabled() noexcept { return enabled; }

  unsigned long long mbx_gpu_pme_call_count() noexcept { return completedCalls; }

  bool mbx_full_water_reserve_pairs(int sites) { return reservePairs(sites); }

  bool mbx_full_co2_reserve_pairs(int sites) { return reservePairs(sites); }

  void mbx_full_water(int nmol, const double* xyz, const double* charge, const double* pol, const double* polfac,
                      const double* box, const int* grid, const double* influence, int order, double cutoff,
                      double alpha, double damping, double gamma34, double coulomb, double tolerance, int maxiter,
                      int exact, double* permanent, double* induced, int* iterations, double* residual)
  {
    // reservePairs checks the dense tensor budget. solve validates the active
    // site count and indexes both the splines and tensors with checked sizes.
    if (!box) throw std::invalid_argument("missing bulk-water device cell");
    for (const int k : {1, 2, 3, 5, 6, 7})
    {
      if (!isFiniteDouble(box[k]) || std::abs(box[k]) > 1.e-10)
        throw std::invalid_argument("water device solver requires an orthorhombic cell");
    }
    const Model model{4, 0.626, 0.055, nullptr, nullptr, "water"};
    solve(model, nmol, xyz, charge, pol, polfac, box, grid, influence, order, cutoff, alpha, damping, gamma34,
          coulomb, tolerance, maxiter, exact != 0, permanent, nullptr, induced, iterations, residual);
  }

  void mbx_full_co2(int nmol, const double* xyz, const double* charge, const double* pol, const double* polfac,
                    const double* box, const double* /*inverse*/, const double* hostPhi, const double* hostField,
                    const int* grid, const double* influence, int order, double cutoff, double alpha,
                    double damping, double gamma34, double coulomb, double tolerance, int maxiter, int exact,
                    double* permanent, double* external, double* induced, int* iterations, double* residual)
  {
    // (without the potential and field of the framework at the sites: the framework of this thread, on the device)
    const mbx_gpu_framework_field* framework = (!hostPhi && !hostField) ? activeFramework : nullptr;
    if (!framework && (!hostPhi || !hostField))
      throw std::invalid_argument("invalid CO2 electrostatic parameters or missing framework fields");
    const Model model{3, 0.3, 0.3, hostPhi, hostField, "CO2", framework};
    solve(model, nmol, xyz, charge, pol, polfac, box, grid, influence, order, cutoff, alpha, damping, gamma34,
          coulomb, tolerance, maxiter, exact != 0, permanent, external, induced, iterations, residual);
  }

  // The rigid framework on the device (framework_field_cuda.h). `grid` is the reciprocal potential of helPME on the
  // mesh, [c][b][a]; the rows of `lattice` are the cell vectors. The inverse of the cell is that of the molecules.
  mbx_gpu_framework_field* mbx_gpu_framework_field_create(const int* dims, const double* lattice,
                                                          const double* /*dual*/, const double* grid,
                                                          std::size_t nhost, const double* hostXyz,
                                                          const double* hostCharge, double alpha, int order,
                                                          double cutoffSquared)
  {
    if (!dims || !lattice || !grid || !hostXyz || !hostCharge || !nhost || order != splineOrder ||
        !isFiniteDouble(alpha) || !isFiniteDouble(cutoffSquared) || !(alpha > 0.0) || !(cutoffSquared > 0.0))
      throw std::invalid_argument("invalid rigid-framework device field");
    const std::array<std::uint32_t, 3> n = meshDimensions(dims[0], dims[1], dims[2], order);
    const std::size_t points = static_cast<std::size_t>(n[0]) * n[1] * n[2];
    narrow(3 * nhost, "framework charges");
    if (!std::ranges::all_of(std::span<const double>(grid, points), isFiniteDouble) ||
        !std::ranges::all_of(std::span<const double>(hostXyz, 3 * nhost), isFiniteDouble) ||
        !std::ranges::all_of(std::span<const double>(hostCharge, nhost), isFiniteDouble) ||
        !std::ranges::all_of(std::span<const double>(lattice, 9), isFiniteDouble))
      throw std::invalid_argument("nonfinite rigid-framework device field");
    static std::atomic<unsigned long long> last{0};
    auto framework = std::make_unique<mbx_gpu_framework_field>();
    framework->id = last.fetch_add(1, std::memory_order_relaxed) + 1;
    std::copy_n(dims, 3, framework->dimensions.begin());
    std::copy_n(lattice, 9, framework->lattice.begin());
    framework->alpha = alpha;
    framework->cutoffSquared = cutoffSquared;
    framework->mesh.assign(grid, grid + points);
    framework->positions.assign(hostXyz, hostXyz + 3 * nhost);
    // The charges in the cell at the origin, as the molecules are: a device in single precision has seven digits
    // for a position, and loses those of the cells that a charge lies away on its distance to a site.
    {
      const double* a = lattice;
      const double determinant = a[0] * (a[4] * a[8] - a[5] * a[7]) - a[1] * (a[3] * a[8] - a[5] * a[6]) +
                                 a[2] * (a[3] * a[7] - a[4] * a[6]);
      if (!isFiniteDouble(determinant) || determinant == 0.0)
        throw std::invalid_argument("invalid rigid-framework device field");
      // (the lattice vectors are the rows: the fractional coordinate d of r is sum_c r_c inverse[3 c + d])
      const std::array<double, 9> inverse{
          (a[4] * a[8] - a[5] * a[7]) / determinant, (a[2] * a[7] - a[1] * a[8]) / determinant,
          (a[1] * a[5] - a[2] * a[4]) / determinant, (a[5] * a[6] - a[3] * a[8]) / determinant,
          (a[0] * a[8] - a[2] * a[6]) / determinant, (a[2] * a[3] - a[0] * a[5]) / determinant,
          (a[3] * a[7] - a[4] * a[6]) / determinant, (a[1] * a[6] - a[0] * a[7]) / determinant,
          (a[0] * a[4] - a[1] * a[3]) / determinant};
      for (std::size_t host = 0; host < nhost; ++host)
      {
        double* r = framework->positions.data() + 3 * host;
        double shift[3];
        for (std::size_t d = 0; d < 3; ++d)
          shift[d] = std::floor(r[0] * inverse[d] + r[1] * inverse[3 + d] + r[2] * inverse[6 + d]);
        for (std::size_t c = 0; c < 3; ++c) r[c] -= shift[0] * a[c] + shift[1] * a[3 + c] + shift[2] * a[6 + c];
      }
    }
    framework->charges.assign(hostCharge, hostCharge + nhost);
    // A framework that the device of this thread can not hold is not made (framework_field_cuda.h): the caller
    // then samples it on the CPU. Found at the first evaluation, it would end the run.
    try
    {
      uploadFramework(workspace(), *framework);
    }
    catch (const std::exception&)
    {
      if (workspaceOfThread) releaseFramework(*workspaceOfThread);
      return nullptr;
    }
    return framework.release();
  }

  void mbx_gpu_framework_field_destroy(mbx_gpu_framework_field* framework) noexcept
  {
    if (!framework) return;
    if (activeFramework == framework) activeFramework = nullptr;
    // (an identifier is not given twice: what another thread still has of this framework on its device is not used
    // again, and goes with its workspace)
    if (workspaceOfThread && workspaceOfThread->framework == framework->id) releaseFramework(*workspaceOfThread);
    delete framework;
  }

  // Every site is sampled on the device at every evaluation: there is nothing to keep of the last one.
  void mbx_gpu_framework_field_set_site_reuse(mbx_gpu_framework_field*, bool) noexcept {}

  mbx_gpu_framework_field* mbx_gpu_framework_field_set_active(mbx_gpu_framework_field* framework) noexcept
  {
    return std::exchange(activeFramework, framework);
  }

  mbx_gpu_framework_field* mbx_gpu_framework_field_active() noexcept { return activeFramework; }
}
