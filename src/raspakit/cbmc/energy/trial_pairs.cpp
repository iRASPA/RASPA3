module;
#include "trial_pairs.h"

module cbmc_external_energy;

#ifdef RASPA_MBX_GPU_CBMC
import std;
import spatial_decomposition_device_context;
import spatial_decomposition_device_step;
import spatial_decomposition_settings;

namespace
{
using namespace raspa_cbmc_device;
static_assert(sizeof(Site) == 40 && sizeof(Potential) == 40 && sizeof(Result) == 40 && sizeof(Settings) == 232);
constexpr const char* source =
#include "trial_pair_kernel.inc"
    ;

struct Buffer
{
  DeviceBufferOwner owner;
  std::size_t capacity{};
  DeviceBuffer ensure(DeviceContext& ctx, std::size_t size)
  {
    size = std::max<std::size_t>(size, 1);
    if (!owner || size > capacity)
    {
      owner.allocate(ctx, size, DeviceMemory::Device);
      capacity = size;
    }
    return owner.get();
  }
  template <typename T>
  DeviceBuffer upload(DeviceContext& ctx, const T* data, std::size_t n)
  {
    DeviceBuffer b = ensure(ctx, n * sizeof(T));
    if (n) ctx.write(b, 0, n * sizeof(T), data, true);
    return b;
  }
};

template <typename T>
struct Retained
{
  Buffer buffer;
  std::vector<T> saved;
  DeviceBuffer upload(DeviceContext& ctx, const T* data, std::size_t n)
  {
    if (buffer.owner && saved.size() == n && (!n || !std::memcmp(saved.data(), data, n * sizeof(T))))
      return buffer.owner.get();
    saved.clear();
    DeviceBuffer b = buffer.upload(ctx, data, n);
    if (n) saved.assign(data, data + n);
    return b;
  }
};

struct Workspace
{
  std::unique_ptr<DeviceContext> context;
  DeviceKernel kernel;
  Buffer settings, guests, trials, partial;
  Retained<Site> framework;
  Retained<Potential> potentials;
  Retained<double> table;
  std::vector<Result> host;
  explicit Workspace(PairDevice device) : context(createDeviceContext(device))
  {
    if (!context->supportsDouble()) return;
    std::string program;
    if (device == PairDevice::OpenCL) program = "#pragma OPENCL EXTENSION cl_khr_fp64 : enable\n";
    program += source;
    kernel = context->compileKernel("mbx_cbmc_trial_pairs_fp64", program.c_str(), DeviceMath::Strict, "trialPairs");
    if (context->maxGroupSize(kernel) < 128 || context->localMemorySize() < 128 * sizeof(Result)) kernel = {};
  }
};

std::unique_ptr<Workspace> makeWorkspace()
{
  const char* env = std::getenv("RASPA_MBX_GPU_DEVICE");
  for (PairDevice device : {PairDevice::CUDA, PairDevice::OpenCL})
  {
    const auto name = device == PairDevice::CUDA ? "cuda" : "opencl";
    if ((env && std::string_view(env) != name) || !deviceAvailable(device)) continue;
    auto workspace = std::make_unique<Workspace>(device);
    if (workspace->kernel) return workspace;
  }
  return {};
}
}  // namespace

extern "C" int raspa_device_cbmc_pairs(const Settings* s, const Site* framework, int nFramework, const Site* guests,
                                       int nGuests, const Site* trials, int candidates, int perTrial,
                                       const Potential* pot, const double* coeff, int nCoeff, Result* result) noexcept
{
  if (!s || !result || candidates < 1 || candidates > 65535 || perTrial < 1 || perTrial > 3 || nFramework < 0 ||
      nGuests < 0 || nCoeff < 0 || s->types < 1 || s->types > 256 ||
      static_cast<long long>(nFramework) + nGuests > std::numeric_limits<int>::max() - 128)
    return 0;
  try
  {
    thread_local auto workspace = makeWorkspace();
    if (!workspace) return 0;
    auto& w = *workspace;
    auto& ctx = *w.context;
    const int tiles = (nFramework + nGuests + 127) / 128;
    std::fill_n(result, candidates, Result{});
    if (!tiles) return 1;
    // The native device APIs use 32-bit launch indices.
    const std::size_t pieces = std::size_t(tiles) * candidates;
    if (pieces > std::numeric_limits<int>::max() / 128u) return 0;
    w.host.resize(pieces);
    const int useTable = nCoeff > 0;
    const DeviceArg args[] = {DeviceArg::of(w.settings.upload(ctx, s, 1)),
                              DeviceArg::of(w.framework.upload(ctx, framework, nFramework)),
                              DeviceArg::of(w.guests.upload(ctx, guests, nGuests)),
                              DeviceArg::of(w.trials.upload(ctx, trials, candidates * perTrial)),
                              DeviceArg::of(w.potentials.upload(ctx, pot, s->types * s->types)),
                              DeviceArg::of(w.table.upload(ctx, coeff, nCoeff)),
                              DeviceArg::of(w.partial.ensure(ctx, pieces * sizeof(Result))),
                              DeviceArg::value(nFramework),
                              DeviceArg::value(nGuests),
                              DeviceArg::value(perTrial),
                              DeviceArg::value(tiles),
                              DeviceArg::value(useTable)};
    ctx.launch(w.kernel, args, pieces, 128);
    ctx.read(w.partial.owner.get(), 0, pieces * sizeof(Result), w.host.data());
    ctx.finish();
    for (int i = 0; i < candidates; ++i)
      for (int j = 0; j < tiles; ++j)
      {
        const Result& b = w.host[std::size_t(i) * tiles + j];
        auto& a = result[i];
        a.frameworkVdw += b.frameworkVdw;
        a.frameworkCharge += b.frameworkCharge;
        a.guestVdw += b.guestVdw;
        a.guestCharge += b.guestCharge;
        a.hostClash |= b.hostClash;
        a.guestClash |= b.guestClash;
      }
    return 1;
  }
  catch (const std::exception&)
  {
    // An unavailable backend or unsupported launch uses the ordinary evaluator.
    return 0;
  }
}
#endif
