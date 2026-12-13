module;
#include "trial_pairs.h"

#include <cstdio>

#include "../../raspa27_profile.hpp"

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
  DeviceBuffer upload(DeviceContext& ctx, const T* data, std::size_t n, bool blocking = true)
  {
    DeviceBuffer b = ensure(ctx, n * sizeof(T));
    if (n) ctx.write(b, 0, n * sizeof(T), data, blocking);
    return b;
  }
};

template <typename T>
struct Retained
{
  Buffer buffer;
  std::vector<T> saved;
  std::size_t savedCount{};
  unsigned long long savedVersion{};
  DeviceBuffer upload(DeviceContext& ctx, const T* data, std::size_t n, bool blocking = true,
                      unsigned long long version = 0)
  {
    if (buffer.owner && savedCount == n)
    {
      if (version != 0 && savedVersion == version) return buffer.owner.get();
      if (version == 0 && savedVersion == 0 && saved.size() == n &&
          (!n || !std::memcmp(saved.data(), data, n * sizeof(T))))
        return buffer.owner.get();
    }
    saved.clear();
    savedCount = 0;
    savedVersion = 0;
    DeviceBuffer b = buffer.upload(ctx, data, n, blocking);
    savedCount = n;
    if (version != 0)
    {
      savedVersion = version;
    }
    else if (n)
    {
      saved.assign(data, data + n);
    }
    return b;
  }
};

// A system's last observable guest state is synchronized lazily at the next ordinary
// CBMC move. Never write a tentative trial or an edited grow/retrace background here.
struct AcceptedGuestBuffer
{
  Buffer storage;
  std::vector<Site> saved;
  const void* owner{};
  std::size_t rebuilds{}, updates{}, unchanged{}, sitesSent{};

  DeviceBuffer sync(DeviceContext& ctx, const Site* sites, std::size_t n, const void* system, bool blocking = true)
  {
    const bool rebuild = !storage.owner || n * sizeof(Site) > storage.capacity || system != owner;
    if (rebuild)
    {
      // Spare capacity allows insertion of a few molecules without a full device reallocation.
      owner = nullptr;
      if (!storage.owner || n * sizeof(Site) > storage.capacity) storage.ensure(ctx, (n + n / 4 + 8) * sizeof(Site));
      if (n) ctx.write(storage.owner.get(), 0, n * sizeof(Site), sites, blocking);
      saved.resize(n);
      if (n) std::copy_n(sites, n, saved.begin());
      owner = system;
      ++rebuilds;
      sitesSent += n;
      return storage.owner.get();
    }

    const std::size_t common = std::min(n, saved.size());
    std::size_t first = 0;
    while (first < common && std::memcmp(&sites[first], &saved[first], sizeof(Site)) == 0) ++first;
    std::size_t end = n;
    while (end > first && end <= common && std::memcmp(&sites[end - 1], &saved[end - 1], sizeof(Site)) == 0) --end;
    // A deletion can shorten the unchanged prefix with no GPU write: n is supplied to every kernel.
    // If slots were renumbered or swapped, the comparison includes atom type, charge and molecule id.
    owner = nullptr;
    saved.resize(n);
    if (end > first)
    {
      const std::size_t count = end - first;
      ctx.write(storage.owner.get(), first * sizeof(Site), count * sizeof(Site), sites + first, blocking);
      std::copy_n(sites + first, count, saved.begin() + static_cast<std::ptrdiff_t>(first));
      ++updates;
      sitesSent += count;
    }
    else
    {
      ++unchanged;
    }
    owner = system;
    return storage.owner.get();
  }
};

struct Workspace
{
  std::unique_ptr<DeviceContext> context;
  DeviceKernel kernel, reduceTiles;
  std::string program;
  AcceptedGuestBuffer accepted;
  // An exact device mirror of the last trial background. May also hold an unaccepted
  // grow/retrace background. Always revalidate every Site before reading it again.
  AcceptedGuestBuffer trialBackground;
  Retained<Settings> retainedSettings;
  Buffer reduced;
  std::size_t temporaryUploads{}, candidateResults{}, tileResults{};
  Buffer settings, guests, trials, partial;
  Retained<Site> framework;
  Retained<Potential> potentials;
  Retained<double> table;
  std::vector<Result> host;
  ~Workspace()
  {
    const char* stats = std::getenv("RASPA_MBX_CACHE_STATS");
    if (candidateResults && stats && std::string_view(stats) == "1")
      std::fprintf(stderr,
                   "RASPA_GPU_CBMC_RESIDENT full=%zu updates=%zu unchanged=%zu sites_sent=%zu scratch=%zu "
                   "candidate_results=%zu tile_results_before_reduction=%zu\n",
                   accepted.rebuilds, accepted.updates, accepted.unchanged, accepted.sitesSent, temporaryUploads,
                   candidateResults, tileResults);
  }
  explicit Workspace(PairDevice device) : context(createDeviceContext(device))
  {
    if (!context->supportsDouble()) return;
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
    // A device that fails here (a broken driver, a kernel that does not compile) is not asked again by this
    // thread: an exception out of the initialization of the 'thread_local' below would repeat it at every call.
    try
    {
      auto workspace = std::make_unique<Workspace>(device);
      if (workspace->kernel) return workspace;
    }
    catch (const std::exception&)
    {
    }
  }
  return {};
}
}  // namespace

extern "C" int raspa_device_cbmc_pairs(const Settings* s, const Site* framework, int nFramework, const Site* guests,
                                       int nGuests, const Site* trials, int candidates, int perTrial,
                                       const Potential* pot, const double* coeff, int nCoeff, Result* result,
                                       bool residentGuests, const void* acceptedOwner) noexcept
{
  return raspa_device_cbmc_pairs_profiled(s, framework, nFramework, guests, nGuests, trials, candidates, perTrial, pot,
                                          coeff, nCoeff, result, residentGuests, acceptedOwner, nullptr);
}

extern "C" int raspa_device_cbmc_pairs_profiled(const Settings* s, const Site* framework, int nFramework,
                                                const Site* guests, int nGuests, const Site* trials, int candidates,
                                                int perTrial, const Potential* pot, const double* coeff, int nCoeff,
                                                Result* result, bool residentGuests, const void* acceptedOwner,
                                                double* phaseSeconds) noexcept
{
  return raspa_device_cbmc_pairs_buffered(s, framework, nFramework, guests, nGuests, trials, candidates, perTrial, pot,
                                          coeff, nCoeff, result, residentGuests, acceptedOwner, phaseSeconds, false);
}

extern "C" int raspa_device_cbmc_pairs_buffered(const Settings* s, const Site* framework, int nFramework,
                                                const Site* guests, int nGuests, const Site* trials, int candidates,
                                                int perTrial, const Potential* pot, const double* coeff, int nCoeff,
                                                Result* result, bool residentGuests, const void* acceptedOwner,
                                                double* phaseSeconds, bool buffered) noexcept
{
  return raspa_device_cbmc_pairs_versioned(s, framework, nFramework, guests, nGuests, trials, candidates, perTrial, pot,
                                           coeff, nCoeff, result, residentGuests, acceptedOwner, phaseSeconds, buffered,
                                           0, 0, 0);
}

extern "C" int raspa_device_cbmc_pairs_versioned(const Settings* s, const Site* framework, int nFramework,
                                                 const Site* guests, int nGuests, const Site* trials, int candidates,
                                                 int perTrial, const Potential* pot, const double* coeff, int nCoeff,
                                                 Result* result, bool residentGuests, const void* acceptedOwner,
                                                 double* phaseSeconds, bool buffered,
                                                 unsigned long long frameworkVersion,
                                                 unsigned long long potentialsVersion,
                                                 unsigned long long tableVersion) noexcept
{
  Raspa27Scope phase27("cbmc_GPU_setup_and_upload");
  if (!s || !result || candidates < 1 || candidates > 65535 || perTrial < 1 || perTrial > 3 || nFramework < 0 ||
      nGuests < 0 || nCoeff < 0 || s->types < 1 || s->types > 256 ||
      static_cast<long long>(nFramework) + nGuests > std::numeric_limits<int>::max() - 128)
    return 0;
  if (nCoeff > 0)
  {
    // The kernel reads the interval floor((rr - rrMin) inverseSpacing) of four coefficients for rr below rrMax.
    const double intervals = (s->rrMax - s->rrMin) * s->inverseSpacing;
    if (!coeff || !(s->inverseSpacing > 0.0) || !(intervals >= 0.0) ||
        !(4.0 * (std::floor(intervals) + 1.0) <= static_cast<double>(nCoeff)))
      return 0;
  }
  try
  {
    thread_local auto workspace = makeWorkspace();
    if (!workspace) return 0;
    auto& w = *workspace;
    auto& ctx = *w.context;
    using Clock = std::chrono::steady_clock;
    auto tick = phaseSeconds ? Clock::now() : Clock::time_point{};
    const auto mark = [&](int phase)
    {
      if (!phaseSeconds) return;
      ctx.finish();
      const auto end = Clock::now();
      phaseSeconds[phase] += std::chrono::duration<double>(end - tick).count();
      tick = end;
    };
    const int tiles = (nFramework + nGuests + 127) / 128;
    std::fill_n(result, candidates, Result{});
    if (!tiles) return 1;
    // The native device APIs use 32-bit launch indices.
    const std::size_t pieces = std::size_t(tiles) * candidates;
    if (pieces > std::numeric_limits<int>::max() / 128u) return 0;
    const std::size_t returned = static_cast<std::size_t>(candidates);
    w.host.resize(returned);
    DeviceBuffer background;
    if (buffered)
      background = w.trialBackground.sync(ctx, guests, nGuests, &w.trialBackground, false);
    else if (residentGuests && acceptedOwner)
      background = w.accepted.sync(ctx, guests, nGuests, acceptedOwner);
    else
      background = w.guests.upload(ctx, guests, nGuests);
    // Nonblocking writes use the device context's persistent pinned staging pool on CUDA.
    // The result read below completes these copies before this batch returns.
    const auto batchSettings = buffered ? w.retainedSettings.upload(ctx, s, 1, false) : w.settings.upload(ctx, s, 1);
    const int useTable = nCoeff > 0;
    const DeviceArg args[] = {
        DeviceArg::of(batchSettings),
        DeviceArg::of(w.framework.upload(ctx, framework, nFramework, !buffered, frameworkVersion)),
        DeviceArg::of(background),
        DeviceArg::of(w.trials.upload(ctx, trials, candidates * perTrial, !buffered)),
        DeviceArg::of(w.potentials.upload(ctx, pot, s->types * s->types, !buffered, potentialsVersion)),
        DeviceArg::of(w.table.upload(ctx, coeff, nCoeff, !buffered, tableVersion)),
        DeviceArg::of(w.partial.ensure(ctx, pieces * sizeof(Result))),
        DeviceArg::value(nFramework),
        DeviceArg::value(nGuests),
        DeviceArg::value(perTrial),
        DeviceArg::value(tiles),
        DeviceArg::value(useTable)};
    mark(0);
    phase27.next("cbmc_GPU_launch");
    ctx.launch(w.kernel, args, pieces, 128);
    // Bit-identical tile reduction on device: CUmodule is cached in CUDAContext, so no extra NVRTC compile.
    if (!w.reduceTiles)
      w.reduceTiles =
          ctx.compileKernel("mbx_cbmc_trial_pairs_fp64", w.program.c_str(), DeviceMath::Strict, "reduceTrialTiles");
    const auto output = w.reduced.ensure(ctx, returned * sizeof(Result));
    const DeviceArg reduceArgs[] = {DeviceArg::of(w.partial.owner.get()), DeviceArg::of(output),
                                    DeviceArg::value(tiles), DeviceArg::value(candidates)};
    const std::size_t group = std::min<std::size_t>(32, ctx.maxGroupSize(w.reduceTiles));
    ctx.launch(w.reduceTiles, reduceArgs, (returned + group - 1) / group, group);
    mark(1);
    phase27.next("cbmc_GPU_readback_and_wait");
    ctx.read(output, 0, returned * sizeof(Result), w.host.data());
    ctx.finish();
    std::copy(w.host.begin(), w.host.end(), result);
    if (residentGuests)
    {
      if (!acceptedOwner) ++w.temporaryUploads;
      w.candidateResults += returned;
      w.tileResults += pieces;
    }
    mark(2);
    return 1;
  }
  catch (const std::exception&)
  {
    // An unavailable backend or unsupported launch uses the ordinary evaluator.
    return 0;
  }
}
#endif
