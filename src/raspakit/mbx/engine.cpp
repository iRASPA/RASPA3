module;
#include "../raspa27_profile.hpp"

// MBX and the helPME it carries are C++17 library code: they are included here, in the global module fragment of
// the one unit that calls MBX, and nothing of them reaches the module interface.
#ifndef HAVE_FFTWD
#define HAVE_FFTWD 1  // the double-precision FFTW transform of helPME
#endif
// helPME calls fftw_cleanup() between destroying the plans of its three transforms, which leaves every plan of the
// process undefined (FFTW 3.3.11 crashes on the next one). The call goes to 'raspa_mbx_fftw_cleanup' below, here and
// in the MBX library the root CMakeLists.txt builds.
#define fftw_cleanup raspa_mbx_fftw_cleanup
// The MBX library is built without -ffast-math, and this unit instantiates the same header-only particle-mesh
// Ewald (for the mesh of the host): under the release flags it was a second, fast-math copy of those inline
// functions, of which the linker keeps one. The headers are read with the floating-point rules of the library.
// (A flag for this file alone does not do: the module interfaces it imports are then refused as built differently.)
#if defined(__clang__)
#pragma float_control(push)
#pragma float_control(precise, on)
#elif defined(__GNUC__)
#pragma GCC push_options
#pragma GCC optimize("no-fast-math")
#endif
#if defined(__ELF__)
extern "C" int mbx_symmetric_dipole_virial_v1() __attribute__((weak));
extern "C" int raspa_gpu_water_trimer_workspace_create(unsigned int, unsigned int*, void**) __attribute__((weak));
extern "C" int raspa_gpu_water_trimer_workspace_eval(void*, unsigned int, const double*, double*) __attribute__((weak));
extern "C" void raspa_gpu_water_trimer_workspace_release(void*) __attribute__((weak));
extern "C" int raspa_gpu_water_trimer_energy_gradient(const double*, double*, double*) __attribute__((weak));
extern "C" int raspa_mbx_gpu_dispersion_base_available() __attribute__((weak));
extern "C" void raspa_mbx_local_real_dispersion_counts(unsigned long long*) __attribute__((weak));
extern "C" void raspa_mbx_gpu_reciprocal_dispersion_counts(unsigned long long*) __attribute__((weak));
extern "C" int raspa_water_evaluation_graph(int) __attribute__((weak));
extern "C" void raspa_run_packed_terms(void (*)(void*), void*) __attribute__((weak));
extern "C" void raspa_packed_terms_counters(unsigned long long*) noexcept __attribute__((weak));
extern "C" void mbx_gpu_solver_diagnostic_counters(unsigned long long*) noexcept __attribute__((weak));
#else
static constexpr auto raspa_gpu_water_trimer_workspace_create =
    static_cast<int (*)(unsigned int, unsigned int*, void**)>(nullptr);
static constexpr auto raspa_gpu_water_trimer_workspace_eval =
    static_cast<int (*)(void*, unsigned int, const double*, double*)>(nullptr);
static constexpr auto raspa_gpu_water_trimer_workspace_release = static_cast<void (*)(void*)>(nullptr);
static constexpr auto raspa_gpu_water_trimer_energy_gradient =
    static_cast<int (*)(const double*, double*, double*)>(nullptr);
static constexpr auto raspa_mbx_gpu_dispersion_base_available = static_cast<int (*)()>(nullptr);
static constexpr auto raspa_mbx_local_real_dispersion_counts = static_cast<void (*)(unsigned long long*)>(nullptr);
static constexpr auto raspa_mbx_gpu_reciprocal_dispersion_counts = static_cast<void (*)(unsigned long long*)>(nullptr);
static constexpr auto raspa_water_evaluation_graph = static_cast<int (*)(int)>(nullptr);
static constexpr auto raspa_run_packed_terms = static_cast<void (*)(void (*)(void*), void*)>(nullptr);
static constexpr auto raspa_packed_terms_counters = static_cast<void (*)(unsigned long long*) noexcept>(nullptr);
static constexpr auto mbx_gpu_solver_diagnostic_counters = static_cast<void (*)(unsigned long long*) noexcept>(nullptr);
#endif
#include "gpu-pme/electrostatics_dispatch.h"
#include "gpu-pme/mixed_pcg_api.h"
#include "model_traits.hpp"
#include "native_cluster_ledger.hpp"
#if defined(__ELF__)
extern "C" unsigned long long raspa_generated_pip_gradient_calls() noexcept __attribute__((weak));
#endif
#include "accepted_pair_pip.hpp"
#include "bblock/system.h"
#include "gpu-pme/dispersion/reciprocal_dispersion_api.hpp"
#include "guest_ewald.h"
#include "local_co2_clusters.hpp"
#include "local_monomer_energy.hpp"
#include "local_water_clusters.hpp"
#include "potential/electrostatics/helpme.h"
#include "tools/constants.h"
#include "tools/math_tools.h"
#ifdef BUILD_MBX_GPU_PME
#include "gpu-pme/batched_induction_checks.h"
#include "gpu-pme/co2_spline_reuse.h"
#include "gpu-pme/molecular_pcg.h"
#if defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
extern "C" __attribute__((weak)) double* mbx_gpu_co2_exchange_field_split(double*) noexcept;
extern "C" __attribute__((weak)) void mbx_gpu_full_scf_counters(unsigned long long*, unsigned long long*) noexcept;
#endif
#include "gpu-pme/solver_switches.h"
#include "gpu-pme/water_solve_request.h"
#if defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
extern "C" __attribute__((weak)) int mbx_gpu_pme_set_pcg_graph(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_pme_set_pcg_poll_interval(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_pme_set_pcg_graph_reuse(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_set_influence_layout(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_set_water_damping_table(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_water_set_native_cg(int) noexcept;
static constexpr auto setNativeWaterCG = &mbx_gpu_water_set_native_cg;
static constexpr auto setDamping = &mbx_gpu_set_water_damping_table;
static constexpr auto setLayout = &mbx_gpu_set_influence_layout;
static constexpr auto setGraphReuse = &mbx_gpu_pme_set_pcg_graph_reuse;
static constexpr auto setIterationGraph = &mbx_gpu_pme_set_pcg_graph;
static constexpr auto setPollInterval = &mbx_gpu_pme_set_pcg_poll_interval;
#else
static constexpr auto setNativeWaterCG = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setDamping = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setLayout = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setGraphReuse = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setIterationGraph = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setPollInterval = static_cast<int (*)(int) noexcept>(nullptr);
#endif
#if defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
#define RASPA_CM590_IMPORT __attribute__((weak))
#elif defined(RASPA_MBX_HAS_CO2_NATIVE_CG)
#define RASPA_CM590_IMPORT
#endif
#ifdef RASPA_CM590_IMPORT
extern "C" RASPA_CM590_IMPORT int mbx_gpu_co2_set_native_cg(int) noexcept;
extern "C" RASPA_CM590_IMPORT int mbx_gpu_co2_set_pair_tensor_reuse(int) noexcept;
extern "C" RASPA_CM590_IMPORT int mbx_gpu_co2_set_permanent_pair_reuse(int) noexcept;
static constexpr auto setNativeCO2CG = &mbx_gpu_co2_set_native_cg;
static constexpr auto setCO2PairReuse = &mbx_gpu_co2_set_pair_tensor_reuse;
static constexpr auto setCO2PermanentReuse = &mbx_gpu_co2_set_permanent_pair_reuse;
#undef RASPA_CM590_IMPORT
#else
static constexpr auto setNativeCO2CG = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setCO2PairReuse = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setCO2PermanentReuse = static_cast<int (*)(int) noexcept>(nullptr);
#endif
#if defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
extern "C" __attribute__((weak)) int mbx_gpu_co2_set_device_convergence(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_co2_set_pcg_fusion(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_set_water_real_space_cell_list(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_set_co2_real_space_cell_list(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_co2_set_damping_table(int) noexcept;
extern "C" __attribute__((weak)) int mbx_gpu_co2_set_bulk_electrostatics(int) noexcept;
static constexpr auto setCO2DeviceConvergence = &mbx_gpu_co2_set_device_convergence;
static constexpr auto setCO2PCGFusion = &mbx_gpu_co2_set_pcg_fusion;
static constexpr auto setWaterCellList = &mbx_gpu_set_water_real_space_cell_list;
static constexpr auto setCO2CellList = &mbx_gpu_set_co2_real_space_cell_list;
static constexpr auto setCO2Damping = &mbx_gpu_co2_set_damping_table;
static constexpr auto setCO2BulkElectrostatics = &mbx_gpu_co2_set_bulk_electrostatics;
#else
static constexpr auto setCO2DeviceConvergence = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setCO2PCGFusion = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setWaterCellList = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setCO2CellList = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setCO2Damping = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto setCO2BulkElectrostatics = static_cast<int (*)(int) noexcept>(nullptr);
#endif
#if defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
extern "C" __attribute__((weak)) int mbx_gpu_set_co2_esp(int) noexcept;
extern "C" __attribute__((weak)) unsigned long long mbx_gpu_co2_esp_evaluations() noexcept;
#elif defined(RASPA_MBX_HAS_CO2_ESP)
extern "C" int mbx_gpu_set_co2_esp(int) noexcept;
extern "C" unsigned long long mbx_gpu_co2_esp_evaluations() noexcept;
#endif
#if (defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)) || defined(RASPA_MBX_HAS_CO2_ESP)
static constexpr auto setESP = &mbx_gpu_set_co2_esp;
static constexpr auto espEvaluations = &mbx_gpu_co2_esp_evaluations;
#else
static constexpr auto setESP = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto espEvaluations = static_cast<unsigned long long (*)() noexcept>(nullptr);
#endif
#include "gpu-pme/water_pair_reuse.h"
#include "potential/electrostatics/guest_pme_cuda.h"
#if defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
extern "C" __attribute__((weak)) int mbx_gpu_co2_set_permanent_only(int) noexcept;
extern "C" __attribute__((weak)) unsigned long long mbx_gpu_co2_permanent_only_calls() noexcept;
static constexpr auto setPermanentOnly = &mbx_gpu_co2_set_permanent_only;
static constexpr auto permanentOnlyCount = &mbx_gpu_co2_permanent_only_calls;
#else
static constexpr auto setPermanentOnly = static_cast<int (*)(int) noexcept>(nullptr);
static constexpr auto permanentOnlyCount = static_cast<unsigned long long (*)() noexcept>(nullptr);
#endif
#endif
#ifdef RASPA_MBX_DIPOLE_SCALE
// (of the MBX sources that mbx/gpu-pme/prepare.py prepared: the factor of the induced dipoles of this thread, and
// whether its gradients leave out what the dipoles exert on each other)
extern "C" double* raspa_mbx_dipole_scale();
extern "C" int* raspa_mbx_direct_only();
#endif
#if defined(__clang__)
#pragma float_control(pop)
#elif defined(__GNUC__)
#pragma GCC pop_options
#endif

module mbx_engine;

import std;
import finite_double;

/// An MBX system and what it was built for: it serves every configuration of the same molecules, with the host
/// taken the same way, by receiving the new positions.
struct MBXEngine::Slot
{
  enum class HostMode : std::size_t
  {
    None = 0,                   ///< No host charges.
    Charges = 1,                ///< The host as external point charges.
    Field = 2,                  ///< The host as a potential and field at the sites.
    Cluster = 3,                ///< Isolated native molecular cluster.
    ClusterGPUWaterTrimer = 4,  ///< Isolated native total omits only the CUDA-evaluated water 3B polynomial.
    PeriodicGPUWaterTrimer = 5  ///< Periodic native total omits only the CUDA-evaluated water 3B polynomial.
  };

  bblock::System system{};
  std::array<raspa_water_clusters::Cache, 2> waterClusters{};
  raspa_water_clusters::TrimerCache waterTrimers{};
  raspa_mbx::MonomerLedger monomerLedger;
  bool useWaterTrimers{}, gpuWaterTrimers{}, useCO2Clusters{};
  bool waterTrimerIncidentList{};
  bool gpuWaterTrimerParallelPIP{};
  bool residentWater{}, evaluationGraph{};
  std::vector<double> retainedXYZ{}, candidateXYZ{};
  bool gpuPackedTermResults{};
  bool overlapNonElectrostatics{}, overlapPolicySpecified{};
  bool gpuFusedDimerRows{};
  bool localMonomerEnergy{}, genericLocalClusters{}, genericElectrostatics{}, generatedPIPs{};
  raspa_pair_pip::Model pairModel{raspa_pair_pip::Model::Native};
  bool usePairCache{}, gpuPairCache{}, profileDispersion{}, omitCO2Trimer{};
  int dispersionMode{};
  bool useGPUCO2Trimers{}, gpuReciprocalDispersion{};
  bool dimerModelCutoff{}, dimerLinearSearch{}, gpuDimerList{}, gpuIncrementalDimerSum{}, dimerSkipHostPairRecords{},
      gpuCompactDimerList{};
  bool localWaterEligible{false};
  bool gpuWaterTwoBody{false};
  bool gpuWaterTwoBodyRebuilds{false};
  std::vector<Run> runs{};
  HostMode hostMode{HostMode::None};
  bool withoutInduction{false};
  /// 'MBXEngine::environment' when the system last got the cell and the host charges.
  std::size_t environment{std::numeric_limits<std::size_t>::max()};
};

struct MBXEngine::AcceptedPairCache : raspa_pair_pip::Cache
{
  std::array<raspa_mbx::NativeClusterLedger, 2> generic;
  // Adsorption changes the MBX slot (N), even when all surviving guest coordinates are identical.
  raspa_water_clusters::TrimerCache adsorptionTrimers;
};

struct MBXEngine::CO2Clusters : raspa_co2_clusters::Cache
{
};

struct MBXEngine::GuestReference
{
  Configuration molecule;
  std::vector<MBXGuestEwald::SiteParameters> sites;
  std::optional<MBXGuestEwald::Sum> sum;
  std::optional<std::vector<double>> current, pending;
  double currentHost{}, pendingHost{};
  /// Accepted single-molecule changes since the sums were last made from all sites.
  std::size_t commits{};
};

struct MBXEngine::DeviceField
{
#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
  std::unique_ptr<mbx_gpu_framework_field, decltype(&mbx_gpu_framework_field_destroy)> handle{
      nullptr, mbx_gpu_framework_field_destroy};
#endif
};

extern "C" void raspa_mbx_fftw_cleanup(void) {}



namespace
{
using Vec = std::array<double, 3>;
using Slot = MBXEngine::Slot;

#ifdef BUILD_MBX_GPU_PME
#ifdef RASPA_MBX_NO_SPLINE_SETTER
constexpr auto setSplineReuse = static_cast<int (*)(int) noexcept>(nullptr);
#else
constexpr auto setSplineReuse = &mbx_gpu_pme_set_co2_spline_reuse;
#endif
#if defined(RASPA_MBX_NO_BATCHED_CHECK_SETTER) || defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
constexpr auto setBatchedChecks = static_cast<int (*)(int) noexcept>(nullptr);
#else
constexpr auto setBatchedChecks = &mbx_gpu_pme_set_batched_induction_checks;
#endif
#if defined(RASPA_MBX_NO_MOLECULAR_PCG) || defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
constexpr auto setMolecularPCG = static_cast<int (*)(int) noexcept>(nullptr);
constexpr auto molecularPCGCalls = static_cast<unsigned long long (*)() noexcept>(nullptr);
#else
constexpr auto setMolecularPCG = &mbx_gpu_pme_set_molecular_pcg;
constexpr auto molecularPCGCalls = &mbx_gpu_pme_molecular_pcg_calls;
#endif
#if defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
constexpr auto setTrialPCG = &mbx_gpu_pme_set_trial_pcg;
constexpr auto getTrialPCG = &mbx_gpu_pme_get_trial_pcg;
#else
constexpr auto setTrialPCG = static_cast<int (*)(int) noexcept>(nullptr);
constexpr auto getTrialPCG = static_cast<void (*)(MBXPcgTrialDiagnostics*) noexcept>(nullptr);
#endif
// Keep the extra water modes local to a scalar MC request. A companion
// without this entry point remains valid with all five modes disabled.
struct WaterSolveScope
{
  WaterSolveRequest request;
  const WaterSolveRequest* saved{};
  unsigned previousModes{};
  bool modesActive{};
  bool active{};
  WaterSolveScope(const MBXEngine::Options& o, const MBXEngine::Configuration& next, const MBXEngine* owner,
                  bool bulkWaterSolver)
      : request{false,
                o.gpuInductionDeviceConvergence,
                o.gpuInductionBlockCache,
                o.gpuWaterElectrostaticNeighborList,
                o.gpuOptimizedPMEInterpolation,
                next.xyz.data(),
                nullptr,
                next.xyz.size(),
                owner,
                o.espMeshCell}
  {
    if ((o.withoutInduction && !o.gpuWaterESP) || o.guestEwaldPermanent) return;
    active = request.warm || (bulkWaterSolver && request.deviceChecks) || request.cacheBlocks || request.neighbors ||
             request.fastInterpolation;
    const unsigned requested =
        (o.gpuWaterPMEFirst ? WaterPMEFirst : 0u) | (o.gpuWaterPolarizableSitesOnly ? WaterPolarizableSitesOnly : 0u) |
        (o.gpuWaterConcurrentPIP ? WaterConcurrentPIP : 0u) | (o.gpuWaterPCGFusion ? WaterPCGFusion : 0u) |
        (o.gpuWaterDimerWarps ? WaterDimerWarps : 0u) | (o.gpuResidentWaterState ? WaterResidentSites : 0u) |
        (o.gpuWaterIncrementalField ? WaterIncrementalField : 0u) |
        (o.gpuInductionConditionalGraph ? WaterConditionalGraph : 0u) |
        (o.gpuWaterPermanentFieldOverlap ? WaterPermanentOverlap : 0u) |
        (o.gpuInductionNeighborPreconditioner ? WaterNeighborPCG : 0u) | (o.gpuWaterCuFFTDx ? WaterCuFFTDx : 0u) |
        (o.gpuWaterMixedGuess ? WaterMixedGuess : 0u) | (o.gpuWaterESPGuess ? WaterESPGuess : 0u) |
        (o.gpuWaterESP ? WaterESP : 0u);
    if (requested && (!waterPathCapabilities || (waterPathCapabilities() & requested) != requested))
      throw std::invalid_argument("The selected water path requires a matching CUDA companion");
    const unsigned modes = requested;
    // Both geometries use the four-site CUDA operator with its usual PCG initial guess.
    // The accepted-state warm start travels separately (WarmStartScope) for water and CO2.
    const bool rigidRequest = !o.flexibleWater;
    active = active || modes != 0;
    if (active)
    {
      if (modes && !exchangeWaterAcceleration)
        throw std::invalid_argument("The CUDA library lacks water solver extensions");
      if (!exchangeWaterRequest || !bulkWaterSolver || (!o.gpuFlexibleWaterElectrostatics && !rigidRequest) ||
          !o.gpuInductionMolecularPCG || (request.deviceChecks && o.gpuInductionPollInterval))
        throw std::invalid_argument("Water PCG options require the matching full CUDA water solver.");
      saved = exchangeWaterRequest(&request);
      if (exchangeWaterAcceleration)
      {
        previousModes = exchangeWaterAcceleration(modes);
        modesActive = true;
      }
    }
  }
  ~WaterSolveScope()
  {
    if (modesActive) exchangeWaterAcceleration(previousModes);
    if (active) exchangeWaterRequest(saved);
  }
  WaterSolveScope(const WaterSolveScope&) = delete;
  WaterSolveScope& operator=(const WaterSolveScope&) = delete;
};

// The accepted-state warm start of the exact molecular-PCG solve (water, water in a framework and CO2). The
// companion promotes a saved solution only when a later parent key equals its token.
struct WarmStartScope
{
#ifdef MBX_HAS_WARM_START_KEY
  MBXWarmStartKey key{};
  const MBXWarmStartKey* saved{};
#endif
  bool active{};
  WarmStartScope(const MBXEngine::Options& o, const MBXEngine::Configuration& next, const MBXEngine* owner,
                 bool molecularPCG)
  {
    if (!o.gpuInductionWarmStart || !molecularPCG || (!o.warmParent && !o.warmToken)) return;
#if defined(MBX_HAS_WARM_START_KEY) && defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
    if (!&mbx_gpu_exchange_warm_start)
      throw std::invalid_argument("MBXGPUInductionWarmStart requires the matching CUDA companion");
    key = {o.warmParent,          o.warmToken,   owner,      static_cast<int>(next.xyz.size() / 9),
           o.warmParentMolecules, o.warmRemoved, o.warmAdded};
    saved = mbx_gpu_exchange_warm_start(&key);
    active = true;
#else
    (void)next;
    (void)owner;
    throw std::invalid_argument("MBXGPUInductionWarmStart requires the matching CUDA companion");
#endif
  }
  ~WarmStartScope()
  {
#if defined(MBX_HAS_WARM_START_KEY) && defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
    if (active) mbx_gpu_exchange_warm_start(saved);
#endif
  }
  WarmStartScope(const WarmStartScope&) = delete;
  WarmStartScope& operator=(const WarmStartScope&) = delete;
};

// Scope the switch to this energy call on this thread, including exception paths.
struct PermanentOnlyScope
{
  bool active;
  int previous{};
  unsigned long long before{};
  explicit PermanentOnlyScope(bool enable) : active(enable)
  {
    if (!active) return;
    if (!setPermanentOnly || !permanentOnlyCount)
      throw std::runtime_error("MBXPolarization=false requires the matching CO2 CUDA companion.");
    before = permanentOnlyCount();
    previous = setPermanentOnly(1);
  }
  ~PermanentOnlyScope()
  {
    if (active) setPermanentOnly(previous);
  }
  PermanentOnlyScope(const PermanentOnlyScope&) = delete;
  PermanentOnlyScope& operator=(const PermanentOnlyScope&) = delete;
};

// The CUDA extension is switched on for the process; an evaluation sets it and puts it back.
struct GuestPMEScope
{
  GuestPMEScope(const MBXEngine::Options& options, bool nativeCM590CG)
      : previous(mbx_gpu_pme_set_enabled(options.gpuPME))
  {
    if (!options.gpuPME) return;
    const auto full = std::getenv("MBX_GPU_ELECTROSTATICS");
    const bool fullCUDA = full && std::string_view(full) == "1";
    if (options.gpuFlexibleWaterElectrostatics && (!fullCUDA || !setNativeWaterCG))
    {
      mbx_gpu_pme_set_enabled(previous);
      throw std::invalid_argument(
          "MBXGPUFlexibleWaterElectrostatics requires the CUDA companion with native water CG support.");
    }
    if ((nativeCM590CG && fullCUDA && !setNativeCO2CG) ||
        (options.gpuCO2PairTensorReuse && (!nativeCM590CG || !fullCUDA || !setCO2PairReuse)) ||
        (options.gpuCO2PermanentPairReuse && (!options.gpuCO2PairTensorReuse || !setCO2PermanentReuse)) ||
        (options.gpuCO2PCGFusion && (!setCO2PCGFusion || !fullCUDA || !options.gpuInductionMolecularPCG)) ||
        (options.gpuRealSpaceCellList && (!fullCUDA || !setWaterCellList || !setCO2CellList)) ||
        (options.gpuCO2DampingTable && (!setCO2Damping || !fullCUDA)) ||
        (options.gpuBulkCO2Electrostatics && (!setCO2BulkElectrostatics || !fullCUDA)) ||
        (options.gpuWaterDampingTable && (!setDamping || !fullCUDA)) ||
        (options.gpuWaterPermanentPairReuse && (!options.gpuWaterPairTensorReuse || !setWaterPermanentReuse)) ||
        (options.gpuPrelayoutInfluence && (!setLayout || !fullCUDA)) ||
        (options.gpuInductionGraphReuse && (!setGraphReuse || !options.gpuInductionGraph)) ||
        ((options.gpuInductionGraph || options.gpuInductionPollInterval) &&
         (!setIterationGraph || !setPollInterval || !fullCUDA ||
          (!options.gpuInductionMolecularPCG && !nativeCM590CG) ||
          (nativeCM590CG && options.gpuInductionPollInterval))) ||
        (options.gpuInductionDeviceConvergence &&
         (!setCO2DeviceConvergence || !fullCUDA || !options.gpuInductionMolecularPCG ||
          options.gpuInductionPollInterval)) ||
        (options.gpuInductionStreamOverlap && (!setOverlap || !overlapCalls || !fullCUDA)) ||
        (options.gpuInductionGeometryGuess && (!setGuess || !guessCalls || !fullCUDA)))
    {
      mbx_gpu_pme_set_enabled(previous);
      throw std::invalid_argument(
          "The requested MBX induction option requires a full CUDA companion with its solver extension.");
    }
    if (options.gpuInductionMolecularPCG)
    {
      const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
      if (!setMolecularPCG || !molecularPCGCalls || !full || std::string_view(full) != "1")
      {
        mbx_gpu_pme_set_enabled(previous);
        throw std::invalid_argument("MBXGPUInductionMolecularPCG requires the full CUDA electrostatics companion");
      }
    }
    if (options.gpuWaterPairTensorReuse)
    {
      const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
      if (!setWaterPairReuse || !full || std::string_view(full) != "1")
      {
        mbx_gpu_pme_set_enabled(previous);
        throw std::invalid_argument("MBXGPUWaterPairTensorReuse requires the full CUDA water companion");
      }
    }
    if (options.gpuInductionBatchedChecks)
    {
      const char* fullPath = std::getenv("MBX_GPU_ELECTROSTATICS");
      if (!setBatchedChecks || !fullPath || std::string_view(fullPath) != "1")
      {
        mbx_gpu_pme_set_enabled(previous);
        throw std::invalid_argument(
            "MBXGPUInductionBatchedChecks requires the full CUDA companion and MBX_GPU_ELECTROSTATICS=1");
      }
    }
    const int trialFlags = (options.withoutInduction || options.guestEwaldPermanent)
                               ? 0
                               : (int(options.gpuFP32DefectCorrection) | (int(options.gpuHylleraasEnergy) << 1));
    if (trialFlags && (!setTrialPCG || !getTrialPCG || !options.gpuInductionMolecularPCG))
    {
      mbx_gpu_pme_set_enabled(previous);
      throw std::invalid_argument(
          "FP32 defect correction and Hylleraas energy require the extended CUDA molecular PCG solver.");
    }
    if (options.gpuCO2SplineReuse.has_value())
    {
      if (setSplineReuse)
        savedSpline = setSplineReuse(*options.gpuCO2SplineReuse ? 1 : 0);
      else if (*options.gpuCO2SplineReuse)
      {
        mbx_gpu_pme_set_enabled(previous);
        throw std::invalid_argument("MBXGPUCO2SplineReuse requires a GPU backend with spline workspace reuse");
      }
    }
    if (setTrialPCG) savedTrialPCG = setTrialPCG(trialFlags);
    if (setMolecularPCG) savedPCG = setMolecularPCG(options.gpuInductionMolecularPCG);
    if (setOverlap) savedOverlap = setOverlap(options.gpuInductionStreamOverlap);
    // Keep the same current-geometry initial iterate for flexible CG and PCG; the preconditioner
    // changes the search direction, independently of the starting dipoles.
    if (setNativeWaterCG) savedNativeWaterCG = setNativeWaterCG(options.gpuFlexibleWaterElectrostatics);
    if (setNativeCO2CG) savedNativeCO2CG = setNativeCO2CG(nativeCM590CG);
    if (setCO2PairReuse) savedCO2Pairs = setCO2PairReuse(options.gpuCO2PairTensorReuse);
    if (setCO2PermanentReuse) savedCO2Permanent = setCO2PermanentReuse(options.gpuCO2PermanentPairReuse);
    if (setESP) savedESP = setESP(options.gpuCO2ESP);
    if (setDamping) savedDamping = setDamping(options.gpuWaterDampingTable);
    if (setLayout) savedLayout = setLayout(options.gpuPrelayoutInfluence);
    if (setGraphReuse) savedGraphReuse = setGraphReuse(options.gpuInductionGraphReuse);
    if (setIterationGraph) savedGraph = setIterationGraph(options.gpuInductionGraph);
    if (setPollInterval) savedPoll = setPollInterval(options.gpuInductionPollInterval);
    if (setGuess) savedGuess = setGuess(options.gpuInductionGeometryGuess);
    if (setWaterPairReuse) savedPairs = setWaterPairReuse(options.gpuWaterPairTensorReuse);
    if (setWaterPermanentReuse) savedWaterPermanent = setWaterPermanentReuse(options.gpuWaterPermanentPairReuse);
    if (setBatchedChecks) savedBatched = setBatchedChecks(options.gpuInductionBatchedChecks);
    if (setCO2DeviceConvergence)
      savedCO2DeviceConvergence = setCO2DeviceConvergence(options.gpuInductionDeviceConvergence);
    if (setCO2PCGFusion) savedCO2PCGFusion = setCO2PCGFusion(options.gpuCO2PCGFusion);
    if (options.gpuRealSpaceCellList)
    {
      savedWaterCell = setWaterCellList(1);
      savedCO2Cell = setCO2CellList(1);
    }
    if (setCO2Damping) savedCO2Damping = setCO2Damping(options.gpuCO2DampingTable);
    if (setCO2BulkElectrostatics) savedCO2Bulk = setCO2BulkElectrostatics(options.gpuBulkCO2Electrostatics);
  }
  ~GuestPMEScope()
  {
    if (savedCO2Bulk.has_value()) setCO2BulkElectrostatics(*savedCO2Bulk);
    if (savedWaterCell.has_value()) setWaterCellList(*savedWaterCell);
    if (savedCO2Cell.has_value()) setCO2CellList(*savedCO2Cell);
    if (savedCO2Damping.has_value()) setCO2Damping(*savedCO2Damping);
    if (savedCO2PCGFusion.has_value()) setCO2PCGFusion(*savedCO2PCGFusion);
    if (savedCO2DeviceConvergence.has_value()) setCO2DeviceConvergence(*savedCO2DeviceConvergence);
    if (savedTrialPCG.has_value()) setTrialPCG(*savedTrialPCG);
    if (savedPCG.has_value()) setMolecularPCG(*savedPCG);
    if (savedOverlap) setOverlap(*savedOverlap);
    if (savedCO2Permanent.has_value()) setCO2PermanentReuse(*savedCO2Permanent);
    if (savedCO2Pairs.has_value()) setCO2PairReuse(*savedCO2Pairs);
    if (savedNativeWaterCG.has_value()) setNativeWaterCG(*savedNativeWaterCG);
    if (savedNativeCO2CG.has_value()) setNativeCO2CG(*savedNativeCO2CG);
    if (savedESP.has_value()) setESP(*savedESP);
    if (savedDamping.has_value()) setDamping(*savedDamping);
    if (savedLayout.has_value()) setLayout(*savedLayout);
    if (savedGraphReuse) setGraphReuse(*savedGraphReuse);
    if (savedGraph) setIterationGraph(*savedGraph);
    if (savedPoll) setPollInterval(*savedPoll);
    if (savedGuess) setGuess(*savedGuess);
    if (savedPairs.has_value()) setWaterPairReuse(*savedPairs);
    if (savedWaterPermanent.has_value()) setWaterPermanentReuse(*savedWaterPermanent);
    if (savedBatched.has_value()) setBatchedChecks(*savedBatched);
    if (savedSpline.has_value()) setSplineReuse(*savedSpline);
    mbx_gpu_pme_set_enabled(previous);
  }
  std::optional<int> savedWaterCell, savedCO2Cell;
  std::optional<int> savedTrialPCG;
  std::optional<int> savedSpline, savedBatched, savedPairs, savedWaterPermanent, savedPCG, savedOverlap, savedGuess,
      savedGraph, savedPoll, savedGraphReuse;
  GuestPMEScope(const GuestPMEScope&) = delete;
  GuestPMEScope& operator=(const GuestPMEScope&) = delete;
  std::optional<int> savedDamping;
  std::optional<int> savedLayout;
  std::optional<int> savedESP, savedNativeWaterCG, savedNativeCO2CG, savedCO2Pairs, savedCO2Permanent,
      savedCO2DeviceConvergence, savedCO2PCGFusion, savedCO2Damping, savedCO2Bulk;
  int previous;
};
#endif

// The configurations a grand-canonical run alternates between (N-1, N and N+1 molecules), with and without
// induction, and room for the next N.
constexpr std::size_t maximumNumberOfSlots = 8;
// The current configuration, the trial and the one before it.
constexpr std::size_t maximumNumberOfMemos = 3;

double dot(const Vec& a, const Vec& b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
Vec cross(const Vec& a, const Vec& b)
{
  return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

std::array<double, 9> cleanedCell(std::array<double, 9> cell)
{
  for (double& value : cell)
  {
    if (std::abs(value) < 1.0e-10) value = 0.0;
  }
  return cell;
}

std::vector<double> boxOf(const MBXEngine::Host& host) { return {host.cell.begin(), host.cell.end()}; }

// The mixing of the iterative dipole solver of MBX (electrostatics.cpp, 'alpha = 0.8'): from dipoles of zero its
// first step gives 0.8 times the polarizability times the field. The MBX sources are pinned (CMakeLists.txt), and
// the tests hold the direct polarization to -1/2 sum a E^2 computed from the field itself.
constexpr double firstStepOfTheDipoles = 0.8;

/// Makes 'settings' and 'host' the environment of the engine; what was remembered for another one is dropped.
void synchronize(MBXEngine& engine, const std::string& settings, const MBXEngine::Host& host, bool gpuPME)
{
  Raspa27Scope p27_detail("setup_MBX_state");
  // the energies of the CUDA extension and of the CPU agree to rounding, not to the bit
  if (engine.gpuPME != gpuPME) engine.memo = {};
  engine.gpuPME = gpuPME;
  const std::array<double, 9> cell = cleanedCell(host.cell);
  const bool sameSettings = engine.environment != 0 && engine.settings == settings;
  if (sameSettings && engine.host.cell == cell && engine.host.xyz == host.xyz && engine.host.charges == host.charges)
  {
    return;
  }
  // an MBX system holds its settings and the number of its external charges; a new cell or new charge positions
  // it receives when it is next used
  if (!sameSettings || engine.host.charges.size() != host.charges.size())
  {
    engine.slots.clear();
    engine.acceptedPairs.reset();
  }
  // The guest dimer cache checks its cell before each lookup. On a volume trial
  // it rebuilds its pair ledger while retaining the CUDA allocation.
  if (!sameSettings) engine.facts = {};
  engine.settings = settings;
  engine.host = host;
  engine.host.cell = cell;
  ++engine.environment;
  engine.guestReference.reset();
  engine.deviceField.reset();
  engine.co2Clusters.reset();
  engine.hostField = {};
  engine.siteFields.clear();
  engine.memo = {};
  engine.bareHost.reset();
}

void readFacts(MBXEngine& engine)
{
  if (engine.facts.known) return;
  bblock::System probe;
  probe.SetUpFromJson(engine.settings);
  const auto config = probe.GetJsonConfig().at("MBX");
  MBXEngine::Facts facts{};
  // files of the user can change without the settings changing
  facts.builtInDatabase =
      config.at("monomers_file") == "" && config.at("nonbonded_file") == "" && config.at("connectivity_file") == "";
  // The MBX parser normalizes away RASPA-only settings. Read the archived request once.
  if (engine.settings.find("raspa_permanent_only") != std::string::npos)
    facts.permanentOnly =
        std::remove_cvref_t<decltype(config)>::parse(engine.settings).at("MBX").value("raspa_permanent_only", false);
  facts.automaticMesh = config.at("grid_fftdim_elec").empty();
  probe.GetEwaldParamsElectrostatics(facts.alpha, facts.meshDensity, facts.splineOrder);
  facts.cutOff = probe.GetRealspaceCutoff();
  facts.known = true;
  engine.facts = facts;
}

void setHostCharges(bblock::System& mbx, const MBXEngine::Host& host, std::size_t firstTag)
{
  if (host.charges.empty()) return;
  if (firstTag + host.charges.size() > static_cast<std::size_t>(std::numeric_limits<int>::max()))
  {
    throw std::overflow_error("[MBX]: atom tags exceed the range supported by MBX");
  }
  std::vector<int> tags(host.charges.size());
  std::iota(tags.begin(), tags.end(), static_cast<int>(firstTag));
  mbx.SetExternalChargesAndPositions(host.charges, host.xyz, std::vector<std::size_t>(host.charges.size(), 1),
                                     std::move(tags));
}

// The mesh needs an x-aligned cell that holds a sphere of twice the cut-off of the real-space sum.
bool hostFieldSupports(const std::array<double, 9>& cell, double cutOff)
{
  if (cell[0] <= 0 || cell[4] <= 0 || cell[8] <= 0 || std::abs(cell[1]) > 1.e-12 || std::abs(cell[2]) > 1.e-12 ||
      std::abs(cell[5]) > 1.e-12)
  {
    return false;
  }
  const std::array<Vec, 3> axes{Vec{cell[0], cell[1], cell[2]}, Vec{cell[3], cell[4], cell[5]},
                                Vec{cell[6], cell[7], cell[8]}};
  const double volume = dot(axes[0], cross(axes[1], axes[2]));
  for (std::size_t i = 0; i < 3; ++i)
  {
    const Vec normal = cross(axes[(i + 1) % 3], axes[(i + 2) % 3]);
    if (!(volume / std::sqrt(dot(normal, normal)) > 2.0 * cutOff)) return false;
  }
  return true;
}

/// The reciprocal-space potential of the host charges, with the particle-mesh Ewald of MBX itself.
void buildHostField(MBXEngine& engine)
{
  using PME = helpme::PMEInstance<double>;
  MBXEngine::HostField field{};
  field.alpha = engine.facts.alpha;
  field.splineOrder = static_cast<int>(engine.facts.splineOrder);
  field.cutOffSquared = engine.facts.cutOff * engine.facts.cutOff;
  for (std::size_t i = 0; i < 3; ++i) std::copy_n(engine.host.cell.begin() + 3 * i, 3, field.lattice[i].begin());
  const double volume = dot(field.lattice[0], cross(field.lattice[1], field.lattice[2]));
  std::array<double, 3> lengths, angles;
  for (std::size_t i = 0; i < 3; ++i)
  {
    lengths[i] = std::sqrt(dot(field.lattice[i], field.lattice[i]));
    field.dual[i] = cross(field.lattice[(i + 1) % 3], field.lattice[(i + 2) % 3]);
    for (double& d : field.dual[i]) d /= volume;
  }
  for (std::size_t i = 0; i < 3; ++i)
  {
    const std::size_t j = (i + 1) % 3, k = (i + 2) % 3;
    angles[i] = std::acos(std::clamp(dot(field.lattice[j], field.lattice[k]) / (lengths[j] * lengths[k]), -1.0, 1.0)) *
                180.0 / std::acos(-1.0);
  }
  const double density = engine.facts.meshDensity;
  PME pme;
  std::array<int, 3> mesh{};
  for (std::size_t d = 0; d < mesh.size(); ++d) mesh[d] = static_cast<int>(density * lengths[d]);
  if (!engine.facts.automaticMesh)
  {
    // Use the exact guest electrostatic mesh for interpolation of the rigid-host field.
    bblock::System parameters;
    parameters.SetUpFromJson(engine.settings);
    const auto explicitMesh = parameters.GetJsonConfig().at("MBX").at("grid_fftdim_elec").get<std::vector<int>>();
    if (explicitMesh.size() != mesh.size() || std::ranges::min(explicitMesh) < field.splineOrder)
    {
      throw std::invalid_argument("MBX framework FFT dimensions must be at least the interpolation order");
    }
    std::copy(explicitMesh.begin(), explicitMesh.end(), mesh.begin());
    pme.SetFFTDimension(explicitMesh);
  }
  pme.setup(1, field.alpha, field.splineOrder, mesh[0], mesh[1], mesh[2], 1.0, 1);
  pme.setLatticeVectors(lengths[0], lengths[1], lengths[2], angles[0], angles[1], angles[2],
                        PME::LatticeType::XAligned);
  const std::vector<int> dimensions = pme.GetFFTDimension();
  std::copy_n(dimensions.begin(), 3, field.dimensions.begin());
  helpme::Matrix<double> positions(engine.host.xyz.data(), engine.host.charges.size(), 3);
  helpme::Matrix<double> charges(engine.host.charges.data(), engine.host.charges.size(), 1);
  pme.filterAtomsAndBuildSplineCache(0, positions);
  auto real = pme.spreadParameters(0, charges);
  auto reciprocal = pme.forwardTransform(real);
  pme.convolveE(reciprocal);
  auto potential = pme.inverseTransform(reciprocal);
  field.mesh.assign(potential, potential + static_cast<std::size_t>(field.dimensions[0]) *
                                               static_cast<std::size_t>(field.dimensions[1]) *
                                               static_cast<std::size_t>(field.dimensions[2]));
  field.built = true;
  engine.hostField = std::move(field);
}

/// The potential and the field of the host at 'position': the mesh interpolated with the B-splines of helPME,
/// and the real-space sum over the host charges within the cut-off.
std::array<double, 4> sampleHostField(const MBXEngine::HostField& field, const MBXEngine::Host& host,
                                      const Vec& position)
{
  const int order = field.splineOrder;
  const std::array<int, 3>& dimensions = field.dimensions;
  std::array<int, 3> first;
  std::array<helpme::BSpline<double>, 3> spline;
  for (std::size_t d = 0; d < 3; ++d)
  {
    // the fractional origin of helPME's makeBSplines
    const double f = dot(position, field.dual[d]) - static_cast<double>(1.e-6f);
    const double u = (f - std::floor(f)) * dimensions[d];
    first[d] = static_cast<int>(u);
    spline[d].update(static_cast<short>(first[d]), u - first[d], static_cast<short>(order), 1);
  }
  double phi = 0.0;
  Vec gradient{};
  for (int z = 0; z < order; ++z)
  {
    for (int y = 0; y < order; ++y)
    {
      for (int x = 0; x < order; ++x)
      {
        const int ix = (first[0] + x) % dimensions[0], iy = (first[1] + y) % dimensions[1],
                  iz = (first[2] + z) % dimensions[2];
        const double v = field.mesh[(static_cast<std::size_t>(iz) * static_cast<std::size_t>(dimensions[1]) +
                                     static_cast<std::size_t>(iy)) *
                                        static_cast<std::size_t>(dimensions[0]) +
                                    static_cast<std::size_t>(ix)];
        phi += v * spline[0][0][x] * spline[1][0][y] * spline[2][0][z];
        gradient[0] += v * spline[0][1][x] * spline[1][0][y] * spline[2][0][z];
        gradient[1] += v * spline[0][0][x] * spline[1][1][y] * spline[2][0][z];
        gradient[2] += v * spline[0][0][x] * spline[1][0][y] * spline[2][1][z];
      }
    }
  }
  std::array<double, 4> value{phi, 0.0, 0.0, 0.0};
  for (std::size_t i = 0; i < 3; ++i)
  {
    for (std::size_t d = 0; d < 3; ++d) value[i + 1] -= gradient[d] * dimensions[d] * field.dual[d][i];
  }
  constexpr double twoOverSqrtPi = 1.1283791670955125739;
  for (std::size_t i = 0; i < host.charges.size(); ++i)
  {
    Vec r{position[0] - host.xyz[3 * i], position[1] - host.xyz[3 * i + 1], position[2] - host.xyz[3 * i + 2]};
    const Vec shifts{std::nearbyint(dot(r, field.dual[0])), std::nearbyint(dot(r, field.dual[1])),
                     std::nearbyint(dot(r, field.dual[2]))};
    for (std::size_t d = 0; d < 3; ++d)
    {
      for (std::size_t j = 0; j < 3; ++j) r[j] -= shifts[d] * field.lattice[d][j];
    }
    const double r2 = dot(r, r);
    if (r2 >= field.cutOffSquared) continue;
    if (r2 == 0.0) throw std::domain_error("MBX host-field probe coincides with a framework charge");
    const double distance = std::sqrt(r2), a = field.alpha * distance;
    const double g = std::erfc(a) / distance;
    const double coefficient = host.charges[i] * (g + twoOverSqrtPi * field.alpha * std::exp(-a * a)) / r2;
    value[0] += host.charges[i] * g;
    for (std::size_t d = 0; d < 3; ++d) value[d + 1] += coefficient * r[d];
  }
  return value;
}

void ensureHostField(MBXEngine& engine)
{
  Raspa27Scope p27_detail("framework_field_setup");
  if (!engine.hostField.built)
  {
    buildHostField(engine);
    ++engine.statistics.fieldBuilds;
  }
}

/// Gives the electrostatic sites of 'mbx' (the virtual ones included) the potential and field of the host.
void applyHostField(MBXEngine& engine, bblock::System& mbx, bool reuseSiteFields, bool& systemAtFault,
                    std::vector<double>* externalField)
{
  Raspa27Scope p27_detail("framework_site_fields_CPU");
  systemAtFault = false;  // the mesh and its samples are made without changing 'mbx'
  ensureHostField(engine);
  // SetPBC placed the virtual sites (the M site of MB-pol among them); GetXyz returns every electrostatic site in
  // the order the setter of the external field expects.
  const std::vector<double> xyz = mbx.GetXyz();
  const auto byKey = [](const MBXEngine::SiteField& a, const MBXEngine::SiteField& b) { return a.key < b.key; };
  std::vector<MBXEngine::SiteField> nextSites;
  if (reuseSiteFields) nextSites.reserve(xyz.size() / 3);
  std::vector<double> phi(xyz.size() / 3), field(xyz.size());
  for (std::size_t i = 0; i < phi.size(); ++i)
  {
    const Vec position{xyz[3 * i], xyz[3 * i + 1], xyz[3 * i + 2]};
    // The host potential and field depend only on the position of the site for this host and mesh: the exact
    // bits of the coordinates are the key, whatever the order of the monomers and the fate of the trial.
    const MBXEngine::SiteField probe{std::bit_cast<std::array<std::uint64_t, 3>>(position), {}};
    auto previous = engine.siteFields.end();
    if (reuseSiteFields) previous = std::lower_bound(engine.siteFields.begin(), engine.siteFields.end(), probe, byKey);
    std::array<double, 4> values;
    if (previous != engine.siteFields.end() && previous->key == probe.key)
    {
      values = previous->values;
      ++engine.statistics.siteHits;
    }
    else
    {
      values = sampleHostField(engine.hostField, engine.host, position);
      ++engine.statistics.siteEvaluations;
    }
    if (reuseSiteFields) nextSites.push_back({probe.key, values});
    phi[i] = values[0];
    std::copy_n(values.begin() + 1, 3, field.begin() + static_cast<std::ptrdiff_t>(3 * i));
  }
  systemAtFault = true;
  if (externalField) *externalField = field;
  mbx.SetExternalElectrostaticPotentialAndFieldInSites(std::move(phi), std::move(field));
  // a rejected trial can supply the same positions again: the sites of the latest evaluation are kept
  std::sort(nextSites.begin(), nextSites.end(), byKey);
  engine.siteFields = std::move(nextSites);
  ++engine.statistics.fieldCalls;
}

bool gpuFrameworkRequested([[maybe_unused]] const MBXEngine::Options& options)
{
#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
  if (options.hostField && options.gpuPME)
  {
    const char* host = std::getenv("MBX_GPU_FRAMEWORK_FIELD");
    const char* guest = std::getenv("MBX_GPU_ELECTROSTATICS");
    return host && std::string_view(host) == "1" && guest && std::string_view(guest) == "1";
  }
#endif
  return false;
}

#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
bool evaluateWithGPUFramework(MBXEngine& engine, Slot& slot, bool reuseSites, bool& systemAtFault)
{
  if (engine.facts.splineOrder != 6 || slot.runs.size() != 1) return false;
  const auto& run = slot.runs.front();
  const auto model = raspa_mbx::modelTraits(run.monomer);
  if (run.siteNames.size() != model.atoms) return false;
  const auto caps = raspa_mbx::electrostaticsCapabilities(model, run.numberOfMolecules, true);
  if (!caps.carbonDioxide())
  {
#ifdef MBX_HAS_RASPA_GPU_WATER_FRAMEWORK
    if (!caps.frameworkWater || !&mbx_full_water_framework) return false;
#else
    return false;
#endif
  }
  // (the companion is imported weakly: one that is absent, or older than these functions, has no address for them)
  if (!&mbx_gpu_framework_field_create || !&mbx_gpu_framework_field_set_site_reuse ||
      !&mbx_gpu_framework_field_destroy)
    return false;

  systemAtFault = false;
  ensureHostField(engine);
  if (!engine.deviceField)
  {
    const auto& field = engine.hostField;
    constexpr auto limit = static_cast<std::size_t>(std::numeric_limits<int>::max() - 128);
    if (field.mesh.size() > limit || engine.host.charges.size() > limit ||
        std::ranges::min(field.dimensions) < field.splineOrder)
      return false;
    std::array<double, 9> dual{};
    for (std::size_t d = 0; d < 3; ++d) std::copy_n(field.dual[d].begin(), 3, dual.begin() + 3 * d);
    auto device = std::make_unique<MBXEngine::DeviceField>();
    device->handle.reset(mbx_gpu_framework_field_create(
        field.dimensions.data(), engine.host.cell.data(), dual.data(), field.mesh.data(), engine.host.charges.size(),
        engine.host.xyz.data(), engine.host.charges.data(), field.alpha, field.splineOrder, field.cutOffSquared));
    if (!device->handle) return false;
    engine.deviceField = std::move(device);
  }
  systemAtFault = true;
  auto* handle = engine.deviceField->handle.get();
  mbx_gpu_framework_field_set_site_reuse(handle, reuseSites);
  return raspa_mbx_try_cuda_framework_electrostatics(&slot.system, handle);
}
#endif

/// The MBX system for 'configuration', at its positions and in the cell of the engine: the kept one of the same
/// molecules, or a new one in the place of the one unused the longest.
std::size_t numberOfAtomsOf(const MBXEngine::Configuration& configuration)
{
  std::size_t numberOfAtoms = 0;
  for (const MBXEngine::Run& run : configuration.runs) numberOfAtoms += run.numberOfMolecules * run.siteNames.size();
  return numberOfAtoms;
}

/// Three coordinates per atom of the runs. Asked before a system is taken: what 'acquire' throws is then about the
/// system it put first, which the caller drops (this one dropped a system that had nothing to do with it).
void requireCoordinates(const MBXEngine::Configuration& configuration)
{
  const std::size_t numberOfAtoms = numberOfAtomsOf(configuration);
  if (3 * numberOfAtoms != configuration.xyz.size())
  {
    throw std::runtime_error(
        std::format("[MBX]: {} coordinates for {} atoms", configuration.xyz.size(), numberOfAtoms));
  }
  // The meshes of the host and of the CUDA extension are indexed with the coordinates: one that is not a number
  // indexed outside them.
  if (!std::ranges::all_of(configuration.xyz, isFiniteDouble))
  {
    throw std::domain_error("[MBX]: a coordinate of the molecules is not a finite number");
  }
}

Slot& acquire(MBXEngine& engine, const MBXEngine::Configuration& configuration, Slot::HostMode hostMode,
              bool withoutInduction)
{
  Raspa27Scope p27_detail("assemble_MBX_system");
  const std::size_t numberOfAtoms = numberOfAtomsOf(configuration);

  auto slot = std::ranges::find_if(engine.slots,
                                   [&](const Slot& candidate)
                                   {
                                     return candidate.hostMode == hostMode &&
                                            candidate.withoutInduction == withoutInduction &&
                                            candidate.runs == configuration.runs;
                                   });
  if (slot != engine.slots.end())
  {
    engine.slots.splice(engine.slots.begin(), engine.slots, slot);
    slot->system.SetRealXyz(configuration.xyz);
    ++engine.statistics.reuses;
  }
  else
  {
    if (engine.slots.size() >= maximumNumberOfSlots) engine.slots.pop_back();
    slot = engine.slots.emplace(engine.slots.begin());
    slot->runs = configuration.runs;
    slot->hostMode = hostMode;
    slot->withoutInduction = withoutInduction;
    int tag = 1;
    auto coordinates = configuration.xyz.begin();
    for (const MBXEngine::Run& run : configuration.runs)
    {
      const std::ptrdiff_t size = static_cast<std::ptrdiff_t>(3 * run.siteNames.size());
      for (std::size_t molecule = 0; molecule < run.numberOfMolecules; ++molecule)
      {
        slot->system.AddMonomer(std::vector<double>(coordinates, coordinates + size), run.siteNames, run.monomer, 1,
                                tag);
        tag += static_cast<int>(run.siteNames.size());
        coordinates += size;
      }
    }
    slot->system.SetUpFromJson(engine.settings);
    if (hostMode == Slot::HostMode::ClusterGPUWaterTrimer || hostMode == Slot::HostMode::PeriodicGPUWaterTrimer)
    {
      const auto params = slot->system.GetJsonConfig().at("MBX");
      // (monomers of the force-field terms, "ff_mons", are not those of the built-in model)
      if (std::strcmp(MBX_VERSION, "1.4.0") != 0 || !slot->system.Get3bIgnorePoly().empty() ||
          !slot->system.GetFFMons().empty() || params.at("monomers_file") != "" ||
          params.at("nonbonded_file") != "" || params.at("connectivity_file") != "")
        throw std::invalid_argument(
            "CUDA water-trimer minimization requires the built-in MB-pol model with 3B enabled");
      slot->system.Add3bIgnorePoly("h2o", "h2o", "h2o");
    }
    if (withoutInduction)
    {
      // The permanent term does not depend on the induced dipoles. The iterative solver leaves before its first
      // dipole-field transform at this tolerance, with the dipoles of its first step: a fixed fraction of the
      // polarizability times the field of the permanent charges ('firstStepOfTheDipoles').
      slot->system.SetDipoleMethod("iter");
      slot->system.SetDipoleTol(1.e60);
    }
    ++engine.statistics.rebuilds;
  }

  if (slot->environment != engine.environment && hostMode == Slot::HostMode::Charges)
  {
    setHostCharges(slot->system, engine.host, numberOfAtoms + 1);
  }
  if (slot->environment != engine.environment)
  {
    slot->waterClusters = {};
    slot->waterTrimers = {};
    slot->monomerLedger = {};
    slot->localWaterEligible = false;
  }
  slot->environment = engine.environment;
  // also places the virtual sites of the new positions
  const bool isolated = hostMode == Slot::HostMode::Cluster || hostMode == Slot::HostMode::ClusterGPUWaterTrimer;
  slot->system.SetPBC(isolated ? std::vector<double>{} : boxOf(engine.host));
  return *slot;
}

struct FrameworkRequest
{
  bool reuseSites;
  bool& systemAtFault;
  std::vector<double>* externalField;
};

// Full CUDA electrostatics bypasses MBX's native dipole arrays. Install an
// optional output only for this call and restore the previous thread-local target.
struct FieldSplitScope
{
  double values[2]{std::numeric_limits<double>::quiet_NaN(), 0.0};
  using Exchange = double* (*)(double*) noexcept;
  Exchange exchange{};
  double* previous{};
  bool cpuDipolesSafe{true};

  explicit FieldSplitScope([[maybe_unused]] bool requested, [[maybe_unused]] bool mayUseCUDA)
  {
#if defined(BUILD_MBX_GPU_PME) && defined(MBX_HAS_RASPA_MC_ELECTROSTATICS)
    if (!requested || !mayUseCUDA) return;
    cpuDipolesSafe = false;
#if defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
    if (mbx_gpu_co2_exchange_field_split)
    {
      exchange = mbx_gpu_co2_exchange_field_split;
      previous = exchange(values);
      cpuDipolesSafe = true;  // A full CO2 solve now always reports its own scalar.
    }
#endif
#endif
  }
  FieldSplitScope(const FieldSplitScope&) = delete;
  FieldSplitScope& operator=(const FieldSplitScope&) = delete;
  ~FieldSplitScope()
  {
    if (exchange) exchange(previous);
  }
};

/// The terms of the system of 'slot'; MBX starts every term from zeroed gradients and virial, so these are added
/// up here term by term.
MBXEngine::Terms evaluate(MBXEngine& engine, Slot& slot, double bareHostEnergy, std::span<double> gradients,
                          std::array<double, 9>* virial, std::optional<double> referencePermanent = {},
                          [[maybe_unused]] const FrameworkRequest* framework = nullptr, bool includeOneBody = false)
{
  Raspa27Scope p27_evaluate_terms("evaluate_terms");
  bblock::System& mbx = slot.system;
  // a kept system answers as a new one: no dipoles of an earlier configuration enter the induction
  mbx.ResetDipoleHistory();
  const bool withGradients = !gradients.empty();
  const auto collectDerivatives = [&]()
  {
    const std::vector<double> termGradients = mbx.GetRealGrads();
    if (termGradients.size() != gradients.size())
    {
      throw std::runtime_error("[MBX]: the gradients are not those of the atoms of the molecules");
    }
    for (std::size_t k = 0; k < gradients.size(); ++k) gradients[k] += termGradients[k];
    if (virial)
    {
      const std::vector<double> termVirial = mbx.GetVirial();
      for (std::size_t k = 0; k < 9; ++k) (*virial)[k] += termVirial[k];
    }
  };
  const auto term = [&](std::size_t timer, auto&& function) -> double
  {
    const std::chrono::steady_clock::time_point begin = std::chrono::steady_clock::now();
    constexpr const char* names[] = {"two_body", "three_body", "four_body", "dispersion", "electrostatics"};
    Raspa27Scope p27_term(names[timer]);
    const double energy = function();
    engine.statistics.seconds[timer] += std::chrono::duration<double>(std::chrono::steady_clock::now() - begin).count();
    if (withGradients) collectDerivatives();
    return energy;
  };

  MBXEngine::Terms terms{};
  const bool useLocalMonomer = !withGradients && slot.localMonomerEnergy && engine.facts.builtInDatabase &&
                               slot.runs.size() == 1 && slot.runs.front().siteNames.size() == 3 &&
                               raspa_mbx::modelTraits(slot.runs.front().monomer).known() &&
                               raspa_mbx::MonomerLedger::supported(mbx);
  {
    Raspa27Scope p27_1b("one_body");
    terms[MBXEngine::OneBody] = useLocalMonomer ? slot.monomerLedger.evaluate(mbx, slot.runs.front().monomer)
                                                : mbx.OneBodyEnergy(withGradients && includeOneBody);
    if (withGradients && includeOneBody) collectDerivatives();
  }
  const bool localWater = !withGradients && slot.localWaterEligible;
  const auto clusterTerm = [&](std::size_t order)
  {
    if (!withGradients && order == 2 && slot.usePairCache)
    {
      auto& cache = *engine.acceptedPairs;
      const auto prevupdates = cache.updates;
      const auto prevrebuilds = cache.rebuilds;
      const auto prevoldPairsReused = cache.oldPairsReused;
      const auto prevnewPairsEvaluated = cache.newPairsEvaluated;
      const auto prevgpuUpdates = cache.gpuUpdates;
      const auto prevgpuRebuilds = cache.gpuRebuilds;
      const auto prevfallbacks = cache.fallbacks;
      const auto prevretained = cache.retainedFront();
      const auto prevrestored = cache.restoredSlots();
      const double energy =
          cache.evaluate(mbx, slot.pairModel, slot.gpuPairCache, slot.dimerModelCutoff, slot.dimerLinearSearch,
                         slot.gpuDimerList, slot.gpuIncrementalDimerSum, slot.dimerSkipHostPairRecords,
                         slot.gpuCompactDimerList, slot.gpuFusedDimerRows, slot.retainedXYZ, slot.candidateXYZ);
      engine.statistics.pairUpdates += cache.updates - prevupdates;
      engine.statistics.pairRebuilds += cache.rebuilds - prevrebuilds;
      engine.statistics.pairOldPairsReused += cache.oldPairsReused - prevoldPairsReused;
      engine.statistics.pairNewPairsEvaluated += cache.newPairsEvaluated - prevnewPairsEvaluated;
      engine.statistics.pairGpuUpdates += cache.gpuUpdates - prevgpuUpdates;
      engine.statistics.pairGpuRebuilds += cache.gpuRebuilds - prevgpuRebuilds;
      engine.statistics.pairFallbacks += cache.fallbacks - prevfallbacks;
      engine.statistics.pairRetainedFront += cache.retainedFront() - prevretained;
      engine.statistics.pairRestoredSlots += cache.restoredSlots() - prevrestored;
      return energy;
    }
    if (!withGradients && order == 3 && slot.useWaterTrimers)
    {
      auto& trimers = engine.host.charges.empty() ? slot.waterTrimers : engine.acceptedPairs->adsorptionTrimers;
      const auto oldCount = trimers.oldTermsReused;
      const auto newCount = trimers.newTermsEvaluated;
      const auto energy =
          trimers.evaluate(mbx, engine.statistics.waterTrimerUpdates, engine.statistics.waterTrimerRebuilds,
                           slot.gpuWaterTrimers, slot.waterTrimerIncidentList, slot.gpuWaterTrimerParallelPIP,
                           slot.residentWater, slot.retainedXYZ, slot.candidateXYZ);
      engine.statistics.waterTrimerOldTerms += trimers.oldTermsReused - oldCount;
      engine.statistics.waterTrimerNewTerms += trimers.newTermsEvaluated - newCount;
      return energy;
    }
    if (!withGradients && order == 3 && slot.omitCO2Trimer) return 0.0;
    if (!withGradients && order == 3 && slot.useGPUCO2Trimers)
      return engine.co2Clusters->evaluate(mbx, order, engine.statistics.co2ClusterUpdates,
                                          engine.statistics.co2ClusterRebuilds, true);
    if (!withGradients && slot.useCO2Clusters)
      return engine.co2Clusters->evaluate(mbx, order, engine.statistics.co2ClusterUpdates,
                                          engine.statistics.co2ClusterRebuilds);
    if (localWater)
    {
      raspa_water_clusters::GPURebuildCounters gpuRebuild{engine.statistics.waterGPURebuilds,
                                                          engine.statistics.waterGPURebuildDimers};
      return slot.waterClusters[order - 2].evaluate(mbx, order, engine.statistics.waterClusterUpdates,
                                                    engine.statistics.waterClusterRebuilds, slot.gpuWaterTwoBody,
                                                    slot.gpuWaterTwoBodyRebuilds ? &gpuRebuild : nullptr);
    }
    if (!withGradients && (slot.genericLocalClusters || slot.generatedPIPs))
    {
      const auto index = order - 2;
      auto& stats = engine.statistics;
      return engine.acceptedPairs->generic[index].evaluate(
          mbx, order, slot.generatedPIPs, slot.genericLocalClusters, stats.genericReused[index],
          stats.genericEvaluated[index], stats.genericFallbacks[index], stats.genericGenerated[index]);
    }
    return order == 2 ? mbx.TwoBodyEnergy(withGradients) : mbx.ThreeBodyEnergy(withGradients);
  };
  const auto runComponent = [&](unsigned component)
  {
    switch (component)
    {
      case 0:
      {
        terms[MBXEngine::TwoBody] = term(0, [&] { return clusterTerm(2); });
        break;
      }
      case 1:
      {
        terms[MBXEngine::ThreeBody] = term(1, [&] { return clusterTerm(3); });
        break;
      }
      case 2:
      {
        terms[MBXEngine::FourBody] = term(2,
                                          [&]
                                          {
                                            if (useLocalMonomer && raspa_mbx::MonomerLedger::fourBodyDisabled(mbx))
                                              return 0.0;
                                            return mbx.FourBodyEnergy(withGradients);
                                          });
        // An MBX that mbx/gpu-pme prepared has entry points for the energy alone: the reciprocal dispersion that
        // keeps its transforms (the default; MBX_DISPERSION_ENERGY_ONLY=0 for the one of MBX) and the electrostatics of
        // the CUDA extension (MBX_GPU_ELECTROSTATICS=1). Both fall back to the calculation of MBX itself, which the
        // gradients always use.
        break;
      }
      case 3:
      {
        terms[MBXEngine::Dispersion] =
            term(3,
                 [&]
                 {
#ifdef MBX_HAS_RASPA_MC_DISPERSION
                   if (!withGradients)
                   {
#ifdef MBX_HAS_RASPA_LOCAL_DISPERSION
                     struct Restore
                     {
                       int mode, profile, reciprocal;
                       ~Restore()
                       {
                         raspa_mbx_set_local_real_dispersion(mode);
                         raspa_mbx_set_dispersion_profile(profile);
                         raspa_mbx_set_gpu_reciprocal_dispersion(reciprocal);
                       }
                     } restore{raspa_mbx_set_local_real_dispersion(slot.dispersionMode),
                               raspa_mbx_set_dispersion_profile(slot.profileDispersion),
                               raspa_mbx_set_gpu_reciprocal_dispersion(slot.gpuReciprocalDispersion)};
#endif
                     return raspa_mbx_mc_dispersion(&mbx);
                   }
#endif
                   return mbx.Dispersion(withGradients);
                 });
        break;
      }
      case 4:
      {
        term(4,
             [&]
             {
#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
               if (framework)
               {
                 if (evaluateWithGPUFramework(engine, slot, framework->reuseSites, framework->systemAtFault))
                 {
                   ++engine.statistics.gpuFrameworkCalls;
                   ++engine.statistics.fieldCalls;
                   return mbx.GetPermanentElectrostaticEnergy() + mbx.GetInducedElectrostaticEnergy();
                 }
                 // The scoped probe stopped before MBX could use a missing or out-of-date CPU field.
                 ++engine.statistics.gpuFrameworkFallbacks;
                 applyHostField(engine, mbx, framework->reuseSites, framework->systemAtFault, framework->externalField);
               }
#endif
#if defined(BUILD_MBX_GPU_PME) && defined(MBX_HAS_RASPA_MC_ELECTROSTATICS)
               if (!withGradients && !slot.genericElectrostatics) return raspa_mbx_mc_electrostatics(&mbx);
#endif
               return mbx.Electrostatics(withGradients);
             });
        break;
      }
    }
  };
  // The CO2 route uses the same GPU dimer and dispersion result records as water.
  // Batch only when 4B returns zero without entering native MBX and 3B is either omitted or
  // summed by the device-resident CO2 trimer ledger, which returns through the same record.
  const bool deviceCO2Trimers = slot.useGPUCO2Trimers && raspa_co2_clusters::gpuCO2TrimerStateAvailable();
  const bool packShortRange =
      slot.gpuPackedTermResults && !withGradients && slot.gpuPairCache &&
      (slot.dispersionMode == 3 || slot.dispersionMode == 5) && slot.gpuReciprocalDispersion &&
      ((slot.pairModel == raspa_pair_pip::Model::Water && slot.gpuWaterTrimers) ||
       ((slot.pairModel == raspa_pair_pip::Model::CO2CM590 || slot.pairModel == raspa_pair_pip::Model::CO2) &&
        slot.usePairCache && (slot.omitCO2Trimer || deviceCO2Trimers) && !slot.useWaterTrimers && useLocalMonomer &&
        raspa_mbx::MonomerLedger::fourBodyDisabled(mbx)));
  // An omitted policy retains the original packed scheduler. A scalar CO2 trimer ledger must
  // finish before entering the deferred-result callback. In this case only dispersion overlaps
  // electrostatics. An explicit false joins all short-range tasks before the electrostatic call.
  const bool overlapTerms = !referencePermanent && !withGradients &&
                            (slot.overlapPolicySpecified ? slot.overlapNonElectrostatics : packShortRange);
  if (packShortRange || overlapTerms)
  {
    if (!raspa_run_packed_terms) throw std::runtime_error("Packed MBX results require the matching CUDA companion");
    const unsigned totalSteps = overlapTerms ? 5u : 4u;
    const unsigned firstStep = packShortRange ? 0u : 3u;
    for (unsigned i = 0; i < firstStep; ++i) runComponent(i);
    struct Steps
    {
      decltype(runComponent)& compute;
      MBXEngine& engine;
      unsigned limit = 4;
      unsigned next = 0;
      double elapsed = 0;
    } steps{runComponent, engine, totalSteps, firstStep};
    struct GraphScope
    {
      int previous = 0;
      bool enabled;
      explicit GraphScope(bool on) : enabled(on)
      {
        if (!enabled) return;
        if (!raspa_water_evaluation_graph) throw std::runtime_error("Missing water evaluation graph companion");
        previous = raspa_water_evaluation_graph(1);
      }
      ~GraphScope()
      {
        if (enabled) raspa_water_evaluation_graph(previous);
      }
    } graphScope(slot.evaluationGraph && packShortRange);
    ++engine.statistics.packedTermCalls;
    raspa_run_packed_terms(
        [](void* raw)
        {
          auto& steps = *static_cast<Steps*>(raw);
          while (steps.next < steps.limit)
          {
            const auto component = steps.next++;
            const auto before = steps.elapsed;
            const auto start = std::chrono::steady_clock::now();
            steps.compute(component);
            const double nested = steps.elapsed - before;
            steps.engine.statistics.seconds[component] -= nested;
            steps.elapsed = before + std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
          }
        },
        &steps);
  }
  else
  {
    for (unsigned i = 0; i < 4; ++i) runComponent(i);
  }
  if (referencePermanent)
  {
    if (withGradients) throw std::logic_error("The guest Ewald block reference is energy only");
    terms[MBXEngine::PermanentElectrostatics] = *referencePermanent;
    if (!std::ranges::all_of(terms, isFiniteDouble))
      throw std::runtime_error("[MBX]: nonfinite guest Ewald block reference");
    return terms;
  }
  // Buckingham and Lennard-Jones are neither evaluated nor included: RASPA supplies the van der Waals energy
  // with the framework, MBX the many-body energy of the molecules.
  // (MBX reports -1/2 mu E for its first-step dipoles mu = 0.8 a E without mutual induction)
  double firstStep = slot.withoutInduction ? firstStepOfTheDipoles : 1.0;
  if (withGradients && slot.withoutInduction)
  {
    // The derivatives of the direct polarization, -1/2 sum a E^2: those of the charges on each other and on the
    // dipoles a E, without those of the dipoles on each other, which belong to dipoles that solve the dipole
    // equations. The prepared MBX leaves these out on request (its DIRECT_ONLY), for the first-step dipoles
    // scaled to a E: one evaluation, and no iterations.
#ifdef RASPA_MBX_DIPOLE_SCALE
    struct DirectOnly
    {
      // (the reciprocal virial of this energy takes MBX two more reciprocal sums: only when it is asked for)
      explicit DirectOnly(bool withVirial)
      {
        *raspa_mbx_dipole_scale() = 1.0 / firstStepOfTheDipoles;
        *raspa_mbx_direct_only() = withVirial ? 1 : 2;
      }
      ~DirectOnly()
      {
        *raspa_mbx_dipole_scale() = 1.0;
        *raspa_mbx_direct_only() = 0;
      }
    } directOnly(virial != nullptr);
    term(4, [&] { return mbx.Electrostatics(true); });
    // (the dipoles were a E themselves: the induced energy is the direct polarization)
    firstStep = 1.0;
#else
    throw std::runtime_error("[MBX]: direct polarization gradients require MBX prepared by RASPA");
#endif
  }
  else if (!overlapTerms)
  {
    runComponent(4);
  }
  terms[MBXEngine::PermanentElectrostatics] = mbx.GetPermanentElectrostaticEnergy();
  switch (slot.hostMode)
  {
    case Slot::HostMode::Field:
      terms[MBXEngine::PermanentElectrostatics] += mbx.GetPermanentElectrostaticEnergyExternalFieldContribution();
      break;
    case Slot::HostMode::Charges:
      terms[MBXEngine::PermanentElectrostatics] -= bareHostEnergy;
      break;
    case Slot::HostMode::PeriodicGPUWaterTrimer:
    case Slot::HostMode::ClusterGPUWaterTrimer:
    case Slot::HostMode::Cluster:
    case Slot::HostMode::None:
      break;
  }
  // Without mutual induction the term is the direct polarization, -1/2 sum_i a_i E_i^2 for the field E of the
  // permanent charges: MBX reports -1/2 mu E for its first-step dipoles mu = 0.8 a E.
  terms[MBXEngine::InducedElectrostatics] = mbx.GetInducedElectrostaticEnergy() / firstStep;
  // Dipoles that did not converge give an energy that is not a number. It is refused here, before it is
  // remembered or reaches an acceptance rule: this unit is built with the flags of RASPA, under which a comparison
  // does not see such a value (isFiniteDouble asks its bits).
  if (!std::ranges::all_of(terms, isFiniteDouble) || !std::ranges::all_of(gradients, isFiniteDouble) ||
      (virial && !std::ranges::all_of(*virial, isFiniteDouble)))
    throw std::runtime_error("[MBX]: the energy, gradients or virial of MBX are not finite");
  return terms;
}

/// The energy and virial of the host charges without any molecule.
std::array<double, 10> evaluateBareHost(const std::string& settings, const MBXEngine::Host& host, bool withVirial)
{
  std::array<double, 10> result{};
  if (host.charges.empty()) return result;
  bblock::System bare;
  bare.SetUpFromJson(settings);
  setHostCharges(bare, host, 1);
  bare.SetPBC(boxOf(host));
  bare.Electrostatics(withVirial);
  result[0] = bare.GetPermanentElectrostaticEnergy();
  if (withVirial)
  {
    const std::vector<double> virial = bare.GetVirial();
    std::copy_n(virial.begin(), 9, result.begin() + 1);
  }
  return result;
}
}  // namespace

bool MBXEngine::available() noexcept { return true; }

bool MBXEngine::supportsConditionalWaterGraph() noexcept
{
#if defined(BUILD_MBX_GPU_PME)
  return waterPathCapabilities && (waterPathCapabilities() & WaterConditionalGraph) != 0;
#else
  return false;
#endif
}

bool MBXEngine::supportsReciprocalDispersion() noexcept
{
#if defined(BUILD_MBX_GPU_PME) && defined(MBX_HAS_RASPA_LOCAL_DISPERSION) && defined(MBX_HAS_RASPA_MC_DISPERSION)
  const char* enabled = std::getenv("MBX_DISPERSION_ENERGY_ONLY");
  return (!enabled || std::strcmp(enabled, "0") != 0) && raspa_reciprocal_create && raspa_reciprocal_base &&
         raspa_reciprocal_delta && raspa_reciprocal_destroy && raspa_reciprocal_invalidate_pairs;
#else
  return false;
#endif
}

bool MBXEngine::supportsGPUDispersionBase() noexcept
{
#if defined(BUILD_MBX_GPU_PME) && defined(MBX_HAS_RASPA_LOCAL_DISPERSION)
  return raspa_mbx_gpu_dispersion_base_available && raspa_mbx_gpu_dispersion_base_available() != 0;
#else
  return false;
#endif
}

bool MBXEngine::supportsWaterDispersionBase([[maybe_unused]] const std::string& settings,
                                            [[maybe_unused]] const Host& host) noexcept
{
  if (!supportsGPUDispersionBase() || !host.charges.empty()) return false;
#if defined(BUILD_MBX_GPU_PME) && defined(MBX_HAS_RASPA_LOCAL_DISPERSION)
  try
  {
    bblock::System probe;
    probe.SetUpFromJson(settings);
    const auto config = probe.GetJsonConfig().at("MBX");
    if (config.at("monomers_file") != "" || config.at("nonbonded_file") != "" || config.at("connectivity_file") != "")
      return false;
    const double cutoff = probe.GetRealspaceCutoff();
    if (!(cutoff > 0.0 && hostFieldSupports(host.cell, cutoff))) return false;
    probe.SetPBC(boxOf(host));
    return raspa_water_clusters::supported(probe);
  }
  catch (const std::exception&)
  {
    return false;
  }
#else
  return false;
#endif
}

bool MBXEngine::supportsClusterDefault([[maybe_unused]] const std::string& settings, [[maybe_unused]] const Host& host,
                                       [[maybe_unused]] bool framework, [[maybe_unused]] bool nativeCG,
                                       [[maybe_unused]] bool frameworkWater, [[maybe_unused]] bool bulkCO2)
{
#if defined(BUILD_MBX_GPU_PME) && defined(MBX_HAS_RASPA_MC_ELECTROSTATICS) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
  const char* full = std::getenv("MBX_GPU_ELECTROSTATICS");
  if (!full || std::string_view(full) != "1") return false;
  if (bulkCO2 && (framework || !host.charges.empty() || !setCO2BulkElectrostatics)) return false;
  if (frameworkWater)
  {
#ifdef MBX_HAS_RASPA_GPU_WATER_FRAMEWORK
    if (!framework || nativeCG || !&mbx_full_water_framework) return false;
#else
    return false;
#endif
  }
  if (framework &&
      (host.charges.empty() || (!frameworkWater && !gpuFrameworkRequested(Options{.hostField = true, .gpuPME = true}))))
    return false;
  try
  {
    bblock::System probe;
    probe.SetUpFromJson(settings);
    const auto config = probe.GetJsonConfig().at("MBX");
    if (config.at("monomers_file") != "" || config.at("nonbonded_file") != "" || config.at("connectivity_file") != "" ||
        !config.at("grid_fftdim_elec").empty() || probe.GetDipoleMethod() != "cg")
      return false;
    double alpha, density;
    std::size_t order;
    probe.GetEwaldParamsElectrostatics(alpha, density, order);
    const double cutoff = probe.GetRealspaceCutoff();
    if (!(alpha > 0.0 && density > 0.0 && order == 6 && cutoff > 3.0 && hostFieldSupports(host.cell, cutoff)))
      return false;
    probe.SetPBC(boxOf(host));
    // The adsorption and CO2 solvers have triclinic implementations. The legacy
    // bulk-water CUDA path still requires orthorhombic lattice vectors.
    if (!framework && !bulkCO2 && !raspa_water_clusters::diagonalCell(probe.GetBox())) return false;
    if (nativeCG)
      return (framework || bulkCO2) && setNativeCO2CG && raspa_co2_clusters::supported(probe, "co2cm590", false);
    if ((framework && !frameworkWater) || bulkCO2)
    {
      // The Auto probe checks only active terms. The evaluation still validates
      // the dimer and skips the excluded CO2 polynomial via omitCO2Trimer.
      const bool omitTrimer = raspa_co2_clusters::ignoredHomogeneousTerm(probe.Get3bIgnorePoly(), 3, "co2");
      return raspa_co2_clusters::supported(probe, "co2", !omitTrimer);
    }
    return raspa_water_clusters::supported(probe);
  }
  catch (const std::exception&)
  {
    // This optional probe has no molecules. The ordinary MBX calculation owns validation of the real system.
    return false;
  }
#else
  return false;
#endif
}

bool MBXEngine::gradientsWithoutMutualInduction() noexcept
{
#ifdef RASPA_MBX_DIPOLE_SCALE
  return true;
#else
  return false;
#endif
}

void MBXEngine::requireGPUPME()
{
#ifdef BUILD_MBX_GPU_PME
#ifdef MBX_GPU_PME_ABI_VERSION
  constexpr int expectedVersion = MBX_GPU_PME_ABI_VERSION;
#else
  constexpr int expectedVersion = 1;
#endif
  if (mbx_gpu_pme_hook_version() != expectedVersion) throw std::runtime_error("Incompatible MBX CUDA PME extension");
  mbx_gpu_pme_require_device();
#else
  throw std::runtime_error("MBXUseGPUPME requires RASPA built with -DBUILD_MBX_GPU_PME=ON");
#endif
}

#ifdef RASPA_MBX_DEVICE_ELECTROSTATICS
extern "C" void raspa_mbx_device_request_cuda() noexcept;
#endif
void MBXEngine::requestCUDADevice() noexcept
{
#ifdef RASPA_MBX_DEVICE_ELECTROSTATICS
  raspa_mbx_device_request_cuda();
#endif
}

namespace
{
// MB-pol's fourth site lies on the HOH bisector. MBX verifies this construction for the configured rigid template.
// The hydrogens are taken at their image nearest to the oxygen, as MBX makes its molecules whole: the bisector of a
// molecule that is split over a face of the cell is not that of its three stored positions. ('cell' has the three
// lattice vectors one after the other. The molecules of RASPA are whole, and their coordinates are used as they are.)
std::vector<double> electrostaticSites(std::span<const double> real, bool water, const std::array<double, 9>& cell)
{
  if (real.size() % 9 != 0) throw std::logic_error("Incomplete rigid guest molecule");
  if (!water) return {real.begin(), real.end()};
  constexpr double gamma = 0.426706882;
  const std::array<double, 9> inverse = MBXGuestEwald::detail::Cell(cell).inverse;
  std::vector<double> sites;
  sites.reserve(real.size() / 9 * 12);
  for (std::size_t i = 0; i < real.size(); i += 9)
  {
    std::array<double, 9> whole;
    std::copy_n(real.begin() + i, 9, whole.begin());
    for (std::size_t h = 3; h < 9; h += 3)
    {
      const double x = whole[h] - whole[0], y = whole[h + 1] - whole[1], z = whole[h + 2] - whole[2];
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        const double images = std::floor(inverse[axis] * x + inverse[axis + 3] * y + inverse[axis + 6] * z + 0.5);
        if (images == 0.0) continue;
        for (std::size_t k = 0; k < 3; ++k) whole[h + k] -= images * cell[3 * axis + k];
      }
    }
    sites.insert(sites.end(), whole.begin(), whole.end());
    for (std::size_t j = 0; j < 3; ++j)
      sites.push_back((1.0 - gamma) * whole[j] + (0.5 * gamma) * (whole[j + 3] + whole[j + 6]));
  }
  return sites;
}

double guestHostEnergy(const MBXEngine& engine, std::span<const double> sites)
{
  if (engine.host.charges.empty()) return 0.0;
  const auto& parameters = engine.guestReference->sites;
  double potential{};
  for (std::size_t i = 0; i < sites.size(); i += 3)
  {
    const Vec r{sites[i], sites[i + 1], sites[i + 2]};
    potential += parameters[(i / 3) % parameters.size()].charge * sampleHostField(engine.hostField, engine.host, r)[0];
  }
  return MBXGuestEwald::coulomb * potential;
}
}  // namespace

std::string MBXEngine::prepareGuestEwald(const std::string& settings, const Host& host, const Configuration& molecule,
                                         bool gpu)
{
  synchronize(*this, settings, host, gpu);
  readFacts(*this);
  if (!facts.builtInDatabase) return "MBX uses an external parameter file";
  if (!facts.automaticMesh) return "the MBX electrostatic grid is fixed";
  if (!(facts.alpha > 0.0 && facts.meshDensity > 0.0 && facts.splineOrder >= 2))
    return "the MBX electrostatics is not a periodic Ewald sum";
  if (!hostFieldSupports(this->host.cell, facts.cutOff))
    return "the cell is not x-aligned or a cell height is not more than twice the real-space cutoff";
  if (guestReference && guestReference->molecule == molecule) return {};
  memo[2].clear();
  guestReference.reset();
  if (molecule.runs.size() != 1 || molecule.runs[0].numberOfMolecules != 1 || molecule.xyz.size() != 9)
    return "the reference requires one three-atom rigid template";
  const Run& run = molecule.runs.front();
  const bool water = run.monomer == "h2o";
  if (!water && run.monomer != "co2") return "unsupported guest monomer";
  auto candidate = std::make_unique<GuestReference>();
  candidate->molecule = molecule;
  try
  {
    bblock::System probe;
    probe.AddMonomer(molecule.xyz, run.siteNames, run.monomer, 1, 1);
    probe.SetUpFromJson(settings);
    const auto charges = probe.GetCharges();
    const auto factors = probe.GetPolarizabilityFactors();
    const auto expected = electrostaticSites(molecule.xyz, water, this->host.cell);
    const auto sites = probe.GetXyz();
    if (sites.size() != expected.size() || charges.size() * 3 != sites.size() || factors.size() != charges.size())
      return "unexpected number of MBX electrostatic sites";
    for (std::size_t i = 0; i < sites.size(); ++i)
      if (!(std::abs(sites[i] - expected[i]) <= 1e-12)) return "unexpected MBX site order or virtual-site geometry";
    if (water && !(std::abs(charges[0]) <= 1e-12)) return "expected MB-pol O/H/H/M electrostatic sites";
    // This short-range Ewald reference is implemented for the built-in MBX CO2 site parameters.
    constexpr std::array<MBXGuestEwald::SiteParameters, 3> co2Sites{
        {{0.502742, 1.2046}, {-0.251371, 0.6722}, {-0.251371, 0.6722}}};
    for (std::size_t i = 0; i < charges.size(); ++i)
    {
      if (!water && (!(std::abs(charges[i] - co2Sites[i].charge) <= 1e-12) ||
                     !(std::abs(factors[i] - co2Sites[i].polfac) <= 1e-12)))
        return "the MBX CO2 site parameters are not the expected values";
      candidate->sites.push_back({charges[i], factors[i]});
    }
    candidate->sum.emplace(MBXGuestEwald::Settings{this->host.cell, facts.alpha, facts.cutOff}, candidate->sites);
  }
  catch (const std::exception& error)
  {
    return std::string("MBX cannot prepare the rigid guest Ewald reference: ") + error.what();
  }
  if (!host.charges.empty() && !hostField.built)
  {
    buildHostField(*this);
    ++statistics.fieldBuilds;
  }
  guestReference = std::move(candidate);
  return {};
}

double MBXEngine::guestEwaldTrial(const Configuration& retained, const Configuration& next,
                                  std::optional<std::size_t> removed, std::span<const double> added)
{
  if (!guestReference) throw std::logic_error("Guest Ewald reference has not been prepared");
  auto& state = *guestReference;
  auto& sum = *state.sum;
  const bool water = state.sites.size() == 4;
  requireCoordinates(retained);
  requireCoordinates(next);
  try
  {
    const auto xyz = electrostaticSites(retained.xyz, water, this->host.cell);
    if (!state.current || *state.current != retained.xyz)
    {
      if (state.pending && *state.pending == retained.xyz && sum.hasTrial())
      {
        sum.commit();
        state.currentHost = state.pendingHost;
        ++state.commits;
        ++statistics.guestEwaldCommits;
      }
      else
      {
        sum.rebuild(xyz);
        state.currentHost = guestHostEnergy(*this, xyz);
        state.commits = 0;
        ++statistics.guestEwaldRebuilds;
      }
      state.pending.reset();
      state.current = retained.xyz;
    }
    if (!removed && added.empty())
    {
      // Every accepted change adds its rounding to the sums, and the block compares them with sums made from all
      // sites: where the energy of a state is asked for (the start of a block), they are made anew now and then.
      constexpr std::size_t commitsBetweenRebuilds = 65536;
      if (state.commits >= commitsBetweenRebuilds)
      {
        sum.rebuild(xyz);
        state.currentHost = guestHostEnergy(*this, xyz);
        state.commits = 0;
        state.pending.reset();
        ++statistics.guestEwaldRebuilds;
      }
      return sum.energy() + state.currentHost;
    }
    state.pending.reset();
    const auto trialSites = electrostaticSites(added, water, this->host.cell);
    const std::size_t width = 3 * state.sites.size();
    const double guest = sum.trial(xyz, removed, trialSites);
    const double oldHost =
        removed ? guestHostEnergy(*this, std::span<const double>(xyz).subspan(*removed * width, width)) : 0.0;
    // (no molecule is left: the energy with the host is zero, and not what is left of the sums)
    state.pendingHost =
        next.xyz.empty() ? 0.0 : state.currentHost - oldHost + guestHostEnergy(*this, trialSites);
    state.pending = next.xyz;
    ++statistics.guestEwaldTrials;
    return guest + state.pendingHost;
  }
  catch (...)
  {
    state.pending.reset();
    state.current.reset();
    throw;
  }
}

std::array<double, 2> MBXEngine::guestEwaldEndpoint(const Configuration& configuration)
{
  if (!guestReference) throw std::logic_error("Guest Ewald reference has not been prepared");
  requireCoordinates(configuration);
  const auto xyz = electrostaticSites(configuration.xyz, guestReference->sites.size() == 4, host.cell);
  return {guestReference->sum->evaluate(xyz), guestHostEnergy(*this, xyz)};
}

MBXEngine::DirectPolarizationProbe MBXEngine::buildDirectPolarizationProbe(
    const std::string& settings, const Host& host, const std::array<double, 9>& unitCell,
    const std::array<double, 9>& unitInverseCell, const std::string& monomer, const std::vector<std::string>& siteNames,
    std::span<const double> orientedPhysicalOffsets, std::size_t numberOfOrientations, bool includeOneBody)
{
  const std::size_t physAtoms = siteNames.size();
  if (numberOfOrientations == 0 || physAtoms == 0 ||
      orientedPhysicalOffsets.size() != numberOfOrientations * physAtoms * 3)
    return {};

  try
  {
    MBXEngine engine;
    synchronize(engine, settings, host, false);
    readFacts(engine);

    const bool hasCharges = !engine.host.charges.empty();
    if (hasCharges)
    {
      if (!(engine.facts.alpha > 0.0 && engine.facts.meshDensity > 0.0 && engine.facts.splineOrder >= 2) ||
          !hostFieldSupports(engine.host.cell, engine.facts.cutOff))
        return {};
      ensureHostField(engine);
    }

    std::array<Vec, 3> scAxes{};
    for (std::size_t i = 0; i < 3; ++i) std::copy_n(engine.host.cell.begin() + 3 * i, 3, scAxes[i].begin());
    const double scVol = dot(scAxes[0], cross(scAxes[1], scAxes[2]));
    if (!(scVol > 1.0e-12)) return {};
    std::array<Vec, 3> scDual{};
    for (std::size_t i = 0; i < 3; ++i)
    {
      scDual[i] = cross(scAxes[(i + 1) % 3], scAxes[(i + 2) % 3]);
      for (double& d : scDual[i]) d /= scVol;
    }
    const Vec centerSC{0.5 * (scAxes[0][0] + scAxes[1][0] + scAxes[2][0]),
                       0.5 * (scAxes[0][1] + scAxes[1][1] + scAxes[2][1]),
                       0.5 * (scAxes[0][2] + scAxes[1][2] + scAxes[2][2])};

    DirectPolarizationProbe probe{};
    probe.hasHostCharges = hasCharges;
    probe.unitInverseCell = unitInverseCell;
    probe.orientations.resize(numberOfOrientations);

    MBXEngine emptyEngine;
    Host emptyHost{};
    emptyHost.cell = engine.host.cell;
    Options emptyOpts{};
    emptyOpts.withoutInduction = true;
    emptyOpts.localWaterClusters = false;
    emptyOpts.flexibleWater = includeOneBody;

    Configuration oneMol{};
    oneMol.runs.push_back({monomer, siteNames, 1uz});
    oneMol.xyz.resize(3 * physAtoms, 0.0);

    for (std::size_t m = 0; m < numberOfOrientations; ++m)
    {
      const double* off = orientedPhysicalOffsets.data() + m * physAtoms * 3;
      for (std::size_t a = 0; a < physAtoms; ++a)
      {
        oneMol.xyz[3 * a] = centerSC[0] + off[3 * a];
        oneMol.xyz[3 * a + 1] = centerSC[1] + off[3 * a + 1];
        oneMol.xyz[3 * a + 2] = centerSC[2] + off[3 * a + 2];
      }
      const Terms selfTerms = emptyEngine.energy(settings, emptyHost, 0.0, oneMol, emptyOpts);
      const double selfKcal = retainedEnergy(selfTerms, includeOneBody);
      if (!isFiniteDouble(selfKcal) || emptyEngine.slots.empty()) return {};

      auto& mbxSys = emptyEngine.slots.front().system;
      const std::vector<double> elecXyz = mbxSys.GetXyz();
      const std::vector<double> q = mbxSys.GetCharges();
      const std::vector<double> pol =
          engine.facts.permanentOnly ? std::vector<double>(q.size(), 0.0) : mbxSys.GetPolarizabilities();
      if (q.empty() || elecXyz.size() != 3 * q.size() || pol.size() != q.size()) return {};
      if (m == 0)
      {
        probe.siteCharges = q;
        probe.sitePolarizabilities = pol;
      }
      else if (q.size() != probe.siteCharges.size())
      {
        return {};
      }
      else
      {
        for (std::size_t s = 0; s < q.size(); ++s)
        {
          if (!(std::abs(q[s] - probe.siteCharges[s]) <= 1.0e-12) ||
              !(std::abs(pol[s] - probe.sitePolarizabilities[s]) <= 1.0e-12))
            return {};
        }
      }

      std::vector<double> permDip, indDip;
      if (!engine.facts.permanentOnly)
      {
        mbxSys.GetDipoles(permDip, indDip);
        if (indDip.size() != 3 * q.size()) return {};
      }

      auto& model = probe.orientations[m];
      model.selfEnergyKcal = selfKcal;
      model.sites.resize(q.size());
      model.mu0.assign(q.size(), {0.0, 0.0, 0.0});
      for (std::size_t s = 0; s < q.size(); ++s)
      {
        Vec delta{elecXyz[3 * s] - centerSC[0], elecXyz[3 * s + 1] - centerSC[1], elecXyz[3 * s + 2] - centerSC[2]};
        const Vec shifts{std::nearbyint(dot(delta, scDual[0])), std::nearbyint(dot(delta, scDual[1])),
                         std::nearbyint(dot(delta, scDual[2]))};
        for (std::size_t d = 0; d < 3; ++d)
          for (std::size_t j = 0; j < 3; ++j) delta[j] -= shifts[d] * scAxes[d][j];
        model.sites[s] = delta;
        if (!engine.facts.permanentOnly)
        {
          model.mu0[s] = {indDip[3 * s] / firstStepOfTheDipoles, indDip[3 * s + 1] / firstStepOfTheDipoles,
                          indDip[3 * s + 2] / firstStepOfTheDipoles};
        }
      }
    }

    if (!hasCharges)
    {
      probe.valid = true;
      return probe;
    }

    // Runtime self-check at one non-overlapping pose against full MBXEngine::energy(..., withoutInduction=true).
    constexpr std::array<std::array<double, 3>, 4> testFracs{
        {{0.5, 0.5, 0.5}, {0.37, 0.41, 0.53}, {0.23, 0.61, 0.19}, {0.13, 0.29, 0.71}}};
    bool verified = false;
    for (const auto& frac : testFracs)
    {
      const Vec anchor{frac[0] * scAxes[0][0] + frac[1] * scAxes[1][0] + frac[2] * scAxes[2][0],
                       frac[0] * scAxes[0][1] + frac[1] * scAxes[1][1] + frac[2] * scAxes[2][1],
                       frac[0] * scAxes[0][2] + frac[1] * scAxes[1][2] + frac[2] * scAxes[2][2]};
      bool clearOfNuclei = true;
      for (const auto& off : probe.orientations[0].sites)
      {
        const Vec sitePos{anchor[0] + off[0], anchor[1] + off[1], anchor[2] + off[2]};
        for (std::size_t i = 0; i < engine.host.charges.size(); ++i)
        {
          Vec r{sitePos[0] - engine.host.xyz[3 * i], sitePos[1] - engine.host.xyz[3 * i + 1],
                sitePos[2] - engine.host.xyz[3 * i + 2]};
          const Vec shifts{std::nearbyint(dot(r, scDual[0])), std::nearbyint(dot(r, scDual[1])),
                           std::nearbyint(dot(r, scDual[2]))};
          for (std::size_t d = 0; d < 3; ++d)
            for (std::size_t j = 0; j < 3; ++j) r[j] -= shifts[d] * scAxes[d][j];
          if (dot(r, r) < 0.36)
          {
            clearOfNuclei = false;
            break;
          }
        }
        if (!clearOfNuclei) break;
      }
      if (!clearOfNuclei) continue;

      const double* off0 = orientedPhysicalOffsets.data();
      for (std::size_t a = 0; a < physAtoms; ++a)
      {
        oneMol.xyz[3 * a] = anchor[0] + off0[3 * a];
        oneMol.xyz[3 * a + 1] = anchor[1] + off0[3 * a + 1];
        oneMol.xyz[3 * a + 2] = anchor[2] + off0[3 * a + 2];
      }
      Options fieldOpts{};
      fieldOpts.withoutInduction = true;
      fieldOpts.hostField = true;
      fieldOpts.localWaterClusters = false;
      fieldOpts.flexibleWater = includeOneBody;
      const Terms exactTerms = engine.energy(settings, engine.host, 0.0, oneMol, fieldOpts);
      const double exactKcal = retainedEnergy(exactTerms, includeOneBody);

      double analyticKcal = probe.orientations[0].selfEnergyKcal;
      for (std::size_t s = 0; s < probe.siteCharges.size(); ++s)
      {
        const Vec sitePos{anchor[0] + probe.orientations[0].sites[s][0], anchor[1] + probe.orientations[0].sites[s][1],
                          anchor[2] + probe.orientations[0].sites[s][2]};
        const auto f = sampleHostField(engine.hostField, engine.host, sitePos);
        const auto& mu = probe.orientations[0].mu0[s];
        const double e2 = f[1] * f[1] + f[2] * f[2] + f[3] * f[3];
        analyticKcal +=
            MBXGuestEwald::coulomb * (probe.siteCharges[s] * f[0] - (mu[0] * f[1] + mu[1] * f[2] + mu[2] * f[3]) -
                                      0.5 * probe.sitePolarizabilities[s] * e2);
      }
      if (!isFiniteDouble(exactKcal) || !isFiniteDouble(analyticKcal) || std::abs(analyticKcal - exactKcal) > 1.0e-5)
        return {};
      verified = true;
      break;
    }
    if (!verified) return {};

    // Tabulate (phi_host, E_host) over unitCellBox using a 3D fractional bin list for real-space host charges.
    std::array<Vec, 3> ucAxes{};
    for (std::size_t i = 0; i < 3; ++i) std::copy_n(unitCell.begin() + 3 * i, 3, ucAxes[i].begin());
    const double ucVol = std::abs(dot(ucAxes[0], cross(ucAxes[1], ucAxes[2])));
    if (!(ucVol > 1.0e-12)) return {};
    std::array<double, 3> ucWidths{};
    for (std::size_t i = 0; i < 3; ++i)
    {
      const Vec nrm = cross(ucAxes[(i + 1) % 3], ucAxes[(i + 2) % 3]);
      ucWidths[i] = ucVol / std::sqrt(dot(nrm, nrm));
    }

    double spacing = 0.35;
    auto calcDim = [](double w, double sp)
    { return std::max<std::size_t>(8uz, static_cast<std::size_t>(std::ceil(w / sp))); };
    std::size_t gx = calcDim(ucWidths[0], spacing);
    std::size_t gy = calcDim(ucWidths[1], spacing);
    std::size_t gz = calcDim(ucWidths[2], spacing);
    constexpr std::size_t maxFieldNodes = 512000uz;
    if (gx * gy * gz > maxFieldNodes)
    {
      const double scale = std::cbrt(static_cast<double>(gx * gy * gz) / static_cast<double>(maxFieldNodes));
      spacing *= scale;
      gx = calcDim(ucWidths[0], spacing);
      gy = calcDim(ucWidths[1], spacing);
      gz = calcDim(ucWidths[2], spacing);
    }
    probe.fieldDims = {gx, gy, gz};
    const std::size_t totalNodes = gx * gy * gz;
    probe.fieldMesh.resize(totalNodes);

    const auto& hf = engine.hostField;
    std::array<int, 3> bins{};
    for (std::size_t d = 0; d < 3; ++d)
    {
      const double scWidth = 1.0 / std::sqrt(dot(hf.dual[d], hf.dual[d]));
      bins[d] = std::max(1, static_cast<int>(std::floor(scWidth / engine.facts.cutOff)));
    }
    const std::size_t numBins =
        static_cast<std::size_t>(bins[0]) * static_cast<std::size_t>(bins[1]) * static_cast<std::size_t>(bins[2]);
    std::vector<std::size_t> binHead(numBins + 1, 0uz);
    std::vector<std::size_t> atomBin(engine.host.charges.size(), 0uz);
    for (std::size_t i = 0; i < engine.host.charges.size(); ++i)
    {
      const Vec p{engine.host.xyz[3 * i], engine.host.xyz[3 * i + 1], engine.host.xyz[3 * i + 2]};
      int bx = static_cast<int>((dot(p, hf.dual[0]) - std::floor(dot(p, hf.dual[0]))) * bins[0]);
      int by = static_cast<int>((dot(p, hf.dual[1]) - std::floor(dot(p, hf.dual[1]))) * bins[1]);
      int bz = static_cast<int>((dot(p, hf.dual[2]) - std::floor(dot(p, hf.dual[2]))) * bins[2]);
      bx = std::clamp(bx, 0, bins[0] - 1);
      by = std::clamp(by, 0, bins[1] - 1);
      bz = std::clamp(bz, 0, bins[2] - 1);
      const std::size_t b =
          (static_cast<std::size_t>(bx) * static_cast<std::size_t>(bins[1]) + static_cast<std::size_t>(by)) *
              static_cast<std::size_t>(bins[2]) +
          static_cast<std::size_t>(bz);
      atomBin[i] = b;
      ++binHead[b + 1];
    }
    for (std::size_t b = 1; b <= numBins; ++b) binHead[b] += binHead[b - 1];
    std::vector<std::size_t> cursor = binHead;
    std::vector<std::size_t> binAtoms(engine.host.charges.size());
    for (std::size_t i = 0; i < engine.host.charges.size(); ++i) binAtoms[cursor[atomBin[i]]++] = i;

    const double invGx = 1.0 / static_cast<double>(gx);
    const double invGy = 1.0 / static_cast<double>(gy);
    const double invGz = 1.0 / static_cast<double>(gz);

    auto evalNodeRange = [&](std::size_t beginNode, std::size_t endNode)
    {
      const int order = hf.splineOrder;
      const auto& dims = hf.dimensions;
      std::array<helpme::BSpline<double>, 3> spline;
      constexpr double twoOverSqrtPi = 1.1283791670955125739;

      for (std::size_t idx = beginNode; idx < endNode; ++idx)
      {
        const std::size_t iz = idx % gz;
        const std::size_t tmp = idx / gz;
        const std::size_t iy = tmp % gy;
        const std::size_t ix = tmp / gy;

        const double sx = static_cast<double>(ix) * invGx;
        const double sy = static_cast<double>(iy) * invGy;
        const double sz = static_cast<double>(iz) * invGz;
        const Vec pos{unitCell[0] * sx + unitCell[3] * sy + unitCell[6] * sz,
                      unitCell[1] * sx + unitCell[4] * sy + unitCell[7] * sz,
                      unitCell[2] * sx + unitCell[5] * sy + unitCell[8] * sz};

        std::array<int, 3> first{};
        for (std::size_t d = 0; d < 3; ++d)
        {
          const double f = dot(pos, hf.dual[d]) - static_cast<double>(1.e-6f);
          const double u = (f - std::floor(f)) * dims[d];
          first[d] = static_cast<int>(u);
          spline[d].update(static_cast<short>(first[d]), u - first[d], static_cast<short>(order), 1);
        }

        double phi = 0.0;
        Vec gradient{};
        for (int z = 0; z < order; ++z)
        {
          const int mz = (first[2] + z) % dims[2];
          const double sz0 = spline[2][0][z], sz1 = spline[2][1][z];
          for (int y = 0; y < order; ++y)
          {
            const int my = (first[1] + y) % dims[1];
            const double sy0 = spline[1][0][y], sy1 = spline[1][1][y];
            const double syz00 = sy0 * sz0, syz10 = sy1 * sz0, syz01 = sy0 * sz1;
            const std::size_t rowBase =
                (static_cast<std::size_t>(mz) * static_cast<std::size_t>(dims[1]) + static_cast<std::size_t>(my)) *
                static_cast<std::size_t>(dims[0]);
            for (int x = 0; x < order; ++x)
            {
              const int mx = (first[0] + x) % dims[0];
              const double v = hf.mesh[rowBase + static_cast<std::size_t>(mx)];
              const double sx0 = spline[0][0][x], sx1 = spline[0][1][x];
              phi += v * sx0 * syz00;
              gradient[0] += v * sx1 * syz00;
              gradient[1] += v * sx0 * syz10;
              gradient[2] += v * sx0 * syz01;
            }
          }
        }

        std::array<double, 4> val{phi, 0.0, 0.0, 0.0};
        for (std::size_t i = 0; i < 3; ++i)
          for (std::size_t d = 0; d < 3; ++d) val[i + 1] -= gradient[d] * dims[d] * hf.dual[d][i];

        int cbx = static_cast<int>((dot(pos, hf.dual[0]) - std::floor(dot(pos, hf.dual[0]))) * bins[0]);
        int cby = static_cast<int>((dot(pos, hf.dual[1]) - std::floor(dot(pos, hf.dual[1]))) * bins[1]);
        int cbz = static_cast<int>((dot(pos, hf.dual[2]) - std::floor(dot(pos, hf.dual[2]))) * bins[2]);
        cbx = std::clamp(cbx, 0, bins[0] - 1);
        cby = std::clamp(cby, 0, bins[1] - 1);
        cbz = std::clamp(cbz, 0, bins[2] - 1);

        const int spanX = std::min(3, bins[0]);
        const int spanY = std::min(3, bins[1]);
        const int spanZ = std::min(3, bins[2]);
        const int startX = (bins[0] >= 3) ? -1 : 0;
        const int startY = (bins[1] >= 3) ? -1 : 0;
        const int startZ = (bins[2] >= 3) ? -1 : 0;

        for (int dx = 0; dx < spanX; ++dx)
        {
          const int nx = (bins[0] >= 3) ? ((cbx + startX + dx + bins[0]) % bins[0]) : dx;
          for (int dy = 0; dy < spanY; ++dy)
          {
            const int ny = (bins[1] >= 3) ? ((cby + startY + dy + bins[1]) % bins[1]) : dy;
            for (int dz = 0; dz < spanZ; ++dz)
            {
              const int nz = (bins[2] >= 3) ? ((cbz + startZ + dz + bins[2]) % bins[2]) : dz;
              const std::size_t b =
                  (static_cast<std::size_t>(nx) * static_cast<std::size_t>(bins[1]) + static_cast<std::size_t>(ny)) *
                      static_cast<std::size_t>(bins[2]) +
                  static_cast<std::size_t>(nz);
              for (std::size_t pIdx = binHead[b]; pIdx < binHead[b + 1]; ++pIdx)
              {
                const std::size_t i = binAtoms[pIdx];
                Vec r{pos[0] - engine.host.xyz[3 * i], pos[1] - engine.host.xyz[3 * i + 1],
                      pos[2] - engine.host.xyz[3 * i + 2]};
                const Vec shifts{std::nearbyint(dot(r, hf.dual[0])), std::nearbyint(dot(r, hf.dual[1])),
                                 std::nearbyint(dot(r, hf.dual[2]))};
                for (std::size_t d = 0; d < 3; ++d)
                  for (std::size_t j = 0; j < 3; ++j) r[j] -= shifts[d] * hf.lattice[d][j];
                const double r2 = dot(r, r);
                if (r2 >= hf.cutOffSquared) continue;
                // Clamp nuclear-core singularity (r < 0.5 A); classical VDW rejects probe sites inside ~1.5 A.
                const double r2Eff = std::max(r2, 0.25);
                const double distance = std::sqrt(r2Eff), a = hf.alpha * distance;
                const double g = std::erfc(a) / distance;
                const double coeff = engine.host.charges[i] * (g + twoOverSqrtPi * hf.alpha * std::exp(-a * a)) / r2Eff;
                val[0] += engine.host.charges[i] * g;
                for (std::size_t d = 0; d < 3; ++d) val[d + 1] += coeff * r[d];
              }
            }
          }
        }
        probe.fieldMesh[idx] = val;
      }
    };

    // An exception that leaves a std::jthread terminates the process: record it and fall back to the exact path.
    std::atomic<bool> nodeFailure{false};
    const auto guardedRange = [&](std::size_t beginNode, std::size_t endNode) noexcept
    {
      try
      {
        evalNodeRange(beginNode, endNode);
      }
      catch (...)
      {
        nodeFailure.store(true, std::memory_order_relaxed);
      }
    };
    const unsigned hw = std::thread::hardware_concurrency();
    const std::size_t numWorkers = (totalNodes >= 4096uz && hw > 1u) ? std::min<std::size_t>(hw, 8uz) : 1uz;
    if (numWorkers > 1uz)
    {
      const std::size_t chunk = totalNodes / numWorkers;
      const std::size_t rem = totalNodes % numWorkers;
      std::vector<std::jthread> workers;
      workers.reserve(numWorkers - 1uz);
      std::size_t cur = 0uz;
      for (std::size_t w = 0; w + 1uz < numWorkers; ++w)
      {
        const std::size_t next = cur + chunk + (w < rem ? 1uz : 0uz);
        workers.emplace_back(guardedRange, cur, next);
        cur = next;
      }
      guardedRange(cur, totalNodes);
    }
    else
    {
      guardedRange(0uz, totalNodes);
    }
    if (nodeFailure.load()) return {};
    for (const auto& node : probe.fieldMesh)
      for (const double component : node)
        if (!isFiniteDouble(component)) return {};

    probe.valid = true;
    return probe;
  }
  catch (...)
  {
    return {};
  }
}

namespace
{
// The prepared CUDA water kernel increments this thread-local count only after a full
// mutual-induction solve. Ordinary reciprocal PME calls also increment the generic GPU
// counter and cannot distinguish a CPU real-space/induction fallback.
unsigned long long fullWaterSolveCount()
{
#if defined(BUILD_MBX_GPU_PME) && defined(MBX_HAS_RASPA_MC_ELECTROSTATICS) && defined(__ELF__) && \
    !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
  if (mbx_gpu_full_scf_counters)
  {
    unsigned long long calls{}, iterations{};
    mbx_gpu_full_scf_counters(&calls, &iterations);
    return calls;
  }
#endif
  throw std::runtime_error("Full CUDA water electrostatics requires the MBX companion with SCF counters.");
}

struct EvaluationMeasurement
{
  using Clock = std::chrono::steady_clock;
  explicit EvaluationMeasurement(MBXEngine& owner) : engine(owner), enabled(owner.performanceTracking)
  {
    if (!enabled) return;
    started = Clock::now();
    before = engine.statistics.seconds;
#if defined(BUILD_MBX_GPU_PME) && defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
    if (mbx_gpu_full_scf_counters)
    {
      mbx_gpu_full_scf_counters(&solves, &iterations);
      engine.statistics.perfSCFCounterAvailable = true;
    }
#endif
  }

  void finish(double& wall, std::array<double, 5>* terms = nullptr, bool exact = false) const
  {
    if (!enabled) return;
    wall += std::chrono::duration<double>(Clock::now() - started).count();
    if (terms)
      for (std::size_t i = 0; i < terms->size(); ++i) (*terms)[i] += engine.statistics.seconds[i] - before[i];
#if defined(BUILD_MBX_GPU_PME) && defined(__ELF__) && !defined(RASPA_MBX_DEVICE_ELECTROSTATICS)
    if (exact && mbx_gpu_full_scf_counters)
    {
      unsigned long long nowSolves{}, nowIterations{};
      mbx_gpu_full_scf_counters(&nowSolves, &nowIterations);
      engine.statistics.perfSCFSolves += nowSolves - solves;
      engine.statistics.perfSCFIterations += nowIterations - iterations;
    }
#else
    (void)exact;
#endif
  }

  MBXEngine& engine;
  bool enabled;
  Clock::time_point started{};
  std::array<double, 5> before{};
  [[maybe_unused]] unsigned long long solves{}, iterations{};
};
}  // namespace

MBXEngine::Terms MBXEngine::energy(const std::string& settings, const Host& host, double bareHostEnergy,
                                   const Configuration& configuration, const Options& options,
                                   double* hostGuestPermanent)
{
  Raspa27Scope p27_mbx_engine("mbx_engine");
  const EvaluationMeasurement measure(*this);
  validateDimerSearch(options, options.gpuPME || options.flexibleWater);
  const auto* pure = configuration.runs.size() == 1 ? &configuration.runs.front() : nullptr;
  auto model = pure ? raspa_mbx::modelTraits(pure->monomer) : raspa_mbx::ModelTraits{};
  if (pure && pure->siteNames.size() != model.atoms) model = {};
  const auto capabilities = raspa_mbx::electrostaticsCapabilities(
      model, pure ? pure->numberOfMolecules : 0, !host.charges.empty(), options.gpuBulkCO2Electrostatics);
  if ((options.gpuRealSpaceCellList || options.gpuOverlapNonElectrostatics) &&
      (!options.gpuPME || options.genericElectrostatics || options.mixedMolecularPCG ||
       (!configuration.xyz.empty() && !(capabilities.water || capabilities.co2 || capabilities.cm590))))
    throw std::invalid_argument("Cell lists and short-range overlap require a dedicated CUDA electrostatics path");
  if (options.gpuBulkCO2Electrostatics)
  {
#ifdef BUILD_MBX_GPU_PME
    if (!options.gpuPME || !host.charges.empty() || options.genericElectrostatics || options.mixedMolecularPCG ||
        (!configuration.xyz.empty() && !capabilities.bulkCO2))
      throw std::invalid_argument(
          "MBXGPUBulkCO2Electrostatics requires single-component bulk CO2 or co2cm590 and full CUDA electrostatics.");
#else
    throw std::invalid_argument("MBXGPUBulkCO2Electrostatics requires a CUDA build.");
#endif
  }
#ifdef BUILD_MBX_GPU_PME
  if ((options.gpuWaterESP || options.gpuWaterIncrementalField || options.gpuWaterPMEFirst ||
       options.gpuWaterPCGFusion || options.gpuWaterPolarizableSitesOnly) &&
      (!options.gpuPME || !options.gpuInductionMolecularPCG || (options.gpuWaterESP && !waterESPEvaluations) ||
       options.flexibleWater != options.gpuFlexibleWaterElectrostatics || options.genericElectrostatics ||
       options.mixedMolecularPCG || options.guestEwaldPermanent || !host.charges.empty() ||
       (!configuration.xyz.empty() && !capabilities.water)))
    throw std::invalid_argument(
        "Water electrostatic acceleration requires pure bulk MB-pol and the full CUDA molecular PCG solver.");
#else
  if (options.gpuWaterESP) throw std::invalid_argument("Water ESP requires a CUDA build.");
#endif
  if (options.flexibleWater && options.gpuLocalRealDispersion &&
      !(raspa_mbx_gpu_dispersion_base_available && raspa_mbx_gpu_dispersion_base_available()))
    throw std::invalid_argument(
        "Flexible GPU real dispersion requires MBX and CUDA companions with full-state dispersion support");
  if (options.gpuRigidWaterDispersionRebuilds)
  {
    if (options.flexibleWater || !options.gpuLocalRealDispersion || !host.charges.empty() ||
        (!configuration.xyz.empty() && !model.water))
      throw std::invalid_argument(
          "MBXGPURigidWaterDispersionRebuilds requires pure rigid bulk MB-pol water with "
          "MBXGPULocalRealSpaceDispersion");
    if (!(raspa_mbx_gpu_dispersion_base_available && raspa_mbx_gpu_dispersion_base_available()))
      throw std::invalid_argument(
          "MBXGPURigidWaterDispersionRebuilds requires MBX and CUDA companions with full-state dispersion support");
  }
  if (options.gpuInductionStreamOverlap || options.gpuInductionGeometryGuess)
  {
#ifndef BUILD_MBX_GPU_PME
    throw std::invalid_argument("MBX induction stream overlap and the molecular initial guess require CUDA.");
#else
    if (!options.gpuPME)
      throw std::invalid_argument("MBX induction stream overlap and the molecular initial guess require MBXUseGPUPME.");
    if (options.gpuInductionGeometryGuess && (!options.gpuInductionMolecularPCG || !host.charges.empty() ||
                                              (!configuration.xyz.empty() && !capabilities.water)))
      throw std::invalid_argument("The geometry initial guess requires bulk water with molecular PCG.");
#endif
  }
#ifdef BUILD_MBX_GPU_PME
  const bool nativeCM590CG = capabilities.cm590 && !options.gpuInductionMolecularPCG;
#endif
  if (options.gpuCO2ESP || options.gpuCO2PairTensorReuse || options.gpuCO2PermanentPairReuse)
  {
#ifdef BUILD_MBX_GPU_PME
    const bool co2ESP = capabilities.carbonDioxide() && capabilities.supportsESP(options.gpuInductionMolecularPCG);
    if (!options.gpuPME || !gpuFrameworkRequested(options) || host.charges.empty() ||
        (options.gpuCO2ESP && (!setESP || !espEvaluations || (!configuration.xyz.empty() && !co2ESP))) ||
        (options.gpuCO2PairTensorReuse && (!setCO2PairReuse || (!configuration.xyz.empty() && !nativeCM590CG))) ||
        (options.gpuCO2PermanentPairReuse && (!options.gpuCO2PairTensorReuse || !setCO2PermanentReuse)))
      throw std::invalid_argument(
          "MBXGPUCO2ESP, MBXGPUCO2PairTensorReuse and MBXGPUCO2PermanentPairReuse require a compatible solver, "
          "CUDA companion and rigid framework field.");
#else
    throw std::invalid_argument("MBXGPUCO2ESP and the CO2 pair reuse options require a CUDA build.");
#endif
  }
  if (hostGuestPermanent) *hostGuestPermanent = 0.0;
  if (options.fieldSplit) *options.fieldSplit = {};
  if (options.guestEwaldPermanent) ++statistics.guestEwaldCalls;
  // (before the answer for no molecules: runs without coordinates are not that)
  requireCoordinates(configuration);
  if (configuration.xyz.empty())
  {
    if (options.fieldSplit) options.fieldSplit->valid = true;
    if (performanceTracking) ++(options.withoutInduction ? statistics.perfEmptySurrogate : statistics.perfEmptyExact);
    return {};
  }
  if (options.gpuInductionMolecularPCG)
  {
    if (options.flexibleWater && !options.gpuFlexibleWaterElectrostatics)
      throw std::invalid_argument("Flexible molecular PCG requires full flexible-water GPU electrostatics.");
#ifdef BUILD_MBX_GPU_PME
    if (!options.gpuPME) throw std::invalid_argument("MBXGPUInductionMolecularPCG requires MBXUseGPUPME");
    if (!configuration.xyz.empty() && !capabilities.molecularPCG)
      throw std::invalid_argument(
          "MBXGPUInductionMolecularPCG requires supported bulk or adsorbed water or framework CO2");
#else
    throw std::invalid_argument("MBXGPUInductionMolecularPCG requires a CUDA build");
#endif
  }
#ifndef MBX_HAS_RASPA_LOCAL_DISPERSION
  if (options.localRealDispersion || options.gpuLocalRealDispersion || options.gpuReciprocalDispersion ||
      options.profileRealDispersion || options.verifyLocalRealDispersion)
    throw std::invalid_argument("The selected dispersion option requires MBX prepared with the local dispersion hooks");
#endif
  synchronize(*this, settings, host, options.gpuPME);
  if (options.gpuFlexibleWaterElectrostatics && (!options.gpuPME || !capabilities.water || capabilities.frameworkWater))
    throw std::invalid_argument("MBXGPUFlexibleWaterElectrostatics requires pure bulk MB-pol water and MBXUseGPUPME.");
  // The prepared real-space dispersion ABI uses three physical atoms per monomer.
  // The ordinary MBX dispersion call is valid for all other layouts.
  if ((options.localRealDispersion || options.gpuLocalRealDispersion) && !model.known())
    throw std::invalid_argument("Specialized MBX dispersion requires a single supported water or CO2 model");
  const bool localWater = options.localWaterClusters.value_or(raspa_water_clusters::requested()) && model.water;
  if (localWater || options.gpuCO2Trimers || options.acceptedDimerCache || options.gpuAcceptedDimerCache ||
      options.waterTrimerCache || options.localCO2Clusters || options.genericLocalClusters || options.generatedPIPs ||
      options.gpuRigidWaterDispersionRebuilds || options.reuseEnergies || (options.hostField && !host.charges.empty()))
    readFacts(*this);

  if (!facts.known && settings.find("raspa_permanent_only") != std::string::npos) readFacts(*this);
  const bool gpuFramework = !options.genericElectrostatics && gpuFrameworkRequested(options) && !host.charges.empty();
  if (facts.permanentOnly && (!gpuFramework || !model.co2 || !facts.builtInDatabase || options.withoutInduction ||
                              options.guestEwaldPermanent || options.gpuInductionMolecularPCG || options.gpuCO2ESP))
    throw std::runtime_error("MBXPolarization=false requires built-in framework CO2 CUDA PME.");
  const bool molecularPCG =
      !options.withoutInduction && !options.guestEwaldPermanent && options.gpuInductionMolecularPCG;
  const auto localModes = options.localEnergyModes(localWater);
  std::vector<Memo>& remembered = memo[options.guestEwaldPermanent ? 2 : (options.withoutInduction ? 1 : 0)];
  const bool useMemo =
      options.reuseEnergies && facts.builtInDatabase && std::ranges::all_of(configuration.xyz, isFiniteDouble);
  if (useMemo)
  {
    // (an energy is that of the way the host was taken as well: the mesh and the explicit charges agree to the
    // accuracy of the particle-mesh sum, not to the bit, and the explicit charges hold 'bareHostEnergy')
    const auto known =
        std::ranges::find_if(remembered,
                             [&](const Memo& entry)
                             {
                               return entry.hostField == options.hostField && entry.gpuFramework == gpuFramework &&
                                      entry.molecularPCG == molecularPCG && entry.bareHostEnergy == bareHostEnergy &&
                                      (!options.fieldSplit || entry.fieldSplit.has_value()) &&
                                      entry.localModes == localModes && entry.configuration == configuration;
                             });
    if (known != remembered.end())
    {
      std::rotate(remembered.begin(), known, known + 1);
      ++(options.withoutInduction ? statistics.surrogateHits : statistics.exactHits);
      if (hostGuestPermanent) *hostGuestPermanent = remembered.front().hostGuestPermanent;
      if (options.fieldSplit) *options.fieldSplit = *remembered.front().fieldSplit;
      Terms known_terms = remembered.front().terms;
      // the reference of the caller, which is not part of what the configuration is remembered by
      if (options.guestEwaldPermanent) known_terms[PermanentElectrostatics] = *options.guestEwaldPermanent;
      measure.finish(statistics.perfHitWallSeconds);
      return known_terms;
    }
  }

  const bool useField = options.hostField && !host.charges.empty() && facts.builtInDatabase && facts.alpha > 0.0 &&
                        facts.meshDensity > 0.0 && facts.splineOrder >= 2 &&
                        hostFieldSupports(this->host.cell, facts.cutOff);
  const Slot::HostMode hostMode = (host.charges.empty() || options.guestEwaldPermanent)
                                      ? Slot::HostMode::None
                                      : (useField ? Slot::HostMode::Field : Slot::HostMode::Charges);
  // With the host as explicit charges the energy of the bare host is subtracted. A caller that has put that energy
  // off passes a zero for it, on the understanding that the host is taken from its field: stop here if it is not.
  if (options.bareHostEnergyDeferred && hostMode == Slot::HostMode::Charges)
    throw std::runtime_error("[MBX]: the energy of the bare host was deferred, and this evaluation subtracts it");
  double hostContribution{};
  requireCoordinates(configuration);
  Terms terms{};
  // a failure of the host field (a site on a host charge) is not one of the MBX system: that one is kept
  bool systemAtFault = true;
  try
  {
    Slot& slot = acquire(*this, configuration, hostMode, options.withoutInduction);
    slot.localWaterEligible = localWater && facts.builtInDatabase && raspa_water_clusters::supported(slot.system);
    slot.waterTrimerIncidentList = options.waterTrimerIncidentList;
    slot.gpuWaterTrimerParallelPIP = options.gpuWaterTrimerParallelPIP;
    slot.residentWater = options.gpuResidentWaterState;
    slot.evaluationGraph = options.gpuWaterEvaluationGraph;
    slot.retainedXYZ.clear();
    slot.candidateXYZ.clear();
    if (options.gpuWaterTrialRollback && model.water && host.charges.empty())
    {
      // Use original RASPA Cartesian bytes for identity on both sides. SetPBC
      // can otherwise shift or re-image an untouched atom by an ulp.
      slot.candidateXYZ = configuration.xyz;
      if (options.acceptedWaterXYZ)
        slot.retainedXYZ.assign(options.acceptedWaterXYZ, options.acceptedWaterXYZ + configuration.xyz.size());
    }
    slot.gpuPackedTermResults = options.gpuPackedTermResults;
    slot.overlapPolicySpecified = options.overlapPolicySpecified;
    slot.overlapNonElectrostatics = options.gpuOverlapNonElectrostatics;
    slot.gpuFusedDimerRows = options.gpuFusedDimerRows;
    slot.localMonomerEnergy = options.localMonomerEnergy;
    slot.useWaterTrimers = options.waterTrimerCache && facts.builtInDatabase && model.water &&
                           raspa_water_clusters::supported(slot.system);
    slot.gpuWaterTrimers = options.gpuWaterTrimers && (slot.useWaterTrimers || !options.allowNativeWaterClusters);
    if (slot.gpuWaterTrimers && (!slot.useWaterTrimers || !raspa_water_clusters::gpuWaterTrimerAvailable()))
      throw std::invalid_argument("MBXGPUWaterTrimers requires the MB-pol water trimer CUDA companion");
    slot.genericElectrostatics = options.genericElectrostatics || options.mixedMolecularPCG;
    slot.genericLocalClusters = options.genericLocalClusters && facts.builtInDatabase;
    slot.generatedPIPs = options.generatedPIPs && facts.builtInDatabase;
    if (slot.generatedPIPs && !raspa_pip::available())
      throw std::invalid_argument("MBXGPUGeneratedPIPs needs a CUDA companion with generated polynomials");
    if ((slot.genericLocalClusters || slot.generatedPIPs || (slot.useWaterTrimers && !host.charges.empty())) &&
        !acceptedPairs)
      acceptedPairs = std::make_unique<AcceptedPairCache>();
    // Native MBX 1.4.0 has no co2cm590 homotrimer PIP. For standard CO2 the
    // polynomial can be explicitly excluded. Induction is evaluated separately.
    slot.omitCO2Trimer = (options.localCO2Clusters || options.gpuCO2Trimers) && facts.builtInDatabase &&
                         std::strcmp(MBX_VERSION, "1.4.0") == 0 &&
                         (model.cm590 || (model.co2 && raspa_co2_clusters::ignoredHomogeneousTerm(
                                                           slot.system.Get3bIgnorePoly(), 3, pure->monomer)));
    const bool co2Supported = (options.localCO2Clusters || options.gpuCO2Trimers) && facts.builtInDatabase &&
                              model.co2 && raspa_co2_clusters::supported(slot.system);
    slot.useCO2Clusters = options.localCO2Clusters && co2Supported;
    if (options.gpuCO2Trimers && !co2Supported && !slot.omitCO2Trimer)
      throw std::invalid_argument("Unsupported MBX GPU CO2 trimer model or periodic cell");
    slot.useGPUCO2Trimers = options.gpuCO2Trimers && co2Supported;
    slot.gpuReciprocalDispersion = options.gpuReciprocalDispersion;
    slot.usePairCache = options.acceptedDimerCache || options.gpuAcceptedDimerCache;
    slot.gpuPairCache = options.gpuAcceptedDimerCache;
    slot.dimerModelCutoff = options.dimerModelCutoff;
    slot.dimerLinearSearch = options.dimerLinearSearch;
    slot.gpuDimerList = options.gpuDimerList;
    slot.gpuIncrementalDimerSum = options.gpuIncrementalDimerSum;
    slot.dimerSkipHostPairRecords = options.dimerSkipHostPairRecords;
    slot.gpuCompactDimerList = options.gpuCompactDimerList;
    if (slot.usePairCache)
    {
      slot.pairModel = raspa_pair_pip::specialization(model);
      if (!facts.builtInDatabase || slot.pairModel == raspa_pair_pip::Model::Native ||
          !(model.water ? raspa_water_clusters::supported(slot.system)
                        : raspa_co2_clusters::supported(slot.system, pure->monomer, false)))
        throw std::invalid_argument("Unsupported MBX accepted-dimer model or periodic cell");
      if (!acceptedPairs) acceptedPairs = std::make_unique<AcceptedPairCache>();
    }
    slot.dispersionMode = options.gpuLocalRealDispersion ? (options.verifyLocalRealDispersion ? 4 : 3)
                          : options.localRealDispersion  ? (options.verifyLocalRealDispersion ? 2 : 1)
                                                         : 0;
    if (options.gpuRigidWaterDispersionRebuilds &&
        (!facts.builtInDatabase || !raspa_water_clusters::supported(slot.system)))
      throw std::invalid_argument(
          "MBXGPURigidWaterDispersionRebuilds requires the built-in MB-pol water model and a supported periodic cell");
    // Modes 5/6 extend the real-space GPU path to cold states and changed cells.
    if (model.water && (options.flexibleWater || options.gpuRigidWaterDispersionRebuilds) &&
        options.gpuLocalRealDispersion)
      slot.dispersionMode += 2;
    slot.profileDispersion = options.profileRealDispersion;
    if ((slot.useCO2Clusters || slot.useGPUCO2Trimers) && !co2Clusters) co2Clusters = std::make_unique<CO2Clusters>();
    const bool requestWaterDimers = slot.localWaterEligible || !options.allowNativeWaterClusters;
    slot.gpuWaterTwoBody = options.gpuWaterTwoBody && requestWaterDimers;
    slot.gpuWaterTwoBodyRebuilds = options.gpuWaterTwoBodyRebuilds && requestWaterDimers;
    if ((slot.gpuWaterTwoBody || slot.gpuWaterTwoBodyRebuilds) &&
        (!slot.localWaterEligible || !raspa_water_clusters::gpuDimerEnergies))
      throw std::invalid_argument(
          "GPU water dimers require supported MB-pol local water clusters and the water-dimer CUDA companion");
    const bool splitFields = options.fieldSplit && hostMode == Slot::HostMode::Field && !facts.permanentOnly;
    std::vector<double> externalField;
    auto* capture = splitFields ? &externalField : nullptr;
    if (hostMode == Slot::HostMode::Field && !gpuFramework)
      applyHostField(*this, slot.system, options.reuseSiteFields, systemAtFault, capture);
    ++(options.withoutInduction ? statistics.surrogateCalls : statistics.exactCalls);
#ifdef BUILD_MBX_GPU_PME
    // The guest-Ewald surrogate supplies its own permanent energy. Every other nonempty,
    // uncached ESP scalar evaluation must actually run the selected reciprocal operator.
    const bool requireESP = options.gpuCO2ESP && !options.guestEwaldPermanent;
    if (requireESP && hostMode != Slot::HostMode::Field)
      throw std::runtime_error("MBXGPUCO2ESP requires a supported rigid-framework field.");
    const auto espBefore = requireESP ? espEvaluations() : 0;
    const auto frameworkBefore = statistics.gpuFrameworkCalls;
    const GuestPMEScope device(options, nativeCM590CG);
    const PermanentOnlyScope noPolarization(facts.permanentOnly);
    const unsigned long long callsBefore = mbx_gpu_pme_call_count();
    const unsigned long long pcgBefore = molecularPCG ? molecularPCGCalls() : 0;
    const bool mutual = !options.withoutInduction && !options.guestEwaldPermanent;
    const bool overlap = mutual && options.gpuInductionStreamOverlap;
    const bool guess = mutual && options.gpuInductionGeometryGuess;
    const auto overlapBefore = overlap ? overlapCalls() : 0;
    const auto guessBefore = guess ? guessCalls() : 0;
    const auto waterESPBefore = options.gpuWaterESP ? waterESPEvaluations() : 0;
    const bool bulkWaterSolver = capabilities.water && !capabilities.frameworkWater &&
                                 (options.flexibleWater ? options.gpuFlexibleWaterElectrostatics : options.gpuPME);
    const WaterSolveScope waterScope(options, configuration, this, bulkWaterSolver);
    const WarmStartScope warmScope(options, configuration, this, molecularPCG);
#endif
    const bool requireWaterSolve =
        (options.gpuFlexibleWaterElectrostatics || options.gpuWaterESP) && !options.withoutInduction;
    const bool requireBulkCO2Solve =
        options.gpuBulkCO2Electrostatics && !options.withoutInduction && !options.guestEwaldPermanent;
    const auto waterSolvesBefore = (requireWaterSolve || requireBulkCO2Solve) ? fullWaterSolveCount() : 0;
    const bool useMixed = options.mixedMolecularPCG && !options.withoutInduction && !options.guestEwaldPermanent;
    const raspa_mbx::MixedPCGScope mixedScope(useMixed, options.gpuPME && options.gpuMixedDipoleField);
#if defined(__ELF__)
    const auto snapshot = [useMixed]() -> std::array<unsigned long long, 5>
    {
      if (!useMixed) return {};
      return {raspa_mbx_mixed_pcg_calls(), raspa_mbx_mixed_pcg_fallbacks(), raspa_mbx_mixed_pcg_iterations(),
              raspa_mbx_mixed_pcg_gpu_calls(), raspa_mbx_mixed_pcg_gpu_fallbacks()};
    };
    const auto beginMixed = snapshot();
#endif
    std::array<unsigned long long, 9> beginRealDisp{}, endRealDisp{};
    std::array<unsigned long long, 8> beginRecipDisp{}, endRecipDisp{};
    std::array<unsigned long long, 10> beginPacked{}, endPacked{};
    std::array<unsigned long long, 18> beginSolver{}, endSolver{};
    if (raspa_mbx_local_real_dispersion_counts) raspa_mbx_local_real_dispersion_counts(beginRealDisp.data());
    if (raspa_mbx_gpu_reciprocal_dispersion_counts) raspa_mbx_gpu_reciprocal_dispersion_counts(beginRecipDisp.data());
    if (raspa_packed_terms_counters) raspa_packed_terms_counters(beginPacked.data());
    if (mbx_gpu_solver_diagnostic_counters) mbx_gpu_solver_diagnostic_counters(beginSolver.data());
    const FrameworkRequest request{options.reuseSiteFields, systemAtFault, capture};
    FieldSplitScope fieldScope(splitFields, options.gpuPME && !slot.genericElectrostatics);
    terms = evaluate(*this, slot, bareHostEnergy, {}, nullptr, options.guestEwaldPermanent,
                     hostMode == Slot::HostMode::Field && gpuFramework ? &request : nullptr);
    if (raspa_mbx_local_real_dispersion_counts)
    {
      raspa_mbx_local_real_dispersion_counts(endRealDisp.data());
      statistics.realDispFull += endRealDisp[0] - beginRealDisp[0];
      statistics.realDispGPUBases += endRealDisp[1] - beginRealDisp[1];
      statistics.realDispNativeBaseFallbacks += endRealDisp[2] - beginRealDisp[2];
      statistics.realDispUpdates += endRealDisp[3] - beginRealDisp[3];
      statistics.realDispGPUDeltas += endRealDisp[4] - beginRealDisp[4];
      statistics.realDispGPUFallbacks += endRealDisp[5] - beginRealDisp[5];
      statistics.realDispGPUNative += endRealDisp[6] - beginRealDisp[6];
      statistics.realDispHits += endRealDisp[7] - beginRealDisp[7];
      statistics.realDispUnsupported += endRealDisp[8] - beginRealDisp[8];
    }
    if (raspa_mbx_gpu_reciprocal_dispersion_counts)
    {
      raspa_mbx_gpu_reciprocal_dispersion_counts(endRecipDisp.data());
      statistics.recipDispIncremental += endRecipDisp[0] - beginRecipDisp[0];
      statistics.recipDispRebases += endRecipDisp[1] - beginRecipDisp[1];
      statistics.recipDispWhole += endRecipDisp[2] - beginRecipDisp[2];
      statistics.recipDispGPUDeltas += endRecipDisp[3] - beginRecipDisp[3];
      statistics.recipDispGPUBases += endRecipDisp[4] - beginRecipDisp[4];
      statistics.recipDispGPUWhole += endRecipDisp[5] - beginRecipDisp[5];
      statistics.recipDispGPUFallbacks += endRecipDisp[6] - beginRecipDisp[6];
      statistics.recipDispGPUSelf += endRecipDisp[7] - beginRecipDisp[7];
    }
    if (raspa_packed_terms_counters)
    {
      raspa_packed_terms_counters(endPacked.data());
      statistics.packedEvaluations += endPacked[0] - beginPacked[0];
      statistics.packedSingleTransfer += endPacked[1] - beginPacked[1];
      statistics.packedSingleAllFour += endPacked[2] - beginPacked[2];
      statistics.packedEmpty += endPacked[3] - beginPacked[3];
      statistics.packedMultipleTransfers += endPacked[4] - beginPacked[4];
      statistics.evalGraphBuilds += endPacked[5] - beginPacked[5];
      statistics.evalGraphLaunches += endPacked[6] - beginPacked[6];
      statistics.evalGraphReplays += endPacked[7] - beginPacked[7];
      statistics.evalGraphPartial += endPacked[8] - beginPacked[8];
      statistics.evalGraphRejected += endPacked[9] - beginPacked[9];
    }
    if (mbx_gpu_solver_diagnostic_counters)
    {
      mbx_gpu_solver_diagnostic_counters(endSolver.data());
      statistics.pcgCalls += endSolver[0] - beginSolver[0];
      statistics.pcgIterations += endSolver[1] - beginSolver[1];
      statistics.pcgResidualReplacements += endSolver[2] - beginSolver[2];
      statistics.warmStartHits += endSolver[3] - beginSolver[3];
      statistics.warmStartCold += endSolver[4] - beginSolver[4];
      statistics.warmStartPredicted += endSolver[5] - beginSolver[5];
      statistics.pcgGraphCaptures += endSolver[6] - beginSolver[6];
      statistics.pcgGraphReplays += endSolver[7] - beginSolver[7];
      statistics.pcgGraphFallbacks += endSolver[8] - beginSolver[8];
      statistics.pcgHostPolls += endSolver[9] - beginSolver[9];
      statistics.condGraphCaptures += endSolver[10] - beginSolver[10];
      statistics.condGraphLaunches += endSolver[11] - beginSolver[11];
      statistics.condGraphActiveSteps += endSolver[12] - beginSolver[12];
      statistics.condGraphReadbacks += endSolver[13] - beginSolver[13];
      statistics.pcgDeviceChecks += endSolver[14] - beginSolver[14];
      statistics.residentPartialUploads += endSolver[15] - beginSolver[15];
      statistics.residentSiteCopies += endSolver[16] - beginSolver[16];
      statistics.permanentFieldOverlaps += endSolver[17] - beginSolver[17];
    }
#if defined(__ELF__)
    if (useMixed)
    {
      const auto endMixed = snapshot();
      statistics.mixedPCGCalls += endMixed[0] - beginMixed[0];
      statistics.mixedPCGFallbacks += endMixed[1] - beginMixed[1];
      statistics.mixedPCGIterations += endMixed[2] - beginMixed[2];
      statistics.mixedGPUCalls += endMixed[3] - beginMixed[3];
      statistics.mixedGPUFallbacks += endMixed[4] - beginMixed[4];
    }
#endif
#ifdef BUILD_MBX_GPU_PME
    if (facts.permanentOnly && (permanentOnlyCount() - noPolarization.before != 1 ||
                                statistics.gpuFrameworkCalls == frameworkBefore || terms[InducedElectrostatics] != 0.0))
      throw std::runtime_error("MBXPolarization=false did not execute permanent-only CO2 CUDA PME.");
#endif
    if (requireWaterSolve && fullWaterSolveCount() - waterSolvesBefore != 1)
      throw std::runtime_error(
          "Water scalar energy did not execute the full CUDA induction solve. "
          "Check CG, sixth-order PME, the orthorhombic cell, real-space cutoff, and GPU memory.");
    if (requireBulkCO2Solve && fullWaterSolveCount() - waterSolvesBefore != 1)
      throw std::runtime_error(
          "Bulk CO2 scalar energy did not execute the full CUDA induction solve. "
          "Check CG, sixth-order PME, the periodic cell, real-space cutoff, and GPU memory.");
    if (options.guestEwaldPermanent) ++statistics.guestEwaldSkipped;
    if (hostMode == Slot::HostMode::Field)
      hostContribution = 2.0 * slot.system.GetPermanentElectrostaticEnergyExternalFieldContribution();
    if (options.fieldSplit && !options.guestEwaldPermanent)
    {
      // MBX counts half of the permanent cross energy in its external-field getter.
      // Attribute -mu(total).E/2 by field source. This shares the mixed response,
      // and does not represent a second solve with the framework removed.
      auto& part = *options.fieldSplit;
      part.permanentHostGuest = hostContribution;
      part.valid = host.charges.empty() || (hostMode == Slot::HostMode::Field && facts.permanentOnly);
      if (splitFields)
      {
        const double scale = options.withoutInduction ? firstStepOfTheDipoles : 1.0;
        if (isFiniteDouble(fieldScope.values[0]))
        {
          part.inducedByHostField = fieldScope.values[0] / scale;
          part.solverCorrection = fieldScope.values[1] / scale;
          part.valid = true;
        }
        else if (fieldScope.cpuDipolesSafe && !externalField.empty())
        {
          std::vector<double> permanent, induced;
          slot.system.GetDipoles(permanent, induced);
          if (induced.size() == externalField.size())
          {
            double product = 0.0;
            for (std::size_t i = 0; i < induced.size(); ++i) product += induced[i] * externalField[i];
            part.inducedByHostField = -0.5 * constants::COULOMB * product / scale;
            part.valid = true;
          }
        }
      }
      if (!isFiniteDouble(part.inducedByHostField) || !isFiniteDouble(part.solverCorrection))
        throw std::runtime_error("Nonfinite MBX field decomposition");
    }
#ifdef BUILD_MBX_GPU_PME
    if (options.gpuWaterESP && waterESPEvaluations() - waterESPBefore != 1)
      throw std::runtime_error("Water ESP was requested but did not run exactly once. No PME fallback allowed.");
    if (requireESP && (espEvaluations() - espBefore != 1 || statistics.gpuFrameworkCalls == frameworkBefore))
      throw std::runtime_error(
          "MBXGPUCO2ESP requires a successful CUDA framework field and exactly one ESP evaluation.");
    if ((guess && guessCalls() == guessBefore) || (overlap && overlapCalls() == overlapBefore))
      throw std::runtime_error("The requested CUDA induction path did not execute.");
    if (molecularPCG && molecularPCGCalls() == pcgBefore)
      throw std::runtime_error("MBXGPUInductionMolecularPCG could not solve the requested configuration on CUDA");
    if (molecularPCG && (options.gpuFP32DefectCorrection || options.gpuHylleraasEnergy))
    {
      MBXPcgTrialDiagnostics trial{};
      getTrialPCG(&trial);
      if (!trial.completed || !std::isfinite(trial.residual2) || !std::isfinite(trial.energyCorrection))
        throw std::runtime_error("Missing or nonfinite GPU molecular PCG diagnostics.");
      ++statistics.experimentalPCGSolves;
      statistics.lastTrialResidual2 = trial.residual2;
      statistics.lastTrialEnergyCorrection = trial.energyCorrection;
      statistics.fp32InnerSteps += trial.innerSteps;
      statistics.fp32Corrections += trial.corrections;
      statistics.fp32Fallbacks += trial.fallbacks;
      statistics.experimentalMaxResidual2 = std::max(statistics.experimentalMaxResidual2, trial.residual2);
      statistics.maxAbsHylleraasCorrection =
          std::max(statistics.maxAbsHylleraasCorrection, std::abs(trial.energyCorrection));
    }
    statistics.gpuPMECalls += mbx_gpu_pme_call_count() - callsBefore;
#endif
  }
  catch (...)
  {
    // an MBX system that threw is not used again
    if (systemAtFault && !slots.empty()) slots.pop_front();
    throw;
  }
  if (useMemo)
  {
    if (remembered.size() >= maximumNumberOfMemos) remembered.pop_back();
    remembered.insert(remembered.begin(), Memo{configuration, terms, options.hostField, hostContribution,
                                               bareHostEnergy, gpuFramework, molecularPCG, localModes,
                                               options.fieldSplit ? std::optional{*options.fieldSplit} : std::nullopt});
  }
  if (hostGuestPermanent) *hostGuestPermanent = hostContribution;
  if (options.withoutInduction)
    measure.finish(statistics.perfSurrogateWallSeconds, &statistics.perfSurrogateTermSeconds);
  else
    measure.finish(statistics.perfExactWallSeconds, &statistics.perfExactTermSeconds, true);

  // Count uncached ESP calls only. Run the reference outside all trial GPU scopes and scalar timings.
  if (options.espValidationEvery && (options.gpuCO2ESP || options.gpuWaterESP) && !options.withoutInduction &&
      !options.guestEwaldPermanent && !options.espMeshCell && !options.allowNativeWaterClusters &&
      ++statistics.espEligible % options.espValidationEvery == 0)
  {
    const auto start = std::chrono::steady_clock::now();
    try
    {
      const Terms ref = referencePME(settings, host, bareHostEnergy, configuration, options.flexibleWater);
      const double difference =
          retainedEnergy(terms, options.flexibleWater) - retainedEnergy(ref, options.flexibleWater);
      const double permanent = terms[PermanentElectrostatics] - ref[PermanentElectrostatics];
      const double induced = terms[InducedElectrostatics] - ref[InducedElectrostatics];
      if (!isFiniteDouble(difference) || !isFiniteDouble(permanent) || !isFiniteDouble(induced))
        throw std::runtime_error("non-finite energy in ESP validation");
      statistics.espEnergy.observe(difference, options.espWarningThreshold);
      statistics.espPermanent.observe(permanent, options.espWarningThreshold);
      statistics.espInduced.observe(induced, options.espWarningThreshold);
    }
    catch (const std::exception& e)
    {
      if (++statistics.espReferenceFailures == 1)
        std::println(std::cerr, "MBX ESP validation warning: CPU PME reference failed ({})", e.what());
    }
    statistics.espReferenceSeconds += std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  }
  return terms;
}

MBXEngine::Terms MBXEngine::energyAndGradients(const std::string& settings, const Host& host, double bareHostEnergy,
                                               const Configuration& configuration, std::span<double> gradients,
                                               std::array<double, 9>& virial, bool withoutMutualInduction,
                                               bool withVirial, bool includeOneBody)
{
  const EvaluationMeasurement measure(*this);
  if (settings.find("raspa_permanent_only") != std::string::npos)
    throw std::invalid_argument("MBXPolarization=false is for scalar rigid-framework Monte Carlo only.");
  if (gradients.size() != configuration.xyz.size())
  {
    throw std::invalid_argument("[MBX]: three gradients per atom are required");
  }
  if (configuration.xyz.empty())
  {
    if (performanceTracking) ++statistics.perfEmptyGradient;
    return {};
  }
#ifdef BUILD_MBX_GPU_PME
  // Flexible water uses MBX charge derivatives and virtual-site forces for its molecular virial.
  // Also disable the generic reciprocal PME hook until the complete native gradient call returns.
  std::optional<GuestPMEScope> cpuGradient;
  if (includeOneBody) cpuGradient.emplace(MBXEngine::Options{}, false);
#endif
  // the memo holds energies only, and this evaluation is on the CPU: what is remembered stays as it is
  synchronize(*this, settings, host, gpuPME);
  if (!host.charges.empty() && !bareHost) bareHost = evaluateBareHost(this->settings, this->host, true);

  const Slot::HostMode hostMode = host.charges.empty() ? Slot::HostMode::None : Slot::HostMode::Charges;
  requireCoordinates(configuration);
  Terms terms{};
  try
  {
    Slot& slot = acquire(*this, configuration, hostMode, withoutMutualInduction);
    ++statistics.gradientCalls;
#if defined(__ELF__)
    const auto prior = raspa_generated_pip_gradient_calls ? raspa_generated_pip_gradient_calls() : 0;
#endif
    terms =
        evaluate(*this, slot, bareHostEnergy, gradients, withVirial ? &virial : nullptr, {}, nullptr, includeOneBody);
#if defined(__ELF__)
    if (raspa_generated_pip_gradient_calls)
      statistics.generatedGradientCalls += raspa_generated_pip_gradient_calls() - prior;
#endif
  }
  catch (...)
  {
    if (!slots.empty()) slots.pop_front();
    throw;
  }
  if (bareHost && withVirial)
  {
    for (std::size_t k = 0; k < 9; ++k) virial[k] -= (*bareHost)[k + 1];
  }
  measure.finish(statistics.perfGradientWallSeconds, &statistics.perfGradientTermSeconds);
  return terms;
}

MBXEngine::PressureStencil MBXEngine::pressureStencil(const std::string& settings, const Host& center,
                                                      const std::array<Host, 2>& endpoints, bool electrostaticMesh)
{
  bblock::System model;
  model.SetUpFromJson(settings);
  const auto cfg = model.GetJsonConfig().at("MBX");
  if (!cfg.at("grid_fftdim_elec").empty() || !cfg.at("grid_fftdim_disp").empty())
    return {.fallback = "native_explicit_mesh"};

  const double cutoff =
      std::max({model.GetRealspaceCutoff(), model.Get2bCutoff(), model.Get3bCutoff(), model.Get4bCutoff()});
  const double margin = 64 * std::numeric_limits<double>::epsilon();
  for (const Host& endpoint : endpoints)
    if (!hostFieldSupports(endpoint.cell, cutoff * (1.0 + margin))) return {.fallback = "native_cutoff_boundary"};

  // MBX uses BoxVecToBoxABCabc for both interactions and passes int(length*density) to serial helPME.
  const auto lengths = BoxVecToBoxABCabc(boxOf(center));
  const std::array endpointLengths{BoxVecToBoxABCabc(boxOf(endpoints[0])), BoxVecToBoxABCabc(boxOf(endpoints[1]))};
  PressureStencil result;
  for (std::size_t term = 0; term < 2; ++term)
  {
    const double density = cfg.at(term ? "grid_density_disp" : "grid_density_elec").get<double>();
    // (water ESP has a mesh of its own for the electrostatics: only the dispersion mesh has to stay fixed)
    if (term == 0 && !electrostaticMesh)
    {
      result.densities[0][0] = result.densities[1][0] = density;
      continue;
    }
    std::array<int, 3> request;
    for (std::size_t axis = 0; axis < 3; ++axis)
    {
      const double n = lengths[axis] * density;
      if (!(n >= 1 && n < std::numeric_limits<int>::max())) return {.fallback = "native_mesh_boundary"};
      request[axis] = static_cast<int>(n);
    }
    for (std::size_t side = 0; side < 2; ++side)
    {
      double lo = 0.0, hi = std::numeric_limits<double>::infinity();
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        const double length = endpointLengths[side][axis];
        lo = std::max(lo, request[axis] / length);
        hi = std::min(hi, (request[axis] + 1.0) / length);
      }
      if (!(hi - lo > margin * hi)) return {.fallback = "native_mesh_boundary"};
      const double adjusted = std::midpoint(lo, hi);
      for (std::size_t axis = 0; axis < 3; ++axis)
      {
        const double n = endpointLengths[side][axis] * adjusted;
        // Identical input sizes to helPME guarantee identical FFT dimensions even when helPME rounds up.
        if (!(n >= request[axis] && n < request[axis] + 1.0)) return {.fallback = "native_mesh_boundary"};
      }
      result.densities[side][term] = adjusted;
    }
  }
  return result;
}

// The GPU worker uses only a snapshot. Native MBX owns the mutable system until the two paths join.
static double periodicWaterTrimerDerivatives(const std::vector<double>& box, const std::vector<double>& xyz,
                                             const std::vector<std::size_t>& indices, std::vector<double>& gradients,
                                             std::array<double, 9>& virial, std::atomic_size_t* calls)
{
  const auto inverse = InvertUnitCell(box);
  const std::size_t waters = gradients.size() / 9;
  if (xyz.size() != 12 * waters) throw std::runtime_error("Unexpected MB-pol O,H,H,M site layout");
  if (indices.size() % 3 || std::ranges::any_of(indices, [waters](std::size_t i) { return i >= waters; }))
    throw std::runtime_error("Invalid native MBX trimer list");
  const std::size_t trimers = indices.size() / 3;
  struct Workspace
  {
    void* handle{};
    ~Workspace()
    {
      if (handle) raspa_gpu_water_trimer_workspace_release(handle);
    }
  } workspace;
  unsigned int capacity{};
  const auto desired = static_cast<unsigned int>(std::min<std::size_t>(768, trimers));
  if (raspa_gpu_water_trimer_workspace_create(desired, &capacity, &workspace.handle))
    throw std::runtime_error("Periodic CUDA water trimer could not initialize a device workspace");
  if (!trimers) return 0.0;
  if (!capacity || !workspace.handle) throw std::runtime_error("Invalid CUDA water trimer workspace");
  const std::size_t batchSize = capacity;
  constexpr std::size_t fields = 1 + 27 + 9;
  std::array<std::vector<double>, 3> coords;
  std::vector<double> packed(batchSize * 27), result(batchSize * fields);
  double energy{};
  for (std::size_t start = 0; start < trimers; start += batchSize)
  {
    const auto count = std::min(batchSize, trimers - start);
    for (std::size_t m = 0; m < 3; ++m)
    {
      coords[m].resize(9 * count);
      for (std::size_t i = 0; i < count; ++i)
        std::copy_n(xyz.data() + 12 * indices[3 * (start + i) + m], 9, coords[m].data() + 9 * i);
    }
    systools::GetCloseTrimerImage(box, inverse, 3, 3, 3, count, coords[0], coords[1], coords[2]);
    for (std::size_t i = 0; i < count; ++i)
      for (std::size_t m = 0; m < 3; ++m) std::copy_n(coords[m].data() + 9 * i, 9, packed.data() + 27 * i + 9 * m);
    const auto status = raspa_gpu_water_trimer_workspace_eval(workspace.handle, static_cast<unsigned int>(count),
                                                              packed.data(), result.data());
    if (status) throw std::runtime_error(std::format("CUDA periodic water 3B derivatives failed (status {})", status));
    for (std::size_t i = 0; i < count; ++i)
    {
      const auto* row = result.data() + fields * i;
      energy += row[0];
      for (std::size_t m = 0; m < 3; ++m)
        for (std::size_t k = 0; k < 9; ++k) gradients[9 * indices[3 * (start + i) + m] + k] += row[1 + 9 * m + k];
      for (std::size_t k = 0; k < 9; ++k) virial[k] += row[28 + k];
    }
    if (calls) calls->fetch_add(count, std::memory_order_relaxed);
  }
  return energy;
}

#include "water_pair_dispersion.inc"

// The periodic minimizer uses the pair and dispersion helpers defined above.
#include "water_minimization.inc"

double MBXEngine::fullEnergyAndGradients(const std::string& settings, const Host& host,
                                         const Configuration& configuration, std::span<double> gradients,
                                         bool isolatedCluster, std::atomic_size_t* gpuWaterTrimerCalls,
                                         std::array<double, 9>* virial, bool gpuPeriodicWater, unsigned waterTerms,
                                         std::array<double, 8>* waterStats)
{
  const EvaluationMeasurement measure(*this);
  if (gpuPeriodicWater)
  {
    if (isolatedCluster || configuration.runs.size() != 1 || configuration.runs[0].monomer != "h2o" ||
        configuration.runs[0].siteNames.size() != 3 ||
        configuration.xyz.size() != 9 * configuration.runs[0].numberOfMolecules)
      throw std::invalid_argument("Periodic CUDA trimer minimization requires a periodic box of pure MB-pol water");
    if (!raspa_gpu_water_trimer_workspace_create || !raspa_gpu_water_trimer_workspace_eval ||
        !raspa_gpu_water_trimer_workspace_release)
      throw std::runtime_error("Periodic CUDA trimer gradient/virial entry point is unavailable");
  }
  else if (gpuWaterTrimerCalls)
  {
    if (!isolatedCluster || configuration.runs.size() != 1 || configuration.runs[0].monomer != "h2o" ||
        configuration.runs[0].numberOfMolecules != 3 || configuration.runs[0].siteNames.size() != 3 ||
        configuration.xyz.size() != 27)
      throw std::invalid_argument("MBXMinimizationGPUWaterTrimer requires exactly three isolated H2O molecules");
    if (!raspa_gpu_water_trimer_energy_gradient)
      throw std::runtime_error("CUDA water-trimer energy/gradient entry point is unavailable; load the CUDA companion");
  }
  if (!host.charges.empty() || !host.xyz.empty())
    throw std::invalid_argument("Full MBX minimization requires a molecular box without framework charges");
  requireCoordinates(configuration);
  if (gradients.size() != configuration.xyz.size())
    throw std::invalid_argument("Full MBX minimization requires three Cartesian gradients per real atom");
  if (configuration.xyz.empty())
  {
    if (virial) virial->fill(0.0);
    if (performanceTracking) ++statistics.perfEmptyGradient;
    return 0.0;
  }

  synchronize(*this, settings, host, false);
  try
  {
    Slot::HostMode boundary = isolatedCluster ? Slot::HostMode::Cluster : Slot::HostMode::None;
    if (gpuPeriodicWater)
      boundary = Slot::HostMode::PeriodicGPUWaterTrimer;
    else if (gpuWaterTrimerCalls)
      boundary = Slot::HostMode::ClusterGPUWaterTrimer;
    Slot& slot = acquire(*this, configuration, boundary, false);
    slot.system.ResetDipoleHistory();
    if (waterTerms)
    {
      if (isolatedCluster || (waterTerms & ~15u) || ((waterTerms & 8u) && !(waterTerms & 4u)))
        throw std::invalid_argument("Invalid periodic water derivative options");
      std::array<double, 8> scratch{};
      std::vector<double> grad(gradients.size());
      std::array<double, 9> vir{};
      const double value = periodicWaterDerivatives(slot.system, waterTerms, gpuPeriodicWater, gpuWaterTrimerCalls,
                                                    grad, vir, waterStats ? *waterStats : scratch);
      if (!isFiniteDouble(value) || !std::ranges::all_of(grad, isFiniteDouble) ||
          !std::ranges::all_of(vir, isFiniteDouble))
        throw std::runtime_error("Invalid water derivative or energy");
      std::ranges::copy(grad, gradients.begin());
      if (virial) *virial = vir;
      ++statistics.gradientCalls;
      measure.finish(statistics.perfGradientWallSeconds);
      return value;
    }
    double total{};
    std::vector<double> trimerGradient;
    std::array<double, 9> trimerVirial{};
    if (gpuPeriodicWater)
    {
      // acquire() has already applied the periodic boundary and built virtual sites.
      // Take a copy in input order before Energy() resets the native neighbor lists.
      const auto box = slot.system.GetBox();
      const auto xyz = slot.system.GetXyz();
      const auto indices = slot.system.GetPairList(3, slot.system.Get3bCutoff(), 0, gradients.size() / 9, false);
      trimerGradient.resize(gradients.size());
      // Keep CUDA on the caller's selected device. The future joins even on a CUDA exception.
      auto native = std::async(std::launch::async, [&slot] { return slot.system.Energy(true); });
      const double threeBody =
          periodicWaterTrimerDerivatives(box, xyz, indices, trimerGradient, trimerVirial, gpuWaterTrimerCalls);
      total = native.get() + threeBody;
    }
    else
    {
      total = slot.system.Energy(true);
    }
    auto nativeGradient = slot.system.GetRealGrads();
    std::array<double, 9> totalVirial{};
    if (virial)
    {
      const auto nativeVirial = slot.system.GetVirial();
      if (nativeVirial.size() != 9) throw std::runtime_error("Native MBX returned an invalid virial");
      std::ranges::copy(nativeVirial, totalVirial.begin());
    }
    if (nativeGradient.size() != gradients.size()) throw std::runtime_error("Native MBX returned invalid gradients");
    if (gpuPeriodicWater)
    {
      for (std::size_t i = 0; i < nativeGradient.size(); ++i) nativeGradient[i] += trimerGradient[i];
      if (virial)
        for (std::size_t i = 0; i < totalVirial.size(); ++i) totalVirial[i] += trimerVirial[i];
    }
    else if (gpuWaterTrimerCalls)
    {
      // Native MBX chooses the triplet and its center/tag order using the configured spatial cutoff.
      std::vector<std::size_t> indices;
      systools::AddClusters(3, slot.system.Get3bCutoff(), {0, 1, 2}, 3, false, {}, {}, configuration.xyz, {0, 3, 6},
                            {1, 1, 1}, {1, 2, 3, 4, 5, 6, 7, 8, 9}, indices, false);
      if (!indices.empty())
      {
        if (indices.size() != 3) throw std::runtime_error("Native MBX produced an invalid isolated trimer list");
        std::array<double, 27> xyz{}, derivative{};
        for (std::size_t m = 0; m < 3; ++m)
          std::copy_n(configuration.xyz.data() + 9 * indices[m], 9, xyz.data() + 9 * m);
        double energy{};
        const int error = raspa_gpu_water_trimer_energy_gradient(xyz.data(), &energy, derivative.data());
        if (error) throw std::runtime_error(std::format("CUDA water-trimer energy/gradient failed (status {})", error));
        gpuWaterTrimerCalls->fetch_add(1, std::memory_order_relaxed);
        total += energy;
        if (virial)
          for (std::size_t a = 0; a < 3; ++a)
            for (std::size_t b = a; b < 3; ++b)
            {
              double value{};
              for (std::size_t atom = 0; atom < 9; ++atom) value -= xyz[3 * atom + a] * derivative[3 * atom + b];
              totalVirial[3 * a + b] += value;
              if (a != b) totalVirial[3 * b + a] += value;
            }
        for (std::size_t m = 0; m < 3; ++m)
          for (std::size_t k = 0; k < 9; ++k) nativeGradient[9 * indices[m] + k] += derivative[9 * m + k];
      }
    }
    if (!isFiniteDouble(total) || !std::ranges::all_of(nativeGradient, isFiniteDouble) ||
        (virial && !std::ranges::all_of(totalVirial, isFiniteDouble)))
      throw std::runtime_error("Invalid native MBX energy or Cartesian gradients during minimization");
    if (virial) *virial = totalVirial;
    std::ranges::copy(nativeGradient, gradients.begin());
    ++statistics.gradientCalls;
    measure.finish(statistics.perfGradientWallSeconds);
    return total;
  }
  catch (...)
  {
    if (!slots.empty()) slots.pop_front();
    throw;
  }
}

bool MBXEngine::symmetricDipoleVirial()
{
#if defined(__ELF__)
  return mbx_symmetric_dipole_virial_v1 && mbx_symmetric_dipole_virial_v1() == 1;
#else
  return false;
#endif
}

std::array<std::array<int, 3>, 2> MBXEngine::minimizationMeshes(const std::string& settings, const Host& initialHost)
{
  bblock::System probe;
  probe.SetUpFromJson(settings);
  const auto parameters = probe.GetJsonConfig().at("MBX");
  const bool electrostatics =
      parameters.at("alpha_ewald_elec").get<double>() > 0.0 && parameters.at("grid_fftdim_elec").empty();
  const bool dispersion =
      parameters.at("alpha_ewald_disp").get<double>() > 0.0 && parameters.at("grid_fftdim_disp").empty();
  if (!electrostatics && !dispersion) return {};

  // The native grid getter uses the same helPME setup for both box IDs. Box 1 lets the probe
  // supply its lattice to both term objects without evaluating dummy particles to initialize box 0.
  probe.SetBoxPMElocal(boxOf(initialHost));
  probe.SetPeriodicity(true);
  // Electrostatics::Initialize resets the internal PME defaults after the first JSON parse.
  // Restore the parsed values on each term, as GetElectrostatics/GetDispersion do for a live system.
  probe.SetEwaldElectrostatics(parameters.at("alpha_ewald_elec").get<double>(),
                               parameters.at("grid_density_elec").get<double>(),
                               parameters.at("spline_order_elec").get<int>());
  probe.SetEwaldDispersion(parameters.at("alpha_ewald_disp").get<double>(),
                           parameters.at("grid_density_disp").get<double>(),
                           parameters.at("spline_order_disp").get<int>());
  std::array<std::array<int, 3>, 2> resolved{};
  const auto store = [&](std::size_t term, std::vector<int> grid)
  {
    if (grid.size() != 3 || std::ranges::min(grid) <= 0)
      throw std::runtime_error("MBX could not resolve the initial PME grid");
    for (int& n : grid)
    {
      if (n % 2 == 0) continue;
      // Serial MBX accepts its automatically chosen odd mesh but disallows an explicit odd mesh.
      // Round only such axes upward to the first even 2,3,5,7-smooth dimension.
      for (;;)
      {
        if (n == std::numeric_limits<int>::max()) throw std::overflow_error("MBX fixed grid exceeds INT_MAX");
        ++n;
        if (n % 2) continue;
        int rest = n;
        for (int prime : {2, 3, 5, 7})
          while (rest % prime == 0) rest /= prime;
        if (rest == 1) break;
      }
    }
    std::ranges::copy(grid, resolved[term].begin());
  };
  if (electrostatics) store(0, probe.GetFFTDimensionElectrostatics(1));
  if (dispersion) store(1, probe.GetFFTDimensionDispersion(1));
  return resolved;
}

double MBXEngine::waterDeformation(const std::array<double, 9>& xyz)
{
#ifdef RASPA_LOCAL_1B_NATIVE_DISPATCH
  std::vector<std::size_t> outOfRange;
  const double value = e1b::get_1b_energy("h2o", 1, {xyz.begin(), xyz.end()}, outOfRange);
  // Define the auxiliary potential for every configuration, including out-of-range monomers.
  // The subsequent MBX target evaluation still makes its own physical validity checks.
  return outOfRange.empty() && std::isfinite(value) ? value : 0.0;
#else
  (void)xyz;
  throw std::runtime_error("MBXWaterOneBodyDA requires the native MBX energy1b header");
#endif
}

double MBXEngine::largestCutOff(const std::string& settings)
{
  if (!cutOff || cutOff->first != settings)
  {
    bblock::System probe;
    probe.SetUpFromJson(settings);
    cutOff = {settings, std::max({probe.GetRealspaceCutoff(), probe.Get2bCutoff(), probe.Get3bCutoff(),
                                  probe.Get4bCutoff()})};
  }
  return cutOff->second;
}

double MBXEngine::waterESPMaximumCellLength(const std::string& settings)
{
  // The fixed water ESP mesh (water_esp.cuh: meshSize 20, splitC 16.5) needs splitC L < pi r_c meshSize per axis.
  constexpr double meshSize = 20.0, splitC = 16.5;
  thread_local std::optional<std::pair<std::string, double>> last;
  if (!last || last->first != settings)
  {
    bblock::System probe;
    probe.SetUpFromJson(settings);
    last = {settings, std::numbers::pi * probe.GetRealspaceCutoff() * meshSize / splitC};
  }
  return last->second;
}

double MBXEngine::bareHostEnergy(const std::string& settings, const Host& host)
{
  Host cleaned = host;
  cleaned.cell = cleanedCell(host.cell);
  return evaluateBareHost(settings, cleaned, false)[0];
}

void MBXEngine::forgetEnergies()
{
  for (std::vector<Memo>& remembered : memo) remembered.clear();
  co2Clusters.reset();
  acceptedPairs.reset();
  for (Slot& slot : slots)
  {
    slot.monomerLedger = {};
    slot.waterClusters = {};
    slot.waterTrimers = {};
  }
  // The sums of the guest Ewald reference hold the rounding of every accepted change: they are made from all sites
  // at the next energy, as the run that reads the restart file makes them.
  if (guestReference)
  {
    guestReference->current.reset();
    guestReference->pending.reset();
  }
#ifdef MBX_HAS_RASPA_MC_DISPERSION_FORGET
  // (gpu-pme/dispersion/mc_dispersion.inc; an installation of an earlier preparation does not have it)
  raspa_mbx_mc_dispersion_forget();
#endif
}

void MBXEngine::clear()
{
  const Statistics kept = statistics;
  const bool tracking = performanceTracking;
  *this = MBXEngine();
  performanceTracking = tracking;
  statistics = kept;
#ifdef MBX_HAS_RASPA_MC_DISPERSION_FORGET
  // (the dispersion of MBX keeps its energies with the thread, not with this engine)
  raspa_mbx_mc_dispersion_forget();
#endif
}

MBXEngine::Statistics& MBXEngine::Statistics::operator+=(const Statistics& other) noexcept
{
  exactCalls += other.exactCalls;
  waterTrimerUpdates += other.waterTrimerUpdates;
  waterTrimerRebuilds += other.waterTrimerRebuilds;
  waterTrimerOldTerms += other.waterTrimerOldTerms;
  waterTrimerNewTerms += other.waterTrimerNewTerms;
  co2ClusterUpdates += other.co2ClusterUpdates;
  co2ClusterRebuilds += other.co2ClusterRebuilds;
  for (std::size_t i = 0; i < genericReused.size(); ++i)
  {
    genericGenerated[i] += other.genericGenerated[i];
    genericReused[i] += other.genericReused[i];
    genericEvaluated[i] += other.genericEvaluated[i];
    genericFallbacks[i] += other.genericFallbacks[i];
  }
  pairUpdates += other.pairUpdates;
  pairRebuilds += other.pairRebuilds;
  pairOldPairsReused += other.pairOldPairsReused;
  pairNewPairsEvaluated += other.pairNewPairsEvaluated;
  pairGpuUpdates += other.pairGpuUpdates;
  pairGpuRebuilds += other.pairGpuRebuilds;
  pairFallbacks += other.pairFallbacks;
  pairRetainedFront += other.pairRetainedFront;
  pairRestoredSlots += other.pairRestoredSlots;
  packedTermCalls += other.packedTermCalls;
  packedEvaluations += other.packedEvaluations;
  packedSingleTransfer += other.packedSingleTransfer;
  packedSingleAllFour += other.packedSingleAllFour;
  packedEmpty += other.packedEmpty;
  packedMultipleTransfers += other.packedMultipleTransfers;
  evalGraphBuilds += other.evalGraphBuilds;
  evalGraphLaunches += other.evalGraphLaunches;
  evalGraphReplays += other.evalGraphReplays;
  evalGraphPartial += other.evalGraphPartial;
  evalGraphRejected += other.evalGraphRejected;
  realDispFull += other.realDispFull;
  realDispGPUBases += other.realDispGPUBases;
  realDispNativeBaseFallbacks += other.realDispNativeBaseFallbacks;
  realDispUpdates += other.realDispUpdates;
  realDispGPUDeltas += other.realDispGPUDeltas;
  realDispGPUFallbacks += other.realDispGPUFallbacks;
  realDispGPUNative += other.realDispGPUNative;
  realDispHits += other.realDispHits;
  realDispUnsupported += other.realDispUnsupported;
  recipDispIncremental += other.recipDispIncremental;
  recipDispRebases += other.recipDispRebases;
  recipDispWhole += other.recipDispWhole;
  recipDispGPUDeltas += other.recipDispGPUDeltas;
  recipDispGPUBases += other.recipDispGPUBases;
  recipDispGPUWhole += other.recipDispGPUWhole;
  recipDispGPUFallbacks += other.recipDispGPUFallbacks;
  recipDispGPUSelf += other.recipDispGPUSelf;
  pcgCalls += other.pcgCalls;
  pcgIterations += other.pcgIterations;
  pcgResidualReplacements += other.pcgResidualReplacements;
  warmStartHits += other.warmStartHits;
  warmStartCold += other.warmStartCold;
  warmStartPredicted += other.warmStartPredicted;
  pcgGraphCaptures += other.pcgGraphCaptures;
  pcgGraphReplays += other.pcgGraphReplays;
  pcgGraphFallbacks += other.pcgGraphFallbacks;
  pcgHostPolls += other.pcgHostPolls;
  condGraphCaptures += other.condGraphCaptures;
  condGraphLaunches += other.condGraphLaunches;
  condGraphActiveSteps += other.condGraphActiveSteps;
  condGraphReadbacks += other.condGraphReadbacks;
  pcgDeviceChecks += other.pcgDeviceChecks;
  residentPartialUploads += other.residentPartialUploads;
  residentSiteCopies += other.residentSiteCopies;
  permanentFieldOverlaps += other.permanentFieldOverlaps;
  waterClusterUpdates += other.waterClusterUpdates;
  waterClusterRebuilds += other.waterClusterRebuilds;
  waterGPURebuilds += other.waterGPURebuilds;
  waterGPURebuildDimers += other.waterGPURebuildDimers;
  surrogateCalls += other.surrogateCalls;
  exactHits += other.exactHits;
  surrogateHits += other.surrogateHits;
  fieldBuilds += other.fieldBuilds;
  fieldCalls += other.fieldCalls;
  siteEvaluations += other.siteEvaluations;
  siteHits += other.siteHits;
  guestEwaldCalls += other.guestEwaldCalls;
  guestEwaldSkipped += other.guestEwaldSkipped;
  guestEwaldRebuilds += other.guestEwaldRebuilds;
  guestEwaldCommits += other.guestEwaldCommits;
  guestEwaldTrials += other.guestEwaldTrials;
  gradientCalls += other.gradientCalls;
  mixedPCGCalls += other.mixedPCGCalls;
  mixedPCGFallbacks += other.mixedPCGFallbacks;
  mixedPCGIterations += other.mixedPCGIterations;
  mixedGPUCalls += other.mixedGPUCalls;
  mixedGPUFallbacks += other.mixedGPUFallbacks;
  generatedGradientCalls += other.generatedGradientCalls;
  rebuilds += other.rebuilds;
  reuses += other.reuses;
  gpuPMECalls += other.gpuPMECalls;
  gpuFrameworkCalls += other.gpuFrameworkCalls;
  gpuFrameworkFallbacks += other.gpuFrameworkFallbacks;
  perfExactWallSeconds += other.perfExactWallSeconds;
  perfHitWallSeconds += other.perfHitWallSeconds;
  perfSurrogateWallSeconds += other.perfSurrogateWallSeconds;
  perfGradientWallSeconds += other.perfGradientWallSeconds;
  perfEmptyExact += other.perfEmptyExact;
  perfEmptySurrogate += other.perfEmptySurrogate;
  perfEmptyGradient += other.perfEmptyGradient;
  perfSCFSolves += other.perfSCFSolves;
  perfSCFIterations += other.perfSCFIterations;
  perfPinWindows += other.perfPinWindows;
  perfPinnedQueries += other.perfPinnedQueries;
  perfSCFCounterAvailable |= other.perfSCFCounterAvailable;
  if (other.experimentalPCGSolves)
  {
    lastTrialResidual2 = other.lastTrialResidual2;
    lastTrialEnergyCorrection = other.lastTrialEnergyCorrection;
  }
  experimentalPCGSolves += other.experimentalPCGSolves;
  fp32InnerSteps += other.fp32InnerSteps;
  fp32Corrections += other.fp32Corrections;
  fp32Fallbacks += other.fp32Fallbacks;
  experimentalMaxResidual2 = std::max(experimentalMaxResidual2, other.experimentalMaxResidual2);
  maxAbsHylleraasCorrection = std::max(maxAbsHylleraasCorrection, other.maxAbsHylleraasCorrection);
  espEligible += other.espEligible;
  espReferenceFailures += other.espReferenceFailures;
  espReferenceSeconds += other.espReferenceSeconds;
  espEnergy += other.espEnergy;
  espPermanent += other.espPermanent;
  espInduced += other.espInduced;
  espDeltaU += other.espDeltaU;
  for (std::size_t i = 0; i < seconds.size(); ++i)
  {
    seconds[i] += other.seconds[i];
    perfExactTermSeconds[i] += other.perfExactTermSeconds[i];
    perfSurrogateTermSeconds[i] += other.perfSurrogateTermSeconds[i];
    perfGradientTermSeconds[i] += other.perfGradientTermSeconds[i];
  }
  return *this;
}

MBXEngine::Statistics MBXEngine::Statistics::since(const Statistics& baseline) const noexcept
{
  constexpr auto sub = [](std::size_t cur, std::size_t base) noexcept { return cur >= base ? cur - base : 0uz; };
  Statistics out{};
  out.exactCalls = sub(exactCalls, baseline.exactCalls);
  out.surrogateCalls = sub(surrogateCalls, baseline.surrogateCalls);
  out.exactHits = sub(exactHits, baseline.exactHits);
  out.surrogateHits = sub(surrogateHits, baseline.surrogateHits);
  out.waterClusterUpdates = sub(waterClusterUpdates, baseline.waterClusterUpdates);
  out.waterClusterRebuilds = sub(waterClusterRebuilds, baseline.waterClusterRebuilds);
  out.waterGPURebuilds = sub(waterGPURebuilds, baseline.waterGPURebuilds);
  out.waterGPURebuildDimers = sub(waterGPURebuildDimers, baseline.waterGPURebuildDimers);
  out.waterTrimerUpdates = sub(waterTrimerUpdates, baseline.waterTrimerUpdates);
  out.waterTrimerRebuilds = sub(waterTrimerRebuilds, baseline.waterTrimerRebuilds);
  out.waterTrimerOldTerms = sub(waterTrimerOldTerms, baseline.waterTrimerOldTerms);
  out.waterTrimerNewTerms = sub(waterTrimerNewTerms, baseline.waterTrimerNewTerms);
  out.co2ClusterUpdates = sub(co2ClusterUpdates, baseline.co2ClusterUpdates);
  out.co2ClusterRebuilds = sub(co2ClusterRebuilds, baseline.co2ClusterRebuilds);
  for (std::size_t i = 0; i < genericReused.size(); ++i)
  {
    out.genericReused[i] = sub(genericReused[i], baseline.genericReused[i]);
    out.genericEvaluated[i] = sub(genericEvaluated[i], baseline.genericEvaluated[i]);
    out.genericFallbacks[i] = sub(genericFallbacks[i], baseline.genericFallbacks[i]);
    out.genericGenerated[i] = sub(genericGenerated[i], baseline.genericGenerated[i]);
  }
  out.mixedPCGCalls = sub(mixedPCGCalls, baseline.mixedPCGCalls);
  out.mixedPCGFallbacks = sub(mixedPCGFallbacks, baseline.mixedPCGFallbacks);
  out.mixedPCGIterations = sub(mixedPCGIterations, baseline.mixedPCGIterations);
  out.mixedGPUCalls = sub(mixedGPUCalls, baseline.mixedGPUCalls);
  out.mixedGPUFallbacks = sub(mixedGPUFallbacks, baseline.mixedGPUFallbacks);
  out.generatedGradientCalls = sub(generatedGradientCalls, baseline.generatedGradientCalls);
  out.pairUpdates = sub(pairUpdates, baseline.pairUpdates);
  out.pairRebuilds = sub(pairRebuilds, baseline.pairRebuilds);
  out.pairOldPairsReused = sub(pairOldPairsReused, baseline.pairOldPairsReused);
  out.pairNewPairsEvaluated = sub(pairNewPairsEvaluated, baseline.pairNewPairsEvaluated);
  out.pairGpuUpdates = sub(pairGpuUpdates, baseline.pairGpuUpdates);
  out.pairGpuRebuilds = sub(pairGpuRebuilds, baseline.pairGpuRebuilds);
  out.pairFallbacks = sub(pairFallbacks, baseline.pairFallbacks);
  out.pairRetainedFront = sub(pairRetainedFront, baseline.pairRetainedFront);
  out.pairRestoredSlots = sub(pairRestoredSlots, baseline.pairRestoredSlots);
  out.packedTermCalls = sub(packedTermCalls, baseline.packedTermCalls);
  out.packedEvaluations = sub(packedEvaluations, baseline.packedEvaluations);
  out.packedSingleTransfer = sub(packedSingleTransfer, baseline.packedSingleTransfer);
  out.packedSingleAllFour = sub(packedSingleAllFour, baseline.packedSingleAllFour);
  out.packedEmpty = sub(packedEmpty, baseline.packedEmpty);
  out.packedMultipleTransfers = sub(packedMultipleTransfers, baseline.packedMultipleTransfers);
  out.evalGraphBuilds = sub(evalGraphBuilds, baseline.evalGraphBuilds);
  out.evalGraphLaunches = sub(evalGraphLaunches, baseline.evalGraphLaunches);
  out.evalGraphReplays = sub(evalGraphReplays, baseline.evalGraphReplays);
  out.evalGraphPartial = sub(evalGraphPartial, baseline.evalGraphPartial);
  out.evalGraphRejected = sub(evalGraphRejected, baseline.evalGraphRejected);
  out.realDispFull = sub(realDispFull, baseline.realDispFull);
  out.realDispGPUBases = sub(realDispGPUBases, baseline.realDispGPUBases);
  out.realDispNativeBaseFallbacks = sub(realDispNativeBaseFallbacks, baseline.realDispNativeBaseFallbacks);
  out.realDispUpdates = sub(realDispUpdates, baseline.realDispUpdates);
  out.realDispGPUDeltas = sub(realDispGPUDeltas, baseline.realDispGPUDeltas);
  out.realDispGPUFallbacks = sub(realDispGPUFallbacks, baseline.realDispGPUFallbacks);
  out.realDispGPUNative = sub(realDispGPUNative, baseline.realDispGPUNative);
  out.realDispHits = sub(realDispHits, baseline.realDispHits);
  out.realDispUnsupported = sub(realDispUnsupported, baseline.realDispUnsupported);
  out.recipDispIncremental = sub(recipDispIncremental, baseline.recipDispIncremental);
  out.recipDispRebases = sub(recipDispRebases, baseline.recipDispRebases);
  out.recipDispWhole = sub(recipDispWhole, baseline.recipDispWhole);
  out.recipDispGPUDeltas = sub(recipDispGPUDeltas, baseline.recipDispGPUDeltas);
  out.recipDispGPUBases = sub(recipDispGPUBases, baseline.recipDispGPUBases);
  out.recipDispGPUWhole = sub(recipDispGPUWhole, baseline.recipDispGPUWhole);
  out.recipDispGPUFallbacks = sub(recipDispGPUFallbacks, baseline.recipDispGPUFallbacks);
  out.recipDispGPUSelf = sub(recipDispGPUSelf, baseline.recipDispGPUSelf);
  out.pcgCalls = sub(pcgCalls, baseline.pcgCalls);
  out.pcgIterations = sub(pcgIterations, baseline.pcgIterations);
  out.pcgResidualReplacements = sub(pcgResidualReplacements, baseline.pcgResidualReplacements);
  out.warmStartHits = sub(warmStartHits, baseline.warmStartHits);
  out.warmStartCold = sub(warmStartCold, baseline.warmStartCold);
  out.warmStartPredicted = sub(warmStartPredicted, baseline.warmStartPredicted);
  out.pcgGraphCaptures = sub(pcgGraphCaptures, baseline.pcgGraphCaptures);
  out.pcgGraphReplays = sub(pcgGraphReplays, baseline.pcgGraphReplays);
  out.pcgGraphFallbacks = sub(pcgGraphFallbacks, baseline.pcgGraphFallbacks);
  out.pcgHostPolls = sub(pcgHostPolls, baseline.pcgHostPolls);
  out.condGraphCaptures = sub(condGraphCaptures, baseline.condGraphCaptures);
  out.condGraphLaunches = sub(condGraphLaunches, baseline.condGraphLaunches);
  out.condGraphActiveSteps = sub(condGraphActiveSteps, baseline.condGraphActiveSteps);
  out.condGraphReadbacks = sub(condGraphReadbacks, baseline.condGraphReadbacks);
  out.pcgDeviceChecks = sub(pcgDeviceChecks, baseline.pcgDeviceChecks);
  out.residentPartialUploads = sub(residentPartialUploads, baseline.residentPartialUploads);
  out.residentSiteCopies = sub(residentSiteCopies, baseline.residentSiteCopies);
  out.permanentFieldOverlaps = sub(permanentFieldOverlaps, baseline.permanentFieldOverlaps);
  out.fieldBuilds = sub(fieldBuilds, baseline.fieldBuilds);
  out.fieldCalls = sub(fieldCalls, baseline.fieldCalls);
  out.siteEvaluations = sub(siteEvaluations, baseline.siteEvaluations);
  out.siteHits = sub(siteHits, baseline.siteHits);
  out.guestEwaldCalls = sub(guestEwaldCalls, baseline.guestEwaldCalls);
  out.guestEwaldSkipped = sub(guestEwaldSkipped, baseline.guestEwaldSkipped);
  out.guestEwaldRebuilds = sub(guestEwaldRebuilds, baseline.guestEwaldRebuilds);
  out.guestEwaldCommits = sub(guestEwaldCommits, baseline.guestEwaldCommits);
  out.guestEwaldTrials = sub(guestEwaldTrials, baseline.guestEwaldTrials);
  out.gradientCalls = sub(gradientCalls, baseline.gradientCalls);
  out.rebuilds = sub(rebuilds, baseline.rebuilds);
  out.reuses = sub(reuses, baseline.reuses);
  out.gpuPMECalls = sub(gpuPMECalls, baseline.gpuPMECalls);
  out.gpuFrameworkCalls = sub(gpuFrameworkCalls, baseline.gpuFrameworkCalls);
  out.gpuFrameworkFallbacks = sub(gpuFrameworkFallbacks, baseline.gpuFrameworkFallbacks);
  out.perfSCFSolves = sub(perfSCFSolves, baseline.perfSCFSolves);
  out.perfSCFIterations = sub(perfSCFIterations, baseline.perfSCFIterations);
  out.perfPinWindows = sub(perfPinWindows, baseline.perfPinWindows);
  out.perfPinnedQueries = sub(perfPinnedQueries, baseline.perfPinnedQueries);
  out.perfEmptyExact = sub(perfEmptyExact, baseline.perfEmptyExact);
  out.perfEmptySurrogate = sub(perfEmptySurrogate, baseline.perfEmptySurrogate);
  out.perfEmptyGradient = sub(perfEmptyGradient, baseline.perfEmptyGradient);
  out.perfSCFCounterAvailable = perfSCFCounterAvailable;
  out.perfExactWallSeconds = std::max(0.0, perfExactWallSeconds - baseline.perfExactWallSeconds);
  out.perfHitWallSeconds = std::max(0.0, perfHitWallSeconds - baseline.perfHitWallSeconds);
  out.perfSurrogateWallSeconds = std::max(0.0, perfSurrogateWallSeconds - baseline.perfSurrogateWallSeconds);
  out.perfGradientWallSeconds = std::max(0.0, perfGradientWallSeconds - baseline.perfGradientWallSeconds);
  for (std::size_t i = 0; i < seconds.size(); ++i)
  {
    out.seconds[i] = std::max(0.0, seconds[i] - baseline.seconds[i]);
    out.perfExactTermSeconds[i] = std::max(0.0, perfExactTermSeconds[i] - baseline.perfExactTermSeconds[i]);
    out.perfSurrogateTermSeconds[i] = std::max(0.0, perfSurrogateTermSeconds[i] - baseline.perfSurrogateTermSeconds[i]);
    out.perfGradientTermSeconds[i] = std::max(0.0, perfGradientTermSeconds[i] - baseline.perfGradientTermSeconds[i]);
  }
  return out;
}

MBXEngine::MBXEngine() = default;
MBXEngine::~MBXEngine() = default;
MBXEngine::MBXEngine(MBXEngine&& other) noexcept = default;
MBXEngine& MBXEngine::operator=(MBXEngine&& other) noexcept = default;

MBXEngine::MBXEngine(const MBXEngine& other)
    : performanceTracking(other.performanceTracking),
      settings(other.settings),
      host(other.host),
      environment(other.environment),
      gpuPME(other.gpuPME),
      facts(other.facts),
      hostField(other.hostField),
      siteFields(other.siteFields),
      memo(other.memo),
      bareHost(other.bareHost),
      statistics(other.statistics),
      slots()
{
}

MBXEngine& MBXEngine::operator=(const MBXEngine& other)
{
  if (this == &other) return *this;
  deviceField.reset();
  co2Clusters.reset();
  acceptedPairs.reset();
  performanceTracking = other.performanceTracking;
  settings = other.settings;
  host = other.host;
  environment = other.environment;
  gpuPME = other.gpuPME;
  facts = other.facts;
  hostField = other.hostField;
  siteFields = other.siteFields;
  memo = other.memo;
  bareHost = other.bareHost;
  statistics = other.statistics;
  slots.clear();
  guestReference.reset();
  return *this;
}
