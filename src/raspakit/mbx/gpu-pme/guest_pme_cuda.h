// Part of RASPA3 (MIT license), src/raspakit/mbx/gpu-pme. prepare.py copies this file into a working copy of
// MBX 1.4.0 (commit 0e01b75), and MBX installs it with its headers. It declares the interface between the
// patched MBX (the helPME bridge guest_pme_bridge.inc and the full electrostatics mbx_full_solver.hpp) and the
// optional CUDA companion library libmbx_guest_pme_cuda. This header does not require the CUDA SDK.
#ifndef MBX_GUEST_PME_CUDA_H
#define MBX_GUEST_PME_CUDA_H

#include <cstdlib>
#include <cstring>
#include <stdexcept>

namespace mbx_gpu {
inline bool fullSetupReuse() {
    const char* value = std::getenv("MBX_GPU_FULL_SETUP_REUSE");
    if (!value || std::strcmp(value, "1") == 0) return true;
    if (std::strcmp(value, "0") == 0) return false;
    throw std::invalid_argument("MBX_GPU_FULL_SETUP_REUSE must be 0 or 1");
}
}  // namespace mbx_gpu

// Increase this number when a declaration below or its meaning changes. The patched MBX, the companion and
// RASPA must use the same value. The bridge compares it with mbx_gpu_pme_library_version() before each
// device call.
#define MBX_GPU_PME_ABI_VERSION 2

// The patched MBX imports the companion functions that it calls as weak symbols. If no loaded library defines
// them, their addresses are null and MBX uses its CPU path. Thus a CPU-only use of the patched MBX does not
// need the companion or the CUDA runtime. The companion defines MBX_GPU_PME_COMPANION before it includes
// this file, so that its definitions are strong.
// (not for COFF: clang-cl defines __clang__, and a weak declaration there is not a weak import)
#if !defined(MBX_GPU_PME_COMPANION) && (defined(__GNUC__) || defined(__clang__)) && !defined(_WIN32)
#define MBX_GPU_PME_IMPORT __attribute__((weak))
#else
#define MBX_GPU_PME_IMPORT
#endif

// Defined by the companion.
extern "C" void mbx_gpu_pme_require_device();
extern "C" int mbx_gpu_pme_set_enabled(int enabled) noexcept;
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_pme_is_enabled() noexcept;
// Device calls that this host thread completed: each reciprocal call of the bridge and each evaluation of
// the full GPU electrostatics.
extern "C" unsigned long long mbx_gpu_pme_call_count() noexcept;
// MBX_GPU_PME_ABI_VERSION of the companion.
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_pme_library_version() noexcept;

// Full GPU electrostatics (full-electrostatics/full_water.cu and full_co2.cu in the companion). The patched
// MBX calls them from mbx_full_dispatch.inc only. All pointers refer to host memory.
extern "C" MBX_GPU_PME_IMPORT bool mbx_full_water_reserve_pairs(int sites);
extern "C" MBX_GPU_PME_IMPORT bool mbx_full_co2_reserve_pairs(int sites);
extern "C" MBX_GPU_PME_IMPORT void mbx_full_water(int nmol, const double* xyz, const double* charge,
    const double* pol, const double* polfac, const double* box, const int* grid, const double* influence, int order,
    double cutoff, double alpha, double damping, double gamma34, double coulomb, double tolerance, int maxiter,
    int exact, double* permanent, double* induced, int* iterations, double* residual);
extern "C" MBX_GPU_PME_IMPORT void mbx_full_co2(int nmol, const double* xyz, const double* charge,
    const double* pol, const double* polfac, const double* box, const double* inverse, const double* hostPhi,
    const double* hostField, const int* grid, const double* influence, int order, double cutoff, double alpha,
    double damping, double gamma34, double coulomb, double tolerance, int maxiter, int exact, double* permanent,
    double* external, double* induced, int* iterations, double* residual);
// Optional extension of ABI 2. Like CO2, this entry accepts either host arrays
// or an active device framework. Its water arrays include the fourth (M) site.
extern "C" MBX_GPU_PME_IMPORT void mbx_full_water_framework(int nmol, const double* xyz, const double* charge,
    const double* pol, const double* polfac, const double* box, const double* inverse, const double* hostPhi,
    const double* hostField, const int* grid, const double* influence, int order, double cutoff, double alpha,
    double damping, double gamma34, double coulomb, double tolerance, int maxiter, int exact, double* permanent,
    double* external, double* induced, int* iterations, double* residual);
// Optional ABI 2 extension, local to the calling host thread. Only the CO2
// permanent energy is retained. The setter returns the previous setting.
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_co2_set_permanent_only(int enabled) noexcept;
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_co2_get_permanent_only() noexcept;
extern "C" MBX_GPU_PME_IMPORT unsigned long long mbx_gpu_co2_permanent_only_calls() noexcept;
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_co2_set_device_convergence(int enabled) noexcept;
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_co2_set_pcg_fusion(int enabled) noexcept;
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_co2_set_damping_table(int enabled) noexcept;
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_co2_set_bulk_electrostatics(int enabled) noexcept;
extern "C" MBX_GPU_PME_IMPORT int mbx_gpu_co2_get_bulk_electrostatics() noexcept;

// Optional accepted-state warm start of the exact molecular-PCG solve (water and CO2). The caller identifies
// configurations by content keys: 'parent' is the key of the accepted MC state the trial was proposed from and
// 'token' is the key of the configuration this solve evaluates. A later solve whose parent equals a saved token
// starts from that solution, so a correction is promoted only when the MC chain actually reached it. Survivors
// are remapped by molecule index ('removed' is a parent index, 'added' an index in this solve, -1 for none). The
// added (or moved) molecule is predicted by one block Gauss-Seidel step on its real-space rows. The pointer is
// borrowed for the synchronous scalar call. Returns the previous key.
#define MBX_HAS_WARM_START_KEY 1
struct MBXWarmStartKey {
    unsigned long long parent, token;
    const void* owner;
    int molecules, parentMolecules, removed, added;
};
extern "C" MBX_GPU_PME_IMPORT const MBXWarmStartKey* mbx_gpu_exchange_warm_start(const MBXWarmStartKey* key) noexcept;
// Process counters of this host thread: solves started from a saved correction, cold solves, and predicted molecules.
extern "C" MBX_GPU_PME_IMPORT void mbx_gpu_warm_start_counters(unsigned long long* warm, unsigned long long* cold,
                                                             unsigned long long* predicted) noexcept;

// Defined by the patched MBX (electrostatics.cpp), not by the companion. Returns MBX_GPU_PME_ABI_VERSION of
// the patched MBX.
extern "C" int mbx_gpu_pme_hook_version();
// Defined by the patched MBX (electrostatics.cpp, from full-electrostatics/solver.hpp). Returns the
// electrostatic energy of the bblock::System without gradients. With MBX_GPU_ELECTROSTATICS=1 and the device
// on, a supported system uses the full GPU electrostatics. Other systems use System::Electrostatics(false).
#define MBX_HAS_RASPA_MC_ELECTROSTATICS 1
#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
#include "framework_field_cuda.h"
// A false result requires the caller to install physical host fields before ordinary evaluation.
extern "C" bool raspa_mbx_try_cuda_framework_electrostatics(void* system, mbx_gpu_framework_field* field);
#endif
extern "C" double raspa_mbx_mc_electrostatics(void* system);

#ifdef MBX_GPU_PME_COMPANION
namespace mbx_gpu {
// Internal to the companion. The full electrostatics add each completed evaluation to mbx_gpu_pme_call_count().
#if defined(__GNUC__) || defined(__clang__)
__attribute__((visibility("hidden")))
#endif
void add_completed_call() noexcept;
}  // namespace mbx_gpu
#endif

namespace mbx_gpu {
// The inline namespace changes the symbol names with the interface version. Thus the bridge of one version
// does not find these functions in a companion of another version (their addresses are null), and it cannot
// give them data of another layout. It then reports the mismatch.
inline namespace v2 {

struct Mesh {
    int a, b, c, order;  // grid points along the a, b and c axes; B-spline order
};

// Every input of helPME's influence function for single-rank conventional PME. Equal bytes give equal
// influence values. Start from InfluenceKey key{}; so that all bytes are defined.
struct InfluenceKey {
    double reciprocal[9];  // helPME recVecs_, row major (1/Angstrom)
    double volume;         // unit cell volume (Angstrom^3)
    double kappa;          // Ewald attenuation parameter (1/Angstrom)
    double scale;          // helPME scale factor (energy conversion)
    int a, b, c, order;    // mesh and B-spline order
    int power;             // power of the inverse distance (1 for Coulomb)
    int unused;            // zero
};
static_assert(sizeof(InfluenceKey) == 12 * sizeof(double) + 6 * sizeof(int), "InfluenceKey must not have padding");

inline bool same_key(const InfluenceKey& x, const InfluenceKey& y) {
    return std::memcmp(&x, &y, sizeof(InfluenceKey)) == 0;
}

struct Influence {
    InfluenceKey key;
    const double* values_yxz;  // host copy in the native helPME layout [b][a/2+1][c]
};

struct Sites {
    int count, degree, components;
    const int* starts;       // [site][axis], first grid point for the periodic spline
    const double* splines;   // [site][axis][derivative][spline index]
    const int* quanta;       // [component][axis], derivative order on each axis
    // 0, or a value from new_table_id(). One nonzero value identifies one table that does not change: all
    // Sites with this value have the same mesh and degree, and their first `count` sites have the same starts
    // and splines. The companion then uses its device copy again. It does not compare the contents.
    unsigned long long table;
};

// Returns a value that is not 0 and that no earlier call in this process returned.
MBX_GPU_PME_IMPORT unsigned long long new_table_id() noexcept;

// All pointers refer to host memory. Parameters and outputs are in the helPME fractional derivative basis.
// The function overwrites fractional_potential. influence.values_yxz must not be null. The companion keeps
// device copies of recent influence functions and identifies them by influence.key only.
MBX_GPU_PME_IMPORT void potential(const Mesh& mesh, const Influence& influence, const Sites& sources,
                                  const double* fractional_parameters, const Sites& probes,
                                  double* fractional_potential);

}  // namespace v2
}  // namespace mbx_gpu

#endif
