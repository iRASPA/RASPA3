// Private to the prepared MBX electrostatics.cpp translation unit.
#pragma once

#include "bblock/system.h"
#include "guest_pme_cuda.h"
#include "electrostatics_dispatch.h"
#include <algorithm>
#include <climits>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace mbx_full_electrostatics {

inline bool requested() {
    const char* flag = std::getenv("MBX_GPU_ELECTROSTATICS");
    if (!flag || std::strcmp(flag, "0") == 0) return false;
    if (std::strcmp(flag, "1") == 0) return true;
    throw std::invalid_argument("MBX_GPU_ELECTROSTATICS must be 0 or 1");
}

class ScalarScope {
public:
    explicit ScalarScope(bool active) : previous(activeFlag()) { activeFlag() = active; }
    ~ScalarScope() { activeFlag() = previous; }
    ScalarScope(const ScalarScope&) = delete;
    ScalarScope& operator=(const ScalarScope&) = delete;
    static bool& activeFlag() {
        static thread_local bool active = false;
        return active;
    }
private:
    bool previous;
};

// A declined device-framework probe must stop before native MBX evaluates an empty host field.
struct FrameworkNeedsSiteFields {};

#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
class FrameworkScope {
public:
    explicit FrameworkScope(mbx_gpu_framework_field* handle) : previous(mbx_gpu_framework_field_set_active(handle)) {}
    ~FrameworkScope() { mbx_gpu_framework_field_set_active(previous); }
    FrameworkScope(const FrameworkScope&) = delete;
    FrameworkScope& operator=(const FrameworkScope&) = delete;
private:
    mbx_gpu_framework_field* previous;
};
#endif

struct Stats {
    unsigned long long waterExact = 0, waterReference = 0, co2Exact = 0, co2Reference = 0;
    unsigned long long frameworkWaterExact = 0, frameworkWaterReference = 0;
    unsigned long long iterations = 0, fallback = 0;
    int grid[3] = {};
    double maxResidual = 0;
    ~Stats() {
        const char* flag = std::getenv("RASPA_MBX_CACHE_STATS");
        if (flag && std::strcmp(flag, "1") == 0)
            std::fprintf(stderr, "MBX_GPU_ELEC_STATS water_exact=%llu water_reference=%llu co2_exact=%llu "
                "co2_reference=%llu scf_iterations=%llu max_converged_residual=%.17g "
                "grid_a=%d grid_b=%d grid_c=%d fallback=%llu "
                "framework_water_exact=%llu framework_water_reference=%llu\n", waterExact, waterReference, co2Exact,
                co2Reference, iterations, maxResidual, grid[0], grid[1], grid[2], fallback, frameworkWaterExact, frameworkWaterReference);
    }
};

// Full real-space kernels visit the nearest periodic image of each pair once.
inline bool supportedCell(const std::vector<double>& box, const std::vector<double>& inverse,
                          double cutoff, bool orthorhombicOnly) {
    // The kernels take the pairs of one molecule from the same cut-off sphere as the others: the cut-off has to
    // hold a molecule (O-O of CO2 is 2.33 A).
    if (box.size() != 9 || inverse.size() != 9 || !(cutoff > 3.0) || !std::isfinite(cutoff)) return false;
    // helPME constructs the native cell in its X-aligned convention.
    // (written so that a value that is not a number is refused as well)
    for (int i : {1, 2, 5})
        if (!(std::abs(box[i]) <= 1.e-10)) return false;
    for (int i = 0; i < 3; ++i) {
        if (!(box[4*i] > 0)) return false;
        const double u = inverse[i], v = inverse[i+3], w = inverse[i+6];
        const double norm = std::sqrt(u*u + v*v + w*w);
        if (!(norm > 0 && 2*cutoff*norm < 1)) return false;
    }
    for (int i : {3, 6, 7})
        if (!std::isfinite(box[i]) || (orthorhombicOnly && !(std::abs(box[i]) <= 1.e-10))) return false;
    return true;
}

class Mesh : public helpme::PMEInstance<double> {
public:
    bool prepare(const std::vector<double>& abc, double alpha, double density, int order,
                 const std::vector<int>& requested) {
        if (abc.size() != 6 || order != 6 || (!requested.empty() && requested.size() != 3)) return false;
        int dimensions[3];
        for (int i = 0; i < 3; ++i) {
            if (!requested.empty() && requested[i] < order) return false;
            // (a mesh that is given is the mesh: the density is then not asked for one)
            const double estimate = requested.empty() ? abc[i]*density : requested[i];
            if (!(estimate >= 1 && estimate < INT_MAX)) return false;
            dimensions[i] = static_cast<int>(estimate);
        }
        // The two device FFT grids and the native influence interpolation use integer indices.
        const int* input = requested.empty() ? dimensions : requested.data();
        if (input[0] > (INT_MAX-127) / input[1] / input[2]) return false;
        if (!requested.empty()) SetFFTDimension(requested);
        setup(1, alpha, order, dimensions[0], dimensions[1], dimensions[2], 1, 0);
        setLatticeVectors(abc[0], abc[1], abc[2], abc[3], abc[4], abc[5], LatticeType::XAligned);
        grid = GetFFTDimension();
        if (grid[0] < order || grid[1] < order || grid[2] < order ||
            grid[0] > (INT_MAX-127) / grid[1] / grid[2]) return false;
        updateInfluenceFunction();
        return true;
    }
    using Factors = decltype(cachedInfluenceFunction_);
    Factors takeFactors() { return std::move(cachedInfluenceFunction_); }
    const double* influence() const { return cachedInfluenceFunction_.data(); }
    std::vector<int> grid;
};

// Keep the FFT dimensions and influence coefficients for the two most recent setups,
// so a rejected volume move can recover the mesh of the original cell.
class MeshCache {
public:
    // The mesh of these settings, or null when they are not supported.
    struct Prepared {
        std::vector<int> grid;
        Mesh::Factors factors;
        const double* influence() const { return factors.data(); }
    };

    Prepared* acquire(const std::vector<double>& abc, double alpha, double density, int order,
                  const std::vector<int>& requested) {
        const bool reuse = mbx_gpu::fullSetupReuse();
        for (int i = 0; reuse && i < 2; ++i) {
            const Entry& entry = entries[i];
            if (entry.mesh && entry.abc == abc && entry.alpha == alpha && entry.density == density &&
                entry.order == order && entry.requested == requested) {
                ++hits;
                if (i == 1) std::swap(entries[0], entries[1]);
                return entries[0].mesh.get();
            }
        }
        Mesh native;
        if (!native.prepare(abc, alpha, density, order, requested)) return nullptr;
        std::unique_ptr<Prepared> fresh(new Prepared{std::move(native.grid), native.takeFactors()});
        ++builds;
        if (reuse) entries[1] = std::move(entries[0]);
        else entries[1] = Entry{};
        entries[0] = Entry{abc, alpha, density, order, requested, std::move(fresh)};
        return entries[0].mesh.get();
    }
private:
    struct Entry {
        std::vector<double> abc;
        double alpha = 0, density = 0;
        int order = 0;
        std::vector<int> requested;
        std::unique_ptr<Prepared> mesh;
    };
    Entry entries[2];
    unsigned long long hits{}, builds{};
public:
    ~MeshCache() {
        const char* flag = std::getenv("MBX_GPU_PME_REUSE_STATS");
        if (flag && std::strcmp(flag,"1") == 0)
            std::fprintf(stderr,"MBX_GPU_FULL_SETUP_STATS mesh_hits=%llu mesh_builds=%llu\n", hits, builds);
    }
};
}  // namespace mbx_full_electrostatics

// Only RASPA's scalar-energy evaluation calls this entry point. General MBX calls
// retain their native fields, dipoles, gradients and virial for downstream getters.
extern "C" double raspa_mbx_mc_electrostatics(void* system) {
    const bool full = &mbx_gpu_pme_is_enabled && mbx_gpu_pme_is_enabled() &&
                      mbx_full_electrostatics::requested() && &mbx_gpu_pme_library_version &&
                      mbx_gpu_pme_library_version() == MBX_GPU_PME_ABI_VERSION &&
                      &mbx_full_water && &mbx_full_co2 && &mbx_full_water_reserve_pairs &&
                      &mbx_full_co2_reserve_pairs;
    mbx_full_electrostatics::ScalarScope scope(full);
    return static_cast<bblock::System*>(system)->Electrostatics(false);
}

#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
extern "C" bool raspa_mbx_try_cuda_framework_electrostatics(void* system, mbx_gpu_framework_field* field) {
    // (the companion may be absent or of another version: as raspa_mbx_mc_electrostatics)
    if (!field || !&mbx_gpu_framework_field_set_active || !&mbx_gpu_framework_field_active ||
        !&mbx_gpu_pme_is_enabled || !mbx_gpu_pme_is_enabled() || !mbx_full_electrostatics::requested() ||
        !&mbx_gpu_pme_library_version || mbx_gpu_pme_library_version() != MBX_GPU_PME_ABI_VERSION ||
        ((!&mbx_full_co2 || !&mbx_full_co2_reserve_pairs) &&
         (!&mbx_full_water_framework || !&mbx_full_water_reserve_pairs)))
        return false;
    mbx_full_electrostatics::FrameworkScope framework(field);
    mbx_full_electrostatics::ScalarScope scalar(true);
    try {
        static_cast<bblock::System*>(system)->Electrostatics(false);
        return true;
    } catch (const mbx_full_electrostatics::FrameworkNeedsSiteFields&) {
        return false;
    }
}
#endif
