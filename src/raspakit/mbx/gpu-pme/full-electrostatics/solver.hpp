// Private to the prepared MBX electrostatics.cpp translation unit.
#pragma once

#include "bblock/system.h"
#include "guest_pme_cuda.h"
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

extern "C" bool mbx_full_water_reserve_pairs(int sites);
extern "C" bool mbx_full_co2_reserve_pairs(int sites);

// Both entry points receive current native MBX coordinates, site parameters and PME influence.
extern "C" void mbx_full_water(int nmol, const double* xyz, const double* charge, const double* pol,
    const double* polfac, const double* box, const int* grid, const double* influence, int order, double cutoff,
    double alpha, double damping, double gamma34, double coulomb, double tolerance, int maxiter, int exact,
    double* permanent, double* induced, int* iterations, double* residual);
extern "C" void mbx_full_co2(int nmol, const double* xyz, const double* charge, const double* pol,
    const double* polfac, const double* box, const double* inverse, const double* hostPhi, const double* hostField,
    const int* grid, const double* influence, int order, double cutoff, double alpha, double damping, double gamma34,
    double coulomb, double tolerance, int maxiter, int exact, double* permanent, double* external,
    double* induced, int* iterations, double* residual);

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
    unsigned long long iterations = 0, fallback = 0;
    int grid[3] = {};
    double maxResidual = 0;
    ~Stats() {
        const char* flag = std::getenv("RASPA_MBX_CACHE_STATS");
        if (flag && std::strcmp(flag, "1") == 0)
            std::fprintf(stderr, "MBX_GPU_ELEC_STATS water_exact=%llu water_reference=%llu co2_exact=%llu "
                "co2_reference=%llu scf_iterations=%llu max_converged_residual=%.17g "
                "grid_a=%d grid_b=%d grid_c=%d fallback=%llu\n", waterExact, waterReference, co2Exact,
                co2Reference, iterations, maxResidual, grid[0], grid[1], grid[2], fallback);
    }
};

// Full real-space kernels visit the nearest periodic image of each pair once.
inline bool supportedCell(const std::vector<double>& box, const std::vector<double>& inverse,
                          double cutoff, bool water) {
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
    if (water)
        for (int i : {3, 6, 7})
            if (!(std::abs(box[i]) <= 1.e-10)) return false;
    return true;
}

class Mesh : public helpme::PMEInstance<double> {
public:
    bool prepare(const std::vector<double>& abc, double alpha, double density, int order,
                 const std::vector<int>& requested) {
        if (abc.size() != 6 || order != 6 || (!requested.empty() && requested.size() != 3)) return false;
        int dimensions[3];
        for (int i = 0; i < 3; ++i) {
            const double estimate = abc[i]*density;
            if (!(estimate >= 1 && estimate < INT_MAX)) return false;
            dimensions[i] = static_cast<int>(estimate);
            if (!requested.empty() && requested[i] < order) return false;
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
    const double* influence() const { return cachedInfluenceFunction_.data(); }
    std::vector<int> grid;
};

// The FFT plans and the influence function of a mesh follow from the cell and the PME settings alone. The two
// last ones are kept: the cell of an MC run changes only in a volume move, whose rejected trial returns to the
// cell before it. (One was made, and its influence function computed, for every energy.)
class MeshCache {
public:
    // The mesh of these settings, or null when they are not supported.
    Mesh* acquire(const std::vector<double>& abc, double alpha, double density, int order,
                  const std::vector<int>& requested) {
        for (int i = 0; i < 2; ++i) {
            const Entry& entry = entries[i];
            if (entry.mesh && entry.abc == abc && entry.alpha == alpha && entry.density == density &&
                entry.order == order && entry.requested == requested) {
                if (i == 1) std::swap(entries[0], entries[1]);
                return entries[0].mesh.get();
            }
        }
        std::unique_ptr<Mesh> fresh(new Mesh);
        if (!fresh->prepare(abc, alpha, density, order, requested)) return nullptr;
        entries[1] = std::move(entries[0]);
        entries[0] = Entry{abc, alpha, density, order, requested, std::move(fresh)};
        return entries[0].mesh.get();
    }
private:
    struct Entry {
        std::vector<double> abc;
        double alpha = 0, density = 0;
        int order = 0;
        std::vector<int> requested;
        std::unique_ptr<Mesh> mesh;
    };
    Entry entries[2];
};
}  // namespace mbx_full_electrostatics

// Only RASPA's scalar-energy evaluation calls this entry point. General MBX calls
// retain their native fields, dipoles, gradients and virial for downstream getters.
extern "C" double raspa_mbx_mc_electrostatics(void* system) {
    const bool full = mbx_gpu_pme_is_enabled() && mbx_full_electrostatics::requested();
    mbx_full_electrostatics::ScalarScope scope(full);
    return static_cast<bblock::System*>(system)->Electrostatics(false);
}

#ifdef MBX_HAS_RASPA_GPU_FRAMEWORK_FIELD
extern "C" bool raspa_mbx_try_cuda_framework_electrostatics(void* system, mbx_gpu_framework_field* field) {
    if (!field || !mbx_gpu_pme_is_enabled() || !mbx_full_electrostatics::requested()) return false;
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
