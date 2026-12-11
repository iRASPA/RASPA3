// Cached radial and isotropic real-space dipole coefficients for rigid CO2.
#pragma once

#include "device_workspace.cuh"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>

namespace co2_full {

struct PairTensorCache {
    full_electrostatics::Buffer<double2> coefficients;
    full_electrostatics::Buffer<unsigned char> unchanged;
    full_electrostatics::Buffer<unsigned long long> hitCounters;
    full_electrostatics::Buffer<double2> permanentWeights;
    bool permanentActive = false;
    double permanentAcc = 0, permanentGamma = 0;
    unsigned long long permanentCalls = 0, permanentFallbacks = 0;
    std::vector<double> positions, damping;
    std::vector<unsigned char> mask;
    std::array<double,20> geometry{};
    bool wasESP = false, valid = false;
    unsigned long long calls = 0, fullKeys = 0, fallbacks = 0, eligible = 0;

    static bool enabled(const char* key) {
        const char* value = std::getenv(key);
        return value && std::strcmp(value, "1") == 0;
    }

    bool prepare(int n, const double* xyz, const double* factor, const double* box,
                 const double* inverse, double cutoff, double alpha, bool esp, bool permanent, double acc, double gamma) {
        ++calls;
        const bool priorValid = valid;
        // GPU writes can replace any memo entry. Restore validity only after the exact solve succeeds.
        valid = false;
        const std::size_t sites = static_cast<std::size_t>(n);
        constexpr std::size_t maxPairs = (128u * 1024u * 1024u) / sizeof(double2);
        if (sites == 0 || sites > maxPairs/sites || !coefficients.tryReservePairs(sites)) {
            ++fallbacks;
            return false;
        }

        std::array<double,20> next{};
        std::copy_n(box, 9, next.begin());
        std::copy_n(inverse, 9, next.begin()+9);
        next[18] = cutoff;
        next[19] = alpha;
        const bool hadPermanent = permanentActive;
        // Optional extra table has an independent 64 MiB ceiling. Ordinary tensor reuse
        // stays available when this allocation cannot be made.
        constexpr std::size_t maxPermanent = (64u * 1024u * 1024u) / sizeof(double2);
        permanentActive = permanent && sites <= maxPermanent/sites && permanentWeights.tryReservePairs(sites);
        if (permanentActive) ++permanentCalls;
        else if (permanent) ++permanentFallbacks;
        const bool samePermanentKey = !permanentActive ||
            (hadPermanent && std::memcmp(&permanentAcc, &acc, sizeof(double)) == 0 &&
             std::memcmp(&permanentGamma, &gamma, sizeof(double)) == 0);
        permanentAcc=acc;
        permanentGamma=gamma;
        const bool sameKey = priorValid && samePermanentKey && positions.size() == 3*sites &&
            std::memcmp(geometry.data(), next.data(), sizeof(double)*next.size()) == 0 && esp == wasESP;

        mask.assign(sites, 0);
        unsigned long long count = 0;
        if (sameKey) {
            for (std::size_t i = 0; i < sites; ++i) {
                mask[i] = std::memcmp(positions.data()+3*i, xyz+3*i, 3*sizeof(double)) == 0 &&
                          std::memcmp(damping.data()+i, factor+i, sizeof(double)) == 0;
                count += mask[i];
            }
        } else {
            ++fullKeys;
        }
        unchanged.upload(mask.data(), sites);
        positions.assign(xyz, xyz+3*sites);
        damping.assign(factor, factor+sites);
        geometry = next;
        wasESP = esp;
        if (count > 1) eligible += count*(count-1);
        // Detailed hit accounting adds CUDA instructions and is kept out of normal timings.
        if (!hitCounters.p && enabled("RASPA_MBX_CO2_PAIR_TENSOR_PROFILE")) {
            const unsigned long long zero[2]{};
            hitCounters.upload(zero, 2);
        }
        return true;
    }

    ~PairTensorCache() {
        if (!calls || !(enabled("RASPA_MBX_CACHE_STATS") || hitCounters.p)) return;
        std::fprintf(stderr, "MBX_GPU_CO2_PAIR_TENSORS calls=%llu full_keys=%llu memory_fallbacks=%llu unchanged_ordered_pairs_before_cutoff=%llu",
                     calls, fullKeys, fallbacks, eligible);
        if (permanentCalls || permanentFallbacks)
            std::fprintf(stderr, " permanent_cache_calls=%llu permanent_cache_fallbacks=%llu", permanentCalls, permanentFallbacks);
        if (hitCounters.p) {
            unsigned long long counts[2]{};
            if (cudaMemcpy(counts, hitCounters.p, sizeof(counts), cudaMemcpyDeviceToHost) == cudaSuccess)
                std::fprintf(stderr, " within_cutoff_hits=%llu within_cutoff_pairs=%llu", counts[0], counts[1]);
        }
        std::fprintf(stderr, "\n");
    }
};

} // namespace co2_full
