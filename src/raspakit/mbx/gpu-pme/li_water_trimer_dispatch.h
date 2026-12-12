#pragma once

#include <atomic>
#include <cstddef>
#include <stdexcept>
#include <string>
#include <vector>

using RaspaLiWaterBatch = int(std::size_t, const double*, const double*, const double*, double*);
#if defined(__ELF__)
extern "C" RaspaLiWaterBatch raspa_li_water_trimer_batch __attribute__((weak));
#else
static constexpr RaspaLiWaterBatch* raspa_li_water_trimer_batch = nullptr;
#endif

namespace raspa_li_water {
struct Batch {
    std::vector<double> water_a, water_b, lithium;

    static void append(std::vector<double>& dst, const std::vector<double>& src) {
        dst.insert(dst.end(), src.begin(), src.end());
    }

    bool collect(const std::string& m1, const std::string& m2, const std::string& m3,
                 const std::vector<double>& x1, const std::vector<double>& x2,
                 const std::vector<double>& x3) {
        if (m1 == "li+" && m2 == "h2o" && m3 == "h2o") {
            // Match native get_3b_energy: it swaps monomers one and three here.
            append(water_a, x3);
            append(water_b, x2);
            append(lithium, x1);
        } else if (m1 == "h2o" && m2 == "li+" && m3 == "h2o") {
            append(water_a, x1);
            append(water_b, x3);
            append(lithium, x2);
        } else if (m1 == "h2o" && m2 == "h2o" && m3 == "li+") {
            append(water_a, x1);
            append(water_b, x2);
            append(lithium, x3);
        } else {
            return false;
        }
        return true;
    }
};

static std::atomic<unsigned long long> evaluated_batches{0}, evaluated_trimers{0};

inline double finish(std::vector<Batch>& ranks) {
    if (ranks.empty()) return 0.0;
    std::size_t n = 0;
    for (const Batch& rank : ranks) n += rank.lithium.size() / 3;
    if (n == 0) return 0.0;
    Batch& batch = ranks.front();
    batch.water_a.reserve(9 * n);
    batch.water_b.reserve(9 * n);
    batch.lithium.reserve(3 * n);
    for (std::size_t i = 1; i < ranks.size(); ++i) {
        Batch::append(batch.water_a, ranks[i].water_a);
        Batch::append(batch.water_b, ranks[i].water_b);
        Batch::append(batch.lithium, ranks[i].lithium);
    }
    if (batch.water_a.size() != 9 * n || batch.water_b.size() != 9 * n || batch.lithium.size() != 3 * n)
        throw std::runtime_error("Li-water trimers require OHH/OHH/Li coordinate arrays");
    if (!raspa_li_water_trimer_batch)
        throw std::runtime_error("gpu_li_water_trimers requires the lithium-water CUDA companion");
    double energy = 0.0;
    const int result = raspa_li_water_trimer_batch(n, batch.water_a.data(), batch.water_b.data(),
                                                 batch.lithium.data(), &energy);
    if (result != 0)
        throw std::runtime_error("Li-water 3-body CUDA evaluation failed (status " + std::to_string(result) + ")");
    evaluated_batches.fetch_add(1, std::memory_order_relaxed);
    evaluated_trimers.fetch_add(n, std::memory_order_relaxed);
    return energy;
}
}  // namespace raspa_li_water

extern "C" void raspa_mbx_li_water_trimer_counts(unsigned long long* batches, unsigned long long* triples) {
    if (batches) *batches = raspa_li_water::evaluated_batches.load(std::memory_order_relaxed);
    if (triples) *triples = raspa_li_water::evaluated_trimers.load(std::memory_order_relaxed);
}
