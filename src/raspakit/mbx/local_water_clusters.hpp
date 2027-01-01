// Energy-only MB-pol dimers and trimers for a single moved water, in kcal/mol and Angstrom.
// Callers supply one all-local h2o run in MBX input order (O,H,H). No MBX state is shared across slots.
#pragma once

#include "bblock/system.h"
#include "water_incident_trimers.hpp"
#include "local_co2_clusters.hpp"  // Exact ordered nine-coordinate insertion/deletion test.
#include "potential/3b/x3b-v2x.h"
#include <memory>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <vector>

namespace raspa_water_clusters {

// Optional symbol of the CUDA companion. Other engines continue to use native MBX.
#if defined(__ELF__) && (defined(__clang__) || defined(__GNUC__))
extern "C" void mbx_gpu_water_dimer_energies(int, const double*, const double*, double*) __attribute__((weak));
inline constexpr auto gpuDimerEnergies = &mbx_gpu_water_dimer_energies;
#else
inline constexpr auto gpuDimerEnergies = static_cast<void (*)(int, const double*, const double*, double*)>(nullptr);
#endif

// Optional energy-only CUDA route. Geometry and trimer membership stay under native MBX control.
#if defined(__ELF__) && (defined(__clang__) || defined(__GNUC__))
extern "C" int raspa_gpu_water_trimer_triclinic() __attribute__((weak));
extern "C" void* raspa_water_trimer_create() __attribute__((weak));
extern "C" void raspa_water_trimer_destroy(void*) __attribute__((weak));
extern "C" int raspa_gpu_water_trimer_state(void*, int, const double*, const double*, const double*, int, int,
                                             int, int, int, int, const int*, double*) __attribute__((weak));
#else
inline constexpr auto raspa_gpu_water_trimer_triclinic = static_cast<int(*)()>(nullptr);
inline constexpr auto raspa_water_trimer_create = static_cast<void*(*)()>(nullptr);
inline constexpr auto raspa_water_trimer_destroy = static_cast<void(*)(void*)>(nullptr);
inline constexpr auto raspa_gpu_water_trimer_state = static_cast<int(*)(void*, int, const double*, const double*,
    const double*, int, int, int, int, int, int, const int*, double*)>(nullptr);
#endif
#if defined(__ELF__) && (defined(__clang__) || defined(__GNUC__))
extern "C" int raspa_gpu_water_trimer_resident(void*, int, int) __attribute__((weak));
extern "C" int raspa_gpu_water_trimer_set_parallel(void*, int) __attribute__((weak));
#else
inline constexpr auto raspa_gpu_water_trimer_resident=static_cast<int(*)(void*,int,int)>(nullptr);
inline constexpr auto raspa_gpu_water_trimer_set_parallel=static_cast<int(*)(void*,int)>(nullptr);
#endif
inline bool gpuWaterTrimerAvailable() {
    return raspa_water_trimer_create && raspa_water_trimer_destroy && raspa_gpu_water_trimer_state;
}

inline double dimerBatch(const std::vector<double>& first, const std::vector<double>& second) {
    const std::size_t n = first.size()/9;
    std::vector<double> energy(n);
    if (!gpuDimerEnergies) throw std::runtime_error("MBXGPUWaterTwoBody needs the water-dimer CUDA companion");
    gpuDimerEnergies(static_cast<int>(n), first.data(), second.data(), energy.data());
    const char* verify = std::getenv("MBX_GPU_WATER_2B_VERIFY");
    if (verify && std::strcmp(verify,"1")==0) {
        for (std::size_t i=0; i<n; ++i) {
            const std::vector<double> a(first.begin()+9*i, first.begin()+9*(i+1));
            const std::vector<double> b(second.begin()+9*i, second.begin()+9*(i+1));
            const double ref = e2b::get_2b_energy("h2o","h2o",1,a,b);
            if (!std::isfinite(energy[i]) || !std::isfinite(ref) ||
                std::abs(energy[i]-ref)>1e-9+1e-11*std::abs(ref))
                throw std::runtime_error("GPU water dimer differs from the native MB-pol energy");
        }
    }
    // Retain the native group-of-eight summation order.
    double sum=0;
    for (std::size_t at=0; at<n; at+=8) {
        double batch=0;
        for(std::size_t i=at; i<std::min(n,at+8); ++i) batch+=energy[i];
        sum+=batch;
    }
    return sum;
}

inline bool requested() {
    const char* flag = std::getenv("MBX_LOCAL_WATER_CLUSTERS");
    return flag && std::strcmp(flag, "1") == 0;
}

inline bool supported(bblock::System& system) {
    if (std::strcmp(MBX_VERSION, "1.4.0") != 0) return false;
    const auto box = system.GetBox();
    const double r2 = system.Get2bCutoff(), r3 = system.Get3bCutoff();
    if (box.size() != 9 || !(r2 > 0 && r3 > 0) ||
        !system.GetFFMons().empty() || !system.Get2bIgnorePoly().empty() || !system.Get3bIgnorePoly().empty()) return false;
    // (a water pair that the input gives to TTM-nrg has no MB-pol dimer term: as local_co2_clusters.hpp)
    for (const auto& pair : system.GetTTMnrgPairs())
        if (pair.first == "h2o" && pair.second == "h2o") return false;
    const double diameter = 2 * std::max(r2, r3);
    // Each pair must have at most one image inside either MBX cluster cutoff.
    const auto inverse = InvertUnitCell(box);
    for (std::size_t k = 0; k < 3; ++k) {
        const double reciprocal = std::hypot(inverse[k], inverse[k+3], inverse[k+6]);
        if (!(reciprocal > 0 && diameter * reciprocal < 1.0)) return false;
    }
    return true;
}

inline bool diagonalCell(const std::vector<double>& box) {
    return box[1]==0 && box[2]==0 && box[3]==0 && box[5]==0 && box[6]==0 && box[7]==0;
}

// A conservative fractional bound for skew cells. AddClusters still applies the exact radius.
// The margins for rounding depend on the cell only, although RASPA lets a molecule drift through any number of
// cells: both caches first put every oxygen into the central cell with systools::FixMonomerCoordinates, and the
// states they keep hold those coordinates. The separations then round off by a few eps of a cell length (a few
// hundredths of the margin, also in a cell with an angle of 20 degrees). Do not call this with other coordinates.
struct NearbyOxygen {
    const std::vector<double>& box;
    const std::vector<double>& inverse;
    const bool diagonal;
    double radius2;
    std::array<double,3> bounds{};

    NearbyOxygen(const std::vector<double>& cell, const std::vector<double>& inv, double cutoff)
        : box(cell), inverse(inv), diagonal(diagonalCell(cell)) {
        const auto eps = std::numeric_limits<double>::epsilon();
        const double radius = cutoff + 64*eps*std::max({box[0],box[4],box[8]});
        radius2 = radius*radius;
        if (!diagonal)
            for (std::size_t k=0; k<3; ++k)
                bounds[k] = cutoff*std::hypot(inv[k], inv[k+3], inv[k+6]) + 128*eps;
    }

    bool operator()(const std::vector<double>& xyz, std::size_t a, std::size_t b) const {
        if (!diagonal) {
            const double dx=xyz[9*a]-xyz[9*b], dy=xyz[9*a+1]-xyz[9*b+1], dz=xyz[9*a+2]-xyz[9*b+2];
            for (std::size_t k=0; k<3; ++k) {
                const double f = inverse[k]*dx + inverse[k+3]*dy + inverse[k+6]*dz;
                if (std::abs(f-std::nearbyint(f)) > bounds[k]) return false;
            }
            return true;
        }
        double d2=0;
        for (std::size_t k=0; k<3; ++k) {
            const double length=box[4*k];
            double d=xyz[9*a+k]-xyz[9*b+k];
            d-=length*std::nearbyint(d/length);
            d2+=d*d;
        }
        return d2<=radius2;
    }
};

// At least one edge of a contributing dimer or trimer joins the moved monomer to the native
// cluster's center, unless the center is the moved monomer itself. A conservative O(N) scan
// selects centers only. Native AddClusters still decides membership using its literal cutoff
// and picks the tagged anchor of a triangle and the central monomer of an open wedge.
inline std::vector<std::size_t> localClusters(const std::vector<double>& xyz, std::size_t moved,
                                               std::size_t order, double cutoff,
                                               const std::vector<double>& box, const std::vector<double>& inverse) {
    const std::size_t n = xyz.size() / 9;
    std::vector<std::size_t> centers, first(n), local(n, 1);
    std::vector<int> tags(3 * n);
    std::iota(tags.begin(), tags.end(), 1);
    const NearbyOxygen within(box,inverse,cutoff);
    for (std::size_t i=0; i<n; ++i) {
        first[i]=3*i;
        if (within(xyz,i,moved)) centers.push_back(i);
    }

    std::vector<std::size_t> clusters;
    systools::AddClusters(order, cutoff, centers, n, true, box, inverse, xyz, first, local, tags, clusters, false);
    return clusters;
}

inline double incidentEnergy(const std::vector<double>& xyz, std::size_t moved, std::size_t order,
                             double cutoff, const std::vector<double>& box, const std::vector<double>& inverse,
                             bool gpuTwoBody = false) {
    const auto clusters = localClusters(xyz, moved, order, cutoff, box, inverse);
    std::array<std::vector<double>, 3> coords;
    double sum = 0;
    // Match Get2B/Get3B's eight-cluster scalar batches; both use these same PIP dispatchers.
    const auto flush = [&] {
        const std::size_t count = coords[0].size() / 9;
        if (count == 0) return;
        if (order == 2) {
            systools::GetCloseDimerImage(box, inverse, 3, 3, count, coords[0].data(), coords[1].data());
            sum += gpuTwoBody ? dimerBatch(coords[0], coords[1]) : e2b::get_2b_energy("h2o", "h2o", count, coords[0], coords[1]);
        } else {
            systools::GetCloseTrimerImage(box, inverse, 3, 3, 3, count, coords[0], coords[1], coords[2]);
            sum += e3b::get_3b_energy("h2o", "h2o", "h2o", count, coords[0], coords[1], coords[2]);
        }
        for (auto& c : coords) c.clear();
    };
    for (std::size_t i = 0; i < clusters.size(); i += order) {
        const auto begin = clusters.begin() + i, end = begin + order;
        if (std::find(begin, end, moved) == end) continue;
        for (std::size_t m = 0; m < order; ++m) {
            auto atom = xyz.begin() + 9 * clusters[i + m];
            coords[m].insert(coords[m].end(), atom, atom + 9);
        }
        if (coords[0].size() == (order == 2 && gpuTwoBody ? 4096 : 8) * 9) flush();
    }
    flush();
    return sum;
}

struct GPURebuildCounters {
    std::size_t& calls;
    std::size_t& dimers;
};

inline double fullDimerEnergy(bblock::System& system, const std::vector<double>& xyz,
                              const std::vector<double>& box, const std::vector<double>& inverse,
                              GPURebuildCounters& counters) {
    // GetPairList calls the same AddClustersParallel as native Get2B and returns original
    // monomer indices, matching GetRealXyz. SetPBC also refreshes MBX virtual sites.
    system.SetPBC(box);
    const auto pairs = system.GetPairList(2, system.Get2bCutoff(), 0, xyz.size() / 9, false);
    const std::size_t dimers = pairs.size() / 2;
    constexpr std::size_t batchLimit = 4096;
    std::vector<double> first, second;
    double sum = 0;
    for (std::size_t start = 0; start < dimers; start += batchLimit) {
        const std::size_t count = std::min(batchLimit, dimers - start);
        first.resize(9 * count);
        second.resize(9 * count);
        for (std::size_t i = 0; i < count; ++i) {
            const std::size_t at = 2 * (start + i);
            std::copy_n(xyz.data() + 9 * pairs[at], 9, first.data() + 9 * i);
            std::copy_n(xyz.data() + 9 * pairs[at + 1], 9, second.data() + 9 * i);
        }
        systools::GetCloseDimerImage(box, inverse, 3, 3, count, first.data(), second.data());
        sum += dimerBatch(first, second);
    }
    ++counters.calls;
    counters.dimers += dimers;
    return sum;
}

struct Snapshot {
    std::vector<double> xyz;
    double energy;
    std::size_t depth;
};

struct Cache {
    // The accepted state remains usable after a rejected trial. Caches for the two terms
    // are separate because native MBX reimages coordinates at the start of each term.
    std::vector<Snapshot> states;
    // The cell and cut-offs of the states: an energy of another cell or cut-off is not one of this system.
    std::vector<double> stateBox;
    std::array<double, 2> stateCutoffs{};

    double evaluate(bblock::System& system, std::size_t order, std::size_t& updates, std::size_t& rebuilds,
                    bool gpuTwoBody = false, GPURebuildCounters* gpuRebuild = nullptr) {
        const auto box = system.GetBox(), inverse = InvertUnitCell(box);
        auto xyz = system.GetRealXyz();
        const std::size_t n = xyz.size() / 9;
        std::vector<std::size_t> first(n);
        for (std::size_t i = 0; i < n; ++i) first[i] = 3 * i;
        // Produce the exact coordinates that the native term will use, without modifying
        // the system until the evaluator has been chosen. Unchanged monomers must match
        // coordinate-for-coordinate, including their native periodic images.
        systools::FixMonomerCoordinates(xyz, box, inverse, std::vector<std::size_t>(n, 3), first);
        const double cutoff = order == 2 ? system.Get2bCutoff() : system.Get3bCutoff();
        const std::array<double, 2> cutoffs{system.Get2bCutoff(), system.Get3bCutoff()};
        if (stateBox != box || stateCutoffs != cutoffs) {
            states.clear();
            stateBox = box;
            stateCutoffs = cutoffs;
        }
        // A state that is this configuration, before any difference: the state in front can be a refused trial
        // (an overlap) that differs in one molecule too, and whose difference is not usable.
        for (auto it = states.begin(); it != states.end(); ++it) {
            if (it->xyz != xyz) continue;
            system.SetPBC(box);
            std::rotate(states.begin(), it, it + 1);
            return states.front().energy;
        }
        // The states by depth: of a refused trial and the state it was made from, both one molecule away (a second
        // trial of that molecule), the state. It then stays in front of the trials and is not the one dropped.
        std::array<std::size_t, 3> byDepth{0, 1, 2};
        std::stable_sort(byDepth.begin(), byDepth.begin() + static_cast<std::ptrdiff_t>(states.size()),
                         [&](std::size_t a, std::size_t b) { return states[a].depth < states[b].depth; });
        for (std::size_t candidate = 0; candidate < states.size(); ++candidate) {
            const auto it = states.begin() + static_cast<std::ptrdiff_t>(byDepth[candidate]);
            if (it->xyz.size() != xyz.size()) continue;
            auto difference = std::mismatch(xyz.begin(), xyz.end(), it->xyz.begin()).first;
            if (it->depth >= 32) continue;
            const std::size_t moved = static_cast<std::size_t>(difference - xyz.begin()) / 9;
            const std::size_t end = 9 * (moved + 1);
            if (!std::equal(xyz.begin() + end, xyz.end(), it->xyz.begin() + end)) continue;
            const double before = incidentEnergy(it->xyz, moved, order, cutoff, box, inverse, gpuTwoBody);
            const double after = incidentEnergy(xyz, moved, order, cutoff, box, inverse, gpuTwoBody);
            // No update from this state when the estimated rounding of the outer subtraction and summation,
            // amplified by the depth, exceeds 1e-8 kcal/mol (e.g. an overlap, in this state or in the
            // configuration). Another state can still do: the accepted one behind a refused overlap.
            const double roundoff = 16 * std::numeric_limits<double>::epsilon() * (it->depth + 1) *
                                    (std::abs(it->energy) + std::abs(before) + std::abs(after));
            if (!(roundoff < 1e-8)) continue;
            const double energy = it->energy + (after - before);
            const std::size_t depth = it->depth + 1;
            system.SetPBC(box);
            std::rotate(states.begin(), it, it + 1);
            remember(std::move(xyz), energy, depth);
            ++updates;
            return energy;
        }
        double energy;
        if (order == 2 && gpuRebuild)
            energy = fullDimerEnergy(system, xyz, box, inverse, *gpuRebuild);
        else
            energy = order == 2 ? system.TwoBodyEnergy(false) : system.ThreeBodyEnergy(false);
        ++rebuilds;
        // (an energy that is not a number is the answer for this configuration, and no state to update from: it
        // would take the place of a state that is one)
        if (!std::isfinite(energy)) return energy;
        remember(std::move(xyz), energy, 0);
        return energy;
    }

    void remember(std::vector<double> xyz, double energy, std::size_t depth) {
        if (states.size() == 3) states.pop_back();
        states.insert(states.begin(), Snapshot{std::move(xyz), energy, depth});
    }
};

// Each row holds the trimers centered on one water. The first key member is MBX's
// center: it determines the periodic images of both neighbors in an open wedge.
class TrimerCache {
    struct Term {
        std::array<std::size_t, 3> key;
        double value;
        int gpuIndex = -1;
        bool touches(const std::vector<bool>& changed) const {
            return changed[key[0]] || changed[key[1]] || changed[key[2]];
        }
        bool operator<(const Term& other) const { return key < other.key; }
    };
    using Row = std::vector<Term>;
    struct State {
        std::vector<double> xyz;
        std::vector<std::shared_ptr<const Row>> byCenter;
        std::vector<double> centerEnergy;
        double total{};
        unsigned depth{};  // Updates since the full list of trimers.
        int gpuSlot = -1;
        std::size_t arenaEnd{};
        std::vector<double> identity;
        std::size_t termCount{};
    };

    struct GpuKeyScratch {
        Row terms;
        std::vector<int> packed, centers, offsets, ids;
        void clear() {
            terms.clear();
            packed.clear();
            centers.clear();
            offsets.clear();
            ids.clear();
        }
    };

    std::vector<State> states_;
    std::vector<double> box_;
    double cutoff_{};
    std::shared_ptr<void> gpu_;
    std::size_t nextTerm_ = 0, arenaLimit_ = 0;
    bool gpuMode_ = false;

    static Row values(const std::vector<double>& xyz, const std::vector<std::size_t>& clusters,
                      const std::vector<double>& box, const std::vector<double>& inverse,
                      const std::vector<bool>& changed) {
        Row terms;
        std::array<std::vector<double>, 3> batch;
        // Batch native minimum imaging. The native scalar dispatch for h2o/h2o/h2o
        // is x3b_v2x; its one-triple return value is the unit of reuse.
        constexpr std::size_t capacity = 64;
        for (auto& coord : batch) coord.reserve(9 * capacity);
        std::size_t offset = 0;
        const auto flush = [&] {
            const std::size_t count = terms.size() - offset;
            if (!count) return;
            systools::GetCloseTrimerImage(box, inverse, 3, 3, 3, count, batch[0], batch[1], batch[2]);
            for (std::size_t i = 0; i < count; ++i)
                terms[offset + i].value = x2o::x3b_v2x::eval(batch[0].data()+9*i, batch[1].data()+9*i,
                                                            batch[2].data()+9*i, 1);
            offset += count;
            for (auto& coord : batch) coord.clear();
        };
        for (std::size_t i = 0; i < clusters.size(); i += 3) {
            // Retain the native center. Order equivalent neighbors by ID so that
            // an unchanged triple has the same FP operation order in every state.
            Term term{{clusters[i], std::min(clusters[i+1], clusters[i+2]),
                                    std::max(clusters[i+1], clusters[i+2])}, 0};
            if (!changed.empty() && !term.touches(changed)) continue;
            terms.push_back(term);
            for (std::size_t j = 0; j < 3; ++j) {
                const double* atom = xyz.data() + 9 * term.key[j];
                batch[j].insert(batch[j].end(), atom, atom + 9);
            }
            if (terms.size() - offset == capacity) flush();
        }
        flush();
        std::sort(terms.begin(), terms.end());
        return terms;
    }

    static void gpuKeys(const std::vector<std::size_t>& clusters, const std::vector<bool>& changed,
                        std::size_t first, std::vector<int>& packed, Row& terms) {
        terms.reserve(clusters.size()/3);
        packed.reserve(clusters.size());
        for (std::size_t i=0; i<clusters.size(); i+=3) {
            Term term{{clusters[i], std::min(clusters[i+1],clusters[i+2]), std::max(clusters[i+1],clusters[i+2])}, 0};
            if (!changed.empty() && !term.touches(changed)) continue;
            if (first+terms.size()>=static_cast<std::size_t>(std::numeric_limits<int>::max()))
                throw std::overflow_error("water trimer GPU ledger capacity");
            term.gpuIndex=static_cast<int>(first+terms.size());
            terms.push_back(term);
            for (const auto id:term.key) packed.push_back(static_cast<int>(id));
        }
        std::sort(terms.begin(),terms.end());
    }

    static void replaceRow(State& next, std::size_t center, Row row) {
        double energy = 0;
        for (const auto& term : row)
            energy += term.value;
        next.centerEnergy[center] = energy;
        next.byCenter[center] = std::make_shared<const Row>(std::move(row));
    }

    // A stable insertion/deletion preserves the relative tags of every surviving
    // OHH unit. MBX's trimer center and image are therefore unchanged for all
    // surviving triples. Never mutate an old row or overwrite its device entries.
    static std::size_t reindexRows(const State& parent, State& next, std::size_t n,
                                   const raspa_co2_clusters::Change& change) {
        const auto reindex = [&](std::size_t id) {
            return id - (id > change.removed) + (id >= change.added);
        };
        std::size_t discarded = 0;
        next.byCenter.resize(n);
        if (change.added != raspa_co2_clusters::noMolecule)
            next.byCenter[change.added] = std::make_shared<const Row>();
        for (std::size_t i=0; i<parent.byCenter.size(); ++i) {
            const auto& old = *parent.byCenter[i];
            if (i == change.removed) {
                discarded += old.size();
                continue;
            }
            Row row;
            row.reserve(old.size());
            for (auto term : old) {
                if (term.key[1] == change.removed || term.key[2] == change.removed) {
                    ++discarded;
                    continue;
                }
                for (auto& id : term.key) id = reindex(id);
                row.push_back(term);
            }
            next.byCenter[reindex(i)] = std::make_shared<const Row>(std::move(row));
        }
        return discarded;
    }

public:
    // oldTermsReused counts removed incident entries whose old-state energy was available.
    // unchangedTermsRetained includes all untouched entries, including shared complete rows.
    std::size_t oldTermsReused{}, newTermsEvaluated{}, fullRebuildTerms{}, unchangedTermsRetained{};

    double evaluate(bblock::System& system, std::size_t& updates, std::size_t& rebuilds, bool gpuWaterTrimers=false,
                    bool incidentList=false, bool parallelPIP=false, bool resident=false,
                    const std::vector<double>& retained = {}, const std::vector<double>& candidate = {}) {
        if (gpuWaterTrimers && !gpuWaterTrimerAvailable())
            throw std::runtime_error("MBXGPUWaterTrimers requires the CUDA water trimer companion");
        const auto box = system.GetBox(), inverse = InvertUnitCell(box);
        const double cutoff = system.Get3bCutoff();
        if (!diagonalCell(box)) {
            // The incident shortcut and pre-triclinic CUDA companions assume an orthogonal box.
            incidentList = false;
            if (gpuWaterTrimers && (!raspa_gpu_water_trimer_triclinic || !raspa_gpu_water_trimer_triclinic()))
                throw std::invalid_argument("Skew cells require the triclinic CUDA water trimer companion");
        }
        // Device slots are private to this cache. An independent copy starts its own epoch.
        if (box_ != box || cutoff_ != cutoff || gpuMode_!=gpuWaterTrimers || (gpu_ && gpu_.use_count() != 1)) {
            states_.clear();
            gpu_.reset(); nextTerm_=arenaLimit_=0;
            gpuMode_=gpuWaterTrimers;
            box_ = box;
            cutoff_ = cutoff;
        }
        auto xyz = system.GetRealXyz();
        const std::size_t n = xyz.size()/9;
        if (gpuWaterTrimers) {
            if (!n) return 0.;
            if (n>static_cast<std::size_t>(std::numeric_limits<int>::max()/9)) throw std::overflow_error("water trimer molecule count");
            if (!gpu_) {
                gpu_=std::shared_ptr<void>(raspa_water_trimer_create(),raspa_water_trimer_destroy);
                if (!gpu_) throw std::bad_alloc();
            }
            if (parallelPIP && !raspa_gpu_water_trimer_set_parallel)
                throw std::runtime_error("MBXGPUWaterTrimerParallelPIP requires an updated CUDA companion");
            if (raspa_gpu_water_trimer_set_parallel && raspa_gpu_water_trimer_set_parallel(gpu_.get(),parallelPIP))
                throw std::runtime_error("CUDA water trimer kernel configuration failed");
            if (arenaLimit_ && nextTerm_>=arenaLimit_) {
                states_.clear(); nextTerm_=0;
            }
        }
        std::vector<std::size_t> first(n);
        for (std::size_t i = 0; i < n; ++i) first[i] = i*3;
        systools::FixMonomerCoordinates(xyz, box, inverse, std::vector<std::size_t>(n, 3), first);
        system.SetPBC(box);

        // The device ledger is append-only between rebuilds. Roll back by retaining
        // the accepted slot and reclaiming only the suffix beyond its last referenced ID.
        // A missing retained state (e.g. cell change) takes the normal geometry-verified path.
        if (gpuWaterTrimers && !retained.empty()) {
            const auto selected=std::find_if(states_.begin(),states_.end(),
                [&](const State& st){return st.identity==retained;});
            if (selected!=states_.end()) {
                std::iter_swap(states_.begin(),selected);
                states_.resize(1);
                nextTerm_=states_.front().arenaEnd;
            }
        }
        // Keep the accepted parent available across a string of rejected sibling
        // trials. A state from a different phase can differ at several waters.
        constexpr std::size_t maxChanges = 4;
        auto source = states_.end();
        std::vector<std::size_t> moved;
        for (auto it = states_.begin(); it != states_.end(); ++it) {
            if (it->xyz.size() != xyz.size()) continue;
            std::vector<std::size_t> differences;
            auto cursor = xyz.begin();
            while (cursor != xyz.end() && differences.size() <= maxChanges) {
                const auto diff = std::mismatch(cursor, xyz.end(), it->xyz.begin()+(cursor-xyz.begin())).first;
                if (diff == xyz.end()) break;
                const std::size_t id = static_cast<std::size_t>(diff-xyz.begin())/9;
                differences.push_back(id);
                cursor = xyz.begin()+9*(id+1);
            }
            if (differences.empty()) {
                std::rotate(states_.begin(), it, it+1);
                return states_.front().total;
            }
            // (of two states as near, the one of the least depth: of a refused trial and the state it was made
            // from, the state, which then is not the one that a third trial of that molecule drops)
            if (differences.size() <= maxChanges &&
                (source == states_.end() || differences.size() < moved.size() ||
                 (differences.size() == moved.size() && it->depth < source->depth))) {
                source = it;
                moved = std::move(differences);
            }
        }

        // GCMC and TMMC also visit adjacent populations. A full exact match
        // of all survivors is required, including after a rejected sibling.
        std::optional<raspa_co2_clusters::Change> population;
        if (source == states_.end() || moved.size() > 1) {
            for (auto it=states_.begin(); it!=states_.end(); ++it) {
                if (it->xyz.size() == xyz.size()) continue;
                if (auto delta = raspa_co2_clusters::singleChange(it->xyz,xyz)) {
                    source = it;
                    population = delta;
                    break;
                }
            }
        }
        const bool local = source != states_.end();
        std::vector<bool> changed, affected(n, !local || population.has_value());
        std::vector<std::size_t> clusters;
        State next;
        const auto beforeRemoved = oldTermsReused;
        if (population) {
            std::rotate(states_.begin(), source, source+1);
            const auto& parent = states_.front();
            next.depth = parent.depth + 1;
            oldTermsReused += reindexRows(parent,next,n,*population);
            if (!gpuWaterTrimers) next.centerEnergy.resize(n);
            changed.resize(n,false);
            if (population->added != raspa_co2_clusters::noMolecule) {
                changed[population->added] = true;
                clusters = localClusters(xyz,population->added,3,cutoff,box,inverse);
            }
            ++updates;
        } else if (local) {
            std::rotate(states_.begin(), source, source+1);
            const auto& parent = states_.front();
            next.byCenter = parent.byCenter;
            if (!gpuWaterTrimers) next.centerEnergy = parent.centerEnergy;
            next.depth = parent.depth + 1;
            changed.resize(n, false);
            for (const auto id : moved) changed[id] = true;
            // A native trimer touches a moved water only if its center is itself
            // moved or within cutoff of the moved O in the corresponding state.
            const NearbyOxygen within(box,inverse,cutoff);
            std::vector<std::size_t> centers;
            for (std::size_t i=0; i<n; ++i) {
                bool trial = false;
                for (auto id : moved) {
                    if (within(parent.xyz, i, id)) affected[i] = true;
                    if (within(xyz, i, id)) trial = true;
                }
                if (trial) {
                    affected[i] = true;
                    centers.push_back(i);
                }
            }
            if (!incidentList || !incidentTrimerList(xyz,box,cutoff,centers,changed,clusters)) {
                std::vector<int> tags(3*n);
                std::iota(tags.begin(), tags.end(), 1);
                systools::AddClusters(3, cutoff, centers, n, true, box, inverse, xyz, first,
                                      std::vector<std::size_t>(n,1), tags, clusters, false);
            }
            ++updates;
        } else {
            clusters = system.GetPairList(3, cutoff, 0, n, false);
            next.byCenter.resize(n);
            if (!gpuWaterTrimers) next.centerEnergy.resize(n);
            ++rebuilds;
        }

        // These are staging arrays only. The immutable state rows and their slot
        // ownership outlive the call and never point into this scratch storage.
        thread_local GpuKeyScratch reusable;
        GpuKeyScratch transient;
        GpuKeyScratch& scratch = gpuWaterTrimers && incidentList ? reusable : transient;
        scratch.clear();
        auto& packed = scratch.packed;
        auto& gpuCenters = scratch.centers;
        auto& rowOffsets = scratch.offsets;
        auto& termIDs = scratch.ids;
        int parentSlot=-1;
        if (gpuWaterTrimers) {
            // Repack row references across N changes. The old device array has a
            // different length, but its individual PIP entries remain valid.
            if (local && !population) parentSlot=states_.front().gpuSlot;
            std::array<bool,4> used{};
            for (const auto& state:states_) used[state.gpuSlot]=true;
            next.gpuSlot=static_cast<int>(std::find(used.begin(),used.end(),false)-used.begin());
            if (next.gpuSlot==4) throw std::logic_error("water trimer candidate slots exhausted");
            rowOffsets.push_back(0);
        }
        Row& newTerms = scratch.terms;
        if (gpuWaterTrimers) gpuKeys(clusters,changed,nextTerm_,packed,newTerms);
        else newTerms=values(xyz,clusters,box,inverse,changed);
        if (local) newTermsEvaluated += newTerms.size();
        else fullRebuildTerms += newTerms.size();
        next.identity = candidate;
        next.xyz = std::move(xyz);
        // Sorted by center first. A trimer is stored once, and untouched centers
        // share their entire row with the parent including after trial rollback.
        auto firstNew = newTerms.begin();
        for (std::size_t i=0; i<n; ++i) {
            if (!affected[i]) continue;
            auto endNew = firstNew;
            while (endNew != newTerms.end() && endNew->key[0] == i) ++endNew;
            Row row;
            if (gpuWaterTrimers && incidentList && local && !population) {
                const auto& old = *next.byCenter[i];
                if (firstNew==endNew && std::none_of(old.begin(),old.end(),
                    [&](const Term& term){return term.touches(changed);})) continue;
                row.reserve(old.size()+static_cast<std::size_t>(endNew-firstNew));
                auto candidate=firstNew;
                for (const auto& entry:old) {
                    if (entry.touches(changed)) {
                        ++oldTermsReused;
                        continue;
                    }
                    while (candidate!=endNew && *candidate<entry) row.push_back(*candidate++);
                    row.push_back(entry);
                }
                row.insert(row.end(),candidate,endNew);
            } else {
                if (local) {
                    const auto& old = *next.byCenter[i];
                    row.reserve(old.size()+static_cast<std::size_t>(endNew-firstNew));
                    for (const auto& term : old) {
                        if (term.touches(changed)) ++oldTermsReused;
                        else row.push_back(term);
                    }
                }
                const auto keep = row.size();
                row.insert(row.end(),firstNew,endNew);
                std::inplace_merge(row.begin(),row.begin()+keep,row.end());
            }
            if (gpuWaterTrimers) {
                gpuCenters.push_back(static_cast<int>(i));
                if (row.size()>static_cast<std::size_t>(std::numeric_limits<int>::max())-termIDs.size())
                    throw std::overflow_error("water trimer row count");
                for (const auto& term:row) termIDs.push_back(term.gpuIndex);
                rowOffsets.push_back(static_cast<int>(termIDs.size()));
                next.byCenter[i]=std::make_shared<const Row>(std::move(row));
            } else replaceRow(next,i,std::move(row));
            firstNew = endNew;
        }
        const auto preserved=local ? states_.front().termCount-(oldTermsReused-beforeRemoved) : 0;
        unchangedTermsRetained+=preserved;
        next.termCount=preserved+newTerms.size();
        // Fixed-order sums over the current ledger, independent of the route by
        // which MC reached this configuration. No accumulated energy differences.
        if (gpuWaterTrimers) {
            packed.insert(packed.end(),gpuCenters.begin(),gpuCenters.end());
            packed.insert(packed.end(),rowOffsets.begin(),rowOffsets.end());
            packed.insert(packed.end(),termIDs.begin(),termIDs.end());
            if (resident && !raspa_gpu_water_trimer_resident)
                throw std::runtime_error("Resident water state requires the matching CUDA companion");
            const int changedId=(parentSlot>=0 && moved.size()==1) ? static_cast<int>(moved.front()) : -1;
            if (raspa_gpu_water_trimer_resident && raspa_gpu_water_trimer_resident(gpu_.get(),resident,changedId))
                throw std::runtime_error("Unable to configure resident water state");
            const int status=raspa_gpu_water_trimer_state(gpu_.get(),static_cast<int>(n),next.xyz.data(),box.data(),inverse.data(),
                 next.gpuSlot,parentSlot,static_cast<int>(nextTerm_),static_cast<int>(newTerms.size()),
                 static_cast<int>(gpuCenters.size()),static_cast<int>(termIDs.size()),packed.data(),&next.total);
            if (status || !std::isfinite(next.total)) throw std::runtime_error("MBXGPUWaterTrimers energy evaluation failed");
            nextTerm_+=newTerms.size();
            next.arenaEnd=nextTerm_;
            if (!local) arenaLimit_=std::max<std::size_t>(1u<<20,8*newTerms.size());
            if (const char* flag=std::getenv("MBX_VERIFY_GPU_WATER_TRIMERS"); flag && std::strcmp(flag,"1")==0) {
                const double reference=system.ThreeBodyEnergy(false);
                if (!std::isfinite(reference) || std::abs(next.total-reference)>1.e-8)
                    throw std::runtime_error("GPU water trimer state disagrees with native MBX");
            }
        } else {
            next.total = std::accumulate(next.centerEnergy.begin(), next.centerEnergy.end(), 0.0);
            // (as on the device above, where such a sum is an error: it is the answer for this configuration,
            // and not kept as a state at the cost of one that can be updated from)
            if (!std::isfinite(next.total)) return next.total;
        }
        if (states_.size() == 3) states_.pop_back();
        states_.insert(states_.begin(), std::move(next));
        return states_.front().total;
    }
};
}  // namespace raspa_water_clusters
