// Optional RASPA energy-only entry point for MBX reciprocal dispersion.
#include "bblock/system.h"
#include "reciprocal_dispersion_api.hpp"
#include <stdexcept>
#include <string>
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
namespace mc_dispersion {

thread_local int gpu_mode=0;
thread_local bool gpu_self_valid=false;
thread_local double gpu_self_energy=0;
bool verify_gpu_reciprocal(){
    static const bool yes=[](){const char* x=std::getenv("MBX_VERIFY_GPU_RECIPROCAL_DISPERSION");return x&&std::strcmp(x,"1")==0;}();
    return yes;
}
struct GPUReciprocalStats{
    unsigned long long deltas=0,bases=0,self=0,checks=0,self_checks=0,fallbacks=0,whole=0;
    double max_error=0,max_self=0;
    ~GPUReciprocalStats(){
        if(deltas||bases||fallbacks)
            std::fprintf(stderr,"MBX_GPU_RECIPROCAL_DISPERSION deltas=%llu bases=%llu self=%llu checks=%llu self_checks=%llu fallbacks=%llu whole=%llu max_abs_error=%.15g max_self_error=%.15g\n",
                deltas,bases,self,checks,self_checks,fallbacks,whole,max_error,max_self);
    }
};
thread_local GPUReciprocalStats gpu_stats;

thread_local bool energy_requested = false;

struct EnergyScope {
    const bool previous = energy_requested;
    EnergyScope() { energy_requested = true; }
    ~EnergyScope() { energy_requested = previous; }
};

bool statistics_enabled() {
    static const bool enabled = [] {
        const char* setting = std::getenv("MBX_DISPERSION_STATS");
        return setting && std::strcmp(setting, "1") == 0;
    }();
    return enabled;
}

// MBX_DISPERSION_INCREMENTAL: 0 computes every energy on the whole mesh; "check" computes it both ways and
// reports the largest difference at the end of the run.
int incremental_mode() {
    static const int mode = [] {
        const char* setting = std::getenv("MBX_DISPERSION_INCREMENTAL");
        if (!setting) return 1;
        if (std::strcmp(setting, "0") == 0) return 0;
        return std::strcmp(setting, "check") == 0 ? 2 : 1;
    }();
    return mode;
}

struct Counters {
    unsigned long long energy_only = 0, legacy = 0, builds = 0, hits = 0, incremental = 0, rebases = 0, whole = 0;
    double difference = 0.0;
    ~Counters() {
        // (the comparison of the check is reported without MBX_DISPERSION_STATS as well)
        // (the first four are counted with MBX_DISPERSION_STATS only: they are not printed as zeros without it)
        const bool checked = incremental_mode() == 2 && (incremental || rebases || whole);
        if (statistics_enabled() || checked) std::fprintf(stderr, "MBX_DISPERSION_STATS");
        if (statistics_enabled())
            std::fprintf(stderr, " energy_only=%llu legacy=%llu plan_builds=%llu plan_hits=%llu", energy_only, legacy,
                         builds, hits);
        if (statistics_enabled() || checked)
            std::fprintf(stderr, " incremental=%llu rebases=%llu whole_mesh=%llu", incremental, rebases, whole);
        if (checked) std::fprintf(stderr, " max_difference=%.3e", difference);
        if (statistics_enabled() || checked) std::fprintf(stderr, "\n");
    }
};
thread_local Counters counts;

struct Geometry {
    std::array<double, 6> cell;
    std::array<int, 3> requested_grid;
    std::vector<int> explicit_grid;
    double alpha;
    int order;
    size_t threads;

    bool operator==(const Geometry& other) const {
        return cell == other.cell && requested_grid == other.requested_grid && explicit_grid == other.explicit_grid &&
               alpha == other.alpha && order == other.order && threads == other.threads;
    }
};

// The reciprocal energy of a configuration from that of an earlier one, the 'base', and the sites in which the two
// differ. With Q the parameters that the sites of the base spread on the mesh and D those of the sites that were
// added (+) and taken away (-), the energy of helPME (mesh_delta.inc) is
//     E(Q + D) = E(Q) + D . (K * Q) + 1/2 D . (K * D) + z ((S + sum D)^2 - S^2),         S = sum Q.
// K * Q is kept on the mesh: the second term is an interpolation at the sites of D. The third is a sum over the
// pairs of sites of D, each a sum over the mesh points of K that the splines of the two reach: for splines that are
// products over the axes, the points between the first points of the two sites, weighted by the correlation of
// their weights along each axis. Nothing is approximated: the result is that of the whole mesh to rounding, and it
// does not drift, since every energy is taken from the base and not from the energy before it.
//
// An energy then depends, in its last bits, on the base it was taken from. A run that continues from a restart
// file starts without a base: for it to repeat the run that wrote the file to the bit, that run forgets its bases
// where it writes the file (raspa_mbx_mc_dispersion_forget), and the two make the same bases from there on.
//
// A Monte Carlo move changes one molecule, and an accepted move stays in D. The pairs of a new site with the sites
// that are in D already are the work that a new base would save: the base is renewed (one evaluation on the whole
// mesh and one inverse transform more) when that work has added up to the cost of renewing it.
std::atomic<unsigned long long> forgotten{0};

struct MeshDelta {
    unsigned long long remembered_since = 0;
    using Solver = helpme::PMEInstance<double>;
    using Matrix = helpme::Matrix<double>;

    struct Key {
        std::array<std::uint64_t, 4> bits;  // x, y, z and the parameter
        bool operator==(const Key& other) const { return bits == other.bits; }
    };
    struct Hash {
        size_t operator()(const Key& key) const {
            std::uint64_t h = 0x9e3779b97f4a7c15ull;
            for (std::uint64_t value : key.bits) {
                h ^= value + 0x9e3779b97f4a7c15ull + (h << 6) + (h >> 2);
                h *= 0xff51afd7ed558ccdull;
                h ^= h >> 33;
            }
            return static_cast<size_t>(h);
        }
    };
    static Key key(const double* xyz, double parameter) {
        Key result;
        std::memcpy(result.bits.data(), xyz, 3 * sizeof(double));
        std::memcpy(result.bits.data() + 3, &parameter, sizeof(double));
        return result;
    }

    struct Site {
        std::array<int, 3> start;
        double parameter = 0.0;
        double potential;  // of the base, at this site
        unsigned long long call = 0;  // the difference that has this site, and its place in it
        size_t place = 0;
        bool stays = false;  // it was in the difference before this one as well
    };
    struct Rows {
        int count = 0, used = 0;
        unsigned long long stamp = 0;
    };

    bool refused = false, verified = false, valid = false, used_since_base = false;
    // The first configuration of a cell, until a second one comes: see energy().
    bool seen = false, first_kept = false;
    std::vector<double> first_xyz, first_parameters;
    int dimensions[3] = {0, 0, 0}, order = 0;
    double zero = 0.0;
    std::vector<double> kernel, potential;

    // the base
    std::vector<double> base_xyz, base_parameters;
    double base_energy = 0.0, base_sum = 0.0;
    std::unordered_map<Key, Rows, Hash> base_rows;
    bool base_rows_built = false;
    unsigned long long stamp = 0, call = 0;

    // the sites of D that were met since the base, and their pairs
    std::unordered_map<Key, int, Hash> identifiers;
    std::vector<Site> sites;
    std::vector<double> weights;  // [site][axis][order]
    std::unordered_map<std::uint64_t, double> pairs;
    double avoidable = 0.0;
    unsigned backoff = 0, whole_mesh_calls = 0;

    std::vector<std::pair<int, double>> delta;  // (site, signed parameter)
    std::vector<size_t> changed;
    static constexpr size_t aligned_rows = 32;
    // (more than a difference has before its cost is that of a new base on any mesh of use)
    static constexpr size_t kept_sites = 8192;
    std::vector<int> index[3];
    std::vector<double> correlation[3];

    // (mesh points of one whole-mesh evaluation, in the units of the pair and site sums below: measured)
    static constexpr double renewal_cost_per_point = 32.0;


    struct GPUDelete {void operator()(void* p)const{if(p && raspa_reciprocal_destroy)raspa_reciprocal_destroy(p);}};
    std::unique_ptr<void,GPUDelete> gpu;
    std::array<int, 4> gpu_shape{0, 0, 0, 0};
    bool gpu_kernel_dirty = false;
    bool use_gpu=false;
    double self_prefac=0;
    std::vector<RaspaReciprocalSite> gpu_rows;
    // The companion returns 2 where the device cannot be used: a CUDA call failed, or the context belongs to
    // another device than the current one. The native mesh gives the energy then. Any other status is a fault of
    // the call.
    static constexpr int device_unusable = 2;
    static void checked_status(int result){
        if(result!=0)throw std::runtime_error("GPU dispersion failed, status "+std::to_string(result));
    }
    // The context goes, and the base that it held with it. A later base makes a context on the device that is
    // current by then.
    void release_gpu() {
        gpu.reset();
        gpu_kernel_dirty = false;
        valid = false;
        gpu_self_valid = false;
    }
    int create_gpu() {
        if(!raspa_reciprocal_create || !raspa_reciprocal_base || !raspa_reciprocal_delta ||
           !raspa_reciprocal_destroy || !raspa_reciprocal_invalidate_pairs)
            throw std::runtime_error("GPU dispersion companion unavailable");
        void* ptr=nullptr;
        const int status=raspa_reciprocal_create(&ptr,dimensions,order,kernel.data());
        if(status==0)gpu.reset(ptr);
        gpu_shape = {dimensions[0], dimensions[1], dimensions[2], order};
        gpu_kernel_dirty = false;
        return status;
    }
    // This configuration on the native mesh, as whole() has it without a device.
    double native_energy(Solver& solver, const Matrix& parameters, const Matrix& coordinates) {
        gpu_self_valid = false;
        ++gpu_stats.fallbacks;
        const double result = solver.computeERec(0, parameters, coordinates);
        solver.raspaInfluenceFunctionIsCurrent();
        return result;
    }
    // Makes the base on the device. False when the device cannot be used: there is no context and no base then.
    bool populate_gpu(Solver& solver, const Matrix& parameters, const Matrix& coordinates) {
        if (gpu && (gpu_shape[0] != dimensions[0] || gpu_shape[1] != dimensions[1] ||
                    gpu_shape[2] != dimensions[2] || gpu_shape[3] != order)) {
            gpu.reset();
            gpu_kernel_dirty = false;
        }
        const size_t count=parameters.nRows();
        gpu_rows.resize(count);
        for(size_t i=0;i<count;++i){
            auto& dst=gpu_rows[i];
            solver.raspaSiteSplines(coordinates[i],dst.start,dst.weight);
            dst.charge=dst.original=parameters[i][0];dst.identifier=-1;
        }
        double values[2]={};
        // A context that is here already can be that of another device: contexts are taken over from other cells by
        // the shape of their mesh alone, and the current device can change between two calls. One that cannot be
        // used is replaced, once, by one made on the current device.
        for (;;) {
            const bool made = !gpu || (gpu_kernel_dirty && !raspa_reciprocal_update_kernel);
            int status = 0;
            if (made) {
                gpu.reset();
                status = create_gpu();
            } else if (gpu_kernel_dirty) {
                status = raspa_reciprocal_update_kernel(gpu.get(), kernel.data());
                gpu_kernel_dirty = status != 0;
            }
            if (status == 0)
                status = raspa_reciprocal_base(gpu.get(),int(count),gpu_rows.data(),zero,self_prefac,values);
            if (status == 0) break;
            release_gpu();
            if (status != device_unusable) checked_status(status);
            if (made) return false;
        }
        if(!std::isfinite(values[0]) || !std::isfinite(values[1])) throw std::runtime_error("Nonfinite GPU dispersion reference");
        base_energy=values[0];gpu_self_energy=values[1];gpu_self_valid=true;
        ++gpu_stats.bases;
        return true;
    }
    double evaluate_gpu_delta(Solver& solver, const Matrix& parameters, const Matrix& coordinates){
        gpu_rows.resize(delta.size());
        for(size_t i=0;i<delta.size();++i){
            const int id=delta[i].first;
            auto& dst=gpu_rows[i];
            std::copy_n(sites[id].start.data(),3,dst.start);
            std::copy_n(weights.data()+size_t(id)*3*order,3*order,dst.weight);
            dst.identifier=id;dst.charge=delta[i].second;dst.original=sites[id].parameter;
        }
        double values[2]={};
        const int status=raspa_reciprocal_delta(gpu.get(),int(delta.size()),gpu_rows.data(),zero,self_prefac,values);
        if(status==device_unusable){
            release_gpu();
            return native_energy(solver, parameters, coordinates);
        }
        checked_status(status);
        if(!std::isfinite(values[0]) || !std::isfinite(values[1])) throw std::runtime_error("Nonfinite GPU incremental dispersion");
        gpu_self_energy=values[1];gpu_self_valid=true;++gpu_stats.deltas;++counts.incremental;
        return values[0];
    }

    double renewal_cost() const {
        return renewal_cost_per_point * double(dimensions[0]) * dimensions[1] * dimensions[2];
    }
    double site_cost() const { return double(order) * order * order; }
    double pair_cost() const { return double(2 * order - 1) * (2 * order - 1) * (2 * order - 1); }

    int site(Solver& solver, const double* xyz, double parameter) {
        const auto found = identifiers.find(key(xyz, parameter));
        if (found != identifiers.end()) return found->second;
        // (nothing is kept of a site whose splines or name could not be made)
        const int identifier = static_cast<int>(sites.size());
        Site fresh;
        double w[3 * 16];
        solver.raspaSiteSplines(xyz, fresh.start.data(), w);
        fresh.parameter=parameter;
        fresh.potential = use_gpu ? 0.0 : interpolate(fresh.start.data(), w);
        // (room for both before either is added to; doubled when it runs out: a reserve of the size that is needed
        // gives that size, and copied every site at every new one)
        if (weights.capacity() < weights.size() + 3 * size_t(order))
            weights.reserve(std::max(weights.size() + 3 * size_t(order), 2 * weights.capacity()));
        if (sites.capacity() == sites.size()) sites.reserve(std::max<size_t>(64, 2 * sites.capacity()));
        identifiers.emplace(key(xyz, parameter), identifier);
        weights.insert(weights.end(), w, w + 3 * size_t(order));
        sites.push_back(fresh);
        return identifier;
    }

    double interpolate(const int* start, const double* w) const {
        const int A = dimensions[0], B = dimensions[1], C = dimensions[2];
        int ia[16];
        for (int i = 0; i < order; ++i) ia[i] = (start[0] + i) % A;
        double result = 0.0;
        for (int k = 0; k < order; ++k) {
            const size_t c = size_t((start[2] + k) % C);
            double plane = 0.0;
            for (int j = 0; j < order; ++j) {
                const double* row = potential.data() + (c * B + size_t((start[1] + j) % B)) * A;
                double line = 0.0;
                for (int i = 0; i < order; ++i) line += w[i] * row[ia[i]];
                plane += w[order + j] * line;
            }
            result += w[2 * order + k] * plane;
        }
        return result;
    }

    // sum_gh w_x(g) K(g - h) w_y(h) of two sites
    double pair(int x, int y) {
        const int low = std::min(x, y), high = std::max(x, y);
        const std::uint64_t name = (std::uint64_t(std::uint32_t(low)) << 32) | std::uint32_t(high);
        const auto found = pairs.find(name);
        if (found != pairs.end()) return found->second;
        const int n = 2 * order - 1;
        const double* wx = weights.data() + size_t(x) * 3 * order;
        const double* wy = weights.data() + size_t(y) * 3 * order;
        for (int axis = 0; axis < 3; ++axis) {
            const int N = dimensions[axis];
            const int offset = sites[x].start[axis] - sites[y].start[axis];
            for (int d = 1 - order; d < order; ++d) {
                double sum = 0.0;
                for (int j = std::max(0, -d); j < std::min(order, order - d); ++j)
                    sum += wx[axis * order + j + d] * wy[axis * order + j];
                correlation[axis][d + order - 1] = sum;
                index[axis][d + order - 1] = ((offset + d) % N + N) % N;
            }
        }
        const size_t A = size_t(dimensions[0]), B = size_t(dimensions[1]);
        const int* ia = index[0].data();
        const double* ca = correlation[0].data();
        double result = 0.0;
        for (int k = 0; k < n; ++k) {
            double plane = 0.0;
            for (int j = 0; j < n; ++j) {
                const double* row = kernel.data() + (size_t(index[2][k]) * B + size_t(index[1][j])) * A;
                double line = 0.0;
                for (int i = 0; i < n; ++i) line += ca[i] * row[ia[i]];
                plane += correlation[1][j] * line;
            }
            result += correlation[2][k] * plane;
        }
        if (pairs.size() > (1u << 20)) pairs.clear();
        pairs.emplace(name, result);
        return result;
    }

    // A trial that is rejected leaves its sites behind, and a base that is not renewed (trials that are all
    // rejected add no work for it to save) would keep them for the length of the run. The sites of the last
    // difference are the ones in use: they stay, with their pairs.
    void forget_unused_sites() {
        if(use_gpu && gpu){
            const int status=raspa_reciprocal_invalidate_pairs(gpu.get());
            // (the names below are given again: a context that keeps the old pairs is of no use, nor is its base)
            if(status==device_unusable)release_gpu();
            else checked_status(status);
        }
        std::vector<Site> used_sites;
        std::vector<double> used_weights;
        std::vector<int> name(sites.size(), -1);
        for (const auto& entry : delta) {
            const size_t old = size_t(entry.first);
            if (name[old] >= 0) continue;
            name[old] = int(used_sites.size());
            used_sites.push_back(sites[old]);
            used_weights.insert(used_weights.end(), weights.begin() + std::ptrdiff_t(old * 3 * size_t(order)),
                                weights.begin() + std::ptrdiff_t((old + 1) * 3 * size_t(order)));
        }
        std::unordered_map<Key, int, Hash> used_identifiers;
        for (const auto& entry : identifiers)
            if (name[size_t(entry.second)] >= 0) used_identifiers.emplace(entry.first, name[size_t(entry.second)]);
        std::unordered_map<std::uint64_t, double> used_pairs;
        for (const auto& entry : pairs) {
            const int low = name[size_t(entry.first >> 32)], high = name[size_t(entry.first & 0xffffffffu)];
            if (low < 0 || high < 0) continue;
            used_pairs.emplace((std::uint64_t(std::uint32_t(std::min(low, high))) << 32) |
                                   std::uint32_t(std::max(low, high)), entry.second);
        }
        sites = std::move(used_sites);
        weights = std::move(used_weights);
        identifiers = std::move(used_identifiers);
        pairs = std::move(used_pairs);
        delta.clear();
    }

    double renew(Solver& solver, const Matrix& parameters, const Matrix& coordinates) {
        const size_t count = parameters.nRows();
        // (a failure below leaves no base, and not the parts of two)
        valid = false;
        delta.clear();
        const std::array<int, 4> shape = solver.raspaMeshShape();
        std::copy_n(shape.begin(), 3, dimensions);
        order = shape[3];
        if(!use_gpu){base_energy = solver.raspaMeshPotential(parameters, coordinates, potential);solver.raspaInfluenceFunctionIsCurrent();}
        if (kernel.empty()) {
            std::vector<double> made;
            solver.raspaMeshKernel(made);
            kernel = std::move(made);
            zero = solver.raspaZeroTerm();
            for (int axis = 0; axis < 3; ++axis) {
                index[axis].resize(size_t(2 * order - 1));
                correlation[axis].resize(size_t(2 * order - 1));
            }
        }
        if(use_gpu) solver.raspaInfluenceFunctionIsCurrent();
        if(use_gpu && !populate_gpu(solver,parameters,coordinates)) return native_energy(solver,parameters,coordinates);
        base_xyz.assign(coordinates[0], coordinates[0] + 3 * count);
        base_parameters.assign(parameters[0], parameters[0] + count);
        base_sum = 0.0;
        for (double parameter : base_parameters) base_sum += parameter;
        base_rows.clear();
        base_rows_built = false;
        identifiers.clear();
        sites.clear();
        weights.clear();
        pairs.clear();
        avoidable = 0.0;
        valid = true;
        ++counts.rebases;
        if (!verified && !use_gpu) {
            // The quadratic form above, for the base itself: the energy from its own potential.
            double sum = 0.0;
            int start[3];
            std::vector<double> w(3 * size_t(order));
            for (size_t i = 0; i < count; ++i) {
                solver.raspaSiteSplines(base_xyz.data() + 3 * i, start, w.data());
                sum += base_parameters[i] * interpolate(start, w.data());
            }
            const double energy = 0.5 * sum + zero * base_sum * base_sum;
            verified = true;
            if (!(std::abs(energy - base_energy) <= 1.0e-9 * std::max(1.0, std::abs(base_energy)))) {
                refused = true;
                valid = false;
                std::fprintf(stderr,
                             "[MBX dispersion] the energy of moved sites is not used: the mesh potential gives %.12g "
                             "for a reciprocal energy of %.12g\n", energy, base_energy);
            }
        }
        return base_energy;
    }

    // The sites in which the configuration and the base differ. False when the difference costs more than a new base.
    bool difference(Solver& solver, const Matrix& parameters, const Matrix& coordinates, double& work) {
        const size_t count = parameters.nRows(), base_count = base_parameters.size();
        const double* xyz = coordinates[0];
        const double* c6 = parameters[0];
        if (sites.size() > kept_sites) forget_unused_sites();
        delta.clear();
        ++call;
        const size_t known = sites.size();
        const double limit = renewal_cost();
        const auto add = [&](const double* position, double parameter, double sign) {
            if (parameter == 0.0) return true;
            Site& entry = sites[size_t(site(solver, position, parameter))];
            if (entry.call == call) {
                // (a site that left one row and came in another: the two cancel)
                delta[entry.place].second += sign * parameter;
                return true;
            }
            entry.stays = entry.call + 1 == call;
            entry.call = call;
            entry.place = delta.size();
            delta.emplace_back(int(&entry - sites.data()), sign * parameter);
            // (the sites and the pairs of the sites that are new, before any pair is summed)
            return double(sites.size() - known) * (site_cost() + 0.5 * double(delta.size()) * pair_cost()) <= limit;
        };
        // The rows that differ where the two have the same rows in the same places: a molecule that moved.
        changed.clear();
        if (count == base_count) {
            for (size_t i = 0; i < count && changed.size() <= aligned_rows; ++i) {
                if (std::memcmp(xyz + 3 * i, base_xyz.data() + 3 * i, 3 * sizeof(double)) != 0 ||
                    std::memcmp(c6 + i, base_parameters.data() + i, sizeof(double)) != 0)
                    changed.push_back(i);
            }
        }
        if (count == base_count && changed.size() <= aligned_rows) {
            for (size_t i : changed) {
                if (!add(base_xyz.data() + 3 * i, base_parameters[i], -1.0) || !add(xyz + 3 * i, c6[i], 1.0))
                    return false;
            }
        } else {
            // Another population, or one of the same size after a molecule left and another came (the rows behind
            // it have moved up): the rows of the base that this configuration does not have, and the reverse.
            if (!base_rows_built) {
                for (size_t i = 0; i < base_count; ++i) ++base_rows[key(base_xyz.data() + 3 * i, base_parameters[i])].count;
                base_rows_built = true;
            }
            ++stamp;
            size_t matched = 0;
            for (size_t i = 0; i < count; ++i) {
                const auto found = base_rows.find(key(xyz + 3 * i, c6[i]));
                if (found != base_rows.end()) {
                    Rows& rows = found->second;
                    if (rows.stamp != stamp) rows.stamp = stamp, rows.used = 0;
                    if (rows.used < rows.count) {
                        ++rows.used;
                        ++matched;
                        continue;
                    }
                }
                if (!add(xyz + 3 * i, c6[i], 1.0)) return false;
            }
            for (size_t i = 0; i < base_count && matched < base_count; ++i) {
                Rows& rows = base_rows.find(key(base_xyz.data() + 3 * i, base_parameters[i]))->second;
                if (rows.stamp != stamp) rows.stamp = stamp, rows.used = 0;
                if (rows.used >= rows.count) continue;
                ++rows.used;
                ++matched;
                if (!add(base_xyz.data() + 3 * i, base_parameters[i], -1.0)) return false;
            }
        }
        delta.erase(std::remove_if(delta.begin(), delta.end(), [](const auto& entry) { return entry.second == 0.0; }),
                    delta.end());
        // The work that a new base saves: the pairs of the new sites with the sites of the moves that stayed, which
        // are in one difference after the other. (The sites that a trial takes away from the base and the ones it
        // puts there are with it for that trial alone: their pairs are the cost of the trial with any base.)
        size_t fresh = 0, staying = 0;
        for (const auto& entry : delta) {
            if (size_t(entry.first) >= known) ++fresh;
            else if (sites[size_t(entry.first)].stays) ++staying;
        }
        work = double(fresh) * double(staying) * pair_cost();
        return true;
    }

    double energy(Solver& solver, const Matrix& parameters, const Matrix& coordinates) {
        if (refused || incremental_mode() == 0 || !solver.raspaMeshAvailable() || parameters.nRows() == 0 ||
            solver.raspaMeshShape()[3] > 16)
            return whole(solver, parameters, coordinates);
        if (const unsigned long long now = forgotten.load(std::memory_order_relaxed); now != remembered_since) {
            remembered_since = now;
            valid = used_since_base = false;
            backoff = whole_mesh_calls = 0;
            seen = first_kept = false;
        }
        // The first energy in a cell is that of the whole mesh, and no base is made for it: the cell of a volume
        // trial that is rejected is not seen again, and a base (a potential mesh, the kernel of the pairs, and
        // once the check of the two) costs three transforms more than that energy. A second energy in the cell
        // makes the base, at the first configuration: the one that was there before the trial that asks now.
        if (!use_gpu && !seen) {
            seen = first_kept = true;
            const size_t count = parameters.nRows();
            first_xyz.assign(coordinates[0], coordinates[0] + 3 * count);
            first_parameters.assign(parameters[0], parameters[0] + count);
            return whole(solver, parameters, coordinates);
        }
        if (first_kept) {
            first_kept = false;
            if (!valid) {
                const Matrix first_p(first_parameters.data(), first_parameters.size(), 1);
                const Matrix first_c(first_xyz.data(), first_parameters.size(), 3);
                renew(solver, first_p, first_c);
                used_since_base = false;
            }
            first_xyz.clear();
            first_parameters.clear();
            // (a base that its check refused is not one to take a difference from)
            if (refused) return whole(solver, parameters, coordinates);
        }
        if (whole_mesh_calls) {
            --whole_mesh_calls;
            return whole(solver, parameters, coordinates);
        }
        double work = 0.0;
        // (the difference can lose the base: see forget_unused_sites())
        if (!valid || !difference(solver, parameters, coordinates, work) || !valid ||
            avoidable + work > renewal_cost()) {
            // Configurations that share nothing with each other (every molecule moved) are left to the whole mesh
            // for a growing number of calls. The base is made after them, not before: the configuration that
            // follows a new base is then one move away from it, where a base from before those calls is as many
            // accepted moves away as there were calls, and was found useless again (for good, once the number
            // of calls had grown past the moves that still leave a site in common).
            if (valid && !used_since_base) {
                backoff = std::min(2 * backoff + 1, 255u);
                whole_mesh_calls = backoff - 1;
                valid = false;
                return whole(solver, parameters, coordinates);
            }
            // (a base that was used: the configurations have sites in common again)
            if (valid) backoff = 0;
            used_since_base = false;
            const double renewed = renew(solver, parameters, coordinates);
            return refused ? whole(solver, parameters, coordinates) : renewed;
        }
        avoidable += work;
        used_since_base = true;
        if(use_gpu)return evaluate_gpu_delta(solver, parameters, coordinates);
        double first = 0.0, second = 0.0, sum = 0.0;
        for (size_t i = 0; i < delta.size(); ++i) {
            const double wi = delta[i].second;
            first += wi * sites[size_t(delta[i].first)].potential;
            sum += wi;
            double row = 0.5 * wi * pair(delta[i].first, delta[i].first);
            for (size_t j = 0; j < i; ++j) row += delta[j].second * pair(delta[i].first, delta[j].first);
            second += wi * row;
        }
        const double result = base_energy + first + second + zero * sum * (2.0 * base_sum + sum);
        ++counts.incremental;
        if (incremental_mode() == 2) {
            const double reference = solver.computeERec(0, parameters, coordinates);
            // (a difference that is not a number is kept: it is not smaller than any other)
            const double difference = std::abs(result - reference);
            if (!(difference <= counts.difference)) counts.difference = difference;
        }
        return result;
    }

    double whole(Solver& solver, const Matrix& parameters, const Matrix& coordinates) {
        ++counts.whole;
        if(use_gpu && !refused && solver.raspaMeshAvailable() && parameters.nRows() && solver.raspaMeshShape()[3]<=16){
            ++gpu_stats.whole;
            const double value=renew(solver,parameters,coordinates);
            valid=false;
            // (the check of the first base can refuse it: its energy is then left to the sum below)
            if(!refused) return value;
        }
        gpu_self_valid = false;
        if(use_gpu)++gpu_stats.fallbacks;
        const double result = solver.computeERec(0, parameters, coordinates);
        solver.raspaInfluenceFunctionIsCurrent();
        return result;
    }
};

// The transforms and the base of the four cells that were used last: a volume move that is rejected comes back to
// a cell that is still here, and so do the two boxes of a Gibbs ensemble after a trial of both.
struct SolverCache {
    using Solver = helpme::PMEInstance<double>;
    struct Entry {
        Geometry geometry{};
        std::unique_ptr<Solver> plan;
        MeshDelta delta;

        double computeERec(int, const helpme::Matrix<double>& parameters, const helpme::Matrix<double>& coordinates) {
            gpu_self_valid=false;
            const bool requested = gpu_mode != 0 && plan->raspaMeshAvailable() && plan->raspaMeshShape()[3] <= 16;
            if(delta.use_gpu!=requested){
                delta.use_gpu = requested;
                delta.valid = delta.used_since_base = delta.seen = delta.first_kept = false;
                delta.first_xyz.clear();
                delta.first_parameters.clear();
                delta.refused=delta.verified=false;delta.backoff=delta.whole_mesh_calls=0;
            }
            // This self contribution uses the native site parameters and sign.
            if(requested)delta.self_prefac=std::pow(geometry.alpha,6)/12.0;
            const double result=delta.energy(*plan, parameters, coordinates);
            if(gpu_self_valid && verify_gpu_reciprocal()){
                const double cpu=plan->computeERec(0,parameters,coordinates);
                const double err=std::abs(cpu-result);
                gpu_stats.max_error=std::max(gpu_stats.max_error,err);++gpu_stats.checks;
                if(!std::isfinite(err) || err>1e-8) throw std::runtime_error("GPU reciprocal dispersion disagrees with native helPME: "+std::to_string(err));
            }
            return result;
        }
    };
    std::array<std::unique_ptr<Entry>, 4> entries;
    std::unique_ptr<void, MeshDelta::GPUDelete> spare_gpu;
    std::array<int, 4> spare_shape{0, 0, 0, 0};

    Entry& acquire(Geometry current) {
        for (size_t i = 0; i < entries.size(); ++i) {
            if (!entries[i] || !(current == entries[i]->geometry)) continue;
            // (to the front, the ones before it one place back: the last is the one that was not used longest)
            std::rotate(entries.begin(), entries.begin() + std::ptrdiff_t(i), entries.begin() + std::ptrdiff_t(i) + 1);
            if (statistics_enabled()) ++counts.hits;
            return *entries[0];
        }
        std::unique_ptr<Entry> fresh(new Entry);
        fresh->plan.reset(new Solver);
        if (!current.explicit_grid.empty()) fresh->plan->SetFFTDimension(current.explicit_grid);
        const auto& grid = current.requested_grid;
        fresh->plan->setup(6, current.alpha, current.order, grid[0], grid[1], grid[2], -1, 0);
        const auto& cell = current.cell;
        fresh->plan->setLatticeVectors(cell[0], cell[1], cell[2], cell[3], cell[4], cell[5],
                                       Solver::LatticeType::XAligned);
        fresh->geometry = std::move(current);
        const bool mesh_ready = fresh->plan->raspaMeshAvailable();
        const std::array<int, 4> fresh_shape = mesh_ready ? fresh->plan->raspaMeshShape() : std::array<int, 4>{0, 0, 0, 0};
        if (entries.back() && entries.back()->delta.gpu) {
            auto evicted = std::move(entries.back()->delta.gpu);
            const auto evicted_shape = entries.back()->delta.gpu_shape;
            if (mesh_ready && evicted_shape == fresh_shape) {
                fresh->delta.gpu = std::move(evicted);
                fresh->delta.gpu_shape = evicted_shape;
                fresh->delta.gpu_kernel_dirty = true;
            } else {
                if (mesh_ready && spare_gpu && spare_shape == fresh_shape) {
                    fresh->delta.gpu = std::move(spare_gpu);
                    fresh->delta.gpu_shape = spare_shape;
                    fresh->delta.gpu_kernel_dirty = true;
                }
                spare_gpu = std::move(evicted);
                spare_shape = evicted_shape;
            }
        } else if (mesh_ready && spare_gpu && spare_shape == fresh_shape) {
            fresh->delta.gpu = std::move(spare_gpu);
            fresh->delta.gpu_shape = spare_shape;
            fresh->delta.gpu_kernel_dirty = true;
        }
        for (size_t i = entries.size() - 1; i > 0; --i) entries[i] = std::move(entries[i - 1]);
        entries[0] = std::move(fresh);
        if (statistics_enabled()) ++counts.builds;
        return *entries[0];
    }
};
thread_local SolverCache cache;
}  // namespace mc_dispersion
}  // namespace

extern "C" double raspa_mbx_mc_dispersion(void* raw_system) {
    auto& system = *static_cast<bblock::System*>(raw_system);
    if (!helpme::raspaDispersionEnergyOnly()) return system.Dispersion(false);
    mc_dispersion::EnergyScope scope;
    return system.Dispersion(false);
}

// The energies of the calling thread that came from moved sites, the bases that were made for them, and the
// energies of the whole mesh.
extern "C" void raspa_mbx_mc_dispersion_counts(unsigned long long* values) {
    values[0] = mc_dispersion::counts.incremental;
    values[1] = mc_dispersion::counts.rebases;
    values[2] = mc_dispersion::counts.whole;
}

// The energies after this call are those of a process that starts here: no base of any thread is kept.
extern "C" void raspa_mbx_mc_dispersion_forget() { ++mc_dispersion::forgotten; }

extern "C" int raspa_mbx_set_gpu_reciprocal_dispersion(int mode) {
    const int old=mc_dispersion::gpu_mode;mc_dispersion::gpu_mode=mode;return old;
}

extern "C" void raspa_mbx_gpu_reciprocal_dispersion_counts(unsigned long long* values) {
    if (!values) return;
    values[0] = mc_dispersion::counts.incremental;
    values[1] = mc_dispersion::counts.rebases;
    values[2] = mc_dispersion::counts.whole;
    values[3] = mc_dispersion::gpu_stats.deltas;
    values[4] = mc_dispersion::gpu_stats.bases;
    values[5] = mc_dispersion::gpu_stats.whole;
    values[6] = mc_dispersion::gpu_stats.fallbacks;
    values[7] = mc_dispersion::gpu_stats.self;
}
